"""Datasets, dataset collections and the engine-facing surface (``§4.5``).

This is the contract in which ampere says *what an inference engine talks to*.
Everything below it — parameters, containers, instruments, likelihoods — is
vocabulary; this module is the sentence. ``DEVELOPMENT_PLAN.md`` §4.5 fixes the
surface, verbatim:

    A fitting problem (model + instruments + datasets) exposes:
    ``log_prob(params) -> float`` and ``log_likelihood`` / ``log_prior`` split;
    ``prior_transform(u)`` for nested sampling; ``simulate(params) -> data`` for
    SBI; capability flags: ``differentiable``, ``batchable``, ``device``,
    ``backend``.
    ... Failure signalling ... RNG policy.

Three objects, three jobs
-------------------------
:class:`Dataset`
    One observed container, the :class:`~ampere.core.transform.Instrument` that
    predicts it, and the :class:`~ampere.core.likelihood.Likelihood` that scores
    it. It owns no model: several datasets routinely observe one model through
    different instruments, so the model belongs a level up.
:class:`DatasetCollection`
    An ordered, labelled collection of datasets, plus the ``shared`` parameter
    set that is this contract's hyperprior extension point. It knows the joint
    log-likelihood is a sum and that the labels namespace the joint parameter
    space; it knows nothing about models or engines.
:class:`FittingProblem`
    Model(s) + collection + ties. It performs the **one** merge that produces
    the joint parameter space, runs the negotiate/compile/check lifecycle once
    at composition time, and exposes §4.5's surface.

The merge topology, and why it is nested
----------------------------------------
``parameters.md`` §12.4 records that :meth:`~ampere.core.parameter.ParameterSet.
merge` is not associative and that components must be merged "in one call"; its
§14 keeps a **nested** ``ParameterMapping`` expressly open as this contract's
alternative. This contract takes the nested option, under one rule:

    **The nesting rule.** Every composite object performs exactly one
    :meth:`~ampere.core.parameter.ParameterSet.merge` over its *immediate*
    children and **retains** the resulting
    :class:`~ampere.core.parameter.ParameterMapping`. Values flow down by
    calling :meth:`~ampere.core.parameter.ParameterMapping.distribute` at each
    level. No mapping is ever discarded, so no binding is ever lost.

The associativity hazard §12.4 names is *dropping* an inner merge's bindings by
re-merging its ``merged`` set and throwing the mapping away. Re-distributing
instead cannot lose a binding: it only re-derives one, one level down. Three
levels exist, and no more:

1. :class:`~ampere.core.transform.Instrument`, over its steps' labels, giving
   ``calibrate.scale``;
2. :class:`Dataset`, over :data:`INSTRUMENT_COMPONENT`,
   :data:`LIKELIHOOD_COMPONENT` and :data:`LATENT_COMPONENT`, giving
   ``instrument.calibrate.scale``;
3. :class:`FittingProblem`, over the model labels, the dataset labels and
   :data:`SHARED_COMPONENT`, giving ``sed.instrument.calibrate.scale``.

The instrument level already exists — ``transformations.md`` §14 built it — so
the choice was never "nest or not" but "how many levels, and who re-distributes".
The rationale, the alternative (a single flat merge over every leaf) and what a
reversal would cost are written out in ``docs/design/contracts/inference.md``
§4; this docstring records the rule, not the argument.

The lifecycle, stated once
--------------------------
``transformations.md`` §14 asks this contract to own *when*
:func:`~ampere.core.transform.negotiate` and
:meth:`~ampere.core.transform.Model.compile_for` are called, and
``likelihoods.md`` §16 asks it to call
:meth:`~ampere.core.likelihood.Likelihood.check_alignment` and
:meth:`~ampere.core.likelihood.Likelihood.check_engine`. All of it happens once,
in :meth:`FittingProblem.__init__`, in this order:

1. **Bind** each dataset to its model.
2. **Negotiate** — :func:`~ampere.core.transform.negotiate` over the instruments
   reading each model, giving that model's per-channel requirements.
3. **Compile** — ``model.compile_for(requirements)``; the returned model is the
   one every later evaluation uses.
4. **Merge** — one :meth:`~ampere.core.parameter.ParameterSet.merge` over the
   compiled models, the datasets and ``shared``, with the ties.
5. **Validate** — evaluate the compiled model once at a reference θ, push the
   result through every instrument and call ``check_alignment`` on each dataset,
   which is where a mis-shaped chain, a unit mismatch and an unimplemented
   latent combination are refused.

Nothing in the hot loop re-negotiates, re-compiles or re-merges at the problem
level. (An :class:`~ampere.core.transform.Instrument` still re-merges its own
steps per call, by W1.5's deliberate choice; see ``inference.md`` §11.)

Everything here is backend-neutral: numpy, ``astropy.units`` and stdlib only
(``architecture.md`` §3-4). The narrative spec, whose every example runs as a
doctest, is ``docs/design/contracts/inference.md``.

The simple path, end to end:

>>> import numpy as np, astropy.units as u, scipy.stats as st
>>> from ampere.core import Model, Parameter, Spectrum
>>> class Line(Model):
...     def __init__(self, wavelength):
...         self.register_buffer("wavelength", wavelength, unit=u.um)
...         self.register_parameter(Parameter("slope", st.norm(1.0, 1.0)))
...     def evaluate(self, **values):
...         ctx = self.context(values)
...         return Spectrum(ctx["wavelength"] * u.um, ctx["slope"] * ctx["wavelength"] * u.Jy)
>>> observed = Spectrum(
...     [1.0, 2.0, 3.0] * u.um, [2.0, 4.0, 6.0] * u.Jy, uncertainty=[0.1, 0.1, 0.1] * u.Jy
... )
>>> problem = FittingProblem(Line(np.array([1.0, 2.0, 3.0])), [Dataset(observed)])
>>> problem.parameters.free_names
('model.slope',)
>>> round(problem.log_likelihood({"model.slope": 2.0}), 6)
4.15094
>>> problem.capabilities
Capabilities(differentiable=False, batchable=False, device='cpu', backend='reference')
"""

from __future__ import annotations

import collections
import contextlib
import dataclasses
import enum
import inspect
import math
import pickle
import types
import warnings
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any, Literal, Protocol, cast, overload, runtime_checkable

import numpy as np

from .encoding import sample_coordinates
from .exceptions import (
    CompositionError,
    DatasetError,
    LikelihoodError,
    LoweringError,
    LoweringFallbackWarning,
    TransformationError,
)
from .foreign import (
    ForeignFunction,
    WalkNotes,
    functions_held_fixed,
    held_foreign_functions,
    model_foreign_functions,
    underivable_functions,
    warn_walk,
)
from .likelihood import (
    DTYPE,
    GaussianFamily,
    IndependentNoise,
    LatentDeclaration,
    Likelihood,
    Marginalisation,
    NoiseModel,
    align_by_identity,
    identity_aligned,
)
from .parameter import (
    SEPARATOR,
    HierarchicalPrior,
    Parameter,
    ParameterMapping,
    ParameterSet,
    Population,
    Tie,
    Value,
    log_density,
)
from .results_schema import FunctionSamples, ModelResult
from .rng import SEED_BYTES
from .rng import generator as _generator
from .realisation import realise, sample_observations_of, simulate_batched_of
from .settings import AmpereContextFallbackWarning
from .simulate import (
    BatchedPrediction,
    ChunkHook,
    ChunkSharder,
    ContextPrior,
    ExecutionFailure,
    Executor,
    ObservationContext,
    ProcessExecutor,
    SerialExecutor,
    SimulationBatch,
    chunk_bounds,
    worker_shared,
)
from .transform import Instrument, Model, negotiate

if TYPE_CHECKING:  # pragma: no cover - typing only
    from .likelihood import JointGaussianProcessNoise

__all__ = [
    "DEFAULT_FAILURE_HISTORY",
    "INSTRUMENT_COMPONENT",
    "LATENT_COMPONENT",
    "LATENT_NAME",
    "LIKELIHOOD_COMPONENT",
    "MODEL_COMPONENT",
    "SHARED_COMPONENT",
    "Capabilities",
    "Capable",
    "Dataset",
    "DatasetCollection",
    "Evaluation",
    "Failure",
    "FailureReason",
    "FittingProblem",
    "Simulation",
    "declared_capabilities",
    "foreign_holders",
    "foreign_parts",
    "part_name",
]

ArrayLike = Any

#: Component label under which a :class:`Dataset` merges its instrument's
#: parameters. A *role* name, not the instrument's own label: the instrument's
#: label already defaults to its channel name, which is also the commonest
#: dataset label, so using it here would produce ``sed.sed.calibrate.scale``.
INSTRUMENT_COMPONENT = "instrument"

#: Component label for the dataset's likelihood parameters (the family's and the
#: noise model's, which :class:`~ampere.core.likelihood.Likelihood` already
#: holds in one flat set).
LIKELIHOOD_COMPONENT = "likelihood"

#: Component label for a latent-GP declaration, present only when the
#: family/noise combination actually needs one for *these* data.
LATENT_COMPONENT = "latent"

#: Local name of the whitened latent block within :data:`LATENT_COMPONENT`, so
#: the merged name reads ``spectrum.latent.z``.
LATENT_NAME = "z"

#: Default component label for a :class:`FittingProblem`'s single model.
MODEL_COMPONENT = "model"

#: Default component label for a :class:`DatasetCollection`'s shared parameters.
SHARED_COMPONENT = "shared"

#: How many recent :class:`Failure` records a :class:`FittingProblem` keeps.
#: Bounded, because a long run can propose millions of unscoreable points and a
#: diagnostic must not become a memory leak; the *counts*
#: (:attr:`FittingProblem.failure_counts`) are unbounded and are what a driver
#: should report.
DEFAULT_FAILURE_HISTORY = 64


def _mask_of(container: FunctionSamples) -> np.ndarray | None:
    """A container's mask as a flat boolean array, or ``None`` if it has none."""
    if container.mask is None:
        return None
    return np.asarray(container.mask, dtype=bool).ravel()


def _masks_equal(left: np.ndarray | None, right: np.ndarray | None) -> bool:
    """Compare two masks, treating ``None`` and an all-False mask as the same."""
    if left is None and right is None:
        return True
    if left is None:
        return not bool(np.any(right))
    if right is None:
        return not bool(np.any(left))
    return left.shape == right.shape and bool(np.array_equal(left, right))


def _empty_mapping() -> Mapping[str, Any]:
    """A fresh immutable empty mapping — a dataclass default 3.11 accepts."""
    return types.MappingProxyType({})


def _draw_dtype(observed: FunctionSamples, predicted: FunctionSamples) -> np.dtype[Any]:
    """The dtype an observation draw is assembled in (*W3.14*).

    ``float64`` for every real container — the one this module assumed until
    :class:`~ampere.core.ComplexGaussianFamily` acquired a ``sample`` — and
    ``complex128`` when either side of the pair is complex. Both sides are
    consulted rather than only the observed container because a complex family
    predicts complex values, and casting them down to float would not fail
    loudly: numpy *warns* and discards the imaginary part, so the drawn
    visibilities would be the real projection of the model with nothing said.
    ``Likelihood.check_alignment`` has already refused a complex container
    under a real family, so the wider of the two is always the family's own.
    """
    for container in (observed, predicted):
        if np.asarray(container.values).dtype.kind == "c":
            return np.dtype(np.complex128)
    return np.dtype(DTYPE)


def _check_label(name: object, kind: str) -> str:
    """Labels become merge components, so they must be bare identifiers."""
    if not isinstance(name, str) or not name.isidentifier():
        raise DatasetError(
            f"{kind} {name!r} is not usable: it must be a valid Python identifier, because it "
            f"becomes a component label in the joint parameter space and merged names are "
            f"{SEPARATOR!r}-separated identifiers."
        )
    return name


# ---------------------------------------------------------------------------
# Capability flags
# ---------------------------------------------------------------------------


@runtime_checkable
class Capable(Protocol):
    """What a model or transformation declares about how it can be run.

    ``DEVELOPMENT_PLAN.md`` §4.5 lists ``differentiable``, ``batchable`` and
    ``device`` as the fitting problem's capability flags. They are properties of
    the *pieces*, not of the problem: a problem is differentiable exactly when
    everything a gradient would have to pass through is.

    **Promoted into W1.5's ABCs at the freeze** (ruled 2026-09-03,
    ``inference.md`` §19.6): :class:`~ampere.core.transform.Model` and
    :class:`~ampere.core.transform.Transformation` carry the three as class
    attributes with the conservative defaults ``False``, ``False`` and
    ``"cpu"`` — the reference path's honest answers, reproducing the earlier
    ``getattr`` semantics exactly — so every piece a problem composes now
    declares them, silence included, and
    :func:`declared_capabilities` reads the attributes directly. Phase 2's
    torch and jax backends override them on their own subclasses; this
    Protocol remains the statement of the surface for anything duck-typed
    into :attr:`Dataset.capability_parts`.

    **A fourth flag joined them at W2.12** (decided by Fable 2026-09-07,
    ``DEVELOPMENT_PLAN.md`` §4.5): ``BACKEND``, the name of the rung of the
    capability ladder this piece runs on. It behaves exactly like ``DEVICE``
    — every part must agree, and disagreement is a configuration mistake
    rather than something ampere silently repairs — and it is what makes
    ``ampere_backend`` in a run's provenance a fact about the problem rather
    than a declaration by whoever constructed the engine.
    """

    #: Whether a gradient can be taken through this object's evaluation.
    DIFFERENTIABLE: bool
    #: Whether it evaluates a batch of parameter vectors in one call.
    BATCHABLE: bool
    #: Device its arrays live on: ``"cpu"``, ``"cuda"``, ``"cuda:0"``, ...
    DEVICE: str
    #: Backend that supplies it: ``"reference"``, ``"torch"``, ``"jax"``, ...
    #: One name per backend — the same string keys ``lowering.md`` §12.8's
    #: registry and ids the conformance fixtures.
    BACKEND: str


@dataclasses.dataclass(frozen=True)
class Capabilities:
    """What an engine may assume about a :class:`FittingProblem`.

    ``DEVELOPMENT_PLAN.md`` §4.5's flags, in one immutable record so that
    an engine driver takes them as a unit and a run's provenance records them as
    one.

    Attributes
    ----------
    differentiable
        Whether ``log_prob`` admits a gradient, i.e. whether NUTS/HMC and
        gradient-based VI or optimisation can run. Consumed by
        :meth:`~ampere.core.likelihood.Likelihood.check_engine`, which refuses a
        gradient-free engine a latent-variable likelihood.
    batchable
        Whether ``log_prob`` accepts a stack of parameter vectors and returns a
        stack of values. Ampere's reference path does not; a backend that does
        unlocks vectorised ensemble samplers and batched SBI budgets.
    device
        Where the arrays live. ``"cpu"`` on the reference path, always.
    backend
        Which rung of the capability ladder supplies the pieces:
        ``"reference"``, and in Phase 2 ``"torch"`` or ``"jax"``. **One name
        per backend, everywhere** — the same string keys ``lowering.md``
        §12.8's registry and ids the conformance fixtures, so a run's
        ``ampere_backend`` and a registered lowering's ``backend`` are
        comparable without a translation table.

    Examples
    --------
    >>> Capabilities()
    Capabilities(differentiable=False, batchable=False, device='cpu', backend='reference')
    """

    differentiable: bool = False
    batchable: bool = False
    device: str = "cpu"
    backend: str = "reference"

    def __post_init__(self) -> None:
        object.__setattr__(self, "differentiable", bool(self.differentiable))
        object.__setattr__(self, "batchable", bool(self.batchable))
        if not isinstance(self.device, str) or not self.device:
            raise DatasetError(f"a device must be a non-empty string, got {self.device!r}")
        if not isinstance(self.backend, str) or not self.backend:
            raise DatasetError(f"a backend must be a non-empty string, got {self.backend!r}")

    def to_dict(self) -> dict[str, Any]:
        """A plain-data form for a run's provenance attrs (W1.8)."""
        return dataclasses.asdict(self)


#: The backend name every piece inherits by silence — the ``BACKEND`` default
#: on :class:`Capable`'s implementers and on :class:`Capabilities` itself. It is
#: load-bearing in one place beyond the default: :func:`foreign_parts` uses it to
#: tell "this piece is plain Python and says so" apart from "this piece belongs
#: to a different array library", which is the whole of W3.8's structural check.
_SILENT_BACKEND = "reference"


def part_name(part: object) -> str:
    """A composed piece's fully qualified class name, for messages and provenance.

    Qualified rather than bare, because the bare name is *not* discriminating
    where it matters most: ``ampere.core.kernels.Matern32`` and
    ``ampere.backends.torch.gp.Matern32`` are both ``Matern32``, and a refusal
    reading "Matern32: Matern32" would tell a user nothing about which of the
    two they had composed by mistake (W3.8).

    >>> part_name(Capabilities())
    'ampere.core.dataset.Capabilities'
    """
    kind = type(part)
    module = getattr(kind, "__module__", "")
    qualname = getattr(kind, "__qualname__", kind.__name__)
    return f"{module}.{qualname}" if module else str(qualname)


def _noise_holders(noise: NoiseModel, prefix: str = "") -> dict[str, object]:
    """A noise model and the pieces it computes with, each under its own name."""
    named = {name: getattr(noise, name, None) for name in ("solver", "kernel", "coupling")}
    parts = {f"{prefix}{name}": part for name, part in named.items() if part is not None}
    return {**parts, (f"{prefix}noise" if prefix else ""): noise}


def foreign_holders(dataset: Dataset) -> dict[str, object]:
    """Everything of *dataset*'s that may hold a foreign function, by where it sits (W8.20).

    The roots :func:`~ampere.core.foreign.held_foreign_functions` walks from: the
    instrument steps by label, the noise model with its solver and kernel, the
    family, and the instrument and likelihood themselves. Wider than
    :attr:`Dataset.capability_parts` by the last three, which declare no flags.
    """
    likelihood = dataset.likelihood
    return {
        **{f"instrument.{step.label}": step for step in dataset.instrument.steps},
        **_noise_holders(likelihood.noise, "likelihood."),
        "likelihood.family": likelihood.family,
        "likelihood": likelihood,
        "instrument": dataset.instrument,
    }


def foreign_parts(parts: Sequence[object]) -> tuple[object, ...]:
    """The pieces of *parts* that do not belong to the backend the rest declare.

    **W3.8** (ruled by Peter 2026-09-08 on W2.4 slice 3's carried finding). The
    check is deliberately **structural** — a part whose ``BACKEND`` is not the
    problem's — rather than a list of the pieces known to be substitutable, so
    that it keeps telling the truth as core grows ``sample`` implementations and
    backends grow native twins: a part stops being foreign on the day it declares
    the backend, and nothing here has to be edited.

    "The problem's backend" needs resolving before the question can be asked, and
    it is resolved by the one asymmetry that is real: ``"reference"`` is the name
    every piece inherits by **silence**, so it cannot identify a problem whose
    other pieces have deliberately declared a native one. A piece that says only
    ``"reference"`` inside an otherwise native problem is exactly the pure-Python
    piece — a tabulated kernel, a legacy callback — the opt-in exists for.

    So: if the parts declare exactly one backend other than ``"reference"``, that
    one is the problem's and everything declaring ``"reference"`` is foreign. If
    they declare two or more, there is no foreign/native split to find — a torch
    piece beside a jax piece is a plain configuration mistake and no opt-in
    resolves it — and this returns nothing, leaving
    :func:`declared_capabilities` to refuse.

    >>> class Torch:
    ...     DIFFERENTIABLE, BATCHABLE, DEVICE, BACKEND = True, True, "cpu", "torch"
    >>> class Python:
    ...     DIFFERENTIABLE, BATCHABLE, DEVICE, BACKEND = False, False, "cpu", "reference"
    >>> [part_name(part) for part in foreign_parts([Torch(), Python()])]
    ['ampere.core.dataset.Python']
    >>> foreign_parts([Torch(), Torch()])
    ()
    >>> class Jax:
    ...     DIFFERENTIABLE, BATCHABLE, DEVICE, BACKEND = True, True, "cpu", "jax"
    >>> foreign_parts([Torch(), Jax(), Python()])
    ()
    """
    # ``getattr`` rather than a bare attribute here, unlike
    # :func:`declared_capabilities`, which requires the declaration and says so.
    # This one is reached from :attr:`FittingProblem.foreign_parts`, which a
    # run's provenance asks of *every* problem -- including one whose parts were
    # never aggregated because the caller passed ``capabilities=``. Raising
    # there would turn a silent part into a failure at emission time, long after
    # the composition that could have been fixed.
    declared = {str(getattr(part, "BACKEND", _SILENT_BACKEND)) for part in parts}
    native = declared - {_SILENT_BACKEND}
    if len(native) != 1:
        return ()
    name = next(iter(native))
    return tuple(part for part in parts if str(getattr(part, "BACKEND", _SILENT_BACKEND)) != name)


def declared_capabilities(
    parts: Sequence[object], *, allow_foreign_parts: bool = False
) -> Capabilities:
    """The capabilities of a whole, from what its parts declare.

    Conjunctive by construction, and deliberately so: a chain is differentiable
    only if *every* link is, because one black-box step is enough to stop a
    gradient. An empty collection of parts is **not** differentiable — ``all([])``
    is ``True``, and silently promising gradients for a problem with nothing in
    it is precisely the silent-capability-upgrade this architecture forbids.

    The flags are read directly (ruled 2026-09-03, ``inference.md`` §19.6):
    :class:`~ampere.core.transform.Model` and
    :class:`~ampere.core.transform.Transformation` carry ``DIFFERENTIABLE``,
    ``BATCHABLE``, ``DEVICE`` and — since W2.12 — ``BACKEND`` as class
    attributes with the conservative defaults, so every part a problem
    composes declares them — a duck-typed part must too (:class:`Capable` is
    the surface).

    ``BACKEND`` aggregates by the **device rule** rather than the conjunctive
    one, because it is an identity and not a promise: there is no
    conservative answer to "half of this problem is torch and half is jax".

    Parameters
    ----------
    parts
        The models and transformations a gradient would have to pass through —
        and, since W2.13, the noise model and GP solver, and since W3.8 the
        kernel.
    allow_foreign_parts
        Accept a piece whose ``BACKEND`` is not the problem's, instead of
        refusing the composition (**W3.8**, ruled by Peter 2026-09-08). The
        resulting record is **never** ``differentiable``, whatever the parts
        declare: that is the whole price of the opt-in, and stating it here
        rather than leaving it to the conjunction is deliberate — a foreign
        piece that declared ``DIFFERENTIABLE = True`` (a jax kernel inside a
        torch problem, say) would otherwise buy back a gradient that does not
        exist. See :func:`foreign_parts` for how "the problem's backend" is
        resolved, and :class:`FittingProblem` for the flag that reaches here.

    Raises
    ------
    DatasetError
        If the parts declare more than one device, or more than one backend.
        Ampere will not choose either for you: moving arrays between devices
        silently is how a run becomes mysteriously slow, and converting them
        between array libraries silently is how a run loses its gradients.
        ``allow_foreign_parts=True`` lifts the second refusal, and only where
        there is a single native backend to be foreign *to*.

    Examples
    --------
    >>> class Native:
    ...     DIFFERENTIABLE = True
    ...     BATCHABLE = True
    ...     DEVICE = "cuda"
    ...     BACKEND = "torch"
    >>> declared_capabilities([Native(), Native()])
    Capabilities(differentiable=True, batchable=True, device='cuda', backend='torch')

    One conservative part withdraws the whole conjunctive claim — the ABCs'
    defaults are ``False``/``False``/``"cpu"``/``"reference"``, so a subclass
    that stays silent inherits the reference answers rather than promising
    anything — and a CPU part beside a GPU one is a device disagreement rather
    than a quiet round trip:

    >>> class NativeOnCpu:
    ...     DIFFERENTIABLE = True
    ...     BATCHABLE = True
    ...     DEVICE = "cpu"
    ...     BACKEND = "reference"
    >>> class SilentOnCpu:
    ...     DIFFERENTIABLE = False
    ...     BATCHABLE = False
    ...     DEVICE = "cpu"
    ...     BACKEND = "reference"
    >>> declared_capabilities([NativeOnCpu(), SilentOnCpu()])
    Capabilities(differentiable=False, batchable=False, device='cpu', backend='reference')
    >>> declared_capabilities([])
    Capabilities(differentiable=False, batchable=False, device='cpu', backend='reference')
    >>> declared_capabilities([Native(), SilentOnCpu()])
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.DatasetError: the pieces of this problem declare different devices...

    A backend disagreement is refused the same way, and for the sharper
    reason: ampere does not convert arrays between libraries on the user's
    behalf, so a mixed problem would otherwise fail two steps later inside a
    backend, or silently drop the gradients it was assembled to provide.

    >>> class TorchOnCpu:
    ...     DIFFERENTIABLE = True
    ...     BATCHABLE = True
    ...     DEVICE = "cpu"
    ...     BACKEND = "torch"
    >>> declared_capabilities([TorchOnCpu(), SilentOnCpu()])
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.DatasetError: the pieces of this problem declare different backends...

    **W3.8's opt-in** accepts that composition instead, for the one case a
    native problem cannot express — a piece that exists only in Python — and
    charges it the gradient, which is what the piece could never have supplied:

    >>> declared_capabilities([TorchOnCpu(), SilentOnCpu()], allow_foreign_parts=True)
    Capabilities(differentiable=False, batchable=False, device='cpu', backend='torch')

    It resolves a foreign/native split, never a native/native one, so a torch
    piece beside a jax piece is refused with or without it:

    >>> class JaxOnCpu:
    ...     DIFFERENTIABLE = True
    ...     BATCHABLE = True
    ...     DEVICE = "cpu"
    ...     BACKEND = "jax"
    >>> declared_capabilities([TorchOnCpu(), JaxOnCpu()], allow_foreign_parts=True)
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.DatasetError: the pieces of this problem declare different backends...
    """
    if not parts:
        return Capabilities()
    flagged = cast("Sequence[Any]", parts)  # the capability flags are read by name
    devices = {str(part.DEVICE) for part in flagged}
    if len(devices) > 1:
        raise DatasetError(
            f"the pieces of this problem declare different devices {sorted(devices)}. Ampere does "
            f"not move arrays between devices on your behalf — that turns a configuration mistake "
            f"into a silent performance collapse. Put every model and transformation on one "
            f"device, or pass capabilities=Capabilities(device=...) to state which one is meant."
        )
    backends = {str(part.BACKEND) for part in flagged}
    foreign = foreign_parts(parts) if allow_foreign_parts else ()
    if len(backends) > 1 and not foreign:
        # Name the offending pieces by *qualified* class, grouped by the
        # backend each declares. W2.13 widened the parts to include noise
        # models and GP solvers and W3.8 the kernel, so the commonest way to
        # reach this message is now a native problem left with an
        # ampere.core piece -- which the old wording, about "models and
        # transformations", did not help anyone find, and which the old bare
        # class names could not even distinguish (ampere.core.Matern32 and
        # ampere.backends.torch.Matern32 are both "Matern32").
        culprits = "; ".join(
            f"{name}: "
            + ", ".join(sorted({part_name(part) for part in flagged if str(part.BACKEND) == name}))
            for name in sorted(backends)
        )
        opt_in = (
            ""
            if allow_foreign_parts
            else (
                " If one of these is a piece that exists only in Python — a tabulated kernel, a "
                "legacy callback — and the fit is gradient-free, "
                "FittingProblem(..., allow_foreign_parts=True) accepts it and declares the "
                "problem non-differentiable, which is the truth."
            )
        )
        unresolved = (
            (
                " allow_foreign_parts=True does not resolve this one: it tells a native problem's "
                "plain-Python pieces from its native ones, and two native backends have no such "
                "split."
            )
            if allow_foreign_parts
            else ""
        )
        raise DatasetError(
            f"the pieces of this problem declare different backends {sorted(backends)} "
            f"({culprits}). Ampere does not convert arrays between libraries on your behalf — a "
            f"mixed problem is a configuration mistake that would otherwise fail two steps later "
            f"inside a backend, or silently drop gradients. Build every model, transformation, "
            f"noise model, GP solver and kernel on one backend, or pass "
            f"capabilities=Capabilities(backend=...) to state which one is meant."
            f"{opt_in}{unresolved}"
        )
    if foreign:
        native = (set(backends) - {_SILENT_BACKEND}).pop()
        return Capabilities(
            # Never differentiable, whatever the parts declare: the gradient is
            # exactly what a foreign part cannot carry, and the flag is the one
            # place the capability ladder tells an engine so (W3.8).
            differentiable=False,
            batchable=all(bool(part.BATCHABLE) for part in flagged),
            device=devices.pop(),
            backend=native,
        )
    return Capabilities(
        # W8.20: a host callable with no derivative, however deep a piece holds it,
        # withdraws the piece's own claim.
        differentiable=all(
            bool(part.DIFFERENTIABLE) and not underivable_functions({"": part}, notes=WalkNotes())
            for part in flagged
        ),
        batchable=all(bool(part.BATCHABLE) for part in flagged),
        device=devices.pop(),
        backend=backends.pop(),
    )


# ---------------------------------------------------------------------------
# Failure signalling
# ---------------------------------------------------------------------------


class FailureReason(enum.StrEnum):
    """Why a point could not be scored.

    ``DEVELOPMENT_PLAN.md`` §4.5 requires ``log_prob`` to return ``-inf`` *with a
    recorded reason*, and the reason is only useful if it is a fixed vocabulary:
    a free-text message cannot be counted, and "37 % of your proposals failed,
    all of them ``non_positive_definite``" is the sentence a user needs. A
    :class:`enum.StrEnum`, so the code serialises into provenance attrs as
    itself.
    """

    #: The model raised while computing its ``ModelResult``. The classic
    #: external-simulator crash.
    MODEL_FAILED = "model_failed"
    #: A transformation in the instrument chain raised.
    INSTRUMENT_FAILED = "instrument_failed"
    #: The predicted container held NaN or inf on a sample the mask retains —
    #: §4.5's "external simulators ... return NaNs", caught by the likelihood
    #: and classified here.
    NON_FINITE_PREDICTION = "non_finite_prediction"
    #: The likelihood raised: a covariance that will not factorise, a kernel
    #: hyperparameter outside its support, a non-positive rate. This is the
    #: conversion ``likelihoods.md`` §16 hands to this contract.
    LIKELIHOOD_FAILED = "likelihood_failed"
    #: The likelihood returned NaN. Distinct from ``-inf``, which is a perfectly
    #: good answer meaning "impossible", and from an exception.
    NON_FINITE_LOG_LIKELIHOOD = "non_finite_log_likelihood"
    #: The draw never ran to completion: a per-simulation timeout expired, or
    #: the worker process running it died (W3.1). Its own code, not folded into
    #: ``MODEL_FAILED``, because "the simulator said no" and "the executor lost
    #: the simulator" call for different remedies — a wider prior in the first
    #: case, a longer timeout or a fixed cluster in the second — and a single
    #: count could not tell a user which they had.
    EXECUTION_FAILED = "execution_failed"


@dataclasses.dataclass(frozen=True)
class Failure:
    """A recorded reason a point could not be scored.

    Deliberately a plain-data record and not the exception: it is kept in a
    history, counted, and written into a run's provenance, all of which want
    something small, picklable and comparable. The exception's *type name* is
    kept because it is what distinguishes an ampere contract failure from a
    user simulator's own error class; the traceback is not, because the same
    failure will happen thousands of times.

    Examples
    --------
    >>> failure = Failure(FailureReason.MODEL_FAILED, "the RT code exited 1", where="sed")
    >>> failure.reason
    <FailureReason.MODEL_FAILED: 'model_failed'>
    >>> failure.to_dict()["reason"]
    'model_failed'
    """

    reason: FailureReason
    message: str
    where: str = ""
    exception_type: str = ""
    values: Mapping[str, float] = dataclasses.field(default_factory=_empty_mapping)

    def __post_init__(self) -> None:
        object.__setattr__(self, "values", types.MappingProxyType(dict(self.values)))

    def to_dict(self) -> dict[str, Any]:
        """A JSON-compatible form for a run's provenance attrs (W1.8)."""
        return {
            "reason": str(self.reason),
            "message": self.message,
            "where": self.where,
            "exception_type": self.exception_type,
            "values": dict(self.values),
        }

    def __str__(self) -> str:
        where = f" [{self.where}]" if self.where else ""
        at = ""
        if self.values:
            at = " at " + ", ".join(f"{k}={v:.6g}" for k, v in sorted(self.values.items()))
        return f"{self.reason}{where}: {self.message}{at}"


def _scalars(values: Mapping[str, Value] | None) -> dict[str, float]:
    """The scalar entries of a routed component's values.

    Recorded on a :class:`Failure` so that "which hyperparameters broke the
    Cholesky?" is answerable from the failure record itself. Arrays are
    deliberately excluded: a latent block of 10⁵ values kept on each of a
    bounded history's entries would be a memory leak wearing a diagnostic's
    clothes, and it is the scalars — an amplitude, a length-scale, a rate — that
    localise this class of failure.
    """
    if not values:
        return {}
    found: dict[str, float] = {}
    for name, value in values.items():
        array = np.asarray(value)
        if array.ndim == 0 and array.dtype.kind in "fiub":
            found[name] = float(array)
    return found


def _failure_from(
    reason: FailureReason,
    error: BaseException,
    where: str,
    values: Mapping[str, Value] | None = None,
) -> Failure:
    return Failure(
        reason=reason,
        message=str(error).replace("\n", " "),
        where=where,
        exception_type=type(error).__name__,
        values=_scalars(values),
    )


@dataclasses.dataclass(frozen=True)
class Evaluation:
    """Everything one call to :meth:`FittingProblem.evaluate` produced.

    ``log_prob`` alone is a float, and a float cannot carry the reason it is
    ``-inf``. This record is how §4.5's "with a recorded reason" is delivered
    without changing ``log_prob``'s signature, and it is also what W1.8 stores
    per posterior draw (``DEVELOPMENT_PLAN.md`` §4.6 asks every run to keep
    per-sample ``log_likelihood`` and ``log_prior``).

    Attributes
    ----------
    log_prior
        The joint log prior. ``-inf`` outside the support.
    log_likelihood
        The joint log likelihood, or **NaN** when it was not evaluated because
        the prior had already ruled the point out. NaN rather than ``-inf``
        because "not evaluated" and "impossible" are different statements, and
        an importance-reweighting consumer (design horizon (b)) must be able to
        tell them apart.
    log_prob
        ``log_prior + log_likelihood``, or ``-inf``.
    contributions
        Per-dataset log-likelihood, by dataset label — the natural input to
        "which dataset is driving this fit?". Empty when the point was rejected
        by the prior, and **partial** when a dataset failed: it holds the
        datasets scored before the failure, in collection order, which is what
        localises the failure alongside :attr:`failure`'s own ``where``.
    failure
        Why the point could not be scored, or ``None``. A point rejected by the
        prior has **no** failure: zero prior mass is an answer, not an error.
    """

    log_prior: float
    log_likelihood: float
    log_prob: float
    contributions: Mapping[str, float] = dataclasses.field(default_factory=_empty_mapping)
    failure: Failure | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "contributions", types.MappingProxyType(dict(self.contributions)))

    @property
    def failed(self) -> bool:
        """Whether a failure was recorded (not merely that ``log_prob`` is ``-inf``)."""
        return self.failure is not None

    def __repr__(self) -> str:
        bits = f"log_prob={self.log_prob:.6g}, log_prior={self.log_prior:.6g}"
        if self.failure is not None:
            return f"<Evaluation {bits}, failed: {self.failure}>"
        return f"<Evaluation {bits}, log_likelihood={self.log_likelihood:.6g}>"


@dataclasses.dataclass(frozen=True)
class Simulation:
    """One draw of the forward model: ``(θ, x)``, or a flagged failure.

    ``DEVELOPMENT_PLAN.md`` §4.5 asks for ``simulate(params) -> data`` and that
    "``simulate`` failures are flagged so SBI can reject-and-record rather than
    train on garbage". Flagging, not raising, is the point: a simulation budget
    of 10⁴ draws with a 2 % crash rate should produce 9 800 usable pairs and a
    count, not stop at the first crash.

    Attributes
    ----------
    parameters
        The θ this simulation used, as merged names. Present even for a failure,
        because a rejected θ is itself information about the prior.
    theta
        The same θ as the flat free-parameter vector, in
        :attr:`FittingProblem.parameters` order — what an SBI package wants.
    results
        The raw :class:`~ampere.core.results_schema.ModelResult` per model
        label. The ``(θ, ModelResult)`` pair design horizon (c) wants for
        emulator training sets.
    predicted
        The noise-free prediction per dataset label, after the instrument chain.
    observations
        Noisy draws per dataset label, or ``None`` when ``observe=False``.
    context
        **W5.10**: the observation context this draw was made under -- the
        sigma pattern a :class:`~ampere.core.simulate.ContextPrior` drew and
        the small record saying what it drew -- or ``None`` for a budget
        simulated at the observation's own uncertainties. Recorded on the
        draw rather than only on the batch because a context is *per
        simulation*: two draws of one chunk have two contexts, and a training
        set that could only say which prior produced a budget could not say
        which noise level produced a row.
    failure
        Why the simulation could not be completed, or ``None``.
    """

    parameters: Mapping[str, Value]
    theta: np.ndarray
    results: Mapping[str, ModelResult] = dataclasses.field(default_factory=_empty_mapping)
    predicted: Mapping[str, FunctionSamples] = dataclasses.field(default_factory=_empty_mapping)
    observations: Mapping[str, FunctionSamples] | None = None
    context: ObservationContext | None = None
    failure: Failure | None = None

    def __post_init__(self) -> None:
        set_ = object.__setattr__
        set_(self, "parameters", types.MappingProxyType(dict(self.parameters)))
        set_(self, "results", types.MappingProxyType(dict(self.results)))
        set_(self, "predicted", types.MappingProxyType(dict(self.predicted)))
        if self.observations is not None:
            set_(self, "observations", types.MappingProxyType(dict(self.observations)))
        # Copy before freezing: setflags on the array we were handed would make
        # the *caller's* array read-only as a side effect of constructing this.
        theta = np.array(self.theta, dtype=DTYPE, copy=True)
        theta.setflags(write=False)
        set_(self, "theta", theta)

    @property
    def failed(self) -> bool:
        """Whether this draw should be rejected rather than trained on."""
        return self.failure is not None

    def __repr__(self) -> str:
        if self.failure is not None:
            return f"<Simulation failed: {self.failure}>"
        drawn = "" if self.observations is None else ", observed"
        context = "" if self.context is None else ", in context"
        return f"<Simulation {len(self.predicted)} dataset(s){drawn}{context}>"


# ---------------------------------------------------------------------------
# Dataset
# ---------------------------------------------------------------------------


class Dataset:
    """One observation, the instrument that predicts it, the likelihood that scores it.

    The unit ``DEVELOPMENT_PLAN.md`` §4.5 composes a fitting problem out of, and
    the smallest object that can answer "how well does this prediction match
    *these* data?". It deliberately holds **no model**: the commonest joint fit
    in ampere's target scope is one physical model observed by several
    instruments, so a model inside a dataset would either be duplicated or
    shared by object identity — and shared-by-identity is exactly
    ``prior_art.md`` Tension 1's gammapy footgun. A dataset names its model with
    a *string* instead (:attr:`model`), the same way its instrument names its
    channel.

    Parameters
    ----------
    observed
        The data. Any :class:`~ampere.core.results_schema.FunctionSamples`
        subclass — a ``Spectrum``, a set of ``PhotometricPoints``, a
        ``VisibilitySet``.
    instrument
        The chain mapping a model channel to a prediction of *these* data.
        Defaults to a pure channel binding on
        :data:`~ampere.core.results_schema.DEFAULT_CHANNEL`, kind-checked
        against ``observed`` — so a model that already produces the observable
        needs no instrument at all. **The caller builds the instrument from
        the observed container's own coordinates** where a step reproduces
        them (a Fourier step's (u, v) buffer, a resampler's target grid):
        ``check_alignment`` compares axes exactly, and coordinates recomputed
        from first principles differ in their last bits (W1.11 gap I-2's
        rule, ``transformations.md`` §10).
    likelihood
        Defaults to an i.i.d. Gaussian
        (:class:`~ampere.core.likelihood.GaussianFamily` with
        :class:`~ampere.core.likelihood.IndependentNoise`), which is what the
        container's own ``uncertainty`` means.
    label
        Component label for this dataset's parameters in a joint fit. Defaults
        to the instrument's label, which itself defaults to the channel name.
    model
        Which model of a multi-model problem this dataset observes. ``None``
        means "the only one", and a problem with several models refuses a
        dataset that does not say.
    latent_name
        Local name of the whitened latent block, when the likelihood needs one.
    meta
        Free-form metadata; carried, never interpreted.

    Raises
    ------
    DatasetError
        If the instrument chain cannot produce the observed container's kind —
        caught here, at composition, rather than as a shape error inside a
        likelihood thousands of samples later.

    Examples
    --------
    >>> import numpy as np, astropy.units as u, scipy.stats as st
    >>> from ampere.core import GaussianProcessNoise, Likelihood, Matern32, Spectrum
    >>> observed = Spectrum(
    ...     [1.0, 2.0, 3.0] * u.um, [2.0, 4.0, 6.0] * u.Jy, uncertainty=[0.1] * 3 * u.Jy
    ... )
    >>> plain = Dataset(observed, label="spectrum")
    >>> plain.parameters.names
    ()
    >>> flexible = Dataset(
    ...     observed,
    ...     likelihood=Likelihood(
    ...         GaussianFamily(),
    ...         GaussianProcessNoise(Matern32(st.loguniform(1e-3, 1e1), st.loguniform(0.1, 10.0))),
    ...     ),
    ...     label="spectrum",
    ... )
    >>> flexible.parameters.free_names
    ('likelihood.amplitude', 'likelihood.length_scale')
    """

    def __init__(
        self,
        observed: FunctionSamples,
        instrument: Instrument | None = None,
        likelihood: Likelihood | None = None,
        *,
        label: str | None = None,
        model: str | None = None,
        latent_name: str = LATENT_NAME,
        meta: Mapping[str, Any] | None = None,
    ) -> None:
        if not isinstance(observed, FunctionSamples):
            raise DatasetError(
                f"a Dataset is built from an observed container, got {type(observed).__name__}. "
                f"Observed data use the same kinds a model produces (Spectrum, "
                f"PhotometricPoints, VisibilitySet, ...) — results_schema.md §16."
            )
        self.observed = observed

        if instrument is None:
            # An implicit pure-binding instrument takes the dataset's own
            # label when one is given: the instrument label is how a user
            # identifies which instrument constrained what (ruled 2026-09-03,
            # transformations.md §15 Q4), and for an instrument the dataset
            # itself conjured, the dataset's label is that identity — so two
            # labelled datasets on one channel stay composable without the
            # user naming instruments nobody wrote.
            instrument = Instrument(
                input_kind=type(observed), label=None if label is None else str(label)
            )
        if not isinstance(instrument, Instrument):
            raise DatasetError(
                f"a Dataset's instrument must be an Instrument, got {type(instrument).__name__}. "
                f"A bare Transformation becomes one with Instrument([step])."
            )
        # A dataset is a composed object, so its instrument is frozen here
        # (ruled 2026-09-03, transformations.md §15 Q5): the per-log_prob
        # re-merge disappears from the hot loop, and a step reconfigured after
        # composition is refused at the next use rather than silently ignored.
        self.instrument = instrument.freeze()

        if likelihood is None:
            likelihood = Likelihood(GaussianFamily(), IndependentNoise())
        if not isinstance(likelihood, Likelihood):
            raise DatasetError(
                f"a Dataset's likelihood must be a Likelihood, got {type(likelihood).__name__}."
            )
        self.likelihood = likelihood

        self.label = _check_label(instrument.label if label is None else label, "dataset label")
        self.model = None if model is None else _check_label(model, "model reference")
        self.meta: Mapping[str, Any] = types.MappingProxyType(dict(meta) if meta else {})

        self._check_output_kind()
        self._latent = self._declare_latent(latent_name)
        self._mapping = ParameterSet.merge(self._components())
        # The effective mask, resolved once (Peter's W1.6 §17 Q2 ruling). All
        # three are None until check_alignment has seen a predicted container.
        self._predicted_mask: np.ndarray | None = None
        self._effective_mask: np.ndarray | None = None
        self._retained_reference: int | None = None

    # -- composition-time checks ---------------------------------------------

    def _check_output_kind(self) -> None:
        produced = self.instrument.output_kind
        if not isinstance(self.observed, produced):
            raise DatasetError(
                f"dataset {self.label!r}: the instrument chain produces "
                f"{produced.__name__} but the observed data are "
                f"{type(self.observed).__name__}. A likelihood compares like with like, so the "
                f"chain must end in the observed container's own kind — add the step that "
                f"produces one (synthetic photometry turns a Spectrum into PhotometricPoints), "
                f"or bind a channel that already holds it."
            )

    def _declare_latent(self, latent_name: str) -> LatentDeclaration | None:
        """The latent block this likelihood needs *for these data*, if any.

        Asked through
        :meth:`~ampere.core.likelihood.Likelihood.marginalisation_for` rather
        than the conservative
        :attr:`~ampere.core.likelihood.Likelihood.marginalisation` property,
        because ``likelihoods.md`` §9's rule is that masking beats censoring: a
        limit on a masked sample must not conjure a latent block, and must not
        cost the fit its choice of engine.

        The size is the number of samples the *observed* mask retains. The
        predicted container may mask more (a transformation is free to), so the
        count is verified against the real thing during
        :meth:`FittingProblem` validation, where a predicted template exists.
        """
        if self.likelihood.marginalisation_for(self.observed) is not Marginalisation.LATENT:
            return None
        return self.likelihood.latent_declaration(self.observed.n_valid, latent_name)

    def _components(self) -> dict[str, ParameterSet | ParameterMapping]:
        # The instrument joins as its mapping, not its merged set (lossless
        # nesting, ruled 2026-09-02): the dataset's bindings then compose down
        # to the instrument's steps, so an inner shared_as collapse stays
        # visible at every level above. This also snapshots the instrument's
        # mapping once, here — the nesting rule's freeze point.
        components: dict[str, ParameterSet | ParameterMapping] = {
            INSTRUMENT_COMPONENT: self.instrument.mapping,
            LIKELIHOOD_COMPONENT: self.likelihood.parameters,
        }
        if self._latent is not None:
            components[LATENT_COMPONENT] = self._latent.as_parameter_set()
        return components

    # -- declarations ---------------------------------------------------------

    @property
    def channel(self) -> str:
        """The model channel this dataset's instrument binds."""
        return self.instrument.channel

    @property
    def latent(self) -> LatentDeclaration | None:
        """The latent-GP declaration these data need, or ``None``."""
        return self._latent

    @property
    def mapping(self) -> ParameterMapping:
        """This dataset's own merge: instrument, likelihood and latent.

        Computed **once**, at construction, and retained — the nesting rule.
        A dataset is a composed object: construction freezes its instrument
        (``Instrument.freeze()``, ruled 2026-09-03), so reconfiguring one of
        its steps afterwards (``promote_buffer``, say) is refused at the next
        use rather than silently ignored. Build the dataset after configuring
        its pieces.
        """
        return self._mapping

    @property
    def parameters(self) -> ParameterSet:
        """The merged set an enclosing problem takes as one component.

        Names are qualified one level: ``instrument.calibrate.scale``,
        ``likelihood.amplitude``, ``latent.z``.
        """
        return self._mapping.merged

    @property
    def capability_parts(self) -> tuple[object, ...]:
        """The objects whose capability declarations this dataset depends on.

        The instrument steps, and — **since W2.13** (ruled 2026-09-07,
        ``inference.md`` §10a, fold-in 7) — the likelihood's own parts: its
        noise model, its GP solver when a GP is declared, and — **since W3.8**
        (ruled 2026-09-08) — that GP's kernel. Before the first widening a
        problem could report ``backend="jax"`` and ``differentiable=True``
        while its GP solve factorised in scipy; before the second it could do
        the same while its *covariance* was built in numpy and converted, which
        detaches the graph just as thoroughly. The flags now cover the whole of
        what one evaluation passes through.
        """
        return (*self.instrument.steps, *self.likelihood.capability_parts)

    @property
    def effective_mask(self) -> np.ndarray | None:
        """Which samples this dataset excludes, resolved once at construction.

        The union of the observed and predicted containers' masks, as a boolean
        array that is ``True`` where a sample is **excluded**; ``None`` when
        nothing is excluded, which is the common case and lets a caller skip
        the indexing entirely.

        Public since **W2.13** (ruled 2026-09-07, fold-in 9). It was private,
        and both backend tracks reached past the underscore for it anyway,
        because a native path needs exactly this: the mask is resolved at
        composition and is evaluation-invariant by declaration
        (:meth:`_resolve_mask` explains why that is contract rather than
        optimisation), so which samples are retained is a constant a
        differentiable log-density can close over rather than a value it must
        recompute inside the trace.

        Returns
        -------
        numpy.ndarray or None
            Read-only. A copy is returned rather than the stored array, so a
            caller cannot make the effective mask mutable state.
        """
        if self._effective_mask is None:
            return None
        mask = np.array(self._effective_mask, dtype=bool)
        mask.flags.writeable = False
        return mask

    # -- evaluation -----------------------------------------------------------

    def route(self, values: Mapping[str, Value] | ArrayLike) -> dict[str, dict[str, Value]]:
        """Split this dataset's values into its instrument, likelihood and latent halves.

        *values* are keyed by this dataset's **own** merged names
        (``likelihood.amplitude``), which is exactly what the enclosing
        problem's ``distribute`` hands over.
        """
        return self._mapping.distribute(self._mapping.merged.complete(values))

    def predict(
        self,
        result: ModelResult,
        values: Mapping[str, Value] | ArrayLike | None = None,
        *,
        routed: Mapping[str, Mapping[str, Value]] | None = None,
    ) -> FunctionSamples:
        """Push *result* through the instrument chain to predicted-data space.

        Separated from :meth:`log_likelihood` because the predicted container is
        wanted on its own: by :meth:`FittingProblem.simulate`, by the
        posterior-predictive and residual diagnostics of ``diagnostics.md``
        family B, and by the failure classifier, which needs to know whether a
        likelihood failed because the *prediction* was NaN.

        *routed* is this dataset's values already split by :meth:`route`. A
        caller that scores as well as predicts should route once and pass it to
        both, rather than paying for ``complete`` and ``distribute`` twice per
        evaluation — which, with a latent block of 10⁵ values, is two full-array
        copies on the path this contract is sized for.
        """
        split = self._split(values, routed)
        instrument_values = split.get(INSTRUMENT_COMPONENT) or None
        predicted = self.instrument(result, instrument_values)
        if not isinstance(predicted, FunctionSamples):  # pragma: no cover - Instrument checks it
            raise TransformationError(
                f"instrument {self.instrument.label!r} produced {predicted!r}, not a container."
            )
        return predicted

    def log_likelihood_of(
        self,
        predicted: FunctionSamples,
        values: Mapping[str, Value] | ArrayLike | None = None,
        *,
        routed: Mapping[str, Mapping[str, Value]] | None = None,
    ) -> float:
        """Score an already-computed prediction against the observed data.

        The prediction is handed to the likelihood carrying the **resolved**
        effective mask (:meth:`_resolve_mask`), so the likelihood's own mask
        union is an identity rather than a recomputation, and a
        parameter-dependent mask is refused here rather than silently changing
        which data are being fitted.
        """
        resolved_predicted = self._masked_pair(predicted)
        split = self._split(values, routed)
        latent = None
        if self._latent is not None:
            latent = np.asarray(split[LATENT_COMPONENT][self._latent.parameter.name])
        return float(
            self.likelihood.log_prob(
                resolved_predicted,
                self.observed,
                split.get(LIKELIHOOD_COMPONENT),
                latent=latent,
            )
        )

    def _censored_after_masking(self, retain: np.ndarray | None = None) -> bool:
        """Whether any limit survives the mask.

        With no *retain*, the observed container's own mask answers — the
        composition-time reading :meth:`_declare_latent` needs, before any
        prediction exists. A caller holding a prediction passes the
        **effective** inclusion indicator (the observed-and-predicted union
        ``likelihoods.md`` §8 defines), so a limit a prediction-side mask
        excludes does not count — masking beats censoring for the union too.
        (The asymmetry was found at the freeze's adversarial review:
        ``log_prob`` excised such a limit while ``draw_observation`` still
        refused because of it.)
        """
        censoring = self.likelihood.censoring
        if censoring is None:
            return False
        censoring.check_against(self.observed)
        included = (
            np.asarray(self.observed.valid).ravel()
            if retain is None
            else np.asarray(retain, dtype=bool).ravel()
        )
        return bool(np.any(np.asarray(censoring.kinds)[included] != 0))

    def _split(
        self,
        values: Mapping[str, Value] | ArrayLike | None,
        routed: Mapping[str, Mapping[str, Value]] | None,
    ) -> Mapping[str, Mapping[str, Value]]:
        if routed is not None:
            return routed
        return {} if values is None else self.route(values)

    def _resolve_mask(self, predicted: FunctionSamples) -> None:
        """Take the union of the observed and predicted masks — **once**.

        Peter's ruling on ``likelihoods.md`` §17 Q2: the effective mask is the
        ``Dataset``'s to resolve at construction, not the ``Likelihood``'s to
        recompute on every call. Two things follow, and both are contract, not
        optimisation.

        **The effective mask is evaluation-invariant.** A transformation whose
        output mask depends on parameter values is *unsupported*, and
        :meth:`_masked_pair` refuses one loudly rather than letting it through.
        That is not fussiness: a mask-controlling nuisance parameter has a free
        maximum at "mask everything", because ``Likelihood.log_prob`` scores a
        fully masked pair as exactly ``0.0`` — which beats every finite
        log-likelihood the dataset could otherwise contribute. Measured on a
        three-sample toy before this check existed, the joint ``log_prob`` rose
        from -255.1 to -9.2 as the mask closed, with no failure recorded: a
        sampler would have driven the data out of its own fit and converged
        happily on a posterior informed by nothing.

        **The latent block's size is fixed here too**, which the ruling makes
        explicit rather than implicit: ``latent_declaration(n)`` takes the
        retained count, and the retained count is now a construction-time
        constant by declaration.
        """
        self._predicted_mask = _mask_of(predicted)
        excluded = ~(np.asarray(self.observed.valid).ravel() & np.asarray(predicted.valid).ravel())
        self._effective_mask = excluded if bool(np.any(excluded)) else None
        self._retained_reference = int(np.count_nonzero(~excluded))

    def _masked_pair(self, predicted: FunctionSamples) -> FunctionSamples:
        """*predicted* carrying the resolved effective mask, invariance checked.

        The union having been taken once, this stamps the answer onto the
        prediction so that ``Likelihood``'s own ``weights()`` product becomes an
        identity rather than a recomputed union. The check comes first: stamping
        without it would *hide* a parameter-dependent mask instead of refusing
        it.
        """
        if self._retained_reference is None:
            return predicted
        current = _mask_of(predicted)
        if not _masks_equal(current, self._predicted_mask):
            now = 0 if current is None else int(np.count_nonzero(current))
            before = (
                0 if self._predicted_mask is None else int(np.count_nonzero(self._predicted_mask))
            )
            raise LikelihoodError(
                f"dataset {self.label!r}: the instrument chain produced a different mask at this "
                f"parameter vector than when the problem was composed ({now} sample(s) excluded, "
                f"was {before}). The effective mask is evaluation-invariant by declaration "
                f"(inference.md §8): a log-likelihood over one subset of the data is not "
                f"comparable with one over another, and because a fully masked dataset scores "
                f"exactly 0.0, 'mask everything' would be a free maximum a sampler will find. "
                f"Mask the affected samples on the observed container instead, so the set is "
                f"fixed before the run starts."
            )
        if _masks_equal(self._effective_mask, current):
            return predicted
        # The effective mask is flat; a gridded container wants it on its axes.
        mask = self._effective_mask
        if mask is not None:
            mask = mask.reshape(np.shape(predicted.values))
        return predicted.with_values(predicted.values, mask=mask)

    def log_likelihood(
        self, result: ModelResult, values: Mapping[str, Value] | ArrayLike | None = None
    ) -> float:
        """log p(observed | model result, parameters) for this dataset alone.

        Raises rather than returning ``-inf`` on a failure: converting a
        :class:`~ampere.core.exceptions.LikelihoodError` into §4.5's
        ``-inf``-with-a-reason is :class:`FittingProblem`'s job, because only
        the problem has somewhere to record the reason.
        """
        return self.log_likelihood_of(self.predict(result, values), values)

    def observed_coordinates(self) -> dict[str, Any]:
        """The observed container's own coordinates, per axis name.

        Build a resampling or response step from *these*, not from a
        recomputed grid.
        :meth:`~ampere.core.likelihood.Likelihood.check_alignment` compares the
        predicted and observed axes for **equality**, and two grids that agree
        to nine decimal places are not equal — so a step that recreates the
        observed wavelengths with ``np.linspace`` fails composition, correctly
        but confusingly. Handing the step the container's own array makes the
        comparison trivially true and removes a whole class of near-miss.

        Returned as :class:`~astropy.units.Quantity` per axis (a bare array
        where the axis has no unit), which is what a container constructor and a
        transformation's buffer both want.
        """
        return {axis.name: axis.quantity() for axis in self.observed.axes}

    def leaf_sites(self, name: str) -> tuple[str, ...]:
        """Every leaf this dataset's merged parameter *name* actually feeds.

        A thin wrapper since lossless nesting landed (ruled 2026-09-02): the
        dataset's mapping holds the instrument's mapping as an inner
        component, so :meth:`ParameterMapping.sites_of` already composes to
        the leaves — this method just renders the paths. The composition uses
        the instrument mapping *snapshotted at construction* (the nesting
        rule's freeze point), so a step reconfigured afterwards is not picked
        up, consistently with everything else about a built dataset.
        """
        return tuple(
            f"{binding.component}{SEPARATOR}{binding.local_name}"
            for binding in self._mapping.sites_of(name)
        )

    # -- composition-time obligations -----------------------------------------

    def check_alignment(self, predicted: FunctionSamples) -> None:
        """``likelihoods.md`` §16's obligation, discharged.

        Calls :meth:`~ampere.core.likelihood.Likelihood.check_alignment` — the
        O(N) pass that belongs once, at composition — and then verifies the
        latent block against the mask the *predicted* container actually
        carries. Not optional: it is where an unimplemented latent combination
        is refused, so skipping it silently accepts a problem that cannot be
        evaluated.

        A kind declaring an :attr:`~ampere.core.FunctionSamples.IDENTITY` —
        :class:`~ampere.core.PhotometricPoints` by filter name (W7.15),
        :class:`~ampere.core.LineFluxes` by transition label (W7.9) — aligns by
        it: the observed container is replaced, once, by its re-keying onto the
        chain's labels and coordinates
        (:func:`~ampere.core.likelihood.align_by_identity`), so every consumer
        of :attr:`observed` sees the step's own axis.
        """
        if identity_aligned(predicted, self.observed):
            self.observed = align_by_identity(
                predicted,
                self.observed,
                censored=self.likelihood.censoring is not None,
                covariance=self.likelihood.noise.fixed_covariance is not None,
            )
        self.likelihood.check_alignment(predicted, self.observed)
        self._resolve_mask(predicted)
        retained = self._retained_reference or 0
        if self._latent is None:
            return
        if retained != self._latent.size:
            raise DatasetError(
                f"dataset {self.label!r} declared {self._latent.size} latent value(s) from the "
                f"observed mask, but only {retained} sample(s) survive the union of the observed "
                f"and predicted masks. A latent-GP formulation has exactly one latent value per "
                f"retained sample, so the sampler dimension would not match the likelihood. The "
                f"usual cause is a transformation that masks samples the data do not; mask them "
                f"on the observed container too, so the count is fixed before the run starts."
            )

    def retained(self, predicted: FunctionSamples) -> int:
        """How many samples survive the union of the observed and predicted masks.

        The mask convention is ``likelihoods.md`` §8's, restated rather than
        reimplemented: a sample counts only if *both* containers call it valid.
        """
        weights = (
            np.asarray(self.observed.weights()).ravel() * np.asarray(predicted.weights()).ravel()
        )
        return int(np.count_nonzero(weights > 0.0))

    def check_engine(self, *, differentiable: bool, engine: str = "this engine") -> None:
        """Refuse an engine that cannot deliver this likelihood's marginalisation.

        Passes ``observed=`` — which ``likelihoods.md`` §16 marks as
        load-bearing — so a censored sample the mask excludes is not counted
        against a gradient-free engine.
        """
        self.likelihood.check_engine(
            differentiable=differentiable, engine=engine, observed=self.observed
        )

    # -- simulation -----------------------------------------------------------

    def draw_observation(
        self,
        predicted: FunctionSamples,
        values: Mapping[str, Value] | ArrayLike | None,
        rng: np.random.Generator,
        *,
        sigma: ArrayLike | None = None,
    ) -> FunctionSamples:
        """Draw one noisy realisation of *predicted* under this dataset's likelihood.

        Delegated to :meth:`LikelihoodFamily.sample` (ruled 2026-09-02,
        ``inference.md`` §19 R3), which is the generative counterpart of
        ``log_prob`` and receives the same :class:`NoiseParams` the likelihood
        scores with — so a fitted ``scale`` or ``jitter``, a GP kernel and the
        solver's own stabiliser are all in the draw exactly as they are in the
        density. :class:`GaussianFamily` implements it for both noise models; a
        family that does not implement it refuses **specifically**, naming the
        override a user should provide for an exotic observation process.

        Masked samples keep the observed container's own values: they carry zero
        information and are excluded from every likelihood, so drawing noise for
        them would be inventing data. A censoring declaration blocks a draw only
        when a limit **survives the mask** — ``likelihoods.md`` §9's rule that
        masking beats censoring, applied here as it already is in
        :meth:`_declare_latent`, so that one class does not give two answers to
        one question.

        Parameters
        ----------
        sigma
            **W5.10**: one draw's observation context, as a sigma array of the
            observed container's shape in its value unit. The whole of this
            argument's effect is that the observed container is replaced, for
            this draw, by one carrying *sigma* — so the ``NoiseParams`` every
            family's ``sample`` receives are built from it and the returned
            container carries it. That is what makes a context draw a draw at
            a different noise *level*, rather than a draw at the observed
            level rescaled afterwards; and because the returned container
            carries its own sigma, the encoding's per-row ``log_sigma`` column
            (``encoding.md`` §3) shows the network which context it is looking
            at, with no layout change at all.
        """
        family = self.likelihood.family
        noise = self.likelihood.noise
        observed = self.observed if sigma is None else self.contextual_observed(sigma)
        routed = {} if values is None else self.route(values)
        resolved = routed.get(LIKELIHOOD_COMPONENT, {})
        retain = self.retained_mask(predicted)
        # Checked against the *effective* mask, prediction side included, so a
        # limit the union excludes does not block the draw — the same answer
        # log_prob's excision gives (masking beats censoring, likelihoods.md §9).
        if self._censored_after_masking(retain):
            raise DatasetError(
                f"dataset {self.label!r}: a censoring declaration on retained samples blocks "
                f"observation drawing — a limit is part of the observation process, and applying "
                f"the censoring operator to a draw is not implemented. Use "
                f"simulate(observe=False) and draw your own observations from the predicted "
                f"containers."
            )
        dtype = _draw_dtype(observed, predicted)
        drawn = np.array(np.asarray(observed.values).ravel(), dtype=dtype, copy=True)
        if not np.any(retain):
            return observed.with_values(drawn.reshape(observed.shape))

        coordinates = sample_coordinates(observed)[retain]
        realisation = np.asarray(predicted.values, dtype=dtype).ravel()[retain]
        # The NoiseParams are built from the noiseless prediction *before* noise
        # is added (ruled 2026-09-03, X-1 point 4): a prediction-dependent noise
        # scales with the true curve — the standard generative reading — and the
        # draw is then consistent with the density that will score it.
        params = noise.noise_params(
            observed,
            retain,
            resolved,
            predicted=realisation,
            coordinates=coordinates,
            latent=self._whitened_latent(routed),
        )
        try:
            realisation = family.sample(realisation, params, rng)
        except LikelihoodError as error:
            raise DatasetError(f"dataset {self.label!r}: {error}") from error
        drawn[retain] = np.asarray(realisation, dtype=dtype)
        return observed.with_values(drawn.reshape(observed.shape))

    def contextual_observed(self, sigma: ArrayLike) -> FunctionSamples:
        """This dataset's observed container with *sigma* in place of its own (**W5.10**).

        The whole of what an observation context does to a dataset, in one
        method, so that the substitution is one rule rather than one per
        caller. :meth:`~ampere.core.results_schema.FunctionSamples.with_values`
        is the constructor, so the axes, the unit, the mask, the extra
        coordinates and the metadata are the observation's own and only the
        uncertainties move; a shape that does not match the observation is
        refused **by name**, because a context that does not fit the dataset
        it is for is a mistake in the context prior rather than something to
        broadcast quietly.
        """
        observed = self.observed
        array = np.asarray(sigma, dtype=float)
        if array.shape != observed.shape:
            raise DatasetError(
                f"dataset {self.label!r}: the observation context supplies a sigma array of "
                f"shape {array.shape} and this dataset's observed container has shape "
                f"{observed.shape}. A context's sigma stands in for the observation's own, so "
                f"it has to have the observation's shape."
            )
        return observed.with_values(observed.values, uncertainty=array, mask=observed.mask)

    def _whitened_latent(self, routed: Mapping[str, Mapping[str, Value]]) -> np.ndarray | None:
        """The whitened ``z`` this dataset's θ carries, or ``None`` (*W3.14*).

        The generative half of what :meth:`log_likelihood_of` already does on
        the scoring side. A latent-consuming family (``CONSUMES_LATENT_GP``)
        must draw at the rate its own ``log_prob`` scores, so the ``f = L(θ) z``
        the two of them use has to come from the **same** ``z`` — the one in θ.
        Read it here and hand it to ``noise_params``, which owns the whitening
        transform, and a ``simulate(observe=True)`` draw is a draw from the
        joint model rather than from a model whose latent block θ records and
        the data then ignore.

        ``None`` when the dataset declares no latent block, and also when the
        caller passed no values at all; a family that wants a latent and is
        given none draws its own marginal realisation, which is
        :meth:`~ampere.core.GaussianFamily.sample`'s GP branch's rule applied
        one family along.
        """
        if self._latent is None:
            return None
        block = routed.get(LATENT_COMPONENT)
        if not block:
            return None
        whitened = block.get(self._latent.parameter.name)
        return None if whitened is None else np.asarray(whitened, dtype=DTYPE)

    def retained_mask(self, predicted: FunctionSamples) -> np.ndarray:
        """Which samples a draw covers: the observed-and-predicted union, as a mask.

        The one place :meth:`draw_observation` computes ``retain``, exposed
        (W3.1 slice 2) because the native sampling path needs the *same* answer
        for a whole chunk. Public rather than duplicated for the reason
        ``Dataset.effective_mask`` was made public at W2.13: a rule written
        twice is a rule that eventually differs, and this one decides which
        samples are inventing data.
        """
        weights = (
            np.asarray(self.observed.weights()).ravel() * np.asarray(predicted.weights()).ravel()
        )
        return weights > 0.0

    def place_observation(
        self,
        predicted: FunctionSamples,
        realisation: np.ndarray,
        *,
        sigma: ArrayLike | None = None,
    ) -> FunctionSamples:
        """:meth:`draw_observation`'s second half, given a draw made elsewhere.

        Added at W3.1 slice 2 for the native sampling path: a backend draws the
        retained values in its own arithmetic, and this is what turns them back
        into the observed container — **by the same rules**, which is the whole
        reason it is one method here rather than a second placement written on
        each backend. Masked samples keep the observed container's own values
        (``inference.md`` §13: they carry zero information, so drawing noise for
        them would be inventing data), and a censoring declaration that survives
        the mask refuses exactly as it does on the numpy path, because a limit
        is part of the observation process and applying the censoring operator
        to a draw is not implemented on any backend.

        *sigma* is :meth:`draw_observation`'s argument of the same name
        (**W5.29**): the draw's observation context, so the placed container
        carries the sigma the backend drew it at, exactly as the loop's does.
        """
        observed = self.observed if sigma is None else self.contextual_observed(sigma)
        retain = self.retained_mask(predicted)
        if self._censored_after_masking(retain):
            raise DatasetError(
                f"dataset {self.label!r}: a censoring declaration on retained samples blocks "
                f"observation drawing — a limit is part of the observation process, and applying "
                f"the censoring operator to a draw is not implemented. Use "
                f"simulate(observe=False) and draw your own observations from the predicted "
                f"containers."
            )
        dtype = _draw_dtype(observed, predicted)
        drawn = np.array(np.asarray(observed.values).ravel(), dtype=dtype, copy=True)
        values = np.asarray(realisation, dtype=dtype).ravel()
        expected = int(np.count_nonzero(retain))
        if values.size != expected:
            raise DatasetError(
                f"dataset {self.label!r}: a natively drawn observation carries {values.size} "
                f"value(s) for {expected} retained sample(s). A draw covers the samples the "
                f"observed and predicted masks both retain, and nothing else."
            )
        drawn[retain] = values
        return observed.with_values(drawn.reshape(observed.shape))

    def __repr__(self) -> str:
        latent = "" if self._latent is None else f", {self._latent.size} latent"
        return (
            f"<Dataset {self.label!r}: {type(self.observed).__name__}"
            f"[{self.observed.n_samples}] on channel {self.channel!r}, "
            f"{self.parameters.free_size} free parameter(s){latent}>"
        )


# ---------------------------------------------------------------------------
# DatasetCollection
# ---------------------------------------------------------------------------


class DatasetCollection(Mapping[str, Dataset]):
    """Several datasets fitted jointly, and the parameters they share.

    A :class:`collections.abc.Mapping` from label to :class:`Dataset`, so
    ``len``, iteration, ``in``, ``keys``/``values``/``items`` and ``.get`` all
    behave as expected.

    It owns two things and no more. The **joint log-likelihood is a sum** — the
    datasets are conditionally independent given the parameters, which is what
    makes a joint fit a joint fit and is the one modelling assumption this class
    makes. And the **labels namespace the joint parameter space**: each dataset
    becomes one component of the enclosing problem's merge, so two
    independently written instruments may both call their nuisance ``scale``
    without colliding.

    It deliberately does **not** own the ties. A tie may name a model site as
    easily as a dataset one, so it belongs at the only level that can see every
    site: :class:`FittingProblem`.

    Parameters
    ----------
    datasets
        A mapping of label to dataset, or an iterable of datasets (each
        contributing its own :attr:`Dataset.label`).
    shared
        The hyperprior extension point: a :class:`~ampere.core.parameter.
        ParameterSet` joining the merge as one further top-level component. Use
        it for population hyperparameters — declared here, then tied to the
        per-dataset sites that use them, or built from a
        :class:`~ampere.core.parameter.Plate`. See ``inference.md`` §9 for what
        this can and cannot express.
    shared_label
        Component label for *shared*.

    Examples
    --------
    >>> import astropy.units as u
    >>> from ampere.core import PhotometricPoints, Spectrum
    >>> sed = PhotometricPoints(
    ...     ["W1", "W2"], [3.4, 4.6] * u.um, [1.0, 2.0] * u.Jy, uncertainty=[0.1] * 2 * u.Jy
    ... )
    >>> spectrum = Spectrum(
    ...     [10.0, 11.0, 12.0] * u.um, [3.0, 3.5, 4.0] * u.Jy, uncertainty=[0.2] * 3 * u.Jy
    ... )
    >>> datasets = DatasetCollection(
    ...     {"sed": Dataset(sed, model="star"), "spectrum": Dataset(spectrum, model="star")}
    ... )
    >>> list(datasets)
    ['sed', 'spectrum']
    >>> sorted(datasets.components())
    ['sed', 'spectrum']
    """

    __slots__ = (
        "_datasets",
        "_group_of",
        "_joint",
        "_populations",
        "_shared",
        "_shared_label",
    )

    def __init__(
        self,
        datasets: Mapping[str, Dataset] | Iterable[Dataset],
        *,
        joint: Mapping[str, NoiseModel] | None = None,
        shared: ParameterSet | None = None,
        shared_label: str = SHARED_COMPONENT,
        populations: Sequence[Population] = (),
    ) -> None:
        built: dict[str, Dataset] = {}
        pairs: Iterable[tuple[str, Dataset]]
        if isinstance(datasets, Mapping):
            pairs = cast("Mapping[str, Dataset]", datasets).items()
        elif isinstance(datasets, Dataset):
            raise DatasetError(
                "a DatasetCollection is built from several datasets; got a single Dataset. Wrap "
                "it in a list — [dataset] — or pass a mapping of label to dataset."
            )
        else:
            pairs = ((dataset.label, dataset) for dataset in datasets)
        for label, dataset in pairs:
            if not isinstance(dataset, Dataset):
                raise DatasetError(
                    f"a DatasetCollection holds Datasets, got {type(dataset).__name__} under "
                    f"label {label!r}."
                )
            checked = _check_label(label, "dataset label")
            if checked in built:
                # Loudly, and *before* the merge. Two component sets filed under
                # one key in a plain dict would silently discard the first, so
                # ParameterSet.merge's own collision detection would never fire
                # and one instrument's nuisance parameters would simply vanish
                # from the fit. This is not a hypothetical: Instrument.label
                # defaults to the channel name, so two catalogues observing one
                # SED channel collide *by default* unless one is named.
                hint = (
                    " Both labels came from an Instrument's own label, which itself defaults to "
                    "the channel name — so two instruments bound to one channel collide unless "
                    "you name them. Pass label='...' to the Dataset (or to the Instrument), or "
                    "build the collection from a mapping whose keys are the labels."
                    if dataset.label == checked
                    else ""
                )
                raise DatasetError(
                    f"two datasets are labelled {checked!r}. Labels are the component names of "
                    f"the joint parameter space, so they must be unique.{hint}"
                )
            built[checked] = dataset
        if not built:
            raise DatasetError(
                "a DatasetCollection needs at least one dataset; a fit with no data has no "
                "likelihood to evaluate."
            )
        self._datasets = built

        if shared is not None and not isinstance(shared, ParameterSet):
            raise DatasetError(
                f"a DatasetCollection's shared parameters must be a ParameterSet, got "
                f"{type(shared).__name__}. Build one from Parameters, or from Plates with "
                f"ParameterSet(plates=[...])."
            )
        self._shared = shared
        self._shared_label = _check_label(shared_label, "shared-parameter label")
        if shared is not None and self._shared_label in built:
            raise DatasetError(
                f"the shared parameters are labelled {self._shared_label!r}, which is also a "
                f"dataset label. Pass shared_label='...' to separate them."
            )
        self._joint, self._group_of = self._register_joint(joint)
        for population in populations:
            if not isinstance(population, Population):
                raise DatasetError(
                    f"a DatasetCollection's populations must be Population instances, got "
                    f"{type(population).__name__}."
                )
        self._populations = tuple(populations)

    # -- a plate of datasets (W5.12) -----------------------------------------

    @classmethod
    def plate(
        cls,
        name: str,
        datasets: Mapping[str, Dataset] | Iterable[Dataset],
        *,
        members: Sequence[Parameter] = (),
        hyperpriors: Sequence[Parameter] = (),
        over: Sequence[str] | None = None,
        within: str | None = None,
        layout: str = "plate",
        label: str | None = None,
        **kwargs: Any,
    ) -> DatasetCollection:
        """A collection of datasets fitted as one population (**W5.12**).

        ``inference.md`` §9's *plate of datasets* — the IFU sketch's gap 1,
        and limitation 17.6's named convenience. The N datasets are still
        built by the caller, because each carries its own observations; what
        this factory removes is the population wiring, which was otherwise N
        hand-written :class:`~ampere.core.parameter.PlateBinding`\\ s or N
        rewritten parameter sets.

        Parameters
        ----------
        name
            The population's name; see
            :class:`~ampere.core.parameter.Population`.
        datasets
            As for the constructor: a mapping of label to dataset, or an
            iterable of datasets. **Order is the plate order.**
        members, hyperpriors, layout, label
            Passed straight to :class:`~ampere.core.parameter.Population`.
        over
            The component labels the draws are routed to, in plate order. The
            default is each dataset's ``model`` label, because a population
            addresses its members by *bare* local name while a dataset's own
            parameters are qualified (``"likelihood.scale"``) — see the
            refusal in :meth:`~ampere.core.parameter.ParameterSet.merge`.
            Every dataset must then name a distinct model. An entry may be a
            qualified component path (**W7.1**), ``"d0.likelihood"``, which
            *within* writes for you.
        within
            A path inside **each dataset** (**W7.1**) — ``"likelihood"`` for
            the flexible likelihood's own parameters (a per-dataset GP
            amplitude under one shared prior), ``"instrument.calibrate"`` for
            one instrument step's (a per-dataset calibration scale under a
            fitted spread). The population's ``over`` entries are then
            ``f"{dataset_label}.{within}"``, in the collection's order (the
            plate order), so the members reach the datasets themselves and no
            model labels are needed. Refused together with *over*: the two
            are alternative ways of writing the same entries.
        **kwargs
            The constructor's other arguments (``joint``, ``shared``,
            ``shared_label``).
        """
        if within is not None and over is not None:
            raise DatasetError(
                f"DatasetCollection.plate({name!r}, ...) was given both over={list(over)!r} "
                f"and within={within!r}. within= writes the over entries from the dataset "
                f"labels (f'{{dataset}}.{within}'); pass one or the other."
            )
        collection = cls(datasets, **kwargs)
        if within is not None:
            if not isinstance(within, str) or not within:
                raise DatasetError(
                    f"DatasetCollection.plate({name!r}, ...): within= must be a non-empty path "
                    f"inside each dataset ('likelihood', 'instrument.calibrate'), got "
                    f"{within!r}."
                )
            over = [f"{dataset_label}.{within}" for dataset_label in collection]
        elif over is None:
            labels = collection.model_labels()
            if any(model_label is None for model_label in labels):
                unnamed = [
                    dataset_label
                    for dataset_label, model_label in zip(collection, labels, strict=True)
                    if model_label is None
                ]
                raise DatasetError(
                    f"DatasetCollection.plate({name!r}, ...) defaults the population's member "
                    f"components to each dataset's model, but dataset(s) {unnamed} name no "
                    f"model. Give each dataset model='...', or pass over=[...] naming the "
                    f"components explicitly."
                )
            named = [model_label for model_label in labels if model_label is not None]
            if len(set(named)) != len(named):
                raise DatasetError(
                    f"DatasetCollection.plate({name!r}, ...) defaults the population's member "
                    f"components to each dataset's model, but the datasets name only "
                    f"{len(set(named))} distinct model(s) between {len(named)} of them. A "
                    f"population keeps one draw per member, so each member needs its own "
                    f"component; pass over=[...] if the sharing is deliberate."
                )
            over = named
        # Set on the collection just built rather than building a second one:
        # ``joint`` noise groups are registered in ``__init__``, and running
        # that twice to learn the dataset order would register them twice.
        # Nothing else has seen this object yet.
        collection._populations = (
            Population(
                name,
                members=members,
                hyperpriors=hyperpriors,
                over=over,
                layout=layout,
                label=label,
            ),
        )
        return collection

    @property
    def populations(self) -> tuple[Population, ...]:
        """The :class:`~ampere.core.parameter.Population` declarations (W5.12).

        Carried here rather than applied here, for the reason
        :meth:`components` gives: this class never merges on a problem's
        behalf. :class:`FittingProblem` hands them to the one merge.
        """
        return self._populations

    # -- joint noise groups (W5.9) -------------------------------------------

    def _register_joint(
        self, joint: Mapping[str, NoiseModel] | None
    ) -> tuple[dict[str, JointGaussianProcessNoise], dict[str, str]]:
        """Check and record the joint noise groups, or return two empty mappings.

        Every rule that can be checked without a prediction is checked here,
        because a joint noise model is the one piece of this contract whose
        *composition* can be silently wrong: a group whose channels sit on two
        different grids, or carry two different diagonals, still evaluates —
        it simply evaluates a covariance that is not the one declared.
        """
        groups: dict[str, JointGaussianProcessNoise] = {}
        owner: dict[str, str] = {}
        if not joint:
            return groups, owner
        for label, declared in joint.items():
            checked = _check_label(label, "joint noise group label")
            if checked in self._datasets:
                raise DatasetError(
                    f"joint noise group {checked!r} is also a dataset label. A group is one "
                    f"further component of the joint parameter space and one further entry of "
                    f"contributions(), so the two namespaces are one; name the group "
                    f"differently."
                )
            if checked == self._shared_label and self._shared is not None:
                raise DatasetError(
                    f"joint noise group {checked!r} is also the shared-parameter label. Pass "
                    f"shared_label='...' or name the group differently."
                )
            if not isinstance(declared, NoiseModel) or not getattr(declared, "JOINT", False):
                raise DatasetError(
                    f"joint noise group {checked!r} holds {type(declared).__name__}, which is not "
                    f"a joint noise model (a NoiseModel declaring JOINT = True). "
                    f"JointGaussianProcessNoise is the one this contract ships; an ordinary "
                    f"noise model belongs on its dataset's own Likelihood."
                )
            # JOINT = True declares the interface JointGaussianProcessNoise ships.
            noise = cast("JointGaussianProcessNoise", declared)
            for member in noise.datasets:
                if member not in self._datasets:
                    raise DatasetError(
                        f"joint noise group {checked!r} spans dataset {member!r}, which is not "
                        f"in this collection ({list(self._datasets)})."
                    )
                if member in owner:
                    raise DatasetError(
                        f"dataset {member!r} is claimed by two joint noise groups, "
                        f"{owner[member]!r} and {checked!r}. A dataset's residual has one "
                        f"covariance; two groups over it would score it twice."
                    )
                owner[member] = checked
            noise.check_group(
                {member: self._datasets[member].observed for member in noise.datasets},
                {member: self._datasets[member].likelihood for member in noise.datasets},
                group=checked,
            )
            groups[checked] = noise
        return groups, owner

    @property
    def joint(self) -> Mapping[str, NoiseModel]:
        """The joint noise groups, by label. Empty for a collection that declares none."""
        return types.MappingProxyType(self._joint)

    def group_of(self, label: str) -> str | None:
        """Which joint noise group scores dataset *label*, or ``None`` if it scores itself."""
        return self._group_of.get(label)

    def contribution_labels(self) -> tuple[str, ...]:
        """The keys :meth:`contributions` returns, in order.

        Datasets that score themselves keep their own labels; a joint noise
        group replaces its members with **one** key, its own. This is
        ``inference.md`` §4's ``"joint"`` decomposition, and it is why this
        method exists rather than callers assuming ``tuple(self)``.
        """
        seen: list[str] = []
        for label in self._datasets:
            group = self._group_of.get(label)
            key = label if group is None else group
            if key not in seen:
                seen.append(key)
        return tuple(seen)

    # -- Mapping protocol -----------------------------------------------------

    def __getitem__(self, label: str) -> Dataset:
        try:
            return self._datasets[label]
        except KeyError:
            raise KeyError(
                f"no dataset labelled {label!r}; this collection holds {list(self._datasets)}."
            ) from None

    def __iter__(self) -> Iterator[str]:
        return iter(self._datasets)

    def __len__(self) -> int:
        return len(self._datasets)

    # -- declarations ---------------------------------------------------------

    @property
    def shared(self) -> ParameterSet | None:
        """The shared/hyperprior parameter set, if one was declared."""
        return self._shared

    @property
    def shared_label(self) -> str:
        """Component label of :attr:`shared`."""
        return self._shared_label

    def components(self) -> dict[str, ParameterSet | ParameterMapping]:
        """The component sets this collection contributes to the joint merge.

        Handed to :class:`FittingProblem`, which adds the models and performs
        the single merge. This class never merges on a problem's behalf: doing
        so would produce a mapping the problem then had to merge *again*, which
        is the associativity trap ``parameters.md`` §12.4 names.
        """
        components: dict[str, ParameterSet | ParameterMapping] = {
            label: dataset.mapping for label, dataset in self._datasets.items()
        }
        # W5.9: a joint noise group owns parameters no dataset owns -- the
        # kernel's, the coupling's, the group's shared scale and jitter -- so it
        # joins the merge as one further top-level component, exactly as
        # *shared* does and for the same reason.
        for label, noise in self._joint.items():
            components[label] = noise.parameters
        if self._shared is not None:
            components[self._shared_label] = self._shared
        return components

    @property
    def capability_parts(self) -> tuple[object, ...]:
        """Every object whose capability declarations the collection depends on."""
        return (
            tuple(part for dataset in self._datasets.values() for part in dataset.capability_parts)
            # W5.9: a joint noise group is a capability part of the collection
            # for the reason W2.13 made a noise model one of the dataset's --
            # a nominally native problem whose joint GP solve ran in numpy is
            # exactly what that widening exists to catch.
            + tuple(self._joint.values())
        )

    def model_labels(self) -> tuple[str | None, ...]:
        """The model each dataset names, in collection order (``None`` = unstated)."""
        return tuple(dataset.model for dataset in self._datasets.values())

    # -- evaluation -----------------------------------------------------------

    def contributions(
        self,
        results: Mapping[str, ModelResult],
        routed: Mapping[str, Mapping[str, Value]],
        *,
        models: Mapping[str, str] | None = None,
    ) -> dict[str, float]:
        """Each dataset's log-likelihood, by label.

        Raises on failure; :class:`FittingProblem` is where a failure becomes
        ``-inf`` with a recorded reason, because only the problem has a place to
        record it.

        Parameters
        ----------
        results
            The evaluated :class:`~ampere.core.results_schema.ModelResult` per
            model label.
        routed
            This collection's half of the problem's ``distribute`` output:
            dataset label to that dataset's own merged values.
        models
            Dataset label to model label. Defaults to each dataset's own
            :attr:`Dataset.model`.
        """
        contributions: dict[str, float] = {}
        predicted: dict[str, FunctionSamples] = {}
        for label, dataset in self._datasets.items():
            model_label = dataset.model if models is None else models[label]
            if model_label is None or model_label not in results:
                raise DatasetError(
                    f"dataset {label!r} names model {model_label!r}, which was not evaluated; "
                    f"the available results are {sorted(results)}."
                )
            prediction = dataset.predict(results[model_label], routed.get(label))
            if self._group_of.get(label) is None:
                contributions[label] = dataset.log_likelihood_of(prediction, routed.get(label))
            else:
                predicted[label] = prediction
        for group in self._joint:
            contributions[group] = self.group_log_likelihood(group, predicted, routed)
        return contributions

    def group_log_likelihood(
        self,
        group: str,
        predicted: Mapping[str, FunctionSamples],
        routed: Mapping[str, Mapping[str, Value]],
    ) -> float:
        """One joint noise group's log-likelihood — the ``T`` channels scored together.

        The term that replaces its members' separate ones. Everything the joint
        model needs is assembled here because this is the only level that holds
        all ``T`` datasets: the shared retained mask, the ``T`` residual
        vectors in the group's own channel order, the one diagonal they share,
        and the shared coordinate grid.
        """
        noise = self._joint[group]
        values = dict(routed.get(group, {}))
        retain = self._group_retained(group, predicted)
        if not np.any(retain):
            return 0.0
        first = self._datasets[noise.datasets[0]]
        residuals = [
            self._group_residual(label, predicted[label], retain) for label in noise.datasets
        ]
        # W5.24: every channel's own variances, as an (n, T) block. Equal
        # channels give T identical columns and the rotated path; unequal ones
        # the dense or reduced-rank route the bound solver names.
        variance = noise.variances(
            [self._datasets[label].observed for label in noise.datasets], retain, values
        )
        if variance is None:
            raise DatasetError(
                f"joint noise group {group!r} has no per-sample sigma: its channels' containers "
                f"carry no uncertainties and the group declares no jitter. Attach uncertainties, "
                f"or give the joint noise model a jitter."
            )
        coordinates = sample_coordinates(first.observed)[retain]
        return float(
            noise.log_prob(
                residuals,
                variance,
                coordinates,
                values,
                kernel=noise.kernel_for(first.observed),
            )
        )

    def _group_retained(self, group: str, predicted: Mapping[str, FunctionSamples]) -> np.ndarray:
        """The inclusion indicator every channel of *group* agrees on.

        A rotation mixes the channels sample by sample, so a sample retained in
        one channel and masked in another has no rotated value at all. The
        observed side is checked at composition; the *predicted* side is a
        transformation's to decide, so it is checked here — loudly, rather than
        by intersecting and quietly fitting a different set of data.
        """
        noise = self._joint[group]
        indicators: dict[str, np.ndarray] = {}
        for label in noise.datasets:
            dataset = self._datasets[label]
            if label not in predicted:
                raise DatasetError(
                    f"joint noise group {group!r} was not given a prediction for its channel "
                    f"{label!r}."
                )
            indicators[label] = dataset.retained_mask(dataset._masked_pair(predicted[label]))
        reference = indicators[noise.datasets[0]]
        for label, indicator in indicators.items():
            if not np.array_equal(indicator, reference):
                raise DatasetError(
                    f"joint noise group {group!r}: channel {label!r} retains "
                    f"{int(np.count_nonzero(indicator))} sample(s) and channel "
                    f"{noise.datasets[0]!r} retains {int(np.count_nonzero(reference))}. The "
                    f"rotation that decouples the channels mixes them sample by sample, so a "
                    f"sample the channels disagree about has no rotated value; mask it in every "
                    f"channel, or in none."
                )
        return reference

    def _group_residual(
        self, label: str, predicted: FunctionSamples, retain: np.ndarray
    ) -> np.ndarray:
        """``observed - predicted`` on the retained samples of one channel."""
        dataset = self._datasets[label]
        observed = np.asarray(dataset.observed.values, dtype=DTYPE).ravel()[retain]
        values = np.asarray(predicted.values, dtype=DTYPE).ravel()[retain]
        return observed - values

    def draw_group(
        self,
        group: str,
        predicted: Mapping[str, FunctionSamples],
        routed: Mapping[str, Mapping[str, Value]],
        rng: np.random.Generator,
    ) -> dict[str, FunctionSamples]:
        """One **correlated** draw of a joint noise group's ``T`` channels.

        :meth:`Dataset.draw_observation`'s counterpart for a group, and it has
        to be one call rather than ``T`` of them for the reason the group
        exists: the channels' noise is correlated, and drawing each channel
        from its own marginal would produce a training set whose
        cross-covariance is zero — data from a *different* model than the one
        being fitted, which is the failure mode SBC exists to catch.
        """
        noise = self._joint[group]
        values = dict(routed.get(group, {}))
        retain = self._group_retained(group, predicted)
        first = self._datasets[noise.datasets[0]]
        drawn: dict[str, FunctionSamples] = {}
        if not np.any(retain):
            for label in noise.datasets:
                dataset = self._datasets[label]
                drawn[label] = dataset.place_observation(predicted[label], np.zeros(0, dtype=DTYPE))
            return drawn
        means = [
            np.asarray(predicted[label].values, dtype=DTYPE).ravel()[retain]
            for label in noise.datasets
        ]
        # W5.24: every channel's own variances (see group_log_likelihood).
        variance = noise.variances(
            [self._datasets[label].observed for label in noise.datasets], retain, values
        )
        if variance is None:
            variance = np.zeros(int(np.count_nonzero(retain)), dtype=DTYPE)
        coordinates = sample_coordinates(first.observed)[retain]
        block = noise.sample(
            means,
            variance,
            coordinates,
            values,
            rng,
            kernel=noise.kernel_for(first.observed),
        )
        for index, label in enumerate(noise.datasets):
            drawn[label] = self._datasets[label].place_observation(
                predicted[label], block[:, index]
            )
        return drawn

    def log_likelihood(
        self,
        results: Mapping[str, ModelResult],
        routed: Mapping[str, Mapping[str, Value]],
        *,
        models: Mapping[str, str] | None = None,
    ) -> float:
        """The joint log-likelihood: the sum over datasets."""
        return float(sum(self.contributions(results, routed, models=models).values()))

    def __repr__(self) -> str:
        shared = "" if self._shared is None else f", shared={self._shared_label!r}"
        groups = "" if not self._joint else f", joint={list(self._joint)}"
        return f"<DatasetCollection {list(self._datasets)}{groups}{shared}>"


# ---------------------------------------------------------------------------
# FittingProblem
# ---------------------------------------------------------------------------


class FittingProblem:
    """Model, data and priors composed into the object an engine runs.

    This is ``DEVELOPMENT_PLAN.md`` §4.5's contract. Any engine consuming only
    this surface — emcee, dynesty, zeus, an SBI package, a NUTS kernel on a
    modern backend — works with every backend and with legacy black-box models
    through a thin adapter, because nothing below is backend-specific.

    Parameters
    ----------
    model
        One :class:`~ampere.core.transform.Model`, or a mapping of label to
        model when several objects are fitted together (each dataset then names
        the one it observes through :attr:`Dataset.model`).
    datasets
        A :class:`DatasetCollection`, or anything one can be built from.
    ties
        Composition-time :class:`~ampere.core.parameter.Tie`\\ s. Declared here
        because this is the only level at which every site is visible; a tie
        names sites by their **full merged path**, e.g.
        ``"sed.instrument.calibrate.scale"``.
    populations
        Composition-time :class:`~ampere.core.parameter.Population`\\ s
        (**W5.12**) — the hierarchical counterpart of *ties*, declared at the
        same level and for the same reason. Each adds its hyperpriors as one
        further component and gives every component it names its own draw, so
        N independently written per-object models become a population fit
        without being rewritten. A collection built with
        :meth:`DatasetCollection.plate` carries its own; the two are
        concatenated, this argument first.
    model_label
        Component label for a single model.
    seed
        The run's one integer seed (``lowering.md`` §9.2). Named sub-streams are
        derived from it by :func:`~ampere.core.rng.substream`, so prior
        sampling, initialisation and simulation never share randomness.
        ``None`` means non-reproducible: every stream is freshly entropy-seeded.
    capabilities
        Override the flags derived from what the models and transformations
        declare. Pass this when an adapter knows something the pieces cannot say
        for themselves, or to settle a deliberate device or backend
        disagreement the pieces cannot settle between them.
    reference_values
        The θ used for composition-time validation. Defaults to the **prior
        median** — ``prior_transform`` at the centre of the unit cube — which is
        deterministic, always inside the support, and correct for hierarchical
        priors because ``prior_transform`` already evaluates them in dependency
        order.
    validate
        Run the composition-time checks eagerly (the default). ``False`` defers
        them to the first evaluation, where they still run exactly once — for a
        model whose single evaluation is expensive. They are never skipped:
        ``likelihoods.md`` §16 is explicit that ``check_alignment`` is not
        optional.
    strict
        Let every exception propagate instead of becoming ``-inf`` with a
        recorded reason. The engine-facing default is ``False``; ``True`` is for
        direct use and debugging (Peter's ruling on ``likelihoods.md`` §17 Q1).
        The intended workflow is to run non-strict, read
        :meth:`failure_summary`, then re-run with ``strict=True`` to get the
        raise at the offending draw with a full traceback.
    allow_foreign_parts
        Accept a piece whose ``BACKEND`` is not this problem's, instead of
        refusing the composition (**W3.8**, ruled by Peter 2026-09-08 on W2.4
        slice 3's carried finding). Spelt to sit beside ``strict``: both are
        explicit, per-problem declarations that change what the composition
        will tolerate, and neither has a global or environment-variable form.

        It exists for one case, and it is not the case of a mistake: a piece
        expressible **only in Python** — a tabulated kernel read off a grid, a
        legacy callback, an external code with no native twin — inside a torch
        or jax problem that wants to call through it and sample gradient-free.
        Everything else that reaches the refusal is a composition left half
        converted, which is why the default is to refuse by name.

        The price is stated in the capability ladder rather than in a comment:
        the problem is **not differentiable**, so
        :func:`~ampere.core.realise`, :class:`~ampere.inference.NUTSEngine` and
        :class:`~ampere.inference.VIEngine` refuse it by name whatever the flag
        says, the gradient-free engines run it on the numpy contract path (the
        realisation fast path falls back, as it already does for any problem
        with no usable realisation), and the run's provenance records
        ``ampere_foreign_parts`` naming the pieces. See :attr:`foreign_parts`.
    lenient_compile
        Downgrade a model's ``compile_for`` refusal
        (:class:`~ampere.core.exceptions.CompositionError`) to a warning and
        proceed with the unconfigured model. ``False`` by default — ruled
        2026-09-03 (``transformations.md`` §15 Q3): negotiation refuses an
        unachievable requirement by raising, and silencing that is an
        explicit, per-problem decision.
    simulator_failures
        Extra exception types that count as an unscoreable point rather than a
        bug. :class:`~ampere.core.exceptions.LikelihoodError` is always included
        — that is ``likelihoods.md`` §16's explicit hand-over of the
        non-positive-definite-covariance case — and **nothing else is**. A
        ``TypeError`` from a mis-typed model, a
        :class:`~ampere.core.exceptions.SchemaError` from a malformed container
        and a :class:`~ampere.core.exceptions.TransformationError` from a chain
        that drops a mask are all bugs, and they surface as themselves rather
        than as a mysteriously flat posterior. Declare here the exceptions a
        wrapped external code actually raises (``subprocess.CalledProcessError``,
        the wrapper's own ``SimulationFailed``), which is §4.5's
        "external simulators crash" case.
    failure_history
        How many recent :class:`Failure` records to keep.

    Examples
    --------
    See the module docstring for the two-line case, and
    ``docs/design/contracts/inference.md`` for the joint fit with a tie.
    """

    def __init__(
        self,
        model: Model | Mapping[str, Model],
        datasets: DatasetCollection | Mapping[str, Dataset] | Iterable[Dataset],
        *,
        ties: Sequence[Tie] = (),
        populations: Sequence[Population] = (),
        model_label: str = MODEL_COMPONENT,
        seed: int | None = None,
        capabilities: Capabilities | None = None,
        reference_values: Mapping[str, Value] | ArrayLike | None = None,
        validate: bool = True,
        strict: bool = False,
        allow_foreign_parts: bool = False,
        lenient_compile: bool = False,
        simulator_failures: Sequence[type[BaseException]] = (),
        failure_history: int = DEFAULT_FAILURE_HISTORY,
    ) -> None:
        self._models = _normalise_models(model, model_label)
        self.datasets = (
            datasets if isinstance(datasets, DatasetCollection) else DatasetCollection(datasets)
        )
        self._bindings = self._bind_models()
        self.ties = tuple(ties)
        for tie in self.ties:
            if not isinstance(tie, Tie):
                raise DatasetError(f"ties must be Tie instances, got {type(tie).__name__}.")

        # W5.12: a population may be declared here, beside the ties it is the
        # hierarchical counterpart of, or carried by the collection
        # (DatasetCollection.plate). Both reach the *one* merge below; the
        # collection never applies one itself, for the reason its components()
        # gives.
        self.populations = (*populations, *self.datasets.populations)
        for population in self.populations:
            if not isinstance(population, Population):
                raise DatasetError(
                    f"populations must be Population instances, got {type(population).__name__}."
                )

        # Loud, at composition (found by the freeze's adversarial review):
        # int(1.9) silently truncating, True counting as 1, or a seed outside
        # substream's signed 64-bit derivation crashing at the first stream
        # request would all contradict the reproducibility contract this seed
        # exists for (lowering.md §9.2 — every backend derives its streams
        # from the same bytes).
        if seed is None:
            self.seed = None
        else:
            if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
                raise DatasetError(
                    f"a run seed must be an integer, got {seed!r}. substream "
                    f"(lowering.md §9.2) derives every named stream from it, and ampere will "
                    f"not guess what a non-integer seed means."
                )
            bound = 1 << (8 * SEED_BYTES - 1)
            if not -bound <= int(seed) < bound:
                raise DatasetError(
                    f"seed {seed!r} does not fit substream's {8 * SEED_BYTES}-byte signed "
                    f"derivation. Every backend derives its streams from the same "
                    f"{SEED_BYTES}-byte encoding, so the range is part of the "
                    f"reproducibility contract."
                )
            self.seed = int(seed)
        self._streams: dict[str, np.random.Generator] = {}
        for candidate in simulator_failures:
            if not (isinstance(candidate, type) and issubclass(candidate, BaseException)):
                raise DatasetError(
                    f"simulator_failures takes exception classes, got {candidate!r}."
                )
        # Deliberately narrow. LikelihoodError is here because likelihoods.md
        # §16 hands this contract the non-positive-definite covariance case by
        # name; everything else ampere raises is a composition bug, and turning
        # a bug into -inf produces a fit that runs, converges and is wrong.
        #
        # strict=True empties the set, so every exception propagates. That is
        # Peter's ruling on likelihoods.md §17 Q1: the engine path records and
        # returns -inf (exception control flow cannot be traced by jax, so the
        # non-raising path is forced by Phase 2 regardless), while strict
        # raising stays available for direct use and debugging. The intended
        # workflow is to run non-strict, read failure_summary(), then re-run
        # strict to get the raise at the offending draw. Emptying the tuple —
        # rather than branching at each call site — is also what lets a future
        # solver-level strict flag replace this try/except without a contract
        # change: the call sites stay as they are.
        self.strict = bool(strict)
        self._failure_types: tuple[type[BaseException], ...] = (
            () if self.strict else (LikelihoodError, *tuple(simulator_failures))
        )
        self._failures: collections.deque[Failure] = collections.deque(maxlen=int(failure_history))
        self._failure_counts: collections.Counter[FailureReason] = collections.Counter()
        # simulate_many suspends recording while a chunk runs and then records
        # every draw here, in draw order, whichever process produced it — so a
        # pooled budget's counts are the parent's rather than scattered across
        # workers (inference.md limitation 17.7's aggregation, for this path).
        self._recording = True

        # (2)-(3) Negotiate, then compile — once, before anything is merged, so
        # that a model which reconfigures itself for its instruments is the one
        # whose parameters enter the joint space.
        self._lenient_compile = bool(lenient_compile)
        self._requirements = self._negotiate()
        self._compiled = {
            label: self._compile(label, instance) for label, instance in self._models.items()
        }

        # (4) The one merge.
        self._mapping = ParameterSet.merge(
            self._components(), ties=self.ties, populations=self.populations
        )
        self._require_resolved()

        # W3.8's opt-in. Read before the aggregation, because it is what
        # decides whether a foreign part is a refusal or a declaration.
        self.allow_foreign_parts = bool(allow_foreign_parts)
        self.capabilities = (
            declared_capabilities(
                self._capability_parts(), allow_foreign_parts=self.allow_foreign_parts
            )
            if capabilities is None
            else capabilities
        )
        #: Whether ``capabilities=`` was passed, and so overrules what the pieces hold.
        self.capabilities_given = capabilities is not None
        #: What the walk for foreign functions has already warned about (W8.20): once each.
        self._reported: set[tuple[str, str]] = set()
        # On every backend, though only a native one has a gradient to lose: what the walk
        # must leave out is then said here, and not after a run.
        underivable = self.underivable_functions
        if capabilities is None and self.capabilities.differentiable and underivable:
            # What no capability part carries: a family, or a joint noise group (W8.20).
            self.capabilities = dataclasses.replace(self.capabilities, differentiable=False)
        if not isinstance(self.capabilities, Capabilities):
            raise DatasetError(
                f"capabilities must be a Capabilities record, got "
                f"{type(self.capabilities).__name__}."
            )

        self.reference_values: dict[str, Value] = (
            self._prior_median()
            if reference_values is None
            else dict(self._mapping.merged.complete(reference_values))
        )

        # (5) Validate.
        self._validated = False
        if validate:
            self.validate()

    # -- construction helpers -------------------------------------------------

    def _bind_models(self) -> dict[str, str]:
        """Which model each dataset observes; the default is only safe if unique."""
        bindings: dict[str, str] = {}
        sole = next(iter(self._models)) if len(self._models) == 1 else None
        for label, dataset in self.datasets.items():
            named = dataset.model
            if named is None:
                if sole is None:
                    raise DatasetError(
                        f"dataset {label!r} does not say which model it observes, and this "
                        f"problem holds {sorted(self._models)}. Pass model='...' to the Dataset; "
                        f"'the only model' is only well defined when there is one."
                    )
                bindings[label] = sole
            elif named not in self._models:
                raise DatasetError(
                    f"dataset {label!r} observes model {named!r}, which this problem does not "
                    f"hold; its models are {sorted(self._models)}."
                )
            else:
                bindings[label] = named
        orphans = sorted(set(self._models) - set(bindings.values()))
        if orphans:
            raise DatasetError(
                f"model(s) {orphans} are held by this problem but observed by no dataset, so "
                f"their parameters would be free sampler dimensions that no likelihood "
                f"constrains — the posterior would simply return their priors, and the model "
                f"would be re-evaluated on every log_prob for nothing. Give each one a dataset, "
                f"or drop it. The mirror of this check (a dataset naming no model when there are "
                f"several) is above."
            )
        return bindings

    def _negotiate(self) -> dict[str, dict[str, Any]]:
        """Step (2): the instruments' requirements, per model, per channel.

        Also the home of the instrument-label check (ruled 2026-09-03,
        ``transformations.md`` §15 Q4's residual): when more than one
        instrument reads a channel, distinct instrument labels are required —
        the label is how a user identifies which parameters are constrained
        by which data, and the requirements-provenance ``sources`` tuple is
        otherwise ambiguous. Checked here, at problem composition; the
        one-instrument default-to-channel-name case is unchanged, and
        ``negotiate`` itself merges nothing and stays silent about labels.
        """
        collected: dict[str, dict[str, Any]] = {}
        for label in self._models:
            instruments = [
                dataset.instrument
                for name, dataset in self.datasets.items()
                if self._bindings[name] == label
            ]
            by_channel: dict[str, list[str]] = {}
            for instrument in instruments:
                by_channel.setdefault(instrument.channel, []).append(instrument.label)
            for channel, labels in by_channel.items():
                duplicates = sorted({name for name in labels if labels.count(name) > 1})
                if duplicates:
                    raise DatasetError(
                        f"model {label!r}: {len(labels)} instruments read channel {channel!r} "
                        f"but share the instrument label(s) {duplicates}. Instrument.label "
                        f"defaults to the channel name, so several unnamed instruments on one "
                        f"channel are indistinguishable — in the requirements provenance "
                        f"(sources) and everywhere a user asks which instrument constrained "
                        f"what. Pass label='...' to each Instrument (the single-instrument "
                        f"default is unchanged)."
                    )
            collected[label] = dict(negotiate(instruments))
        return collected

    def _compile(self, label: str, instance: Model) -> Model:
        """Step (3): the one-off ``compile_for``, and the check that it behaved.

        A model that engages with a requirement it cannot honour raises
        ``CompositionError`` (ruled 2026-09-03, ``transformations.md`` §15
        Q3), and by default that refusal propagates — an unachievable
        requirement is a composition problem, not a warning. The explicit
        opt-out is ``lenient_compile=True``: the refusal is downgraded to a
        warning and the *unconfigured* model is used, which is the same
        declared stance as a model that ignores negotiation entirely.
        """
        try:
            compiled = instance.compile_for(self._requirements[label])
        except CompositionError as error:
            if not self._lenient_compile:
                raise
            warnings.warn(
                f"model {label!r} refused its instruments' requirements ({error}); proceeding "
                f"with the unconfigured model because lenient_compile=True. The instruments "
                f"may now be handed a grid they cannot use.",
                stacklevel=2,
            )
            return instance
        if not isinstance(compiled, Model):
            raise DatasetError(
                f"model {label!r}'s compile_for() returned {compiled!r}, not a Model. It must "
                f"return self (having stored its templates) or a new, configured instance — "
                f"transformations.md §7."
            )
        return compiled

    def _components(self) -> dict[str, ParameterSet | ParameterMapping]:
        """Step (4)'s input: every top-level component, checked for collisions."""
        components: dict[str, ParameterSet | ParameterMapping] = {}
        for label, instance in self._compiled.items():
            components[label] = instance.parameters
        for label, parameters in self.datasets.components().items():
            if label in components:
                raise DatasetError(
                    f"{label!r} labels both a model and a dataset (or the shared parameters). "
                    f"Top-level component labels share one namespace, because they qualify one "
                    f"joint parameter space; rename one, or pass model_label='...'."
                )
            components[label] = parameters
        return components

    def _require_resolved(self) -> None:
        if self._mapping.merged.is_resolved:
            return
        raise DatasetError(
            f"parameter(s) {list(self._mapping.merged.deferred_names)} are declared shared "
            f"(shared_as=...) but no site in this problem supplies their prior, so the joint "
            f"space cannot be sampled. Either give one site the prior, or collapse them with an "
            f"explicit Tie(name, sites, prior=...). Note that a shared_as label is resolved by "
            f"the merge of the level that owns both sites: two steps of one instrument are "
            f"merged by the instrument, and a label whose partner lives in another dataset must "
            f"be expressed as a Tie here instead (inference.md §6)."
        )

    def _prior_median(self) -> dict[str, Value]:
        median = self._mapping.merged.prior_transform(np.full(self.free_size, 0.5))
        return self._mapping.merged.unpack(median)

    def _capability_parts(self) -> tuple[object, ...]:
        return tuple(part for _, part in self._labelled_capability_parts())

    def _labelled_capability_parts(self) -> tuple[tuple[str, object], ...]:
        """Every capability part, paired with where in the problem it sits.

        The pairing exists for W3.8's messages and provenance: "a numpy
        ``Matern32``" is not an actionable sentence in a six-dataset joint fit,
        and "``sed``'s numpy ``Matern32``" is. The labels are the problem's own
        component labels, so they read the way the merged parameter names do.
        """
        labelled: list[tuple[str, object]] = [
            (label, model) for label, model in self._compiled.items()
        ]
        for label, dataset in self.datasets.items():
            labelled.extend((label, part) for part in dataset.capability_parts)
        return tuple(labelled)

    # -- declarations ---------------------------------------------------------

    @property
    def models(self) -> Mapping[str, Model]:
        """The compiled models, by label. These, not the originals, are evaluated."""
        return types.MappingProxyType(self._compiled)

    @property
    def model(self) -> Model:
        """The only model, for the single-model case."""
        if len(self._compiled) != 1:
            raise DatasetError(
                f"this problem holds {len(self._compiled)} models {sorted(self._compiled)}; ask "
                f"for the one you mean by name through .models."
            )
        return next(iter(self._compiled.values()))

    @property
    def requirements(self) -> Mapping[str, Mapping[str, Any]]:
        """What the instruments asked of each model, per channel — the negotiation record."""
        return types.MappingProxyType(
            {
                label: types.MappingProxyType(dict(value))
                for label, value in self._requirements.items()
            }
        )

    @property
    def bindings(self) -> Mapping[str, str]:
        """Dataset label to model label."""
        return types.MappingProxyType(self._bindings)

    @property
    def mapping(self) -> ParameterMapping:
        """The one merge: the joint set plus the wiring back to every component."""
        return self._mapping

    @property
    def parameters(self) -> ParameterSet:
        """The joint parameter set an engine samples."""
        return self._mapping.merged

    @property
    def free_size(self) -> int:
        """The engine's dimension."""
        return self._mapping.merged.free_size

    def free_labels(self) -> tuple[str, ...]:
        """One label per sampler dimension — corner plots, ArviZ coordinates (W1.8)."""
        return self._mapping.merged.free_labels()

    @property
    def tied_names(self) -> tuple[str, ...]:
        """Merged names with more than one binding **at the top level**.

        This reports the ties this problem itself resolved. It does *not* report
        a parameter shared further down — two steps of one instrument sharing a
        declaration-time label are collapsed by the instrument's own merge, so
        the top-level mapping sees one binding and says "not tied". Use
        :attr:`shared_names`, which descends, whenever the question is "is this
        parameter shared?" rather than "did this problem's ties fire?".
        """
        return self._mapping.tied_names

    def sites(self) -> Mapping[str, tuple[str, ...]]:
        """Every leaf each merged parameter feeds, by fully qualified path.

        A thin wrapper since lossless nesting landed (ruled 2026-09-02): the
        problem's own :attr:`~ampere.core.parameter.ParameterMapping.bindings`
        already compose through every retained inner mapping, so this groups
        them by merged name and renders the paths. ``mapping.bindings`` and
        ``mapping.tied_names`` now tell the leaf-level truth themselves; this
        method remains as the convenient rendered form.

        Returns a mapping from merged name to the paths it reaches, e.g.
        ``{"calibration": ("sed.instrument.calibrate.scale",
        "spectrum.instrument.calibrate.scale")}``. Either this or the raw
        composed bindings is right for a run's provenance — they carry the
        same information.
        """
        found: dict[str, list[str]] = {name: [] for name in self._mapping.merged.names}
        for binding in self._mapping.bindings:
            found[binding.global_name].append(f"{binding.component}{SEPARATOR}{binding.local_name}")
        return types.MappingProxyType({name: tuple(paths) for name, paths in found.items()})

    @property
    def shared_names(self) -> tuple[str, ...]:
        """Merged names driving more than one leaf, at **any** level.

        Since lossless nesting landed (ruled 2026-09-02) this is the same
        statement :attr:`tied_names` makes — the mapping's own reporting is
        leaf-level now — and it is kept as the established name for it.
        """
        return self._mapping.tied_names

    # -- the engine-facing surface (§4.5) -------------------------------------

    def log_prior(self, values: Mapping[str, Value] | ArrayLike | None = None) -> float:
        """log p(θ). ``-inf`` outside the support."""
        return self._mapping.merged.lnprior(self._resolve(values))

    def log_likelihood(self, values: Mapping[str, Value] | ArrayLike | None = None) -> float:
        """log p(data | θ), summed over datasets. ``-inf`` if the point cannot be scored."""
        resolved = self._resolve(values)
        routed = self._mapping.distribute(resolved)
        total, _contributions, failure = self._joint_log_likelihood(routed)
        self._record(failure)
        return total

    def log_prob(self, values: Mapping[str, Value] | ArrayLike | None = None) -> float:
        """log p(θ) + log p(data | θ) — the number a sampler maximises.

        Returns ``-inf`` for a point outside the prior's support **without
        evaluating the model**, which for an expensive simulator is the single
        most valuable thing this contract does. Also ``-inf``, with a recorded
        reason, for a point the forward model or the likelihood could not score;
        :meth:`evaluate` returns the reason alongside the number.
        """
        return self.evaluate(values).log_prob

    def evaluate(self, values: Mapping[str, Value] | ArrayLike | None = None) -> Evaluation:
        """:meth:`log_prob` with the split, the per-dataset terms and the reason.

        This is the method an engine driver should call: it returns everything
        W1.8 must store per posterior draw (``DEVELOPMENT_PLAN.md`` §4.6) in one
        pass, and it is where §4.5's "``-inf`` with a recorded reason" is
        actually delivered.
        """
        resolved = self._resolve(values)
        log_prior = self._mapping.merged.lnprior(resolved)
        if not math.isfinite(log_prior):
            # Zero prior mass is an answer, not a failure: no model is run and
            # nothing is recorded. log_likelihood is NaN because it was not
            # evaluated, which is a different statement from -inf.
            return Evaluation(log_prior=-math.inf, log_likelihood=math.nan, log_prob=-math.inf)
        routed = self._mapping.distribute(resolved)
        total, contributions, failure = self._joint_log_likelihood(routed)
        self._record(failure)
        log_prob = log_prior + total if math.isfinite(total) else -math.inf
        return Evaluation(
            log_prior=log_prior,
            log_likelihood=total,
            log_prob=log_prob if math.isfinite(log_prob) else -math.inf,
            contributions=contributions,
            failure=failure,
        )

    def predict(
        self, values: Mapping[str, Value] | ArrayLike | None = None
    ) -> Mapping[str, FunctionSamples]:
        """The predicted container per dataset label at *values*: the model curve in one call.

        **W7.15.** The model pushed through each dataset's instrument chain,
        noise-free — what a likelihood compares with the data, and what a user
        wanting the median model on a plot would otherwise recompute by hand.
        The same route :meth:`simulate` takes with ``observe=False``, so a
        prediction here is exactly a :class:`Simulation`'s ``predicted``.
        :class:`Evaluation` is deliberately not widened to carry it: that is
        the hot loop's record, kept per draw.

        Parameters
        ----------
        values
            Merged names to values, or a free vector; ``None`` is the reference
            θ, as in :meth:`evaluate`.

        Raises
        ------
        DatasetError
            If the prior rules *values* out (naming the parameters outside
            their prior's support), or the model or an instrument chain fails
            there (with the recorded reason).
        """
        resolved = self._resolve(values)
        merged = self._mapping.merged
        if not math.isfinite(merged.lnprior(resolved)):
            outside = []
            for name in merged.free_names:
                prior = merged[name].prior
                if isinstance(prior, HierarchicalPrior):
                    prior = prior.bind(resolved)
                if not bool(np.all(np.isfinite(log_density(prior, resolved[name])))):
                    outside.append(f"{name}={resolved[name]!r}")
            named = ", ".join(outside) if outside else "the joint prior"
            raise DatasetError(
                f"predict() was asked for a point the prior rules out ({named}: zero prior "
                f"mass). A prediction there is a model nobody could have fitted; move the point "
                f"inside the priors' support."
            )
        # observe=False draws nothing, so the generator is never consumed and no
        # named sub-stream of the problem is advanced.
        simulation = self._run_simulation(resolved, np.random.default_rng(0), observe=False)
        if simulation.failure is not None:
            failure = simulation.failure
            raise DatasetError(
                f"predict() failed at this point: {failure.reason.value}"
                f"{f' in {failure.where}' if failure.where else ''} — {failure.message}"
            )
        return types.MappingProxyType(dict(simulation.predicted or {}))

    def evaluate_many(
        self,
        vectors: ArrayLike,
        *,
        executor: Executor | None = None,
        chunk_size: int | None = None,
    ) -> list[Evaluation]:
        """:meth:`evaluate` at each row of *vectors*, optionally on an executor (W6.15).

        The scoring counterpart of :meth:`simulate_many`, for the same reason
        and by the same route: when one forward-model evaluation is expensive
        (an external radiative-transfer code, seconds to minutes), scoring a
        run's stored draws one after another in the driving process is the
        dominant cost, and a pool that already holds the problem can do it in
        parallel. ``executor=None`` is the plain loop and is the reference
        semantics: the pooled path returns, in order, exactly what
        ``[problem.evaluate(v) for v in vectors]`` returns, because it runs
        that very method on a worker holding an identical copy of the problem.

        The pooling machinery is :meth:`simulate_many`'s own, reused rather
        than repeated: a :class:`~ampere.core.simulate.ProcessExecutor` is told
        to :meth:`~ampere.core.simulate.ProcessExecutor.broadcast` this problem
        (so a pool the bank already started is reused, and the problem crosses
        to each worker once), and any other executor is handed a task carrying
        the problem. It is a method here rather than a free function because
        both the picklability check and the failure ledger are this class's.

        Failures keep the way a failed simulation records them. A worker's
        copy of the problem records what it sees in the worker, where nobody
        reads it, so recording is suspended while a chunk runs and the parent
        records each returned :attr:`Evaluation.failure` once, in draw order;
        a draw the *executor* could not deliver (a killed or timed-out worker)
        becomes an evaluation whose failure has reason
        :attr:`~FailureReason.EXECUTION_FAILED` and ``where="executor"``, with
        ``log_prob = -inf``.

        Parameters
        ----------
        vectors
            ``(count, free_size)`` free-parameter vectors, in this problem's
            order.
        executor
            Anything satisfying :class:`~ampere.core.simulate.Executor`.
        chunk_size
            How many evaluations are handed to the executor at once; ``None``
            is one chunk. Same meaning as :meth:`simulate_many`'s.
        """
        array = np.asarray(vectors, dtype=float)
        if array.ndim != 2 or array.shape[1] != self.free_size:
            raise DatasetError(
                f"evaluate_many wants a (count, {self.free_size}) array of free-parameter "
                f"vectors, got shape {array.shape}."
            )
        if executor is None:
            bounds = chunk_bounds(len(array), chunk_size)  # validates chunk_size
            del bounds
            return [self.evaluate(row) for row in array]
        if not callable(getattr(executor, "map", None)):
            raise DatasetError(
                f"executor= needs a map(fn, items) returning results in item order, and "
                f"{type(executor).__name__} has none (ampere.core.simulate.Executor)."
            )
        if isinstance(executor, ProcessExecutor):
            self._assert_picklable()
            executor.broadcast(self)
            task: Callable[[np.ndarray], Any] = _evaluate_shared
        else:
            task = _EvaluateTask(self)
        results: list[Evaluation] = []
        for start, stop in chunk_bounds(len(array), chunk_size):
            rows = [array[index] for index in range(start, stop)]
            with self._suspend_recording():
                outcomes = list(executor.map(task, rows))
            if len(outcomes) != len(rows):
                raise DatasetError(
                    f"the executor returned {len(outcomes)} result(s) for {len(rows)} "
                    f"evaluation(s). An Executor's map must return one result per item, in "
                    f"item order."
                )
            for row, outcome in zip(rows, outcomes, strict=True):
                if isinstance(outcome, ExecutionFailure):
                    outcome = self._executor_failed_evaluation(row, outcome)
                elif not isinstance(outcome, Evaluation):
                    raise DatasetError(
                        f"the executor returned {type(outcome).__name__} for an evaluation; "
                        f"an Executor's map returns whatever the mapped callable returned, and "
                        f"ampere's returns an Evaluation."
                    )
                self._record(outcome.failure)
                results.append(outcome)
        return results

    def _executor_failed_evaluation(self, row: np.ndarray, outcome: ExecutionFailure) -> Evaluation:
        """The evaluation standing for a point whose worker delivered nothing."""
        resolved = self._resolve(row)
        try:
            log_prior = float(self._mapping.merged.lnprior(resolved))
        except Exception:
            log_prior = math.nan
        return Evaluation(
            log_prior=log_prior,
            log_likelihood=-math.inf,
            log_prob=-math.inf,
            failure=Failure(
                reason=FailureReason.EXECUTION_FAILED,
                message=outcome.message,
                where="executor",
                exception_type=outcome.exception_type,
                values=_scalars(resolved),
            ),
        )

    def prior_transform(self, unit_cube: ArrayLike) -> np.ndarray:
        """Map a unit-hypercube point to a free-parameter vector — nested sampling.

        Delegated to the merged set, which evaluates hierarchical priors in
        dependency order. Deterministic and backend-independent, which is why
        ``lowering.md`` §9.3 names it the right tool where determinism actually
        matters.
        """
        return self._mapping.merged.prior_transform(unit_cube)

    def unconstrain(self, values: Mapping[str, Value] | ArrayLike) -> np.ndarray:
        """Map a parameter vector into unconstrained space (gradient-based engines)."""
        return self._mapping.merged.unconstrain(values)

    def constrain(self, unconstrained: ArrayLike) -> np.ndarray:
        """The inverse of :meth:`unconstrain`."""
        return self._mapping.merged.constrain(unconstrained)

    def log_prob_unconstrained(self, unconstrained: ArrayLike) -> float:
        """:meth:`log_prob` in unconstrained space, change-of-variables term included.

        The density an HMC/NUTS kernel works with. Stated here on the reference
        path so the torch and jax lowerings have an oracle to agree with rather
        than each rediscovering the Jacobian term (``parameters.md`` §6).
        """
        log_prior = self._mapping.merged.lnprior_unconstrained(unconstrained)
        if not math.isfinite(log_prior):
            return -math.inf
        constrained = self._mapping.merged.constrain(unconstrained)
        routed = self._mapping.distribute(self._mapping.merged.unpack(constrained))
        total, _contributions, failure = self._joint_log_likelihood(routed)
        self._record(failure)
        combined = log_prior + total
        return combined if math.isfinite(combined) else -math.inf

    def sample_prior(self, rng: np.random.Generator | None = None) -> dict[str, Value]:
        """One draw from the joint prior, on the ``"prior"`` sub-stream."""
        return self._mapping.merged.sample(self.rng("prior") if rng is None else rng)

    # -- capability flags and engine checking ---------------------------------

    @property
    def differentiable(self) -> bool:
        """Whether ``log_prob`` admits a gradient (``DEVELOPMENT_PLAN.md`` §4.5)."""
        return self.capabilities.differentiable

    @property
    def batchable(self) -> bool:
        """Whether ``log_prob`` accepts a stack of parameter vectors."""
        return self.capabilities.batchable

    @property
    def device(self) -> str:
        """Where this problem's arrays live."""
        return self.capabilities.device

    @property
    def backend(self) -> str:
        """Which backend supplies this problem's pieces (W2.12).

        Derived from what the models and transformations declare, never
        asserted by whoever runs the fit: it is what
        :class:`~ampere.inference.engine.Engine` records as
        ``ampere_backend``, which is why that attribute is a fact.
        """
        return self.capabilities.backend

    @property
    def foreign_parts(self) -> tuple[object, ...]:
        """The composed pieces that are not this problem's backend's (**W3.8**).

        The module-level :func:`foreign_parts`' structural rule, applied to this
        problem's capability parts: the pieces that declare ``"reference"`` — the
        name a piece inherits by silence — inside a problem whose other pieces
        declare exactly one native backend. Empty for almost every problem,
        because the composition that produces one is refused at construction
        unless ``allow_foreign_parts=True`` was passed.

        Deliberately read from the **parts** rather than from :attr:`backend`, so
        that ``capabilities=Capabilities(backend=...)`` behaves the way it always
        has. That override is the documented way to *assert* a backend the parts
        do not name — the reference backend's own realisation tests use it — and
        reading the assertion back as "every part is foreign" would turn a
        deliberate declaration into a refusal. What the override cannot do is
        hide a genuine mixture: a numpy kernel among native pieces is still
        found, because the parts still disagree.

        It is what :func:`~ampere.core.realise`,
        :class:`~ampere.inference.NUTSEngine` and
        :class:`~ampere.inference.VIEngine` refuse on, and what a run's
        ``ampere_foreign_parts`` records.
        """
        return foreign_parts(self._capability_parts())

    def _foreign_holders(self) -> dict[str, dict[str, object]]:
        """What may hold a foreign function, by top-level component label (W8.20)."""
        holders: dict[str, dict[str, object]] = {
            label: {"": model} for label, model in self._compiled.items()
        }
        holders.update({label: foreign_holders(data) for label, data in self.datasets.items()})
        holders.update(
            {label: _noise_holders(noise) for label, noise in self.datasets.joint.items()}
        )
        return holders

    @property
    def foreign_functions(self) -> dict[str, dict[str, ForeignFunction]]:
        """Every :class:`~ampere.core.ForeignFunction` in this problem (**W8.20**).

        By top-level component (a model, a dataset, a joint noise group) and then
        by where in it the function is held: ``{"sed":
        {"instrument.gain.routine": ...}}``. What a run records as
        ``ampere_foreign_callables``. ``lowering.md`` §8.1 tabulates the holdings the
        walk behind it sees and the few it cannot.
        """
        found: dict[str, dict[str, ForeignFunction]] = {}
        notes = WalkNotes()
        for label, roots in self._foreign_holders().items():
            missed = WalkNotes()
            found[label] = (
                model_foreign_functions(self._compiled[label], notes=missed)
                if label in self._compiled
                else held_foreign_functions(roots, notes=missed)
            )
            notes.add(missed, label)
        self._report(notes)
        return {label: functions for label, functions in found.items() if functions}

    def _report(self, notes: WalkNotes) -> None:
        """One warning for each thing the walk left out, however often it is made."""
        new = WalkNotes()
        for field in dataclasses.fields(notes):
            fresh = {
                path: what
                for path, what in getattr(notes, field.name).items()
                if (field.name, path) not in self._reported
            }
            self._reported.update((field.name, path) for path in fresh)
            getattr(new, field.name).update(fresh)
        if new.aside:
            # A project lists the problem's own pieces, each of which is recorded for itself.
            recorded = {
                id(function)
                for roots in self._foreign_holders().values()
                for function in held_foreign_functions(roots, notes=WalkNotes()).values()
            }
            new.aside = {p: f for p, f in new.aside.items() if id(f) not in recorded}
        warn_walk(new)

    @property
    def gradient_on_trust(self) -> bool:
        """Whether the pieces' own declarations are what says that a gradient reaches everything.

        False where ``capabilities=`` was passed and said so instead (**W8.20**).
        """
        return self.differentiable and not self.capabilities_given

    @property
    def functions_held_fixed(self) -> dict[str, ForeignFunction]:
        """Those with no derivative that a ``ForeignModel`` with every parameter fixed calls.

        By full path. A gradient engine accepts them on condition that each call passes
        what the first one did: :class:`~ampere.core.foreign.HeldArguments` (**W8.20**).
        """
        return {
            f"{label}.{path}": function
            for label, roots in self._foreign_holders().items()
            for path, function in functions_held_fixed(roots).items()
        }

    @property
    def underivable_functions(self) -> dict[str, ForeignFunction]:
        """Those of :attr:`foreign_functions` that no gradient passes through, by full path.

        Any at all makes the problem non-differentiable, and the gradient engines
        refuse it naming them. See
        :func:`~ampere.core.foreign.underivable_functions` for the ones left out.
        """
        found: dict[str, ForeignFunction] = {}
        notes = WalkNotes()
        for label, roots in self._foreign_holders().items():
            missed = WalkNotes()
            held = underivable_functions(roots, notes=missed)
            found.update({f"{label}.{path}": function for path, function in held.items()})
            notes.add(missed, label)
        self._report(notes)
        return found

    @property
    def foreign_part_names(self) -> tuple[str, ...]:
        """:attr:`foreign_parts`, as ``"<where>: <qualified class>"`` strings.

        Sorted and de-duplicated, so a refusal, a warning and a run's provenance
        all name the pieces the same way, and so a six-dataset joint fit says
        *which* dataset's kernel is the numpy one rather than merely that one is.
        """
        offenders = {id(part) for part in self.foreign_parts}
        return tuple(
            sorted(
                {
                    f"{where}: {part_name(part)}"
                    for where, part in self._labelled_capability_parts()
                    if id(part) in offenders
                }
            )
        )

    def check_engine(
        self, engine: str = "this engine", *, differentiable: bool | None = None
    ) -> None:
        """Refuse an engine no dataset's likelihood can be run by.

        Discharges ``likelihoods.md`` §16's second obligation for every dataset,
        passing ``observed=`` so that a censored sample the mask excludes is not
        counted against a gradient-free engine.

        Parameters
        ----------
        engine
            Named in the error message.
        differentiable
            What the *engine* offers. Defaults to what this problem can supply;
            pass it explicitly to ask "could emcee run this?" of a problem whose
            backend happens to be differentiable.
        """
        gradient = self.differentiable if differentiable is None else bool(differentiable)
        for dataset in self.datasets.values():
            dataset.check_engine(differentiable=gradient, engine=engine)

    # -- failure signalling ---------------------------------------------------

    @property
    def failures(self) -> tuple[Failure, ...]:
        """The most recent recorded failures, oldest first. Bounded."""
        return tuple(self._failures)

    @property
    def failure_counts(self) -> Mapping[FailureReason, int]:
        """How many times each reason has occurred, unbounded.

        What an engine driver should report: "8 214 of 200 000 proposals could
        not be scored, all ``likelihood_failed``" is actionable, whereas the
        same information as ``-inf`` values is invisible.
        """
        return types.MappingProxyType(dict(self._failure_counts))

    @property
    def last_failure(self) -> Failure | None:
        """The most recent failure, or ``None``."""
        return self._failures[-1] if self._failures else None

    def failure_summary(self) -> str:
        """One aggregated sentence per failure class — what a driver should print.

        Peter's §17 Q1 ruling asks the recording half to be "aggregated so high
        failure rates do not spam". A run that could not score 8 214 of 200 000
        proposals should say so once, with the range of parameter values over
        which it happened, not emit 8 214 warnings — and the parameter range is
        the part that tells a user *which* prior is too wide.

        Returns an empty string when nothing has failed, so a driver can write
        ``if summary := problem.failure_summary(): warn(summary)``.
        """
        if not self._failure_counts:
            return ""
        lines: list[str] = []
        for reason, count in self._failure_counts.most_common():
            seen = [f for f in self._failures if f.reason is reason]
            where = sorted({f.where for f in seen if f.where})
            ranges: dict[str, tuple[float, float]] = {}
            for failure in seen:
                for name, value in failure.values.items():
                    low, high = ranges.get(name, (value, value))
                    ranges[name] = (min(low, value), max(high, value))

            detail = ""
            if ranges:
                detail = "; over " + ", ".join(
                    f"{name} in [{low:.6g}, {high:.6g}]" if low != high else f"{name}={low:.6g}"
                    for name, (low, high) in sorted(ranges.items())
                )
            located = f" in {where}" if where else ""
            sampled = "" if count <= len(seen) else f" (ranges from the last {len(seen)})"
            lines.append(f"{count} draw(s) failed: {reason}{located}{detail}{sampled}")
        lines.append("Re-run with FittingProblem(..., strict=True) to raise at the offending draw.")
        return "\n".join(lines)

    def reset_failures(self) -> None:
        """Forget the failure history and counts — call between runs."""
        self._failures.clear()
        self._failure_counts.clear()

    def _record(self, failure: Failure | None) -> None:
        if failure is None or not self._recording:
            return
        self._failures.append(failure)
        self._failure_counts[failure.reason] += 1

    # -- RNG policy -----------------------------------------------------------

    def rng(self, label: str) -> np.random.Generator:
        """The named sub-stream of this problem's seed.

        ``lowering.md`` §9.2's policy, realised on the reference path: one
        integer seed per run, named sub-streams derived from it by
        :func:`~ampere.core.rng.substream`, so that prior sampling, sampler
        initialisation and an SBI simulation budget never make each other
        irreproducible. The generator for a label is created once and then
        advanced, so repeated draws differ (a simulation budget must not be one
        point drawn 10⁴ times) while the whole sequence is reproducible for a
        given seed and call order.

        With ``seed=None`` every stream is entropy-seeded and nothing is
        reproducible — which is the honest behaviour for a run that did not ask
        to be.
        """
        stream = self._streams.get(label)
        if stream is None:
            stream = np.random.default_rng() if self.seed is None else _generator(self.seed, label)
            self._streams[label] = stream
        return stream

    # -- simulation (SBI) -----------------------------------------------------

    def simulate(
        self,
        values: Mapping[str, Value] | ArrayLike | None = None,
        *,
        observe: bool = False,
        rng: np.random.Generator | None = None,
        stream: str = "simulate",
    ) -> Simulation:
        """Run the forward model once: ``(θ, x)``, or a flagged failure.

        ``DEVELOPMENT_PLAN.md`` §4.5's ``simulate(params) -> data``. Failures are
        **flagged, not raised** (:attr:`Simulation.failed`), so a simulation
        budget survives a simulator that crashes on 2 % of its prior draws.

        Parameters
        ----------
        values
            The θ to simulate at. ``None`` draws one from the joint prior on the
            *stream* sub-stream — the SBI budget idiom, and the reason this
            default differs from :meth:`evaluate`'s (which uses the reference θ).
        observe
            Also draw noisy observations. See :meth:`draw_observation` for what
            is and is not implementable from the merged contracts.
        rng
            Override the sub-stream.
        stream
            Sub-stream name; see :meth:`rng`.
        """
        generator = self.rng(stream) if rng is None else rng
        resolved = (
            dict(self._mapping.merged.sample(generator))
            if values is None
            else self._resolve(values)
        )
        return self._run_simulation(resolved, generator, observe=observe)

    def _run_simulation(
        self,
        resolved: Mapping[str, Value],
        generator: np.random.Generator,
        *,
        observe: bool,
        results: Mapping[str, ModelResult] | None = None,
        context: ObservationContext | None = None,
    ) -> Simulation:
        """:meth:`simulate` from a θ that has already been resolved.

        Split out for :meth:`simulate_many`, which resolves every draw's θ in
        the parent process before any work is handed out (so a draw whose
        worker is killed still records the θ it died on) and which, on the
        batched path, has already evaluated the models for the whole chunk in
        one call.

        **W5.10**: *context* is this draw's observation context. It reaches
        exactly one place -- the ``sigma=`` of each dataset's
        :meth:`Dataset.draw_observation` -- and is then carried on the
        returned :class:`Simulation`, failures included, because a draw that
        crashed in a context is evidence about that context.
        """
        resolved = dict(resolved)
        theta = self._mapping.merged.pack(resolved)
        routed = self._mapping.distribute(resolved)

        # Each stage is trapped separately, so a failure's recorded reason and
        # location are as specific here as they are in log_prob. Trapping the
        # model and the instrument chain together would report every chain
        # failure as MODEL_FAILED with no dataset named, which is exactly the
        # unhelpful half of "-inf with a recorded reason".
        evaluated: dict[str, ModelResult] = {}
        predicted: dict[str, FunctionSamples] = {}
        if results is None:
            try:
                evaluated = self._evaluate_models(routed)
            except self._failure_types as error:
                failure = _failure_from(_reason_for(error), error, _where(error))
                self._record(failure)
                return Simulation(
                    parameters=resolved, theta=theta, context=context, failure=failure
                )
        else:
            evaluated = dict(results)

        for label, dataset in self.datasets.items():
            try:
                predicted[label] = dataset.predict(
                    evaluated[self._bindings[label]], routed.get(label)
                )
            except self._failure_types as error:
                failure = _failure_from(FailureReason.INSTRUMENT_FAILED, error, label)
                self._record(failure)
                return Simulation(
                    parameters=resolved,
                    theta=theta,
                    results=evaluated,
                    context=context,
                    failure=failure,
                )

        observations: dict[str, FunctionSamples] | None = None
        if observe:
            observations = {}
            for label, dataset in self.datasets.items():
                # W5.9: a channel of a joint noise group is drawn with its
                # siblings, below. Drawing it here from its own marginal would
                # produce data whose cross-covariance is zero — a training set
                # from a different model than the one being fitted.
                if self.datasets.group_of(label) is not None:
                    continue
                try:
                    observations[label] = dataset.draw_observation(
                        predicted[label],
                        routed.get(label),
                        generator,
                        sigma=None if context is None else context.for_label(label),
                    )
                except self._failure_types as error:
                    failure = _failure_from(FailureReason.LIKELIHOOD_FAILED, error, label)
                    self._record(failure)
                    return Simulation(
                        parameters=resolved,
                        theta=theta,
                        results=evaluated,
                        predicted=predicted,
                        context=context,
                        failure=failure,
                    )
            for group in self.datasets.joint:
                try:
                    observations.update(
                        self.datasets.draw_group(group, predicted, routed, generator)
                    )
                except self._failure_types as error:
                    failure = _failure_from(FailureReason.LIKELIHOOD_FAILED, error, group)
                    self._record(failure)
                    return Simulation(
                        parameters=resolved,
                        theta=theta,
                        results=evaluated,
                        predicted=predicted,
                        context=context,
                        failure=failure,
                    )

        return Simulation(
            parameters=resolved,
            theta=theta,
            results=evaluated,
            predicted=predicted,
            observations=observations,
            context=context,
        )

    # -- batched simulation (W3.1) --------------------------------------------

    @overload
    def simulate_many(
        self,
        count: int,
        *,
        values: ArrayLike | Sequence[Mapping[str, Value] | ArrayLike] | None = ...,
        observe: bool = ...,
        rng: np.random.Generator | None = ...,
        stream: str = ...,
        executor: Executor | None = ...,
        chunk_size: int | None = ...,
        as_chunks: Literal[False] = ...,
        on_chunk: ChunkHook | None = ...,
        native: bool | None = ...,
        sharder: ChunkSharder | None = ...,
        context: Any = ...,
    ) -> SimulationBatch: ...

    @overload
    def simulate_many(
        self,
        count: int,
        *,
        values: ArrayLike | Sequence[Mapping[str, Value] | ArrayLike] | None = ...,
        observe: bool = ...,
        rng: np.random.Generator | None = ...,
        stream: str = ...,
        executor: Executor | None = ...,
        chunk_size: int | None = ...,
        as_chunks: Literal[True],
        on_chunk: ChunkHook | None = ...,
        native: bool | None = ...,
        sharder: ChunkSharder | None = ...,
        context: Any = ...,
    ) -> Iterator[SimulationBatch]: ...

    def simulate_many(
        self,
        count: int,
        *,
        values: ArrayLike | Sequence[Mapping[str, Value] | ArrayLike] | None = None,
        observe: bool = False,
        rng: np.random.Generator | None = None,
        stream: str = "simulate",
        executor: Executor | None = None,
        chunk_size: int | None = None,
        as_chunks: bool = False,
        on_chunk: ChunkHook | None = None,
        native: bool | None = None,
        sharder: ChunkSharder | None = None,
        context: Any = None,
    ) -> SimulationBatch | Iterator[SimulationBatch]:
        """Run the forward model *count* times: an SBI budget, in one call.

        Closes ``inference.md`` limitation 17.5 ("``simulate`` is one draw").
        The loop is the reference semantics and every executor must reproduce
        it exactly:

            ``simulate_many(n, stream=s)`` returns, in order, exactly what
            ``[simulate(rng=child) for child in rng(s).spawn(n)]`` returns.

        The per-draw generators are :meth:`numpy.random.Generator.spawn`
        children of the batch sub-stream, derived **by index**, so draw *i* is
        the same draw whether it ran in chunk 1 or chunk 7, serially or in a
        worker process. ``simulate``'s own advance-the-stream behaviour could
        not give that: it makes draw *i* depend on how many draws preceded it
        *in this process*, which is precisely what a partitioned budget cannot
        promise.

        Parameters
        ----------
        count
            How many draws. ``0`` gives an empty batch rather than an error.
        values
            ``None`` draws each θ from the joint prior on the batch sub-stream
            — the SBI budget idiom. An array of shape ``(count, free_size)``,
            or a sequence of *count* mappings or vectors, simulates at given θ:
            the simulation-based-calibration idiom, where the θ are the ones
            whose rank statistics are being checked.
        observe
            Also draw noisy observations for every draw
            (:meth:`Dataset.draw_observation`).
        rng
            Override the batch sub-stream with a generator of your own. It is
            spawned from, never drawn from directly, so partition independence
            survives the override.
        stream
            Batch sub-stream name; see :meth:`rng`.
        executor
            Anything with :class:`~ampere.core.simulate.Executor`'s ``map``.
            ``None`` is :class:`~ampere.core.simulate.SerialExecutor`.
            :class:`~ampere.core.simulate.ProcessExecutor` is the route for a
            slow external simulator; a
            :class:`~ampere.core.simulate.ThreadExecutor` suits an I/O-bound
            wrapper; dask, ray and ``MPIPoolExecutor`` satisfy the protocol as
            they stand.
        chunk_size
            How many simulations may exist at once. ``None`` is one chunk.
        as_chunks
            Return an iterator of :class:`~ampere.core.simulate.SimulationBatch`
            chunks instead of one batch, so a budget larger than memory can be
            written straight to a training set
            (:func:`~ampere.results.training.write_training_set` takes the
            iterator). The chunks are produced lazily: nothing is simulated,
            and the sub-stream is not advanced, until the iterator is consumed.
        on_chunk
            Called with each chunk's index *before* that chunk is simulated —
            the device-placement hook (``ChunkHook``). With ``chunk_size=1`` it
            is what guarantees a model-parallel simulator is never asked to
            hold two simulations at once.
        native
            Whether to run each chunk through the **backend's own vectorised
            forward path** (W3.1 slice 2): one ``torch.func.vmap`` or
            ``jax.vmap`` over the chunk instead of *n* Python calls, with the
            observations drawn natively too where the backend can. ``None``
            (the default) uses it when it is available and falls back to the
            loop when it is not, recording which happened in the batch's
            ``provenance``; ``True`` requires it, and refuses **by name** when
            a part is not ``BATCHABLE``, an executor was given, or the backend
            registers no realisation; ``False`` forces the loop.

            Per chunk, always — never over the whole budget, which is the
            single-device memory trap the executor design exists to avoid
            (``DEVELOPMENT_PLAN.md`` §2, *Batched simulation*). Everything else
            is unchanged: the same θ, the same per-draw child generators
            derived by index, the same ``Simulation`` objects. What is *not*
            reproduced draw-for-draw is native noise, because a backend's
            random stream is not numpy's — a natively drawn budget is a draw
            from the same distribution, not the same draw, and
            ``provenance['sample_backend']`` says which stream produced it.
        sharder
            A :class:`~ampere.core.simulate.ChunkSharder` spreading one chunk's
            vectorised evaluation over several devices. ``None`` is the
            single-device case. Only the native path consults it.
        context
            **W5.10**, filling the slot Fable's horizon note of 2026-09-09
            reserved: a :class:`~ampere.core.simulate.ContextPrior` the
            per-draw observation context is drawn from. ``None`` — the default
            — draws every observation at the observed containers' own
            uncertainties, exactly as every budget before this item did.

            A context is drawn **per simulation**, from the prior, on its own
            ``f"{stream}.context"`` sub-stream spawned by index, so a budget's
            θ and its noise are unchanged by the existence of the argument and
            draw *i*'s context does not depend on the chunking; the contexts
            are materialised a chunk at a time, so a budget larger than memory
            never holds them all. Each draw's context replaces its datasets'
            uncertainties for that draw only
            (:meth:`Dataset.contextual_observed`), which is what makes the
            drawn observation carry its own error bars — and therefore what
            lets an embedding see the context through the encoding's per-row
            ``log_sigma`` column with no layout change (``encoding.md`` §3).
            It is recorded on every :class:`Simulation`, and the *prior's*
            description in the batch's ``provenance["simulation_context"]``.

            ``ampere.core.simulate`` ships three: :class:`ScaledSigma`,
            :class:`SigmaArchive` and :class:`SignalToNoise`. A context with
            ``observe=False``, or on a problem declaring a joint noise group,
            is **refused by name**. Since **W5.29** it runs on the native
            batched path too: the chunk's per-draw sigmas are handed to the
            realisation's sampler as one batch, so a context budget is
            vectorised like any other and its provenance says so.

        Returns
        -------
        SimulationBatch or Iterator[SimulationBatch]
            Every draw, failures included: ``inference.md`` §13's
            reject-and-record needs the record. ``batch[i]`` is the *i*-th
            :class:`Simulation`, so every consumer of the single-draw contract
            keeps working.

        Notes
        -----
        **Failure accounting is the parent's.** Draws are recorded on *this*
        problem, in draw order, whichever process ran them — so
        :attr:`failure_counts` is right after a pooled budget, which
        ``inference.md`` limitation 17.7 says it would not otherwise be. A
        draw the executor lost entirely (a timeout, a dead worker) is recorded
        as :attr:`FailureReason.EXECUTION_FAILED`, distinct from a simulator
        that said no, and it still carries its θ because θ is drawn here
        before the work goes out.

        Examples
        --------
        >>> import numpy as np, astropy.units as u, scipy.stats as st
        >>> from ampere.core import Model, Parameter, Spectrum
        >>> class Line(Model):
        ...     def __init__(self, grid):
        ...         self.register_buffer("grid", grid, unit=u.micron)
        ...         self.register_parameter(Parameter("slope", st.uniform(0.0, 4.0)))
        ...     def evaluate(self, **values):
        ...         ctx = self.context(values)
        ...         return Spectrum(ctx["grid"] * u.micron, ctx["grid"] * ctx["slope"] * u.Jy)
        >>> grid = np.array([1.0, 2.0, 3.0])
        >>> observed = Spectrum(grid * u.um, [2.0, 4.0, 6.0] * u.Jy, uncertainty=[0.1] * 3 * u.Jy)
        >>> problem = FittingProblem(Line(grid), [Dataset(observed)], seed=20260902)
        >>> batch = problem.simulate_many(4, observe=True)
        >>> batch.theta.shape, bool(batch.failed.any())
        ((4, 1), False)
        >>> batch.observations['default'].values.shape
        (4, 3)
        >>> batch[2].observations['default'].values.tolist() == (
        ...     batch.observations['default'].values[2].tolist()
        ... )
        True
        """
        chunks = self._simulate_chunks(
            count,
            values=values,
            observe=observe,
            rng=rng,
            stream=stream,
            executor=executor,
            chunk_size=chunk_size,
            on_chunk=on_chunk,
            native=native,
            sharder=sharder,
            context=context,
        )
        if as_chunks:
            return chunks
        collected = list(chunks)
        if not collected:
            return SimulationBatch((), stream=stream)
        return SimulationBatch.concatenate(collected)

    def _simulate_chunks(
        self,
        count: int,
        *,
        values: ArrayLike | Sequence[Mapping[str, Value] | ArrayLike] | None,
        observe: bool,
        rng: np.random.Generator | None,
        stream: str,
        executor: Executor | None,
        chunk_size: int | None,
        on_chunk: ChunkHook | None,
        native: bool | None = None,
        sharder: ChunkSharder | None = None,
        context: Any = None,
    ) -> Iterator[SimulationBatch]:
        """The generator behind :meth:`simulate_many`; one chunk at a time."""
        if isinstance(count, bool) or not isinstance(count, (int, np.integer)):
            raise DatasetError(f"a simulation budget must be an integer, got {count!r}.")
        prior = self._context_prior(context, observe=observe)
        count = int(count)
        bounds = chunk_bounds(count, chunk_size)
        rows = self._batch_values(values, count)
        runner: Executor = SerialExecutor() if executor is None else executor
        if not callable(getattr(runner, "map", None)):
            raise DatasetError(
                f"executor= needs a map(fn, items) returning results in item order, and "
                f"{type(runner).__name__} has none. concurrent.futures.Executor's shape is the "
                f"protocol (ampere.core.simulate.Executor), which dask's Client.get_executor(), "
                f"ray's executor wrappers and mpi4py's MPIPoolExecutor already satisfy."
            )
        task = self._batch_task(runner)
        batched = isinstance(runner, SerialExecutor) and self._batch_evaluable()
        serial = isinstance(runner, SerialExecutor)
        wants_native = native is not False and not batched
        native_path = (
            self._native_batch(
                required=bool(native),
                serial=serial,
                observe=observe,
                sharder=sharder,
                context=prior,
            )
            if wants_native
            else None
        )
        parent = self.rng(stream) if rng is None else rng
        # W5.10: the context prior draws on its **own** sub-stream, spawned by
        # index exactly as the draws are. Two consequences, both deliberate.
        # A budget's theta and its noise are bit-for-bit what they were before
        # this item existed, because nothing was taken from the draw stream;
        # and draw i's context is the same context however the budget was
        # chunked, which is the partition independence simulate_many promises
        # of everything else. inference.md §12: a context prior draws from the
        # run's own seed derivation and never from a fresh generator, so an
        # rng= override -- which names the *draw* stream -- leaves it here.
        context_parent = None if prior is None else self.rng(f"{stream}.context")
        observed = (
            None
            if prior is None
            else {label: dataset.observed for label, dataset in self.datasets.items()}
        )

        for index, (start, stop) in enumerate(bounds):
            if on_chunk is not None:
                on_chunk(index)
            children = _spawn(parent, stop - start, stream)
            contexts: list[ObservationContext | None] = [None] * (stop - start)
            if prior is not None and context_parent is not None and observed is not None:
                # One context per simulation, drawn a chunk at a time so that a
                # budget larger than memory never holds the whole set of sigma
                # patterns -- the grouping by chunk_size the item asks for.
                contexts = [
                    prior.draw(child, observed)
                    for child in _spawn(context_parent, stop - start, f"{stream}.context")
                ]
            requests: list[_DrawRequest] = []
            for position, child in enumerate(children):
                draw = start + position
                resolved = (
                    dict(self._mapping.merged.sample(child))
                    if rows is None
                    else self._resolve(rows[draw])
                )
                requests.append(_DrawRequest(draw, resolved, child, observe, contexts[position]))
            provenance = self._batch_provenance(
                native_path, batched=batched, observe=observe, context=prior
            )
            with self._suspend_recording():
                if native_path is not None:
                    try:
                        outcomes: Sequence[Any] = native_path.run(requests, observe)
                    except Exception:
                        # Auto means "use it if it works". A chunk the native
                        # path could not produce is run by the loop -- the same
                        # theta, the same child generators, the same draws --
                        # and the batch records that it was, so a training set
                        # never claims a provenance it does not have. With
                        # native=True the caller asked for the native path by
                        # name and gets the failure rather than a silent
                        # substitution.
                        if native:
                            raise
                        native_path = None
                        provenance = self._batch_provenance(
                            None, batched=batched, observe=observe, context=prior
                        )
                        outcomes = list(runner.map(task, requests))
                elif batched:
                    outcomes = self._run_batched(requests)
                else:
                    outcomes = list(runner.map(task, requests))
            yield SimulationBatch(
                tuple(self._collect(requests, outcomes)),
                stream=stream,
                offset=start,
                provenance=provenance,
            )

    def _batch_values(
        self,
        values: ArrayLike | Sequence[Mapping[str, Value] | ArrayLike] | None,
        count: int,
    ) -> list[Any] | None:
        """One θ per draw, or ``None`` for "draw them from the prior"."""
        if values is None:
            return None
        if isinstance(values, Mapping):
            raise DatasetError(
                f"simulate_many's values= is one θ per draw — an array of shape "
                f"({count}, {self.free_size}), or a sequence of {count} mappings or vectors — "
                f"not one mapping. Pass [values] * {count} if every draw really is at the same "
                f"θ; simulating one point repeatedly is a deliberate thing to ask for and not "
                f"something to arrive at by accident."
            )
        if isinstance(values, np.ndarray):
            if values.ndim != 2 or values.shape != (count, self.free_size):
                raise DatasetError(
                    f"simulate_many's values= array has shape {values.shape}, but this problem "
                    f"has {self.free_size} free dimension(s) and the budget is {count}, so it "
                    f"must be {(count, self.free_size)}."
                )
            return list(values)
        rows = list(values)
        if len(rows) != count:
            raise DatasetError(
                f"simulate_many(count={count}) was given {len(rows)} θ; values= carries one per "
                f"draw."
            )
        return rows

    def _batch_task(self, runner: Executor) -> Callable[[_DrawRequest], Any]:
        """The picklable callable the executor maps, and where the problem travels.

        A :class:`~ampere.core.simulate.ProcessExecutor` is told to broadcast
        this problem, so it is pickled **once per worker** at pool start-up
        rather than once per draw; every other executor gets a task that
        carries the problem with it. The picklability check happens here, with
        a message that names the problem, rather than as an opaque
        ``PicklingError`` from inside a worker's bootstrap.
        """
        if isinstance(runner, ProcessExecutor):
            self._assert_picklable()
            runner.broadcast(self)
            return _simulate_shared
        return _SimulateTask(self)

    def _assert_picklable(self) -> None:
        try:
            # A **round trip**, not a dump. Slice 1 checked only that the
            # problem could be written, which is all a forked worker needs: it
            # inherits the parent's objects by memory. Since W3.1 slice 2 the
            # default start method is forkserver, so the worker genuinely
            # reconstructs the problem, and a class that writes but does not
            # read is a failure inside a worker bootstrap rather than a
            # sentence here naming the problem.
            pickle.loads(pickle.dumps(self))
        except Exception as error:
            raise DatasetError(
                f"this fitting problem cannot be sent to a worker process: {error}. A process "
                f"pool pickles the problem once per worker, so every model, instrument, "
                f"likelihood and prior in it must pickle — the usual culprit is a lambda, a "
                f"local class, or an open file or device handle held on a model. Define the "
                f"model at module scope, or run the budget with the serial or thread executor."
            ) from error

    def _context_prior(self, context: Any, *, observe: bool) -> ContextPrior | None:
        """Resolve ``simulate_many(context=...)`` into a prior, or refuse by name.

        **W5.10** fills the slot this argument reserved. What is accepted is
        ``None`` (the observation's own uncertainties, as every budget before
        this item) or a :class:`~ampere.core.simulate.ContextPrior` — anything
        with ``draw(rng, observed)`` and ``describe()``, checked structurally
        like every other protocol here. Two things are refused rather than
        worked around, and each of them is a claim this code could not honestly
        make:

        * **a context with** ``observe=False``. The context is the noise level
          an observation is drawn at; a budget that draws no observations
          would record a context that changed nothing, which is precisely the
          provenance-claiming-more-than-happened trap the reserved slot was
          refused for.
        * **a context on a problem with a joint noise group** (W5.9). A
          group's sigma is read from the *first* dataset's observed container
          and its channels are drawn in one correlated call; substituting a
          per-dataset sigma pattern under it is a design question about what a
          context even means for correlated channels, and guessing at it would
          put a training set on disk whose cross-covariance came from one
          dataset's context and whose values came from another's.
        """
        if context is None:
            return None
        if not isinstance(context, ContextPrior):
            raise DatasetError(
                f"simulate_many's context= is a ContextPrior: an object with "
                f"draw(rng, observed) -> ObservationContext and describe() -> mapping. "
                f"ampere.core.simulate ships ScaledSigma, SigmaArchive and SignalToNoise, and "
                f"a prior of your own needs only those two methods. Got {context!r}."
            )
        if not observe:
            raise DatasetError(
                "simulate_many was given a context= and observe=False. An observation context "
                "is the noise level the observations are drawn at, so a budget that draws none "
                "would record a context that did nothing. Pass observe=True, or drop context=."
            )
        if self.datasets.joint:
            raise DatasetError(
                f"simulate_many's context= is not implemented for a problem with a joint noise "
                f"group, and this one declares {sorted(self.datasets.joint)}. A group's sigma is "
                f"read from the first of its datasets and its channels are drawn in one "
                f"correlated call (W5.9), so what a per-dataset context means for the "
                f"cross-covariance is a design question rather than a detail. Simulate the "
                f"group's datasets without a context, or vary the noise level through a fitted "
                f"scale parameter instead."
            )
        return context

    def _native_batch(
        self,
        *,
        required: bool,
        serial: bool,
        observe: bool,
        sharder: ChunkSharder | None,
        context: ContextPrior | None = None,
    ) -> _NativeBatch | None:
        """The realised backend's vectorised forward path, or ``None`` for the loop.

        W3.1 slice 2. Three conditions, and each is a refusal by name rather
        than a silent absence when ``native=True`` asked for the path:

        * **the executor is the serial one.** A pool partitions the *draws*, a
          ``vmap`` evaluates them together; they are alternative ways of
          spending one chunk, and the caller who passed an executor chose. The
          same rule ``evaluate_batch`` follows on the reference backend.
        * **every part declares** ``BATCHABLE``, which is
          ``problem.batchable``, aggregated conjunctively. The commonest part
          that does not is ``QuasisepGP``, whose celerite2 primitives register
          no batching rule — and although a *prediction* never touches the GP
          solve, the flag is a statement about the composed problem, and
          honouring it here rather than reasoning about which parts a
          prediction happens to use is what keeps one declaration from meaning
          two things.
        * **the backend has a realisation offering** ``simulate_batched``, and
          that realisation agrees with the contract path at the reference
          point (:class:`_NativeBatch`).

        With ``native=None`` — the default — any of those failing means the
        loop runs and the batch's provenance says ``simulate_batched`` was
        false. Nothing is lost by that: the loop is the semantics.

        An **observation context** (W5.10) is not a fourth condition. W5.10
        refused it here, because the per-draw sigma reached the container and
        not the realisation; since **W5.29** the realisation's native sampler
        takes a per-draw sigma batch (``sample_observations(..., sigma=)``,
        ``inference.md`` §13), so a context budget runs on the native path like
        any other and its provenance says ``simulate_batched`` true. A
        realisation whose sampler does not accept ``sigma=`` is found by the
        trial draw (:meth:`_NativeBatch._check_sampler`) and its observations
        are drawn on the numpy path at each draw's context — the prediction
        stays vectorised either way.
        """
        if not serial:
            if required:
                raise DatasetError(
                    f"simulate_many(native=True) was asked for the backend's vectorised "
                    f"forward path, but an executor was given as well "
                    f"({type(self).__name__}'s draws would be partitioned across workers). A "
                    f"pool distributes simulations and a vmap evaluates them together; they "
                    f"are alternative ways of spending one chunk. Drop executor=, or drop "
                    f"native=True."
                )
            return None
        if not self.batchable:
            if required:
                raise DatasetError(
                    f"simulate_many(native=True) needs a problem every part of which declares "
                    f"BATCHABLE, and this one declares batchable=False "
                    f"({self.capabilities}). One part is enough to withdraw the claim, because "
                    f"a vmap is over the composed function; ampere.backends.*.QuasisepGP is "
                    f"the usual answer. Run it with native=False, or with the default, which "
                    f"falls back to the loop."
                )
            return None
        try:
            return _NativeBatch(
                self, observe=observe, sharder=sharder, contextual=context is not None
            )
        except Exception:
            if required:
                raise
            return None

    def _batch_provenance(
        self,
        native_path: _NativeBatch | None,
        *,
        batched: bool,
        observe: bool,
        context: Any,
    ) -> dict[str, Any]:
        """How a chunk was produced, for the training set's root attributes.

        ``simulate_batched`` is ``True`` only for the backend's vectorised
        path: the reference backend's ``evaluate_batch`` is a *model's* batch
        call rather than a lowered problem's, and conflating the two would make
        the attribute unable to answer the question it exists for.
        ``sample_backend`` names the arithmetic that drew the noise, which is
        ``"reference"`` whenever ``LikelihoodFamily.sample`` did — including on
        a torch or jax problem whose observations came from the loop.

        ``simulation_context`` is the per-draw observation context (**W5.10**,
        filling the slot Fable's horizon note of 2026-09-09 reserved):
        ``"none"`` for a budget drawn at the observation's own uncertainties,
        and otherwise the **prior's own** description
        (:meth:`~ampere.core.simulate.ContextPrior.describe`) as canonical
        JSON. The prior, not the draws: what each draw got is recorded on the
        draw (:attr:`Simulation.context`) and, for a stored budget, in the
        training set's ``context`` group, because a context is per simulation
        and a batch attribute could only ever name the distribution.
        """
        provenance: dict[str, Any] = {
            "simulate_batched": native_path is not None,
            "evaluate_batch": bool(batched),
            "simulation_context": _context_description(context),
        }
        if observe:
            provenance["sample_backend"] = (
                self.backend
                if native_path is not None and native_path.samples_natively
                else "reference"
            )
        return provenance

    def _batch_evaluable(self) -> bool:
        """Whether every compiled model can evaluate a table of θ in one call."""
        return bool(self._compiled) and all(
            _supports_batch_evaluation(instance) for instance in self._compiled.values()
        )

    def _run_batched(self, requests: Sequence[_DrawRequest]) -> list[Simulation]:
        """The chunk through every model's :meth:`~ampere.core.transform.Model.evaluate_batch`.

        A batch call is **one** call: if it raises a declared simulator failure,
        every draw in the chunk is flagged with it, because a table that came
        back broken says nothing about which row broke it. A simulator whose
        failures are per row should return per-row NaNs, which are classified
        per draw exactly as they are on the loop.
        """
        routed = [self._mapping.distribute(request.values) for request in requests]
        per_model: dict[str, Sequence[ModelResult]] = {}
        try:
            for label, instance in self._compiled.items():
                per_model[label] = instance.call_batch([dict(one.get(label, {})) for one in routed])
        except self._failure_types as error:
            failure = _failure_from(_reason_for(error), error, _where(error))
            return [
                Simulation(
                    parameters=request.values,
                    theta=self._mapping.merged.pack(request.values),
                    context=request.context,
                    failure=failure,
                )
                for request in requests
            ]
        return [
            self._run_simulation(
                request.values,
                request.generator,
                observe=request.observe,
                results={label: produced[position] for label, produced in per_model.items()},
                context=request.context,
            )
            for position, request in enumerate(requests)
        ]

    def _collect(
        self, requests: Sequence[_DrawRequest], outcomes: Sequence[Any]
    ) -> list[Simulation]:
        """Turn what the executor returned into draws, recording failures in order."""
        if len(outcomes) != len(requests):
            raise DatasetError(
                f"the executor returned {len(outcomes)} result(s) for {len(requests)} draw(s). "
                f"An Executor's map must return one result per item, in item order."
            )
        draws: list[Simulation] = []
        for request, outcome in zip(requests, outcomes, strict=True):
            if isinstance(outcome, Simulation):
                draw = outcome
            elif isinstance(outcome, ExecutionFailure):
                draw = Simulation(
                    parameters=request.values,
                    theta=self._mapping.merged.pack(request.values),
                    context=request.context,
                    failure=Failure(
                        reason=FailureReason.EXECUTION_FAILED,
                        message=outcome.message,
                        where="executor",
                        exception_type=outcome.exception_type,
                        values=_scalars(request.values),
                    ),
                )
            else:
                raise DatasetError(
                    f"the executor returned {type(outcome).__name__} for draw {request.index}; "
                    f"an Executor's map returns whatever the mapped callable returned, and "
                    f"ampere's returns a Simulation."
                )
            self._record(draw.failure)
            draws.append(draw)
        return draws

    @contextlib.contextmanager
    def _suspend_recording(self) -> Iterator[None]:
        """Stop :meth:`_record` while a batch runs, so the parent records once, in order."""
        previous = self._recording
        self._recording = False
        try:
            yield
        finally:
            self._recording = previous

    # -- composition-time validation ------------------------------------------

    def validate(self) -> None:
        """Run the composition-time checks: step (5) of the lifecycle.

        Evaluates each compiled model once at :attr:`reference_values`, pushes
        the result through every instrument, and calls
        :meth:`Dataset.check_alignment`, which is where a shape mismatch, a unit
        mismatch, a censoring declaration the family cannot consume, an
        unimplemented latent combination and a mis-sized latent block are all
        refused. Idempotent; called automatically unless ``validate=False``.
        """
        if self._validated:
            return
        routed = self._mapping.distribute(dict(self.reference_values))
        results = self._evaluate_models(routed)
        self._run_alignment_checks(results, routed)

    def _run_alignment_checks(
        self,
        results: Mapping[str, ModelResult],
        routed: Mapping[str, Mapping[str, Value]],
    ) -> None:
        for label, dataset in self.datasets.items():
            predicted = dataset.predict(results[self._bindings[label]], routed.get(label))
            dataset.check_alignment(predicted)
        self._validated = True

    @property
    def validated(self) -> bool:
        """Whether the composition-time checks have run."""
        return self._validated

    # -- internals ------------------------------------------------------------

    def _resolve(self, values: Mapping[str, Value] | ArrayLike | None) -> dict[str, Value]:
        if values is None:
            return dict(self.reference_values)
        return dict(self._mapping.merged.complete(values))

    def _evaluate_models(self, routed: Mapping[str, Mapping[str, Value]]) -> dict[str, ModelResult]:
        """Evaluate each model **once** per θ, however many datasets read it.

        Load-bearing, not an optimisation. The commonest joint fit in ampere's
        target scope is one model producing several channels — a low-resolution
        SED and high-resolution windows, the RA and Dec time series of one
        reflex orbit — read by several datasets. Evaluating per dataset would
        multiply the cost of the expensive half of the loop by the number of
        datasets, and would also make a stochastic model inconsistent with
        itself inside a single ``log_prob``: two datasets would be scored
        against two *different* realisations of the same parameters. Each
        dataset takes its own channel out of the one shared result through
        :meth:`~ampere.core.results_schema.ModelResult.require`, via
        :meth:`~ampere.core.transform.Instrument.bind`.
        """
        results: dict[str, ModelResult] = {}
        for label, instance in self._compiled.items():
            try:
                results[label] = instance(dict(routed.get(label, {})))
            except Exception as error:
                # Tag and re-raise unchanged: FittingProblem decides whether an
                # exception is an unscoreable point or a bug by catching a
                # *declared* tuple of types, so wrapping a user simulator's own
                # exception class here would defeat that test — and the original
                # traceback is what a genuine bug needs.
                _tag(error, FailureReason.MODEL_FAILED, label)
                raise
        return results

    def _joint_log_likelihood(
        self, routed: Mapping[str, Mapping[str, Value]]
    ) -> tuple[float, dict[str, float], Failure | None]:
        """The sum over datasets, with §4.5's failure signalling wrapped round it."""
        try:
            results = self._evaluate_models(routed)
        except self._failure_types as error:
            where = _where(error)
            return (
                -math.inf,
                {},
                _failure_from(_reason_for(error), error, where, routed.get(where)),
            )

        # Deferred validation runs *inside* this loop, on the predicted
        # container the loop computes anyway. Running it beforehand, as an
        # earlier version did, cost two chain evaluations on the first call —
        # the very cost validate=False exists to avoid — and, worse, put
        # dataset.predict outside the try below, so a declared simulator
        # failure escaped log_prob as an exception on the first evaluation and
        # returned -inf on every later one. Whether a run died then depended on
        # whether the sampler's first proposal happened to be scoreable.
        validating = not self._validated
        contributions: dict[str, float] = {}
        grouped: dict[str, FunctionSamples] = {}
        total = 0.0
        for label, dataset in self.datasets.items():
            values = routed.get(label)
            split = dataset.route(values) if values is not None else None
            try:
                predicted = dataset.predict(results[self._bindings[label]], routed=split)
            except self._failure_types as error:
                return (
                    -math.inf,
                    contributions,
                    _failure_from(
                        FailureReason.INSTRUMENT_FAILED,
                        error,
                        label,
                        (split or {}).get(INSTRUMENT_COMPONENT),
                    ),
                )
            if validating:
                # Raises for a genuine composition error — a shape or unit
                # mismatch is a broken problem, not an unscoreable point — and
                # fixes the retained-sample count this dataset is held to.
                dataset.check_alignment(predicted)
            # W5.9: a dataset a joint noise group claims is not scored here.
            # Its residual enters the group's one term instead, which is taken
            # after this loop — the first time this contract's per-dataset
            # decomposition is not one term per dataset (inference.md §4).
            if self.datasets.group_of(label) is not None:
                grouped[label] = predicted
                continue
            try:
                contribution = dataset.log_likelihood_of(predicted, routed=split)
            except self._failure_types as error:
                reason = _classify_likelihood_failure(dataset, predicted)
                return (
                    -math.inf,
                    contributions,
                    _failure_from(reason, error, label, (split or {}).get(LIKELIHOOD_COMPONENT)),
                )
            if math.isnan(contribution) or contribution == math.inf:
                return (
                    -math.inf,
                    contributions,
                    Failure(
                        FailureReason.NON_FINITE_LOG_LIKELIHOOD,
                        f"the likelihood returned {contribution}, which is neither a density nor "
                        f"an impossibility. NaN usually means a prediction that is NaN on a "
                        f"retained sample; +inf means a degenerate, infinitely peaked density, "
                        f"and both would otherwise be stored per draw as an Evaluation whose "
                        f"log_likelihood contradicts its log_prob.",
                        where=label,
                    ),
                )
            contributions[label] = contribution
            total += contribution
        for group in self.datasets.joint:
            try:
                contribution = self.datasets.group_log_likelihood(group, grouped, routed)
            except self._failure_types as error:
                return (
                    -math.inf,
                    contributions,
                    _failure_from(FailureReason.LIKELIHOOD_FAILED, error, group, routed.get(group)),
                )
            if math.isnan(contribution) or contribution == math.inf:
                return (
                    -math.inf,
                    contributions,
                    Failure(
                        FailureReason.NON_FINITE_LOG_LIKELIHOOD,
                        f"the joint noise group returned {contribution}, which is neither a "
                        f"density nor an impossibility.",
                        where=group,
                    ),
                )
            contributions[group] = contribution
            total += contribution
        if validating:
            self._validated = True
        return total, contributions, None

    def __repr__(self) -> str:
        models = list(self._compiled)
        return (
            f"<FittingProblem {models} -> {list(self.datasets)}, "
            f"{self.free_size} free dimension(s), {self.capabilities}>"
        )


# ---------------------------------------------------------------------------
# Module-level helpers
# ---------------------------------------------------------------------------


def _normalise_models(model: Model | Mapping[str, Model], model_label: str) -> dict[str, Model]:
    if isinstance(model, Model):
        return {_check_label(model_label, "model label"): model}
    if not isinstance(model, Mapping):
        raise DatasetError(
            f"a FittingProblem takes a Model, or a mapping of label to Model for a multi-object "
            f"fit, got {type(model).__name__}."
        )
    if not model:
        raise DatasetError("a FittingProblem needs at least one model.")
    normalised: dict[str, Model] = {}
    for label, instance in model.items():
        if not isinstance(instance, Model):
            raise DatasetError(
                f"model {label!r} is {type(instance).__name__}, not a Model. Subclass Model and "
                f"implement evaluate()."
            )
        normalised[_check_label(label, "model label")] = instance
    return normalised


class _TaggedFailure(Exception):
    """Carries a reason and a location from where a failure happened to where it is caught."""

    def __init__(self, reason: FailureReason, where: str) -> None:
        super().__init__(reason, where)
        self.reason = reason
        self.where = where


def _tag(error: BaseException, reason: FailureReason, where: str) -> None:
    """Attach a reason and a location to an exception without changing its type.

    Best-effort. ``BaseException`` always provides a ``__dict__``, so a
    ``__slots__`` subclass is fine, but a class overriding ``__setattr__`` — a
    frozen dataclass or ``attrs`` exception, which a wrapped external code may
    well use — refuses the assignment. Losing the tag costs a less specific
    failure reason; letting the ``AttributeError`` out of the ``except`` block
    that is trying to *handle* a failure would replace an unscoreable point with
    a crash, which is much worse.
    """
    try:
        error._ampere_failure = _TaggedFailure(reason, where)  # pyrefly: ignore[missing-attribute] -- a tag on any exception
    except Exception:  # an untaggable exception is still a failure
        pass


def _reason_for(error: BaseException) -> FailureReason:
    tagged = getattr(error, "_ampere_failure", None)
    return tagged.reason if isinstance(tagged, _TaggedFailure) else FailureReason.MODEL_FAILED


def _where(error: BaseException) -> str:
    tagged = getattr(error, "_ampere_failure", None)
    return tagged.where if isinstance(tagged, _TaggedFailure) else ""


def _classify_likelihood_failure(dataset: Dataset, predicted: FunctionSamples) -> FailureReason:
    """Distinguish "the simulator returned NaNs" from "the covariance would not factorise".

    ``DEVELOPMENT_PLAN.md`` §4.5 names both, and the remedies are different: one
    is the model's fault and the other the kernel's. The O(N) scan happens only
    on the cold path — a point that has already failed — so the hot loop pays
    nothing for the distinction.
    """
    weights = (
        np.asarray(dataset.observed.weights()).ravel() * np.asarray(predicted.weights()).ravel()
    )
    retained = np.asarray(predicted.values).ravel()[weights > 0.0]
    if retained.size and not bool(np.all(np.isfinite(retained))):
        return FailureReason.NON_FINITE_PREDICTION
    return FailureReason.LIKELIHOOD_FAILED


# ---------------------------------------------------------------------------
# Batched simulation: the work item, the task, the spawn rule
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class _DrawRequest:
    """One draw's work, as it travels to whatever will run it.

    θ is already resolved and the generator has already been advanced past the
    prior draw, so a worker does no randomness of its own beyond drawing the
    observation — which is what makes the result independent of where the work
    ran, and what lets a draw killed by a timeout still report its θ.
    """

    index: int
    values: Mapping[str, Value]
    generator: np.random.Generator
    observe: bool
    #: **W5.10**: this draw's observation context, or ``None``. Plain data
    #: (sigma arrays and a small record), so it pickles to a worker exactly as
    #: the rest of the request does.
    context: ObservationContext | None = None


class _SimulateTask:
    """A picklable callable running one draw of *problem*.

    Carries the problem, so it works with any executor — including a plain
    ``concurrent.futures.ProcessPoolExecutor`` a user passes in, which cannot be
    told to broadcast. :class:`~ampere.core.simulate.ProcessExecutor` is told,
    and uses :func:`_simulate_shared` instead.
    """

    __slots__ = ("_problem",)

    def __init__(self, problem: FittingProblem) -> None:
        self._problem = problem

    def __call__(self, request: _DrawRequest) -> Simulation:
        return self._problem._run_simulation(
            request.values,
            request.generator,
            observe=request.observe,
            context=request.context,
        )


def _simulate_shared(request: _DrawRequest) -> Simulation | ExecutionFailure:
    """Run one draw against the problem this worker was given at start-up."""
    problem = worker_shared()
    if problem is None:  # pragma: no cover - only if a pool is reused unbroadcast
        return ExecutionFailure(
            message=(
                "this worker process was never given a fitting problem; "
                "ProcessExecutor.broadcast was not called before map"
            ),
            exception_type="RuntimeError",
        )
    return problem._run_simulation(
        request.values, request.generator, observe=request.observe, context=request.context
    )


class _EvaluateTask:
    """A picklable callable evaluating one θ of *problem*, as ``_SimulateTask`` simulates one."""

    __slots__ = ("_problem",)

    def __init__(self, problem: FittingProblem) -> None:
        self._problem = problem

    def __call__(self, vector: np.ndarray) -> Evaluation:
        return self._problem.evaluate(vector)


def _evaluate_shared(vector: np.ndarray) -> Evaluation | ExecutionFailure:
    """Evaluate one θ against the problem this worker was given at start-up."""
    problem = worker_shared()
    if problem is None:  # pragma: no cover - only if a pool is reused unbroadcast
        return ExecutionFailure(
            message=(
                "this worker process was never given a fitting problem; "
                "ProcessExecutor.broadcast was not called before map"
            ),
            exception_type="RuntimeError",
        )
    return problem.evaluate(vector)


#: How closely a native chunk must agree with the contract path at the one
#: point that is checked, and deliberately the same numbers
#: ``ampere.core.realise`` uses for the density: the two are the same kind of
#: claim ("this backend computes *this* problem"), so they are held to the same
#: standard rather than to two numbers that could drift apart.
_NATIVE_AGREEMENT_RTOL = 1e-6
_NATIVE_AGREEMENT_ATOL = 1e-6


class _NativeBatch:
    """A realised problem's vectorised forward path, checked and ready to use.

    The native half of ``inference.md`` §13's *batched form* (W3.1 slice 2).
    ``simulate_many`` builds one of these lazily, once per call, and then hands
    it a chunk at a time; if it cannot be built the loop runs and the batch says
    so in its provenance.

    **What it does not change.** The loop is still the semantics: the same θ,
    the same per-draw child generators derived by index, the same
    ``Simulation`` objects with the same channels, the same failure records.
    What changes is *where the arithmetic happens* — one ``vmap`` over a chunk
    instead of *n* Python calls — and, when the backend can also draw
    observations, which random stream the noise came from.

    **Why the templates.** A ``Simulation`` holds core containers, and a
    backend hands back bare arrays; something has to put the values back into a
    ``Spectrum`` with its axes, unit, mask and metadata. Rebuilding a container
    per draw would cost more than the ``vmap`` saved, so the containers are
    built **once**, at the problem's reference values, and refilled with
    ``with_values`` — which is exactly what
    ``transformations.md`` §14 asks a compiled model to do in its own hot loop.
    That is sound because the two things a template fixes are both
    evaluation-invariant *by contract*: axes, because
    ``Likelihood.check_alignment`` compares predicted and observed axes for
    equality at composition, and the mask, because ``Dataset._masked_pair``
    refuses a parameter-dependent one by name.

    **The agreement check.** The reference evaluation is not only a source of
    templates: the native prediction is computed at the same point and compared
    with it, channel by channel and dataset by dataset, to the tolerances
    :func:`~ampere.core.realise` uses. That is the same guard, for the same
    reason — one point is not a proof (the conformance battery makes the full
    comparison) but a realisation which had drifted from its own contract path
    would otherwise write a training set of a different forward model.
    """

    __slots__ = (
        "backend",
        "channels",
        "contextual",
        "predict",
        "problem",
        "realised",
        "sampler",
        "sharder",
        "templates",
    )

    def __init__(
        self,
        problem: FittingProblem,
        *,
        observe: bool,
        sharder: ChunkSharder | None,
        contextual: bool = False,
    ) -> None:
        self.problem = problem
        self.backend = problem.backend
        self.sharder = sharder
        #: **W5.29**: whether the budget draws an observation context, so the
        #: sampler's trial draw also checks it accepts a per-draw sigma batch.
        self.contextual = contextual
        self.realised = realise(problem, gradient=False)
        batched = simulate_batched_of(self.realised)
        if batched is None:
            raise LoweringError(
                "batched simulation",
                backend=problem.backend,
                detail=(
                    f"the {problem.backend!r} realisation offers no simulate_batched, so there "
                    f"is no native forward path to run a chunk through. The loop is the "
                    f"semantics and runs unchanged; a backend joins the fast path by supplying "
                    f"that member (inference.md §13, batched form)."
                ),
            )
        self.predict = batched
        self.sampler = sample_observations_of(self.realised) if observe else None
        self.templates, self.channels = self._reference_templates()
        if self.sampler is not None:
            self._check_sampler()

    # -- construction --------------------------------------------------------

    def _reference_templates(self) -> tuple[dict[str, Any], dict[str, ModelResult]]:
        """Evaluate the contract path once, and check the native path against it."""
        problem = self.problem
        routed = problem._mapping.distribute(dict(problem.reference_values))
        results = problem._evaluate_models(routed)
        predicted = {
            label: dataset.predict(results[problem._bindings[label]], routed.get(label))
            for label, dataset in problem.datasets.items()
        }
        reference = np.asarray(
            problem._mapping.merged.pack(dict(problem.reference_values)), dtype=float
        )
        native = self.predict(reference.reshape(1, -1), sharder=self.sharder)
        self._check_agreement(native, predicted, results)
        return predicted, dict(results)

    def _check_sampler(self) -> None:
        """Ask the backend, once, whether it may draw this problem's observations.

        A **trial draw** at the reference values rather than a capability
        question, because "can you sample this?" has exactly as many ways of
        being answered wrongly as "sample this" has of failing, and one of them
        is free. What it costs is one discarded draw per ``simulate_many``
        call; what it buys is that a family the backend must not sample —
        ``poisson`` and every other family ``ampere.core`` declines to guess a
        sampling distribution for — falls back to the numpy path **here**,
        before any real draw, so the caller meets ``ampere.core``'s own refusal
        text rather than a backend's paraphrase of it (``inference.md`` §13,
        "what can be sampled, and what will not be guessed").

        The discarded draw's seed is arbitrary and deliberately so: it is never
        placed in a container and never reaches a result, and drawing it from
        the batch's own stream would make a budget's randomness depend on
        whether this check happened to run.

        **W5.29**: for a context budget the trial passes ``sigma=`` — each
        dataset's own observed sigma as a batch of one — so a realisation whose
        sampler predates the keyword falls back here, to the numpy draw at each
        draw's context, rather than failing the budget's first chunk.

        **W5.32 (j)**: that fallback is silent -- the trial's own broad
        ``except`` below does not say *why* it gave up, and a user noise model
        whose ``sigma_jax``/``sigma_torch`` lacks the ``base=`` keyword that
        carries the per-draw context sigma (``inference.md`` §13) is exactly
        this case, deterministically. Checked by signature, not by waiting for
        the trial to raise from it: :func:`_warn_of_context_base_gaps` inspects
        every dataset's noise model once, before the trial, and a gap warns
        loudly (:class:`~ampere.core.settings.AmpereContextFallbackWarning`)
        so the only trace is not left to ``provenance['sample_backend']``
        alone.
        """
        sampler = self.sampler
        if sampler is None:  # pragma: no cover - guarded by the caller
            return
        problem = self.problem
        if self.contextual:
            _warn_of_context_base_gaps(problem, self.backend)
        _warn_of_numpy_covariance_draws(problem, self.backend)
        reference = np.asarray(
            problem._mapping.merged.pack(dict(problem.reference_values)), dtype=float
        ).reshape(1, -1)
        try:
            native = self.predict(reference, sharder=self.sharder)
            if self.contextual:
                trial = {
                    label: np.asarray(dataset.observed.uncertainty, dtype=float)[np.newaxis]
                    for label, dataset in problem.datasets.items()
                    if dataset.observed.uncertainty is not None
                }
                drawn = sampler(reference, native.predicted, [0], sigma=trial)
            else:
                drawn = sampler(reference, native.predicted, [0])
            for label, dataset in problem.datasets.items():
                dataset.place_observation(self.templates[label], np.asarray(drawn[label][0]))
        except Exception:
            self.sampler = None

    def _check_agreement(
        self,
        native: BatchedPrediction,
        predicted: Mapping[str, FunctionSamples],
        results: Mapping[str, ModelResult],
    ) -> None:
        """One point, both mappings, the tolerances ``realise`` uses."""
        for label, container in predicted.items():
            self._compare(
                np.asarray(native.predicted[label][0]),
                np.asarray(container.values).ravel(),
                f"dataset {label!r}'s prediction",
            )
        for model, result in results.items():
            produced = native.channels.get(model, {})
            for channel in result:
                if channel not in produced:
                    raise LoweringError(
                        "batched simulation",
                        backend=self.backend,
                        detail=(
                            f"the native batched path produced no values for channel "
                            f"{channel!r} of model {model!r}, which the contract path does "
                            f"produce. A training set written from it would be missing a "
                            f"group the loop writes (results.md §11)."
                        ),
                    )
                self._compare(
                    np.asarray(produced[channel][0]),
                    np.asarray(result[channel].values).ravel(),
                    f"model {model!r} channel {channel!r}",
                )

    def _compare(self, got: np.ndarray, expected: np.ndarray, what: str) -> None:
        if got.shape != expected.shape or not np.allclose(
            got, expected, rtol=_NATIVE_AGREEMENT_RTOL, atol=_NATIVE_AGREEMENT_ATOL
        ):
            raise LoweringError(
                "batched simulation",
                backend=self.backend,
                detail=(
                    f"the native batched forward path disagrees with the contract path for "
                    f"{what} at the problem's reference values. They are one quantity computed "
                    f"twice; simulating with the first while recording the second would write a "
                    f"training set of a different forward model."
                ),
            )

    # -- use -----------------------------------------------------------------

    @property
    def samples_natively(self) -> bool:
        """Whether observations are drawn on the backend rather than in numpy."""
        return self.sampler is not None

    def run(self, requests: Sequence[_DrawRequest], observe: bool) -> list[Simulation]:
        """One chunk, natively: ``vmap`` the prediction, then rebuild the draws."""
        problem = self.problem
        theta = np.stack(
            [problem._mapping.merged.pack(dict(request.values)) for request in requests]
        )
        native = self.predict(theta, sharder=self.sharder)
        drawn: Mapping[str, Any] | None = None
        sampler_failures: dict[int, BaseException] = {}
        if observe and self.sampler is not None:
            sigma = self._context_sigma(requests)
            seeds = [int(request.generator.integers(0, 2**63 - 1)) for request in requests]
            drawn, sampler_failures = self._sample_chunk(theta, native, seeds, sigma)
        simulations: list[Simulation] = []
        for position, request in enumerate(requests):
            simulations.append(
                self._draw(
                    position,
                    request,
                    native,
                    theta,
                    observe,
                    drawn,
                    sampler_failures.get(position),
                )
            )
        return simulations

    def _context_sigma(self, requests: Sequence[_DrawRequest]) -> dict[str, np.ndarray] | None:
        """The chunk's per-draw context sigmas, one batch per dataset (**W5.29**).

        ``None`` when no request carries a context — the budget without one,
        whose sampler call is then exactly what it was before this item. For a
        context budget, each dataset the contexts vary gets a
        ``(chunk,) + observed.shape`` stack, row *i* being draw *i*'s context
        sigma (:meth:`~ampere.core.simulate.ObservationContext.for_label`), or
        the observation's own where that draw's context leaves the dataset
        alone — what :meth:`Dataset.draw_observation` does with
        ``sigma=None``. A dataset no draw's context mentions is left out, and
        the sampler draws it at its own sigma.

        The one combination with no batch form is refused by name: a context
        that varies a dataset in some draws but not in others, on a dataset
        whose observation has no sigma of its own to fill the gaps with. With
        the default ``native=None`` the chunk then runs on the loop, which
        draws each context exactly.
        """
        contexts = [request.context for request in requests]
        if all(context is None for context in contexts):
            return None
        stacks: dict[str, np.ndarray] = {}
        for label, dataset in self.problem.datasets.items():
            rows = [None if context is None else context.for_label(label) for context in contexts]
            if all(row is None for row in rows):
                continue
            own = dataset.observed.uncertainty
            if any(row is None for row in rows) and own is None:
                raise DatasetError(
                    f"dataset {label!r}: the observation context varies this dataset's sigma "
                    f"in some draws of the chunk and not in others, and its observed "
                    f"container has no sigma of its own for the others. The native sampler "
                    f"takes one sigma batch per dataset, so there is nothing to put in those "
                    f"rows; the loop draws each context as it is (native=False, or the "
                    f"default)."
                )
            shape = np.shape(dataset.observed.values)
            filled = []
            for row in rows:
                array = np.asarray(own if row is None else row, dtype=float)
                if array.shape != shape:
                    # The contract path's own refusal, by name, before any draw.
                    dataset.contextual_observed(array)
                filled.append(array)
            stacks[label] = np.stack(filled)
        return stacks

    def _sample_chunk(
        self,
        theta: np.ndarray,
        native: BatchedPrediction,
        seeds: Sequence[int],
        sigma: Mapping[str, np.ndarray] | None = None,
    ) -> tuple[Mapping[str, Any], dict[int, BaseException]]:
        """The chunk's native draws, with a failing θ isolated rather than aborting all of it.

        A native sampler is vectorised over the whole chunk (torch's Poisson
        twin, for one, checks the *stacked* rate array for a non-positive entry
        in one call — W3.14's finding), so one bad draw's exception carries no
        row index and would otherwise discard or fail every draw in the chunk,
        native and non-native evaluation alike, rather than the single request
        that earned it. Retrying one row at a time after a batched failure
        finds which position(s) actually raise, so the rest of the chunk keeps
        its native draw and only the offending position is flagged. That is
        the same rule the per-draw ``try`` around ``draw_observation`` in
        :meth:`_draw` already applies: a likelihood that cannot produce a draw
        at *this* θ is §11's flagged failure, not an exception the budget
        stops at.

        Under ``strict=True`` nothing here is caught -- the same rule
        ``_failure_types`` enforces for the loop -- so the raise still lands at
        the offending draw with its own traceback rather than a retried one.
        """
        problem = self.problem
        sampler = self.sampler
        assert sampler is not None  # guarded by the caller

        def sample(
            rows: np.ndarray,
            predicted: Mapping[str, Any],
            chosen: Sequence[int],
            where: slice,
        ) -> Mapping[str, Any]:
            # ``sigma=`` only when there is a context (W5.29), so a budget
            # without one calls the sampler exactly as it always has.
            if sigma is None:
                return sampler(rows, predicted, chosen)
            return sampler(
                rows,
                predicted,
                chosen,
                sigma={label: values[where] for label, values in sigma.items()},
            )

        whole = slice(None)
        if problem.strict:
            return sample(theta, native.predicted, seeds, whole), {}
        failure_types: tuple[type[BaseException], ...] = (*problem._failure_types, LoweringError)
        try:
            return sample(theta, native.predicted, seeds, whole), {}
        except failure_types:
            pass
        drawn: dict[str, list[Any]] = {label: [] for label in native.predicted}
        failures: dict[int, BaseException] = {}
        for position in range(len(seeds)):
            row_predicted = {
                label: np.asarray(values)[position : position + 1]
                for label, values in native.predicted.items()
            }
            try:
                row = sample(
                    theta[position : position + 1],
                    row_predicted,
                    seeds[position : position + 1],
                    slice(position, position + 1),
                )
            except failure_types as error:
                failures[position] = error
                for label in drawn:
                    drawn[label].append(None)
            else:
                for label, values in row.items():
                    drawn[label].append(np.asarray(values)[0])
        return drawn, failures

    def _draw(
        self,
        position: int,
        request: _DrawRequest,
        native: BatchedPrediction,
        theta: np.ndarray,
        observe: bool,
        drawn: Mapping[str, Any] | None,
        sampler_failure: BaseException | None = None,
    ) -> Simulation:
        problem = self.problem
        resolved = dict(request.values)
        # W5.29: recorded on every Simulation this draw produces, failures
        # included, exactly as ``_run_simulation`` records it on the loop.
        context = request.context
        results = {
            model: ModelResult(
                {
                    channel: template[channel].with_values(
                        # The flat ``(batch, n)`` form ``BatchedPrediction``
                        # declares, restored to the container's own shape: a
                        # multi-axis channel (an ``Image``) is the first to
                        # need it (found at W4.3).
                        np.asarray(native.channels[model][channel][position]).reshape(
                            np.shape(template[channel].values)
                        )
                    )
                    for channel in template
                },
                meta=template.meta or None,
                parameters=resolved,
            )
            for model, template in self.channels.items()
        }
        predicted = {
            label: template.with_values(native.predicted[label][position])
            for label, template in self.templates.items()
        }
        observations: dict[str, FunctionSamples] | None = None
        if observe:
            if sampler_failure is not None:
                # The batched-then-retried native sampler raised for this
                # request specifically (``_sample_chunk``); flagged exactly as
                # a per-dataset ``draw_observation`` failure is below, since it
                # is the same fact from the caller's point of view -- this θ
                # produced no usable observation.
                failure = _failure_from(
                    FailureReason.LIKELIHOOD_FAILED, sampler_failure, "<native sampler>"
                )
                return Simulation(
                    parameters=resolved,
                    theta=theta[position],
                    results=results,
                    predicted=predicted,
                    context=context,
                    failure=failure,
                )
            routed = problem._mapping.distribute(resolved)
            observations = {}
            for label, dataset in problem.datasets.items():
                # W5.29: this draw's context sigma for this dataset, or None
                # for the observation's own -- the argument the loop passes
                # draw_observation, so the container a draw is placed in (or
                # drawn into) carries the same error bars on both paths.
                sigma = None if context is None else context.for_label(label)
                # Trapped exactly as ``_run_simulation`` traps it, and for the
                # same reason: a likelihood that cannot produce a draw at *this*
                # theta is §11's flagged failure, not an exception the budget
                # stops at. What is deliberately *not* trapped is what the loop
                # does not trap either — a family that cannot be sampled at all
                # raises, because that is a fact about the composition and would
                # fail identically for every draw.
                try:
                    if drawn is not None:
                        observations[label] = dataset.place_observation(
                            predicted[label], np.asarray(drawn[label][position]), sigma=sigma
                        )
                    else:
                        observations[label] = dataset.draw_observation(
                            predicted[label], routed.get(label), request.generator, sigma=sigma
                        )
                except problem._failure_types as error:
                    failure = _failure_from(FailureReason.LIKELIHOOD_FAILED, error, label)
                    return Simulation(
                        parameters=resolved,
                        theta=theta[position],
                        results=results,
                        predicted=predicted,
                        context=context,
                        failure=failure,
                    )
        return Simulation(
            parameters=resolved,
            theta=theta[position],
            results=results,
            predicted=predicted,
            observations=observations,
            context=context,
        )


#: Each modern backend's native sigma hook, and the shape of the *contextual*
#: call its own ``problem.py``'s ``_sigma`` makes to it -- read off
#: ``ampere.backends.jax.problem._LoweredDataset._sigma`` and its torch twin
#: (**W5.32 (j)**). jax's hook is keyword-optional (``sigma_jax(observed,
#: retain, values, *, predicted=None, base=None)``): an old noise model
#: without ``base=`` still works for a budget with no context, because that
#: call omits the keyword entirely, and only fails once a context adds it --
#: which is the whole reason the fallback this warns about is *silent*.
#: torch's hook (``sigma_tensor(base, values, *, predicted)``) takes ``base``
#: positionally and unconditionally, so a torch noise model missing it fails
#: the same way whether or not a context is in play; the check below still
#: covers it (a `TypeError` from the real call either way), but it is the
#: jax shape this warning exists for.
_NATIVE_SIGMA_HOOK: Mapping[str, tuple[str, int, tuple[str, ...]]] = {
    "jax": ("sigma_jax", 3, ("predicted", "base")),
    "torch": ("sigma_tensor", 2, ("predicted",)),
}

#: The signature to quote in the warning, one per backend -- the real
#: contextual call's shape, spelled as a definition a user noise model could
#: paste in.
_NATIVE_SIGMA_HINT: Mapping[str, str] = {
    "jax": "sigma_jax(self, observed, retain, values, *, predicted=None, base=None)",
    "torch": "sigma_tensor(self, base, values, *, predicted)",
}


def _context_base_gap(noise: Any, backend: str) -> tuple[str, str] | None:
    """*noise*'s class name and native sigma hook's signature, if the backend's
    own **contextual** call to it (see :data:`_NATIVE_SIGMA_HOOK`) would not
    bind (**W5.32 (j)**).

    ``None`` when there is nothing to warn about: no such hook at all
    (nothing native to check -- the reference backend, or a family
    ``ampere.core`` computes the plain scale/jitter arithmetic for itself),
    or one whose signature already accepts that call. A pure signature
    check rather than a trial call: whether the call would bind is a fact
    about the hook's definition, not about the data it is called with, so
    there is nothing to gain from waiting for the ``TypeError`` it would
    otherwise raise.
    """
    hook = _NATIVE_SIGMA_HOOK.get(backend)
    if hook is None:  # pragma: no cover - reference has no native sigma hook
        return None
    name, positional, keywords = hook
    native = getattr(noise, name, None)
    if native is None:
        return None
    signature = inspect.signature(native)
    try:
        signature.bind(*([None] * positional), **dict.fromkeys(keywords))
    except TypeError:
        return type(noise).__name__, f"{name}{signature}"
    return None


def _warn_of_context_base_gaps(problem: FittingProblem, backend: str) -> None:
    """Loud, once per ``simulate_many`` call, for every offending noise model (**W5.32 (j)**).

    Called from :meth:`_NativeBatch._check_sampler` only for a contextual
    budget, before the trial draw that would otherwise fail silently into
    it. Every shipped noise model's native sigma hook already takes this
    call (W5.29), so this never fires for one.
    """
    gaps = {
        gap
        for dataset in problem.datasets.values()
        if (gap := _context_base_gap(dataset.likelihood.noise, backend)) is not None
    }
    if not gaps:
        return
    named = ", ".join(f"{cls}.{signature}" for cls, signature in sorted(gaps))
    hint = _NATIVE_SIGMA_HINT[backend]
    warnings.warn(
        f"simulate_many(context=...): {named} cannot take the per-draw context sigma the "
        f"batched {backend!r} path would otherwise hand its native sigma hook "
        f'(inference.md §13, "The native path draws the context") -- this batch is being '
        f"drawn by numpy, not {backend!r}. Give it a base= parameter, for example:\n\n"
        f"    def {hint}\n\n"
        f"to sample it natively. provenance['sample_backend'] records which arithmetic "
        f"drew this batch either way.",
        AmpereContextFallbackWarning,
        # _check_sampler -> _NativeBatch.__init__ -> FittingProblem._native_batch ->
        # the simulate_many generator's own frame -> whoever is iterating it.
        stacklevel=5,
    )


def _warn_of_numpy_covariance_draws(problem: FittingProblem, backend: str) -> None:
    """Loud, once per ``simulate_many`` call: an estimated covariance draws in numpy (**W8.16**).

    A backend refuses to draw a ``student_t`` :class:`~ampere.core.FixedCovarianceNoise`,
    and :meth:`_NativeBatch._check_sampler` turns that refusal into the numpy
    path without a word, as it does the case :func:`_warn_of_context_base_gaps`
    warns about.
    """
    estimated = [
        label
        for label, dataset in problem.datasets.items()
        if (fixed := dataset.likelihood.noise.fixed_covariance) is not None
        and fixed.family == "student_t"
    ]
    if not estimated:
        return
    warnings.warn(
        f"ampere.FixedCovarianceNoise: simulate_many is drawing this batch's observations with "
        f"numpy, not {backend!r}, because the covariance of dataset(s) {estimated} is "
        f"family='student_t' and the {backend!r} backend cannot draw that. The draws are "
        f"correct, only slower; predictions still run on {backend!r}. If the covariance is known "
        f"rather than estimated, family='gaussian' is drawn natively. "
        f"provenance['sample_backend'] records which arithmetic drew the batch.",
        LoweringFallbackWarning,
        stacklevel=5,  # as in _warn_of_context_base_gaps
    )


def _context_description(prior: ContextPrior | None) -> str:
    """A context prior, as a batch's provenance records it (**W5.10**).

    Canonical JSON of :meth:`~ampere.core.simulate.ContextPrior.describe`, or
    ``"none"`` -- the string a budget drawn at the observation's own
    uncertainties has always recorded, kept exactly so that a reader can tell
    "no context" from "a context nobody described". A prior whose
    ``describe()`` cannot be normalised is recorded by its repr rather than
    failing a budget: the provenance is evidence about the run, and losing a
    10**4-draw budget to a user prior's unserialisable description would be
    the wrong trade.
    """
    if prior is None:
        return "none"
    try:
        from ampere.results.provenance import canonical_json

        return canonical_json(dict(prior.describe()))
    except Exception:
        return repr(prior)


def _spawn(generator: np.random.Generator, count: int, stream: str) -> list[np.random.Generator]:
    """*count* independent children of *generator*, derived by index.

    numpy's spawning is cumulative — ``spawn(a)`` followed by ``spawn(b)`` gives
    the children ``spawn(a + b)`` would — which is exactly what partition
    independence needs: a chunk's children do not depend on the chunk size, only
    on how many draws precede them.
    """
    if count == 0:
        return []
    try:
        return list(generator.spawn(count))
    except (AttributeError, TypeError) as error:
        raise DatasetError(
            f"the {stream!r} sub-stream's generator cannot spawn independent children "
            f"({error}), so a batch cannot be derived from it by index. Every generator numpy "
            f"builds from a seed can spawn; one built directly from a bit generator that was "
            f"jumped rather than seeded cannot. Pass rng=numpy.random.default_rng(seed) instead."
        ) from error


def _supports_batch_evaluation(model: Model) -> bool:
    """Whether *model* declares **and implements** the reference backend's batch form.

    Both halves are required, and the reason is that ``BATCHABLE`` means one
    thing said in two dialects: "this part can take a stack of θ". On torch and
    jax that is ``log_prob_unconstrained_batched`` through ``vmap``, which a
    backend model declares without implementing anything here; on the reference
    backend it is :meth:`~ampere.core.transform.Model.evaluate_batch`, the form
    an external code that takes a *table* of parameter sets in one call already
    has. A torch model that declares the flag but has no ``evaluate_batch`` must
    therefore fall to the loop rather than be called in a way it never claimed.
    """
    return bool(getattr(type(model), "BATCHABLE", False)) and (
        type(model).evaluate_batch is not Model.evaluate_batch
    )
