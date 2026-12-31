"""What a run has to record about itself to be reproducible.

``DEVELOPMENT_PLAN.md`` §4.6 asks every run to store "run provenance: package
versions, seeds, data hashes, spec hash, in the InferenceData attrs". This
module builds exactly that, as a flat mapping of netCDF-safe scalars, and it
does the hashing that makes those hashes mean something.

Why the spec hash is load-bearing, and not book-keeping
-------------------------------------------------------
``docs/design/lowering.md`` §9.2: numpyro's ``seed`` handler splits its key once
per stochastic site, **in trace order**, rather than folding the site name in.
So the draws a lowered model produces depend on the *order* ampere emits its
parameters in — which means the seed alone does not identify a run. Adding one
parameter to a model changes the draws of every parameter emitted after it. The
merged :meth:`~ampere.core.parameter.ParameterSet.to_spec` is an *ordered* list,
so hashing it captures exactly that order; this is why :func:`provenance_attrs`
hashes the merged set (order preserved) and not a sorted union of the component
sets.

The same hash is the cache key the plan's §7 trap list asks for: "cache keys
must hash the model/prior/data spec so stale artefacts are invalidated
automatically". That is why :func:`problem_fingerprint` covers the likelihood
family, the solver and the kernel as well as the parameters — two runs differing
only in Matérn-3/2 versus squared-exponential, or ``DenseGP`` versus
``QuasisepGP``, have *identical* parameter specs, and a hash that could not tell
them apart would happily serve a stale emulator or SBI posterior.

The recipe, stated once
-----------------------
1. Everything is normalised to a JSON tree by :func:`normalise` — numpy scalars
   become Python scalars, arrays become an ``{dtype, shape, digest}``
   fingerprint, units become their ``to_string()``, enums become their values,
   and a non-finite float becomes one of three sentinel strings so that
   ``allow_nan=False`` can stay on and nothing slips through as the
   non-standard ``NaN`` token.
2. That tree is serialised by :func:`canonical_json`: ``sort_keys=True``,
   no whitespace, UTF-8, ``allow_nan=False``. Mapping order is therefore
   irrelevant and **list order is significant**, which is what the trace-order
   argument above needs.
3. The digest is BLAKE2b with a 16-byte output (32 hex characters) and the
   personalisation string ``b"ampere-prov"`` — :mod:`hashlib`, never
   :func:`hash`, for the same reason ``ampere.core.rng`` gives: Python's
   built-in hash is salted per process and would make a "reproducible" record
   differ between two runs of the same script.
4. Array bytes are normalised to **little-endian, C-contiguous** before
   hashing, and the dtype is recorded by ``dtype.name``, so the digest does not
   depend on the machine's byte order.

Examples
--------
>>> import numpy as np
>>> canonical_json({"b": 1, "a": [2, 3]})
'{"a":[2,3],"b":1}'
>>> canonical_json({"a": [2, 3], "b": 1})     # mapping order is irrelevant
'{"a":[2,3],"b":1}'
>>> canonical_json([1, 2]) == canonical_json([2, 1])   # list order is not
False
>>> digest("hello") == digest("hello")
True
>>> len(digest("hello"))
32
>>> canonical_json(float("inf"))
'"__inf__"'
>>> hash_array(np.arange(3.0)) == hash_array(np.arange(3.0))
True
>>> hash_array(np.arange(3.0)) == hash_array(np.arange(3.0, dtype=np.float32))
False
"""

from __future__ import annotations

import enum
import hashlib
import importlib.metadata as _metadata
import json
import math
import sys
from collections.abc import Mapping, Sequence
from typing import Any, cast

import astropy.units as u
import numpy as np

from ampere.core.dataset import Dataset, FittingProblem, foreign_holders
from ampere.core.foreign import (
    WalkNotes,
    foreign_callables,
    held_foreign_functions,
    walking_once,
)
from ampere.core.likelihood import (
    ROTATED_ROUTE,
    GPSolver,
    JointGaussianProcessNoise,
    Kernel,
    Likelihood,
    describe_solver,
)
from ampere.core.parameter import HierarchicalPrior, ParameterSet, describe_prior
from ampere.core.results_schema import FunctionSamples
from ampere.core.transform import Instrument

from .exceptions import ResultsError

__all__ = [
    "ATTR_PREFIX",
    "DIGEST_BYTES",
    "PROVENANCE_SCHEMA_VERSION",
    "buffer_fingerprint",
    "canonical_json",
    "container_fingerprint",
    "dataset_fingerprint",
    "describe_likelihood",
    "digest",
    "free_priors",
    "hash_array",
    "hash_container",
    "hash_of",
    "model_fingerprint",
    "model_hash",
    "model_hash_fingerprint",
    "model_identity_hash",
    "neutral_model_identity",
    "normalise",
    "package_versions",
    "problem_fingerprint",
    "provenance_attrs",
    "solver_configs",
    "spec_hashes",
]

#: Bumped whenever the meaning of an ``ampere_*`` attribute changes.
#: 2 (W1.13): ``describe_likelihood`` now fingerprints family- and
#: noise-model-owned buffers too (they were invisible before), so
#: ``ampere_problem_hash`` values differ from schema 1's.
#: 3 (W2.1): ``model_fingerprint`` gained a ``describe`` key, closing
#: ``results.md`` §13.13's cache-key hole, and ``ampere_model_identity_hashes``
#: joined the recorded attributes. Both change ``ampere_problem_hash`` values,
#: so old artefacts are invalidated rather than silently reused.
#: 4 (W2.12): the backend became §4.5's fourth capability flag, so
#: ``Capabilities.to_dict()`` — and with it the ``ampere_capabilities``
#: payload — gained a ``backend`` key, and ``ampere_backend`` changed meaning
#: from a caller's declaration to a fact derived from the problem's pieces.
#: ``capabilities`` is not itself an input to ``problem_fingerprint``, but
#: this constant is, so ``ampere_problem_hash`` values differ from schema 3's
#: as they did at every previous bump.
#: 5 (W2.13): three attributes joined, and W2.6's deferral ended.
#: ``ampere_realised`` records whether the run sampled through a backend's
#: **realisation** (``inference.md`` §10a) rather than the numpy contract
#: path — which is the difference between a run whose gradients were real and
#: one that could not have had any. ``ampere_registered_lowerings`` is
#: ``lowering.md`` §12.8's first-class key, deferred at W2.6 "until a real
#: backend drives lowering end to end" and landing here because one now does.
#: ``ampere_solver_config`` carries each GP solver's
#: :meth:`~ampere.core.GPSolver.provenance_config` — dtype, device, a future
#: float32 opt-out — which is **recorded and never hashed**, so that
#: ``architecture.md`` §5's "a reduced-precision run must be visible in
#: provenance" and ``results.md`` §14's cross-backend spec-hash agreement can
#: both hold. None of the three is an input to ``problem_fingerprint``, but
#: this constant is, so ``ampere_problem_hash`` moves as at every bump.
#: 6 (W3.12): ``ampere_model_hash`` joined the recorded attributes —
#: :func:`model_hash`'s composition, promoted here from a private copy
#: :mod:`ampere.results.artefacts` built locally at W3.5 (every model's
#: :func:`model_fingerprint` minus its ``"parameters"`` entry, every
#: dataset's :func:`dataset_fingerprint` minus its ``"observed"`` entry,
#: plus the model bindings). ``ampere_spec_hash`` alone answers "was this the
#: same *parameter declaration*?"; a likelihood family, noise model, solver
#: or kernel swap that leaves every parameter's name and prior unchanged
#: answers that question identically while scoring completely differently —
#: exactly the gap W3.5's module docstring found and
#: :func:`~ampere.results.training.append_training_set` (W2.8) left open,
#: since it checked only ``ampere_spec_hash``. Not itself an input to
#: :func:`problem_fingerprint` (it is built from fingerprints that function
#: already covers), but the schema constant is, so ``ampere_problem_hash``
#: moves again at this bump as at every previous one. A training set written
#: under an earlier schema carries no ``ampere_model_hash`` at all, which is
#: why :func:`~ampere.results.training.append_training_set` refuses such a
#: file by name rather than guessing.
#:
#: **Two attributes joined at W5.0, and the constant is now 7** (ruled by
#: Peter 2026-09-10 on the inference-extensions memo §5, §7.1-7.2;
#: ``results.md`` §9, *Amended W5.0*). ``ampere_approximation`` is written by
#: :meth:`~ampere.inference.engine.Engine.finish` on **every** run —
#: ``"none"`` for an exact sampler, the approximating family otherwise
#: (``"mean_field"``/``"multivariate"`` for :class:`~ampere.inference.VIEngine`,
#: ``"density_estimator"`` for :class:`~ampere.inference.SBIEngine`) — so that
#: a plot or a summary has one key to check before it reports an R-hat that
#: means nothing for a run that was never a Markov chain. Conditional, for
#: whichever engine estimates one: ``ampere_log_evidence``,
#: ``ampere_log_evidence_err`` and ``ampere_evidence_method`` are the
#: engine-neutral marginal-likelihood triple (`dynesty` today, from its
#: ``logz``/``logzerr``; ``ampere_dynesty_logz`` stays as the engine's own,
#: unprefixed by family, exactly as before). None of the four is an input to
#: :func:`problem_fingerprint` — they describe how a run was produced, not
#: what problem it was over — but the schema constant is, so
#: ``ampere_problem_hash`` moves again at this bump as at every previous one.
#: The same ruling adds a per-draw ``sample_stats.proposal_log_density`` (no
#: ``ampere_`` prefix, alongside ``lp``/``log_prior``/``log_likelihood``) for
#: every engine whose stored draws are not from the target: the proposal's own
#: log-density at the draw, in the same **constrained** coordinates the stored
#: ``log_prior``/``log_likelihood`` already are, so
#: ``exp(log_prior + log_likelihood - proposal_log_density)`` is an importance
#: weight computable from the stored groups alone. This one is not itself a
#: root attribute -- :func:`provenance_attrs` does not write it -- but it rides
#: the same schema bump because it is part of the same contract adaptation and
#: a reader checking "does this file's shape match what I expect of schema 7"
#: should find both halves of it.
#:
#: **One attribute joined at W5.22, and the constant is now 8** (ruled by
#: Peter 2026-09-16 on W5.13's proposals; ``results.md`` §9, §13 item 16).
#: ``ampere_free_priors`` is canonical JSON of ``{parameter name:
#: PriorSpec.to_dict()}`` for every free parameter in ``problem.parameters``
#: -- an ordinary declared prior's own neutral description
#: (:func:`~ampere.core.parameter.describe_prior`), tagged
#: ``{"kind": "prior_spec", ...}``; a :class:`~ampere.core.parameter.
#: HierarchicalPrior` member's own :meth:`~ampere.core.parameter.
#: HierarchicalPrior.to_dict`, tagged ``{"kind": "hierarchical", ...}``,
#: since its distribution parameters are themselves references to other
#: parameters rather than numbers a marginal prior can be built from
#: directly. This closes the gap ``ampere.results.population``'s module
#: docstring named at W5.13: "a run's provenance records only each
#: parameter's name and a hash of its declaration, not the declaration
#: itself, so pi_0 cannot be read back off a run" -- it now can, for any
#: parameter whose prior is not itself hierarchical, and
#: :func:`~ampere.results.population.fit_population`'s ``interim_prior``
#: becomes optional accordingly. Not an input to :func:`problem_fingerprint`
#: (the parameter *declaration* is already hashed into ``ampere_spec_hash``;
#: this attribute exists so the declaration can be read back, not so it can
#: be compared) -- but the schema constant is, so ``ampere_problem_hash``
#: moves again at this bump as at every previous one.
#: **9 (W6.7)**: ``ampere_start_route`` joined every run -- ``"prior"`` for
#: the default prior-draw start, ``"user"`` for a caller's own array,
#: ``"pathfinder"`` for blackjax's Pathfinder start, or an
#: :class:`~ampere.results.Optimum`'s route -- and ``ampere_start``, canonical
#: JSON of the optimum's :meth:`~ampere.results.Optimum.start_record` (route,
#: identity hash, ``log_prob_constrained``, evaluations, converged), on a run
#: seeded from one. A new attribute on *every* run, not a conditional one, so
#: it rides a bump (``ampere_problem_hash`` moves with it, as at every bump).
#: **10 (W7.0)**: the ``Derived`` parameter node. The ``posterior`` group gains
#: one variable per derived parameter, under its merged name, computed from
#: the stored draws at emission on every engine, and ``ampere_derived`` --
#: canonical JSON of the derived names in evaluation order, ``"[]"`` when
#: there are none, so the attribute exists on every run from this schema on
#: -- names them, so a consumer that must not treat a deterministic function
#: of draws as a sampled dimension can tell. The merged spec gains the
#: ``"derived"`` entry for such a parameter. For a problem with no derived
#: parameter nothing hashed changes but the schema constant itself, which is
#: in :func:`problem_fingerprint`, so ``ampere_problem_hash`` moves at this
#: bump as at every previous one.
#: **11 (W7.12)**: ``ampere_start_kind`` joined every engine's run --
#: ``"optimum"`` when emcee or zeus ran the optimiser itself for its start
#: (their new default), ``"prior"`` for prior draws (``initial="prior"``,
#: a fallback, or every engine whose start is the prior), ``"supplied"`` for
#: a caller's own array or Optimum -- and ``ampere_start_fallback``, the
#: reason in one sentence, on a run whose default start fell back to the
#: prior. ``ampere_start_route`` and ``ampere_start`` keep their schema-9
#: meaning exactly: a default-started run writes the optimum's route and
#: record there, as a run seeded with a supplied Optimum always has. Both new
#: keys are written by ``Engine.finish``, not by :func:`provenance_attrs`; a
#: key on every engine run rides a bump, and ``ampere_problem_hash`` moves
#: with the constant as at every bump. *(W7.17: a fourth value, ``"mixed"`` --
#: the ball on the unsaturated coordinates and prior draws on the saturated
#: ones -- and ``ampere_start_fallback`` then names those coordinates,
#: comma-separated; no key changed, so no bump.)*
#: **12 (W7.1)**: ``ampere_populations`` joined every run -- canonical JSON of
#: the problem's :class:`~ampere.core.Population` declarations in merge order,
#: one ``{"name", "label", "layout", "over", "members", "hyperpriors"}`` entry
#: each (names only: the priors are already in the merged spec), ``"[]"``
#: when there are none, so the attribute exists on every run from this schema
#: on. The merged spec already moved with a population, but the declaration
#: itself was recorded nowhere (W6.11's finding), and since W7.1 a population
#: may be declared over a dataset's own path (``"d0.likelihood"``), after
#: which that dataset's own spec no longer declares the leaf the population
#: replaced. Recorded, not hashed: :func:`problem_fingerprint` already hashes
#: the merged spec and ``sites``, which move when ``over`` does, and the
#: schema constant itself, so ``ampere_problem_hash`` moves at this bump as
#: at every previous one.
PROVENANCE_SCHEMA_VERSION = 12

#: Every attribute this module writes starts with this, so ampere's provenance
#: never collides with ArviZ's own (``created_at``, ``creation_library``, ...)
#: or with a sampler's.
ATTR_PREFIX = "ampere_"

#: BLAKE2b output length in bytes; 16 gives a 32-character hexadecimal digest.
DIGEST_BYTES = 16

_PERSON = b"ampere-prov"

#: The three non-finite floats, as JSON-legal sentinels. JSON has no ``NaN``;
#: Python's ``json`` will emit the non-standard ``NaN``/``Infinity`` tokens
#: unless ``allow_nan=False``, and those tokens are not portable. Mapping them
#: explicitly keeps ``allow_nan=False`` on, so an unnormalised float is an
#: error rather than a silently non-portable record.
_POSITIVE_INFINITY = "__inf__"
_NEGATIVE_INFINITY = "__-inf__"
_NOT_A_NUMBER = "__nan__"

#: Mapping keys :func:`normalise` reserves for its own encodings. A mapping
#: using one could impersonate the thing it encodes, so one is refused.
_SENTINEL_KEYS = frozenset({"__ndarray__", "__unit__", "__quantity__", "__bytes__", "__str__"})

#: A *string* equal to a float sentinel would impersonate the non-finite
#: float it encodes — normalise(float("nan")) and normalise("__nan__") must
#: not compare equal — so such a string is wrapped rather than passed through.
_FLOAT_SENTINELS = frozenset({_POSITIVE_INFINITY, _NEGATIVE_INFINITY, _NOT_A_NUMBER})

#: The distribution name a recorded package is installed under, where it is
#: not the recorded name itself. ampere's distribution is ``ampere-astro``
#: (W6.5, D13: PyPI's ``ampere`` is an unrelated package), and its version is
#: still recorded under ``"ampere"``, the name every earlier run used; without
#: this the lookup by import name would find nothing and drop ampere's own
#: version from the record without a word.
_DISTRIBUTIONS: dict[str, str] = {"ampere": "ampere-astro"}

#: Packages whose versions every run records. Anything else the caller adds.
_RECORDED_PACKAGES = (
    "ampere",
    "numpy",
    "scipy",
    "astropy",
    "arviz",
    "arviz-base",
    "xarray",
    "h5netcdf",
    "netCDF4",
    "emcee",
    "dynesty",
    "zeus-mcmc",
)


# ---------------------------------------------------------------------------
# Canonicalisation and hashing
# ---------------------------------------------------------------------------


def hash_array(array: np.ndarray) -> dict[str, Any]:
    """A dtype-, shape- and content-sensitive fingerprint of one array.

    The bytes are taken in **little-endian, C-contiguous** order regardless of
    the machine's own, so the same data hash the same on any platform, and the
    dtype is recorded by :attr:`numpy.dtype.name` for the same reason. Object
    arrays cannot be hashed by their bytes at all — those bytes are pointers —
    so they go through :func:`normalise` on ``tolist()`` instead.

    Examples
    --------
    >>> import numpy as np
    >>> hash_array(np.array([1.0, 2.0]))["shape"]
    [2]
    >>> hash_array(np.array([1.0, 2.0]))["dtype"]
    'float64'
    >>> hash_array(np.array(["W1", "W2"]))["dtype"]
    'str64'
    """
    array = np.asarray(array)
    if array.dtype.kind == "O":
        content = digest(canonical_json(normalise(array.tolist())))
    else:
        ordered = np.ascontiguousarray(array.astype(array.dtype.newbyteorder("<"), copy=False))
        content = digest(ordered.tobytes(order="C"))
    return {"dtype": array.dtype.name, "shape": [int(n) for n in array.shape], "digest": content}


def normalise(obj: object) -> Any:
    """Convert an arbitrary object into a JSON tree with no non-finite floats.

    Raises
    ------
    ResultsError
        If something in the tree has no defined normal form. Refusing is
        deliberate: a provenance record that silently dropped an unrecognised
        field would be worse than no record, because it would compare equal to a
        run that differed in exactly that field.

    Examples
    --------
    >>> import numpy as np, astropy.units as u
    >>> normalise({"n": np.int64(3), "u": u.Jy})
    {'n': 3, 'u': {'__unit__': 'Jy'}}
    >>> normalise(float("-inf"))
    '__-inf__'
    >>> normalise(object())
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.ResultsError: cannot record an object of type 'object'...
    """
    if isinstance(obj, str):
        # A string equal to a float sentinel is wrapped, or it would hash the
        # same as the non-finite float it spells.
        return {"__str__": obj} if obj in _FLOAT_SENTINELS else obj
    if obj is None or isinstance(obj, bool | int):
        return obj
    if isinstance(obj, float):
        return _normalise_float(obj)
    if isinstance(obj, enum.Enum):
        return normalise(obj.value)
    if isinstance(obj, np.ndarray):
        return {"__ndarray__": hash_array(obj)}
    if isinstance(obj, np.generic):
        return normalise(obj.item())
    if isinstance(obj, u.Quantity):
        value = normalise(np.asarray(obj.value))
        return {"__quantity__": {"value": value, "unit": _unit(obj.unit)}}
    if isinstance(obj, u.UnitBase):
        return {"__unit__": _unit(obj)}
    if isinstance(obj, bytes | bytearray):
        return {"__bytes__": bytes(obj).hex()}
    if isinstance(obj, Mapping):
        normalised: dict[str, Any] = {}
        for key, value in obj.items():
            name = str(key)
            if name in _SENTINEL_KEYS:
                # Otherwise a mapping could impersonate an array, a unit or a
                # quantity, and two genuinely different objects would hash the
                # same -- the collision this module's refusal-not-omission rule
                # exists to prevent, arriving by the other door.
                raise ResultsError(
                    f"{name!r} is reserved: it is how a normalised record encodes an array, a "
                    f"unit, a quantity or raw bytes, so a mapping using it as a key could not be "
                    f"told apart from the real thing. Rename the key."
                )
            normalised[name] = normalise(value)
        return normalised
    if isinstance(obj, Sequence):
        return [normalise(item) for item in obj]
    if isinstance(obj, set | frozenset):
        # Sets have no order, so they are recorded as their sorted canonical
        # forms rather than in iteration order, which is not reproducible.
        return sorted(canonical_json(normalise(item)) for item in obj)
    raise ResultsError(
        f"cannot record an object of type {type(obj).__name__!r} in a provenance record: it has "
        f"no defined JSON form. Convert it to a plain mapping, sequence, string or number first, "
        f"or leave it out of the record deliberately."
    )


def _normalise_float(value: float) -> float | str:
    if value == float("inf"):
        return _POSITIVE_INFINITY
    if value == float("-inf"):
        return _NEGATIVE_INFINITY
    if value != value:  # NaN, without importing math for one comparison
        return _NOT_A_NUMBER
    return float(value)


def _unit(unit: u.UnitBase | None) -> str | None:
    return None if unit is None else str(unit.to_string())


def canonical_json(obj: object) -> str:
    """The one serialisation everything in this module hashes.

    ``sort_keys=True`` so mapping order cannot change a digest; no whitespace so
    a digest does not depend on a formatter; ``allow_nan=False`` so a
    non-normalised float is an error rather than a non-portable token.
    """
    return json.dumps(
        normalise(obj),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    )


def digest(payload: str | bytes) -> str:
    """A 32-character BLAKE2b hexadecimal digest of ``payload``."""
    data = payload.encode("utf-8") if isinstance(payload, str) else payload
    return hashlib.blake2b(data, digest_size=DIGEST_BYTES, person=_PERSON).hexdigest()


def hash_of(obj: object) -> str:
    """:func:`digest` of :func:`canonical_json` — the recipe, in one call."""
    return digest(canonical_json(obj))


# ---------------------------------------------------------------------------
# Fingerprints of ampere's own objects
# ---------------------------------------------------------------------------


def container_fingerprint(container: FunctionSamples) -> dict[str, Any]:
    """Everything about an observed container that a run's identity depends on.

    Coordinates, values, uncertainties, mask, per-sample auxiliary arrays, units
    and the fidelity tag — every array by content. ``meta`` is deliberately
    excluded: it is free-form annotation, and a changed comment is not a
    different dataset.
    """
    return {
        "kind": type(container).__name__,
        "axes": [
            {"name": axis.name, "unit": _unit(axis.unit), "values": hash_array(axis.values)}
            for axis in container.axes
        ],
        "values": hash_array(container.values),
        "unit": _unit(container.unit),
        "uncertainty": (
            None if container.uncertainty is None else hash_array(container.uncertainty)
        ),
        "mask": None if container.mask is None else hash_array(container.mask),
        "extra_coords": {
            name: hash_array(values) for name, values in sorted(container.extra_coords.items())
        },
        "fidelity": container.fidelity,
    }


def hash_container(container: FunctionSamples) -> str:
    """The data hash of one observed container."""
    return hash_of(container_fingerprint(container))


def buffer_fingerprint(owner: object) -> list[dict[str, Any]]:
    """Every buffer one :class:`~ampere.core.parameter.Parameterised` declares.

    Buffers are **not** parameters and so appear nowhere in
    :meth:`~ampere.core.parameter.ParameterSet.to_spec` — but they are the
    wavelength grids, opacity tables, filter curves and response matrices a
    model computes with (``architecture.md`` §6), so a run whose buffers moved
    is a different run even though its declaration is identical. Leaving them
    out would make :func:`problem_fingerprint` unusable as the cache key
    ``DEVELOPMENT_PLAN.md`` §7 asks for: an emulator trained against one
    response matrix would be served for a fit against another.

    Hashed by content, in declaration order, which is also the order a backend
    registers them in.
    """
    buffers = getattr(owner, "buffers", None)
    if buffers is None:
        return []
    return [
        {
            "name": buffer.name,
            "unit": _unit(buffer.unit),
            "values": hash_array(buffer.array),
        }
        for buffer in buffers
    ]


# The solver's identity-and-configuration description that used to live here
# (_describe_solver) moved into Likelihood.to_spec with R7's promotion: the
# name alone was never enough — DenseGP's jitter changes the number the same
# theta scores — and the object that knows its own configuration is the one
# that should describe it.


def describe_likelihood(likelihood: Likelihood) -> dict[str, Any]:
    """The family, noise model, solver, kernel and censoring of one likelihood.

    R7 was granted (ruled 2026-09-03, confirmed by W1.13's consolidated
    serialisation review): the declarative assembly this function used to do
    is now :meth:`ampere.core.likelihood.Likelihood.to_spec` — the one
    definition backends and the conformance suite share. What remains here is
    exactly this module's business, per the review's rule that **specs
    describe declarations and provenance fingerprints content**: the buffers'
    content hashes, and the censoring codes' — per-sample data the spec
    deliberately carries only as counts.

    The buffers are fingerprinted on the family and the noise model as well
    as on the ``Likelihood`` itself — a fix the review found: ``Likelihood``
    forwards *parameters* from its pieces, never buffers, so the old
    ``buffer_fingerprint(likelihood)`` alone was blind to a family's
    background template or a noise model's tabulated response, exactly the
    stale-cache trap ``DEVELOPMENT_PLAN.md`` §7 warns about. (The mapping
    change rode a ``PROVENANCE_SCHEMA_VERSION`` bump.)
    """
    described: dict[str, Any] = likelihood.to_spec()
    described["buffers"] = {
        "likelihood": buffer_fingerprint(likelihood),
        "family": buffer_fingerprint(likelihood.family),
        "noise": buffer_fingerprint(likelihood.noise),
    }
    censoring = likelihood.censoring
    if censoring is not None:
        described["censoring"]["kinds"] = hash_array(np.asarray(censoring.kinds))
    return described


def _describe_instrument(instrument: Instrument) -> dict[str, Any]:
    return {
        "label": instrument.label,
        "channel": instrument.channel,
        "input_kind": instrument.input_kind.__name__,
        "steps": [
            {
                "label": step.label,
                "class": type(step).__name__,
                "buffers": buffer_fingerprint(step),
            }
            for step in instrument.steps
        ],
    }


def dataset_fingerprint(dataset: Dataset) -> dict[str, Any]:
    """Everything about one :class:`~ampere.core.dataset.Dataset` a run depends on.

    ``foreign`` (W8.20) is present only where a step, the noise model, the family
    or anything they hold runs a :class:`~ampere.core.ForeignFunction`: each by
    where it is held. Conditional, as :func:`model_fingerprint`'s is, so the
    fingerprint of a dataset with none is unchanged.
    """
    fingerprint = {
        "label": dataset.label,
        "model": dataset.model,
        "channel": dataset.channel,
        "observed": container_fingerprint(dataset.observed),
        "instrument": _describe_instrument(dataset.instrument),
        "likelihood": describe_likelihood(dataset.likelihood),
        "latent_size": None if dataset.latent is None else int(dataset.latent.size),
    }
    if foreign := held_foreign_functions(foreign_holders(dataset), notes=WalkNotes()):
        fingerprint["foreign"] = {path: held.describe() for path, held in foreign.items()}
    return fingerprint


def _joint_foreign(problem: FittingProblem) -> dict[str, Any]:
    """``{"joint_foreign": ...}``, or nothing where no joint noise group runs a host callable.

    A joint group belongs to no dataset, so no :func:`dataset_fingerprint` sees
    it (W8.20).
    """
    found = problem.foreign_functions
    described = {
        group: {path: held.describe() for path, held in found[group].items()}
        for group in problem.datasets.joint
        if group in found
    }
    return {"joint_foreign": described} if described else {}


#: Keys of :func:`model_fingerprint` that name the *implementation* rather than
#: the declaration. :func:`neutral_model_identity` is the fingerprint without
#: them.
_IMPLEMENTATION_KEYS = ("class", "module")


def model_fingerprint(model: object) -> dict[str, Any]:
    """One model's identity: its class, its declaration, its data, its configuration.

    All are needed and none is implied by another. Two models of *different
    classes* can declare the same parameters and compute completely different
    things; the same class with the same parameters can be built on a different
    wavelength grid; and the declaration itself is what ``lowering.md`` §9.2
    makes order-sensitive.

    ``describe`` closes the fourth gap (``results.md`` §13.13, ruled
    2026-09-03, landed W2.1): a plain Python attribute that changes what the
    model computes — a ``Redden(law="ccm89")`` — is neither a parameter nor a
    buffer, so without the hook two such fits share a cache key while scoring
    differently. :meth:`~ampere.core.Parameterised.describe` is opt-in and
    returns ``None`` unless a model overrides it.

    ``foreign`` (W8.0) is present only for a model holding a
    :class:`~ampere.core.ForeignFunction`, itself or in anything it holds
    (W8.20): the host callables it runs, by qualified name and source hash.
    Conditional, so every fingerprint taken before it existed is unchanged.
    """
    parameters = getattr(model, "parameters", None)
    describe = getattr(model, "describe", None)
    foreign = foreign_callables(model)
    fingerprint: dict[str, Any] = {
        "class": type(model).__name__,
        "module": type(model).__module__,
        "parameters": None if parameters is None else parameters.to_spec(),
        "buffers": buffer_fingerprint(model),
        "describe": None if describe is None else describe(),
    }
    if foreign:
        fingerprint["foreign"] = foreign
    return fingerprint


def neutral_model_identity(model: object) -> dict[str, Any]:
    """:func:`model_fingerprint` minus the implementation — what two backends share.

    **Offer, never serve** (ruled by Peter 2026-09-03 at the freeze's
    escalations; ``results.md`` §14). ``ampere_problem_hash`` stays
    deliberately backend-variant: it fingerprints the model's class and module
    precisely so that two differently implemented forward models never share a
    cache key, and a backend's lowered model *is* a different implementation.

    This derived identity drops exactly those two keys and keeps the rest — the
    parameter declaration, the buffers, the ``describe()`` configuration — so a
    reference-backend emulator and a torch fit of the same declaration can be
    recognised as candidates for one another. What it cannot do is pin the
    *mathematics*: two implementations of one declaration may legitimately
    differ. So a match licenses **offering** a cached artefact, with its
    provenance shown, and never silently serving one.
    """
    fingerprint = model_fingerprint(model)
    return {key: value for key, value in fingerprint.items() if key not in _IMPLEMENTATION_KEYS}


def model_identity_hash(model: object) -> str:
    """A cache key for :func:`neutral_model_identity` — the "offer" key."""
    return hash_of(neutral_model_identity(model))


def problem_fingerprint(problem: FittingProblem) -> dict[str, Any]:
    """The whole composition, in the form :func:`hash_of` turns into a cache key.

    Ordered where order matters (the merged parameter spec, the dataset
    sequence) and keyed where it does not.
    """
    return {
        "version": PROVENANCE_SCHEMA_VERSION,
        "parameters": problem.parameters.to_spec(),
        "free_size": int(problem.free_size),
        "models": {label: model_fingerprint(model) for label, model in problem.models.items()},
        "model_bindings": dict(problem.bindings),
        "datasets": [dataset_fingerprint(problem.datasets[label]) for label in problem.datasets],
        "ties": [{"name": tie.name, "sites": list(tie.sites)} for tie in problem.ties],
        "sites": {name: list(paths) for name, paths in problem.sites().items()},
        **_joint_foreign(problem),
    }


def population_records(problem: FittingProblem) -> list[dict[str, Any]]:
    """The problem's population declarations, names only, in merge order (W7.1).

    One entry per :class:`~ampere.core.Population`: its name, its component
    label, its layout, its ``over`` entries exactly as declared (qualified
    paths included) and the bare names of its members and hyperpriors. The
    priors are not repeated: they are in the merged spec under the
    population's own component.
    """
    return [
        {
            "name": population.name,
            "label": population.component,
            "layout": population.layout,
            "over": list(population.over),
            "members": list(population.member_names),
            "hyperpriors": list(population.hyperprior_names),
        }
        for population in problem.populations
    ]


def spec_hashes(problem: FittingProblem) -> dict[str, Any]:
    """The joint spec hash, and one per top-level merge component.

    The ``"spec"`` entry is the load-bearing one — it is the *merged* set, in the
    order ``lowering.md`` §9.2 says a lowered model's seeding depends on. The
    per-component entries are a convenience: if two runs disagree, they say
    where.

    The two live in **separate** namespaces, under ``"spec"`` and
    ``"components"``, rather than in one flat mapping. A component label is a
    user's choice and ``"spec"`` is an ordinary word in this domain, so a
    dataset or model innocently labelled ``spec`` would otherwise overwrite the
    joint entry — and silently, leaving ``ampere_spec_hash`` reporting one
    component's declaration instead of the whole run's, which is exactly the
    property everything downstream relies on it for.
    """
    components: dict[str, str] = {}
    for label, component in problem.datasets.components().items():
        merged = cast("ParameterSet", getattr(component, "merged", component))
        components[label] = hash_of(merged.to_spec())
    for label, model in problem.models.items():
        components[label] = hash_of(model.parameters.to_spec())
    return {"spec": hash_of(problem.parameters.to_spec()), "components": components}


def model_hash_fingerprint(problem: FittingProblem) -> dict[str, Any]:
    """Everything :func:`model_hash` hashes: model and dataset identity, minus the prior.

    W3.5's finding, promoted here at W3.12: :func:`spec_hashes`' ``"spec"``
    entry is *only* the merged parameter declaration, and a likelihood family,
    noise model, solver or kernel swap that leaves every parameter's name and
    prior unchanged is invisible to it — two runs that would score completely
    differently share a spec hash. This fingerprint is the complement: every
    model's :func:`model_fingerprint` with its ``"parameters"`` entry
    stripped out (that entry is just this model's slice of the *merged* prior
    the spec hash already covers, in the trace order only the merged set gets
    right — ``lowering.md`` §9.2), every dataset's :func:`dataset_fingerprint`
    with its ``"observed"`` entry stripped out (the data hash's job), and the
    model bindings, which wire models to datasets and are themselves part of
    what "the same model" means.

    Kept separate from :func:`spec_hashes` and :func:`dataset_fingerprint`'s
    own ``"observed"`` entry on purpose — not one blended fingerprint — so a
    caller comparing two problems can say *which* of "prior", "model" or
    "data" moved rather than only that something did
    (:class:`~ampere.results.artefacts.ArtefactKey` does exactly this).
    """
    return {
        "models": {
            label: {
                key: value for key, value in model_fingerprint(model).items() if key != "parameters"
            }
            for label, model in problem.models.items()
        },
        "model_bindings": dict(problem.bindings),
        "datasets": [
            {
                key: value
                for key, value in dataset_fingerprint(problem.datasets[label]).items()
                if key != "observed"
            }
            for label in problem.datasets
        ],
        **_joint_foreign(problem),
    }


def model_hash(problem: FittingProblem) -> str:
    """The cache key :func:`spec_hashes` alone cannot be — see :func:`model_hash_fingerprint`.

    Recorded on every run and training set as ``ampere_model_hash``
    (schema 6), and what :func:`~ampere.results.training.append_training_set`
    now checks alongside ``ampere_spec_hash`` before growing a file, and what
    :func:`~ampere.results.artefacts.artefact_key` uses for
    :class:`~ampere.results.artefacts.ArtefactKey`'s ``model_hash`` field —
    the same recipe, called once from each place rather than reinvented at
    either.
    """
    return hash_of(model_hash_fingerprint(problem))


# ---------------------------------------------------------------------------
# Versions
# ---------------------------------------------------------------------------


def package_versions(extra: Sequence[str] = ()) -> dict[str, str]:
    """Installed versions of the packages a run's numbers depend on.

    Read from installed distribution metadata rather than by importing, so
    asking what version of jax is present does not import jax.
    """
    versions: dict[str, str] = {"python": ".".join(str(n) for n in sys.version_info[:3])}
    for name in (*_RECORDED_PACKAGES, *extra):
        try:
            versions[name] = _metadata.version(_DISTRIBUTIONS.get(name, name))
        except _metadata.PackageNotFoundError:
            continue
    return versions


# ---------------------------------------------------------------------------
# The attrs themselves
# ---------------------------------------------------------------------------


def _solved_in_turn(problem: FittingProblem, noise: Any) -> bool:
    """Whether a joint group takes its rotated route, which the uncertainties decide."""
    channels = [problem.datasets[label].observed for label in noise.datasets]
    columns = [
        np.asarray(channel.uncertainty, dtype=float).ravel()[np.asarray(channel.valid).ravel()]
        for channel in channels
        if channel.uncertainty is not None
    ]
    return not columns or noise.route(np.column_stack(columns)) == ROTATED_ROUTE


def solver_configs(problem: FittingProblem) -> dict[str, Any]:
    """Each dataset's GP solver configuration, by label. Recorded, never hashed.

    A joint noise group's is in :func:`joint_noise_records`, not here.

    ``inference.md`` §10a fold-in 10 (W2.13). A solver's *declaration* — the
    jitter that changes the number a given θ scores — is in the spec and in
    the spec hash, where ``results.md`` §14 requires two backends to agree.
    Its *configuration* — the dtype and device it factorises in, and a future
    deliberate float32 opt-out — is not: two backends legitimately differ on
    it, and folding it into the hash would break the one cross-backend promise
    that section makes. So it travels here instead, and nothing hashes this
    function's output.

    A joint noise group's one solver is recorded under the group's own label
    (**W8.37**; no dataset holds it), which no dataset can share. The size a
    solver is asked about is the number of rows its likelihood is evaluated on:
    the samples a dataset retains, and for a group the samples *each* channel
    retains, since the channels share one grid and are solved for in turn. A
    group whose channels carry unequal uncertainties is not solved by the solver
    at all, only from its features, so what depends on a size is left out there.

    Datasets with no GP, and solvers with nothing to report (the reference
    ones), are omitted, so the common case records an empty mapping.
    """
    configs: dict[str, Any] = {}
    scored = [
        (label, problem.datasets[label].likelihood.noise, label) for label in problem.datasets
    ]
    scored += [
        (group, noise, cast("JointGaussianProcessNoise", noise).datasets[0])
        for group, noise in problem.datasets.joint.items()
    ]
    for label, noise, member in scored:
        solver = getattr(noise, "solver", None)
        if solver is None:
            continue
        observed = problem.datasets[member].observed
        if label in problem.datasets.joint and not _solved_in_turn(problem, noise):
            config = dict(solver.provenance_config())
        else:
            config = dict(solver.provenance_at(int(np.sum(np.asarray(observed.valid)))))
        if config:
            configs[label] = config
    return configs


def _undescribed(piece: object) -> dict[str, Any]:
    """A user's own object in a joint noise model: its class, and that no more is known."""
    return {"class": type(piece).__name__, "described": False}


def joint_noise_records(problem: FittingProblem) -> dict[str, dict[str, Any]]:
    """Each joint noise group's declaration and solver, by group label (**W8.27**).

    A group belongs to the collection and to no dataset, so neither the
    ``ampere_likelihoods`` nor the ``ampere_solver_config`` attribute sees it.
    Each entry has ``members`` (dataset labels in channel order), ``noise`` (the
    class), ``parameters`` and ``buffers``, and where the noise model has them
    ``kernel``, ``coupling`` (the class), ``solver`` (as
    :func:`ampere.core.likelihood.describe_solver`) and ``solver_config`` (its
    :meth:`ampere.core.likelihood.GPSolver.provenance_config`). Recorded,
    never hashed. Empty for a problem with no joint group.

    A user's own joint noise model may keep something other than a
    :class:``ampere.core.likelihood.Kernel` or
    :class:``ampere.core.likelihood.GPSolver` under those names: it is recorded
    by class, with ``"described": false``, and its contents are not.
    """
    records: dict[str, dict[str, Any]] = {}
    for label, noise in problem.datasets.joint.items():
        record: dict[str, Any] = {
            "members": list(getattr(noise, "datasets", ())),
            "noise": type(noise).__name__,
            "parameters": noise.parameters.to_spec(),
            "buffers": buffer_fingerprint(noise),
        }
        kernel = getattr(noise, "kernel", None)
        if isinstance(kernel, Kernel):
            record["kernel"] = kernel.spec().to_dict()
        elif kernel is not None:
            record["kernel"] = _undescribed(kernel)
        coupling = getattr(noise, "coupling", None)
        if coupling is not None:
            record["coupling"] = type(coupling).__name__
        solver = getattr(noise, "solver", None)
        if isinstance(solver, GPSolver):
            record["solver"] = describe_solver(solver)
            record["solver_config"] = dict(solver.provenance_config())
        elif solver is not None:
            name = type(solver).__name__
            record["solver"] = {"name": name, **_undescribed(solver)}
            exact = getattr(solver, "EXACT", None)
            if isinstance(exact, bool):
                record["solver"]["exact"] = exact
        records[label] = record
    return records


def joint_noise_mismatch(attrs: Mapping[str, Any], problem: FittingProblem) -> str | None:
    """How *problem*'s joint noise groups differ from those *attrs* records, or ``None``.

    The hashes do not see inside a group, so a comparison of hashes alone lets a
    problem with another kernel or solver pass for the run's own. ``solver_config``
    (device and dtype) is left out. ``None`` too where nothing was recorded: a run
    with no group, or one written before the record existed.
    """
    recorded = attrs.get(f"{ATTR_PREFIX}joint_noise")
    if recorded is None:
        return None
    theirs = json.loads(recorded)
    ours = json.loads(canonical_json(joint_noise_records(problem)))
    found: list[str] = []
    for label in sorted(set(theirs) | set(ours)):
        if label not in theirs or label not in ours:
            where = "the record" if label in theirs else "the problem given"
            found.append(f"joint noise group {label!r} is only in {where}")
            continue
        keys = sorted((set(theirs[label]) | set(ours[label])) - {"solver_config"})
        differing = [
            f"{key} (recorded {canonical_json(theirs[label].get(key))}, given "
            f"{canonical_json(ours[label].get(key))})"
            for key in keys
            if theirs[label].get(key) != ours[label].get(key)
        ]
        if differing:
            found.append(f"joint noise group {label!r} differs in " + "; ".join(differing))
    return ". ".join(found) or None


def free_priors(problem: FittingProblem) -> dict[str, dict[str, Any]]:
    """Each free parameter's own declared prior, neutrally described (W5.22, schema 8).

    One entry per name in ``problem.parameters.free_names``. An ordinary
    declared prior (a frozen ``scipy.stats`` distribution) is described by
    :func:`~ampere.core.parameter.describe_prior` and recorded as
    ``{"kind": "prior_spec", **PriorSpec.to_dict()}``; a
    :class:`~ampere.core.parameter.HierarchicalPrior` member is recorded as
    ``{"kind": "hierarchical", **HierarchicalPrior.to_dict()}`` instead,
    since its distribution parameters are references to other parameters
    rather than numbers, and no marginal prior can be built from that alone
    -- a reader wanting one (:func:`ampere.results.population.fit_population`
    among them) can tell the two kinds apart by this key rather than by the
    shape of the rest of the mapping.

    A ``FittingProblem`` handed to :func:`provenance_attrs` is fully
    resolved (``problem.parameters.is_resolved``), so every name in
    ``free_names`` has a prior that is one of these two kinds -- never
    ``None`` (that is what makes a parameter *deferred* rather than free).
    """
    priors: dict[str, dict[str, Any]] = {}
    for name in problem.parameters.free_names:
        prior = problem.parameters[name].prior
        if isinstance(prior, HierarchicalPrior):
            priors[name] = {"kind": "hierarchical", **prior.to_dict()}
        else:
            priors[name] = {"kind": "prior_spec", **describe_prior(prior).to_dict()}
    return priors


@walking_once()  # the record asks where the foreign functions are about six times
def provenance_attrs(
    problem: FittingProblem,
    *,
    engine: str | None = None,
    backend: str | None = None,
    realised: bool = False,
    registered_lowerings: Sequence[Mapping[str, Any]] | None = None,
    extra: Mapping[str, object] | None = None,
    start: Any = "prior",
) -> dict[str, Any]:
    """The ``ampere_*`` attributes every emitted run carries.

    Every value is a netCDF-safe scalar: an ``int``, or a ``str`` holding
    canonical JSON for anything structured. Nothing here is large — in
    particular the free-parameter *names* are recorded (one per parameter,
    alongside each one's own declared prior since W5.22 — see
    :func:`free_priors`) and the per-element ``free_labels()`` are not,
    because a 10⁵-element latent block's labels are exactly what
    ``likelihoods.md`` §16 tells this contract not to materialise.

    Parameters
    ----------
    problem
        The composed problem the run was over.
    engine
        The sampler or optimiser that produced the draws, e.g. ``"emcee"``.
    backend
        Which rung of the capability ladder executed it. **Optional since
        W2.12**, and normally omitted: the backend is §4.5's fourth capability
        flag, so ``problem.backend`` already knows, and ``ampere_backend`` is
        therefore a fact about the problem rather than a claim by the caller.
        Passing a value that disagrees with the problem raises: recording it
        would be recording a falsehood, and silently preferring one of the two
        would hide a real configuration mistake.
    realised
        Whether the draws were scored through the backend's **realisation** —
        the differentiable native form of the problem (``inference.md`` §10a)
        — rather than through the numpy contract path. Recorded as
        ``ampere_realised`` (``1``/``0``: netCDF has no boolean attribute
        type) on every run, including the gradient-free ones, because "this
        run's gradients were real" and "this run had no gradients" are the two
        answers a reader needs to tell apart and silence distinguishes
        neither.
    registered_lowerings
        The **user-registered** lowering rows the run consulted, from
        :func:`ampere.core.lowering.provenance_entries`. ``lowering.md``
        §12.8's stamping, first-class since W2.13: W2.6 deferred the key
        "until a real backend drives lowering end to end", and a realisation
        is that. Empty for a run that used only ampere's own table, which is
        the signal — the question a reviewer is asking is "did this depend on
        something outside the conformance suite's guarantees?".
    extra
        Further entries, JSON-normalised and prefixed like the rest. Use it for
        engine-specific settings (step size, number of live points).
    start
        What the run started from (W6.7, schema 9): a route name —
        ``"prior"`` (the default, every engine's prior-draw start),
        ``"user"``, ``"pathfinder"`` — written as ``ampere_start_route``; or
        an :class:`~ampere.results.Optimum` (anything with a
        ``start_record()`` and a ``route``), which writes its route there and
        its :meth:`~ampere.results.Optimum.start_record` as canonical JSON in
        ``ampere_start``, so a posterior's start is reproducible from its
        archive.

    Notes
    -----
    ``ampere_model_hash`` (W3.12, schema 6) is :func:`model_hash`'s digest —
    every model and dataset fingerprint with its prior/data slice stripped
    out, plus the model bindings. It is what
    :func:`~ampere.results.training.append_training_set` now checks beside
    ``ampere_spec_hash`` before growing a training set, and what
    :func:`~ampere.results.artefacts.artefact_key` uses rather than
    recomputing its own copy: a kernel, solver or family swap that leaves
    every parameter's name and prior unchanged moves this hash and not the
    spec hash, which is exactly the case the spec hash alone cannot catch.

    One attribute is **conditional**: ``ampere_foreign_parts`` (W3.8), the
    located names of the pieces this problem composes from another backend —
    a numpy kernel inside a torch problem, say, accepted because the problem
    declared ``allow_foreign_parts=True``. It is absent from every other run,
    and its absence is the ordinary case rather than a missing value: a run
    that carries it is a run whose named pieces could not have contributed a
    gradient, which is exactly what a reader asking "were this fit's GP
    hyperparameters actually fitted natively?" needs to know.

    Examples
    --------
    >>> import numpy as np, scipy.stats as st, astropy.units as u
    >>> from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum
    >>> class Line(Model):
    ...     def __init__(self, wavelength):
    ...         self.register_buffer("wavelength", wavelength, unit=u.um)
    ...         self.register_parameter(Parameter("slope", st.norm(1.0, 1.0)))
    ...     def evaluate(self, **values):
    ...         ctx = self.context(values)
    ...         return Spectrum(ctx["wavelength"] * u.um, ctx["slope"] * ctx["wavelength"] * u.Jy)
    >>> grid = np.array([1.0, 2.0, 3.0])
    >>> observed = Spectrum(
    ...     grid * u.um, [2.0, 4.0, 6.0] * u.Jy, uncertainty=[0.1, 0.1, 0.1] * u.Jy
    ... )
    >>> problem = FittingProblem(Line(grid), [Dataset(observed)], seed=20260902)
    >>> attrs = provenance_attrs(problem, engine="emcee")
    >>> attrs["ampere_seed"], attrs["ampere_seed_source"]
    (20260902, 'explicit')
    >>> len(attrs["ampere_spec_hash"])
    32
    >>> attrs["ampere_free_names"]
    '["model.slope"]'
    >>> import json
    >>> slope_prior = json.loads(attrs["ampere_free_priors"])["model.slope"]
    >>> slope_prior["kind"], slope_prior["family"], slope_prior["kwds"]
    ('prior_spec', 'norm', {'loc': 1.0, 'scale': 1.0})
    >>> attrs["ampere_log_likelihood_decomposition"]
    'per_dataset'

    The spec hash moves when the declaration moves, which is the whole point —
    a changed prior is a different run even at the same seed:

    >>> class Steeper(Line):
    ...     def __init__(self, wavelength):
    ...         self.register_buffer("wavelength", wavelength, unit=u.um)
    ...         self.register_parameter(Parameter("slope", st.norm(2.0, 1.0)))
    >>> other = FittingProblem(Steeper(grid), [Dataset(observed)], seed=20260902)
    >>> provenance_attrs(other)["ampere_spec_hash"] == attrs["ampere_spec_hash"]
    False

    and so does the data hash when the data move:

    >>> moved = Spectrum(grid * u.um, [2.0, 4.0, 6.1] * u.Jy, uncertainty=[0.1] * 3 * u.Jy)
    >>> shifted = FittingProblem(Line(grid), [Dataset(moved)], seed=20260902)
    >>> provenance_attrs(shifted)["ampere_data_hash"] == attrs["ampere_data_hash"]
    False
    """
    declared = problem.capabilities.backend
    if backend is not None and str(backend) != declared:
        raise ResultsError(
            f"this run was told it ran on backend {str(backend)!r}, but the problem's pieces "
            f"declare {declared!r}. Since W2.12 the backend is a capability flag rather than "
            f"something a caller asserts, so ampere_backend is a fact and there is nothing to "
            f"reconcile here: drop the backend= argument, or compose the problem from the "
            f"backend you meant (or pass capabilities=Capabilities(backend=...) to it)."
        )
    data_hashes = {
        label: hash_container(problem.datasets[label].observed) for label in problem.datasets
    }
    hashes = spec_hashes(problem)
    attrs: dict[str, Any] = {
        "schema_version": PROVENANCE_SCHEMA_VERSION,
        "backend": declared,
        "engine": "" if engine is None else str(engine),
        "library_versions": canonical_json(package_versions()),
        "spec_hash": hashes["spec"],
        "component_spec_hashes": canonical_json(hashes["components"]),
        "data_hash": hash_of(data_hashes),
        "data_hashes": canonical_json(data_hashes),
        "problem_hash": hash_of(problem_fingerprint(problem)),
        # The backend-neutral half, per model (ruled 2026-09-03, results.md
        # §14). Two backends implementing one declaration agree here and
        # disagree on problem_hash above, which is the whole point: this is
        # what licenses *offering* a cross-backend emulator, with its
        # provenance shown, and problem_hash is what stops one being served.
        "model_identity_hashes": canonical_json(
            {label: model_identity_hash(model) for label, model in problem.models.items()}
        ),
        # W3.12 (schema 6): the composition ampere.results.artefacts built
        # locally at W3.5, promoted here. Answers "same likelihood family,
        # noise model, solver and kernel, on the same data, wired the same
        # way?" -- the gap ampere_spec_hash alone leaves open, since two
        # likelihoods differing only in kernel or solver can declare
        # identical parameters and so share a spec hash while scoring
        # completely differently.
        "model_hash": model_hash(problem),
        "capabilities": canonical_json(problem.capabilities.to_dict()),
        "free_size": int(problem.free_size),
        "free_names": canonical_json(list(problem.parameters.free_names)),
        # W7.0, schema 10: the derived parameters, whose posterior variables are
        # deterministic functions of the draws rather than sampled dimensions.
        "derived": canonical_json(list(problem.parameters.derived_names)),
        # W7.1, schema 12: the population declarations, which the merged spec
        # reflects but nothing else records -- a dataset's own spec no longer
        # declares a leaf a population over its path replaced.
        "populations": canonical_json(population_records(problem)),
        # W5.22, schema 8: each free parameter's own declared prior, neutrally
        # described -- what lets a reader (fit_population among them) read
        # pi_0 back off a run rather than take it as a required argument.
        "free_priors": canonical_json(free_priors(problem)),
        "plates": canonical_json(problem.parameters.plates),
        "tied_names": canonical_json(list(problem.tied_names)),
        "sites": canonical_json({name: list(v) for name, v in problem.sites().items()}),
        "dataset_labels": canonical_json(list(problem.datasets)),
        "dataset_channels": canonical_json(
            {label: problem.datasets[label].channel for label in problem.datasets}
        ),
        "model_labels": canonical_json(sorted(problem.models)),
        "model_bindings": canonical_json(dict(problem.bindings)),
        "likelihoods": canonical_json(
            {
                label: describe_likelihood(problem.datasets[label].likelihood)
                for label in problem.datasets
            }
        ),
        "failure_counts": canonical_json(
            {str(reason): int(count) for reason, count in problem.failure_counts.items()}
        ),
        "failures": canonical_json([failure.to_dict() for failure in problem.failures]),
        "log_likelihood_decomposition": "per_dataset",
        # W2.13's three (schema 5). All are recorded and none is hashed.
        "realised": int(bool(realised)),
        "registered_lowerings": canonical_json(
            [] if registered_lowerings is None else [dict(row) for row in registered_lowerings]
        ),
        "solver_config": canonical_json(solver_configs(problem)),
    }
    # W3.8, and **conditional**: present only for a problem composed with
    # allow_foreign_parts=True (or one whose capabilities= override hid a
    # foreign piece), which is a composition no earlier ampere could build at
    # all. A key that cannot appear on any run an existing reader has seen
    # cannot change how that reader reads one, so this rides no
    # PROVENANCE_SCHEMA_VERSION bump; the *names* are recorded rather than a
    # bare flag because "this run had no gradients through some piece" is only
    # actionable if it says which piece.
    # W6.7, schema 9: what the run started from.
    record = getattr(start, "start_record", None)
    if callable(record):
        attrs["start_route"] = str(start.route)
        attrs["start"] = canonical_json(record())
    else:
        attrs["start_route"] = str(start)
    foreign = problem.foreign_part_names
    if foreign:
        attrs["foreign_parts"] = canonical_json(list(foreign))
    # W8.0, conditional for the same reason: the host callables the problem runs,
    # readable here as well as hashed into model_hash above. Since W8.20 those on
    # steps, in likelihoods and in the objects any piece holds, by where they are.
    # W8.22: and the executor of one that has one, which is merged in here and not in
    # describe(), because that is what the fingerprints hash and a pool changes no identity.
    callables = {
        label: {
            path: {**held.describe(), **held.describe_executor()}
            for path, held in functions.items()
        }
        for label, functions in problem.foreign_functions.items()
    }
    if callables:
        attrs["foreign_callables"] = canonical_json(callables)
    # W8.27, conditional on the problem having a joint group, so no schema bump
    # and no other run's attributes move. Beside "likelihoods" and
    # "solver_config" rather than inside them: those are keyed by dataset label.
    joint = joint_noise_records(problem)
    if joint:
        attrs["joint_noise"] = canonical_json(joint)
    if problem.seed is None:
        attrs["seed_source"] = "entropy"
    else:
        attrs["seed"] = int(problem.seed)
        attrs["seed_source"] = "explicit"
    if extra:
        for key, value in extra.items():
            if key in attrs:
                raise ResultsError(
                    f"extra provenance key {key!r} would overwrite the one ampere writes; "
                    f"choose another name."
                )
            attrs[key] = _as_attribute(value)
    return {f"{ATTR_PREFIX}{key}": value for key, value in attrs.items()}


def _as_attribute(value: object) -> int | float | str:
    """Coerce one caller-supplied value into something netCDF can actually store.

    The netCDF types are integers, floats and strings; **a boolean is not one of
    them**, and both engines refuse one — netCDF4 with ``illegal data type for
    attribute``, h5netcdf with ``boolean dtypes are not a supported NetCDF
    feature``. A bare ``isinstance(value, int)`` does not catch this, because
    ``bool`` *is* an ``int`` in Python, so ``adapt=True`` used to pass straight
    through and fail much later, at write time, in a backend traceback. Booleans
    become ``0``/``1``; numpy scalars become their Python equivalents (otherwise
    ``np.int64(64)`` was stringified into ``'64'``, losing its type for no
    reason); a non-finite float is JSON-encoded, since netCDF's handling of one
    in an attribute is not portable; everything else becomes canonical JSON.
    """
    if isinstance(value, bool | np.bool_):
        return int(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else canonical_json(value)
    if isinstance(value, str):
        return value
    return canonical_json(value)
