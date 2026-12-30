"""The parameter and prior contract (``DEVELOPMENT_PLAN.md`` §4.1).

This module is the backend-neutral vocabulary in which every ampere model,
instrument, likelihood and dataset declares *what can vary* and *what is
constant*. Nothing here knows about torch, jax, numpyro or paramax: it is
numpy/scipy/astropy.units/stdlib only, per ``architecture.md`` §3-4. Lowering
those neutral declarations onto a backend is W1.9's spec and Phase 2's code.

The narrative version of this contract, with worked examples, is
``docs/design/contracts/parameters.md``; that document's examples are executed
as doctests by ``tests/core/test_spec_doctests.py``, so it cannot drift from
this module without the suite going red.

What lives here
---------------
:class:`Parameter`
    One named quantity: prior (declared neutrally, scipy-style), optional
    fixed value, shape, unit, unconstraining bijection, tying label, plate
    membership.
:class:`Buffer`
    One named constant array — the *other* half of ``architecture.md`` §6's
    parameters-vs-buffers contract. Declared explicitly; never inferred.
:class:`ParameterSet`, :class:`BufferSet`
    Ordered, named, immutable collections. ``ParameterSet`` owns pack/unpack,
    ``lnprior``, ``prior_transform``, prior sampling, the unconstrained-space
    round trip, neutral (de)serialisation, and :meth:`ParameterSet.merge`.
:class:`Plate`
    Declarative plate-aware grouping: N members sharing hyperparameters. The
    population-model hook the plan's design horizon (d) asks to keep open.
:class:`Population`
    The same hierarchy declared at *composition* time, over components that
    were written independently — the counterpart :class:`Tie` has always had
    for sharing (**W5.12**).
:class:`Tie`, :class:`Binding`, :class:`ParameterMapping`
    Tying/sharing across models and datasets, and the result of merging.
:class:`Parameterised`
    The declaration mixin a model-like object uses: ``register_parameter`` /
    ``register_buffer``, plus :meth:`Parameterised.context`, the single
    namespace through which an evaluation reads both.

Three conventions worth reading before the API
----------------------------------------------
**Values are plain numbers in the declared unit.** A parameter's unit is
metadata; it is applied once, at composition time (``Parameter.to_value``
accepts a :class:`~astropy.units.Quantity` and returns a float). No
:class:`~astropy.units.Quantity` ever enters the hot loop — see the units trap
in ``DEVELOPMENT_PLAN.md`` §7.

**The flat vector is free parameters only; the value mapping is everything.**
:meth:`ParameterSet.pack` writes the free parameters into a flat array for
samplers; :meth:`ParameterSet.unpack` returns *all* parameters, fixed ones
included. This asymmetry is deliberate: it is what lets a user fix a parameter
(or promote a buffer to one) without the model's evaluation code changing at
all, which is ``architecture.md`` §6's stated test of this contract.

**"Fixed" is not a delta prior.** A fixed parameter has a value and no prior.
It contributes nothing to ``lnprior``, occupies no sampler dimension, and is
still a named part of the model's vocabulary. A delta-function prior would be
a (degenerate, badly behaved) *free* parameter; the two are not
interchangeable and this module refuses to conflate them.
"""

from __future__ import annotations

import ast
import dataclasses
import math
import operator
import types
import warnings
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import Any, Protocol, cast, runtime_checkable

import astropy.units as u
import numpy as np
import scipy.stats as _stats

from .exceptions import (
    CapabilityError,
    OptionalDependencyError,
    ParameterError,
    TyingError,
)
from .settings import AmpereFlatPopulationWarning, settings

__all__ = [
    "DERIVED_ATOL",
    "DERIVED_FUNCTIONS",
    "DERIVED_RTOL",
    "HORSESHOE_SPIKE_SHAPE",
    "HORSESHOE_TAILS",
    "MAX_FLAT_MEMBERS",
    "SEPARATOR",
    "SHRINKAGE_HELPER_FRAMEWORK",
    "SLAB_EXPRESSION",
    "TORCH_MODULE_NAMES",
    "Bijection",
    "Binding",
    "Buffer",
    "BufferSet",
    "Derived",
    "HierarchicalPrior",
    "Identity",
    "Log",
    "Logit",
    "Parameter",
    "ParameterMapping",
    "ParameterSet",
    "Parameterised",
    "Plate",
    "PlateBinding",
    "Population",
    "Prior",
    "PriorSpec",
    "Tie",
    "default_bijection_for",
    "describe_prior",
    "log_density",
    "prior_from_spec",
    "regularised_horseshoe",
    "reserved_names",
    "shrinkage_horseshoe",
]

#: Separator between a component label and a local parameter name in a merged
#: :class:`ParameterSet` (``"spectrum.temperature"``), and between a plate name
#: and its members (``"objects.theta"``). Local names may never contain it.
SEPARATOR = "."

_EMPTY_STR_MAP: Mapping[str, str] = types.MappingProxyType({})
_EMPTY_NUM_MAP: Mapping[str, float] = types.MappingProxyType({})

ArrayLike = Any
Value = Any


# ---------------------------------------------------------------------------
# Names
# ---------------------------------------------------------------------------


def _check_name(name: object, kind: str = "parameter") -> str:
    """Validate a (possibly qualified) declaration name.

    Every dot-separated segment must be a Python identifier, because unqualified
    parameter names are handed to models as keyword arguments and qualified ones
    are built by joining identifiers with :data:`SEPARATOR`.
    """
    if not isinstance(name, str) or not name:
        raise ParameterError(f"a {kind} name must be a non-empty string, got {name!r}")
    if not all(segment.isidentifier() for segment in name.split(SEPARATOR)):
        raise ParameterError(
            f"{kind} name {name!r} is not usable: every {SEPARATOR!r}-separated segment must "
            f"be a valid Python identifier, because parameter values are passed to models as "
            f"keyword arguments and qualified names are built by joining identifiers."
        )
    return name


def _check_local_name(name: object, kind: str = "parameter") -> str:
    """Validate a name that must *not* already be qualified."""
    checked = _check_name(name, kind)
    if SEPARATOR in checked:
        raise ParameterError(
            f"{kind} name {checked!r} must not contain {SEPARATOR!r}: qualified names are "
            f"produced by ParameterSet.merge() and Plate expansion, never declared directly."
        )
    return checked


def _check_component_path(name: object, kind: str = "component path") -> str:
    """Validate a component label optionally followed by a path inside it (**W7.1**).

    ``"obj0"`` (a bare component label) or ``"d0.likelihood"`` /
    ``"d0.instrument.calibrate"`` (the component, then the components inside
    it, one level per segment). Every segment is checked as a bare local name,
    so the grammar is exactly "identifiers joined by :data:`SEPARATOR`"; what
    the segments *resolve* to is checked at the merge, where the retained
    inner mappings are known.
    """
    if not isinstance(name, str) or not name:
        raise ParameterError(f"a {kind} must be a non-empty string, got {name!r}")
    for segment in name.split(SEPARATOR):
        if not segment.isidentifier():
            raise ParameterError(
                f"{kind} {name!r} is not usable: it must be a component label, optionally "
                f"followed by a {SEPARATOR!r}-separated path inside that component "
                f"('d0.likelihood'), and every segment must be a valid Python identifier."
            )
    return name


def _split_component_path(entry: str) -> tuple[str, str]:
    """Split an ``over`` entry into its component and the path inside it.

    ``"d0.instrument.calibrate"`` gives ``("d0", "instrument.calibrate")``;
    a bare entry gives an empty path, ``"obj0"`` → ``("obj0", "")``.
    """
    component, _, rest = entry.partition(SEPARATOR)
    return component, rest


def _leaf_name(rest: str, member: str) -> str:
    """The name a member takes in its component's declaration: ``rest.member`` or ``member``."""
    return f"{rest}{SEPARATOR}{member}" if rest else member


#: Public attribute names of ``torch.nn.Module``, pinned here as a literal.
#:
#: ``ampere.core`` must never import torch (``architecture.md`` §4 rule 2), so
#: this list was computed **offline** — ``sorted(n for n in dir(torch.nn.Module)
#: if not n.startswith("_"))`` under torch 2.13.0 — plus ``training``, which
#: ``nn.Module.__init__`` sets on the instance rather than the class and which
#: collides just the same.
#:
#: It is part of the reserved set because torch's lowering nests every
#: parameter as an attribute of an ``nn.Module`` (``lowering.md`` §6.1): a
#: parameter called ``type`` or ``to`` cannot be carried there whatever the
#: rest of ampere thinks of the name. Stating it in core is what makes the
#: answer the same on every backend (*W5.20*) instead of a torch-only surprise
#: discovered at lowering time.
#:
#: ``tests/backends/test_parameter_namespace.py`` asserts, in the torch
#: environment, that this tuple still covers torch's namespace, so a torch
#: upgrade that adds a name fails loudly in our suite rather than in a user's
#: fit.
TORCH_MODULE_NAMES: tuple[str, ...] = (
    "T_destination",
    "add_module",
    "apply",
    "bfloat16",
    "buffers",
    "call_super_init",
    "children",
    "compile",
    "cpu",
    "cuda",
    "double",
    "dump_patches",
    "eval",
    "extra_repr",
    "float",
    "forward",
    "get_buffer",
    "get_extra_state",
    "get_parameter",
    "get_submodule",
    "half",
    "ipu",
    "load_state_dict",
    "modules",
    "mtia",
    "named_buffers",
    "named_children",
    "named_modules",
    "named_parameters",
    "parameters",
    "register_backward_hook",
    "register_buffer",
    "register_forward_hook",
    "register_forward_pre_hook",
    "register_full_backward_hook",
    "register_full_backward_pre_hook",
    "register_load_state_dict_post_hook",
    "register_load_state_dict_pre_hook",
    "register_module",
    "register_parameter",
    "register_state_dict_post_hook",
    "register_state_dict_pre_hook",
    "requires_grad_",
    "set_extra_state",
    "set_submodule",
    "share_memory",
    "state_dict",
    "to",
    "to_empty",
    "train",
    "training",
    "type",
    "xpu",
    "zero_grad",
)

_RESERVED_NAMES: frozenset[str] | None = None


def reserved_names() -> frozenset[str]:
    """The names a parameter or a buffer may not take — on **every** backend.

    Three sources, and the set is the union of all three (*W5.20*, amending
    ``parameters.md`` §10):

    * the public API of :class:`Parameterised` — ``parameters``, ``buffers``,
      ``context``, ``describe``, the ``register_*`` methods, and so on;
    * the public API of :class:`~ampere.core.transform.Model`, which every
      model-like object in the v2 stack inherits — the capability flags and
      ``evaluate``/``compile_for``/``call_batch``;
    * :data:`TORCH_MODULE_NAMES`, the names torch's lowering could not carry.

    The first two are *computed* from the classes rather than transcribed, so
    the set cannot drift away from the code it describes; the third is pinned,
    because core must not import torch, and is checked against the real
    ``torch.nn.Module`` by a test in the torch environment.

    What is deliberately **not** here is anything a *subclass* adds. Before
    W5.20 the check was ``hasattr(type(self), name)`` over the whole MRO, which
    made the legal parameter names depend on which backend's base class a model
    happened to inherit: a torch spectral model reserved ``grid``, a jax one did
    not reserve ``grid_tensor``, and an interferometric source model could not
    call its total flux density ``flux`` on one backend while it could on
    another. Nothing in ampere reads a parameter as an attribute — values
    arrive through :meth:`Parameterised.context`, never ``model.temperature`` —
    so the rule was guarding a convention, and a *core* contract's convention
    must not be spelled differently per backend. A backend may now add public
    attributes to its model classes freely without changing which parameter
    names are legal.
    """
    global _RESERVED_NAMES
    if _RESERVED_NAMES is None:
        # Local import: ``transform`` imports this module, so ``Model`` cannot
        # be named at module scope. By the time anything registers a parameter
        # the cycle is closed, and the result is cached for the process.
        from .transform import Model

        names = {name for name in dir(Parameterised) if not name.startswith("_")}
        names |= {name for name in dir(Model) if not name.startswith("_")}
        names |= set(TORCH_MODULE_NAMES)
        _RESERVED_NAMES = frozenset(names)
    return _RESERVED_NAMES


# ---------------------------------------------------------------------------
# Priors: neutral declaration and neutral description
# ---------------------------------------------------------------------------


@runtime_checkable
class Prior(Protocol):
    """Structural type of a frozen, one-dimensional prior distribution.

    A frozen ``scipy.stats`` distribution (``scipy.stats.norm(0, 1)``,
    ``scipy.stats.loguniform(1e-3, 1e3)``, ``scipy.stats.poisson(3.0)``) is the
    **canonical** declaration and the only form ampere can lower to
    ``torch.distributions`` / numpyro equivalents (W1.9's mapping table works
    from :class:`PriorSpec`, which is read off a frozen scipy distribution).

    Anything else that satisfies this protocol will *evaluate* correctly on the
    reference path but is opaque to lowering and to serialisation:
    :func:`describe_prior` raises for it, and so therefore does
    :meth:`ParameterSet.to_spec`. That is deliberate — an un-lowerable prior
    should fail at declaration/serialisation time with a message naming the
    parameter, not deep inside a backend.

    Notes
    -----
    ``logpdf`` is not part of the protocol because discrete distributions
    expose ``logpmf`` instead; use :func:`log_density`, which accepts either.
    """

    def ppf(self, q: Any) -> Any:
        """Percent-point function (inverse CDF)."""
        ...

    def support(self) -> tuple[Any, Any]:
        """``(lower, upper)`` bounds of the distribution's support."""
        ...


def log_density(prior: object, x: ArrayLike) -> np.ndarray:
    """Log density (continuous) or log mass (discrete) of *prior* at *x*.

    Exists so that callers never have to care whether a prior is continuous or
    discrete; ``scipy`` names those ``logpdf`` and ``logpmf`` respectively.
    """
    fn = getattr(prior, "logpdf", None) or getattr(prior, "logpmf", None)
    if fn is None:
        raise ParameterError(
            f"prior {prior!r} exposes neither 'logpdf' nor 'logpmf'; a prior must be able "
            f"to evaluate its own log density (a frozen scipy.stats distribution can)."
        )
    return np.asarray(fn(x), dtype=float)


def _numeric(value: object, what: str) -> float:
    """Coerce a prior argument to a plain float, or explain why it cannot be."""
    try:
        array = np.asarray(value)
        if array.ndim != 0:
            raise TypeError(what)
        return float(array)
    except (TypeError, ValueError) as exc:
        raise ParameterError(
            f"{what} must be a numeric scalar to be described neutrally and serialised, "
            f"got {value!r}. Array-valued distribution parameters are not part of the "
            f"v1.3 contract; use a Plate or a HierarchicalPrior instead."
        ) from exc


@dataclasses.dataclass(frozen=True)
class PriorSpec:
    """A neutral, serialisable description of a frozen scipy distribution.

    This is the handle W1.9's lowering table works from: a family name plus the
    numbers it was frozen with, in scipy's parametrisation. Translating scipy's
    ``loc``/``scale`` convention into torch's or numpyro's is W1.9's job; this
    contract's job is to make sure the information needed to do so survives
    declaration, merging and round-tripping.

    Parameters
    ----------
    family
        The ``scipy.stats`` distribution name, e.g. ``"norm"``, ``"uniform"``,
        ``"loguniform"``, ``"poisson"``.
    args, kwds
        Positional and keyword arguments the distribution was frozen with.
        :func:`describe_prior` always emits the canonical keyword-only form
        (``args`` empty); ``args`` remains accepted for hand-written specs.
    discrete
        Whether the family is discrete (``rv_discrete``).

    Examples
    --------
    >>> import scipy.stats
    >>> spec = describe_prior(scipy.stats.norm(loc=1.0, scale=2.0))
    >>> spec.family, dict(spec.kwds)
    ('norm', {'loc': 1.0, 'scale': 2.0})
    >>> prior_from_spec(spec).mean()
    np.float64(1.0)
    """

    family: str
    args: tuple[float, ...] = ()
    kwds: Mapping[str, float] = dataclasses.field(default_factory=lambda: _EMPTY_NUM_MAP)
    discrete: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.family, str) or not self.family:
            raise ParameterError(f"a prior family must be a non-empty string, got {self.family!r}")
        object.__setattr__(self, "args", tuple(self.args))
        object.__setattr__(self, "kwds", types.MappingProxyType(dict(self.kwds)))

    @classmethod
    def of(cls, family: str, *args: float, discrete: bool = False, **kwds: float) -> PriorSpec:
        """Construct a spec the way one would call the distribution itself.

        >>> PriorSpec.of("uniform", loc=100.0, scale=9900.0).family
        'uniform'
        """
        return cls(family=family, args=args, kwds=kwds, discrete=discrete)

    def to_dict(self) -> dict[str, Any]:
        """A JSON-compatible dictionary (the serialisation form)."""
        return {
            "family": self.family,
            "args": list(self.args),
            "kwds": dict(self.kwds),
            "discrete": self.discrete,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> PriorSpec:
        """Inverse of :meth:`to_dict`."""
        return cls(
            family=data["family"],
            args=tuple(data.get("args", ())),
            kwds=dict(data.get("kwds", {})),
            discrete=bool(data.get("discrete", False)),
        )


def _argument_names(dist: object) -> list[str]:
    """The ordered freezing-argument names of a scipy distribution family.

    Shape parameters first (``dist.shapes``, e.g. ``"a, b"`` for
    ``loguniform``), then ``loc``, then — for continuous families — ``scale``;
    the order scipy itself assigns positional arguments when freezing.
    """
    shapes = getattr(dist, "shapes", None)
    names = [] if not shapes else [part.strip() for part in shapes.split(",")]
    names.append("loc")
    if isinstance(dist, _stats.rv_continuous):
        names.append("scale")
    return names


def describe_prior(prior: object) -> PriorSpec:
    """Describe a frozen ``scipy.stats`` distribution as a :class:`PriorSpec`.

    The description is **canonical**: scipy accepts the same freezing either
    positionally or by keyword, so positional arguments are mapped onto their
    names here (via the family's shape names plus ``loc``/``scale``). Two
    declarations of one distribution therefore describe — and compare, tie
    and serialise — identically, and W1.9's lowering table has a single form
    to translate.

    Raises
    ------
    ParameterError
        If *prior* is not a frozen ``scipy.stats`` distribution, i.e. if it
        cannot be lowered onto a backend or written to a run's provenance
        record. The message says so explicitly rather than letting the failure
        surface later, somewhere less informative.
    """
    dist = getattr(prior, "dist", None)
    family = getattr(dist, "name", None)
    if not isinstance(family, str):
        raise ParameterError(
            f"prior {prior!r} is not a frozen scipy.stats distribution, so it cannot be "
            f"described neutrally (and therefore cannot be lowered to torch/numpyro or "
            f"recorded in a run's provenance). Declare priors as e.g. "
            f"scipy.stats.norm(0, 1); a custom prior object may still be evaluated on the "
            f"reference path, but it must not be serialised or lowered."
        )
    names = _argument_names(dist)
    args = tuple(getattr(prior, "args", ()))
    if len(args) > len(names):
        raise ParameterError(
            f"prior family {family!r} was frozen with {len(args)} positional argument(s) "
            f"but only takes {names}; cannot describe it neutrally."
        )
    kwds = {
        name: _numeric(value, f"argument {name!r} of prior family {family!r}")
        for name, value in zip(names, args, strict=False)
    }
    kwds |= {
        str(k): _numeric(v, f"keyword {k!r} of prior family {family!r}")
        for k, v in dict(getattr(prior, "kwds", {})).items()
    }
    return PriorSpec(family=family, kwds=kwds, discrete=isinstance(dist, _stats.rv_discrete))


def _distribution_factory(family: str) -> Any:
    factory = getattr(_stats, family, None)
    if not isinstance(factory, (_stats.rv_continuous, _stats.rv_discrete)):
        raise ParameterError(
            f"{family!r} is not a scipy.stats distribution; known prior families are the "
            f"distributions exported by scipy.stats."
        )
    return factory


def prior_from_spec(spec: PriorSpec) -> Prior:
    """Rebuild a frozen scipy distribution from a :class:`PriorSpec`.

    Together with :func:`describe_prior` this is the prior round trip that
    :meth:`ParameterSet.to_spec` / :meth:`ParameterSet.from_spec` are built on.
    """
    return _distribution_factory(spec.family)(*spec.args, **dict(spec.kwds))


def _priors_equal(left: object, right: object) -> bool:
    """Compare two priors by neutral description, falling back to identity."""
    if left is right:
        return True
    if isinstance(left, (HierarchicalPrior, Derived)) or isinstance(
        right, (HierarchicalPrior, Derived)
    ):
        return left == right
    if left is None or right is None:
        return False
    try:
        return describe_prior(left) == describe_prior(right)
    except ParameterError:
        return False


# ---------------------------------------------------------------------------
# Hierarchical priors
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class HierarchicalPrior:
    """A prior whose distribution parameters are themselves ampere parameters.

    This is what makes "each object has its own ``theta_i ~ Normal(mu, sigma)``"
    a *declaration* rather than a callback: the family is a neutral name (it
    goes through exactly the same W1.9 lowering table as any other prior) and
    the hyperparameters are recorded as **references by name**, which is what a
    numpyro/pyro model does anyway (``dist.Normal(mu, sigma)`` where ``mu`` and
    ``sigma`` are earlier sample sites).

    Parameters
    ----------
    family
        ``scipy.stats`` distribution name, as for :class:`PriorSpec`.
    hyperparameters
        Mapping from the distribution's keyword argument to the *name of the
        parameter* supplying it, e.g. ``{"loc": "mu", "scale": "sigma"}``.
        Names are resolved within the enclosing :class:`ParameterSet`; a
        :class:`Plate` rewrites references to its own hyperparameters into
        qualified names when it expands.
    args, kwds
        Any remaining, constant arguments of the family.

    Examples
    --------
    >>> hp = HierarchicalPrior("norm", {"loc": "mu", "scale": "sigma"})
    >>> hp.references
    ('mu', 'sigma')
    >>> float(hp.bind({"mu": 2.0, "sigma": 0.5}).mean())
    2.0
    """

    family: str
    hyperparameters: Mapping[str, str] = dataclasses.field(default_factory=lambda: _EMPTY_STR_MAP)
    args: tuple[float, ...] = ()
    kwds: Mapping[str, float] = dataclasses.field(default_factory=lambda: _EMPTY_NUM_MAP)

    def __post_init__(self) -> None:
        if not isinstance(self.family, str) or not self.family:
            raise ParameterError(f"a prior family must be a non-empty string, got {self.family!r}")
        hyper = dict(self.hyperparameters)
        if not hyper:
            raise ParameterError(
                f"HierarchicalPrior({self.family!r}) declares no hyperparameters; a prior with "
                f"no references to other parameters is an ordinary prior — declare it as a "
                f"frozen scipy.stats distribution instead."
            )
        for keyword, reference in hyper.items():
            if not isinstance(keyword, str) or not keyword.isidentifier():
                raise ParameterError(
                    f"hyperparameter key {keyword!r} must be a keyword argument name of "
                    f"scipy.stats.{self.family}"
                )
            _check_name(reference, "hyperparameter reference")
        overlap = set(hyper) & set(self.kwds)
        if overlap:
            raise ParameterError(
                f"HierarchicalPrior({self.family!r}) supplies {sorted(overlap)} both as a "
                f"constant and as a hyperparameter reference; pick one."
            )
        object.__setattr__(self, "hyperparameters", types.MappingProxyType(hyper))
        object.__setattr__(self, "args", tuple(self.args))
        object.__setattr__(self, "kwds", types.MappingProxyType(dict(self.kwds)))

    @property
    def references(self) -> tuple[str, ...]:
        """Names of the parameters this prior depends on, in declaration order."""
        return tuple(self.hyperparameters.values())

    def bind(self, values: Mapping[str, Value]) -> Prior:
        """Freeze the distribution using hyperparameter values from *values*."""
        try:
            resolved = {kw: values[ref] for kw, ref in self.hyperparameters.items()}
        except KeyError as exc:
            raise ParameterError(
                f"hierarchical prior {self.family!r} references parameter {exc.args[0]!r}, "
                f"which is not available; known names are {sorted(values)}."
            ) from exc
        return _distribution_factory(self.family)(*self.args, **dict(self.kwds), **resolved)

    def rename_references(self, rename: Mapping[str, str]) -> HierarchicalPrior:
        """Return a copy with references remapped (used by plate expansion and merging)."""
        return dataclasses.replace(
            self,
            hyperparameters={kw: rename.get(ref, ref) for kw, ref in self.hyperparameters.items()},
        )

    def to_dict(self) -> dict[str, Any]:
        """A JSON-compatible dictionary (the serialisation form)."""
        return {
            "family": self.family,
            "hyperparameters": dict(self.hyperparameters),
            "args": list(self.args),
            "kwds": dict(self.kwds),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> HierarchicalPrior:
        """Inverse of :meth:`to_dict`."""
        return cls(
            family=data["family"],
            hyperparameters=dict(data["hyperparameters"]),
            args=tuple(data.get("args", ())),
            kwds=dict(data.get("kwds", {})),
        )


# ---------------------------------------------------------------------------
# Derived parameters (W7.0)
# ---------------------------------------------------------------------------

#: The functions a :class:`Derived` expression may call, and the
#: :class:`~ampere.core.kernels.ArrayOps` method each evaluates through
#: (``abs`` is ``ArrayOps.absolute``). The five names are reserved: a symbol
#: may not be spelt like one.
DERIVED_FUNCTIONS: Mapping[str, str] = types.MappingProxyType(
    {"sqrt": "sqrt", "exp": "exp", "log": "log", "log1p": "log1p", "abs": "absolute"}
)

_DERIVED_BINARY: Mapping[type, Any] = types.MappingProxyType(
    {
        ast.Add: operator.add,
        ast.Sub: operator.sub,
        ast.Mult: operator.mul,
        ast.Div: operator.truediv,
        ast.Pow: operator.pow,
    }
)


def _derived_refusal(expression: str, what: str) -> ParameterError:
    return ParameterError(
        f"Derived({expression!r}): {what} is not part of the derived-expression grammar. "
        f"An expression may use numeric literals, symbols, + - * / **, unary minus, "
        f"parentheses and calls to {', '.join(DERIVED_FUNCTIONS)} — nothing else "
        f"(parameters.md §9, 'Derived'). A quantity the grammar cannot state is formed by "
        f"the consumer that needs it."
    )


def _check_derived_tree(expression: object) -> tuple[ast.expr, tuple[str, ...]]:
    """Parse *expression* and check it against the closed grammar.

    Returns the checked tree and its symbols in first-appearance order.
    """
    if not isinstance(expression, str) or not expression.strip():
        raise ParameterError(f"a Derived expression must be a non-empty string, got {expression!r}")
    try:
        tree = ast.parse(expression.strip(), mode="eval")
    except SyntaxError as exc:
        raise ParameterError(
            f"Derived({expression!r}) is not a valid expression: {exc.msg}"
        ) from None
    symbols: list[str] = []

    def visit(node: ast.AST) -> None:
        if isinstance(node, ast.Name):
            if node.id in DERIVED_FUNCTIONS:
                raise ParameterError(
                    f"Derived({expression!r}) uses {node.id!r} as a symbol, but {node.id!r} is "
                    f"one of the reserved function names ({', '.join(DERIVED_FUNCTIONS)}); bind "
                    f"the parameter under another symbol through the symbols mapping."
                )
            if node.id not in symbols:
                symbols.append(node.id)
            return
        if isinstance(node, ast.Constant):
            value = node.value
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise _derived_refusal(expression, f"the constant {value!r}")
            return
        if isinstance(node, ast.BinOp):
            if type(node.op) not in _DERIVED_BINARY:
                raise _derived_refusal(expression, f"the operator {type(node.op).__name__}")
            visit(node.left)
            visit(node.right)
            return
        if isinstance(node, ast.UnaryOp):
            if not isinstance(node.op, ast.USub):
                raise _derived_refusal(expression, f"the unary operator {type(node.op).__name__}")
            visit(node.operand)
            return
        if isinstance(node, ast.Call):
            function = node.func
            if not isinstance(function, ast.Name) or function.id not in DERIVED_FUNCTIONS:
                raise _derived_refusal(expression, f"a call to {ast.unparse(function)!r}")
            if node.keywords or len(node.args) != 1:
                raise _derived_refusal(
                    expression, f"a call to {function.id!r} with other than one positional argument"
                )
            visit(node.args[0])
            return
        raise _derived_refusal(expression, f"{type(node).__name__} ({ast.unparse(node)!r})")

    visit(tree.body)
    return tree.body, tuple(symbols)


def _evaluate_derived(node: ast.expr, ops: Any, bound: Mapping[str, Any]) -> Any:
    """One walk of a checked tree over the namespace *ops*."""
    if isinstance(node, ast.Name):
        return bound[node.id]
    if isinstance(node, ast.Constant):
        return float(cast("float", node.value))  # the check let only real numbers through
    if isinstance(node, ast.BinOp):
        return _DERIVED_BINARY[type(node.op)](
            _evaluate_derived(node.left, ops, bound), _evaluate_derived(node.right, ops, bound)
        )
    if isinstance(node, ast.UnaryOp):
        return -_evaluate_derived(node.operand, ops, bound)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        method = getattr(ops, DERIVED_FUNCTIONS[node.func.id])
        return method(_evaluate_derived(node.args[0], ops, bound))
    raise AssertionError(f"unchecked node {ast.dump(node)}")  # pragma: no cover


@dataclasses.dataclass(frozen=True)
class Derived:
    """A parameter that is a deterministic function of others (**W7.0**).

    Put in a :class:`Parameter`'s prior slot, it makes the parameter
    **derived** — the fourth state beside free, fixed and deferred: no sampler
    dimension, no prior term, its value computed from its inputs wherever
    named values are formed (``parameters.md`` §9, "``Derived``"). The
    expression is a closed grammar over **symbols** — numeric literals,
    ``+ - * / **``, unary minus, parentheses, and calls to ``sqrt``, ``exp``,
    ``log``, ``log1p`` and ``abs`` — parsed once and stored as its normalised
    source, so it hashes stably (``"a+b"`` and ``"a + b"`` are one
    expression) and serialises into provenance. A callable is deliberately
    not accepted: it could be neither hashed, nor serialised, nor shown, nor
    trusted to lower on every backend.

    Parameters
    ----------
    expression
        The expression, over symbols.
    symbols
        Mapping from each symbol the expression uses to the *name of the
        parameter* supplying it — the shape of
        :attr:`HierarchicalPrior.hyperparameters` exactly. Defaults to the
        identity: each symbol names the parameter of the same bare name. A
        merge renames the mapping's values, never the expression, which is
        what lets a symbol be bound to a dotted merged name.

    Examples
    --------
    >>> theta = Derived("mu+sigma*z")
    >>> theta.expression, theta.references
    ('mu + sigma * z', ('mu', 'sigma', 'z'))
    >>> from ampere.core.kernels import NUMPY_OPS
    >>> float(theta.evaluate(NUMPY_OPS, {"mu": 1.0, "sigma": 2.0, "z": 0.5}))
    2.0
    >>> Derived("sqrt(c**2 * s**2 / (c**2 + s**2))", {"c": "slab", "s": "gp.scale"}).references
    ('slab', 'gp.scale')
    """

    expression: str
    symbols: Mapping[str, str] | None = None

    def __post_init__(self) -> None:
        tree, used = _check_derived_tree(self.expression)
        if self.symbols is None:
            mapping = {symbol: symbol for symbol in used}
        else:
            given = dict(self.symbols)
            for symbol, reference in given.items():
                if not isinstance(symbol, str) or not symbol.isidentifier():
                    raise ParameterError(
                        f"Derived({self.expression!r}): symbol {symbol!r} must be an "
                        f"identifier, because it is spelt in the expression."
                    )
                if symbol in DERIVED_FUNCTIONS:
                    raise ParameterError(
                        f"Derived({self.expression!r}): symbol {symbol!r} is one of the "
                        f"reserved function names ({', '.join(DERIVED_FUNCTIONS)})."
                    )
                _check_name(reference, "derived-expression reference")
            absent = [symbol for symbol in used if symbol not in given]
            if absent:
                raise ParameterError(
                    f"Derived({self.expression!r}) uses symbol(s) {absent} that its symbols "
                    f"mapping {given} does not bind; bind every symbol, or omit the mapping to "
                    f"bind each symbol to the parameter of the same name."
                )
            unused = [symbol for symbol in given if symbol not in used]
            if unused:
                raise ParameterError(
                    f"Derived({self.expression!r}): the symbols mapping binds {unused}, which "
                    f"the expression does not use; an unused binding would record a "
                    f"dependency the value does not have."
                )
            mapping = {symbol: given[symbol] for symbol in used}
        object.__setattr__(self, "expression", ast.unparse(tree))
        object.__setattr__(self, "symbols", types.MappingProxyType(mapping))
        object.__setattr__(self, "_tree", tree)

    @property
    def bindings(self) -> Mapping[str, str]:
        """The symbols mapping, always populated after construction."""
        return self.symbols if self.symbols is not None else _EMPTY_STR_MAP

    @property
    def references(self) -> tuple[str, ...]:
        """Names of the parameters this value is computed from, in first-appearance order."""
        return tuple(dict.fromkeys(self.bindings.values()))

    def evaluate(self, ops: Any, resolved: Mapping[str, Value]) -> Any:
        """The value, from *resolved* (name to value), in the namespace *ops*.

        *ops* is an :class:`~ampere.core.kernels.ArrayOps`-shaped namespace;
        the arithmetic is the arrays' own, so the one expression runs in
        numpy, torch and jax alike.
        """
        try:
            bound = {symbol: resolved[name] for symbol, name in self.bindings.items()}
        except KeyError as exc:
            raise ParameterError(
                f"Derived({self.expression!r}) is computed from parameter {exc.args[0]!r}, "
                f"which is not available; known names are {sorted(resolved)}."
            ) from None
        tree: ast.expr = object.__getattribute__(self, "_tree")
        return _evaluate_derived(tree, ops, bound)

    def rename_references(self, rename: Mapping[str, str]) -> Derived:
        """A copy with the symbols' bindings remapped; the expression is untouched."""
        return Derived(
            self.expression,
            {symbol: rename.get(name, name) for symbol, name in self.bindings.items()},
        )

    def to_dict(self) -> dict[str, Any]:
        """A JSON-compatible dictionary (the serialisation form)."""
        return {"expression": self.expression, "symbols": dict(self.bindings)}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> Derived:
        """Inverse of :meth:`to_dict`."""
        return cls(data["expression"], dict(data["symbols"]))


AnyPrior = Any


# ---------------------------------------------------------------------------
# Bijections to and from unconstrained space
# ---------------------------------------------------------------------------


@runtime_checkable
class Bijection(Protocol):
    """A smooth, invertible map between constrained and unconstrained space.

    Gradient-based samplers (NUTS/HMC) and gradient-based optimisers need the
    parameter vector to live in :math:`\\mathbb{R}^n`. A :class:`Bijection`
    says how a constrained parameter gets there and back.

    The method names are deliberately *not* ``forward``/``inverse``. Both torch
    and numpyro use ``forward`` for unconstrained-to-constrained while a reader
    coming from the statistics literature usually expects the opposite, and a
    reversed log-determinant is a silent, hard-to-find bug. ``constrain`` and
    ``unconstrain`` cannot be read backwards.

    Notes
    -----
    :meth:`log_abs_det_jacobian` is evaluated at the **unconstrained** point,
    matching ``constrain``'s argument; this is the term added to the log density
    when changing variables, i.e.

    .. math:: \\log p(y) = \\log p(x = c(y)) + \\log|\\mathrm{d}c/\\mathrm{d}y|.
    """

    def constrain(self, y: ArrayLike) -> np.ndarray:
        """Map an unconstrained value into the parameter's support."""
        ...

    def unconstrain(self, x: ArrayLike) -> np.ndarray:
        """Map a value in the parameter's support to unconstrained space."""
        ...

    def log_abs_det_jacobian(self, y: ArrayLike) -> np.ndarray:
        """Log absolute determinant of ``d constrain / d y``, evaluated at *y*."""
        ...


@dataclasses.dataclass(frozen=True)
class Identity:
    """The trivial bijection, for parameters already supported on the real line."""

    def constrain(self, y: ArrayLike) -> np.ndarray:
        return np.asarray(y, dtype=float)

    def unconstrain(self, x: ArrayLike) -> np.ndarray:
        return np.asarray(x, dtype=float)

    def log_abs_det_jacobian(self, y: ArrayLike) -> np.ndarray:
        return np.zeros_like(np.asarray(y, dtype=float))


@dataclasses.dataclass(frozen=True)
class Log:
    """Bijection for a half-line support :math:`[l, \\infty)`: ``x = l + exp(y)``.

    Examples
    --------
    >>> b = Log()
    >>> float(b.unconstrain(np.e))
    1.0
    >>> float(b.log_abs_det_jacobian(1.0))
    1.0
    """

    lower: float = 0.0

    def constrain(self, y: ArrayLike) -> np.ndarray:
        return self.lower + np.exp(np.asarray(y, dtype=float))

    def unconstrain(self, x: ArrayLike) -> np.ndarray:
        return np.log(np.asarray(x, dtype=float) - self.lower)

    def log_abs_det_jacobian(self, y: ArrayLike) -> np.ndarray:
        return np.asarray(y, dtype=float)


@dataclasses.dataclass(frozen=True)
class Logit:
    """Bijection for a bounded support :math:`[l, h]` via the logistic map.

    Examples
    --------
    >>> b = Logit(100.0, 10000.0)
    >>> float(b.constrain(0.0))
    5050.0
    >>> float(b.unconstrain(b.constrain(1.25)))
    1.25
    """

    lower: float
    upper: float

    def __post_init__(self) -> None:
        if not self.upper > self.lower:
            raise ParameterError(
                f"Logit bounds must satisfy upper > lower, got {self.lower} and {self.upper}"
            )

    def constrain(self, y: ArrayLike) -> np.ndarray:
        yy = np.asarray(y, dtype=float)
        return self.lower + (self.upper - self.lower) / (1.0 + np.exp(-yy))

    def unconstrain(self, x: ArrayLike) -> np.ndarray:
        xx = np.asarray(x, dtype=float)
        return np.log(xx - self.lower) - np.log(self.upper - xx)

    def log_abs_det_jacobian(self, y: ArrayLike) -> np.ndarray:
        yy = np.asarray(y, dtype=float)
        width = math.log(self.upper - self.lower)
        return width - np.logaddexp(0.0, -yy) - np.logaddexp(0.0, yy)


def _bijection_for_support(lower: float, upper: float, what: str) -> Bijection:
    finite_lower, finite_upper = math.isfinite(lower), math.isfinite(upper)
    if not finite_lower and not finite_upper:
        return Identity()
    if finite_lower and not finite_upper:
        return Log(lower=lower)
    if finite_lower and finite_upper:
        return Logit(lower=lower, upper=upper)
    raise ParameterError(
        f"cannot infer an unconstraining bijection for {what}: its support "
        f"({lower}, {upper}) is bounded above but not below, which ampere v1.3 has no "
        f"built-in bijection for. Declare one explicitly via Parameter(bijection=...); "
        f"any object satisfying the Bijection protocol will do."
    )


def default_bijection_for(prior: AnyPrior, what: str = "this prior") -> Bijection:
    """Infer the unconstraining bijection implied by a prior's support.

    Real-line support gives :class:`Identity`, a half-line gives :class:`Log`,
    a bounded interval gives :class:`Logit` — the same rule numpyro's
    ``biject_to`` applies, stated here so the reference path and the eventual
    torch/jax paths agree by construction rather than by coincidence.

    For a :class:`HierarchicalPrior` the support may depend on values that are
    not known until sampling time. Inference is therefore attempted only when
    it is provably safe: the bound-determining ``loc``/``scale`` hyperparameters
    must be constants (W5.30 (b) extends this to families with shape arguments,
    such as ``gamma``, ``beta`` and ``lognorm``, provided at least one shape
    argument is a constant and the support does not move with it — see
    :func:`_hierarchical_shape_support_is_fixed`); otherwise this raises and
    asks for an explicit declaration, rather than guessing.

    Examples
    --------
    >>> import scipy.stats
    >>> default_bijection_for(scipy.stats.norm(0, 1))
    Identity()
    >>> default_bijection_for(scipy.stats.uniform(loc=100.0, scale=9900.0))
    Logit(lower=100.0, upper=10000.0)
    >>> default_bijection_for(scipy.stats.halfnorm(0.0, 1.0))
    Log(lower=0.0)
    """
    if isinstance(prior, HierarchicalPrior):
        return _default_bijection_for_hierarchical(prior, what)
    dist = getattr(prior, "dist", None)
    if isinstance(dist, _stats.rv_discrete):
        raise _discrete_refusal(getattr(dist, "name", "this family"), what)
    support = getattr(prior, "support", None)
    if support is None:
        raise ParameterError(
            f"cannot infer an unconstraining bijection for {what}: the prior does not expose "
            f"support(). Declare one explicitly via Parameter(bijection=...)."
        )
    lower, upper = support()
    return _bijection_for_support(float(lower), float(upper), what)


def _discrete_refusal(family: str, what: str) -> CapabilityError:
    """The typed capability refusal for a discrete family (ruled 2026-09-03).

    Lives here and **only** here: declaration, prior sampling,
    constrained-space ``log_prob``, ``prior_transform`` (scipy's discrete
    families implement ``ppf``) and lowering-as-distribution are untouched,
    so the non-gradient routes stay reachable.
    """
    return CapabilityError(
        f"no unconstraining bijection exists for {what}: prior family {family!r} is discrete, "
        f"and any continuous bijection to unconstrained space would be wrong for it — this is "
        f"a missing capability of the gradient path, not a malformed declaration. The "
        f"declaration itself, prior sampling, constrained-space log-probabilities, "
        f"prior_transform (nested sampling) and lowering as a distribution all work; engines "
        f"that need unconstrained space (HMC/NUTS, VI) cannot address a discrete parameter. "
        f"Query describe_prior(prior).discrete to branch on this rather than catching it."
    )


def _hierarchical_shape_support_is_fixed(
    dist: Any,
    shape_names: Sequence[str],
    referenced: set[str],
    constants: Mapping[str, float],
) -> bool:
    """Whether *dist*'s support is unaffected by its shape arguments here.

    Two checks, both required. First, at least one shape argument must be a
    plain constant rather than a hyperparameter reference: a family every one
    of whose shape arguments is drawn from a hyperprior has no concrete
    instance of the family to check the support of, so it is refused outright
    rather than reasoned about symbolically. Second, whichever shape
    arguments *are* constants must not move the support: this holds
    automatically for a family that does not override
    ``scipy.stats.rv_continuous._get_support`` — the base implementation
    ignores its arguments entirely and always returns ``(self.a, self.b)``,
    which is why ``gamma``, ``beta`` and ``lognorm`` (none of which override
    it) are safe regardless of their shape values — and otherwise only if
    evaluating the override at the declared constant shape values reproduces
    those same generic bounds; ``truncnorm`` overrides ``_get_support``
    precisely because its bounds *are* its shape arguments, so this never
    holds for it.
    """
    constant_shapes = [name for name in shape_names if name not in referenced]
    if shape_names and not constant_shapes:
        return False
    if type(dist)._get_support is _stats.rv_continuous._get_support:
        return True
    try:
        shape_values = tuple(constants[name] for name in shape_names)
    except KeyError:
        return False
    try:
        support = dist._get_support(*shape_values)
    except Exception:
        return False
    return support == (dist.a, dist.b)


def _default_bijection_for_hierarchical(prior: HierarchicalPrior, what: str) -> Bijection:
    dist = _distribution_factory(prior.family)
    if isinstance(dist, _stats.rv_discrete):
        raise _discrete_refusal(prior.family, what)
    referenced = set(prior.hyperparameters)
    shape_names = [name.strip() for name in (dist.shapes or "").split(",") if name.strip()]
    constants = dict(prior.kwds)
    slots = (*shape_names, "loc", "scale")
    for index, keyword in enumerate(slots):
        if index < len(prior.args):
            constants[keyword] = prior.args[index]
    if getattr(dist, "numargs", 0) and not _hierarchical_shape_support_is_fixed(
        dist, shape_names, referenced, constants
    ):
        raise ParameterError(
            f"cannot infer an unconstraining bijection for {what}: the hierarchical family "
            f"{prior.family!r} takes shape arguments, so its support is not determined by "
            f"loc/scale alone. Declare one explicitly via Parameter(bijection=...)."
        )
    standard_lower, standard_upper = float(dist.a), float(dist.b)
    if not math.isfinite(standard_lower) and not math.isfinite(standard_upper):
        # loc/scale cannot make an unbounded support bounded; safe regardless of values.
        return Identity()
    loc = constants.get("loc", 0.0)
    scale = constants.get("scale", 1.0)
    if "loc" in referenced or ("scale" in referenced and standard_upper != standard_lower):
        needed = sorted(referenced & {"loc", "scale"})
        if standard_lower == 0.0 and not math.isfinite(standard_upper) and "loc" not in referenced:
            # A lower bound at loc is unaffected by scale > 0.
            return Log(lower=float(loc))
        raise ParameterError(
            f"cannot infer an unconstraining bijection for {what}: family {prior.family!r} has "
            f"a bounded support whose position depends on hyperparameter(s) {needed}, so the "
            f"bijection would change from draw to draw. Declare one explicitly via "
            f"Parameter(bijection=...)."
        )
    return _bijection_for_support(loc + scale * standard_lower, loc + scale * standard_upper, what)


# ---------------------------------------------------------------------------
# Units and values
# ---------------------------------------------------------------------------


def _check_unit(unit: object) -> u.UnitBase | None:
    if unit is None:
        return None
    if not isinstance(unit, u.UnitBase):
        raise ParameterError(
            f"unit must be an astropy unit (e.g. astropy.units.micron) or None, got {unit!r}. "
            f"Strings are not accepted: use astropy.units.Unit('micron') at the call site so "
            f"that a typo fails there rather than inside ampere."
        )
    return unit


def _readonly(array: np.ndarray) -> np.ndarray:
    array.setflags(write=False)
    return array


def _normalise_shape(shape: object) -> tuple[int, ...]:
    if isinstance(shape, (int, np.integer)):
        dims = (int(shape),)
    elif isinstance(shape, Iterable):
        try:
            dims = tuple(int(d) for d in shape)
        except (TypeError, ValueError) as exc:
            raise ParameterError(f"shape must be an int or a tuple of ints, got {shape!r}") from exc
    else:
        raise ParameterError(f"shape must be an int or a tuple of ints, got {shape!r}")
    if any(d < 1 for d in dims):
        raise ParameterError(f"every shape dimension must be >= 1, got {dims!r}")
    return dims


# ---------------------------------------------------------------------------
# Parameter
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True, eq=False)
class Parameter:
    """One named quantity a model, instrument, noise model or dataset owns.

    A ``Parameter`` is in exactly one of four states:

    ``free``
        Has a ``prior``, is not ``fixed``. Occupies :attr:`size` dimensions of
        the sampler's flat vector and contributes to ``lnprior``.
    ``fixed``
        Has a ``value`` and no ``prior``. Occupies no sampler dimension and
        contributes nothing to ``lnprior``, but is still handed to the model on
        every evaluation. **Not** the same thing as a delta-function prior.
    ``deferred``
        Has ``shared_as`` set and no prior of its own: the prior is contributed
        by another site in the same tie group, and the parameter becomes usable
        once :meth:`ParameterSet.merge` has resolved the group. A set holding
        one is :attr:`~ParameterSet.is_resolved` ``False`` and refuses to
        evaluate priors.
    ``derived``
        Has a :class:`Derived` in the prior slot (**W7.0**): its value is a
        deterministic function of other parameters of the same set. Occupies
        no sampler dimension and contributes nothing to ``lnprior`` (its
        inputs carry the density), and is computed wherever named values are
        formed — :meth:`ParameterSet.complete`, :meth:`ParameterSet.unpack`,
        and mid-walk in :meth:`ParameterSet.prior_transform` and
        :meth:`ParameterSet.sample` — so a model receives it like any other
        value and a :class:`HierarchicalPrior` may reference it. It takes no
        ``value``, ``fixed``, ``shared_as`` or ``bijection``: fix, tie,
        initialise or transform its inputs instead.

    Parameters
    ----------
    name
        A Python identifier. Parameter values reach models as keyword
        arguments, so a name that is not an identifier is rejected at
        declaration.
    prior
        A frozen ``scipy.stats`` distribution (canonical; see :class:`Prior`),
        or a :class:`HierarchicalPrior`, or a :class:`Derived` for a derived
        parameter, or ``None`` for a fixed or deferred parameter.
    value
        Initial value for a free parameter, or *the* value for a fixed one. May
        be given as a :class:`~astropy.units.Quantity`, which is converted to
        the declared unit once, here, and stored as a plain float or array.
    fixed
        Whether the parameter is held at ``value`` for this fit.
    shape
        ``()`` for a scalar (the default); ``(n,)`` or richer for an
        array-valued parameter such as a per-channel calibration offset. The
        prior applies **independently and identically to each element**; a
        genuinely multivariate prior is out of scope for v1.3.
    unit
        An ``astropy.units`` unit, or ``None`` for a dimensionless quantity.
        The prior is declared in this unit, numerically.
    bijection
        Map to unconstrained space. ``None`` means "infer from the prior's
        support" (see :func:`default_bijection_for`).
    shared_as
        Tie label. Two parameters — in the same set or in different ones —
        carrying the same label are one free parameter with two binding sites
        after :meth:`ParameterSet.merge`.
    plate
        Name of the :class:`Plate` this parameter belongs to, if any. Set by
        :meth:`Plate.expand`; not normally declared by hand.
    description
        Free text for documentation and for results provenance.

    Examples
    --------
    >>> import scipy.stats, astropy.units as u
    >>> t = Parameter("temperature", scipy.stats.uniform(100.0, 9900.0), unit=u.K)
    >>> t.is_free, t.size, t.unit
    (True, 1, Unit("K"))
    >>> fixed = t.fix(2500.0 * u.K)
    >>> fixed.is_fixed, fixed.value, fixed.prior is None
    (True, 2500.0, True)
    """

    name: str
    prior: AnyPrior = None
    _: dataclasses.KW_ONLY
    value: Value = None
    fixed: bool = False
    shape: tuple[int, ...] = ()
    unit: u.UnitBase | None = None
    bijection: Bijection | None = None
    shared_as: str | None = None
    plate: str | None = None
    description: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", _check_name(self.name))
        object.__setattr__(self, "unit", _check_unit(self.unit))
        object.__setattr__(self, "shape", _normalise_shape(self.shape))
        if self.shared_as is not None:
            object.__setattr__(self, "shared_as", _check_local_name(self.shared_as, "tie label"))
        if self.plate is not None:
            object.__setattr__(self, "plate", _check_local_name(self.plate, "plate"))
        object.__setattr__(self, "fixed", bool(self.fixed))
        self._normalise_value()
        self._validate_state()
        if self.bijection is not None and not isinstance(self.bijection, Bijection):
            raise ParameterError(
                f"parameter {self.name!r}: bijection {self.bijection!r} does not satisfy the "
                f"Bijection protocol (constrain/unconstrain/log_abs_det_jacobian)."
            )

    def _normalise_value(self) -> None:
        if self.value is None:
            return
        raw = self.to_value(self.value)
        array = np.asarray(raw, dtype=float)
        if not self.shape and array.ndim:
            object.__setattr__(self, "shape", _normalise_shape(array.shape))
        if self.shape:
            try:
                array = np.broadcast_to(array, self.shape).astype(float, copy=True)
            except ValueError as exc:
                raise ParameterError(
                    f"parameter {self.name!r}: value of shape {array.shape} is not "
                    f"broadcastable to the declared shape {self.shape}"
                ) from exc
            object.__setattr__(self, "value", _readonly(array))
        else:
            object.__setattr__(self, "value", float(array))

    def _validate_state(self) -> None:
        if isinstance(self.prior, Derived):
            refused = [
                keyword
                for keyword, given in (
                    ("fixed=True", self.fixed),
                    ("value", self.value is not None),
                    ("shared_as", self.shared_as is not None),
                    ("bijection", self.bijection is not None),
                )
                if given
            ]
            if refused:
                raise ParameterError(
                    f"parameter {self.name!r} is derived ({self.prior.expression!r}) and is also "
                    f"given {', '.join(refused)}. A derived parameter has no draw to fix, tie, "
                    f"initialise or transform: fix, tie, initialise or transform its inputs "
                    f"instead."
                )
            return
        if self.fixed:
            if self.prior is not None:
                raise ParameterError(
                    f"parameter {self.name!r} is declared fixed *and* given a prior. A fixed "
                    f"parameter has a value and no prior; if you meant a parameter that varies, "
                    f"drop fixed=True. A delta-function prior is not the same thing and is not "
                    f"supported (see docs/design/contracts/parameters.md)."
                )
            if self.value is None:
                raise ParameterError(
                    f"parameter {self.name!r} is declared fixed but has no value; a fixed "
                    f"parameter is defined by its value."
                )
        elif self.prior is None and self.shared_as is None:
            raise ParameterError(
                f"parameter {self.name!r} has neither a prior nor fixed=True nor a shared_as "
                f"tie label, so nothing determines it. Give it a prior, fix it at a value, or "
                f"tie it to a parameter that has one."
            )

    # -- state -------------------------------------------------------------

    @property
    def is_fixed(self) -> bool:
        """Whether this parameter is held at :attr:`value`."""
        return self.fixed

    @property
    def is_free(self) -> bool:
        """Whether this parameter varies *and* knows its own prior."""
        return not self.fixed and self.prior is not None and not isinstance(self.prior, Derived)

    @property
    def is_deferred(self) -> bool:
        """Whether this parameter is waiting for a tie group to supply its prior."""
        return not self.fixed and self.prior is None

    @property
    def is_derived(self) -> bool:
        """Whether this parameter is a deterministic function of others (:class:`Derived`)."""
        return isinstance(self.prior, Derived)

    @property
    def is_hierarchical(self) -> bool:
        """Whether this parameter's prior references other parameters."""
        return isinstance(self.prior, HierarchicalPrior)

    @property
    def size(self) -> int:
        """Number of scalar entries this parameter occupies in a flat vector."""
        return math.prod(self.shape) if self.shape else 1

    @property
    def references(self) -> tuple[str, ...]:
        """Parameter names this one depends on: a hierarchical prior's, or a derived value's."""
        if isinstance(self.prior, (HierarchicalPrior, Derived)):
            return self.prior.references
        return ()

    # -- units -------------------------------------------------------------

    def to_value(self, value: Value) -> Value:
        """Strip units from *value*, converting to the declared unit.

        This is the "convert once, at composition time" step; nothing
        downstream ever sees a :class:`~astropy.units.Quantity`.
        """
        if isinstance(value, u.Quantity):
            target = self.unit if self.unit is not None else u.dimensionless_unscaled
            try:
                return value.to_value(target)
            except u.UnitConversionError as exc:
                raise ParameterError(
                    f"parameter {self.name!r}: cannot convert {value!r} to the declared unit "
                    f"{target}"
                ) from exc
        return value

    def quantity(self, value: Value = None) -> u.Quantity:
        """Re-attach the declared unit to *value* (default: :attr:`value`)."""
        raw = self.value if value is None else value
        if raw is None:
            raise ParameterError(f"parameter {self.name!r} has no value to attach a unit to")
        return u.Quantity(raw, self.unit if self.unit is not None else u.dimensionless_unscaled)

    # -- derived declarations ---------------------------------------------

    def unconstraining_bijection(self) -> Bijection:
        """The declared bijection, or the one implied by the prior's support."""
        if self.bijection is not None:
            return self.bijection
        if isinstance(self.prior, Derived):
            raise ParameterError(
                f"parameter {self.name!r} is derived and has no unconstraining bijection: it "
                f"occupies no free dimension."
            )
        if self.prior is None:
            return Identity()
        return default_bijection_for(self.prior, f"parameter {self.name!r}")

    def fix(self, value: Value = None) -> Parameter:
        """Return a fixed copy of this parameter (configuration, not code, changes)."""
        if self.is_derived:
            raise ParameterError(
                f"parameter {self.name!r} is derived and cannot be fixed: it has no draw of its "
                f"own. Fix its inputs instead."
            )
        target = self.value if value is None else value
        if target is None:
            raise ParameterError(
                f"parameter {self.name!r} cannot be fixed without a value: it has no declared "
                f"value to fall back on."
            )
        return dataclasses.replace(self, prior=None, value=target, fixed=True)

    def release(self, prior: AnyPrior, *, bijection: Bijection | None = None) -> Parameter:
        """Return a free copy of this parameter with *prior* (the inverse of :meth:`fix`)."""
        if self.is_derived:
            raise ParameterError(
                f"parameter {self.name!r} is derived and cannot be released: it is not fixed. "
                f"To sample it instead, declare it as a free parameter with a prior."
            )
        return dataclasses.replace(
            self,
            prior=prior,
            fixed=False,
            bijection=self.bijection if bijection is None else bijection,
        )

    def rename(self, name: str) -> Parameter:
        """Return a copy under a new (possibly qualified) name."""
        return dataclasses.replace(self, name=name)

    # -- equality ----------------------------------------------------------

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Parameter):
            return NotImplemented
        if not _values_equal(self.value, other.value):
            return False
        if (self.prior is None) != (other.prior is None):
            return False
        if self.prior is not None and not _priors_equal(self.prior, other.prior):
            return False
        return bool(
            self.name == other.name
            and self.fixed == other.fixed
            and self.shape == other.shape
            and self.unit == other.unit
            and self.bijection == other.bijection
            and self.shared_as == other.shared_as
            and self.plate == other.plate
            and self.description == other.description
        )

    def __hash__(self) -> int:
        # Consistent with __eq__ (equal parameters agree on all of these), while
        # staying hashable in the presence of an ndarray value.
        return hash((self.name, self.fixed, self.shape, str(self.unit), self.shared_as, self.plate))

    def __repr__(self) -> str:
        bits = [repr(self.name)]
        if self.is_fixed:
            bits.append(f"fixed={self.value!r}")
        elif isinstance(self.prior, Derived):
            bits.append(f"derived={self.prior.expression!r}")
        elif self.is_deferred:
            bits.append(f"deferred, shared_as={self.shared_as!r}")
        else:
            bits.append(f"prior={_prior_repr(self.prior)}")
            if self.shared_as is not None:
                bits.append(f"shared_as={self.shared_as!r}")
        if self.shape:
            bits.append(f"shape={self.shape}")
        if self.unit is not None:
            bits.append(f"unit={self.unit}")
        if self.plate is not None:
            bits.append(f"plate={self.plate!r}")
        return f"Parameter({', '.join(bits)})"


def _prior_repr(prior: AnyPrior) -> str:
    if isinstance(prior, Derived):
        return f"derived({prior.expression})"
    if isinstance(prior, HierarchicalPrior):
        return f"{prior.family}({', '.join(prior.hyperparameters.values())})"
    try:
        spec = describe_prior(prior)
    except ParameterError:
        return repr(prior)
    inner = ", ".join(
        [*(repr(a) for a in spec.args), *(f"{k}={v!r}" for k, v in spec.kwds.items())]
    )
    return f"{spec.family}({inner})"


def _values_equal(left: Value, right: Value) -> bool:
    if left is None or right is None:
        return left is None and right is None
    return bool(np.array_equal(np.asarray(left), np.asarray(right)))


# ---------------------------------------------------------------------------
# Buffers
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True, eq=False)
class Buffer:
    """A named constant array a model needs but would never put a prior on.

    ``architecture.md`` §6 gives the distinguishing question: *would you ever
    put a prior on it, sample it, or take a gradient with respect to it?* If
    no, it is a buffer — wavelength grids, opacity tables, filter curves,
    response matrices. Buffers are declared **explicitly**
    (:meth:`Parameterised.register_buffer`), never inferred from "array
    attributes that are not parameters", because a mistyped or forgotten
    parameter registration silently becoming an untracked buffer is exactly
    the silent-drift bug class these contracts exist to end.

    Buffers move with device and dtype changes (``architecture.md`` §5) and are
    traced through computations, but they are never sampled, optimised or
    differentiated. On the torch side they lower to ``register_buffer``; on the
    jax side to array fields excluded from the trainable partition — **never**
    to equinox static fields, which hash array contents into the JIT cache key
    (``DEVELOPMENT_PLAN.md`` §7). Those lowerings are W1.9's table.

    The stored array is made read-only: a buffer mutated in place after
    registration would invalidate exactly the caches its constancy justifies.

    Examples
    --------
    >>> import numpy as np, astropy.units as u
    >>> wl = Buffer("wavelength", np.geomspace(1.0, 100.0, 5), unit=u.micron)
    >>> wl.shape, wl.size
    ((5,), 5)
    >>> wl.value[0] = 2.0
    Traceback (most recent call last):
        ...
    ValueError: assignment destination is read-only
    """

    name: str
    value: ArrayLike
    _: dataclasses.KW_ONLY
    unit: u.UnitBase | None = None
    description: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", _check_name(self.name, "buffer"))
        object.__setattr__(self, "unit", _check_unit(self.unit))
        raw = self.value
        if isinstance(raw, u.Quantity):
            target = self.unit if self.unit is not None else raw.unit
            object.__setattr__(self, "unit", _check_unit(target))
            raw = raw.to_value(target)
        object.__setattr__(self, "value", _readonly(np.array(raw, copy=True)))

    @property
    def array(self) -> np.ndarray:
        """The stored array (read-only). Always an :class:`numpy.ndarray`."""
        return np.asarray(self.value)

    @property
    def shape(self) -> tuple[int, ...]:
        """Shape of the stored array (``()`` for a scalar constant)."""
        return self.array.shape

    @property
    def size(self) -> int:
        """Number of scalar entries in the stored array."""
        return int(self.array.size)

    @property
    def dtype(self) -> np.dtype[Any]:
        """dtype of the stored array; buffers keep the dtype they were given."""
        return self.array.dtype

    def quantity(self) -> u.Quantity:
        """The buffer with its unit re-attached."""
        return u.Quantity(
            self.value, self.unit if self.unit is not None else u.dimensionless_unscaled
        )

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Buffer):
            return NotImplemented
        return bool(
            self.name == other.name
            and self.unit == other.unit
            and self.description == other.description
            and _values_equal(self.value, other.value)
        )

    def __hash__(self) -> int:
        return hash((self.name, self.shape, str(self.unit)))

    def __repr__(self) -> str:
        unit = "" if self.unit is None else f", unit={self.unit}"
        return f"Buffer({self.name!r}, shape={self.shape}, dtype={self.dtype}{unit})"


class BufferSet:
    """An ordered, named, immutable collection of :class:`Buffer`\\ s.

    Deliberately *not* a :class:`ParameterSet`: there is no ``lnprior``, no
    ``pack``/``unpack`` and no prior transform, because a buffer has no prior
    and occupies no sampler dimension. The two collections meeting only at
    :meth:`Parameterised.context` is the contract's structural statement that
    parameters and buffers are different kinds of thing.

    Examples
    --------
    >>> import numpy as np
    >>> buffers = BufferSet([Buffer("wavelength", np.array([1.0, 2.0, 3.0]))])
    >>> buffers.names
    ('wavelength',)
    >>> "wavelength" in buffers, len(buffers)
    (True, 1)
    """

    __slots__ = ("_buffers", "_index")

    def __init__(self, buffers: Iterable[Buffer] = ()) -> None:
        items = tuple(buffers)
        for item in items:
            if not isinstance(item, Buffer):
                raise ParameterError(f"BufferSet takes Buffer instances, got {item!r}")
        index: dict[str, int] = {}
        for position, item in enumerate(items):
            if item.name in index:
                raise ParameterError(f"duplicate buffer name {item.name!r}")
            index[item.name] = position
        self._buffers = items
        self._index = index

    @property
    def buffers(self) -> tuple[Buffer, ...]:
        """The buffers, in declaration order."""
        return self._buffers

    @property
    def names(self) -> tuple[str, ...]:
        """Buffer names, in declaration order."""
        return tuple(b.name for b in self._buffers)

    def __len__(self) -> int:
        return len(self._buffers)

    def __iter__(self) -> Iterator[Buffer]:
        return iter(self._buffers)

    def __contains__(self, name: object) -> bool:
        return name in self._index

    def __getitem__(self, key: str | int) -> Buffer:
        if isinstance(key, str):
            try:
                return self._buffers[self._index[key]]
            except KeyError:
                raise KeyError(
                    f"no buffer named {key!r}; declared buffers are {list(self.names)}"
                ) from None
        return self._buffers[key]

    def values(self) -> dict[str, np.ndarray]:
        """A name-to-array mapping of every buffer."""
        return {b.name: b.array for b in self._buffers}

    def with_buffer(self, buffer: Buffer) -> BufferSet:
        """A copy with *buffer* appended (or replacing a same-named one)."""
        if buffer.name in self._index:
            replaced = list(self._buffers)
            replaced[self._index[buffer.name]] = buffer
            return BufferSet(replaced)
        return BufferSet([*self._buffers, buffer])

    def without(self, name: str) -> BufferSet:
        """A copy with the named buffer removed."""
        if name not in self._index:
            raise KeyError(f"no buffer named {name!r}; declared buffers are {list(self.names)}")
        return BufferSet(b for b in self._buffers if b.name != name)

    def __repr__(self) -> str:
        return f"BufferSet({list(self.names)})"


# ---------------------------------------------------------------------------
# Plates
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class Plate:
    """N members sharing hyperparameters — the population-model declaration.

    A ``Plate`` is a *constructor*, not a container: :meth:`expand` turns it
    into ordinary :class:`Parameter`\\ s, which is how it stays inspectable and
    how everything else in this module (pack/unpack, priors, merging) works on
    it without special cases. Its hyperparameters become
    ``"{plate}.{name}"``; each member becomes a single array-valued parameter
    of shape ``(size,) + member.shape``, tagged with :attr:`Parameter.plate`.

    That shape is chosen because it *is* the numpyro lowering: one
    ``numpyro.sample`` inside one ``numpyro.plate(name, size)`` produces a
    batch of ``size`` draws, not ``size`` separate sites. W1.9 owns the actual
    lowering; this contract's obligation is to hand it a declaration with the
    plate name, the plate size, and per-member priors whose hyperparameter
    references are already resolved to names in the enclosing set.

    Ampere v1.3 supports one plate dimension per parameter; nested plates are
    out of scope (see ``docs/design/contracts/parameters.md``).

    Examples
    --------
    >>> import scipy.stats
    >>> objects = Plate(
    ...     "objects",
    ...     size=3,
    ...     hyperparameters=[
    ...         Parameter("mu", scipy.stats.norm(0.0, 5.0)),
    ...         Parameter("sigma", scipy.stats.halfnorm(0.0, 2.0)),
    ...     ],
    ...     members=[
    ...         Parameter("theta", HierarchicalPrior("norm", {"loc": "mu", "scale": "sigma"})),
    ...     ],
    ... )
    >>> [p.name for p in objects.expand()]
    ['objects.mu', 'objects.sigma', 'objects.theta']
    >>> theta = objects.expand()[-1]
    >>> theta.shape, theta.plate, theta.references
    ((3,), 'objects', ('objects.mu', 'objects.sigma'))
    """

    name: str
    size: int
    hyperparameters: Sequence[Parameter] = ()
    members: Sequence[Parameter] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", _check_local_name(self.name, "plate"))
        if not isinstance(self.size, (int, np.integer)) or int(self.size) < 1:
            raise ParameterError(f"plate {self.name!r}: size must be an integer >= 1")
        object.__setattr__(self, "size", int(self.size))
        object.__setattr__(self, "hyperparameters", tuple(self.hyperparameters))
        object.__setattr__(self, "members", tuple(self.members))
        if not self.members:
            raise ParameterError(
                f"plate {self.name!r} declares no members; a plate with only hyperparameters "
                f"is just a group of ordinary parameters."
            )
        seen: set[str] = set()
        for parameter in (*self.hyperparameters, *self.members):
            if not isinstance(parameter, Parameter):
                raise ParameterError(f"plate {self.name!r} takes Parameters, got {parameter!r}")
            _check_local_name(parameter.name, "plate member")
            if parameter.name in seen:
                raise ParameterError(f"plate {self.name!r}: duplicate name {parameter.name!r}")
            seen.add(parameter.name)

    @property
    def hyperparameter_names(self) -> tuple[str, ...]:
        """Local hyperparameter names (before qualification)."""
        return tuple(p.name for p in self.hyperparameters)

    @property
    def member_names(self) -> tuple[str, ...]:
        """Local member names (before qualification)."""
        return tuple(p.name for p in self.members)

    def qualified(self, local_name: str) -> str:
        """The name *local_name* takes in the enclosing :class:`ParameterSet`."""
        return f"{self.name}{SEPARATOR}{local_name}"

    def expand(self) -> tuple[Parameter, ...]:
        """Materialise this plate as ordinary parameters."""
        rename = {p.name: self.qualified(p.name) for p in self.hyperparameters}
        expanded: list[Parameter] = []
        for hyper in self.hyperparameters:
            prior = hyper.prior
            if isinstance(prior, (HierarchicalPrior, Derived)):
                prior = prior.rename_references(rename)
            expanded.append(
                dataclasses.replace(hyper, name=self.qualified(hyper.name), prior=prior)
            )
        for member in self.members:
            if member.plate is not None and member.plate != self.name:
                raise ParameterError(
                    f"plate {self.name!r}: member {member.name!r} is already tagged with plate "
                    f"{member.plate!r}; nested plates are out of scope for v1.3."
                )
            prior = member.prior
            if isinstance(prior, HierarchicalPrior):
                prior = prior.rename_references(rename)
            elif isinstance(prior, Derived):
                # W7.0: a derived member may be computed from a sibling member
                # (the non-centred theta from z) as well as from the
                # hyperparameters, so its bindings are qualified onto both.
                prior = prior.rename_references(
                    {**rename, **{m.name: self.qualified(m.name) for m in self.members}}
                )
            expanded.append(
                dataclasses.replace(
                    member,
                    name=self.qualified(member.name),
                    prior=prior,
                    shape=(self.size, *member.shape),
                    plate=self.name,
                    value=None if member.value is None else member.value,
                )
            )
        return tuple(expanded)

    def to_parameter_set(self) -> ParameterSet:
        """This plate on its own, as a :class:`ParameterSet`."""
        return ParameterSet(self.expand())


# ---------------------------------------------------------------------------
# Tying and merging
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class Tie:
    """An instruction to collapse several parameter sites into one free parameter.

    Declaration-time tying (:attr:`Parameter.shared_as`) covers the case where
    the person writing the model knows the quantity is shared. ``Tie`` covers
    the other, equally common case: the models were written independently — or
    came from a library — and the person *composing the fit* is the one who
    knows that two distances are the same distance.

    Parameters
    ----------
    name
        The name the collapsed parameter takes in the merged set. It lives in
        the merged set's global namespace, not under any component prefix.
    sites
        Qualified ``"component.local_name"`` names to collapse.
    prior
        Optional override. If omitted, the sites' own priors must agree.

    Examples
    --------
    >>> Tie("distance", ("sed.distance", "spectrum.distance")).sites
    ('sed.distance', 'spectrum.distance')
    """

    name: str
    sites: Sequence[str]
    prior: AnyPrior = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", _check_name(self.name, "tie"))
        sites = tuple(self.sites)
        if len(sites) < 2:
            raise TyingError(
                f"tie {self.name!r} lists {len(sites)} site(s); a tie collapses two or more."
            )
        if len(set(sites)) != len(sites):
            raise TyingError(f"tie {self.name!r} lists a site more than once: {sites}")
        for site in sites:
            _check_name(site, "tie site")
        object.__setattr__(self, "sites", sites)


@dataclasses.dataclass(frozen=True)
class Binding:
    """Where one merged parameter is consumed.

    A tied parameter has several bindings; an untied one has exactly one. This
    is the record that makes tying *structural* rather than a constraint
    applied after the fact: the merged set has one free dimension, and the
    bindings say which component sees it under which local name.

    ``index`` (ruled 2026-09-02, ``hierarchical_population.md`` gap H-2) is
    the optional element address: when set, :meth:`ParameterMapping.distribute`
    routes ``resolved[global_name][index]`` — one element of an array-valued
    parameter — rather than the whole array, so a component consuming one
    member of a :class:`Plate` receives a scalar under its own local name.
    The merged set is unchanged (one array-valued parameter, one sample
    site — the lowering is unaffected); only the routing changes. This is
    *addressing*, not tying: each member remains its own draw, which is why
    limitation §12.3's refusal of ties across plate members stands.
    """

    global_name: str
    component: str
    local_name: str
    index: int | tuple[int, ...] | None = None


@dataclasses.dataclass(frozen=True)
class PlateBinding:
    """Declare, at merge time, that a component consumes one plate element.

    The composition-time counterpart of :class:`Binding.index` (ruled
    2026-09-02): ``ParameterSet.merge(..., plate_bindings=[...])`` turns each
    of these into an element :class:`Binding`. ``parameter`` is the **fully
    qualified merged name** of the array-valued parameter (after
    qualification and tie collapse, e.g. ``"population.objects.theta"``) —
    fully qualified rather than bare, because two components may each hold a
    plate of the same local name. ``local_name`` is the name under which
    the element arrives in the receiving component's ``distribute`` output;
    it must not collide with any name that component already receives, and
    the receiving component's own :class:`ParameterSet` does **not** declare
    it — consuming the routed element is the composing caller's contract.

    **W7.1**: ``local_name`` may be a qualified path relative to the
    component (``"likelihood.amplitude"``), for a component merged as a
    :class:`ParameterMapping` (a dataset): the composite's retained mapping
    consumes it on the second routing hop it already takes for every other
    value, so nothing in :meth:`ParameterMapping.distribute` changes.
    ``component`` stays a bare top-level label.
    """

    parameter: str
    component: str
    local_name: str
    index: int | tuple[int, ...]

    def __post_init__(self) -> None:
        object.__setattr__(self, "parameter", _check_name(self.parameter, "plate binding"))
        _check_local_name(self.component, "plate binding component")
        _check_component_path(self.local_name, "plate binding local name")
        raw = self.index
        index: int | tuple[int, ...]
        if isinstance(raw, (int, np.integer)) and not isinstance(raw, bool):
            index = int(raw)
        elif (
            isinstance(raw, tuple)
            and raw
            and all(isinstance(i, (int, np.integer)) and not isinstance(i, bool) for i in raw)
        ):
            index = tuple(int(i) for i in raw)
        else:
            raise ParameterError(
                f"plate binding for {self.parameter!r} has index {raw!r}; an element address "
                f"is an int or a non-empty tuple of ints."
            )
        object.__setattr__(self, "index", index)


#: How many members a ``layout="flat"`` :class:`Population` may declare.
#:
#: The flat layout is the tie-based pattern ``parameters.md`` §9 documents —
#: one :class:`Parameter` object per member — and ``lnprior`` is O(number of
#: ``Parameter`` objects). ``hierarchical_population.md`` §5 measured 46 ms
#: per ``lnprior`` at N = 100 flat members and 373 ms at N = 1000, against
#: 1.3 ms for the same structure declared as one plate. At the cap (128
#: members) a flat prior costs about 60 ms per evaluation, so a
#: hundred-thousand-evaluation ensemble run spends well over an hour in the
#: prior alone. The limit is deliberately finite: past it the declaration is
#: a mistake, not a trade-off, and ``layout="plate"`` expresses the same
#: model as one site. *Amended W5.30*: the figures above replace an earlier,
#: incorrect citation ("800 ms / 0.6 ms", "well under a millisecond"); a
#: power user who has read this and still wants the flat layout past the cap
#: can turn the refusal into a loud warning via
#: ``ampere.core.settings.override(flat_population_cap="warn")`` — the limit
#: itself does not move.
MAX_FLAT_MEMBERS: int = 128


@dataclasses.dataclass(frozen=True)
class Population:
    """N components whose same-named parameters are draws from one shared prior.

    The composition-time declaration of hierarchy — gap **H-1** of
    ``docs/design/modalities/hierarchical_population.md``, ruled to land with
    Phase 5 (§11 Q2, 2026-09-03) and landed by W5.12. It is the hierarchical
    counterpart of :class:`Tie` and exists for the same reason §8 gives for
    ``Tie``: a library model cannot anticipate the fit it will be composed
    into, and *"these N objects are draws from one population"* is a statement
    the person composing the fit makes. Without it, every per-object model
    must declare population hyperparameters it never uses, because a
    :class:`HierarchicalPrior`'s references must resolve inside the component
    that evaluates them.

    ``Population`` declares the population **once** and
    :meth:`ParameterSet.merge` wires it: the hyperpriors join the merge as one
    further top-level component under :attr:`label`, and each member component
    receives its own draw under the member's bare local name — so the
    per-object models compose *unmodified*.

    Parameters
    ----------
    name
        The population's name. It is the plate tag every member parameter
        carries (:attr:`Parameter.plate`) and the default component label, so
        the merged names read ``"objects.mu"``, ``"objects.theta"``.
    members
        The per-member parameters, exactly as :class:`Plate`'s ``members``
        (``parameters.md`` §9): one :class:`Parameter` per quantity each
        member has its own value of. A member whose prior is a
        :class:`HierarchicalPrior` referencing the hyperpriors by their bare
        names is the population draw; a member with an ordinary prior is a
        **per-member nuisance parameter** — an i.i.d. array, which §11 Q4
        confirms is the intended reading of ``members``. A member whose prior
        slot holds a :class:`Derived` is computed from the others
        (**W7.0**), and two member rules apply at the merge
        (``parameters.md`` §9): a member **no** ``over`` component declares
        is *internal* — routed to none of them, one plate-tagged array on the
        population's own component, and permitted only as an input of a
        derived member (the non-centred ``theta_i = mu + sigma * z_i``); and
        a routed member must be declared by **every** ``over`` component.
        Both refusals are by name, at the merge.
    hyperpriors
        The population hyperparameters, as ordinary :class:`Parameter`\\ s.
        They are what the members' :class:`HierarchicalPrior`\\ s reference,
        and what a population fit is usually *for*.
    over
        The component labels the members are routed to, **in plate order**:
        element *i* reaches ``over[i]``. Empty means a population with no
        per-member components — N members fitted from one stacked dataset,
        which is :class:`Plate` with a component label attached.

        **W7.1**: an entry may be a qualified component path,
        ``component[.path]`` — ``"d0.likelihood"`` (a dataset's flexible
        likelihood, so the member ``amplitude`` reaches
        ``d0.likelihood.amplitude``) or ``"d0.instrument.calibrate"`` (one
        instrument step, two levels down). The path names the plain set
        *inside* a composite that declares the member; it is resolved at the
        merge through the retained inner mappings, one segment per level, and
        a composite named *without* a path is refused with this form as the
        remedy. One path per entry; the member names stay identifiers.
    size
        The number of members; required only when *over* is empty.
    layout
        ``"plate"`` (the default) or ``"flat"``.

        **plate** expands the members to one array-valued parameter of shape
        ``(size,) + member.shape`` tagged with the plate, and routes element
        *i* to ``over[i]`` through :attr:`Binding.index` (gap H-2). It is one
        sample site, which is what a ``numpyro.plate``/``pyro.plate`` is, so
        this is the layout the native realisations lower and the only one that
        scales.

        **flat** is the tie-based pattern ``parameters.md`` §9 documents and
        the route the numpy path has had all along: each member component
        keeps its *own* scalar parameter, whose prior becomes the member's
        with its references qualified onto the shared hyperpriors. Identical
        joint density, N times as many :class:`Parameter` objects, so it is
        refused beyond :data:`MAX_FLAT_MEMBERS` members, by name, with the
        plate layout as the remedy. Derived and internal members are refused
        in this layout (an internal ``z`` declared once would be one value
        shared by every member — a tie wearing a population's clothes).
    label
        Component label for the hyperpriors (and, in the plate layout, for the
        member array). Defaults to *name*.

    Examples
    --------
    >>> import scipy.stats as st
    >>> population = Population(
    ...     "objects",
    ...     members=[
    ...         Parameter("theta", HierarchicalPrior("norm", {"loc": "mu", "scale": "sigma"}))
    ...     ],
    ...     hyperpriors=[
    ...         Parameter("mu", st.norm(0.0, 5.0)),
    ...         Parameter("sigma", st.halfnorm(0.0, 2.0)),
    ...     ],
    ...     over=["obj0", "obj1", "obj2"],
    ... )
    >>> population.size
    3
    >>> def object_set():
    ...     return ParameterSet(
    ...         [Parameter("theta", st.norm(0.0, 1.0)), Parameter("cal", st.lognorm(0.1))]
    ...     )
    >>> plated = ParameterSet.merge(
    ...     {label: object_set() for label in ("obj0", "obj1", "obj2")},
    ...     populations=[population],
    ... )
    >>> plated.merged.names
    ('obj0.cal', 'obj1.cal', 'obj2.cal', 'objects.mu', 'objects.sigma', 'objects.theta')
    >>> plated.merged["objects.theta"].shape, plated.merged["objects.theta"].plate
    ((3,), 'objects')
    >>> [(b.component, b.local_name, b.index) for b in plated.bindings if b.index is not None]
    [('obj0', 'theta', 0), ('obj1', 'theta', 1), ('obj2', 'theta', 2)]

    The non-centred form of the same population (W7.0): ``z`` is declared by
    no member component, so it is internal — sampled on the population's own
    component and routed nowhere — and ``theta`` is computed from it:

    >>> non_centred = dataclasses.replace(
    ...     population,
    ...     members=[
    ...         Parameter("z", st.norm(0.0, 1.0)),
    ...         Parameter("theta", Derived("mu + sigma * z")),
    ...     ],
    ... )
    >>> merged = ParameterSet.merge(
    ...     {label: object_set() for label in ("obj0", "obj1", "obj2")},
    ...     populations=[non_centred],
    ... )
    >>> merged.merged.free_names
    ('obj0.cal', 'obj1.cal', 'obj2.cal', 'objects.mu', 'objects.sigma', 'objects.z')
    >>> merged.merged["objects.theta"].references
    ('objects.mu', 'objects.sigma', 'objects.z')

    The flat layout declares the same population, and the same density, with N
    scalar sites instead of one array:

    >>> flat = ParameterSet.merge(
    ...     {label: object_set() for label in ("obj0", "obj1", "obj2")},
    ...     populations=[dataclasses.replace(population, layout="flat")],
    ... )
    >>> flat.merged.names  # doctest: +NORMALIZE_WHITESPACE
    ('obj0.theta', 'obj0.cal', 'obj1.theta', 'obj1.cal', 'obj2.theta', 'obj2.cal',
     'objects.mu', 'objects.sigma')
    >>> flat.merged["obj0.theta"].references
    ('objects.mu', 'objects.sigma')
    """

    name: str
    members: Sequence[Parameter] = ()
    hyperpriors: Sequence[Parameter] = ()
    over: Sequence[str] = ()
    size: int | None = None
    layout: str = "plate"
    label: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", _check_local_name(self.name, "population"))
        object.__setattr__(self, "members", tuple(self.members))
        object.__setattr__(self, "hyperpriors", tuple(self.hyperpriors))
        object.__setattr__(self, "over", tuple(self.over))
        if self.layout not in ("plate", "flat"):
            raise ParameterError(
                f"population {self.name!r}: layout must be 'plate' or 'flat', got {self.layout!r}."
            )
        if not self.members:
            raise ParameterError(
                f"population {self.name!r} declares no members; a population with only "
                f"hyperparameters is a group of ordinary parameters — declare it as a "
                f"ParameterSet and tie it."
            )
        seen: set[str] = set()
        for parameter in (*self.hyperpriors, *self.members):
            if not isinstance(parameter, Parameter):
                raise ParameterError(
                    f"population {self.name!r} takes Parameters, got {parameter!r}"
                )
            _check_local_name(parameter.name, "population member")
            if parameter.name in seen:
                raise ParameterError(f"population {self.name!r}: duplicate name {parameter.name!r}")
            seen.add(parameter.name)
        for parameter in self.members:
            if parameter.plate is not None and parameter.plate != self.name:
                raise ParameterError(
                    f"population {self.name!r}: member {parameter.name!r} is already tagged "
                    f"with plate {parameter.plate!r}; nested plates are out of scope "
                    f"(parameters.md §12.2)."
                )
        for label in self.over:
            _check_component_path(label, "population member component")
        if len(set(self.over)) != len(self.over):
            duplicated = sorted({c for c in self.over if self.over.count(c) > 1})
            raise ParameterError(
                f"population {self.name!r} names component(s) {duplicated} more than once; "
                f"each member is one component, and its position is its plate index."
            )
        declared = self.size
        if declared is not None:
            if isinstance(declared, bool) or not isinstance(declared, (int, np.integer)):
                raise ParameterError(
                    f"population {self.name!r}: size must be an integer, got {declared!r}"
                )
            declared = int(declared)
            if declared < 1:
                raise ParameterError(f"population {self.name!r}: size must be >= 1")
            if self.over and declared != len(self.over):
                raise ParameterError(
                    f"population {self.name!r} declares size={declared} but names "
                    f"{len(self.over)} component(s) in `over`; the plate index is the position "
                    f"in `over`, so the two must agree (drop `size`)."
                )
        elif self.over:
            declared = len(self.over)
        else:
            raise ParameterError(
                f"population {self.name!r} names no components in `over` and declares no "
                f"`size`; one of the two must say how many members there are."
            )
        object.__setattr__(self, "size", declared)
        if self.layout == "flat":
            derived = [member.name for member in self.members if member.is_derived]
            if derived:
                raise ParameterError(
                    f"population {self.name!r} declares derived member(s) {derived} with "
                    f"layout='flat'. The flat layout is one scalar parameter per member "
                    f"component, and a derived member's inputs would have to be declared on "
                    f"every component or tied across them; the non-centred form is the plate "
                    f"layout's (parameters.md §12). Use layout='plate'."
                )
            if not self.over:
                raise ParameterError(
                    f"population {self.name!r} has layout='flat' but names no components in "
                    f"`over`: the flat layout *is* one scalar parameter per member component, "
                    f"so with no components there is nothing to write it on. Use "
                    f"layout='plate'."
                )
            if declared > MAX_FLAT_MEMBERS:
                message = (
                    f"population {self.name!r} has {declared} members with layout='flat', above "
                    f"the limit of {MAX_FLAT_MEMBERS}. The flat layout is the tie-based pattern "
                    f"of parameters.md §9 — one Parameter object per member — and lnprior is "
                    f"O(number of Parameter objects): hierarchical_population.md §5 measured "
                    f"46 ms per lnprior at N = 100 flat members and 373 ms at N = 1000, against "
                    f"1.3 ms for the same structure as one plate — about 60 ms per evaluation at "
                    f"the cap, so a hundred-thousand-evaluation ensemble run spends well over an "
                    f"hour in the prior alone. Use layout='plate', which is one array-valued "
                    f"site, routes element i to component i through Binding.index, and is what "
                    f"the torch and jax realisations lower to a real plate."
                )
                if settings.flat_population_cap == "warn":
                    warnings.warn(
                        f"{message} Proceeding anyway because "
                        f"ampere.core.settings.settings.flat_population_cap == 'warn'.",
                        AmpereFlatPopulationWarning,
                        stacklevel=2,
                    )
                else:
                    raise ParameterError(message)
        object.__setattr__(
            self,
            "label",
            self.name if self.label is None else _check_local_name(self.label, "population label"),
        )

    @property
    def component(self) -> str:
        """The component label the hyperpriors join the merge under."""
        return self.label if self.label is not None else self.name

    @property
    def member_names(self) -> tuple[str, ...]:
        """The bare local names each member component receives."""
        return tuple(p.name for p in self.members)

    @property
    def hyperprior_names(self) -> tuple[str, ...]:
        """The bare local hyperprior names, before qualification."""
        return tuple(p.name for p in self.hyperpriors)

    def qualified(self, local_name: str) -> str:
        """The merged name *local_name* takes once this population is merged."""
        return f"{self.component}{SEPARATOR}{local_name}"

    def as_plate(self) -> Plate:
        """This population as the equivalent :class:`Plate`, for inspection.

        The merge does **not** go through it: a population's component label
        already supplies exactly the one level of qualification a plate's name
        would, and doubling it would name the draws
        ``"objects.objects.theta"``. Offered because ``Plate`` is the construct
        ``parameters.md`` §9 documents and the one a reader already knows.
        """
        return Plate(
            self.name,
            size=int(self.size or 1),
            hyperparameters=self.hyperpriors,
            members=self.members,
        )

    def parameter_set(self) -> ParameterSet:
        """The component set this population contributes to the merge.

        The hyperpriors always; in the plate layout the members too, each as
        one array-valued parameter of shape ``(size,) + member.shape`` tagged
        with :attr:`name`.
        """
        parameters: list[Parameter] = list(self.hyperpriors)
        if self.layout == "plate":
            size = int(self.size or 1)
            parameters.extend(
                dataclasses.replace(member, shape=(size, *member.shape), plate=self.name)
                for member in self.members
            )
        return ParameterSet(parameters)

    def plate_bindings(self, *, internal: Iterable[str] = ()) -> tuple[PlateBinding, ...]:
        """The element bindings routing member *i*'s draw to component *i*.

        Empty for the flat layout (whose members are each component's own
        parameter) and for a population declaring no ``over`` components.
        A member named in *internal* is routed nowhere (**W7.0**): which
        members are internal depends on what the ``over`` components declare,
        so :meth:`ParameterSet.merge` works it out and passes it here.
        """
        if self.layout != "plate":
            return ()
        omitted = set(internal)
        bindings: list[PlateBinding] = []
        for index, entry in enumerate(self.over):
            component, rest = _split_component_path(entry)
            bindings.extend(
                PlateBinding(
                    parameter=self.qualified(member.name),
                    component=component,
                    local_name=_leaf_name(rest, member.name),
                    index=index,
                )
                for member in self.members
                if member.name not in omitted
            )
        return tuple(bindings)


@dataclasses.dataclass(frozen=True)
class ParameterMapping:
    """The result of :meth:`ParameterSet.merge`: a joint set plus its wiring.

    The public :attr:`bindings` view **composes** :attr:`routing` through
    :attr:`inner`, so it enumerates the ultimate leaves: a consumer walking
    ``bindings`` for provenance or labelling sees a parameter collapsed by an
    inner merge as the several leaf sites it really drives, not as the single
    local name the routing table needs. Routing and introspection are thereby
    two views of one structure — value flow stays level-by-level (each
    component receives its immediate-level names, so an inner composite
    re-distributes with its own retained mapping), while introspection tells
    the leaf-level truth.

    Attributes
    ----------
    merged
        The joint :class:`ParameterSet` an inference engine samples.
    routing
        One ``(global_name, component, local_name)`` triple per immediate
        consumer — the table :meth:`distribute` walks, one level deep.
    components
        Component labels, in merge order.
    inner
        The retained :class:`ParameterMapping` of every component that was
        merged *as a mapping* (lossless nesting, ruled 2026-09-02). Empty for
        components merged as plain sets.
    """

    merged: ParameterSet
    routing: tuple[Binding, ...]
    components: tuple[str, ...]
    inner: Mapping[str, ParameterMapping] = dataclasses.field(
        default_factory=lambda: types.MappingProxyType({})
    )

    @property
    def bindings(self) -> tuple[Binding, ...]:
        """Every leaf consumer of each merged parameter, composed through ``inner``.

        For a mapping with no inner mappings this is exactly :attr:`routing`.
        For a nested one, each routing entry whose component was merged as a
        mapping expands to that component's own (recursively composed) leaf
        bindings, with dotted local paths — so an inner ``shared_as`` collapse
        surfaces here as several bindings under the outer merged name. An
        element binding (``index`` set) does not descend: the element is the
        leaf.
        """
        out: list[Binding] = []
        for binding in self.routing:
            mapping = self.inner.get(binding.component)
            if mapping is None or binding.index is not None:
                out.append(binding)
                continue
            leaves = [b for b in mapping.bindings if b.global_name == binding.local_name]
            if not leaves:
                out.append(binding)
                continue
            out.extend(
                Binding(
                    global_name=binding.global_name,
                    component=binding.component,
                    local_name=f"{leaf.component}{SEPARATOR}{leaf.local_name}",
                    index=leaf.index,
                )
                for leaf in leaves
            )
        return tuple(out)

    def sites_of(self, global_name: str) -> tuple[Binding, ...]:
        """Every leaf binding fed by the merged parameter *global_name*."""
        return tuple(b for b in self.bindings if b.global_name == global_name)

    def global_name_for(self, component: str, local_name: str) -> str:
        """The merged name a component's local parameter was collapsed into.

        Accepts either the immediate local name (a routing entry) or a fully
        qualified leaf path (a composed binding).
        """
        for binding in (*self.routing, *self.bindings):
            if binding.component == component and binding.local_name == local_name:
                return binding.global_name
        raise KeyError(f"no binding for {component!r}.{local_name!r}")

    @property
    def tied_names(self) -> tuple[str, ...]:
        """Merged names driving more than one leaf site, in merged order.

        Composed through ``inner`` (lossless nesting), so a parameter
        collapsed by an inner merge is reported here too. Element bindings
        (``index`` set) do not count towards sharing: each element is its own
        draw, and a plate routed to N components is addressing, not tying.
        """
        counts: dict[str, int] = {}
        for binding in self.bindings:
            if binding.index is not None:
                continue
            counts[binding.global_name] = counts.get(binding.global_name, 0) + 1
        return tuple(name for name in self.merged.names if counts.get(name, 0) > 1)

    def distribute(self, values: Mapping[str, Value] | np.ndarray) -> dict[str, dict[str, Value]]:
        """Route merged values back to each component's local names.

        Accepts either a flat free-parameter vector or a name-to-value mapping
        over the merged set, and returns ``{component: {local_name: value}}``
        — exactly the keyword arguments each component model expects, with
        tied parameters appearing (identically) in every component that binds
        them, and fixed parameters included. Routing is one level deep by
        design (the nesting rule): a component merged as a mapping receives
        its own merged names and re-distributes with its retained mapping. An
        element binding hands the component the addressed element alone.
        """
        resolved = values if isinstance(values, Mapping) else self.merged.unpack(values)
        routed: dict[str, dict[str, Value]] = {component: {} for component in self.components}
        for binding in self.routing:
            try:
                value = resolved[binding.global_name]
            except KeyError as exc:
                raise ParameterError(
                    f"no value supplied for merged parameter {binding.global_name!r}"
                ) from exc
            if binding.index is not None:
                value = _element(value, binding.index)
            routed[binding.component][binding.local_name] = value
        return routed


# ---------------------------------------------------------------------------
# ParameterSet
# ---------------------------------------------------------------------------


class ParameterSet:
    """An ordered, named, immutable collection of :class:`Parameter`\\ s.

    This is the object an inference engine talks to. It owns the flat-vector
    layout (free parameters only, in declaration order, arrays flattened in C
    order), the joint prior, the unit-cube transform used by nested samplers,
    the unconstrained-space round trip used by gradient-based samplers, and
    neutral (de)serialisation.

    Parameters
    ----------
    parameters
        The parameters, in declaration order.
    plates
        :class:`Plate` declarations, expanded and appended after
        *parameters*.

    Raises
    ------
    ParameterError
        On duplicate names, on a hierarchical prior referencing a name that is
        not in the set, or on a cycle among hierarchical references.

    Examples
    --------
    >>> import scipy.stats
    >>> pset = ParameterSet([
    ...     Parameter("temperature", scipy.stats.uniform(100.0, 9900.0)),
    ...     Parameter("log_tau", scipy.stats.norm(0.0, 1.0)),
    ...     Parameter("distance", value=1.5, fixed=True),
    ... ])
    >>> pset.names
    ('temperature', 'log_tau', 'distance')
    >>> pset.free_names, pset.free_size
    (('temperature', 'log_tau'), 2)
    >>> pset.unpack(pset.prior_transform(np.array([0.5, 0.5])))
    {'temperature': 5050.0, 'log_tau': 0.0, 'distance': 1.5}
    """

    __slots__ = ("_derived", "_free_size", "_index", "_order", "_parameters", "_slices")

    def __init__(
        self, parameters: Iterable[Parameter] = (), *, plates: Iterable[Plate] = ()
    ) -> None:
        items = list(parameters)
        for plate in plates:
            if not isinstance(plate, Plate):
                raise ParameterError(f"plates must be Plate instances, got {plate!r}")
            items.extend(plate.expand())
        for item in items:
            if not isinstance(item, Parameter):
                raise ParameterError(f"ParameterSet takes Parameter instances, got {item!r}")

        index: dict[str, int] = {}
        for position, item in enumerate(items):
            if item.name in index:
                raise ParameterError(
                    f"duplicate parameter name {item.name!r}; names must be unique within a "
                    f"ParameterSet (use ParameterSet.merge to compose sets that share names)."
                )
            index[item.name] = position

        slices: dict[str, slice] = {}
        offset = 0
        for item in items:
            if item.is_fixed or item.is_derived:
                continue
            slices[item.name] = slice(offset, offset + item.size)
            offset += item.size

        self._parameters = tuple(items)
        self._index = index
        self._slices = slices
        self._free_size = offset
        self._order = _evaluation_order(self._parameters, index)
        self._derived = tuple(name for name in self._order if self[name].is_derived)
        if self._derived:
            self._check_derived_shapes()

    # -- collection surface ------------------------------------------------

    @property
    def parameters(self) -> tuple[Parameter, ...]:
        """The parameters, in declaration order."""
        return self._parameters

    @property
    def names(self) -> tuple[str, ...]:
        """Every parameter name, in declaration order."""
        return tuple(p.name for p in self._parameters)

    @property
    def free_names(self) -> tuple[str, ...]:
        """Names occupying flat-vector dimensions (free *and* deferred)."""
        return tuple(p.name for p in self._parameters if p.name in self._slices)

    @property
    def fixed_names(self) -> tuple[str, ...]:
        """Names of parameters held at a value."""
        return tuple(p.name for p in self._parameters if p.is_fixed)

    @property
    def derived_names(self) -> tuple[str, ...]:
        """Names of derived parameters (:class:`Derived`), in evaluation order.

        Evaluation order, not declaration order, because that is the order a
        consumer computing them must follow: a derived input to a derived
        parameter is formed first.
        """
        return self._derived

    @property
    def deferred_names(self) -> tuple[str, ...]:
        """Names still waiting for a tie group to supply their prior."""
        return tuple(p.name for p in self._parameters if p.is_deferred)

    @property
    def is_resolved(self) -> bool:
        """Whether every non-fixed parameter knows its own prior."""
        return not self.deferred_names

    @property
    def free_size(self) -> int:
        """Length of the flat vector: the number of sampler dimensions.

        Not the same as ``len(self)``, which counts *parameters* (fixed ones
        included, array-valued ones once each).
        """
        return self._free_size

    @property
    def plates(self) -> dict[str, int]:
        """Plate name to plate size, derived from the parameters that carry one."""
        found: dict[str, int] = {}
        for parameter in self._parameters:
            if parameter.plate is not None and parameter.shape:
                found.setdefault(parameter.plate, parameter.shape[0])
        return found

    def __len__(self) -> int:
        return len(self._parameters)

    def __iter__(self) -> Iterator[Parameter]:
        return iter(self._parameters)

    def __contains__(self, name: object) -> bool:
        return name in self._index

    def __getitem__(self, key: str | int) -> Parameter:
        if isinstance(key, str):
            try:
                return self._parameters[self._index[key]]
            except KeyError:
                raise KeyError(
                    f"no parameter named {key!r}; declared parameters are {list(self.names)}"
                ) from None
        return self._parameters[key]

    def __repr__(self) -> str:
        return (
            f"ParameterSet({len(self._parameters)} parameters, "
            f"{self._free_size} free dimensions: {list(self.names)})"
        )

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, ParameterSet):
            return NotImplemented
        return self._parameters == other._parameters

    # -- layout ------------------------------------------------------------

    def free_slice(self, name: str) -> slice:
        """The flat-vector slice a free parameter occupies."""
        try:
            return self._slices[name]
        except KeyError:
            if name in self._index:
                state = "derived" if self[name].is_derived else "fixed"
                raise KeyError(
                    f"parameter {name!r} is {state} and occupies no free slice"
                ) from None
            raise KeyError(f"no parameter named {name!r}") from None

    def evaluation_order(self) -> tuple[str, ...]:
        """Every parameter's name, ordered so a hyperparameter precedes its dependants.

        The topological order this set's own ``lnprior`` and ``sample`` walk:
        a parameter whose prior is a :class:`HierarchicalPrior` referencing
        others appears after all of them, and declaration order is preserved
        among independent parameters, so the result is deterministic. The
        **flat-vector layout is not reordered** — :meth:`free_slice` is
        unaffected; this is the order in which *priors are evaluated*, which
        is a different question and the reason the two are separate.

        Public since **W2.13** (ruled 2026-09-07, ``DEVELOPMENT_PLAN.md`` §2's
        realisation row, fold-in 9). W2.4 asked for it: a backend lowering a
        merged set has to walk the same order to bind a hierarchical prior's
        arguments before using them, and with nothing public it either reached
        for the private ``_order`` (as jax did) or recomputed the topological
        sort itself (as torch did) — two copies of one contract, free to
        drift, for a tuple the set has already built.

        Examples
        --------
        >>> import scipy.stats as st
        >>> spread = Parameter("spread", st.halfnorm(scale=1.0))
        >>> offset = Parameter("offset", HierarchicalPrior("norm", {"scale": "spread"}))
        >>> ParameterSet([offset, spread]).evaluation_order()
        ('spread', 'offset')

        Declaration order survives where nothing depends on anything:

        >>> a = Parameter("a", st.norm())
        >>> b = Parameter("b", st.norm())
        >>> ParameterSet([b, a]).evaluation_order()
        ('b', 'a')
        """
        return self._order

    def free_labels(self) -> tuple[str, ...]:
        """One label per flat-vector entry: ``"offset[2]"`` for array elements.

        Intended for corner plots, ArviZ coordinates and any other consumer that
        needs a name per sampler dimension (W1.8).
        """
        labels: list[str] = []
        for parameter in self._parameters:
            if parameter.name not in self._slices:
                continue
            if not parameter.shape:
                labels.append(parameter.name)
            else:
                for flat in range(parameter.size):
                    index = np.unravel_index(flat, parameter.shape)
                    joined = ",".join(str(int(i)) for i in index)
                    labels.append(f"{parameter.name}[{joined}]")
        return tuple(labels)

    # -- pack / unpack -----------------------------------------------------

    def pack(self, values: Mapping[str, Value]) -> np.ndarray:
        """Flatten a name-to-value mapping into the free-parameter vector.

        Entries for fixed and derived parameters are accepted and ignored, so
        that ``pack(unpack(theta))`` round-trips. Unknown names are an error
        (they are almost always typos), and every free parameter must be
        present.
        """
        unknown = set(values) - set(self._index)
        if unknown:
            raise ParameterError(
                f"pack() got value(s) for unknown parameter(s) {sorted(unknown)}; this set "
                f"declares {list(self.names)}."
            )
        flat = np.empty(self._free_size, dtype=float)
        for parameter in self._parameters:
            if parameter.name not in self._slices:
                continue
            try:
                raw = values[parameter.name]
            except KeyError:
                raise ParameterError(
                    f"pack() is missing a value for free parameter {parameter.name!r}"
                ) from None
            array = np.asarray(parameter.to_value(raw), dtype=float)
            if array.size != parameter.size:
                raise ParameterError(
                    f"parameter {parameter.name!r} expects {parameter.size} value(s) "
                    f"(shape {parameter.shape}), got {array.size}"
                )
            flat[self._slices[parameter.name]] = array.reshape(-1)
        return flat

    def unpack(self, theta: ArrayLike) -> dict[str, Value]:
        """Expand a free-parameter vector into a mapping over **all** parameters.

        Fixed parameters are injected at their declared values, and derived
        ones computed from the result, so a model always receives its full
        vocabulary and never has to know which parameters this particular fit
        chose to vary.
        """
        flat = np.asarray(theta, dtype=float).reshape(-1)
        if flat.size != self._free_size:
            raise ParameterError(
                f"expected a flat vector of length {self._free_size} "
                f"({list(self.free_names)}), got length {flat.size}"
            )
        values: dict[str, Value] = {}
        for parameter in self._parameters:
            if parameter.is_fixed:
                values[parameter.name] = parameter.value
            elif parameter.name in self._slices:
                chunk = flat[self._slices[parameter.name]]
                values[parameter.name] = (
                    chunk.reshape(parameter.shape).copy() if parameter.shape else float(chunk[0])
                )
        if self._derived:
            self._derive_into(values, supplied=())
            return {p.name: values[p.name] for p in self._parameters}
        return values

    def complete(self, values: Mapping[str, Value] | ArrayLike) -> dict[str, Value]:
        """Normalise *values* into a complete name-to-value mapping.

        Accepts a flat free-parameter vector (delegating to :meth:`unpack`) or
        a partial mapping, in which case fixed parameters are filled in from
        their declared values. Anything still missing is an error.

        Derived parameters are **computed** from the completed inputs, in
        evaluation order, and ``complete`` is **idempotent** (W7.0): a derived
        name present in *values* is recomputed, and a supplied value that
        disagrees with the recomputation beyond round-off is refused by name —
        a silent overwrite would score the caller's point somewhere else with
        no signal. A second ``complete`` of an already-complete mapping
        therefore passes, as it must: ``FittingProblem.evaluate`` completes
        twice. "Round-off" is :data:`DERIVED_RTOL` relative and
        :data:`DERIVED_ATOL` absolute (``numpy.allclose``).
        """
        if isinstance(values, Mapping):
            unknown = set(values) - set(self._index)
            if unknown:
                raise ParameterError(
                    f"got value(s) for unknown parameter(s) {sorted(unknown)}; this set "
                    f"declares {list(self.names)}."
                )
            filled = {p.name: p.value for p in self._parameters if p.is_fixed}
            filled.update(values)
            missing = [
                p.name for p in self._parameters if p.name not in filled and not p.is_derived
            ]
            if missing:
                raise ParameterError(f"no value supplied for parameter(s) {missing}")
            if self._derived:
                self._derive_into(filled, supplied=tuple(values))
            return filled
        return self.unpack(values)

    # -- derived parameters ------------------------------------------------

    def _derive_into(self, resolved: dict[str, Value], *, supplied: Iterable[str]) -> None:
        """Compute every derived parameter into *resolved*, in evaluation order.

        A name in *supplied* is a value the caller gave: it must agree with the
        recomputation to round-off, and is refused by name otherwise.
        """
        given = set(supplied)
        for name in self._derived:
            parameter = self[name]
            inputs = [resolved[reference] for reference in parameter.references]
            if name in given:
                inputs.append(resolved[name])
            if all(_is_plain(value) for value in inputs):
                value = _derived_value(parameter, resolved)
                if name in given:
                    _check_supplied_derived(parameter, resolved[name], value)
            else:
                # A traced path: a native component's ``context()`` completes
                # tensors or tracers, which cannot be compared by value, so the
                # derived value is recomputed in their own namespace and
                # overwrites whatever was supplied (parameters.md §9).
                value = _native_derived_value(parameter, resolved)
            resolved[name] = value

    def _check_derived_shapes(self) -> None:
        """Refuse, by name, a derived result that does not broadcast to its shape.

        Checked here only where every input has a declared value (fixed values,
        free initial values, or a derived value computed from those);
        otherwise the first :meth:`complete` checks it.
        """
        known: dict[str, Value] = {p.name: p.value for p in self._parameters if p.value is not None}
        for name in self._derived:
            parameter = self[name]
            if all(reference in known for reference in parameter.references):
                with np.errstate(all="ignore"):
                    known[name] = _derived_value(parameter, known)

    # -- priors ------------------------------------------------------------

    def _require_resolved(self, operation: str) -> None:
        if not self.is_resolved:
            raise TyingError(
                f"cannot {operation}: parameter(s) {list(self.deferred_names)} are declared "
                f"shared (shared_as=...) without a prior, so their priors come from another "
                f"site. Merge this set with the one that supplies them "
                f"(ParameterSet.merge) before evaluating priors."
            )

    def lnprior(self, values: Mapping[str, Value] | ArrayLike) -> float:
        """Joint log prior at *values* (a flat vector or a name-to-value mapping).

        Fixed parameters contribute nothing. Array-valued parameters contribute
        the sum over their elements (the prior is i.i.d. across elements).
        Hierarchical priors are bound to the current values of the parameters
        they reference. Returns ``-inf`` as soon as any contribution is
        non-finite, without evaluating the rest.
        """
        self._require_resolved("evaluate lnprior")
        resolved = self.complete(values)
        total = 0.0
        for name in self._order:
            parameter = self[name]
            if parameter.is_fixed or parameter.is_derived:
                continue
            prior = parameter.prior
            frozen = prior.bind(resolved) if isinstance(prior, HierarchicalPrior) else prior
            contribution = float(np.sum(log_density(frozen, resolved[name])))
            if not math.isfinite(contribution):
                return -math.inf
            total += contribution
        return total

    def prior_transform(self, unit_cube: ArrayLike) -> np.ndarray:
        """Map a unit-hypercube point to a free-parameter vector (nested sampling).

        Hierarchical priors are handled by evaluating parameters in dependency
        order, so a hyperparameter is always transformed before anything whose
        prior references it. A derived parameter has no cube dimension; it is
        computed mid-walk, after its inputs and before any prior that
        references it.
        """
        self._require_resolved("evaluate prior_transform")
        cube = np.asarray(unit_cube, dtype=float).reshape(-1)
        if cube.size != self._free_size:
            raise ParameterError(
                f"expected a unit-cube vector of length {self._free_size}, got {cube.size}"
            )
        flat = np.empty(self._free_size, dtype=float)
        resolved: dict[str, Value] = {p.name: p.value for p in self._parameters if p.is_fixed}
        for name in self._order:
            parameter = self[name]
            if parameter.is_fixed:
                continue
            if parameter.is_derived:
                resolved[name] = _derived_value(parameter, resolved)
                continue
            prior = parameter.prior
            frozen = prior.bind(resolved) if isinstance(prior, HierarchicalPrior) else prior
            chunk = cube[self._slices[name]]
            drawn = np.asarray(frozen.ppf(chunk), dtype=float)
            flat[self._slices[name]] = drawn.reshape(-1)
            resolved[name] = (
                drawn.reshape(parameter.shape).copy()
                if parameter.shape
                else float(drawn.reshape(-1)[0])
            )
        return flat

    def sample(self, rng: np.random.Generator | None = None) -> dict[str, Value]:
        """Draw one point from the joint prior, as a name-to-value mapping.

        Used for initialisation, for SBI's simulation budget, and for tests.
        Dependency order is respected, so hierarchical draws are correct.
        """
        self._require_resolved("sample from the prior")
        generator = np.random.default_rng() if rng is None else rng
        resolved: dict[str, Value] = {p.name: p.value for p in self._parameters if p.is_fixed}
        for name in self._order:
            parameter = self[name]
            if parameter.is_fixed:
                continue
            if parameter.is_derived:
                resolved[name] = _derived_value(parameter, resolved)
                continue
            prior = parameter.prior
            # Any: the Prior protocol does not declare rvs, which this draw needs.
            frozen: Any = prior.bind(resolved) if isinstance(prior, HierarchicalPrior) else prior
            size = parameter.shape if parameter.shape else None
            drawn = np.asarray(frozen.rvs(size=size, random_state=generator), dtype=float)
            resolved[name] = drawn if parameter.shape else float(drawn)
        return {p.name: resolved[p.name] for p in self._parameters}

    # -- unconstrained space ----------------------------------------------

    def bijections(self) -> tuple[Bijection, ...]:
        """The unconstraining bijection of each free parameter, in flat order."""
        return tuple(
            p.unconstraining_bijection() for p in self._parameters if p.name in self._slices
        )

    def unconstrain(self, values: Mapping[str, Value] | ArrayLike) -> np.ndarray:
        """Map a free-parameter vector (or mapping) into unconstrained space."""
        self._require_resolved("map to unconstrained space")
        flat = self.pack(self.complete(values))
        out = np.empty_like(flat)
        for parameter in self._parameters:
            if parameter.name not in self._slices:
                continue
            where = self._slices[parameter.name]
            bijection = parameter.unconstraining_bijection()
            out[where] = np.asarray(bijection.unconstrain(flat[where]), dtype=float).reshape(-1)
        return out

    def constrain(self, unconstrained: ArrayLike) -> np.ndarray:
        """Map an unconstrained vector back to a free-parameter vector."""
        self._require_resolved("map from unconstrained space")
        y = np.asarray(unconstrained, dtype=float).reshape(-1)
        if y.size != self._free_size:
            raise ParameterError(
                f"expected an unconstrained vector of length {self._free_size}, got {y.size}"
            )
        out = np.empty_like(y)
        for parameter in self._parameters:
            if parameter.name not in self._slices:
                continue
            where = self._slices[parameter.name]
            bijection = parameter.unconstraining_bijection()
            out[where] = np.asarray(bijection.constrain(y[where]), dtype=float).reshape(-1)
        return out

    def lnprior_unconstrained(self, unconstrained: ArrayLike) -> float:
        """Log prior density in unconstrained space, Jacobian term included.

        This is the density a gradient-based sampler (NUTS/HMC) works with. It
        is stated here, on the reference path, so that the torch and jax
        lowerings have an oracle to agree with rather than each rediscovering
        the change-of-variables term.
        """
        y = np.asarray(unconstrained, dtype=float).reshape(-1)
        constrained = self.constrain(y)
        total = self.lnprior(constrained)
        if not math.isfinite(total):
            return -math.inf
        for parameter in self._parameters:
            if parameter.name not in self._slices:
                continue
            where = self._slices[parameter.name]
            bijection = parameter.unconstraining_bijection()
            total += float(np.sum(bijection.log_abs_det_jacobian(y[where])))
        return total if math.isfinite(total) else -math.inf

    # -- composition -------------------------------------------------------

    def with_parameter(self, parameter: Parameter) -> ParameterSet:
        """A copy with *parameter* appended, or replacing a same-named one."""
        if parameter.name in self._index:
            replaced = list(self._parameters)
            replaced[self._index[parameter.name]] = parameter
            return ParameterSet(replaced)
        return ParameterSet([*self._parameters, parameter])

    def without(self, name: str) -> ParameterSet:
        """A copy with the named parameter removed."""
        if name not in self._index:
            raise KeyError(f"no parameter named {name!r}")
        return ParameterSet(p for p in self._parameters if p.name != name)

    @classmethod
    def merge(
        cls,
        sets: Mapping[str, ParameterSet | ParameterMapping],
        *,
        ties: Sequence[Tie] = (),
        plate_bindings: Sequence[PlateBinding] = (),
        populations: Sequence[Population] = (),
    ) -> ParameterMapping:
        """Compose several parameter sets into one joint set.

        Names are qualified with their component label
        (``"spectrum.temperature"``) so independently written models never
        collide. Tied sites — declared either at declaration time via
        :attr:`Parameter.shared_as` or at composition time via :class:`Tie` —
        collapse into a **single** merged parameter with several
        :class:`Binding`\\ s, so a tied pair costs one sampler dimension, not
        two-plus-a-constraint.

        Parameters
        ----------
        sets
            Component label to :class:`ParameterSet` — or to a
            :class:`ParameterMapping` (**lossless nesting**, ruled
            2026-09-02): the mapping's ``merged`` set joins the merge exactly
            as a plain set would, and the mapping is retained so the result's
            :attr:`~ParameterMapping.bindings` compose down to the leaves.
            Routing is unchanged either way. Labels must be Python
            identifiers; iteration order fixes the merged declaration order.
        ties
            Composition-time ties, in addition to any ``shared_as`` labels.
        populations
            :class:`Population` declarations (**W5.12**, ``H-1``): each adds
            its hyperpriors as one further component and gives every component
            it names its own draw, so a population is declared once at
            composition time rather than written into every per-object model.
            Applied before qualification, so everything else here sees
            ordinary parameters.
        plate_bindings
            :class:`PlateBinding` declarations (ruled 2026-09-02): each routes
            one element of a merged array-valued parameter to a component
            under a bare local name, via :attr:`Binding.index`. Validated
            here — the parameter must exist and be array-valued, the index in
            range, the component present, and the local name free.

        Returns
        -------
        ParameterMapping
            The joint set plus the wiring needed to route values back to
            components. Note that this is *not* a bare ``ParameterSet``: the
            bindings are the point, and losing them would reduce tying to a
            naming convention.

        Raises
        ------
        TyingError
            If tied sites disagree about shape, unit, prior or fixed value; if
            a tie names a site that does not exist; if a site is claimed by two
            ties; or if a tie group has no prior and no fixed value at all.
        ParameterError
            If a plate binding names an absent or scalar parameter, an
            out-of-range index, an unknown component, or a colliding local
            name.
        """
        return _merge(sets, ties, plate_bindings, populations)

    # -- serialisation -----------------------------------------------------

    def to_spec(self) -> dict[str, Any]:
        """A JSON-compatible description of this set.

        Every prior must be describable (:func:`describe_prior`); an opaque
        prior raises here rather than producing a provenance record that
        silently omits it. Bijections are recorded only when they were declared
        explicitly, since an inferred one is a function of the prior and would
        be redundant.
        """
        entries: list[dict[str, Any]] = []
        for parameter in self._parameters:
            entry: dict[str, Any] = {"name": parameter.name}
            if isinstance(parameter.prior, HierarchicalPrior):
                entry["hierarchical_prior"] = parameter.prior.to_dict()
            elif isinstance(parameter.prior, Derived):
                entry["derived"] = parameter.prior.to_dict()
            elif parameter.prior is not None:
                entry["prior"] = describe_prior(parameter.prior).to_dict()
            if parameter.value is not None:
                entry["value"] = (
                    parameter.value.tolist()
                    if isinstance(parameter.value, np.ndarray)
                    else float(parameter.value)
                )
            if parameter.fixed:
                entry["fixed"] = True
            if parameter.shape:
                entry["shape"] = list(parameter.shape)
            if parameter.unit is not None:
                entry["unit"] = parameter.unit.to_string()
            if parameter.bijection is not None:
                entry["bijection"] = _bijection_to_dict(parameter.bijection)
            if parameter.shared_as is not None:
                entry["shared_as"] = parameter.shared_as
            if parameter.plate is not None:
                entry["plate"] = parameter.plate
            if parameter.description:
                entry["description"] = parameter.description
            entries.append(entry)
        return {"version": 1, "parameters": entries}

    @classmethod
    def from_spec(cls, spec: Mapping[str, Any]) -> ParameterSet:
        """Rebuild a :class:`ParameterSet` from :meth:`to_spec`'s output."""
        version = spec.get("version", 1)
        if version != 1:
            raise ParameterError(f"unsupported ParameterSet spec version {version!r}")
        parameters: list[Parameter] = []
        for entry in spec["parameters"]:
            prior: AnyPrior = None
            if "hierarchical_prior" in entry:
                prior = HierarchicalPrior.from_dict(entry["hierarchical_prior"])
            elif "derived" in entry:
                prior = Derived.from_dict(entry["derived"])
            elif "prior" in entry:
                prior = prior_from_spec(PriorSpec.from_dict(entry["prior"]))
            parameters.append(
                Parameter(
                    entry["name"],
                    prior,
                    value=entry.get("value"),
                    fixed=bool(entry.get("fixed", False)),
                    shape=tuple(entry.get("shape", ())),
                    unit=u.Unit(entry["unit"]) if "unit" in entry else None,
                    bijection=(
                        _bijection_from_dict(entry["bijection"]) if "bijection" in entry else None
                    ),
                    shared_as=entry.get("shared_as"),
                    plate=entry.get("plate"),
                    description=entry.get("description", ""),
                )
            )
        return cls(parameters)

    # -- lowering extension point -----------------------------------------

    def as_paramax(self) -> Any:
        """Not implemented in core, and deliberately so.

        The harvested copilot scaffold carried an ``as_paramax()`` stub here.
        It does not belong in ``ampere.core``: ``DEVELOPMENT_PLAN.md`` §6 is
        explicit that "Paramax is a lowering mechanism, not a user API", and
        ``architecture.md`` §4 forbids core from knowing about optional
        dependencies at all. The jax backend lowers a ``ParameterSet`` from the
        neutral information this class already exposes — :class:`PriorSpec`,
        :class:`Bijection`, shape, fixed/free state, plate membership and
        buffers — per W1.9's lowering table.

        This method is kept, raising, only so that anyone porting the scaffold
        finds an explanation instead of an ``AttributeError``.
        """
        raise OptionalDependencyError(
            "paramax",
            extra="jax",
            context="lowering a ParameterSet to a paramax pytree (ampere.backends.jax's job, "
            "not ampere.core's — see docs/design/contracts/parameters.md)",
        )


#: The round-off a supplied derived value may differ from its recomputation by
#: before :meth:`ParameterSet.complete` refuses it (``numpy.allclose``'s
#: ``rtol`` and ``atol``; W7.0). Relative to the value, with a small absolute
#: floor for results that cancel to near zero (``mu + sigma * z`` at
#: ``z = -mu / sigma``), where two correct float64 evaluations in different
#: operation orders legitimately differ by more than any relative bound.
DERIVED_RTOL: float = 1e-9
DERIVED_ATOL: float = 1e-12


def _derived_value(parameter: Parameter, resolved: Mapping[str, Value]) -> Value:
    """A derived parameter's value on the numpy path, shaped to its declaration."""
    from .kernels import NUMPY_OPS

    prior = parameter.prior
    assert isinstance(prior, Derived)
    array = np.asarray(prior.evaluate(NUMPY_OPS, resolved), dtype=float)
    if parameter.shape:
        try:
            return np.broadcast_to(array, parameter.shape).astype(float, copy=True)
        except ValueError:
            pass
    elif array.shape == ():
        return float(array)
    raise ParameterError(
        f"derived parameter {parameter.name!r} ({prior.expression!r}) evaluates to shape "
        f"{array.shape}, which does not broadcast to its declared shape {parameter.shape}; "
        f"declare shape= to match what the expression produces."
    )


def _is_plain(value: object) -> bool:
    """Whether *value* is a Python or numpy number or array (not a tensor or tracer)."""
    return isinstance(value, (int, float, np.ndarray, np.generic, list, tuple))


class _NativeOps:
    """The derived grammar's five functions, in an array's **own** namespace (W7.0).

    For the traced half of :meth:`ParameterSet.complete`: a native component's
    ``context()`` completes tensors or tracers, and core must neither import
    torch or jax (``architecture.md`` §4) nor pull their values into numpy. A
    numpy value takes numpy's function; an array that publishes an array-API
    namespace (jax) takes that namespace's; otherwise the array's own method
    of the same name (torch's ``Tensor.sqrt`` and the rest).
    """

    @staticmethod
    def _apply(function: str, array: Any) -> Any:
        if _is_plain(array):
            return getattr(np, function)(array)
        namespace = getattr(array, "__array_namespace__", None)
        if callable(namespace):
            return getattr(namespace(), function)(array)
        method = getattr(array, function, None)
        if callable(method):
            return method()
        raise ParameterError(
            f"a derived expression called {function}() on a {type(array).__name__}, which "
            f"offers neither an array-API namespace nor a {function}() method."
        )

    def sqrt(self, array: Any) -> Any:
        return self._apply("sqrt", array)

    def exp(self, array: Any) -> Any:
        return self._apply("exp", array)

    def log(self, array: Any) -> Any:
        return self._apply("log", array)

    def log1p(self, array: Any) -> Any:
        return self._apply("log1p", array)

    def absolute(self, array: Any) -> Any:
        return self._apply("abs", array)


_NATIVE_OPS = _NativeOps()


def _native_derived_value(parameter: Parameter, resolved: Mapping[str, Value]) -> Value:
    """A derived parameter's value from native (traced) inputs, in their own arrays."""
    prior = parameter.prior
    assert isinstance(prior, Derived)
    value = prior.evaluate(_NATIVE_OPS, resolved)
    if not parameter.shape:
        return value
    if _is_plain(value):
        return np.broadcast_to(np.asarray(value, dtype=float), parameter.shape).copy()
    namespace = getattr(value, "__array_namespace__", None)
    if callable(namespace):
        return cast("Any", namespace()).broadcast_to(value, parameter.shape)
    return value.broadcast_to(parameter.shape)


def _check_supplied_derived(parameter: Parameter, supplied: Value, computed: Value) -> None:
    """Refuse a supplied derived value that disagrees with its recomputation."""
    given = np.asarray(parameter.to_value(supplied), dtype=float)
    expected = np.asarray(computed, dtype=float)
    agrees = given.shape == expected.shape or given.size == expected.size == 1
    if agrees:
        agrees = bool(
            np.allclose(
                given.reshape(expected.shape),
                expected,
                rtol=DERIVED_RTOL,
                atol=DERIVED_ATOL,
                equal_nan=True,
            )
        )
    if not agrees:
        prior = parameter.prior
        assert isinstance(prior, Derived)
        raise ParameterError(
            f"a value was supplied for derived parameter {parameter.name!r} "
            f"({prior.expression!r}) that disagrees with the value its inputs give "
            f"(supplied {given.tolist()!r}, computed {expected.tolist()!r}). A derived value is "
            f"computed, never taken from the caller; drop it from the mapping, or supply the "
            f"inputs that give it."
        )


def _bijection_to_dict(bijection: Bijection) -> dict[str, Any]:
    if isinstance(bijection, Identity):
        return {"kind": "identity"}
    if isinstance(bijection, Log):
        return {"kind": "log", "lower": bijection.lower}
    if isinstance(bijection, Logit):
        return {"kind": "logit", "lower": bijection.lower, "upper": bijection.upper}
    raise ParameterError(
        f"bijection {bijection!r} is not one of ampere's built-ins, so it cannot be serialised "
        f"neutrally. Built-ins are Identity, Log and Logit."
    )


def _bijection_from_dict(data: Mapping[str, Any]) -> Bijection:
    kind = data["kind"]
    if kind == "identity":
        return Identity()
    if kind == "log":
        return Log(lower=float(data.get("lower", 0.0)))
    if kind == "logit":
        return Logit(lower=float(data["lower"]), upper=float(data["upper"]))
    raise ParameterError(f"unknown bijection kind {kind!r}")


def _evaluation_order(parameters: Sequence[Parameter], index: Mapping[str, int]) -> tuple[str, ...]:
    """Topologically order parameters so hyperparameters precede their dependants.

    Declaration order is preserved among independent parameters, so the result
    is deterministic. The flat-vector layout is *not* reordered — only the
    order in which priors are evaluated.
    """
    dependencies: dict[str, tuple[str, ...]] = {}
    derived = {parameter.name for parameter in parameters if parameter.is_derived}
    for parameter in parameters:
        if parameter.is_derived:
            how, kind = "is derived from", "Derived"
        else:
            how, kind = "has a hierarchical prior referencing", "Hierarchical"
        for reference in parameter.references:
            if reference not in index:
                raise ParameterError(
                    f"parameter {parameter.name!r} {how} {reference!r}, which is not in this "
                    f"set (it declares {sorted(index)}). {kind} references must resolve within "
                    f"the set that will evaluate them."
                )
            if reference == parameter.name:
                raise ParameterError(f"parameter {parameter.name!r} {how} itself")
        dependencies[parameter.name] = parameter.references

    ordered: list[str] = []
    state: dict[str, int] = {}  # 0 = unvisited, 1 = in progress, 2 = done

    def visit(name: str, trail: tuple[str, ...]) -> None:
        mark = state.get(name, 0)
        if mark == 2:
            return
        if mark == 1:
            cycle = " -> ".join([*trail, name])
            if derived & {*trail, name}:
                raise ParameterError(
                    f"hierarchical priors and derived parameters form a cycle: {cycle}. A "
                    f"parameter's prior or value cannot depend (even indirectly) on itself."
                )
            raise ParameterError(
                f"hierarchical priors form a cycle: {cycle}. A parameter's prior cannot "
                f"depend (even indirectly) on itself."
            )
        state[name] = 1
        for reference in dependencies[name]:
            visit(reference, (*trail, name))
        state[name] = 2
        ordered.append(name)

    for parameter in parameters:
        visit(parameter.name, ())
    return tuple(ordered)


# ---------------------------------------------------------------------------
# Merging implementation
# ---------------------------------------------------------------------------


def _merge(
    sets: Mapping[str, ParameterSet | ParameterMapping],
    ties: Sequence[Tie],
    plate_bindings: Sequence[PlateBinding] = (),
    populations: Sequence[Population] = (),
) -> ParameterMapping:
    components = tuple(sets)
    for component in components:
        _check_local_name(component, "component label")

    # Lossless nesting (ruled 2026-09-02): a component given as a mapping
    # contributes its merged set to the algorithm below unchanged, and the
    # mapping itself is retained so the public bindings view composes to the
    # leaves. Nothing downstream of this loop knows the difference.
    inner: dict[str, ParameterMapping] = {}
    resolved_sets: dict[str, ParameterSet] = {}
    for component, given in sets.items():
        if isinstance(given, ParameterMapping):
            inner[component] = given
            resolved_sets[component] = given.merged
        else:
            resolved_sets[component] = given
    sets = resolved_sets

    # W5.12: a composition-time Population is applied *here*, before anything
    # is qualified, because it is a statement about the component sets
    # themselves: it adds one component (the hyperpriors, and in the plate
    # layout the array-valued draws) and rewrites — or removes, or injects —
    # the member parameter on each component it names. Everything downstream
    # of this call therefore sees ordinary parameters and ordinary bindings.
    declarations: dict[str, list[Parameter]] = {
        component: list(sets[component]) for component in components
    }
    if populations:
        components, declarations, plate_bindings = _apply_populations(
            populations, components, declarations, inner, ties, plate_bindings
        )

    qualified: dict[str, tuple[str, Parameter]] = {}
    for component in components:
        for parameter in declarations[component]:
            qualified[f"{component}{SEPARATOR}{parameter.name}"] = (component, parameter)

    # Which merged parameter does each site belong to?
    group_of: dict[str, str] = {}
    claimed_by: dict[str, str] = {}

    for tie in ties:
        for site in tie.sites:
            if site not in qualified:
                raise TyingError(
                    f"tie {tie.name!r} names site {site!r}, which does not exist; available "
                    f"sites are {sorted(qualified)}."
                )
            if site in claimed_by:
                raise TyingError(
                    f"site {site!r} is claimed by both tie {claimed_by[site]!r} and tie "
                    f"{tie.name!r}; a site may belong to at most one tie."
                )
            claimed_by[site] = tie.name
            group_of[site] = tie.name

    for site, (_component, parameter) in qualified.items():
        if parameter.shared_as is None:
            continue
        if site in claimed_by:
            raise TyingError(
                f"site {site!r} is declared shared_as={parameter.shared_as!r} *and* named by "
                f"tie {claimed_by[site]!r}; that is ambiguous — remove one."
            )
        group_of[site] = parameter.shared_as

    for site in qualified:
        group_of.setdefault(site, site)

    tie_by_name = {tie.name: tie for tie in ties}

    # Preserve component-then-declaration order, emitting each group once.
    order: list[str] = []
    members: dict[str, list[tuple[str, Parameter]]] = {}
    for component in components:
        for parameter in declarations[component]:
            site = f"{component}{SEPARATOR}{parameter.name}"
            group = group_of[site]
            if group not in members:
                members[group] = []
                order.append(group)
            members[group].append((component, parameter))

    rename: dict[str, dict[str, str]] = {component: {} for component in components}
    for group, sites in members.items():
        for component, parameter in sites:
            rename[component][parameter.name] = group

    merged: list[Parameter] = []
    bindings: list[Binding] = []
    for group in order:
        sites = members[group]
        merged.append(_collapse(group, sites, rename, tie_by_name.get(group)))
        bindings.extend(
            Binding(global_name=group, component=component, local_name=parameter.name)
            for component, parameter in sites
        )

    merged_set = ParameterSet(merged)
    taken = {(b.component, b.local_name) for b in bindings}
    for pb in plate_bindings:
        if pb.component not in declarations:
            raise ParameterError(
                f"plate binding routes {pb.parameter!r} to component {pb.component!r}, which "
                f"this merge does not have; components are {sorted(declarations)}."
            )
        if pb.parameter not in merged_set.names:
            raise ParameterError(
                f"plate binding names merged parameter {pb.parameter!r}, which does not exist. "
                f"The name is the fully qualified merged one (after qualification and tie "
                f"collapse), e.g. 'population.objects.theta'."
            )
        shape = merged_set[pb.parameter].shape
        if not shape:
            raise ParameterError(
                f"plate binding addresses element {pb.index!r} of {pb.parameter!r}, which is "
                f"scalar. Element routing is for array-valued (plate) parameters."
            )
        index = (pb.index,) if isinstance(pb.index, int) else pb.index
        if len(index) != len(shape) or any(
            not 0 <= i < extent for i, extent in zip(index, shape, strict=True)
        ):
            raise ParameterError(
                f"plate binding index {pb.index!r} is out of range for {pb.parameter!r}, whose "
                f"shape is {shape}."
            )
        if (pb.component, pb.local_name) in taken:
            raise ParameterError(
                f"plate binding would deliver {pb.parameter!r} to "
                f"{pb.component}{SEPARATOR}{pb.local_name}, but component {pb.component!r} "
                f"already receives a value under {pb.local_name!r}. Element routing must not "
                f"shadow a component's own parameter; pick a different local name."
            )
        taken.add((pb.component, pb.local_name))
        bindings.append(
            Binding(
                global_name=pb.parameter,
                component=pb.component,
                local_name=pb.local_name,
                index=pb.index,
            )
        )

    return ParameterMapping(
        merged=merged_set,
        routing=tuple(bindings),
        components=components,
        inner=types.MappingProxyType(inner),
    )


def _element(value: Any, index: int | tuple[int, ...]) -> Any:
    """``value[index]`` **without leaving the value's own array type** (W5.12).

    ``distribute`` is not a numpy-only path: a backend's realisation routes its
    *native* values through this same table (``inference.md`` §10a — the
    lowering reuses the merge's wiring rather than reinventing it), so a torch
    tensor that requires grad and a jax tracer both arrive here. Coercing with
    ``numpy.asarray`` first — which is what this did before a population
    produced element bindings on a native path — raises on the tensor ("Can't
    call numpy() on Tensor that requires grad") and on the tracer, and would
    detach the graph if it did not. Indexing the value directly is correct for
    every array type, including numpy's; the fallback is for the plain Python
    sequences ``Value`` also admits, which do not understand a tuple index.
    """
    try:
        return value[index]
    except TypeError:
        return np.asarray(value)[index]


def _apply_populations(
    populations: Sequence[Population],
    components: tuple[str, ...],
    declarations: dict[str, list[Parameter]],
    inner: Mapping[str, ParameterMapping],
    ties: Sequence[Tie],
    plate_bindings: Sequence[PlateBinding],
) -> tuple[tuple[str, ...], dict[str, list[Parameter]], tuple[PlateBinding, ...]]:
    """Apply each :class:`Population` to the component declarations (**W5.12**).

    Gap H-1 of ``hierarchical_population.md``, made executable. The population
    joins the merge as one further top-level component, and for every
    component it names in ``over``:

    * ``layout="plate"`` — the component's own declaration of the member (if
      it has one) is **removed**, because element *i* of the population's
      array-valued parameter reaches it instead, through
      :attr:`Binding.index`;
    * ``layout="flat"`` — the component's own declaration is **re-priored**
      with the member's prior, its hierarchical references qualified onto the
      population's hyperpriors.

    Either way each member component ends up receiving the draw under the
    member's own bare local name, so per-object models compose unmodified,
    which is the whole of H-1's argument.

    **Qualified paths (W7.1).** An ``over`` entry ``component.rest`` names
    the plain set *inside* a composite that declares the member. ``rest`` is
    validated by walking the retained inner mappings, one segment per level
    (:func:`_resolve_component_path`); the member's leaf is ``rest.member`` in
    the component's **outer** declaration, and every check below runs
    against it. The plate layout strips the leaf from that outer copy only
    and routes the element under the qualified ``local_name`` — the
    composite's own mapping still declares the leaf and takes the second hop
    — so routing is unchanged (``hierarchical_population.md`` §11 Q1).

    **The two member rules (W7.0).** A routed member must be declared by
    **every** ``over`` component — refused here, by name, rather than failing
    at the first model evaluation with an unknown keyword (and the flat
    layout no longer gives an undeclaring component one: that W5.12
    allowance is retracted). A member declared by **none** of them is
    *internal*: routed nowhere, permitted only as an input of a derived member
    of the same population, refused otherwise, and refused outright in the
    flat layout. A population with no ``over`` components routes nothing, so
    neither rule applies to it.
    """
    ordered = list(components)
    updated = {component: list(entries) for component, entries in declarations.items()}
    extra: list[PlateBinding] = []
    tied_sites = {site for tie in ties for site in tie.sites}
    for population in populations:
        if not isinstance(population, Population):
            raise ParameterError(
                f"populations must be Population instances, got {type(population).__name__}."
            )
        label = population.component
        if label in updated:
            raise ParameterError(
                f"population {population.name!r} joins this merge as component {label!r}, but "
                f"that label is already taken; pass label='...' to the Population, or rename "
                f"the component."
            )
        addresses = [_split_component_path(entry) for entry in population.over]
        if label in {component for component, _ in addresses}:
            raise ParameterError(
                f"population {population.name!r} names its own component {label!r} in `over`; "
                f"the hyperpriors are not one of their own draws."
            )
        for entry, (member_label, rest) in zip(population.over, addresses, strict=True):
            if member_label not in updated:
                raise ParameterError(
                    f"population {population.name!r} routes a draw to component "
                    f"{member_label!r}, which this merge does not have; components are "
                    f"{sorted(updated)}."
                )
            _resolve_component_path(population, entry, member_label, rest, inner)
        internal = _internal_members(population, addresses, updated, inner)
        ordered.append(label)
        updated[label] = list(population.parameter_set())
        rename = {name: population.qualified(name) for name in population.hyperprior_names}
        for member_label, rest in addresses:
            existing = {parameter.name: parameter for parameter in updated[member_label]}
            for member in population.members:
                if member.name in internal:
                    continue
                # W7.1: with a path, the member's leaf in the component's
                # *outer* declaration is the qualified name the composite's
                # merge gave it ("likelihood.amplitude"); bare, it is the
                # member's own name, as W5.12 had it.
                leaf = _leaf_name(rest, member.name)
                site = f"{member_label}{SEPARATOR}{leaf}"
                current = existing.get(leaf)
                if current is not None:
                    if current.shape != member.shape:
                        raise ParameterError(
                            f"population {population.name!r}: member {member.name!r} has shape "
                            f"{member.shape} but {site} declares {current.shape}; a population "
                            f"draw replaces the component's own declaration, so the two must "
                            f"describe the same quantity."
                        )
                    if current.unit != member.unit:
                        raise ParameterError(
                            f"population {population.name!r}: member {member.name!r} is in "
                            f"{member.unit} but {site} is in {current.unit}. Priors are "
                            f"declared numerically in the parameter's unit, so ampere will not "
                            f"guess a conversion."
                        )
                    if current.is_fixed:
                        raise ParameterError(
                            f"population {population.name!r} would make {site} a draw from the "
                            f"population, but it is fixed. A fixed site has no draw; release "
                            f"it, or leave it out of the population."
                        )
                    if current.shared_as is not None or site in tied_sites:
                        raise ParameterError(
                            f"population {population.name!r} would make {site} a draw from the "
                            f"population, but it is already shared (shared_as / Tie). Sharing "
                            f"collapses N sites into one value; a population keeps them N, "
                            f"drawn from one prior — pick one."
                        )
                if population.layout == "plate":
                    # The strip is on the outer declaration only: the
                    # composite's own retained mapping still declares the
                    # leaf, which is what lets its second routing hop accept
                    # the element (parameters.md §8, Amended W7.1).
                    if current is not None:
                        updated[member_label] = [
                            parameter
                            for parameter in updated[member_label]
                            if parameter.name != leaf
                        ]
                    continue
                prior = member.prior
                if isinstance(prior, HierarchicalPrior):
                    prior = prior.rename_references(rename)
                replacement = dataclasses.replace(member, name=leaf, prior=prior, plate=None)
                updated[member_label] = [
                    replacement if entry.name == leaf else entry for entry in updated[member_label]
                ]
        extra.extend(population.plate_bindings(internal=internal))
    return tuple(ordered), updated, (*plate_bindings, *extra)


def _resolve_component_path(
    population: Population,
    entry: str,
    component: str,
    rest: str,
    inner: Mapping[str, ParameterMapping],
) -> None:
    """Validate one ``over`` entry's path against the retained inner mappings (**W7.1**).

    Validation only — routing needs none of it, because the composite's outer
    declaration already holds the flat qualified leaf and each level's retained
    mapping takes its own hop. The path resolves one segment per level; the
    last segment must name a component merged as a plain set, whose
    parameters are the leaves.
    """
    mapping = inner.get(component)
    if not rest:
        if mapping is not None:
            raise ParameterError(
                f"population {population.name!r} routes a draw to component {component!r}, "
                f"which was merged as a ParameterMapping (a Dataset, or another composite), "
                f"without a path. A composite's merged names are qualified "
                f"('likelihood.amplitude'), so a bare member would never reach a leaf. Name the "
                f"component inside it that declares the member — over=['{component}.likelihood', "
                f"...], or DatasetCollection.plate(..., within='likelihood') — or share one "
                f"quantity across the composites with a Tie. The components inside "
                f"{component!r} are {list(mapping.components)}."
            )
        return
    if mapping is None:
        raise ParameterError(
            f"population {population.name!r}: over entry {entry!r} gives a path inside "
            f"{component!r}, but {component!r} is a ParameterSet, not a composite; address it "
            f"without a path ({component!r})."
        )
    walked = component
    segments = rest.split(SEPARATOR)
    for position, segment in enumerate(segments):
        if segment not in mapping.components:
            raise ParameterError(
                f"population {population.name!r}: over entry {entry!r} does not resolve — "
                f"{walked!r} has no component {segment!r}; the components at that level are "
                f"{list(mapping.components)}."
            )
        walked = f"{walked}{SEPARATOR}{segment}"
        deeper = mapping.inner.get(segment)
        last = position == len(segments) - 1
        if last and deeper is not None:
            raise ParameterError(
                f"population {population.name!r}: over entry {entry!r} ends at {walked!r}, "
                f"which is itself a composite; extend the path to the component inside it that "
                f"declares the member — the components inside {walked!r} are "
                f"{list(deeper.components)}."
            )
        if not last and deeper is None:
            raise ParameterError(
                f"population {population.name!r}: over entry {entry!r} continues past "
                f"{walked!r}, but {walked!r} is a ParameterSet, not a composite; end the path "
                f"there ({walked!r})."
            )
        if deeper is not None:
            mapping = deeper


def _collapsed_into(mapping: ParameterMapping | None, leaf: str) -> str | None:
    """The merged name an inner ``shared_as``/``Tie`` collapsed *leaf* into, if any (W7.1)."""
    if mapping is None:
        return None
    for binding in mapping.bindings:
        if (
            binding.index is None
            and f"{binding.component}{SEPARATOR}{binding.local_name}" == leaf
            and binding.global_name != leaf
        ):
            return binding.global_name
    return None


def _internal_members(
    population: Population,
    addresses: Sequence[tuple[str, str]],
    declarations: Mapping[str, Sequence[Parameter]],
    inner: Mapping[str, ParameterMapping],
) -> frozenset[str]:
    """The population's internal members, after checking both member rules (W7.0).

    Rule 2: a member declared by some ``over`` components and not others is
    refused by name. Rule 1: a member declared by none is internal, which is
    permitted only when a derived member of the same population references it
    (by its bare name), and never in the flat layout.

    **W7.1**: each ``over`` entry is ``(component, rest)``, and the member's
    leaf is ``rest.member`` in the component's outer declaration. A leaf an
    inner ``shared_as`` collapsed is absent there under its declared name and
    present under its tie label; it is refused naming that label (the leaf
    exists, so it is neither internal nor undeclared — it is shared).
    """
    if not population.over:
        return frozenset()
    referenced = {
        reference
        for member in population.members
        if member.is_derived
        for reference in member.references
    }
    internal: set[str] = set()
    for member in population.members:
        declaring: list[str] = []
        for entry, (component, rest) in zip(population.over, addresses, strict=True):
            leaf = _leaf_name(rest, member.name)
            if any(parameter.name == leaf for parameter in declarations[component]):
                declaring.append(entry)
                continue
            collapsed = _collapsed_into(inner.get(component), leaf)
            if collapsed is not None:
                raise ParameterError(
                    f"population {population.name!r} would make {component}{SEPARATOR}{leaf} a "
                    f"draw from the population, but an inner shared_as / Tie collapsed it into "
                    f"{component}{SEPARATOR}{collapsed} (tie label {collapsed!r}). Sharing "
                    f"collapses N sites into one value; a population keeps them N, drawn from "
                    f"one prior — pick one."
                )
        if len(declaring) == len(population.over):
            continue
        if declaring:
            missing = [entry for entry in population.over if entry not in declaring]
            raise ParameterError(
                f"population {population.name!r} routes member {member.name!r} to every "
                f"component in `over`, but {missing} do not declare it (while {declaring} do). "
                f"A routed member replaces each component's own declaration, so every member "
                f"component must declare it — a component that lacks it would receive a value "
                f"its model does not take."
            )
        if population.layout == "flat":
            raise ParameterError(
                f"population {population.name!r}: member {member.name!r} is declared by none "
                f"of the components in `over`, and layout='flat' has no internal members — "
                f"one {member.name!r} declared once would be a single value shared by every "
                f"member, a tie rather than a population. Declare it on every component, or "
                f"use layout='plate'."
            )
        if member.name not in referenced:
            component, rest = addresses[0]
            leaf = _leaf_name(rest, member.name)
            prefix = f"{rest}{SEPARATOR}" if rest else ""
            available = [
                parameter.name[len(prefix) :]
                for parameter in declarations[component]
                if parameter.name.startswith(prefix)
                and SEPARATOR not in parameter.name[len(prefix) :]
            ]
            raise ParameterError(
                f"population {population.name!r}: member {member.name!r} is declared by none "
                f"of the components in `over` ({population.over[0]!r} declares no {leaf!r}; "
                f"its parameters there are {available}), so it would be routed nowhere, and no "
                f"derived member references it. An internal member is permitted only as an "
                f"input of a derived member of the same population (the non-centred "
                f"theta = mu + sigma * z); otherwise every member component must declare it."
            )
        internal.add(member.name)
    return frozenset(internal)


def _qualified_prior(parameter: Parameter, rename: Mapping[str, str]) -> AnyPrior:
    """A site's prior with hierarchical references mapped to merged names."""
    prior = parameter.prior
    if isinstance(prior, (HierarchicalPrior, Derived)):
        return prior.rename_references(rename)
    return prior


def _collapse(
    group: str,
    sites: Sequence[tuple[str, Parameter]],
    rename: Mapping[str, Mapping[str, str]],
    tie: Tie | None,
) -> Parameter:
    """Reduce one tie group to the single :class:`Parameter` the sampler sees."""
    first_component, first = sites[0]

    if tie is not None or len(sites) > 1:
        derived = [(c, p) for c, p in sites if p.is_derived]
        if derived:
            component, parameter = derived[0]
            raise TyingError(
                f"tie {group!r} includes {component}.{parameter.name}, which is derived "
                f"({parameter.prior.expression!r}). A derived parameter is a function of its "
                f"inputs and has no draw of its own to share: tie the inputs."
            )

    for component, parameter in sites[1:]:
        if parameter.shape != first.shape:
            raise TyingError(
                f"tied parameters disagree about shape: {first_component}.{first.name} has "
                f"{first.shape} but {component}.{parameter.name} has {parameter.shape}."
            )
        if parameter.unit != first.unit:
            raise TyingError(
                f"tied parameters disagree about units: {first_component}.{first.name} is in "
                f"{first.unit} but {component}.{parameter.name} is in {parameter.unit}. "
                f"Priors are declared numerically in the parameter's unit, so ampere will not "
                f"guess a conversion; declare both in the same unit."
            )
        # This loop body only runs for multi-site groups, i.e. genuine ties.
        if first.plate is not None or parameter.plate is not None:
            plated = first if first.plate is not None else parameter
            raise TyingError(
                f"tie {group!r} spans plate members ({plated.name} is in plate "
                f"{plated.plate!r}); tying across plates is out of scope for v1.3. Express "
                f"the shared quantity as a hyperparameter referenced by a HierarchicalPrior "
                f"instead."
            )

    fixed_sites = [(c, p) for c, p in sites if p.is_fixed]
    prior_sites = [(c, p) for c, p in sites if p.prior is not None]

    if tie is not None and tie.prior is not None:
        if fixed_sites:
            raise TyingError(
                f"tie {group!r} supplies a prior, but site "
                f"{fixed_sites[0][0]}.{fixed_sites[0][1].name} is fixed; a tie group is either "
                f"free or fixed, not both."
            )
        prior: AnyPrior = tie.prior
        if isinstance(prior, HierarchicalPrior):
            # A composer-supplied hierarchical prior is written against local
            # names; qualify it with the first component's mapping
            # (merged-global references pass through unchanged).
            prior = prior.rename_references(rename[first_component])
        fixed = False
        value: Value = first.value
    elif fixed_sites:
        if prior_sites:
            raise TyingError(
                f"tie {group!r} mixes fixed and prior-equipped sites "
                f"({fixed_sites[0][0]}.{fixed_sites[0][1].name} is fixed, "
                f"{prior_sites[0][0]}.{prior_sites[0][1].name} has a prior); decide whether the "
                f"shared quantity varies."
            )
        reference = fixed_sites[0][1]
        for component, parameter in fixed_sites[1:]:
            if not _values_equal(parameter.value, reference.value):
                raise TyingError(
                    f"tie {group!r} fixes the same quantity at different values: "
                    f"{fixed_sites[0][0]} says {reference.value!r}, {component} says "
                    f"{parameter.value!r}."
                )
        prior = None
        fixed = True
        value = reference.value
    else:
        if not prior_sites:
            raise TyingError(
                f"tie {group!r} has no prior: every site is declared shared without one. One "
                f"site must carry the prior, or the Tie must supply it."
            )
        # Hierarchical priors are compared *after* qualifying their references
        # with each site's own component mapping: two sites are only the same
        # prior if their hyperparameters resolve to the same merged parameters.
        # Comparing the raw declarations instead would let a tie silently wire
        # the collapsed parameter to the first component's hyperparameters.
        reference_component, reference = prior_sites[0]
        prior = _qualified_prior(reference, rename[reference_component])
        for component, parameter in prior_sites[1:]:
            candidate = _qualified_prior(parameter, rename[component])
            if not _priors_equal(candidate, prior):
                hint = (
                    " If the hyperparameters are themselves the same quantity, tie them too:"
                    " hierarchical references are compared after qualification."
                    if isinstance(prior, HierarchicalPrior)
                    and isinstance(candidate, HierarchicalPrior)
                    else " Pass an explicit Tie(prior=...) if you meant to override."
                )
                raise TyingError(
                    f"tie {group!r} has disagreeing priors: {reference_component}."
                    f"{reference.name} declares {_prior_repr(prior)} but "
                    f"{component}.{parameter.name} declares {_prior_repr(candidate)}. "
                    f"Tied parameters are one parameter and must have one prior.{hint}"
                )
        fixed = False
        value = reference.value

    declared_bijections = [(c, p) for c, p in sites if p.bijection is not None]
    bijection = declared_bijections[0][1].bijection if declared_bijections else None
    for component, parameter in declared_bijections[1:]:
        if parameter.bijection != bijection:
            raise TyingError(
                f"tied parameters declare different bijections: "
                f"{declared_bijections[0][0]}.{declared_bijections[0][1].name} declares "
                f"{bijection!r} but {component}.{parameter.name} declares "
                f"{parameter.bijection!r}. Declare it on one site, or identically on all."
            )
    description = next((p.description for _c, p in sites if p.description), "")

    return Parameter(
        group,
        prior,
        value=value,
        fixed=fixed,
        shape=first.shape,
        unit=first.unit,
        bijection=bijection,
        shared_as=None,
        plate=first.plate,
        description=description,
    )


# ---------------------------------------------------------------------------
# The declaration mixin
# ---------------------------------------------------------------------------


class Parameterised:
    """Mixin giving an object explicit parameters and explicit buffers.

    Any model-like object — a model, an instrument transformation, a noise
    model, a dataset — inherits this to declare what it owns. Registration is
    imperative (``register_parameter`` / ``register_buffer``) rather than
    class-level, because buffers usually come from data that only exists at
    construction time (a wavelength grid, an opacity table read from disk).

    The important method is :meth:`context`. An evaluation reads **both**
    parameters and buffers out of the single mapping it returns::

        def __call__(self, **values):
            ctx = self.context(values)
            return blackbody(ctx["wavelength"], ctx["temperature"])

    Written that way, moving a quantity between buffer, fixed parameter and
    free parameter is a configuration change (:meth:`promote_buffer`,
    :meth:`Parameter.fix`) and never a code change — which is precisely the
    test ``architecture.md`` §6 sets for this contract.

    A future ``Model`` ABC (W1.5/W1.7, once :class:`ModelResult` exists to type
    its return) inherits this rather than redeclaring it.

    Examples
    --------
    >>> import numpy as np, scipy.stats
    >>> class Blackbody(Parameterised):
    ...     def __init__(self, wavelength):
    ...         self.register_buffer("wavelength", wavelength)
    ...         self.register_parameter(
    ...             Parameter("temperature", scipy.stats.uniform(100.0, 9900.0))
    ...         )
    ...     def __call__(self, **values):
    ...         ctx = self.context(values)
    ...         return ctx["temperature"] * ctx["wavelength"]
    >>> model = Blackbody(np.array([1.0, 2.0]))
    >>> model.parameters.free_names, model.buffers.names
    (('temperature',), ('wavelength',))
    >>> model(temperature=2.0)
    array([2., 4.])
    """

    _parameters: ParameterSet
    _buffers: BufferSet

    # -- declared state ----------------------------------------------------

    @property
    def parameters(self) -> ParameterSet:
        """Everything this object declares as varying or fixed."""
        try:
            return self._parameters
        except AttributeError:
            self._parameters = ParameterSet()
            return self._parameters

    @property
    def buffers(self) -> BufferSet:
        """Everything this object declares as constant data."""
        try:
            return self._buffers
        except AttributeError:
            self._buffers = BufferSet()
            return self._buffers

    # -- declaration -------------------------------------------------------

    def _check_free_name(self, name: str) -> None:
        if name in self.parameters:
            raise ParameterError(f"{type(self).__name__} already declares a parameter {name!r}")
        if name in self.buffers:
            raise ParameterError(f"{type(self).__name__} already declares a buffer {name!r}")
        if name in reserved_names():
            raise ParameterError(
                f"{name!r} is a reserved name: it belongs to the core parameter namespace "
                f"(`parameters.md` §10), which is the same set on every backend. Pick another "
                f"name."
            )

    def register_parameter(self, parameter: Parameter) -> Parameter:
        """Declare *parameter*. Returns it, for convenience."""
        if not isinstance(parameter, Parameter):
            raise ParameterError(f"register_parameter takes a Parameter, got {parameter!r}")
        self._check_free_name(parameter.name)
        self._parameters = self.parameters.with_parameter(parameter)
        return parameter

    def register_parameters(self, *parameters: Parameter) -> None:
        """Declare several parameters, in order."""
        for parameter in parameters:
            self.register_parameter(parameter)

    def register_buffer(
        self,
        name: str,
        value: ArrayLike,
        *,
        unit: u.UnitBase | None = None,
        description: str = "",
    ) -> np.ndarray:
        """Declare a constant array. Returns the stored (read-only) array.

        Explicit by design (``architecture.md`` §6): an array attribute that is
        never registered is simply not part of this object's declared state,
        and will not move with device/dtype changes or appear in provenance.
        Nothing here silently adopts stray attributes as buffers.
        """
        self._check_free_name(_check_name(name, "buffer"))
        buffer = Buffer(name, np.asarray(value), unit=unit, description=description)
        self._buffers = self.buffers.with_buffer(buffer)
        return buffer.array

    # -- promotion / demotion ---------------------------------------------

    def promote_buffer(
        self,
        name: str,
        *,
        prior: AnyPrior = None,
        bijection: Bijection | None = None,
    ) -> Parameter:
        """Turn a declared buffer into a parameter, in place.

        With no *prior* the result is a **fixed** parameter holding the
        buffer's value: the quantity joins the model's parameter vocabulary and
        its provenance record without yet varying. With a *prior* it becomes a
        free parameter. Either way the model's evaluation code is untouched, so
        long as it reads through :meth:`context`.
        """
        buffer = self.buffers[name]
        self._buffers = self.buffers.without(name)
        parameter = Parameter(
            buffer.name,
            prior,
            value=buffer.value,
            fixed=prior is None,
            unit=buffer.unit,
            bijection=bijection,
            description=buffer.description,
        )
        self._parameters = self.parameters.with_parameter(parameter)
        return parameter

    def demote_parameter(self, name: str, *, value: Value = None) -> Buffer:
        """Turn a declared parameter back into a buffer (the inverse of promotion)."""
        parameter = self.parameters[name]
        raw = parameter.value if value is None else parameter.to_value(value)
        if raw is None:
            raise ParameterError(
                f"parameter {name!r} has no value, so it cannot become a buffer; pass value=..."
            )
        self._parameters = self.parameters.without(name)
        buffer = Buffer(
            parameter.name,
            np.asarray(raw),
            unit=parameter.unit,
            description=parameter.description,
        )
        self._buffers = self.buffers.with_buffer(buffer)
        return buffer

    # -- identity ----------------------------------------------------------

    def describe(self) -> Mapping[str, Any] | None:
        """Extra configuration this object's behaviour depends on. **Opt in.**

        Provenance reaches parameters, buffers, declared class identity and
        ampere's own configuration objects. What it cannot reach is a plain
        Python attribute: a ``Redden(law="ccm89")`` whose behaviour is set by a
        string that is neither a parameter nor a buffer. Two such fits then
        share a cache key while scoring differently — ``results.md`` §13.13's
        limitation 13, and a real way to poison a trained-artefact cache.

        Hashing an arbitrary ``__dict__`` is not a safe general answer (it
        would sweep in caches, file handles and unhashable state), so this is
        the opt-in hook instead: override it to return the configuration that
        changes what this object computes, and
        :func:`~ampere.results.provenance.model_fingerprint` folds it in.
        Ruled by Peter 2026-09-03 at the freeze's escalations; landed W2.1.

        ::

            def describe(self):
                return {"law": self.law}

        Returns
        -------
        Mapping or None
            ``None`` — the default — declares nothing extra. A returned mapping
            must be JSON-normalisable by ``ampere.results.provenance``:
            strings, numbers, booleans, ``None``, arrays, and lists or dicts of
            those. Anything else is refused loudly when the hash is taken,
            rather than silently omitted.

            **Keep it backend-neutral and deterministic.** It is folded into a
            cache key that two backends implementing the same declaration are
            expected to agree on, so a device string, a dtype, an array's
            backing type or a wall-clock stamp does not belong here.

        Notes
        -----
        Because parameter and buffer names may not shadow a class attribute,
        declaring ``describe`` as a parameter or buffer name is refused — as it
        already is for ``parameters``, ``buffers`` and ``context``.
        """
        return None

    # -- evaluation --------------------------------------------------------

    def context(self, values: Mapping[str, Value] | ArrayLike | None = None) -> dict[str, Value]:
        """One namespace holding every buffer and every parameter value.

        Parameters
        ----------
        values
            A flat free-parameter vector, a name-to-value mapping (fixed
            parameters may be omitted), or ``None`` to use each parameter's
            declared value.

        Returns
        -------
        dict
            Buffer arrays and parameter values under their declared names.
            Buffer and parameter names are guaranteed disjoint, so the merge is
            unambiguous.
        """
        if values is None:
            missing = [p.name for p in self.parameters if p.value is None and not p.is_derived]
            if missing:
                raise ParameterError(
                    f"context() was given no values and parameter(s) {missing} have no declared "
                    f"value to fall back on."
                )
            # A derived parameter has no declared value of its own (W7.0): it
            # is computed from the declared values of its inputs.
            resolved: dict[str, Value] = self.parameters.complete(
                {p.name: p.value for p in self.parameters if not p.is_derived}
            )
        else:
            resolved = self.parameters.complete(values)
        merged: dict[str, Value] = self.buffers.values()
        merged.update(resolved)
        return merged


# ---------------------------------------------------------------------------
# W5.8: the sparsity-inducing prior for summed noise components
#
# Appended as its own block. Nothing above this line changes: the helper below
# composes the Parameter / HierarchicalPrior declarations already in this
# module and declares no new machinery.
# ---------------------------------------------------------------------------


#: The local level's shape in the regularised form: ``gamma(a=1/2, scale=tau)``
#: keeps the horseshoe's own ``s ** -0.5`` spike at zero — a Gamma of shape one
#: half *is* the chi-square with one degree of freedom that the half-Cauchy's
#: own scale-mixture representation puts there — while replacing its Cauchy
#: tail with an exponential one at the global scale.
HORSESHOE_SPIKE_SHAPE = 0.5

#: The three declarable tails, in the order :func:`shrinkage_horseshoe`
#: documents them. ``"regularised"`` is the default and the recommended one;
#: ``"slab"`` (W7.0) is Piironen & Vehtari's regularised horseshoe exactly.
HORSESHOE_TAILS: tuple[str, ...] = ("regularised", "cauchy", "slab")


# W5.27: the shrinkage-helper framework's shared note. Spliced onto
# shrinkage_horseshoe's docstring below and, from ampere/core/kernels.py, onto
# with_shrinkage's, rather than written out twice, so the two promises cannot
# drift apart.
SHRINKAGE_HELPER_FRAMEWORK = """
The shrinkage-helper framework
-------------------------------

:func:`shrinkage_horseshoe` is the first of a family, not a one-off: every
``shrinkage_*`` helper this module declares returns a ``list[Parameter]`` of
the same shape — the global scale (or scales) first, then one local scale
per shrunk component, then the re-declared components themselves — because
that is the order in which a :class:`ParameterSet` can register a
:class:`HierarchicalPrior` reference: outermost first, or the reference does
not resolve. :func:`~ampere.core.kernels.with_shrinkage` accepts exactly
that shape and does not care which ``shrinkage_*`` helper produced it, so a
future ``shrinkage_spike_slab`` or ``shrinkage_dirichlet_laplace`` joins this
family — and works with :func:`with_shrinkage` unchanged — the moment it
returns a declaration in this order, with no further design round needed.
"""


def _horseshoe_leaf(name: str) -> str:
    """The local-scale stem for an amplitude called *name*.

    ``"broad.amplitude"`` becomes ``"broad"``; ``"amplitude"`` stays
    ``"amplitude"``. A summand's amplitude is already qualified by its term
    label inside a composite, and that label is the name a reader recognises in
    a posterior, so it is the one the local scale borrows. A name with no label
    keeps its own stem rather than inventing one.
    """
    head, _, tail = name.rpartition(SEPARATOR)
    return head if head else tail


def shrinkage_horseshoe(
    amplitudes: Sequence[str],
    *,
    prefix: str = "shrinkage",
    global_scale: float = 1.0,
    tail: str = "regularised",
    unit: Any = None,
    slab_scale: float | Parameter | None = None,
) -> list[Parameter]:
    r"""The sparsity-inducing prior for a sum of noise components (W5.8).

    :class:`~ampere.core.Sum`'s kernel algebra (W4.5) makes "two noise terms"
    as easy to write as one, and that freedom is exactly what needs a guard: a
    summand the data do not need should be *switched off* by the prior rather
    than fitted to whatever is left over. This is the declaration that does it,
    and it is the recommended prior for any :class:`~ampere.core.Sum` of noise
    terms.

    The shape is the horseshoe's (Carvalho, Polson & Scott 2010; Piironen &
    Vehtari 2017): one **global** scale shared by every component, one
    **local** scale per component, and a half-normal amplitude under each local
    scale,

    .. math::

        \tau \sim \mathcal{C}^{+}(0, \tau_0), \qquad
        s_j \mid \tau \sim \mathcal{C}^{+}(0, \tau), \qquad
        a_j \mid s_j \sim \mathcal{N}^{+}(0, s_j).

    The shared global scale is what makes this a *sparsity* prior rather than N
    independent shrinkage priors: a component the data insist on drags
    :math:`\tau` up, and every other component is then shrunk against that same
    scale. The middle line is the horseshoe's :math:`s_j = \tau\lambda_j`
    written as one declaration rather than as a product, which it may be
    because the half-Cauchy is a **scale family** — :math:`\tau\,\mathcal{C}^+
    (0, 1)` and :math:`\mathcal{C}^+(0, \tau)` are the same distribution. That
    is what lets the whole prior be declared with :class:`HierarchicalPrior`,
    which references a parameter by name and has no product node, with no
    change to any class in this module.

    **The regularisation.** Two tails tame the horseshoe's Cauchy tail. The
    default, ``tail="regularised"``, does it in one level: the local scale's
    family
    becomes ``gamma(a=1/2, scale=tau)``. That keeps the horseshoe's
    :math:`s^{-1/2}` spike at zero, which is where all of the shrinkage comes
    from, and replaces the Cauchy tail with an exponential one whose scale is
    the global scale itself: bounded tails and a benign geometry, which is what
    the slab is *for*. Both tails lower on both backends: ``gamma`` and
    ``halfnorm`` were already in ``lowering.md`` §3.2's table, and
    ``halfcauchy`` — the global scale under both tails, and the local scale's
    family under ``tail="cauchy"`` — joined it at W5.25 (one
    ``register_lowering("halfcauchy", backend, ...)`` row per backend, on
    ``halfnorm``'s own pattern).

    ``tail="cauchy"`` declares the plain horseshoe instead, half-Cauchy at both
    levels; it lowers on both backends as a consequence, with no row of its
    own beyond the global scale's (``lowering.md`` §3.2.1).

    ``tail="slab"`` (**W7.0**) declares Piironen & Vehtari's slab itself. Their
    form replaces the local scale's Cauchy tail beyond a slab scale :math:`c`
    with a Gaussian one through
    :math:`\tilde\lambda_j^2 = c^2\lambda_j^2 / (c^2 + \tau^2\lambda_j^2)`,
    a **deterministic function of sampled parameters** — the gap W5.8 recorded
    and a :class:`Derived` parameter closes. This helper samples the product
    :math:`s_j = \tau\lambda_j` rather than :math:`\lambda_j`, so in the
    variables it actually has the slab reads

    .. math::

        \tau^2\tilde\lambda_j^2 = \frac{c^2 s_j^2}{c^2 + s_j^2},

    and ``tail="slab"`` declares, per component, the plain half-Cauchy local
    scale :math:`s_j`, one derived effective scale
    ``sqrt(c**2 * s**2 / (c**2 + s**2))`` named ``<prefix>.<leaf>_effective``,
    and the amplitude :math:`a_j \mid \tilde s_j \sim \mathcal{N}^+(0,
    \tilde s_j)` — a :class:`HierarchicalPrior` referencing a derived
    parameter. ``slab_scale`` as a float is their fixed-:math:`c` variant (a
    fixed ``<prefix>.slab_scale``); as a :class:`Parameter` with a prior it is
    their recommended hyperprior on the slab (an inverse-gamma on
    :math:`c^2` is a prior on :math:`c` the declaration admits as written), and
    is declared under ``<prefix>.slab_scale`` whatever its own name.

    Parameters
    ----------
    amplitudes
        The names of the amplitude parameters to shrink, **as the kernel that
        will carry them spells them** — ``("broad.amplitude",
        "narrow.amplitude")`` for a ``Sum(..., labels=("broad", "narrow"))``.
        At least two: a horseshoe over one component is a prior with nothing to
        be sparse against.
    prefix
        The namespace the two scale levels are declared under. ``"shrinkage"``
        gives ``shrinkage.global_scale`` and ``shrinkage.broad``.
    global_scale
        :math:`\tau_0`, the global scale's own prior scale, in the amplitudes'
        unit: the prior guess at "how big is a component that is really there".
        The data move it.
    tail
        ``"regularised"`` (the default), ``"cauchy"`` or ``"slab"``, above.
    unit
        The unit the amplitudes carry, applied to both scale levels too — a
        scale and the thing it scales are the same kind of quantity, and
        :class:`~ampere.core.GaussianProcessNoise` checks an amplitude's unit
        against its container.
    slab_scale
        :math:`c`, for ``tail="slab"`` only (and required by it): a positive
        float, held fixed, or a :class:`Parameter` carrying a prior. Refused
        with any other tail.

    Returns
    -------
    list of Parameter
        The global scale (and, for ``tail="slab"``, the slab scale), then one
        local scale per component (and, for the slab, one derived effective
        scale per component), then one re-declared amplitude per component,
        **in that order**. The order is
        part of the answer: a :class:`ParameterSet` refuses a hierarchical
        reference that is not already in it, so the levels have to be
        registered outermost first. :func:`ampere.core.with_shrinkage` is what
        puts them on a kernel in that order.

    Examples
    --------
    >>> declaration = shrinkage_horseshoe(("broad.amplitude", "narrow.amplitude"))
    >>> [parameter.name for parameter in declaration[:3]]
    ['shrinkage.global_scale', 'shrinkage.broad', 'shrinkage.narrow']
    >>> [parameter.name for parameter in declaration[3:]]
    ['broad.amplitude', 'narrow.amplitude']
    >>> declaration[1].references
    ('shrinkage.global_scale',)
    >>> declaration[3].references
    ('shrinkage.broad',)
    >>> shrinkage_horseshoe(("only.amplitude",))
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.ParameterError: shrinkage_horseshoe was given 1 amplitude name(s)...
    """
    names = [_check_name(name, "horseshoe amplitude") for name in amplitudes]
    if len(names) < 2:
        raise ParameterError(
            f"shrinkage_horseshoe was given {len(names)} amplitude name(s). The global scale "
            f"is what makes this a sparsity prior — a component the data insist on raises the "
            f"scale every other component is shrunk against — so it takes at least two "
            f"components to be one, rather than an ordinary shrinkage prior on a single "
            f"amplitude."
        )
    if len(set(names)) != len(names):
        raise ParameterError(
            f"shrinkage_horseshoe was given a repeated amplitude name in {names}; every "
            f"component needs its own amplitude and its own local scale."
        )
    if tail not in HORSESHOE_TAILS:
        raise ParameterError(
            f"shrinkage_horseshoe's tail={tail!r} is not one of {list(HORSESHOE_TAILS)}."
        )
    if tail == "slab" and slab_scale is None:
        raise ParameterError(
            "shrinkage_horseshoe's tail='slab' needs slab_scale=c: a positive float (the fixed-c "
            "variant) or a Parameter carrying a prior on c."
        )
    if tail != "slab" and slab_scale is not None:
        raise ParameterError(
            f"shrinkage_horseshoe was given slab_scale= with tail={tail!r}; the slab scale is "
            f"used only by tail='slab'."
        )
    scale = _numeric(global_scale, "shrinkage_horseshoe's global_scale")
    if not math.isfinite(scale) or scale <= 0.0:
        raise ParameterError(
            f"shrinkage_horseshoe's global_scale must be a positive, finite number, got "
            f"{global_scale!r}: it is the prior scale of a scale, so zero pins every component "
            f"to zero and infinity declines to shrink anything."
        )
    leaves = [_horseshoe_leaf(name) for name in names]
    if len(set(leaves)) != len(leaves):
        raise ParameterError(
            f"shrinkage_horseshoe derived local-scale names {leaves} from {names}, and two of "
            f"them collide. Label the summands distinctly — Sum(..., labels=('broad', "
            f"'narrow')) — so that each component's local scale has a name of its own."
        )
    global_name = f"{prefix}{SEPARATOR}global_scale"
    local_names = [f"{prefix}{SEPARATOR}{leaf}" for leaf in leaves]
    local_prior = (
        HierarchicalPrior("halfcauchy", {"scale": global_name})
        if tail == "cauchy"
        else HierarchicalPrior("gamma", {"scale": global_name}, kwds={"a": HORSESHOE_SPIKE_SHAPE})
    )
    declaration = [
        Parameter(global_name, _stats.halfcauchy(scale=scale), unit=unit, bijection=Log())
    ]
    if tail == "slab":
        return declaration + _slab_tiers(names, local_names, prefix, slab_scale, unit)
    declaration += [
        Parameter(local, local_prior, unit=unit, bijection=Log()) for local in local_names
    ]
    declaration += [
        Parameter(name, HierarchicalPrior("halfnorm", {"scale": local}), unit=unit, bijection=Log())
        for name, local in zip(names, local_names, strict=True)
    ]
    return declaration


#: The slab's effective scale over the helper's own ``s_j = tau * lambda_j``
#: (memo §3.9): ``tau**2 * lambda_tilde_j**2 = c**2 s_j**2 / (c**2 + s_j**2)``.
SLAB_EXPRESSION = "sqrt(c ** 2 * s ** 2 / (c ** 2 + s ** 2))"


def _slab_tiers(
    names: Sequence[str],
    local_names: Sequence[str],
    prefix: str,
    slab_scale: float | Parameter | None,
    unit: Any,
) -> list[Parameter]:
    """``tail="slab"``'s tiers after the global scale (W7.0, memo §3.9)."""
    slab_name = f"{prefix}{SEPARATOR}slab_scale"
    if isinstance(slab_scale, Parameter):
        if slab_scale.shape:
            raise ParameterError(
                f"shrinkage_horseshoe's slab_scale Parameter {slab_scale.name!r} has shape "
                f"{slab_scale.shape}; the slab scale is one scalar shared by every component."
            )
        slab = dataclasses.replace(slab_scale, name=slab_name)
    else:
        value = _numeric(slab_scale, "shrinkage_horseshoe's slab_scale")
        if not math.isfinite(value) or value <= 0.0:
            raise ParameterError(
                f"shrinkage_horseshoe's slab_scale must be a positive, finite number, got "
                f"{slab_scale!r}: it is the scale beyond which a component's prior turns "
                f"Gaussian."
            )
        slab = Parameter(slab_name, value=value, fixed=True, unit=unit)
    effective_names = [f"{local}_effective" for local in local_names]
    global_name = f"{prefix}{SEPARATOR}global_scale"
    tiers = [slab]
    tiers += [
        Parameter(
            local,
            HierarchicalPrior("halfcauchy", {"scale": global_name}),
            unit=unit,
            bijection=Log(),
        )
        for local in local_names
    ]
    tiers += [
        Parameter(effective, Derived(SLAB_EXPRESSION, {"c": slab_name, "s": local}), unit=unit)
        for effective, local in zip(effective_names, local_names, strict=True)
    ]
    tiers += [
        Parameter(
            name, HierarchicalPrior("halfnorm", {"scale": effective}), unit=unit, bijection=Log()
        )
        for name, effective in zip(names, effective_names, strict=True)
    ]
    return tiers


shrinkage_horseshoe.__doc__ = f"{shrinkage_horseshoe.__doc__}\n{SHRINKAGE_HELPER_FRAMEWORK}"


def regularised_horseshoe(
    amplitudes: Sequence[str],
    *,
    prefix: str = "shrinkage",
    global_scale: float = 1.0,
    tail: str = "regularised",
    unit: Any = None,
) -> list[Parameter]:
    """Deprecated alias for :func:`shrinkage_horseshoe` (W5.27).

    The name ``regularised_horseshoe`` promised Piironen & Vehtari's slab tail;
    the default (``tail="regularised"``) is in fact a gamma-tailed sibling of
    it (see :func:`shrinkage_horseshoe`'s docstring, "The regularisation"), so
    the name promised one prior and the code delivered another. W5.27 renamed
    the function to :func:`shrinkage_horseshoe`, which also names the family
    of ``shrinkage_*`` helpers it is the first of. This alias is kept, with a
    :class:`DeprecationWarning`, for callers not yet migrated, and is
    removed in **1.0.0 final** under Phase 6's deprecation policy (W6.0: v2's
    own deprecations carry a warning and a removal version, unlike the
    legacy surface, which is kept indefinitely). It takes the same arguments
    and returns exactly what :func:`shrinkage_horseshoe` returns for them.
    """
    warnings.warn(
        "ampere.core.regularised_horseshoe is deprecated since W5.27 and will be removed in "
        "1.0.0 final; use ampere.core.shrinkage_horseshoe instead (same signature, same return "
        "value).",
        DeprecationWarning,
        stacklevel=2,
    )
    return shrinkage_horseshoe(
        amplitudes,
        prefix=prefix,
        global_scale=global_scale,
        tail=tail,
        unit=unit,
    )
