"""A whole model that is a host callable: ``ForeignModel`` (W8.0).

:class:`~ampere.core.foreign.ForeignFunction` with the model surface around it.
This class runs on the reference backend;
:class:`ampere.backends.jax.ForeignModel` and
:class:`ampere.backends.torch.ForeignModel` are its native twins, with the same
constructor plus ``device=``.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Mapping, Sequence
from typing import Any, ClassVar

import numpy as np

from .exceptions import ContractError, TransformationError
from .foreign import ForeignFunction, RelativeStep
from .kernels import ArrayOps
from .parameter import (
    Derived,
    HierarchicalPrior,
    Log,
    Logit,
    Parameter,
    default_bijection_for,
)
from .simulate import Executor
from .transform import ChannelRequirements, Model, PortableModel

__all__ = ["ForeignModel", "ForeignOutput"]


@dataclasses.dataclass(frozen=True, eq=False)
class ForeignOutput:
    """What a foreign model emits: one spectrum per channel, declared before it is called.

    Attributes
    ----------
    wavelength
        The coordinates, micron (bare, or a :class:`~astropy.units.Quantity`).
        The callable's output has this shape, one flux density in Jy per point.
    channels
        The emitted channel's name, or several.
    dtype
        What the callable returns, ``"float64"`` or ``"float32"``.
    fixed_grid
        ``False``: the callable is evaluated on whatever grid the instruments
        negotiate, which arrives as its first argument. ``True``: it answers on
        *wavelength* only, and negotiation is declined.
    """

    wavelength: Any
    channels: str | Sequence[str] = "default"
    dtype: str = "float64"
    fixed_grid: bool = False


def _support(parameter: Parameter) -> tuple[Any, Any] | None:
    """The bounds of *parameter*'s prior, or ``None`` where it has none that stay put.

    A hierarchical prior's are those of the bijection that ampere infers from it, which it
    does only where they do not follow the hyperparameters: a bijection declared by hand says
    nothing about that, and is not read. A derived parameter has no prior,
    and its inputs' bounds are not carried through its expression.
    """
    prior = parameter.prior
    if prior is None or isinstance(prior, Derived):
        return None
    if isinstance(prior, HierarchicalPrior):
        try:
            bijection = default_bijection_for(prior)
        except ContractError:
            return None
        if isinstance(bijection, Logit):
            return bijection.lower, bijection.upper
        return (bijection.lower, math.inf) if isinstance(bijection, Log) else None
    support = getattr(prior, "support", None)
    if support is None:  # not a distribution that can say
        return None
    low, high = (np.asarray(bound, dtype=np.float64) for bound in support())
    if not (np.isfinite(low).any() or np.isfinite(high).any()):
        return None
    return low, high


class ForeignModel(PortableModel):
    """A spectral model whose arithmetic is a host callable (W8.0).

    Parameters
    ----------
    fn
        ``fn(wavelength, **values) -> flux``: micron in, Jy out, every
        parameter by keyword. See
        :class:`~ampere.core.foreign.ForeignFunction` for what it may assume.
    output
        A :class:`ForeignOutput`, or a bare wavelength grid for one channel
        named ``"default"``.
    parameters
        The model's :class:`~ampere.core.Parameter` declarations. Their names
        are the callable's keywords.
    jacobian, step, vectorised, failures, version, approximate_jacobian
        As on :class:`~ampere.core.foreign.ForeignFunction`, but that **a finite
        difference stays inside the parameter's prior** (W8.21). A step that would cross
        a bound of its support is taken the other way, by a rule that depends on the value
        alone, so a table valid only on the prior's range can be differentiated up to its
        edges. The bounds are those of the priors declared here, also where the problem
        ties the parameter or puts a population over it. A hierarchical prior's are used
        where they do not follow its hyperparameters, and a derived parameter has none.
    executor
        As on :class:`~ampere.core.foreign.ForeignFunction`, where the warning about
        threads is: **a routine that is not thread-safe gives wrong numbers under a**
        :class:`~ampere.core.ThreadExecutor` **and no error**. Prefer a
        :class:`~ampere.core.ProcessExecutor`.

    Notes
    -----
    ``DIFFERENTIABLE`` is ``False`` unless a Jacobian was declared or every
    parameter is held fixed (then there is no gradient to carry), and then
    ``True`` on the native backends only: the reference backend has no
    differentiable path for it to serve. ``self.foreign.gradient`` says where
    the derivative comes from.

    Examples
    --------
    >>> import numpy as np, scipy.stats as st
    >>> from ampere.core import Parameter
    >>> def line(wavelength, slope):
    ...     return slope * wavelength
    >>> model = ForeignModel(
    ...     line,
    ...     output=np.array([1.0, 2.0]),
    ...     parameters=[Parameter("slope", st.norm(0.0, 1.0))],
    ...     version="doctest",
    ... )
    >>> model(slope=2.0).single().values.tolist()
    [2.0, 4.0]
    """

    DIFFERENTIABLE: ClassVar[bool] = False

    def __init__(
        self,
        fn: Callable[..., Any],
        *,
        output: ForeignOutput | Any,
        parameters: Sequence[Parameter],
        jacobian: str | Callable[..., Mapping[str, Any]] | None = None,
        step: float | RelativeStep | Mapping[str, float | RelativeStep] | None = None,
        vectorised: bool = False,
        failures: Sequence[type[Exception]] = (),
        version: str | None = None,
        approximate_jacobian: bool = False,
        executor: Executor | None = None,
    ) -> None:
        declared = output if isinstance(output, ForeignOutput) else ForeignOutput(output)
        super().__init__(declared.wavelength, channels=declared.channels)
        for parameter in parameters:
            if not isinstance(parameter, Parameter):
                raise TransformationError(
                    f"{type(self).__name__} takes Parameter declarations, got {parameter!r}."
                )
            self.register_parameter(parameter)
        self.output = declared
        self.foreign: ForeignFunction = self.FOREIGN(
            fn,
            [parameter.name for parameter in parameters],
            dtype=declared.dtype,
            jacobian=jacobian,
            step=step,
            vectorised=vectorised,
            failures=failures,
            version=version,
            approximate_jacobian=approximate_jacobian,
            executor=executor,
        )
        self._read_bounds()
        native = self.foreign.BACKEND != "reference"
        differentiable = self.foreign.DIFFERENTIABLE or (
            native and bool(self._foreign_held_fixed())
        )
        object.__setattr__(self, "DIFFERENTIABLE", differentiable)

    def _read_bounds(self) -> None:
        """Tell :attr:`foreign` where each argument's prior ends, for its finite differences."""
        declared = {
            name: _support(self.parameters[name])
            for name in self.foreign.arguments
            if name in self.parameters
        }
        self.foreign._bounds = {name: ends for name, ends in declared.items() if ends is not None}

    def promote_buffer(self, name: str, **kwargs: Any) -> Parameter:
        """As on every model; an argument that was demoted may come back with another prior."""
        parameter = super().promote_buffer(name, **kwargs)
        self._read_bounds()
        return parameter

    def _foreign_held_fixed(self) -> tuple[ForeignFunction, ...]:
        """:attr:`foreign`, where no free parameter reaches it (W8.20).

        Read by :func:`~ampere.core.foreign.underivable_functions`. A merge cannot
        free a fixed parameter (a tie or a population over one is refused), so the
        model's own declaration answers for the problem's.
        """
        return () if any(map(self._varies, self.foreign.arguments)) else (self.foreign,)

    def _varies(self, name: str) -> bool:
        if name not in self.parameters:  # demoted to a buffer
            return False
        parameter = self.parameters[name]
        if isinstance(parameter.prior, Derived):
            return any(map(self._varies, parameter.prior.references))
        return not parameter.is_fixed

    @property
    def ops(self) -> ArrayOps:
        """The namespace this instance computes in: per instance where ``device=`` set one."""
        return getattr(self, "_ops", None) or self.OPS

    def compile_for(self, requirements: Mapping[str, ChannelRequirements]) -> Model:
        """Adopt the negotiated grids, unless the output was declared on a fixed one."""
        return self if self.output.fixed_grid else super().compile_for(requirements)

    def _flux(self, grid: Any, context: Mapping[str, Any]) -> Any:
        return self.foreign(grid, context)

    def describe(self) -> Mapping[str, Any] | None:
        """Configuration beyond the callable, whose identity provenance reads for itself."""
        return {"fixed_grid": bool(self.output.fixed_grid)}
