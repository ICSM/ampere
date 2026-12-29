"""The foreign function on jax (W8.0).

:func:`jax.pure_callback` with ``vmap_method="expand_dims"`` carries the call,
so a ``vmap`` over the density makes **one** host call with the whole stack of
parameter vectors (:class:`~ampere.core.foreign.ForeignFunction` then loops, or
hands the stack to a vectorised callable). A ``jax.custom_jvp`` carries the
derivative, and says no by name when there is none.

**The cost.** Every evaluation leaves the traced computation: on an accelerator
the arguments are copied to the host and the result back, and the device waits
for the callable. That is worth it when the rest of the density (a GP solve,
say) is what the device is for, and not otherwise.
"""

from __future__ import annotations

import functools
from collections.abc import Mapping
from typing import Any, ClassVar

import jax
import jax.numpy as jnp
from jax.custom_derivatives import SymbolicZero

from ampere.core.foreign import Crossing, ForeignDerivativeError
from ampere.core.foreign import ForeignFunction as _CoreForeignFunction

from ._config import BACKEND, require_x64

__all__ = ["ForeignFunction"]


def _ranks(grid: Any, values: tuple[Any, ...]) -> tuple[int, ...]:
    return (grid.ndim, *(value.ndim for value in values))


@functools.partial(jax.custom_jvp, nondiff_argnums=(0, 1))
def _call(function: Any, crossing: Crossing, grid: Any, values: tuple[Any, ...]) -> jax.Array:
    shape = jax.ShapeDtypeStruct(function.output_shape(grid.shape), jnp.float64)
    host = functools.partial(function.host_values, _ranks(grid, values), crossing=crossing)
    return jax.pure_callback(host, shape, grid, *values, vmap_method="expand_dims")


@functools.partial(_call.defjvp, symbolic_zeros=True)
def _call_jvp(
    function: Any, crossing: Crossing, primals: Any, tangents: Any
) -> tuple[jax.Array, Any]:
    (grid, values), (grid_dot, value_dots) = primals, tangents
    output = _call(function, crossing, grid, values)
    if not isinstance(grid_dot, SymbolicZero):
        raise ForeignDerivativeError(function.no_grid_derivative())
    active = tuple(not isinstance(dot, SymbolicZero) for dot in value_dots)
    if not any(active):
        return output, jnp.zeros_like(output)
    if function.jacobian is None:
        raise ForeignDerivativeError(function.no_jacobian())
    slopes = _jacobian(function, active, output, grid, values)
    moving = [dot for dot, wanted in zip(value_dots, active, strict=True) if wanted]
    tangent = jnp.zeros_like(output)
    for slope, dot in zip(slopes, moving, strict=True):
        tangent = tangent + jnp.tensordot(slope, dot, axes=dot.ndim)
    return output, tangent


@functools.partial(jax.custom_jvp, nondiff_argnums=(0, 1))
def _jacobian(
    function: Any, active: tuple[bool, ...], output: Any, grid: Any, values: tuple[Any, ...]
) -> tuple[jax.Array, ...]:
    shapes = tuple(
        jax.ShapeDtypeStruct(output.shape + value.shape, jnp.float64)
        for value, wanted in zip(values, active, strict=True)
        if wanted
    )
    host = functools.partial(function.host_jacobian, _ranks(grid, values), active)
    return jax.pure_callback(host, shapes, output, grid, *values, vmap_method="expand_dims")


@_jacobian.defjvp
def _jacobian_jvp(function: Any, active: Any, primals: Any, tangents: Any) -> Any:
    raise ForeignDerivativeError(function.no_second_derivative())


class ForeignFunction(_CoreForeignFunction):
    """:class:`ampere.core.ForeignFunction` inside a jax computation.

    The same declaration, called with and returning jax arrays, under
    ``jit``, ``vmap`` and (with a declared Jacobian) ``grad``.
    ``DIFFERENTIABLE`` is ``True`` on an instance that declares one, or
    ``fixed_arguments=True``.

    Called outside a trace it runs the callable directly, so its own exception
    reaches the caller; inside one, jax reports it as a runtime error.
    """

    BACKEND: ClassVar[str] = BACKEND

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        require_x64("a jax ForeignFunction")
        super().__init__(*args, **kwargs)
        differentiable = self.jacobian is not None or self.fixed_arguments
        object.__setattr__(self, "DIFFERENTIABLE", differentiable)

    def __call__(self, grid: Any, values: Mapping[str, Any]) -> Any:
        points = jnp.asarray(grid, dtype=jnp.float64)
        passed = self._select(values)
        crossing = self.crossing(passed)
        arrays = tuple(jnp.asarray(v, dtype=jnp.float64) for v in passed)
        if any(isinstance(array, jax.core.Tracer) for array in (points, *arrays)):
            return _call(self, crossing, points, arrays)
        result = self.host_values(_ranks(points, arrays), points, *arrays, crossing=crossing)
        return jax.device_put(jnp.asarray(result, dtype=jnp.float64), points.sharding)
