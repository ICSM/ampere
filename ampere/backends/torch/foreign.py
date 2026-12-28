"""The foreign function on torch (W8.0).

A :class:`torch.autograd.Function` carries the call, its ``vmap`` rule hands the
whole stack of parameter vectors to the host in **one** crossing
(:class:`~ampere.core.foreign.ForeignFunction` then loops, or passes the stack
to a vectorised callable), and its ``backward`` carries the declared Jacobian or
says by name that there is none.

**The cost.** On an accelerator the arguments are copied to the host and the
result back, and the device waits for the callable. That is worth it when the
rest of the density (a GP solve, say) is what the device is for.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any, ClassVar

import numpy as np
import torch

from ampere.core.foreign import Crossing, ForeignDerivativeError
from ampere.core.foreign import ForeignFunction as _CoreForeignFunction

from ._config import BACKEND, DEFAULT_DTYPE

__all__ = ["ForeignFunction"]


def _host(tensor: torch.Tensor) -> np.ndarray:
    return tensor.detach().cpu().numpy()


def _ranks(levels: int, tensors: tuple[torch.Tensor, ...]) -> tuple[int, ...]:
    return tuple(tensor.ndim - levels for tensor in tensors)


def _lead(tensor: torch.Tensor, dim: int | None) -> torch.Tensor:
    """*tensor* with one more leading axis: the mapped one, or one of length one."""
    return tensor.unsqueeze(0) if dim is None else tensor.movedim(dim, 0)


class _Jacobian(torch.autograd.Function):
    """``(function, levels, active, output, grid, *values)`` -> one tensor per active value."""

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        function: Any, levels: int, active: tuple[bool, ...], output: torch.Tensor, *rest: Any
    ) -> tuple[torch.Tensor, ...]:
        # A float32 output was rounded on its way in. A difference taken against
        # it would divide that rounding by the step, so the host recomputes it.
        base = _host(output) if output.dtype == torch.float64 else None
        found = function.host_jacobian(
            _ranks(levels, rest), active, base, *(_host(t) for t in rest)
        )
        return tuple(torch.as_tensor(a, dtype=output.dtype, device=output.device) for a in found)

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        ctx.function = inputs[0]

    @staticmethod
    def vmap(  # pyrefly: ignore[bad-override]
        info: Any, in_dims: Any, function: Any, levels: int, active: Any, *tensors: Any
    ) -> tuple[Any, Any]:
        moved = [_lead(t, d) for t, d in zip(tensors, in_dims[3:], strict=True)]
        found = _Jacobian.apply(function, levels + 1, active, *moved)
        return found, (0,) * len(found)

    @staticmethod
    def backward(ctx: Any, *cotangents: Any) -> Any:  # pyrefly: ignore[bad-override]
        raise ForeignDerivativeError(ctx.function.no_second_derivative())


class _Call(torch.autograd.Function):
    """``(function, crossing, levels, grid, *values) -> output``.

    *crossing* is what the caller's side noted before the values were cast. *levels*
    counts the leading batch axes every tensor already carries, one per surrounding
    ``torch.func.vmap``, so a nested map recurses through the same rule.
    """

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        function: Any, crossing: Crossing, levels: int, *tensors: Any
    ) -> torch.Tensor:
        grid = tensors[0]
        ranks = _ranks(levels, tensors)
        result = function.host_values(ranks, *(_host(t) for t in tensors), crossing=crossing)
        return torch.as_tensor(result, dtype=grid.dtype, device=grid.device)

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        ctx.function, ctx.levels = inputs[0], inputs[2]
        ctx.save_for_backward(output, *inputs[3:])

    @staticmethod
    def vmap(  # pyrefly: ignore[bad-override]
        info: Any, in_dims: Any, function: Any, crossing: Any, levels: int, *tensors: Any
    ) -> tuple[Any, int]:
        moved = [_lead(t, d) for t, d in zip(tensors, in_dims[3:], strict=True)]
        return _Call.apply(function, crossing, levels + 1, *moved), 0

    @staticmethod
    def backward(ctx: Any, cotangent: Any) -> Any:  # pyrefly: ignore[bad-override]
        function, levels = ctx.function, ctx.levels
        output, grid, *values = ctx.saved_tensors
        if ctx.needs_input_grad[3]:
            raise ForeignDerivativeError(function.no_grid_derivative())
        active = tuple(ctx.needs_input_grad[4:])
        gradients: list[Any] = [None] * (4 + len(values))
        if not any(active):
            return tuple(gradients)
        if function.jacobian is None:
            raise ForeignDerivativeError(function.no_jacobian())
        slopes = iter(_Jacobian.apply(function, levels, active, output, grid, *values))
        lead = tuple(output.shape[:levels])
        size = math.prod(output.shape[levels:])
        for index, (value, wanted) in enumerate(zip(values, active, strict=True)):
            if not wanted:
                continue
            event = tuple(value.shape[levels:])
            matrix = next(slopes).reshape((*lead, size, math.prod(event)))
            product = (cotangent.reshape((*lead, 1, size)) @ matrix).reshape((*lead, *event))
            # A value shared across a mapped axis collects every row's share.
            gradients[4 + index] = product.sum_to_size(value.shape)
        return tuple(gradients)


class ForeignFunction(_CoreForeignFunction):
    """:class:`ampere.core.ForeignFunction` inside a torch computation.

    The same declaration, called with and returning tensors on the grid's dtype
    (float64 for an integer grid) and device, under ``torch.func.vmap`` and
    (with a declared Jacobian) autograd. ``DIFFERENTIABLE`` is ``True`` on an
    instance that declares one, or ``fixed_arguments=True``.

    In a float32 problem the values and the gradient are rounded to float32, but
    a finite difference is taken on the host in float64, at one extra call.
    """

    BACKEND: ClassVar[str] = BACKEND

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        differentiable = self.jacobian is not None or self.fixed_arguments
        object.__setattr__(self, "DIFFERENTIABLE", differentiable)

    def __call__(self, grid: Any, values: Mapping[str, Any]) -> Any:
        points = (
            grid if isinstance(grid, torch.Tensor) else torch.as_tensor(grid, dtype=DEFAULT_DTYPE)
        )
        if not points.is_floating_point():
            points = points.to(DEFAULT_DTYPE)
        passed = self._select(values)
        tensors = [
            torch.as_tensor(value, dtype=points.dtype, device=points.device) for value in passed
        ]
        return _Call.apply(self, self.crossing(passed), 0, points, *tensors)
