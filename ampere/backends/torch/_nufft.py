"""The non-uniform FFT on torch: a wrapper of our own over finufft (**W8.37**).

:class:`_Type1` and :class:`_Type2` call ``finufft`` on a CPU and ``cufinufft`` on a
CUDA device, in float64 whatever precision the caller solves in. The transform is
linear in its strengths and each type is the other's adjoint at the opposite sign,
so the backward pass and the forward-mode derivative are **the same two functions
again**: that is what makes the second derivative right. ``pytorch-finufft`` 0.1.0,
the obvious alternative, computes its backward pass outside autograd, and a Hessian
through it comes back wrong with no error (measured at W8.37; the optimisers here
take one).

The points are data. They carry no gradient, and :func:`torch.func.vmap` may map
over the strengths but not over them.

``cufinufft`` is not a dependency: it is looked for on a CUDA device only, and where
it is missing the solver keeps its direct sums (:func:`transform_library`).
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import torch

from ampere.core._nufft import (
    DEFAULT_THREADS,
    TRANSFORM_TOLERANCE,
    TransformLibrary,
    finufft_library,
    installed,
    type1,
    type2,
)
from ampere.core.exceptions import LikelihoodError

__all__ = ["TorchTransforms", "transform_library"]


def transform_library(device: torch.device) -> TransformLibrary:
    """The library that transforms tensors on *device*."""
    if device.type == "cpu":
        return finufft_library()
    module = installed("cufinufft") if device.type == "cuda" else None
    return TransformLibrary(
        name="cufinufft",
        version=None if module is None else str(module.__version__),
        remedy=(
            "install cufinufft (pip install 'cufinufft>=2.6,<3')"
            if device.type == "cuda"
            else f"run on the CPU, since the library has no build for {device.type!r}"
        ),
        refuse=False,
    )


def _execute(
    kind: int,
    points: torch.Tensor,
    block: torch.Tensor,
    shape: tuple[int, ...],
    sign: int,
    threads: int | None,
) -> torch.Tensor:
    """One type-*kind* transform of *block*'s trailing axes, outside autograd."""
    for name, given, needed in (
        ("points", points, torch.float64),
        ("strengths" if kind == 1 else "modes", block, torch.complex128),
    ):
        if given.dtype != needed:
            raise LikelihoodError(
                f"a non-uniform FFT here takes its {name} in {needed}, and was given "
                f"{given.dtype}: convert them first."
            )
    if points.device.type == "cpu":
        coordinates = np.ascontiguousarray(points.detach().numpy())
        values = block.detach().resolve_conj().resolve_neg().numpy()
        if kind == 1:
            return torch.from_numpy(type1(coordinates, values, shape, sign=sign, threads=threads))
        return torch.from_numpy(type2(coordinates, values, sign=sign, threads=threads))

    import cufinufft  # pyrefly: ignore[missing-import] -- optional extra

    trailing = 1 if kind == 1 else len(shape)
    leading = block.shape[: block.ndim - trailing]
    stacked = block.detach().resolve_conj().resolve_neg().reshape(-1, *block.shape[-trailing:])
    routine = getattr(cufinufft, f"nufft{len(shape)}d{kind}")
    axes = [axis.contiguous() for axis in points.detach()]
    modes = (shape,) if kind == 1 else ()
    options = {"eps": TRANSFORM_TOLERANCE, "isign": sign, "gpu_device_id": points.device.index or 0}
    try:
        values = routine(*axes, stacked.contiguous(), *modes, **options)
    except RuntimeError as error:
        raise LikelihoodError(
            f"cufinufft refused a type-{kind} transform at a tolerance of "
            f"{TRANSFORM_TOLERANCE:g} ({error}). Pass assembly='direct'."
        ) from error
    return values.reshape(*leading, *(shape if kind == 1 else (points.shape[1],)))


class _Transform(torch.autograd.Function):
    """What the two types share: the arguments kept, and how a batch is stacked."""

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        del output
        ctx.save_for_backward(inputs[0])
        ctx.save_for_forward(inputs[0])
        ctx.shape, ctx.sign, ctx.threads = inputs[2:5]
        # So that a tangent of the points is None, not zeros, where they have none.
        ctx.set_materialize_grads(False)

    @staticmethod
    def _fixed_points(moved: bool) -> None:
        if moved:
            raise LikelihoodError(
                "a non-uniform FFT here is not differentiable in its points: they are data."
            )

    @staticmethod
    def _batched(function: Any, in_dims: Any, arguments: tuple[Any, ...]) -> tuple[Any, int]:
        points, block, *rest = arguments
        if in_dims[0] is not None:
            raise LikelihoodError(
                "a non-uniform FFT here is taken at one set of points, so torch.func.vmap may map "
                "over the parameters and not over the coordinates."
            )
        return function.apply(points, block.movedim(in_dims[1], 0), *rest), 0


class _Type1(_Transform):
    """``(..., n)`` strengths to ``(..., *shape)`` modes."""

    @staticmethod
    def forward(points: Any, strengths: Any, shape: Any, sign: Any, threads: Any) -> Any:
        return _execute(1, points, strengths, shape, sign, threads)

    @staticmethod
    def backward(ctx: Any, *grads: Any) -> Any:
        _Transform._fixed_points(ctx.needs_input_grad[0])
        if grads[0] is None:
            return None, None, None, None, None
        (points,) = ctx.saved_tensors
        cotangent = _Type2.apply(points, grads[0], ctx.shape, -ctx.sign, ctx.threads)
        return None, cotangent, None, None, None

    @staticmethod
    def jvp(ctx: Any, *tangents: Any) -> Any:
        _Transform._fixed_points(tangents[0] is not None)
        (points,) = ctx.saved_tensors
        return _Type1.apply(points, tangents[1], ctx.shape, ctx.sign, ctx.threads)

    @staticmethod
    def vmap(info: Any, in_dims: Any, *arguments: Any) -> Any:
        del info
        return _Transform._batched(_Type1, in_dims, arguments)


class _Type2(_Transform):
    """``(..., *shape)`` modes to ``(..., n)`` values."""

    @staticmethod
    def forward(points: Any, modes: Any, shape: Any, sign: Any, threads: Any) -> Any:
        return _execute(2, points, modes, shape, sign, threads)

    @staticmethod
    def backward(ctx: Any, *grads: Any) -> Any:
        _Transform._fixed_points(ctx.needs_input_grad[0])
        if grads[0] is None:
            return None, None, None, None, None
        (points,) = ctx.saved_tensors
        cotangent = _Type1.apply(points, grads[0], ctx.shape, -ctx.sign, ctx.threads)
        return None, cotangent, None, None, None

    @staticmethod
    def jvp(ctx: Any, *tangents: Any) -> Any:
        _Transform._fixed_points(tangents[0] is not None)
        (points,) = ctx.saved_tensors
        return _Type2.apply(points, tangents[1], ctx.shape, ctx.sign, ctx.threads)

    @staticmethod
    def vmap(info: Any, in_dims: Any, *arguments: Any) -> Any:
        del info
        return _Transform._batched(_Type2, in_dims, arguments)


class TorchTransforms:
    """Both types at one set of points, in real arithmetic at each end.

    *coordinates* are :func:`ampere.core._nufft.transform_coordinates`'s, which has
    found them finite. Results come back in *dtype*, the solver's; the transform
    itself is always in float64. *threads* is the solver's ``nufft_threads``, read at
    each transform, those of a backward pass included; a CUDA device ignores it.
    """

    def __init__(
        self,
        coordinates: np.ndarray,
        dtype: torch.dtype,
        device: torch.device,
        threads: int | None = DEFAULT_THREADS,
    ) -> None:
        self._points = torch.as_tensor(coordinates, dtype=torch.float64, device=device)
        self._dtype = dtype
        self._threads = threads

    def moments(
        self, weights: torch.Tensor, shape: Sequence[int]
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """``sum_p w_p cos`` and ``sin`` of the phase at every order of *shape*, flat."""
        real = weights.to(torch.float64)
        strengths = torch.complex(real, torch.zeros_like(real))
        counts = tuple(int(n) for n in shape)
        modes = _Type1.apply(self._points, strengths, counts, 1, self._threads).reshape(-1)
        return modes.real.to(self._dtype), modes.imag.to(self._dtype)

    def evaluate(
        self, real: torch.Tensor, imaginary: torch.Tensor, shape: Sequence[int]
    ) -> torch.Tensor:
        """The real part of the Fourier sum of flat coefficients, ``(n,)``; or ``(n, k)``."""
        counts = tuple(int(n) for n in shape)
        modes = torch.complex(real.to(torch.float64), imaginary.to(torch.float64))
        columns = modes.movedim(0, -1).reshape(*modes.shape[1:], *counts)
        values = _Type2.apply(self._points, columns, counts, 1, self._threads)
        return values.real.movedim(-1, 0).to(self._dtype)
