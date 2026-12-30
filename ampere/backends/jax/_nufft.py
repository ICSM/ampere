"""The non-uniform FFT on jax: ``jax-finufft``, and when it can be used (**W8.37**).

``jax-finufft`` gives finufft jax's derivatives, ``jit`` and a ``vmap`` that stacks
the strengths into one call over one set of points. What it does not give is a
wheel for Windows, or one with CUDA in it: on an accelerator it has to be built
from source. :func:`transform_library` answers for the device a solver is on.

The coordinates are numpy arrays that :func:`ampere.core._nufft.transform_coordinates`
has rescaled and found finite. They are constants of a trace, so that check runs
once, when the trace is made, and nothing traced can bring a new one in.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import jax
import jax.numpy as jnp
import numpy as np

from ampere.core._nufft import (
    DEFAULT_THREADS,
    TRANSFORM_TOLERANCE,
    TransformLibrary,
    installed,
    transform_threads,
)

__all__ = ["JaxTransforms", "transform_library"]


def transform_library(platform: str) -> TransformLibrary:
    """``jax-finufft`` for arrays on *platform* (``"cpu"``, ``"gpu"``, ...)."""
    module = installed("jax_finufft")
    version = None if module is None else str(module.__version__)
    if platform == "cpu":
        return TransformLibrary(
            name="jax-finufft",
            version=version,
            remedy=(
                "install jax-finufft (pip install 'ampere-astro[jax]' brings it, except on "
                "Windows, for which it has no wheel: use WSL there, or the torch backend)"
            ),
        )
    lowering = installed("jax_finufft.lowering")
    if platform not in {"gpu", "cuda"} or getattr(lowering, "jax_finufft_gpu", None) is None:
        version = None  # installed, perhaps, but with nothing for this device in it
    return TransformLibrary(
        name="jax-finufft",
        version=version,
        remedy=(
            "build jax-finufft from source for it (CMAKE_ARGS=-DJAX_FINUFFT_USE_CUDA=ON "
            "pip install --no-binary jax-finufft jax-finufft)"
        ),
        refuse=False,
    )


class JaxTransforms:
    """Both types at one set of points, in real arithmetic at each end.

    *threads* is the solver's ``nufft_threads``. It is an option of the call and not
    an array, so a compiled function keeps the count it was traced with.
    """

    def __init__(
        self, coordinates: np.ndarray, ops: Any, threads: int | None = DEFAULT_THREADS
    ) -> None:
        self._points = tuple(ops.scalar(axis) for axis in coordinates)
        self._threads = threads

    def moments(self, weights: jax.Array, shape: Sequence[int]) -> tuple[jax.Array, jax.Array]:
        """``sum_p w_p cos`` and ``sin`` of the phase at every order of *shape*, flat."""
        import jax_finufft

        modes = jax_finufft.nufft1(
            tuple(int(count) for count in shape),
            jnp.asarray(weights, dtype=jnp.complex128),
            *self._points,
            iflag=1,
            eps=TRANSFORM_TOLERANCE,
            opts=_options(self._threads),
        ).reshape(-1)
        return modes.real, modes.imag

    def evaluate(self, real: jax.Array, imaginary: jax.Array, shape: Sequence[int]) -> jax.Array:
        """The real part of the Fourier sum of flat coefficients, ``(n,)``; or ``(n, k)``."""
        import jax_finufft

        modes = jax.lax.complex(real, imaginary)
        columns = modes.T.reshape((*modes.shape[1:], *(int(count) for count in shape)))
        values = jax_finufft.nufft2(
            columns,
            *self._points,
            iflag=1,
            eps=TRANSFORM_TOLERANCE,
            opts=_options(self._threads),
        )
        return values.real.T


def _options(threads: int | None) -> Any:
    from jax_finufft.options import Opts

    count = transform_threads(threads)
    return Opts() if count is None else Opts(nthreads=count)
