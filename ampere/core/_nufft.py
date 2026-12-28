r"""The non-uniform FFT behind :class:`~ampere.core.EquispacedFourierGP` (**W8.37**).

Every sum that solver takes over the data is a Fourier sum at integer orders
:math:`\mathbf j` of rescaled coordinates
:math:`x'_{pa} = h_a (x_{pa} - c_a)`, with :math:`h` the grid's spacing and
:math:`c` its centre. The two directions are finufft's two types:

.. math::
    \text{type 1:}\quad F[\mathbf j] = \sum_p s_p\,
        e^{\pm i\,\mathbf j\cdot\mathbf x'_p},
    \qquad
    \text{type 2:}\quad f(\mathbf x) = \sum_{\mathbf j} F[\mathbf j]\,
        e^{\pm i\,\mathbf j\cdot\mathbf x'} ,

both in ``O(N + m log m)`` where the direct sums take ``O(N m)`` or more.

This module holds what the three backends share: the two constants of the rule
that chooses a path, the choice itself, the rescaling with its finiteness check,
and the library's calls on numpy arrays. The torch wrapper is
``ampere.backends.torch._nufft`` and jax's is ``ampere.backends.jax._nufft``.

**Two hazards of the library are guarded here, and nowhere else.**

* A coordinate that is not finite *aborts the process* inside finufft ("double
  free or corruption") rather than raising. Every coordinate reaches the library
  through :func:`transform_coordinates`, which refuses it first.
* **Every transform runs on one thread** (:data:`THREADS`), whatever
  ``OMP_NUM_THREADS`` says. finufft's own choice is every core, and on a machine
  that is doing anything else its threads wait for one another: a transform of
  10 000 points that takes 0.7 ms on one thread took 36 ms on twelve, measured with
  half the cores busy. An idle machine gives back a factor of two to four, from
  about 100 000 points up. Nor do OpenMP's threads survive ``fork``, where a second
  parallel transform waits for ever; one thread uses no pool, so a sampler's
  forked workers are safe.
"""

from __future__ import annotations

import dataclasses
import importlib
import warnings
from collections.abc import Sequence
from typing import Any

import numpy as np

from .exceptions import LikelihoodError
from .settings import AmpereAssemblyFallbackWarning

__all__ = [
    "ASSEMBLIES",
    "ASSEMBLY_THRESHOLD",
    "DIRECT_TABLE_LIMIT",
    "THREADS",
    "TRANSFORM_TOLERANCE",
    "TransformLibrary",
    "check_assembly",
    "choose_assembly",
    "finufft_library",
    "installed",
    "real_type2",
    "transform_coordinates",
    "type1",
    "type2",
]

#: The spellings of ``EquispacedFourierGP(assembly=...)``.
ASSEMBLIES: tuple[str, ...] = ("auto", "direct", "nufft")

#: ``assembly="auto"`` takes the transform from this many points up.
#: **Provisional**: it is read off a CPU table (``performance_memo.md`` §10), and
#: is to be set again from the GPU's. One number for every backend, so that a
#: problem takes the same path on each.
ASSEMBLY_THRESHOLD: int = 10_000

#: The accuracy asked of every transform, relative to the sum of the strengths'
#: magnitudes. Fixed, not a setting: at 1e-9 the backends no longer agree to the
#: conformance battery's tolerance, and since the value is in no hash, two runs
#: that share one must not differ by more than the backends already do.
TRANSFORM_TOLERANCE: float = 1e-12

#: The largest cosine and sine tables, in bytes, that ``"auto"`` will build on a
#: CPU above the threshold because the library is missing.
DIRECT_TABLE_LIMIT: int = 500_000_000

#: How many bytes of complex output one type-2 call may hold in numpy.
_OUTPUT_BUDGET: int = 256 * 1024 * 1024

#: The threads of every CPU transform; the module docstring says why it is one. Every
#: backend reads it here, at each call (jax: at each trace).
THREADS: int = 1


# ---------------------------------------------------------------------------
# Which path
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class TransformLibrary:
    """The library one backend takes its transforms from, on one device.

    Attributes
    ----------
    name
        The distribution's name, as provenance records it.
    version
        The installed version, or ``None`` where it cannot be used.
    remedy
        What to do about its absence, as an imperative clause.
    refuse
        Whether ``"auto"`` stops at :data:`DIRECT_TABLE_LIMIT` without it. True
        on a CPU; on an accelerator the direct sums are dense matrix products,
        which suit it, so there the warning is enough.
    """

    name: str
    version: str | None
    remedy: str
    refuse: bool = True


def installed(module: str) -> Any | None:
    """*module*, imported, or ``None`` where it is absent or does not load."""
    try:
        return importlib.import_module(module)
    except (ImportError, OSError):  # OSError: the shared library would not load
        return None


def finufft_library() -> TransformLibrary:
    """``finufft`` itself, which the reference and torch backends call on a CPU."""
    module = installed("finufft")
    return TransformLibrary(
        name="finufft",
        version=None if module is None else str(module.__version__),
        remedy="install finufft, which ampere-astro depends on (pip install 'finufft>=2.6,<3')",
    )


def check_assembly(assembly: Any, owner: str) -> str:
    """*assembly*, or a refusal naming the three spellings."""
    if not isinstance(assembly, str) or assembly not in ASSEMBLIES:
        raise LikelihoodError(
            f"{owner} has no assembly {assembly!r}. The three choices are 'auto' (the default: "
            f"a non-uniform FFT from {ASSEMBLY_THRESHOLD} points up, direct sums below), "
            f"'direct' and 'nufft'."
        )
    return assembly


def choose_assembly(
    assembly: str,
    rows: int,
    counts: Sequence[int],
    library: Any,
    *,
    owner: str,
    tables: bool = True,
    announce: bool = True,
) -> str:
    """``"direct"`` or ``"nufft"``, for a sum over *rows* points.

    *library* is a callable returning the :class:`TransformLibrary`, called only
    when the answer depends on it, so that a small problem never imports one.
    *tables* says that the direct path would hold its per-axis tables for every
    point at once, which is what :data:`DIRECT_TABLE_LIMIT` bounds; a direct
    path that works in chunks does not. *announce* is false for a caller that
    records the choice and does not act on it.
    """
    if assembly == "direct" or (assembly == "auto" and rows < ASSEMBLY_THRESHOLD):
        return "direct"
    if len(counts) > 3:  # the library's limit
        if assembly == "auto":
            return "direct"
        raise LikelihoodError(
            f"{owner}(assembly='nufft') takes one to three axes, and this kernel selects "
            f"{len(counts)}. Leave assembly='auto', which uses direct sums there."
        )
    found: TransformLibrary = library()
    if found.version is not None:
        return "nufft"
    if assembly == "nufft":
        raise LikelihoodError(
            f"{owner}(assembly='nufft') needs {found.name}, which is not usable here: "
            f"{found.remedy}, or leave assembly='auto' or 'direct' to use direct sums."
        )
    size = 16 * rows * sum(int(count) for count in counts)
    if tables and found.refuse and size > DIRECT_TABLE_LIMIT:
        raise LikelihoodError(
            f"{owner} would need {size / 1e9:.1f} GB of cosine and sine tables to assemble its "
            f"normal matrix from {rows} points by direct sums, because {found.name} is not usable "
            f"here: {found.remedy}. To take the direct sums at that size all the same, ask for "
            f"them by name with {owner}(assembly='direct')."
        )
    if not announce:
        return "direct"
    warnings.warn(
        f"ampere: {owner} is using direct sums for {rows} points, because {found.name} is not "
        f"usable here. The numbers are the same; a non-uniform FFT would be several times "
        f"faster from about {ASSEMBLY_THRESHOLD} points up, and take less memory. To get it, "
        f"{found.remedy}; to silence this, pass {owner}(assembly='direct').",
        AmpereAssemblyFallbackWarning,
        stacklevel=2,
    )
    return "direct"


# ---------------------------------------------------------------------------
# The calls
# ---------------------------------------------------------------------------


def transform_coordinates(
    points: np.ndarray, centre: np.ndarray, spacing: np.ndarray
) -> np.ndarray:
    """:math:`h_a (x_{pa} - c_a)`, as contiguous ``(d, n)`` float64, all finite.

    **The one way coordinates reach the library**, because it is where they are
    checked; see the module docstring.
    """
    block = np.asarray(points, dtype=np.float64)
    with np.errstate(over="ignore", invalid="ignore"):
        scaled = np.ascontiguousarray(((block - centre[None, :]) * spacing[None, :]).T)
    if not np.all(np.isfinite(scaled)):
        raise LikelihoodError(
            "the coordinates of an equispaced-Fourier transform must be finite, and "
            f"{int(np.sum(~np.all(np.isfinite(scaled), axis=0)))} of {scaled.shape[1]} are not. "
            "The non-uniform FFT library ends the process on such a value, so it is refused here."
        )
    return scaled


def _call(kind: int, coordinates: np.ndarray, *arguments: Any, sign: int) -> np.ndarray:
    import finufft

    routine = getattr(finufft, f"nufft{coordinates.shape[0]}d{kind}")
    try:
        return np.asarray(
            routine(
                *coordinates,
                *arguments,
                eps=TRANSFORM_TOLERANCE,
                isign=sign,
                nthreads=THREADS,
            )
        )
    except RuntimeError as error:
        raise LikelihoodError(
            f"finufft refused a type-{kind} transform at a tolerance of {TRANSFORM_TOLERANCE:g} "
            f"({error}). Reduce basis_size, or pass assembly='direct'."
        ) from error


def type1(
    coordinates: np.ndarray, strengths: np.ndarray, shape: Sequence[int], *, sign: int
) -> np.ndarray:
    """Points to modes: ``(..., n)`` strengths to ``(..., *shape)``, complex.

    *coordinates* are :func:`transform_coordinates`'s. The order along each axis
    runs over ``-(count // 2) .. count // 2``, *shape*'s entries being odd.
    """
    block = np.asarray(strengths, dtype=np.complex128)
    leading = block.shape[:-1]
    stacked = np.ascontiguousarray(block.reshape(-1, block.shape[-1]))
    modes = tuple(int(count) for count in shape)
    return _call(1, coordinates, stacked, modes, sign=sign).reshape(leading + modes)


def type2(coordinates: np.ndarray, modes: np.ndarray, *, sign: int) -> np.ndarray:
    """Modes to points: ``(..., *shape)`` coefficients to ``(..., n)``, complex."""
    dimensions = coordinates.shape[0]
    block = np.asarray(modes, dtype=np.complex128)
    leading, shape = block.shape[:-dimensions], block.shape[-dimensions:]
    stacked = np.ascontiguousarray(block.reshape((-1, *shape)))
    return _call(2, coordinates, stacked, sign=sign).reshape((*leading, coordinates.shape[1]))


def real_type2(coordinates: np.ndarray, modes: np.ndarray) -> np.ndarray:
    """The real part of :func:`type2` at sign +1, ``(k, *shape)`` to ``(k, n)``.

    A few rows at a time, so a wide block costs its real result and not twice it.
    """
    rows, points = int(modes.shape[0]), int(coordinates.shape[1])
    step = max(1, _OUTPUT_BUDGET // (16 * max(points, 1)))
    values = np.empty((rows, points), dtype=np.float64)
    for start in range(0, rows, step):
        part = slice(start, start + step)
        values[part] = type2(coordinates, modes[part], sign=1).real
    return values
