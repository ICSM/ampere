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
* **A transform runs on one thread unless the user asks for more**
  (:func:`transform_threads`), whatever ``OMP_NUM_THREADS`` says. finufft's own
  choice is every core, and on a machine that is doing anything else its threads
  wait for one another: a transform of 10 000 points that takes 0.7 ms on one
  thread took 36 ms on twelve, measured with half the cores busy. Nor do OpenMP's
  threads survive ``fork``: once a process has run a transform on several, one on
  several in a child it forks waits for ever. One thread uses no pool, so a
  sampler's forked workers are safe, and a forked child is held to one.
"""

from __future__ import annotations

import dataclasses
import importlib
import numbers
import os
import sys
import warnings
from collections.abc import Sequence
from typing import Any

import numpy as np

from .exceptions import LikelihoodError
from .settings import AmpereAssemblyFallbackWarning, AmpereForkedTransformWarning

__all__ = [
    "ASSEMBLIES",
    "ASSEMBLY_THRESHOLD",
    "DEFAULT_THREADS",
    "DIRECT_TABLE_LIMIT",
    "THREADS_VARIABLE",
    "TRANSFORM_TOLERANCE",
    "DefaultThreads",
    "TransformLibrary",
    "check_assembly",
    "check_threads",
    "choose_assembly",
    "finufft_library",
    "installed",
    "real_type2",
    "recorded_threads",
    "transform_coordinates",
    "transform_threads",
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

#: The process-wide choice of threads, for solvers that make none of their own.
THREADS_VARIABLE: str = "AMPERE_NUFFT_THREADS"


class DefaultThreads(int):
    """One thread, because nobody said: the environment may still say otherwise.

    An ``int`` equal to 1, so that is what a reader of the solver sees; a class of
    its own, so that it is not an explicit 1, which the environment cannot change.
    """

    __slots__ = ()


#: The default of ``EquispacedFourierGP(nufft_threads=...)``.
DEFAULT_THREADS: int = DefaultThreads(1)

#: Whether this process was forked from one that may have run a transform on several
#: threads, which nobody can ask the library.
_forked: bool = False

#: Whether this process has itself been given leave to run one.
_threaded: bool = False


def _mark_forked() -> None:
    """In the child of every ``os.fork``, once this module is imported.

    Python's fork server is the exception. It imports the user's main module and
    then only forks workers, so they may use threads, unless that import ran a
    transform on several. It is known by the caller of ``os.fork``.
    """
    global _forked
    caller = sys._getframe(1).f_globals.get("__name__")
    _forked = _forked or _threaded or caller != "multiprocessing.forkserver"


if hasattr(os, "register_at_fork"):  # not on Windows, which has no fork
    os.register_at_fork(after_in_child=_mark_forked)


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


def check_threads(threads: Any, owner: str) -> int | None:
    """*threads* as a solver keeps it, or a refusal naming what is allowed."""
    if threads is None or isinstance(threads, DefaultThreads):
        return threads
    if isinstance(threads, bool) or not isinstance(threads, numbers.Integral) or threads < 1:
        raise LikelihoodError(
            f"{owner} cannot take nufft_threads={threads!r}. It is the number of CPU threads of "
            f"each non-uniform FFT: a whole number of 1 or more (the default is 1), or None to "
            f"leave the number to the library."
        )
    return int(threads)


def _asked_threads(threads: int | None) -> int | None:
    """*threads*, or the environment's count where they were left at the default."""
    if not isinstance(threads, DefaultThreads):
        return threads
    text = os.environ.get(THREADS_VARIABLE)
    if text is None:
        return 1
    word = text.strip()
    if word.lower() in {"", "none"}:
        return None
    if not (word.isascii() and word.isdigit() and int(word) >= 1):
        raise LikelihoodError(
            f"the environment variable {THREADS_VARIABLE} is {text!r}. It is the number of CPU "
            f"threads of each non-uniform FFT: a whole number of 1 or more, or 'none' (or "
            f"nothing) to leave the number to the library. Unset it for one thread."
        )
    return int(word)


def transform_threads(threads: int | None) -> int | None:
    """The thread count to hand the library now; ``None`` hands it none.

    **The one place it is decided**, for every backend: the solver's own
    ``nufft_threads``, or :data:`THREADS_VARIABLE` where that was left at its
    default, or 1. In a forked child it is always 1, with a warning if it was not.
    """
    global _threaded
    asked = _asked_threads(threads)
    if asked == 1:
        return 1
    if not _forked:
        _threaded = True
        return asked
    warnings.warn(
        f"ampere: a non-uniform FFT in a forked process is running on one thread, not on "
        f"{'the number the library would choose' if asked is None else asked}: the library's "
        f"threads do not survive a fork, and the transform could wait for ever. The numbers are "
        f"the same. To use several threads in worker processes, start them with the 'spawn' or "
        f"'forkserver' method; to silence this, leave nufft_threads at its default (and "
        f"{THREADS_VARIABLE} unset).",
        AmpereForkedTransformWarning,
        stacklevel=2,
    )
    return 1


def recorded_threads(threads: int | None) -> int | str | None:
    """What :func:`transform_threads` is asked for, to record: it never raises.

    A run whose problem is too small to transform is not to be lost over a
    variable it never used, so one that is not a count is recorded as it stands.
    """
    try:
        return _asked_threads(threads)
    except LikelihoodError:
        return os.environ[THREADS_VARIABLE]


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


def _call(
    kind: int, coordinates: np.ndarray, *arguments: Any, sign: int, threads: int | None
) -> np.ndarray:
    import finufft

    routine = getattr(finufft, f"nufft{coordinates.shape[0]}d{kind}")
    count = transform_threads(threads)
    options = {} if count is None else {"nthreads": count}
    try:
        return np.asarray(
            routine(
                *coordinates,
                *arguments,
                eps=TRANSFORM_TOLERANCE,
                isign=sign,
                **options,
            )
        )
    except RuntimeError as error:
        raise LikelihoodError(
            f"finufft refused a type-{kind} transform at a tolerance of {TRANSFORM_TOLERANCE:g} "
            f"({error}). Reduce basis_size, or pass assembly='direct'."
        ) from error


def type1(
    coordinates: np.ndarray,
    strengths: np.ndarray,
    shape: Sequence[int],
    *,
    sign: int,
    threads: int | None = DEFAULT_THREADS,
) -> np.ndarray:
    """Points to modes: ``(..., n)`` strengths to ``(..., *shape)``, complex.

    *coordinates* are :func:`transform_coordinates`'s. The order along each axis
    runs over ``-(count // 2) .. count // 2``, *shape*'s entries being odd.
    *threads* is a solver's ``nufft_threads``, here and below.
    """
    block = np.asarray(strengths, dtype=np.complex128)
    leading = block.shape[:-1]
    stacked = np.ascontiguousarray(block.reshape(-1, block.shape[-1]))
    modes = tuple(int(count) for count in shape)
    return _call(1, coordinates, stacked, modes, sign=sign, threads=threads).reshape(
        leading + modes
    )


def type2(
    coordinates: np.ndarray,
    modes: np.ndarray,
    *,
    sign: int,
    threads: int | None = DEFAULT_THREADS,
) -> np.ndarray:
    """Modes to points: ``(..., *shape)`` coefficients to ``(..., n)``, complex."""
    dimensions = coordinates.shape[0]
    block = np.asarray(modes, dtype=np.complex128)
    leading, shape = block.shape[:-dimensions], block.shape[-dimensions:]
    stacked = np.ascontiguousarray(block.reshape((-1, *shape)))
    values = _call(2, coordinates, stacked, sign=sign, threads=threads)
    return values.reshape((*leading, coordinates.shape[1]))


def real_type2(
    coordinates: np.ndarray, modes: np.ndarray, *, threads: int | None = DEFAULT_THREADS
) -> np.ndarray:
    """The real part of :func:`type2` at sign +1, ``(k, *shape)`` to ``(k, n)``.

    A few rows at a time, so a wide block costs its real result and not twice it.
    """
    rows, points = int(modes.shape[0]), int(coordinates.shape[1])
    step = max(1, _OUTPUT_BUDGET // (16 * max(points, 1)))
    values = np.empty((rows, points), dtype=np.float64)
    for start in range(0, rows, step):
        part = slice(start, start + step)
        values[part] = type2(coordinates, modes[part], sign=1, threads=threads).real
    return values
