"""A foreign function's calls over a pool of workers (W8.22).

:class:`~ampere.core.ForeignFunction` makes one call of its routine for each row: a
parameter set of a batched density, or a point of a finite difference. This module is what
maps those rows over an :class:`~ampere.core.Executor`. Three things are kept as they are in
the loop that it replaces: the order of the rows, whatever order they finish in; the
floating-point state that a routine runs under; and what an exception does. A row that never
comes back is an error, never a number.

Everything about *what is differentiated*, the hold on fixed arguments included, is settled
on the calling thread before any row gets here (``lowering.md`` §8.1). What a routine calls
from inside a row is out of the hold's reach, so a function that would need it there is noted
(:func:`unheld`), sent back with the row and refused by name.
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import contextvars
import ctypes
import functools
import os
import pickle
import platform
import threading
import warnings
import weakref
from collections.abc import Callable, Iterator, Mapping, Sequence
from typing import Any, NamedTuple

import numpy as np

from .exceptions import TransformationError
from .simulate import ExecutionFailure, Executor, ProcessExecutor, ThreadExecutor

__all__ = [
    "PROCESS_POOLS",
    "ForeignCallLostError",
    "Owner",
    "RoutineCall",
    "Unheld",
    "checked_executor",
    "executor_record",
    "left_behind",
    "map_rows",
    "owner_of",
    "unheld",
    "warn_mode_unknown",
]

#: Executors whose workers are other processes.
PROCESS_POOLS = (ProcessExecutor, concurrent.futures.ProcessPoolExecutor)


class ForeignCallLostError(TransformationError):
    """A foreign function's ``executor=`` gave no result for one of its calls.

    A worker that died or ran out of time, or an executor that returned something else. The
    evaluation stops: without that row a density or a slope would be missing or wrong. It is
    not an exception of the routine's own, so ``failures=`` does not cover it.
    """


class Unheld(NamedTuple):
    """A foreign function that a row called, and whose arguments are to be held to one value."""

    said: str
    #: Whether by its own ``fixed_arguments=True``, and not only where a gradient is asked for.
    declared: bool


class _Row(NamedTuple):
    """What a worker sends back. The number says whose it is, whatever the executor did."""

    number: int
    #: Whether the routine raised one of its ``failures=``.
    failed: bool
    value: Any = None
    #: What the routine called that could not be held where it ran.
    unheld: tuple[Unheld, ...] = ()


#: What the row under way on this thread has called so far.
_ROW: contextvars.ContextVar[list[Unheld] | None] = contextvars.ContextVar(
    "ampere_pooled_row", default=None
)
#: The same in a worker process, for the threads that the routine starts there too.
_AWAY: list[list[Unheld]] = []


def unheld() -> list[Unheld] | None:
    """Where to note a function that is to be held, inside a row; ``None`` outside one."""
    here = _ROW.get()
    return _AWAY[-1] if here is None and _AWAY else here


@contextlib.contextmanager
def _noting(away: bool) -> Iterator[list[Unheld]]:
    found: list[Unheld] = []
    token = _ROW.set(found)
    if away:
        _AWAY.append(found)
    try:
        yield found
    finally:
        _ROW.reset(token)
        if away:  # by identity: two empty lists are equal
            _AWAY[:] = [other for other in _AWAY if other is not found]


# -- the floating-point state of a call ---------------------------------------
#
# numpy's error handling belongs to a thread, and so does the processor's own mode. The second
# is not a fine point: XLA flushes subnormal numbers to zero on the thread that calls back from
# a compiled function, and np.log(np.exp(-720.0)) is -inf there and -720 in another process.
# A slope whose two ends were computed under the two modes can be finite and wrong.
#
# A thread, or a forked process, that is *created* while such a callback runs is born with its
# mode, and that is then the state it is left in. The two executors of ampere's own do not leave
# one behind: ThreadExecutor's threads end with the map, ProcessExecutor's come of a clean server.


@functools.cache
def _fenv() -> tuple[Any, Any] | None:
    """C's own ``fegetenv`` and ``fesetenv``, where there are any."""
    try:
        library = ctypes.CDLL(None)
        return library.fegetenv, library.fesetenv
    except (OSError, AttributeError, TypeError):  # pragma: no cover - not POSIX
        return None


_SAID_UNKNOWN: list[bool] = []


def warn_mode_unknown(name: str) -> None:
    """Say, once, that a worker process may not round as a compiled jax callback does."""
    if _SAID_UNKNOWN or _processor_mode() is not None:
        return
    _SAID_UNKNOWN.append(True)
    warnings.warn(
        f"ampere: the C library here does not say how the processor treats numbers below 1e-308. "
        f"jax sets them to zero where it calls the foreign function {name!r}, and the worker "
        f"processes of its executor= do not. If the routine computes with such numbers, its values "
        f"and slopes may differ from those without the executor: compare them, or use none.",
        UserWarning,
        stacklevel=4,
    )


def _processor_mode() -> bytes | None:
    calls = _fenv()
    if calls is None:  # pragma: no cover - not POSIX
        return None
    state = ctypes.create_string_buffer(256)  # fenv_t is 32 bytes at the most
    return state.raw if calls[0](state) == 0 else None


def _set_processor_mode(state: bytes | None) -> None:
    calls = _fenv()
    if calls is not None and state is not None:
        calls[1](ctypes.create_string_buffer(state, len(state)))


class _FloatingPoint(NamedTuple):
    """What the calling thread computes under."""

    errors: dict[str, Any]
    mode: bytes | None
    machine: tuple[str, str]

    @classmethod
    def here(cls) -> _FloatingPoint:
        return cls(dict(np.geterr()), _processor_mode(), (platform.system(), platform.machine()))

    @contextlib.contextmanager
    def restored(self) -> Iterator[None]:
        """Compute under it, on whatever thread this is, and leave that thread as it was."""
        own = _processor_mode()
        same = self.machine == (platform.system(), platform.machine())
        with np.errstate(**self.errors):
            _set_processor_mode(self.mode if same else None)
            try:
                yield
            finally:
                _set_processor_mode(own)


# -- one call, wherever it is made --------------------------------------------


def packed(name: str, *parts: Any) -> bytes:
    """*parts* pickled for a worker process, or an error that names the function."""
    try:
        return pickle.dumps(parts, protocol=pickle.HIGHEST_PROTOCOL)
    except Exception as error:
        raise TransformationError(
            f"the foreign function {name!r} cannot be sent to the worker processes of its "
            f"executor=: {error}. The routine, a jacobian= of yours and the exceptions in "
            f"failures= are pickled, so define each at the top level of a module: not a lambda, "
            f"not inside another function, and not a ctypes entry point itself but a Python "
            f"function that calls it."
        ) from error


@functools.lru_cache(maxsize=4)
def _unpacked(name: str, sent: bytes) -> tuple[Any, ...]:
    try:
        return pickle.loads(sent)
    except Exception as error:
        raise TransformationError(
            f"the foreign function {name!r} could not be loaded in a worker process: "
            f"{type(error).__name__}: {error}. A worker imports it by its module's name, which "
            f"one typed in a notebook or at a prompt does not have. Put it in a module of its own."
        ) from None


def _owned(raw: Any) -> np.ndarray:
    """A copy, unit and all: a routine may hand back the same memory at its next call."""
    return np.array(raw, copy=True, subok=True)


def _hollow(array: np.ndarray, away: bool) -> np.ndarray:
    """An array of objects without them, for a process: it is refused for what it is, by name.

    What it holds, a generator say, might not pickle, and the pool's own error names nothing.
    """
    return np.empty(array.shape, dtype=object) if away and array.dtype.hasobject else array


class RoutineCall:
    """One routine as a worker calls it, on an item ``(number, grid, arguments)``.

    A thread uses the routine itself. A process is sent it pickled, once for each map and not
    once for each row, and says by name what it could not load.

    Parameters
    ----------
    name
        What messages call the routine.
    fn, failures
        The routine, and the exceptions that make a failed row of it.
    entries
        For a Jacobian, the arguments whose entries are wanted from its mapping.
    """

    def __init__(
        self,
        name: str,
        fn: Callable[..., Any],
        failures: tuple[type[Exception], ...],
        entries: tuple[str, ...] | None = None,
    ) -> None:
        self._name = name
        self._parts: tuple[Any, ...] | None = (fn, failures)
        self._entries = entries
        self._computing = _FloatingPoint.here()
        self._sent: bytes | None = None

    def __getstate__(self) -> dict[str, Any]:
        if self._sent is None:
            assert self._parts is not None
            self._sent = packed(self._name, *self._parts)
        return {**self.__dict__, "_parts": None}

    def __call__(self, item: tuple[int, np.ndarray, dict[str, Any]]) -> _Row:
        number, grid, arguments = item
        away = self._parts is None
        fn, failures = _unpacked(self._name, self._sent or b"") if away else self._parts or ()
        with _noting(away) as found:
            try:
                with self._computing.restored():
                    raw = fn(grid.copy(), **arguments)
            except failures:
                return _Row(number, True, None, tuple(found))
            except Exception as error:
                if away and not _travels(error):
                    raise TransformationError(
                        f"the foreign callable {self._name!r} raised {type(error).__name__} in a "
                        f"worker process: {error}"
                    ) from None
                raise
            return _Row(number, False, self._result(raw, away), tuple(found))

    def _result(self, raw: Any, away: bool) -> Any:
        if self._entries is None:
            return _hollow(_owned(raw), away)
        if isinstance(raw, Mapping):
            return {key: self._entry(raw[key], key, away) for key in raw}
        if away and not _travels(raw):
            raise TransformationError(
                f"the foreign Jacobian of {self._name!r} returned a {type(raw).__name__}; "
                f"expected a mapping from each argument to its slope."
            )
        return raw

    def _entry(self, value: Any, key: Any, away: bool) -> Any:
        if self._entries is None or key not in self._entries:
            return None
        entry = _owned(value)
        if not (away and entry.dtype.hasobject):
            return entry
        try:
            return np.asarray(entry, dtype=np.float64)
        except (TypeError, ValueError) as error:
            raise TransformationError(
                f"the foreign Jacobian's entry for {key!r} is not made of numbers: {error}."
            ) from None


def executor_record(executor: Executor) -> dict[str, Any]:
    """The class of *executor*, and its number of workers if it is ampere's and was given one.

    A pool of another library is asked nothing: what it would say is in its private attributes.
    """
    kind = type(executor)
    record: dict[str, Any] = {"executor": f"{kind.__module__}.{kind.__qualname__}"}
    if isinstance(executor, (ThreadExecutor, ProcessExecutor)) and executor.max_workers:
        record["executor_workers"] = int(executor.max_workers)
    return record


def _travels(thing: Any) -> bool:
    """Whether it survives a pickle. One that does not makes a pool take its worker for dead."""
    try:
        return type(pickle.loads(pickle.dumps(thing))) is type(thing)
    except Exception:
        return False


# -- the map ------------------------------------------------------------------


class Owner(NamedTuple):
    """The process an executor belongs to, and the lock on it."""

    process: int
    lock: threading.Lock


_OWNERS: weakref.WeakKeyDictionary[Any, Owner] = weakref.WeakKeyDictionary()
_OWNERS_LOCK = threading.Lock()


def owner_of(executor: Executor) -> Owner:
    """One for each executor, whatever functions share it, and kept through a fork."""
    new = Owner(os.getpid(), threading.Lock())
    with _OWNERS_LOCK:
        try:
            return _OWNERS.setdefault(executor, new)
        except TypeError:  # no weak reference to it, as to a SerialExecutor, or no hash
            return new


def checked_executor(executor: Any, name: str, vectorised: bool, *parts: Any) -> Any:
    """*executor*, refused where it cannot do what ``executor=`` says.

    *parts* are what a worker process would be sent.
    """
    if executor is None:
        return None
    if isinstance(executor, type) or not isinstance(executor, Executor):
        raise TransformationError(
            f"executor= takes an instance with a map method, such as ampere.core.ProcessExecutor(4)"
            f" or ampere.core.ThreadExecutor(4), got {executor!r}."
        )
    if vectorised:
        raise TransformationError(
            f"the foreign function {name!r} has vectorised=True and an executor=. A vectorised "
            f"routine is given every row in one call, so there is nothing to share out. Drop "
            f"one of the two."
        )
    if isinstance(executor, PROCESS_POOLS):
        packed(name, *parts)
    return executor


def map_rows(
    executor: Executor,
    owner: Owner,
    call: RoutineCall,
    name: str,
    items: Sequence[tuple[int, Any, Any]],
) -> list[_Row]:
    """Each of *items* through *call*, in their own order, or an error for the first one lost."""

    def lost(number: int, why: str) -> ForeignCallLostError:
        given = ", ".join(
            f"{key}={np.asarray(v).tolist()!r}" for key, v in items[number][2].items()
        )
        return ForeignCallLostError(
            f"ampere: the foreign callable {name!r} gave no result for row {number} of "
            f"{len(items)}, called with {given if len(given) < 400 else given[:400] + '...'}: "
            f"{why}. The rows are the points of a finite difference, the parameter sets of a "
            f"batched density, or both. A density or a slope without one would be wrong, so the "
            f"evaluation stops here."
        )

    # One map at a time on a ProcessExecutor: it replaces its pool, when a call needs more
    # workers or one has died, under whoever else is using it, and jax may run two callbacks of
    # one density at once. Others look after themselves, and may be used by one of their own rows.
    turn = owner.lock if isinstance(executor, ProcessExecutor) else contextlib.nullcontext()
    try:
        with turn:
            results = list(executor.map(call, items))
    except concurrent.futures.BrokenExecutor as error:
        raise lost(0, f"{executor!r} broke, so none of its rows can be relied on") from error
    for number in range(len(items)):
        result = results[number] if number < len(results) else None
        if isinstance(result, ExecutionFailure):
            raise lost(
                number,
                "it did not finish within the executor's timeout"
                if result.timed_out
                else f"its worker died ({result.exception_type or result.message}). Either the "
                f"routine crashed, or the workers could not start, as when a script that uses "
                f'processes does not keep its work under if __name__ == "__main__":',
            )
        if not isinstance(result, _Row) or result.number != number:
            raise lost(number, f"{executor!r} returned {_kind(result)} in its place")
    if len(results) != len(items):
        raise lost(len(items) - 1, f"{executor!r} returned {len(results)} results")
    return results


def _kind(result: Any) -> str:
    return f"row {result.number}" if isinstance(result, _Row) else f"a {type(result).__name__}"


def left_behind(name: str) -> str:
    """What is said where an executor is not used, because this is not its own process."""
    return (
        f"ampere: the executor= of the foreign function {name!r} stays in the process that it was "
        f"made in. Here, or in a copy or a pickle of the function, its calls are made one after "
        f"another. The numbers are the same. The outer pool already runs evaluations side by "
        f"side; if you want the inner one instead, evaluate the problem without the outer pool."
    )
