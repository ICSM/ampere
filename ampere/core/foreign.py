"""A host callable with a declared output: the foreign function (W8.0).

A model that is, or calls, code no backend can trace -- a Fortran opacity
routine behind :mod:`ctypes`, a C interpolator, a numpy function nobody wants
to rewrite -- still belongs inside a torch or jax problem.
:class:`ForeignFunction` is the named way to put it there. It declares the
callable's arguments, output shape and dtype **up front**, because a traced
computation has to know them before the callable has run, and it states whether
a derivative exists.

This module holds the backend-neutral half: the declaration, its validation,
everything that happens on the host side of the round trip (batching, the
finite differences, the checks on what came back), and the callable's identity
for provenance. :class:`ampere.backends.jax.ForeignFunction` and
:class:`ampere.backends.torch.ForeignFunction` add the crossing itself --
``jax.pure_callback`` and a ``torch.autograd.Function`` -- and nothing else, so
the two backends cannot disagree about what a foreign call means.

``lowering.md`` §8.1 is the rule this implements.
"""

from __future__ import annotations

import collections
import contextlib
import contextvars
import dataclasses
import datetime
import decimal
import dis
import enum
import fractions
import functools
import gc
import hashlib
import heapq
import inspect
import itertools
import json
import math
import os
import pathlib
import re
import sys
import threading
import types
import uuid
import warnings
from collections.abc import Callable, Iterator, Mapping, Sequence
from typing import Any, ClassVar, NamedTuple, cast

import astropy.units as u
import numpy as np

from .exceptions import TransformationError
from .foreign_pool import (
    PROCESS_POOLS,
    Owner,
    RoutineCall,
    Unheld,
    checked_executor,
    executor_record,
    left_behind,
    map_rows,
    owner_of,
    unheld,
    warn_mode_unknown,
)
from .simulate import Executor

__all__ = [
    "CENTRAL_DIFFERENCE",
    "FINITE_DIFFERENCE",
    "CallNotHeldError",
    "ForeignDerivativeError",
    "ForeignFunction",
    "HeldArguments",
    "RelativeStep",
    "WalkNotes",
    "callable_identity",
    "evaluating",
    "foreign_callables",
    "functions_held_fixed",
    "held_foreign_functions",
    "model_foreign_functions",
    "one_reference_evaluation",
    "underivable_functions",
    "walking_once",
    "warn_walk",
]

#: The strings ``jacobian=`` accepts, both with an explicit step: forward differences,
#: at one call per differentiated argument element, and central ones, at two (W8.21).
FINITE_DIFFERENCE = "finite-difference"
CENTRAL_DIFFERENCE = "central-difference"
_DIFFERENCES = (FINITE_DIFFERENCE, CENTRAL_DIFFERENCE)


#: How many units in the last place a fixed argument may differ by between two
#: calls: what the same arithmetic gives compiled and uncompiled, and no more.
_FIXED_ULPS = 64
#: What the same arithmetic may leave where the other call has an exact zero (1 - 0.9 - 0.1).
_FIXED_ZERO = 1e-15
#: How many grids a function with fixed arguments may be called on before it says so. A grid
#: for each channel and each prediction is a handful; one that follows a parameter is a new
#: one at every evaluation.
_FIXED_GRIDS = 64
_GRIDS_LOCK = threading.Lock()
_PRECISION = {"float16": 2.0**-10, "bfloat16": 2.0**-7, "float32": 2.0**-23}


class CallNotHeldError(TransformationError):
    """A foreign call that a gradient-based fit was accepted on cannot be held to its arguments.

    Raised at the evaluation at the reference values, before a fit starts, by
    :meth:`HeldArguments.at_reference`, in words of its own where jax would give a
    callback's traceback. An engine gives it as its own error's text.
    """


class ForeignDerivativeError(TransformationError):
    """A derivative was asked of a foreign function that does not have it.

    Raised for a first derivative when no ``jacobian=`` was declared, for any
    second derivative (a declared Jacobian is itself a host call), and for a
    derivative with respect to the coordinates. Raised too by a finite
    difference whose step is lost in the rounding of the value it is added to,
    or whose quotient is not finite although the routine's outputs are.
    """


@dataclasses.dataclass(frozen=True)
class RelativeStep:
    """A finite-difference step that is a fraction of the argument's own size (W8.21).

    For an argument whose size is not known beforehand to within a few orders of
    magnitude, such as an abundance: no one absolute step suits ``sqrt(a)`` at both
    1e-8 and 1. The step at ``x`` is ``fraction * |x|``, or *smallest* where that is
    larger. It depends on ``x`` alone.

    Parameters
    ----------
    fraction
        The step as a fraction of the argument's absolute value, non-zero and below one
        in size. A negative one steps downwards first.
    smallest
        The least size of the step, in the argument's own unit. **At zero, and near it, a
        fraction is no step at all**: with the default, 0, a derivative asked for at
        exactly zero raises :class:`ForeignDerivativeError`. Give one if the argument
        can pass through zero.

    Examples
    --------
    >>> RelativeStep(1e-3).at(np.array([2.0, -4.0])).tolist()
    [0.002, 0.004]
    >>> RelativeStep(1e-3, smallest=0.5).at(np.array([0.0, 1000.0])).tolist()
    [0.5, 1.0]
    """

    fraction: float
    smallest: float = 0.0

    def __post_init__(self) -> None:
        object.__setattr__(self, "fraction", float(self.fraction))
        object.__setattr__(self, "smallest", float(self.smallest))
        if not 0.0 < abs(self.fraction) < 1.0:
            raise TransformationError(
                f"a relative step is a non-zero fraction below one in size, got {self.fraction}."
            )
        if not (math.isfinite(self.smallest) and self.smallest >= 0.0):
            raise TransformationError(
                f"a relative step's smallest= is a finite size, zero or more, got {self.smallest}."
            )

    def at(self, values: np.ndarray) -> np.ndarray:
        """The step at each of *values*."""
        size = np.maximum(abs(self.fraction) * np.abs(values), self.smallest)
        return np.copysign(size, self.fraction)


def _stepped(
    values: np.ndarray,
    step: float | RelativeStep,
    bounds: tuple[float, float] | None,
    central: bool,
) -> list[np.ndarray]:
    """Where the routine is called to difference it at *values*: one point each, or two.

    A step that would cross one of *bounds* is turned the other way, and shortened to the
    farther bound where neither way has room. A central difference with a bound within one
    step takes both its points on the side away from it. A value outside the bounds, which
    the routine has already been called at, is stepped inwards if a bound is within a step
    and as if there were none if not. All of it depends on the value alone, so that the slope is a
    function of position and NUTS stays exact.
    """
    size = step.at(values) if isinstance(step, RelativeStep) else step
    points = [values + size, values - size]
    if bounds is not None:
        low, high = bounds
        with np.errstate(invalid="ignore", over="ignore"):
            fits, other = (((low <= point) & (point <= high)) for point in points)
            near = (low - np.abs(size) <= values) & (values <= high + np.abs(size))
            up = high - values >= values - low
            room = np.where(up, high - values, values - low)
            away = np.where(up, 1.0, -1.0)
            if central:
                turned = near & ~(fits & other)
                width = np.minimum(np.abs(size), 0.5 * room)
                inward = [np.clip(values + k * away * width, low, high) for k in (1.0, 2.0)]
                points = [
                    np.where(turned, new, old) for new, old in zip(inward, points, strict=True)
                ]
            else:
                farther = np.where(up, high, low)
                turned = np.where(other, points[1], farther)
                points[0] = np.where(near & ~fits, turned, points[0])
    return points if central else points[:1]


def callable_identity(fn: Callable[..., Any], *, version: str | None = None) -> dict[str, Any]:
    """*fn* by qualified name and source hash, as a run's provenance records it.

    The source hash is the SHA-256 of the callable's Python source, so an edit
    to the routine moves the model hash and a cached artefact is not served for
    a different function. It cannot see the code behind a compiled entry point,
    or state the callable carries (a closure, a bound instance, a
    :func:`functools.partial`'s arguments), or tell two lambdas on one line
    apart. A callable that is an object rather than a function -- a numpy
    ufunc, a :mod:`ctypes` entry point -- is named by its type and its own name,
    and one that wraps another (``__wrapped__``, as :func:`functools.lru_cache`
    sets) by what it wraps. *version* is the user's own statement of any of
    these, and without one a warning says the identity is incomplete. **Not warned about, because
    not detectable**: helpers, module globals and shared libraries the
    callable's own source merely names. A Python wrapper around a compiled
    routine is that case, so give one a *version*.

    >>> callable_identity(math.sqrt, version="libm")["callable"]
    'math.sqrt'
    """
    target: Any = fn
    stateful, own = False, ""
    plain = (types.FunctionType, types.BuiltinFunctionType, types.MethodType, type)
    while True:
        if isinstance(target, functools.partial):
            target, stateful = target.func, True
        elif not isinstance(target, plain) and callable(getattr(target, "__wrapped__", None)):
            target, stateful = target.__wrapped__, True
        else:
            break
    if isinstance(target, types.MethodType):
        stateful = stateful or not isinstance(target.__self__, type)
        target = target.__func__
    elif not isinstance(target, plain):
        # np.sin and np.cos are both a numpy.ufunc: the instance's name tells them apart.
        own = getattr(target, "__qualname__", None) or getattr(target, "__name__", None) or ""
        target, stateful = type(target), True
    # A lambda's source is the line it sits on, which another may share.
    if getattr(target, "__closure__", None) or getattr(target, "__name__", "") == "<lambda>":
        stateful = True
    module = getattr(target, "__module__", None) or ""
    qualname = getattr(target, "__qualname__", None) or repr(target)
    name = f"{module}.{qualname}" if module else str(qualname)
    if own:
        name = f"{name}[{own}]"
    try:
        source: str | None = inspect.getsource(target)
    except (OSError, TypeError):
        source = None
    if version is None and (source is None or stateful):
        why = (
            "its Python source is not available (a compiled routine, or one typed at a prompt)"
            if source is None
            else "its source does not identify it (a lambda, a closure, a bound instance or a "
            "functools.partial)"
        )
        warnings.warn(
            f"ampere: the foreign callable {name!r} is recorded by name only as far as provenance "
            f"can see: {why}. Two versions of it would share a model hash, and a cached artefact "
            f"trained on one could be served for the other. Pass version='...' (a library "
            f"version, a file checksum) to identify it.",
            UserWarning,
            stacklevel=3,
        )
    return {
        "callable": name,
        "source_hash": None if source is None else hashlib.sha256(source.encode()).hexdigest(),
        "version": version,
    }


def _check_signature(fn: Callable[..., Any], arguments: tuple[str, ...], what: str) -> None:
    """Refuse a callable that cannot take ``(grid, **arguments)``, where that is knowable."""
    try:
        signature = inspect.signature(fn)
    except (TypeError, ValueError):  # a compiled callable publishes none
        return
    try:
        signature.bind(None, **dict.fromkeys(arguments))
    except TypeError as error:
        raise TransformationError(
            f"{what} is called as fn(grid, {', '.join(f'{name}=...' for name in arguments)}), "
            f"which its signature {signature} does not accept: {error}."
        ) from None


#: The evaluation of a density that a gradient is asked of, while one runs on this thread.
_EVALUATION: contextvars.ContextVar[_Evaluation | None] = contextvars.ContextVar(
    "ampere_gradient_evaluation", default=None
)


class HeldArguments:
    """The arguments a gradient-based fit was accepted on, for one realisation of a problem.

    A ``ForeignModel`` whose parameters are all fixed needs no Jacobian, but where it is
    part of another piece that piece decides what it is called with. So a density whose
    gradient is asked for remembers what each call without a derivative was given at its
    first evaluation, and a later one given something else is refused by name. The calls
    are told apart by their order in the evaluation and not by function, so one model
    may serve two pieces that each pass a constant of their own. Nothing is kept on the
    function, so no other problem, engine or gradient-free call is concerned.

    :func:`ampere.core.realise` makes one, unless it is told ``gradient=False``.

    A call is held where it is made inside the marked evaluation: on the same thread,
    and in a trace that began there. One that is made elsewhere cannot be, so
    :meth:`at_reference` looks for one, among *functions*, at the reference values.

    Parameters
    ----------
    functions
        Those that were accepted without a derivative on this condition, by path
        (:attr:`~ampere.core.FittingProblem.functions_held_fixed`).
    """

    def __init__(self, functions: Mapping[str, ForeignFunction] | None = None) -> None:
        self._functions = dict(functions or {})
        self._first: dict[int, dict[str, tuple[np.ndarray, float]]] = {}
        #: Why the last call that was refused was, for a message that jax would bury.
        self._refused: str | None = None

    def accepted(self, function: ForeignFunction) -> bool:
        """Whether *function* is one of those the condition is about."""
        return any(known is function for known in self._functions.values())

    def at_reference(self, evaluate: Callable[[], float]) -> float:
        """*evaluate()*, the evaluation at the reference values that later ones are held to.

        Raises :class:`CallNotHeldError` where a call was refused, or
        where one of the functions was called and could not be held, which is what a
        helper compiled before the fit and a call from another thread look like. Warns
        where one was not called at all, as nothing is then known of it.
        """
        watch = _Watch()
        _WATCHES.append(watch)
        try:
            result = evaluate()
        except Exception as error:
            why = self._refused or watch.pooled
            if why is None:
                raise
            raise CallNotHeldError(why) from error
        finally:
            _WATCHES.remove(watch)
        if watch.pooled is not None:
            raise CallNotHeldError(watch.pooled)
        loose = {p: f for p, f in self._functions.items() if watch.has(f, held=False)}
        if loose:
            raise CallNotHeldError(_call_not_held(loose))
        idle = {
            p: f
            for p, f in self._functions.items()
            if p not in loose and not watch.has(f, held=True)
        }
        if idle:
            warnings.warn(_never_called(idle), UserWarning, stacklevel=5)
        return result

    def hold(self, density: Callable[..., Any]) -> Callable[..., Any]:
        """*density*, each call of it one evaluation."""

        @functools.wraps(density)
        def held(*args: Any, **kwargs: Any) -> Any:
            with evaluating(self):
                return density(*args, **kwargs)

        return held


class _Watch:
    """The foreign functions called while one evaluation runs, on whatever thread."""

    def __init__(self) -> None:
        self._seen: dict[tuple[int, bool], ForeignFunction] = {}
        #: Why a call that was made from inside a pooled row cannot be held.
        self.pooled: str | None = None

    def saw(self, function: ForeignFunction, *, held: bool) -> None:
        self._seen[id(function), held] = function

    def has(self, function: ForeignFunction, *, held: bool) -> bool:
        return (id(function), held) in self._seen


#: The watches under way: empty but for the moment when an engine is built. Shared by every
#: thread, because the calls looked for are the ones that this thread's mark does not reach.
_WATCHES: list[_Watch] = []
_AT_REFERENCE = threading.RLock()


@contextlib.contextmanager
def one_reference_evaluation() -> Iterator[None]:
    """Compare a density with the contract path, one engine at a time.

    The contract path holds nothing, so another engine being built on the same problem
    would take its calls for ones that cannot be held.
    """
    with _AT_REFERENCE:
        yield


def _listed(functions: Mapping[str, ForeignFunction]) -> str:
    return "; ".join(f"{path} = {function!r}" for path, function in functions.items())


def _call_not_held(functions: Mapping[str, ForeignFunction]) -> str:
    return (
        f"ampere: the arguments of {_listed(functions)} cannot be checked. It has no derivative, "
        f"and was accepted because it belongs to a ForeignModel whose parameters are all held "
        f"fixed, on condition that the piece round it always passes it the same values. But it "
        f"was called from outside the evaluation that the gradient is taken of, so a value that "
        f"varies would lose its derivative and nothing would say so. The known causes are: (1) a "
        f"helper, or a whole density, that was compiled with jit before the fit and keeps the "
        f"trace it was given then: do not compile it yourself, since the whole density is "
        f"compiled anyway; (2) on jax, with no jit of yours, a function that jax traces once and "
        f"keeps (one wrapped in jax.checkpoint, the body of a lax.scan or lax.map, a branch of a "
        f"lax.cond) because it is stored or at module level: make it inside the evaluation, as a "
        f"lambda written there is; (3) a call from another thread: call the routine on the thread "
        f"that evaluates the density; (4) another fit or evaluation that was using the same "
        f"function in another thread just then: build this engine before starting it. In any of "
        f"them you may instead hold a ForeignFunction with fixed_arguments=True in place of the "
        f"ForeignModel, which checks itself wherever it is called. If you are sure that nothing "
        f"varies, pass capabilities= to the FittingProblem, which turns this check off."
    )


def _never_called(functions: Mapping[str, ForeignFunction]) -> str:
    return (
        f"ampere: {_listed(functions)} was not called when the density was evaluated at the "
        f"problem's reference values. It has no derivative, and was accepted because it belongs "
        f"to a ForeignModel whose parameters are all held fixed. If a later evaluation calls it "
        f"directly, its arguments are held to that first call. Nothing checks a call from another "
        f"thread or another process (which is not seen here even if it was made), through a "
        f"helper compiled with jit or, on jax, in a branch of a lax.cond that is stored or at "
        f"module level: a value that varies there would make the gradient silently wrong. If "
        f"this fit never calls it, nothing is wrong."
    )


class _Evaluation:
    """One evaluation: how many of its calls have been told apart so far."""

    def __init__(self, held: HeldArguments) -> None:
        self.held, self._order = held, itertools.count()

    def next_site(self) -> _Site:
        return _Site(self.held, next(self._order))


class _Site(NamedTuple):
    """Which call of an evaluation this is."""

    held: HeldArguments
    order: int

    def arguments(self) -> dict[str, tuple[np.ndarray, float]]:
        return self.held._first.setdefault(self.order, {})


class Crossing(NamedTuple):
    """What the caller's side of a call knows and the host cannot see (hashable, for jax)."""

    #: How coarse each value's dtype was, before the backend cast it.
    given: tuple[float, ...]
    #: The call this is, where a gradient-based evaluation is holding its arguments.
    site: _Site | None = None
    #: Whether it was made inside a row of another function's pool, which cannot hold it.
    inside: bool = False
    #: The evaluation a gradient is asked of, if any, for a function whose own calls are pooled.
    held: HeldArguments | None = None


@contextlib.contextmanager
def evaluating(held: HeldArguments | None) -> Iterator[None]:
    """Mark one evaluation of a density; with None, leave any that is under way in force."""
    if held is None:
        yield
        return
    token = _EVALUATION.set(_Evaluation(held))
    try:
        yield
    finally:
        _EVALUATION.reset(token)


class ForeignFunction:
    """A host callable ``fn(grid, **arguments)`` with its output declared up front (W8.0).

    This class runs it in numpy. The subclass of the same name on each native
    backend runs the same declaration inside a traced computation.

    Parameters
    ----------
    fn
        Called as ``fn(grid, **values)``: *grid* a float64 numpy array, each
        value by keyword -- a Python ``float`` for a scalar, a float64 array
        otherwise. It must be **pure**: a backend is free to call it more or
        fewer times than the density is evaluated.
    arguments
        The names passed by keyword, in order.
    shape
        The output's shape. ``None``, the default, means the grid's own.
    dtype
        What *fn* returns, ``"float64"`` or ``"float32"``. A result of any
        other dtype is refused rather than cast; a declared float32 is promoted.
    jacobian
        ``None`` (no derivative), ``"finite-difference"`` (forward),
        ``"central-difference"``, or a callable with
        *fn*'s own signature returning ``{argument: d output / d argument}``,
        each entry of shape ``(*shape, *argument shape)``.
    step
        The finite-difference step, in each argument's own unit: one number
        for every argument, or a mapping naming each. Required by the two
        differences and refused otherwise. A gradient costs one call
        per differentiated argument element, and two for a central difference,
        whose error falls with the square of the step and not with the step.
        **A number is an absolute step**, not a
        fraction of the value, and should be small beside the parameter's scale;
        a :class:`RelativeStep` in its place is a fraction of the value.
        :func:`~ampere.core.check_jacobian` says whether a step is a good one.

        **A step too small to measure anything is not passed over.** One lost in
        the rounding of the value (1e-5 at 1e12), or one whose difference is not
        finite, raises :class:`ForeignDerivativeError`. One that leaves the whole
        output bit-identical gives a slope of zero and warns, once per parameter:
        *fn* may truly be flat there, or may work in float32 inside and never
        have seen the step.

        **It can leave the prior's support**, of which a bare function knows nothing:
        at a value within one step of the
        upper bound, *fn* is called beyond it. A negative step differences
        backwards, which moves the trouble to the lower bound. An exception named
        in *failures* makes the gradient NaN there; any other stops the run. A
        :class:`~ampere.core.ForeignModel` has the priors, and turns its steps back.

        **A float32 callable needs a large step**, because its rounding (about
        6e-8 of the output) is divided by the step. For ``a * grid**0.37`` at
        ``a = 60``, a step of 1e-3 gives the slope to 0.02 per cent, 1e-4 to one
        per cent, 1e-5 is six per cent out and 1e-6 wrong by a factor of three.
        About 2e-5 of the argument's own size is the practical minimum.
    vectorised
        ``False``: a stack of parameter vectors is a loop over *fn* on the host.
        ``True``: *fn* (and a callable *jacobian*) **always** receives every value
        with a leading axis of length ``n`` -- one for a single evaluation -- and
        returns ``(n, *shape)``.
    failures
        Exception types meaning "this point cannot be computed". They become
        NaN, which the likelihood turns into ``-inf``. Anything else propagates.
        A NaN or infinity *fn* returns itself is treated as such a point, and in
        a finite difference makes the slope NaN.
    version
        Your own statement of the callable's identity, where its source does
        not carry it: see :func:`callable_identity`.
    fixed_arguments
        Your statement that **every named argument is held fixed** for the whole
        fit, so that there is no gradient to carry and none is lost: the piece
        holding the function then stays differentiable without a *jacobian*. It is
        checked as the fit runs. The first call's arguments are kept, and a later
        call with others raises :class:`~ampere.core.TransformationError` (a
        gradient asked of it raises :class:`ForeignDerivativeError`), so a fit at
        another fixed value needs a function of its own. Values that differ only by
        rounding are the same, in the coarser of the two calls' dtypes, and so
        are an exact zero and anything below 1e-15.

        **The grid is not covered.** It may differ between channels. If it follows
        a fitted parameter, a gradient with respect to it raises; but if your code
        cuts it from the graph first (``detach``, ``stop_gradient``, a numpy
        copy), that gradient is missing and nothing raises. A function called on more
        than 64 different grids warns, once. Pass such a parameter as an argument,
        with a *jacobian*, instead.

        A :class:`~ampere.core.ForeignModel` works this out from its parameters
        and does not take it.
    approximate_jacobian
        Your statement that *jacobian* is **not the slope of fn to working accuracy**: a
        fitted surrogate, say, or the derivative of a simpler routine. It changes no
        number. NUTS accepts or refuses each step on the density itself, so there such a
        slope costs efficiency and not correctness, and nothing is said. Variational
        inference, the optimiser's gradient route and blackjax's unadjusted MCLMC and
        Pathfinder have no such step, and warn that the answer inherits the slope's error.
    executor
        Where the calls are made, if not one after another: an
        :class:`~ampere.core.Executor` such as ``ProcessExecutor(4)``, over which the
        rows are mapped, a row being one point of a finite difference or one parameter set
        of a batched density. The wall time of a gradient is then nearer that of two calls
        than of k + 1. Off by default.

        **Threads can give wrong numbers and no error.** ``ctypes.CDLL`` releases the
        interpreter lock, so a :class:`~ampere.core.ThreadExecutor` does run a compiled
        routine several times at once, in one memory. One that keeps anything between or
        during calls (Fortran ``COMMON`` blocks, ``SAVE`` or initialised variables, C
        statics, a scratch file) then mixes the calls up, and nothing can detect it. Use a
        :class:`~ampere.core.ProcessExecutor` unless you know that the routine is
        thread-safe: each process has a memory of its own. It needs *fn*, a callable
        *jacobian* and *failures* to pickle, which means defined in a module.

        The values and slopes are the serial loop's, bit for bit (under jax with processes,
        where the C library gives the processor's floating-point mode, as on POSIX; elsewhere
        numbers below 1e-308 may be treated differently, and a warning says so). A row
        whose worker dies or passes the executor's timeout raises
        :class:`~ampere.core.ForeignCallLostError`, whatever *failures* says. A single row
        is called directly, without the pool and so without its timeout. The executor
        belongs to the process it was given in: a pickle, a ``copy.copy`` or
        ``copy.deepcopy`` of the function, or a forked child, calls in series, and warns. It
        is no part of the function's identity, so no hash depends on it; a run records its
        class (:meth:`describe_executor`). Not with
        ``vectorised=True``, which has nothing to share out.

        **If fn itself calls another foreign function** that has no derivative, or that is
        declared ``fixed_arguments=True``, the arguments of that one cannot be checked in a
        pool. The first is then refused where a gradient is asked for, the second always.

        A ``concurrent.futures`` pool of your own should have started its workers before a
        jax fit: one that starts during a compiled call keeps XLA's rounding of
        numbers below 1e-308 to zero for whatever else it runs.

    Examples
    --------
    >>> import numpy as np
    >>> def line(grid, slope):
    ...     return slope * grid
    >>> call = ForeignFunction(line, ["slope"], version="doctest")
    >>> call(np.array([1.0, 2.0]), {"slope": 3.0}).tolist()
    [3.0, 6.0]
    >>> call.DIFFERENTIABLE, call.gradient
    (False, 'none')
    """

    #: Whether a gradient passes through **on this backend**. Never on this one;
    #: a native subclass sets it from whether a Jacobian was declared.
    DIFFERENTIABLE: ClassVar[bool] = False
    #: The backend whose arrays go in and come out.
    BACKEND: ClassVar[str] = "reference"
    #: Where each argument may be stepped to, low and high, for those that have bounds: a
    #: ``ForeignModel`` reads them from its priors.
    _bounds: Mapping[str, tuple[Any, Any]] = types.MappingProxyType({})

    def __init__(
        self,
        fn: Callable[..., Any],
        arguments: Sequence[str],
        *,
        shape: Sequence[int] | None = None,
        dtype: Any = "float64",
        jacobian: str | Callable[..., Mapping[str, Any]] | None = None,
        step: float | RelativeStep | Mapping[str, float | RelativeStep] | None = None,
        vectorised: bool = False,
        failures: Sequence[type[Exception]] = (),
        version: str | None = None,
        fixed_arguments: bool = False,
        approximate_jacobian: bool = False,
        executor: Executor | None = None,
    ) -> None:
        if not callable(fn):
            raise TransformationError(f"a foreign function wraps a callable, got {fn!r}.")
        names = (arguments,) if isinstance(arguments, str) else tuple(str(a) for a in arguments)
        if len(set(names)) != len(names):
            raise TransformationError(f"a foreign function's arguments repeat a name: {names}.")
        resolved = np.dtype(dtype)
        if resolved not in (np.dtype("float64"), np.dtype("float32")):
            raise TransformationError(
                f"a foreign function returns float64 or float32, got dtype={dtype!r}."
            )
        if isinstance(jacobian, str) and jacobian not in _DIFFERENCES:
            raise TransformationError(
                f"jacobian= takes a callable, {FINITE_DIFFERENCE!r}, {CENTRAL_DIFFERENCE!r} or "
                f"None, got {jacobian!r}."
            )
        if jacobian is not None and not isinstance(jacobian, str) and not callable(jacobian):
            raise TransformationError(f"jacobian= is not callable: {jacobian!r}.")
        if fixed_arguments and jacobian is not None:
            raise TransformationError(
                "fixed_arguments=True says that no argument varies, so there is nothing for "
                "jacobian= to differentiate. Give one or the other."
            )
        if approximate_jacobian and jacobian is None:
            raise TransformationError(
                "approximate_jacobian=True describes a jacobian=, and none was given."
            )
        _check_signature(fn, names, "the foreign callable")
        if callable(jacobian):
            _check_signature(jacobian, names, "the foreign Jacobian")
        self.fn = fn
        self.arguments: tuple[str, ...] = names
        self.shape = None if shape is None else tuple(int(n) for n in shape)
        self.dtype = resolved
        self.jacobian = jacobian
        self.step = self._steps(step)
        self.vectorised = bool(vectorised)
        self.failures: tuple[type[Exception], ...] = tuple(failures)
        #: The arguments already warned about in :meth:`_unresponsive`: once each.
        self._flat: set[str] = set()
        self.fixed_arguments = bool(fixed_arguments)
        self.approximate_jacobian = bool(approximate_jacobian)
        #: Each argument as :meth:`_check_fixed` first saw it, and its dtype's precision.
        self._first: dict[str, tuple[np.ndarray, float]] = {}
        #: A digest of each grid seen, until there are too many: see :meth:`_check_grid`.
        self._grids: set[bytes] | None = set()
        self._last_grid: np.ndarray | None = None
        self._identity = callable_identity(fn, version=version)
        self._jacobian_identity: Any = (
            callable_identity(jacobian, version=version) if callable(jacobian) else jacobian
        )
        #: Whether it has been said that the executor is of no use in this process.
        self._told = False
        self.executor = executor

    @property
    def executor(self) -> Executor | None:
        """Where the calls are made, or ``None`` for one after another.

        Not in :meth:`describe`, which is hashed: see :meth:`describe_executor`.
        """
        return None if self._pool is None else self._pool[0]

    @executor.setter
    def executor(self, executor: Executor | None) -> None:
        checked = checked_executor(
            executor,
            self._identity["callable"],
            self.vectorised,
            *(self.fn, self.jacobian, self.failures),
        )
        self._pool: tuple[Executor, Owner] | None = (
            None if checked is None else (checked, owner_of(checked))
        )

    def _steps(
        self, step: float | RelativeStep | Mapping[str, float | RelativeStep] | None
    ) -> dict[str, float | RelativeStep] | None:
        if not isinstance(self.jacobian, str):
            if step is not None:
                raise TransformationError(
                    f"step= belongs to jacobian={FINITE_DIFFERENCE!r} and "
                    f"{CENTRAL_DIFFERENCE!r} only."
                )
            return None
        if step is None:
            raise TransformationError(
                f"jacobian={self.jacobian!r} needs an explicit step=, in each argument's own "
                f"unit: a step right for a temperature in kelvin is wrong for an index of order "
                f"one, and ampere will not guess it. Give one number, or a mapping over "
                f"{list(self.arguments)}."
            )
        return self._named_steps(step)

    def _named_steps(
        self, step: float | RelativeStep | Mapping[str, float | RelativeStep]
    ) -> dict[str, float | RelativeStep]:
        """*step* for each argument, checked."""

        def one(value: float | RelativeStep) -> float | RelativeStep:
            return value if isinstance(value, RelativeStep) else float(value)

        steps = (
            {str(name): one(value) for name, value in step.items()}
            if isinstance(step, Mapping)
            else dict.fromkeys(self.arguments, one(step))
        )
        if set(steps) != set(self.arguments):
            raise TransformationError(
                f"step= names {sorted(steps)}, but the arguments are {sorted(self.arguments)}."
            )
        numbers = [value for value in steps.values() if not isinstance(value, RelativeStep)]
        if any(not math.isfinite(value) or value == 0.0 for value in numbers):
            raise TransformationError(f"every step must be finite and non-zero, got {steps}.")
        return steps

    @property
    def gradient(self) -> str:
        """Where a derivative comes from: ``none``, ``user``, or the difference's own name."""
        if self.jacobian is None:
            return "none"
        return self.jacobian if isinstance(self.jacobian, str) else "user"

    def describe(self) -> dict[str, Any]:
        """The declaration and the callable's identity, as plain data for provenance.

        ``fixed_arguments`` and ``approximate_jacobian`` are there only where they were
        declared, and a relative step has a form of its own, so the record of a
        function that uses none of them is what it was before W8.20.
        """
        flags = ("fixed_arguments", "approximate_jacobian")
        declared = {flag: True for flag in flags if getattr(self, flag)}
        steps = self.step and {
            name: dataclasses.asdict(step) if isinstance(step, RelativeStep) else step
            for name, step in self.step.items()
        }
        return {
            **self._identity,
            "arguments": list(self.arguments),
            "shape": None if self.shape is None else list(self.shape),
            "dtype": self.dtype.name,
            "gradient": self.gradient,
            "jacobian": self._jacobian_identity,
            "step": steps,
            "vectorised": self.vectorised,
            "failures": [f"{kind.__module__}.{kind.__qualname__}" for kind in self.failures],
            **declared,
        }

    def describe_executor(self) -> dict[str, Any]:
        """Where the calls are made, for a run's record and never for a hash.

        ``{"executor": class}`` with the class by its module and name, and
        ``"executor_workers"`` where the executor is one of ampere's and was given
        ``max_workers=``. Empty where the calls are made one after another: with no
        executor, or in a process that it does not belong to. Apart from
        :meth:`describe` because that is part of the model's hash, and a pool is not: it is
        worth recording because a routine that is not thread-safe gives wrong numbers
        under threads, and no error.
        """
        if self._pool is None or os.getpid() != self._pool[1].process:
            return {}
        return executor_record(self._pool[0])

    def __repr__(self) -> str:
        return (
            f"<{type(self).__name__} {self._identity['callable']}"
            f"({', '.join(self.arguments)}) gradient={self.gradient}>"
        )

    # -- calling it ---------------------------------------------------------

    def __call__(self, grid: Any, values: Mapping[str, Any]) -> Any:
        """The output on *grid*, reading :attr:`arguments` out of *values*."""
        arrays = [np.asarray(value) for value in self._select(values)]
        points = np.asarray(grid, dtype=np.float64)
        ranks = (points.ndim, *(a.ndim for a in arrays))
        # Held like any other: a native piece may convert what this one returns.
        return self.host_values(ranks, points, *arrays, crossing=self.crossing(arrays))

    def _select(self, values: Mapping[str, Any]) -> list[Any]:
        missing = [name for name in self.arguments if name not in values]
        if missing:
            raise TransformationError(f"{self!r} was called without its argument(s) {missing}.")
        return [values[name] for name in self.arguments]

    def output_shape(self, grid_shape: Sequence[int]) -> tuple[int, ...]:
        """The declared shape of one evaluation's output on a grid of *grid_shape*."""
        return tuple(int(n) for n in grid_shape) if self.shape is None else self.shape

    # -- the host side of the round trip ------------------------------------
    #
    # Both native backends hand every array over with the same number of extra
    # leading axes, one per surrounding vmap, of length one where the array was
    # not mapped (jax's vmap_method="expand_dims"). *ndims* are the unbatched
    # ranks, grid first, which is how many of the axes are the call's own.

    def host_values(
        self,
        ndims: Sequence[int],
        grid: Any,
        *values: Any,
        crossing: Crossing | None = None,
    ) -> np.ndarray:
        """The output, float64, over whatever leading batch axes the arrays carry.

        *crossing* is what :meth:`crossing` noted on the caller's side.
        """
        site = None if crossing is None else crossing.site
        inside = crossing is not None and crossing.inside
        for watch in () if inside else tuple(_WATCHES):
            watch.saw(self, held=site is not None)
        if (self.fixed_arguments or site is not None) and not inside:
            first = self._first if site is None else site.arguments()
            given = None if crossing is None else crossing.given
            self._check_fixed(ndims, values, given, first, site)
            self._check_grid(ndims, grid)
        lead, grids, shared, stacks = self._unstack(ndims, grid, values)
        held = None if crossing is None else crossing.held
        result = self._rows(grids, shared, stacks, held=held)
        return result.reshape(lead + result.shape[1:])

    @staticmethod
    def precisions(values: Sequence[Any]) -> tuple[float, ...]:
        """How coarse each value's own dtype is, for a backend to ask before it casts them."""
        kinds = (str(getattr(value, "dtype", "")).rpartition(".")[2] for value in values)
        return tuple(_PRECISION.get(kind, 2.0**-52) for kind in kinds)

    def crossing(self, values: Sequence[Any]) -> Crossing:
        """What a backend notes of a call before the arrays leave for the host."""
        noted = unheld()
        if noted is not None and (self.fixed_arguments or not self.DIFFERENTIABLE):
            noted.append(Unheld(repr(self), self.fixed_arguments))
            return Crossing(self.precisions(values), inside=True)
        evaluation = _EVALUATION.get()
        # One with a derivative loses nothing by varying; a declared one checks itself.
        site = None if evaluation is None or self.DIFFERENTIABLE else evaluation.next_site()
        if site is not None:  # noted here too: a traced branch may not run at the reference
            for watch in tuple(_WATCHES):
                watch.saw(self, held=True)
        pooled = evaluation is not None and self._pool is not None
        return Crossing(self.precisions(values), site, held=evaluation.held if pooled else None)

    def __getstate__(self) -> dict[str, Any]:
        # _last_grid is as large as the grid, and only a short cut. A pool stays in its process.
        if self._pool is not None:
            self._leave_behind()
        return {**self.__dict__, "_last_grid": None, "_pool": None}

    def _check_fixed(
        self,
        ndims: Sequence[int],
        values: Sequence[Any],
        given: Sequence[float] | None,
        firsts: dict[str, tuple[np.ndarray, float]],
        site: _Site | None,
    ) -> None:
        """Refuse a call whose arguments are not the first call's, whatever the batch axes.

        Finite values may differ by rounding, in the coarser of the two precisions they
        came in (*given*, before a backend's cast); infinities and NaN may not differ at all.
        *firsts* is where the first call's are kept. With a *site*, a first call that was
        itself mapped over a stack of constants allows each of them.
        """
        arrays = [np.asarray(value) for value in values]
        cast = self.precisions(arrays)
        coarse = [max(pair) for pair in zip(given or cast, cast, strict=True)]
        for name, array, rank, mine in zip(self.arguments, arrays, ndims[1:], coarse, strict=True):
            if not array.size:
                continue
            rows = array.astype(np.float64).reshape((-1, *array.shape[array.ndim - int(rank) :]))
            # setdefault, because a callback may arrive on more than one thread.
            kinds = (
                np.unique(rows, axis=0) if site is not None and len(rows) > 1 else rows[:1].copy()
            )
            first, kept = firsts.setdefault(name, (kinds, mine))
            same = np.zeros(len(rows), dtype=bool)
            if rows.shape[1:] == first.shape[1:]:
                for one in first:
                    same |= self._same(rows, one, max(mine, kept))
                    if same.all():
                        break
            if not same.all():
                if site is None:
                    raise TransformationError(self.argument_moved(name, first, rows))
                why = self.call_moved(name, first, rows, site.held.accepted(self))
                site.held._refused = why
                raise TransformationError(why)

    @staticmethod
    def _same(rows: np.ndarray, first: np.ndarray, precision: float) -> np.ndarray:
        """Which *rows* are *first*, but for rounding."""
        finite = np.isfinite(rows) & np.isfinite(first)
        with np.errstate(invalid="ignore", over="ignore"):
            apart = np.abs(rows - first)
            near = apart <= _FIXED_ULPS * precision * np.abs(first)
            zero = ((rows == 0.0) | (first == 0.0)) & (apart <= _FIXED_ZERO)
        equal = (rows == first) | (np.isnan(rows) & np.isnan(first))
        same = equal | (finite & (near | zero))
        return same.reshape((len(rows), -1)).all(axis=1)

    def _check_grid(self, ndims: Sequence[int], grid: Any) -> None:
        """Warn, once, where the grid keeps changing: nothing else would show it."""
        if self._grids is None:
            return
        points = np.asarray(grid, dtype=np.float64)
        last = self._last_grid
        if last is not None and np.array_equal(points, last):
            return  # comparing is far cheaper than a digest
        rows = points.reshape((-1, *points.shape[points.ndim - int(ndims[0]) :]))
        digests = {hashlib.blake2b(row.tobytes(), digest_size=16).digest() for row in rows}
        with _GRIDS_LOCK:  # calls may arrive on several threads
            if self._grids is None:
                return
            self._grids |= digests
            self._last_grid = points.copy()
            moving = len(self._grids) > _FIXED_GRIDS
            if moving:
                self._grids = self._last_grid = None
        if moving:
            warnings.warn(self.grid_moving(), UserWarning, stacklevel=2)

    def host_jacobian(
        self, ndims: Sequence[int], active: Sequence[bool], output: Any, grid: Any, *values: Any
    ) -> tuple[np.ndarray, ...]:
        """``d output / d argument`` for each *active* argument, batch axes leading.

        *output* is the value already computed at this point, so that a
        forward difference costs one call per argument element and not one more.
        ``None`` spends that one more: what a caller passes when its own copy of
        the value has been rounded below float64.
        """
        lead, grids, shared, stacks = self._unstack(ndims, grid, values)
        chosen = [index for index, wanted in enumerate(active) if wanted]
        shape = self.output_shape(grids[0].shape)
        if isinstance(self.jacobian, str):
            if output is None:
                base = self._rows(grids, shared, stacks)
            else:
                base = np.broadcast_to(np.asarray(output, dtype=np.float64), lead + shape)
            found = self._differences(
                chosen, base.reshape((len(grids), *shape)), grids, shared, stacks
            )
        elif self.jacobian is None:
            raise ForeignDerivativeError(self.no_jacobian())
        else:
            found = self._supplied(chosen, grids, shared, stacks, shape)
        return tuple(array.reshape(lead + array.shape[1:]) for array in found)

    def _unstack(
        self, ndims: Sequence[int], grid: Any, values: Sequence[Any]
    ) -> tuple[tuple[int, ...], list[np.ndarray], bool, list[np.ndarray]]:
        arrays = [np.asarray(array, dtype=np.float64) for array in (grid, *values)]
        levels = arrays[0].ndim - int(ndims[0])
        lead = np.broadcast_shapes(*(array.shape[:levels] for array in arrays))
        count = math.prod(lead)
        points = arrays[0]
        shared = all(n == 1 for n in points.shape[:levels])
        if shared:
            grids = [points.reshape(points.shape[levels:])] * count
        else:
            event = points.shape[levels:]
            grids = list(np.broadcast_to(points, lead + event).reshape((count, *event)))
        stacks = [
            np.array(np.broadcast_to(array, lead + array.shape[levels:])).reshape(
                (count, *array.shape[levels:])
            )
            for array in arrays[1:]
        ]
        return lead, grids, shared, stacks

    # A routine is free to write to its inputs, as a Fortran one may, so every
    # call is given its own copy of each: *grids* and *stacks* are shared
    # between the rows, and between the points of a finite difference.

    def _keywords(self, stacks: Sequence[np.ndarray], row: int) -> dict[str, Any]:
        if self.vectorised:
            return {n: s[row : row + 1].copy() for n, s in zip(self.arguments, stacks, strict=True)}
        return {
            name: float(stack[row]) if stack.ndim == 1 else stack[row].copy()
            for name, stack in zip(self.arguments, stacks, strict=True)
        }

    def _stacked(self, stacks: Sequence[np.ndarray]) -> dict[str, Any]:
        return {name: stack.copy() for name, stack in zip(self.arguments, stacks, strict=True)}

    def _rows(
        self,
        grids: Sequence[np.ndarray],
        shared: bool,
        stacks: Sequence[np.ndarray],
        *,
        held: HeldArguments | None = None,
    ) -> np.ndarray:
        """The output for each row, ``(rows, *shape)``: one call if vectorised, else a loop."""
        count = len(grids)
        shape = self.output_shape(grids[0].shape) if count else self.output_shape(())
        if self.vectorised and shared and count > 1:
            try:
                raw = self.fn(grids[0].copy(), **self._stacked(stacks))
                return self._checked(raw, (count, *shape))
            except self.failures:
                pass  # one bad row must not take the others with it: go row by row
        result = np.empty((count, *shape), dtype=np.float64)
        pooled = self._pooled(self.fn, grids, stacks, held=held)
        if pooled is not None:
            for row, given in enumerate(pooled):
                result[row] = np.nan if given.failed else self._checked(given.value, shape)
            return result
        for row, grid in enumerate(grids):
            try:
                raw = self.fn(grid.copy(), **self._keywords(stacks, row))
            except self.failures:
                result[row] = np.nan
                continue
            result[row] = (
                self._checked(raw, (1, *shape))[0]
                if self.vectorised
                else (self._checked(raw, shape))
            )
        return result

    def _pooled(
        self,
        fn: Callable[..., Any],
        grids: Sequence[np.ndarray],
        stacks: Sequence[np.ndarray],
        entries: tuple[str, ...] | None = None,
        held: HeldArguments | None = None,
    ) -> list[Any] | None:
        """What *fn* gave for each row, in order, or ``None`` where there is no executor.

        A single row is not worth a trip to a worker. A pool made in another process is
        not touched: after a fork its threads are gone, and waiting for them never ends.
        Both are called here, by the same :class:`RoutineCall`, so that what is refused does
        not depend on how many rows there are. *held* where a gradient is asked for.
        """
        if self._pool is None:
            return None
        executor, owner = self._pool
        name = self._identity["callable"]
        items = [(row, grid, self._keywords(stacks, row)) for row, grid in enumerate(grids)]
        call = RoutineCall(name, fn, self.failures, entries)
        elsewhere = len(items) > 1 and os.getpid() != owner.process
        if elsewhere:
            self._leave_behind()
        if elsewhere or len(items) < 2:
            rows = [call(item) for item in items]
        else:
            if self.BACKEND == "jax" and isinstance(executor, PROCESS_POOLS):
                warn_mode_unknown(name)
            rows = map_rows(executor, owner, call, name, items)
        self._refuse_unheld([one for row in rows for one in row.unheld], held)
        return rows

    def _refuse_unheld(self, called: Sequence[Unheld], held: HeldArguments | None) -> None:
        """Refuse the functions that the rows called and that nothing could hold there.

        One declared ``fixed_arguments=True`` always; any other without a derivative only
        for a gradient: at the call where the evaluation is known to be one's, and otherwise by
        the watch that is kept while an engine is built. A gradient-free fit needs no hold.
        """
        if not called:
            return
        outer = unheld()
        if outer is not None:  # this function is itself called from a row: its caller decides
            outer.extend(called)
            return
        first = next((one for one in called if one.declared), called[0])
        why = self.pooled_call(first)
        for watch in tuple(_WATCHES):
            watch.pooled = why
        if first.declared or held is not None:
            if held is not None:
                held._refused = why
            raise CallNotHeldError(why)

    def _leave_behind(self) -> None:
        """Warn, once, that the executor does not follow the function to another process."""
        if not self._told:
            self._told = True
            warnings.warn(left_behind(self._identity["callable"]), UserWarning, stacklevel=3)

    def _checked(self, raw: Any, expected: tuple[int, ...]) -> np.ndarray:
        """A float64 copy of *raw*, refused where it is not what was declared.

        A copy, because the callable may own the array and reuse it: a result
        sharing that memory would change under whoever holds it.
        """
        name = self._identity["callable"]
        if isinstance(raw, u.Quantity):
            raise TransformationError(
                f"the foreign callable {name!r} returned a Quantity in {raw.unit}. Return bare "
                f"numbers in the declared unit: converting is the callable's business, and "
                f"dropping the unit here would hide a wrong one."
            )
        array = np.asarray(raw)
        if array.shape != expected:
            raise TransformationError(
                f"the foreign callable {name!r} returned shape {array.shape}; the declared output "
                f"is {expected}{' (one leading row per parameter set)' if self.vectorised else ''}."
            )
        if array.dtype != self.dtype:
            raise TransformationError(
                f"the foreign callable {name!r} returned dtype {array.dtype}; the declared output "
                f"is {self.dtype}. Declare dtype= or convert inside the callable."
            )
        return array.astype(np.float64, copy=True)

    def _differences(
        self,
        chosen: Sequence[int],
        base: np.ndarray,
        grids: Sequence[np.ndarray],
        shared: bool,
        stacks: Sequence[np.ndarray],
        *,
        steps: Mapping[str, float | RelativeStep] | None = None,
        central: bool | None = None,
        flat: list[str] | None = None,
    ) -> list[np.ndarray]:
        """Finite differences, every perturbed point handed to :meth:`_rows` together.

        Those declared, or, for :func:`~ampere.core.check_jacobian`, those of *steps* and
        *central*, with the labels that would be warned about put in *flat* instead.
        """
        steps = self.step if steps is None else steps
        assert steps is not None
        central = self.jacobian == CENTRAL_DIFFERENCE if central is None else central
        count, shape = len(grids), base.shape[1:]
        batches: list[list[np.ndarray]] = [[] for _ in stacks]
        # What each point is from the value it differences: one to an element, or two.
        widths: list[np.ndarray] = []
        labels: list[str] = []
        sizes: list[int] = []
        # A row whose density is already lost: a diverging trajectory's, say.
        scored = np.isfinite(base).reshape(count, -1).any(axis=1)
        for index in chosen:
            stack, name = stacks[index], self.arguments[index]
            size = math.prod(stack.shape[1:])
            sizes.append(size)
            for element in range(size):
                before = stack.reshape(count, size)[:, element]
                labels.append(self._label(name, stack.shape[1:], element))
                bounds = self._bounds_of(name, stack.shape[1:], element)
                for point in _stepped(before, steps[name], bounds, central):
                    moved = stack.copy()
                    moved.reshape(count, size)[:, element] = point
                    stuck = scored & np.isfinite(before) & (point == before)
                    if stuck.any():
                        value = float(before[stuck][0])
                        raise ForeignDerivativeError(
                            self.step_lost(name, labels[-1], value, steps[name])
                        )
                    # The step actually taken, which rounding makes not quite the one asked for.
                    taken = np.full(count, np.nan)
                    np.subtract(point, before, out=taken, where=np.isfinite(before))
                    widths.append(taken)
                    for other, batch in enumerate(batches):
                        batch.append(moved if other == index else stacks[other])
        if not widths:
            return [np.empty((count, *shape, *stacks[i].shape[1:])) for i in chosen]
        moved_rows = self._rows(
            list(grids) * len(widths), shared, [np.concatenate(batch) for batch in batches]
        ).reshape((len(widths), count, *shape))
        width = np.stack(widths).reshape((len(widths), count) + (1,) * len(shape))
        # Where the routine itself has no finite value the point has failed, and its slope
        # is NaN, as an exception in failures= makes it. Anywhere else a slope that is not
        # finite is the step's doing, and is raised by name below.
        usable = np.isfinite(moved_rows) & np.isfinite(base[None]) & np.isfinite(width)
        slopes = np.full(moved_rows.shape, np.nan)
        with np.errstate(over="ignore"):
            np.subtract(moved_rows, base[None], out=slopes, where=usable)
            np.divide(slopes, width, out=slopes, where=usable)
        same = (moved_rows == base[None]) | (np.isnan(moved_rows) & np.isnan(base[None]))
        if central:
            # The parabola through the value and both points, whichever sides they are on:
            # the two one-sided slopes, each weighted by the other's step.
            usable = usable[0::2] & usable[1::2]
            near, far = width[0::2], width[1::2]
            with np.errstate(over="ignore", invalid="ignore"):
                slopes = (slopes[0::2] * far - slopes[1::2] * near) / (far - near)
            slopes = np.where(usable, slopes, np.nan)
            same = same[0::2] & same[1::2]
        broken = (usable & ~np.isfinite(slopes)).reshape(len(labels), count, -1).any(axis=2)
        still = scored & same.reshape(len(labels), count, -1).all(axis=2)
        found, start = [], 0
        for index, size in zip(chosen, sizes, strict=True):
            name, values = self.arguments[index], stacks[index].reshape(count, size)
            for element, column in enumerate(range(start, start + size)):
                if broken[column].any():
                    value = float(values[broken[column], element][0])
                    raise ForeignDerivativeError(
                        self.not_finite(name, labels[column], value, steps[name])
                    )
                if flat is not None:
                    flat += [labels[column]] if still[column].any() else []
                elif still[column].any():
                    value = float(values[still[column], element][0])
                    self._unresponsive(name, labels[column], value)
            part = np.moveaxis(slopes[start : start + size], 0, -1)
            found.append(part.reshape((count, *shape, *stacks[index].shape[1:])))
            start += size
        return found

    def _bounds_of(
        self, name: str, event: tuple[int, ...], element: int
    ) -> tuple[float, float] | None:
        """The low and high of one element of the argument *name*, where it has them."""
        if name not in self._bounds:
            return None
        low, high = (np.broadcast_to(bound, event) for bound in self._bounds[name])
        return float(low.reshape(-1)[element]), float(high.reshape(-1)[element])

    @staticmethod
    def _label(name: str, event: tuple[int, ...], element: int) -> str:
        """``'norm'``, or ``'coefficients[1]'`` for one element of an array argument."""
        if not event:
            return repr(name)
        where = ", ".join(str(int(i)) for i in np.unravel_index(element, event))
        return repr(f"{name}[{where}]")

    def _unresponsive(self, name: str, label: str, value: float) -> None:
        """Warn, once per argument, that a step left the output exactly as it was."""
        assert self.step is not None
        if name in self._flat:
            return
        self._flat.add(name)
        warnings.warn(
            f"ampere: the foreign callable {self._identity['callable']!r} did not respond to the "
            f"finite-difference step in {label}: at {value!r} a step of {self.step[name]!r} left "
            f"every element of its output bit-identical, so the gradient there is exactly zero. "
            f"Either the routine truly does not depend on {label} there (a clipped or saturated "
            f"regime), or the step is below the routine's working precision (float32 internals, "
            f"tabulated or rounded outputs), and a gradient-based fit is being misled. If it is "
            f"the second, pass a larger step=, or a callable jacobian=. ampere.core.check_jacobian "
            f"compares two steps. This is said once per "
            f"parameter.",
            UserWarning,
            stacklevel=2,
        )

    def _supplied(
        self,
        chosen: Sequence[int],
        grids: Sequence[np.ndarray],
        shared: bool,
        stacks: Sequence[np.ndarray],
        shape: tuple[int, ...],
    ) -> list[np.ndarray]:
        """The user's Jacobian, checked entry by entry."""
        jacobian: Any = self.jacobian
        count = len(grids)
        names = [self.arguments[index] for index in chosen]
        events = [stacks[index].shape[1:] for index in chosen]
        found = [np.empty((count, *shape, *event), dtype=np.float64) for event in events]

        def fill(rows: slice, supplied: Mapping[str, Any]) -> None:
            for name, event, target in zip(names, events, found, strict=True):
                if name not in supplied:
                    raise TransformationError(
                        f"the foreign Jacobian returned no entry for {name!r}, which is being "
                        f"differentiated; it returned {sorted(supplied)}."
                    )
                if isinstance(supplied[name], u.Quantity):
                    raise TransformationError(
                        f"the foreign Jacobian's entry for {name!r} is a Quantity in "
                        f"{supplied[name].unit}. Return bare numbers, in the output's declared "
                        f"unit per the argument's: dropping the unit here would hide a wrong one."
                    )
                entry = np.asarray(supplied[name], dtype=np.float64)
                rowed = (len(range(count)[rows]), *shape, *event)
                expected = rowed if self.vectorised else rowed[1:]
                if entry.shape != expected:
                    raise TransformationError(
                        f"the foreign Jacobian's entry for {name!r} has shape {entry.shape}; "
                        f"expected {expected}, the output's shape then the argument's."
                    )
                target[rows] = entry

        if self.vectorised and shared and count > 1:
            try:
                fill(slice(None), jacobian(grids[0].copy(), **self._stacked(stacks)))
                return found
            except self.failures:
                pass
        pooled = self._pooled(jacobian, grids, stacks, tuple(names))
        if pooled is not None:
            for row, given in enumerate(pooled):
                if not given.failed:
                    fill(slice(row, row + 1), given.value)
                    continue
                for target in found:
                    target[row] = np.nan
            return found
        for row, grid in enumerate(grids):
            try:
                fill(slice(row, row + 1), jacobian(grid.copy(), **self._keywords(stacks, row)))
            except self.failures:
                for target in found:
                    target[row] = np.nan
        return found

    # -- the refusals, worded once ------------------------------------------

    def step_lost(self, name: str, label: str, value: float, step: float | RelativeStep) -> str:
        """Why a step that rounding removes altogether is refused."""
        floor = " (or a smallest= for the relative one)" if isinstance(step, RelativeStep) else ""
        return (
            f"ampere: {self!r} cannot be differenced in {label}: at {value!r} the step "
            f"{step!r} is below the value's own float64 rounding, so value + step is "
            f"the value itself. Pass a larger step= for {name!r}{floor}, or a callable jacobian=."
        )

    def not_finite(self, name: str, label: str, value: float, step: float | RelativeStep) -> str:
        """Why a difference that is not finite, between outputs that are, is refused."""
        return (
            f"ampere: the finite difference of {self!r} in {label} is not finite at {value!r} "
            f"with the step {step!r}, although the routine's output is finite on both "
            f"sides of it: the step is too small for a change of that size. Pass a larger step= "
            f"for {name!r}, or a callable jacobian=."
        )

    def argument_moved(self, name: str, first: np.ndarray, rows: np.ndarray) -> str:
        """Why a call that breaks ``fixed_arguments=True`` is refused."""
        seen, was = self._apart(first, rows)
        return (
            f"ampere: {self!r} was declared fixed_arguments=True, and its argument {name!r} "
            f"changed: it was {was!r} at the first call and is now among {seen!r}. The "
            f"declaration lets a gradient-based engine run without this routine's derivative, "
            f"which would be missing from the fit. If {name!r} varies, drop fixed_arguments and "
            f"pass jacobian=, or use a gradient-free engine; if this is another fit at another "
            f"fixed value, build a ForeignFunction for it."
        )

    @staticmethod
    def _apart(first: np.ndarray, rows: np.ndarray) -> tuple[Any, Any]:
        """What a call was given and what the first one was, briefly."""
        was = (first[0] if len(first) == 1 else first[:3]).tolist()
        return np.unique(rows, axis=0)[:3].tolist(), was

    def call_moved(self, name: str, first: np.ndarray, rows: np.ndarray, accepted: bool) -> str:
        """Why a call that :class:`HeldArguments` holds is refused.

        *accepted* where the function was found and let through as a ``ForeignModel``'s;
        otherwise the walk did not see it, and this is the first that is known of it.
        """
        seen, was = self._apart(first, rows)
        if accepted:
            why = (
                "It was accepted because it belongs to a ForeignModel whose parameters are all "
                "held fixed, inside another piece, and that piece"
            )
            remedy = f"If {name!r} varies, give that ForeignModel a jacobian="
        else:
            why = (
                "The problem was accepted because this function was not found in any of its "
                "pieces (it is built at each call, say, or kept in a module-level dictionary), "
                "and the piece that uses it"
            )
            remedy = (
                f"If {name!r} varies, give the function a jacobian=, and hold it as an attribute "
                f"of the piece that calls it"
            )
        return (
            f"ampere: {self!r} has no derivative. {why} called it with another {name!r}: it was "
            f"{was!r} at the first evaluation and is now among {seen!r}, so this routine's "
            f"derivative would be missing from the fit. {remedy}, or use a gradient-free engine, "
            f"which this check does not concern. If nothing varies, and only the order or the "
            f"number of the calls does (a Python branch, or lax.scan or lax.map over several "
            f"constants), pass the constants in one call mapped with vmap, or, if you are sure, "
            f"pass capabilities= to the FittingProblem, which turns this check off."
        )

    def pooled_call(self, inner: Unheld) -> str:
        """Why a function that this one's routine calls is refused where there is an executor."""
        reason = (
            "It was declared fixed_arguments=True, which is checked at each call"
            if inner.declared
            else "It has no derivative, so a gradient-based fit has to check that it is always "
            "called with the same values"
        )
        last = (
            "drop fixed_arguments=True, if the fit needs no gradient"
            if inner.declared
            else "use a gradient-free engine; or, if you are sure that nothing varies, pass "
            "capabilities= to the FittingProblem, which turns this check off"
        )
        return (
            f"ampere: {inner.said} is called by the routine of {self!r}, which has an executor=. "
            f"{reason}, and that cannot be done inside a pool's calls: a value that varies there "
            f"could lose its derivative and nothing would say so. It is refused whether or not it "
            f"varies. Take the executor= off the outer function; or call the inner routine itself "
            f"there, with no ForeignFunction or ForeignModel round it, and pass whatever varies in "
            f"it as an argument of the outer function that is differentiated; or {last}."
        )

    def grid_moving(self) -> str:
        """What a grid that is a new one at every call may mean."""
        return (
            f"ampere: {self!r} has fixed arguments, and has now been called on more than "
            f"{_FIXED_GRIDS} different grids. If its grid follows a fitted parameter (a redshift, "
            f"say) and was cut from the graph (detach, stop_gradient, a numpy copy), that part of "
            f"the gradient is silently missing, and a gradient-based fit is wrong. Pass the "
            f"parameter as an argument with a jacobian= and shift the grid inside the callable, or "
            f"use a gradient-free engine. If the grids are only many channels or predictions, "
            f"nothing is wrong."
        )

    def no_jacobian(self) -> str:
        """Why a first derivative is refused."""
        if self.fixed_arguments:
            return (
                f"{self!r} was declared fixed_arguments=True, and a derivative with respect to "
                f"one of its arguments was asked for, so that argument varies. Drop the "
                f"declaration and pass jacobian=, or use a gradient-free engine."
            )
        return (
            f"{self!r} has no derivative: it is a host callable and no Jacobian was declared. "
            f"Pass jacobian= (a callable, or {FINITE_DIFFERENCE!r} with an explicit step=), or "
            f"use a gradient-free engine. If every argument is held fixed, declare "
            f"fixed_arguments=True, or, on a ForeignModel, every parameter fixed=True."
        )

    def no_second_derivative(self) -> str:
        """Why a second derivative is refused."""
        return (
            f"{self!r} has a first derivative only: its Jacobian is itself a host call, so a "
            f"Hessian through it does not exist."
        )

    def no_grid_derivative(self) -> str:
        """Why a derivative with respect to the coordinates is refused."""
        return (
            f"{self!r} was asked for a derivative with respect to its grid, and only its named "
            f"arguments have one. If the coordinates depend on a fitted parameter (a redshift, "
            f"say), pass that parameter as an argument and shift the grid inside the callable."
        )


# ---------------------------------------------------------------------------
# Finding them: the walk over a piece (W8.20)
# ---------------------------------------------------------------------------

#: Libraries whose arrays and classes are never looked into: none of them can hold a routine of
#: the user's except in an attribute of an instance, which is walked like any other.
_LIBRARIES = frozenset({"astropy", "jax", "jaxlib", "numpy", "pandas", "scipy", "torch", "xarray"})
_ATOMS = (str, bytes, bytearray, bool, int, float, complex)
_LIBRARY_ATOMS = (
    *(np.generic, type(None), types.ModuleType, types.CodeType),
    *(types.MemberDescriptorType, types.GetSetDescriptorType),
)
#: Mapping keys whose text says the same in every process, if their own class did not write it.
_TEXT_KEYS = (
    *(str, bytes, bool, int, float, complex, type(None), np.generic, enum.Enum, uuid.UUID),
    *(datetime.date, datetime.time, datetime.timedelta, decimal.Decimal, fractions.Fraction),
    pathlib.PurePath,
)
#: What an object prints that has no text of its own.
_ADDRESS = re.compile(r" at 0x[0-9a-fA-F]+")
#: Python's own class attributes, and the methods that make, copy or print an object rather
#: than compute with it: a routine named only there is not one the finished object runs.
_UNREAD_DUNDERS = frozenset(
    f"__{name}__"
    for name in (
        "abstractmethods annotate annotate_func annotations annotations_cache class_getitem copy "
        "dataclass_fields dataclass_params deepcopy del dict dir doc firstlineno getnewargs "
        "getnewargs_ex getstate init init_subclass match_args module new orig_bases parameters "
        "post_init qualname reduce reduce_ex replace repr set_name setstate sizeof slots "
        "static_attributes str subclasshook type_params weakref"
    ).split()
)
#: The commonest things that hold nothing, and the containers that hold only their items. By
#: ``id``, as the walk's caches are: hashing or comparing a class runs its metaclass's code.
_QUICK = frozenset(map(id, (str, bytes, bool, int, float, complex, type(None))))
_CONTAINERS = frozenset(map(id, (dict, list, tuple, set, frozenset, collections.deque)))
_DICT_VIEWS = (type({}.keys()), type({}.values()), type({}.items()))
_BOUND_BUILTINS = (types.BuiltinMethodType, types.MethodWrapperType)
#: Objects that are ways of calling something, and not a place where things are kept.
_CALLS: tuple[type, ...] = (
    *(types.FunctionType, types.MethodType, *_BOUND_BUILTINS, functools.partial, type),
    *(staticmethod, classmethod, property, functools.cached_property),
)


_FUNCTIONS = (ForeignFunction,)

# The walk runs none of the user's code. An isinstance test asks an object for its __class__,
# getattr reaches __getattr__ and properties, and iterating or printing one calls its methods;
# any of these can raise, load a file, or answer differently the second time. So the objects are
# read through type() and Python's own descriptors, which a class cannot override.


def _mro(cls: type) -> tuple[type, ...]:
    return type.__dict__["__mro__"].__get__(cls)


def _namespace(cls: type) -> Mapping[str, Any]:
    """A class's own dictionary, whatever its metaclass says."""
    return type.__dict__["__dict__"].__get__(cls)


def _field(owner: type, name: str, obj: Any) -> Any:
    """A built-in type's own attribute *name* of *obj*, whatever a subclass put over it."""
    return owner.__dict__[name].__get__(obj)


def _module(cls: type) -> str:
    """The top-level package *cls* says it is from."""
    named = _namespace(cls).get("__module__")
    if named is None:  # a class written in C keeps it in its name
        named = type.__dict__["__module__"].__get__(cls)
    return named.partition(".")[0] if type(named) is str else ""


def _library(cls: type) -> bool:
    return _module(cls) in _LIBRARIES


def _defines(cls: type, name: str) -> bool:
    return any(name in _namespace(base) for base in _mro(cls))


class _Unreadable(Exception):
    """An object keeps attributes where the walk will not ask for them."""


def _instance_dict(obj: Any) -> Mapping[str, Any]:
    """The attributes stored on *obj* itself; empty for one that has no dictionary."""
    kind = type(obj)
    if _is(kind, (threading.local,)):  # its dictionary is this thread's, a subclass's too
        return threading.local.__getattribute__(obj, "__dict__")
    replaced = False
    for cls in _mro(kind):
        stored = _namespace(cls).get("__dict__")
        if type(stored) is types.GetSetDescriptorType or type(stored) is types.MemberDescriptorType:
            kept = stored.__get__(obj)
            return kept if type(kept) is dict else dict(_raw_items(kept) or ())
        replaced |= stored is not None and type.__dict__["__dictoffset__"].__get__(kind) != 0
    if replaced:
        raise _Unreadable("its class replaces __dict__")
    return {}


def _raw_items(obj: Any) -> list[tuple[Any, Any]] | None:
    """A mapping's items as it keeps them, or None where it is not one of Python's own.

    A mapping class of a library's or the user's may make each value on request
    (an open ``.npz`` reads an array from the disk), so those are not iterated.
    """
    kind = type(obj)
    if issubclass(kind, dict):
        return list(dict.items(obj))
    if kind is types.MappingProxyType:
        return _raw_items(gc.get_referents(obj)[0])
    if _is(kind, (collections.UserDict,)):
        return _raw_items(_instance_dict(obj).get("data"))
    if _is(kind, (collections.ChainMap,)):
        merged: dict[Any, tuple[Any, Any]] = {}
        for layer in _instance_dict(obj).get("maps", []):  # the first to have a key wins
            kept = _raw_items(layer)
            if kept is None:
                return None
            for key, item in kept:
                # A key of another class is told apart by itself: comparing would call its __eq__.
                merged.setdefault(key if id(type(key)) in _QUICK else (id(key), None), (key, item))
        return list(merged.values())
    return None


def _prints_itself(cls: type, method: str) -> bool:
    """Whether *cls*'s text comes from Python or a library, and not from the user's code."""
    found = next((space[method] for c in _mro(cls) if method in (space := _namespace(c))), None)
    if type(found) is types.FunctionType:
        written = str(found.__globals__.get("__name__", "")).partition(".")[0]
        return written in _LIBRARIES or written in sys.stdlib_module_names
    if found is object.__str__:
        return _prints_itself(cls, "__repr__")
    return type(found) is types.WrapperDescriptorType


def _full_name(cls: type) -> str:
    """A class's module and qualified name, asking no metaclass."""
    module = _namespace(cls).get("__module__")
    if type(module) is not str:
        module = type.__dict__["__module__"].__get__(cls)
    return f"{module}.{type.__dict__['__qualname__'].__get__(cls)}"


def _key_text(key: Any) -> str | None:
    """A mapping key's text, where it is the same in every process; None where it is not known.

    It runs no code of the user's, so an object of a class of theirs has none.
    """
    kind = type(key)
    if kind is str:
        return key
    if kind is range:
        return str(key)
    if issubclass(kind, type):
        return _full_name(key)
    if issubclass(kind, (tuple, frozenset)):
        family = tuple if issubclass(kind, tuple) else frozenset
        members = [
            str.__repr__(member) if type(member) is str else _key_text(member)
            for member in family.__iter__(key)
        ]
        if None in members:
            return None
        named = cast("list[str]", members)  # no None among them
        listed = ", ".join(named if family is tuple else sorted(named))
        return f"{'' if kind is tuple else type.__dict__['__name__'].__get__(kind)}({listed})"
    if _prints_itself(kind, "__str__") and (issubclass(kind, _TEXT_KEYS) or _library(kind)):
        text = str(key)
        return None if _ADDRESS.search(text) else text
    if issubclass(kind, enum.Enum):
        return f"{_field(type, '__name__', kind)}.{_instance_dict(key)['_name_']}"
    return None


def _shifts(key: Any) -> bool:
    """Whether *key* is, or has in it, a set whose text is in an order of the process's own."""
    if type(key) is frozenset:
        numbers = all(issubclass(type(member), (int, float)) for member in key)
        return len(key) > 1 and not numbers
    return type(key) is tuple and any(map(_shifts, key))


def _key_text_w8_0(key: Any) -> str | None:
    """The text W8.0 gave a key of a mapping that a model holds itself: ``str``, whatever it is.

    None where that text was a new one in every process, so that there is no hash to keep.
    """
    if type(key) is str:
        return key
    with contextlib.suppress(Exception):
        text = f"{key}"
        return None if _ADDRESS.search(text) or _shifts(key) else text
    return None


def _codes(function: types.FunctionType) -> list[types.CodeType]:
    """*function*'s code and that of every function written inside it."""
    codes = [function.__code__]
    for code in codes:  # which grows as it is read
        codes.extend(const for const in code.co_consts if isinstance(const, types.CodeType))
    return codes


def _named_globals(function: types.FunctionType) -> Iterator[tuple[str, ForeignFunction]]:
    """The module-level foreign functions *function*'s own code names, inner functions included."""
    names = function.__globals__
    for code in _codes(function):
        held = [n for n in code.co_names if issubclass(type(dict.get(names, n)), ForeignFunction)]
        if held:  # co_names holds attribute names too, so ask the instructions
            read = {
                i.argval for i in dis.get_instructions(code) if i.opname.startswith("LOAD_GLOBAL")
            }
            yield from ((name, names[name]) for name in held if name in read)


#: Where Python's own wrappers keep the function they call.
_WRAPPERS: tuple[tuple[type, str], ...] = (
    *((staticmethod, "__func__"), (classmethod, "__func__"), (property, "fget")),
    *((functools.partial, "func"), (types.MethodType, "__func__")),
)


def _behind(value: Any) -> tuple[list[types.FunctionType], bool]:
    """Every Python function a class attribute may call, and whether one could not be read.

    Through decorators: ``__wrapped__``, the closure of the function that a decorator
    returned, and what a ``partialmethod``, a ``cached_property`` or a wrapper object of
    the user's keeps. One written in C is closed: it may call what it replaced.
    """
    functions: list[types.FunctionType] = []
    closed = False
    looked, todo = {id(value): value}, [value]
    while todo:
        item = todo.pop()
        kind = type(item)
        inner: list[Any] = []
        if kind is types.FunctionType:
            functions.append(item)
            for cell in item.__closure__ or ():
                with contextlib.suppress(ValueError):  # not yet assigned
                    inner.append(cell.cell_contents)
            inner.append(item.__dict__.get("__wrapped__"))
        elif wrapper := next((pair for pair in _WRAPPERS if issubclass(kind, pair[0])), None):
            inner.append(_field(*wrapper, item))
            if wrapper[0] is functools.partial:
                inner.extend(_field(functools.partial, "args", item))
        elif (
            not issubclass(kind, (type, ForeignFunction))
            and _callable(kind)
            and not _is(kind, _known_types()[1])
        ):
            with contextlib.suppress(Exception):
                inner.extend(_instance_dict(item).values())
            for name, slot in ((n, s) for c in _mro(kind) for n, s in _namespace(c).items()):
                if type(slot) is types.MemberDescriptorType:
                    with contextlib.suppress(Exception):
                        inner.append(slot.__get__(item))
                elif name in ("__call__", "__get__") and type(slot) is types.FunctionType:
                    inner.append(slot)
            compiled = type(_attribute(kind, "__call__")) is types.WrapperDescriptorType
            own = _library(kind) or _module(kind) in sys.stdlib_module_names
            if compiled and not own and not any(type(v) is types.FunctionType for v in inner):
                closed = True
        for found in inner:
            if id(found) not in looked:
                looked[id(found)] = found
                todo.append(found)
    return functions, closed


def _attribute(cls: type, name: str) -> Any:
    """What *cls* has under *name*, by its real base classes."""
    return next((space[name] for c in _mro(cls) if name in (space := _namespace(c))), None)


def _callable(kind: type) -> bool:
    return _defines(kind, "__call__") or _defines(kind, "__get__")


def _plain_data(value: Any) -> bool:
    """A built-in container of numbers and text, or a numeric array: nothing to look into.

    Only a short cut, for a piece that keeps a large table as tuples or small arrays.
    """
    kind = type(value)
    if kind is np.ndarray:
        return not value.dtype.hasobject
    if kind is dict:
        return _QUICK.issuperset(map(id, map(type, value.values()))) and _QUICK.issuperset(
            map(id, map(type, value))
        )
    return id(kind) in _CONTAINERS and _QUICK.issuperset(map(id, map(type, value)))


def _is(kind: type, bases: tuple[type, ...]) -> bool:
    """``issubclass`` by the real base classes, asking no metaclass."""
    return any(base is wanted for base in _mro(kind) for wanted in bases)


def _members(cls: type) -> list[tuple[str, Any, type, str]]:
    """What an instance of *cls* finds on its class: name, value, the class it is on, and why.

    One value for each name, the one attribute lookup finds, so a default that a
    subclass replaced does not count. A base class's version is still used where
    the method over it calls it, by ``super()`` or by the base's name, under a decorator
    or not, or where the method over it cannot be read; it is listed too, and the last
    item is the name that led to it.
    """
    spaces = [(base, _namespace(base)) for base in _mro(cls)]
    while spaces and (_module(spaces[-1][0]) == "builtins" or _library(spaces[-1][0])):
        spaces.pop()
    first: dict[str, int] = {}
    for index, (_, space) in enumerate(spaces):
        for name in list(space):
            first.setdefault(name, index)
    chosen = [(index, name, name) for name, index in first.items() if name not in _UNREAD_DUNDERS]
    listed = {(index, name) for index, name, _ in chosen}
    members = []
    for index, name, why in chosen:  # which grows as it is read
        base, space = spaces[index]
        value = space[name]
        if _module(base) != "builtins" and not _library(base):
            members.append((name, value, base, why))
        functions, closed = _behind(value)
        called = {used for f in functions for code in _codes(f) for used in code.co_names}
        for used in sorted(
            ((called & first.keys()) - _UNREAD_DUNDERS) | ({name} if closed else set())
        ):
            above = range(index + 1, len(spaces))
            if "super" not in called and not closed:
                above = [n for n in above if _field(type, "__name__", spaces[n][0]) in called]
            above = range(above[0], len(spaces)) if above else above
            later = next((n for n in above if used in spaces[n][1]), None)
            if later is not None and (later, used) not in listed:
                listed.add((later, used))
                chosen.append((later, used, why))
    return members


class _Holding(NamedTuple):
    """One thing an object holds."""

    #: The segment of the path that leads to it.
    name: str
    value: Any
    #: The class it is an attribute of, where it is one of a class.
    owner: type | None = None
    #: What the segment does not say: that it is a key and of what type, so that two holdings
    #: whose paths read the same are still told apart.
    kind: str = ""
    #: Whether nothing says, in another process, which key of the mapping this one is.
    unpaired: bool = False


def _held(
    obj: Any, members: Callable[[type], Any], key_text: Callable[[Any], str | None] = _key_text
) -> list[Iterator[_Holding]]:
    """What *obj* holds, one level down, in parts that can fail one by one."""
    kind = type(obj)
    if issubclass(kind, np.ndarray):
        return [_items_of_array(obj)]
    if issubclass(kind, type):
        return [(_Holding(name, value, owner) for name, value, owner, _ in members(obj))]
    parts = [_items(obj, kind, key_text)]
    if id(kind) not in _CONTAINERS:
        parts.append(_called(obj, kind))
        parts.append(_attributes(obj, kind))
        if kind is not types.FunctionType:
            parts.append(_class_attributes(obj, kind, members))
    return parts


def _items_of_array(obj: Any) -> Iterator[_Holding]:
    if np.ndarray.dtype.__get__(obj).hasobject:
        for index, item in enumerate(np.ndarray.flat.__get__(obj)):
            yield _Holding(str(index), item)


def _items(obj: Any, kind: type, key_text: Callable[[Any], str | None]) -> Iterator[_Holding]:
    """The items of a container."""
    stored = _raw_items(obj)
    if stored is not None:
        texts = [(type(key), key_text(key)) for key, _ in stored]
        said = collections.Counter((id(cls), text) for cls, text in texts)
        for (cls, text), (key, item) in zip(texts, stored, strict=True):
            named = type.__dict__["__name__"].__get__(cls)
            if id(type(item)) not in _QUICK:
                lost = len(stored) > 1 and (text is None or said[id(cls), text] > 1)
                label = f"[{named}]" if text is None else text
                yield _Holding(label, item, None, "key " + _full_name(cls), lost)
            if id(cls) not in _QUICK:
                # Which key it is matters only with its item, and that is named above.
                yield _Holding(f"key[{named}]", key)
    elif kind is types.MappingProxyType or issubclass(kind, _DICT_VIEWS):
        yield _Holding("mapping", gc.get_referents(obj)[0])
    for sequence in (list, tuple, collections.deque):
        if issubclass(kind, sequence):
            for index, item in enumerate(sequence.__iter__(obj)):
                if id(type(item)) not in _QUICK:
                    yield _Holding(str(index), item)
    for group in (set, frozenset):
        if issubclass(kind, group):
            # No order that another process would share, so the members share a name.
            yield from (_Holding("{}", item) for item in group.__iter__(obj))


def _called(obj: Any, kind: type) -> Iterator[_Holding]:
    """What a function, a method or a wrapper of one computes with."""
    if kind is types.FunctionType:
        yield from (_Holding(name, value) for name, value in _named_globals(obj))
        for name, cell in zip(obj.__code__.co_freevars, obj.__closure__ or (), strict=True):
            with contextlib.suppress(ValueError):  # named, and not yet assigned
                yield _Holding(name, cell.cell_contents)
        yield from (_Holding("defaults", item) for item in obj.__defaults__ or ())
        yield from (_Holding(name, item) for name, item in (obj.__kwdefaults__ or {}).items())
    elif kind is types.MethodType:
        yield _Holding("self", obj.__self__)
        yield _Holding("func", obj.__func__)
    elif any(kind is bound for bound in _BOUND_BUILTINS):
        yield _Holding("self", obj.__self__)
    elif issubclass(kind, functools.partial):
        yield _Holding("func", _field(functools.partial, "func", obj))
        for index, item in enumerate(_field(functools.partial, "args", obj)):
            yield _Holding(str(index), item)
        for name, item in _field(functools.partial, "keywords", obj).items():
            yield _Holding(name, item)
    elif issubclass(kind, (staticmethod, classmethod)):
        owner = staticmethod if issubclass(kind, staticmethod) else classmethod
        yield _Holding("func", _field(owner, "__func__", obj))
    elif issubclass(kind, property):
        yield _Holding("get", _field(property, "fget", obj))


def _attributes(obj: Any, kind: type) -> Iterator[_Holding]:
    """What is stored on *obj* itself."""
    named = () if issubclass(kind, dict) or _raw_items(obj) is None else ("data", "maps")
    for name, value in _instance_dict(obj).items():
        if name not in named:
            yield _Holding(name if type(name) is str else _key_text(name) or "[]", value)


def _class_attributes(obj: Any, kind: type, members: Callable[[type], Any]) -> Iterator[_Holding]:
    """What attribute lookup on *obj* finds on its class, and its slots."""
    try:
        attributes = _instance_dict(obj)
    except _Unreadable:  # which _attributes has said
        attributes = {}
    for name, value, owner, why in members(kind):
        if type(value) is types.MemberDescriptorType:  # a slot, its name mangled or not
            with contextlib.suppress(AttributeError):
                yield _Holding(name, value.__get__(obj, owner))
        elif (
            why not in attributes
            or _defines(type(value), "__set__")
            or _defines(type(value), "__delete__")
        ):
            yield _Holding(name, value, owner)


@functools.cache
def _known_types() -> tuple[tuple[type, ...], tuple[type, ...], type]:
    """What is never looked into, the pieces a problem is made of, and ``ForeignModel``."""
    from .foreign_model import ForeignModel
    from .kernels import Kernel
    from .likelihood import ChannelCoupling, GPSolver, LikelihoodFamily, NoiseModel
    from .parameter import BufferSet, ParameterSet
    from .transform import Model, Transformation

    pieces = (Model, Transformation, NoiseModel, Kernel, LikelihoodFamily, GPSolver)
    closed = (np.dtype, ParameterSet, BufferSet)
    return closed, (*pieces, ChannelCoupling), ForeignModel


def _by_id(function: Callable[..., Any]) -> Callable[..., Any]:
    """:func:`functools.cache` on the first argument's ``id``: a class may refuse to be hashed."""
    kept: dict[Any, tuple[Any, Any]] = {}

    def cached(cls: type, *rest: Any) -> Any:
        key = (id(cls), *map(id, rest))
        if key not in kept:
            kept[key] = ((cls, *rest), function(cls, *rest))
        return kept[key][1]

    return cached


@dataclasses.dataclass
class WalkNotes:
    """What a walk could not do, for :func:`warn_walk` to say. Each by the path it is at."""

    #: The objects that could not be read, and why.
    unreadable: dict[str, str] = dataclasses.field(default_factory=dict)
    #: The mappings with a function under a key that has no lasting text.
    unpaired: dict[str, str] = dataclasses.field(default_factory=dict)
    #: The functions of pieces reached only through something that points back, and so left out.
    aside: dict[str, ForeignFunction] = dataclasses.field(default_factory=dict)

    def add(self, other: WalkNotes, prefix: str = "") -> None:
        for field in dataclasses.fields(self):
            mine, theirs = getattr(self, field.name), getattr(other, field.name)
            for path, what in theirs.items():
                mine.setdefault(".".join(filter(None, (prefix, path))), what)


@dataclasses.dataclass
class _Found:
    """What one walk brings back."""

    #: The functions, by path; several where only a set's members, say, tell the paths apart.
    #: Each with the whole of its way there, which says more than the path's text.
    functions: dict[str, list[tuple[tuple[str, ...], ForeignFunction]]]
    #: Every ``ForeignModel`` met.
    models: list[Any]
    notes: WalkNotes


class _Entry(NamedTuple):
    """Something to look at, in the order to look: least private, then shortest, then by the
    text of the path and of the way, so that two walks agree in any two processes."""

    private: int
    depth: int
    path: str
    way: tuple[str, ...]
    order: int
    obj: Any
    #: The classes whose attributes led here.
    owners: tuple[type, ...] = ()
    #: The pieces passed through, and the first object after the last of them that keeps things.
    anchors: tuple[Any, ...] = ()
    gate: Any = None
    #: The mappings passed through at a key with no lasting text.
    unpaired: tuple[tuple[str, str], ...] = ()


#: What each walk found, while :func:`walking_once` is in force.
_WALKED: contextvars.ContextVar[dict[Any, tuple[Any, _Found]] | None] = contextvars.ContextVar(
    "ampere_walked", default=None
)


@contextlib.contextmanager
def walking_once() -> Iterator[None]:
    """Make each walk once, for a caller that asks the same question several times.

    Only where nothing that was walked can change in between.
    """
    if _WALKED.get() is not None:
        yield
        return
    token = _WALKED.set({})
    try:
        yield
    finally:
        _WALKED.reset(token)


def _walk(roots: Mapping[str, object], *, aside: bool = True) -> _Found:
    known = _WALKED.get()
    if known is None:
        return _walk_now(roots, aside=aside)
    key = (aside, *((name, id(root)) for name, root in roots.items()))
    if key not in known:  # with the roots, so that no id is reused
        known[key] = (tuple(roots.values()), _walk_now(roots, aside=aside))
    return known[key][1]


def _walk_now(roots: Mapping[str, object], *, aside: bool = True) -> _Found:
    closed, pieces, foreign_model = _known_types()
    model_class = pieces[0]
    # Both for this walk only: a class can change between two.
    members = _by_id(_members)
    is_a = _by_id(_is)

    def skipped(value: Any) -> bool:
        kind = type(value)
        if id(kind) in _QUICK:
            return True
        if issubclass(kind, type):
            return _library(value) or _module(value) in ("builtins", "ampere")
        if is_a(kind, _ATOMS):  # one of a class of the user's may have attributes besides
            return _module(kind) == "builtins" or not _instance_dict(value)
        return is_a(kind, _LIBRARY_ATOMS) or is_a(kind, closed)

    def array(value: Any) -> bool:
        """A library's own array or table, whose contents are data. numpy's are read for objects."""
        kind = type(value)
        return _library(kind) and _defines(kind, "__array__") and not issubclass(kind, np.ndarray)

    def leads_back(gate: Any, anchors: tuple[Any, ...]) -> bool:
        """Whether *gate* holds a piece it was reached from, without going through another."""
        wanted, looked, todo = {id(piece) for piece in anchors}, {id(gate): gate}, [gate]
        while todo:
            for part in _held(todo.pop(), members):
                with contextlib.suppress(Exception):  # reported when the walk itself comes to it
                    for holding in part:
                        value = holding.value
                        if id(value) in wanted:
                            return True
                        if (
                            id(value) in looked
                            or skipped(value)
                            or is_a(type(value), pieces)
                            or is_a(type(value), _FUNCTIONS)
                            or array(value)
                        ):
                            continue
                        looked[id(value)] = value
                        todo.append(value)
        return False

    found = _Found({}, [], WalkNotes())
    order = itertools.count()
    queue = [_Entry(0, 0, name, (name,), next(order), root) for name, root in roots.items()]
    seen: dict[int, Any] = {}  # the object too, so that no id is reused during the walk
    back: dict[int, bool] = {}
    passed_over: dict[str, Any] = {}
    while queue:
        at = heapq.heappop(queue)
        obj, anchors, gate = at.obj, at.anchors, at.gate
        kind = type(obj)
        if id(obj) in seen:
            continue
        if issubclass(kind, ForeignFunction):
            seen[id(obj)] = obj
            found.functions.setdefault(at.path, []).append((at.way, obj))
            found.notes.unpaired.update(at.unpaired)
            continue
        # A class that keeps a list of its instances does not make each hold the others.
        if at.owners and _is(obj if issubclass(kind, type) else kind, at.owners):
            continue
        if is_a(kind, pieces):
            # Nor does a project that holds the piece make the piece hold the project's others.
            if anchors and gate is not None:
                if id(gate) not in back:
                    back[id(gate)] = leads_back(gate, anchors)
                if back[id(gate)]:
                    passed_over.setdefault(at.path, obj)
                    continue
            anchors, gate = (*anchors, obj), None
        elif gate is None and not issubclass(kind, _CALLS):
            gate = obj
        seen[id(obj)] = obj
        if is_a(kind, (foreign_model,)):
            found.models.append(obj)
        if array(obj):
            continue
        # A model's own mappings keep the names that W8.0 gave their keys.
        own = at.depth == 1 and len(anchors) == 1 and is_a(type(anchors[0]), (model_class,))
        for part in _held(obj, members, _key_text_w8_0_first if own else _key_text):
            while True:
                try:
                    holding = next(part, None)
                except Exception as error:
                    _note_unreadable(found.notes, at.path, kind, error)
                    break
                if holding is None:
                    break
                path = f"{at.path}.{holding.name}" if at.path else holding.name
                try:
                    if skipped(holding.value) or _plain_data(holding.value):
                        continue
                except Exception as error:
                    _note_unreadable(found.notes, path, type(holding.value), error)
                    continue
                lost = ((at.path, _full_name(type(obj))),) if holding.unpaired else ()
                entry = _Entry(
                    at.private + holding.name.startswith("_"),
                    at.depth + 1,
                    path,
                    (*at.way, holding.kind + holding.name),
                    next(order),
                    holding.value,
                    at.owners if holding.owner is None else (*at.owners, holding.owner),
                    anchors,
                    gate,
                    (*at.unpaired, *lost),
                )
                heapq.heappush(queue, entry)
    beside = {path: obj for path, obj in passed_over.items() if id(obj) not in seen}
    if aside and beside:
        known = _identities(found)
        for path, function in _named(_walk(beside, aside=False)).items():
            if id(function) not in known:
                found.notes.aside[path] = function
    return found


def _key_text_w8_0_first(key: Any) -> str | None:
    text = _key_text_w8_0(key)
    return _key_text(key) if text is None else text


def _note_unreadable(notes: WalkNotes, path: str, kind: type, error: Exception) -> None:
    why = str(error) if type(error) is _Unreadable else type(error).__name__
    notes.unreadable.setdefault(path, f"a {_field(type, '__name__', kind)}, {why}")


def _identities(found: _Found) -> set[int]:
    return {id(function) for held in found.functions.values() for _, function in held}


def warn_walk(notes: WalkNotes) -> None:
    """Say what the walk had to leave out, one warning for each kind."""

    def say(text: str) -> None:
        warnings.warn(f"ampere: {text}", UserWarning, stacklevel=4)

    at = {path: path or "the object itself" for path in (*notes.unreadable, *notes.unpaired)}
    if notes.unreadable:
        listed = "; ".join(f"{at[path]} ({why})" for path, why in notes.unreadable.items())
        say(
            f"could not look for foreign functions inside {listed}. If one is held there, "
            f"swapping its routine moves no hash, so a cached artefact could be served for the "
            f"wrong one, and a gradient engine may not refuse it before it starts. Hold the "
            f"ForeignFunction as an attribute of the piece that calls it, or give the piece a "
            f"number that you change with the routine: "
            f"self.register_buffer('routine_version', 2.0)."
        )
    if notes.unpaired:
        listed = "; ".join(f"{at[path]} (a {what})" for path, what in notes.unpaired.items())
        say(
            f"which key goes with which foreign function is not recorded for {listed}: a key "
            f"there has no text that another process would share. Exchanging two of its routines "
            f"moves no hash, so a cached artefact could be served for the wrong one. Use keys "
            f"that are text, numbers, enumeration members, units, or tuples of these."
        )
    if notes.aside:
        listed = "; ".join(f"{path} = {held!r}" for path, held in notes.aside.items())
        say(
            f"a foreign function is not recorded: {listed}. It belongs to another piece, which "
            f"is reached only through an object that also points back to the piece it was "
            f"reached from, as a project holding every piece would. If this piece computes with "
            f"it, hold that other piece, or the ForeignFunction, as an attribute of this one; "
            f"otherwise swapping the routine moves no hash and a gradient engine does not refuse "
            f"it before it starts. If it does not, nothing is wrong."
        )


def _named(found: _Found) -> dict[str, ForeignFunction]:
    """The functions by path, those that share one numbered by their way there and what they are."""
    named: dict[str, ForeignFunction] = {}
    for path, held in sorted(found.functions.items()):
        if len(held) == 1:
            named[path] = held[0][1]
            continue
        held.sort(key=lambda pair: (pair[0], json.dumps(pair[1].describe(), sort_keys=True)))
        named.update({f"{path}#{n}": function for n, (_, function) in enumerate(held, 1)})
    return named


def held_foreign_functions(
    roots: Mapping[str, object], *, notes: WalkNotes | None = None
) -> dict[str, ForeignFunction]:
    """Every :class:`ForeignFunction` the *roots* hold, at any depth, by where it is.

    A path is the root's name, then the attributes, keys, positions and closure
    variables that lead to the function, dotted; the empty root name adds
    nothing. Each object, a function included, is recorded once, by its least
    private and then shortest path, so a cycle ends the walk and a cache filled
    during a run does not rename what a public attribute already leads to.

    **The walk runs none of the user's code**: no ``__getattr__``, property,
    iterator, ``__str__``, ``__hash__`` or ``__eq__``. An object that cannot be read
    is left out, and what it is beside is not; what was left out is put in *notes*,
    or warned about where that is not given. The one exception is a mapping that a
    model holds itself, whose keys are named by ``str`` as W8.0 named them.

    **Seen**: attributes and ``__slots__``, lists, tuples, sets, deques, object
    arrays and dictionaries (their keys too), closures, default arguments,
    :func:`functools.partial`, bound methods, wrappers with ``__wrapped__``, a
    held class, the class attributes and methods that attribute lookup would
    find, and a module global that a method or a held function names itself.
    **Not seen**: one reached through a second function's global, built inside a
    method at each call, made on request by a mapping of the user's or a
    library's, behind a weak reference, in a generator, or inside a compiled
    object; and a routine called without a :class:`ForeignFunction` round it.
    The table is ``lowering.md`` §8.1's.
    """
    found = _walk(roots)
    _hand_over(found, notes)
    return _named(found)


def _hand_over(found: _Found, notes: WalkNotes | None) -> None:
    if notes is None:
        warn_walk(found.notes)
    else:
        notes.add(found.notes)


def _directly_held(owner: object, notes: WalkNotes) -> dict[str, ForeignFunction]:
    """What W8.0 recorded of a model, by its own recipe, so that those hashes stand.

    Its attributes, and the items of a list, tuple or mapping among them. So a mapping
    of the user's own class is read here, once for each record, and only here; a
    library's cannot hold a ``ForeignFunction`` and may load a file for each value.
    """
    direct: dict[str, ForeignFunction] = {}
    attributes = _instance_dict(owner).items()
    for name, value in sorted(attributes, key=lambda pair: str(pair[0])):
        kind = type(value)
        if issubclass(kind, ForeignFunction):
            direct[name] = value
            continue
        if _library(kind) or _plain_data(value):
            continue
        # isinstance, and not issubclass, so that an object which says it is a mapping, as a
        # proxy round one does, is named as W8.0 named it. This asks it for its __class__.
        try:
            listed = isinstance(value, (list, tuple))
            if not listed and not isinstance(value, Mapping):
                continue
        except Exception as error:  # the walk has looked into it, but for a mapping's items
            if _is(kind, (Mapping,)) and _raw_items(value) is None:
                _note_unreadable(notes, name, kind, error)
            continue
        try:
            if listed:
                items = [(str(index), item) for index, item in enumerate(value)]
            else:
                mapping = cast("Mapping[Any, Any]", value)
                items = [(_key_text_w8_0(key), item) for key, item in mapping.items()]
        except Exception as error:
            # W8.0 raised here. Python's own containers are read all the same, by the walk.
            if _raw_items(value) is None and not issubclass(kind, (list, tuple)):
                _note_unreadable(notes, name, kind, error)
            continue
        for text, item in items:
            if text is not None and issubclass(type(item), ForeignFunction):
                direct[f"{name}.{text}"] = item
    return direct


def _with_direct(
    model: object, found: dict[str, ForeignFunction], notes: WalkNotes
) -> dict[str, ForeignFunction]:
    try:
        direct = _directly_held(model, notes)
    except Exception:  # a class that replaces __dict__, which the walk has noted
        return found
    named = {id(function) for function in direct.values()}
    held = dict(direct)
    for path, function in found.items():
        if id(function) not in named:
            while path in held:  # W8.0 kept one function of two whose paths read the same
                path += "'"
            held[path] = function
    return dict(sorted(held.items()))


def model_foreign_functions(
    model: object, *, notes: WalkNotes | None = None
) -> dict[str, ForeignFunction]:
    """:func:`held_foreign_functions` of one model, with every direct holding named.

    A function that a model holds directly in two places, itself or in a list,
    tuple or mapping, is recorded at both, as it was before the walk (W8.0), so
    that the hashes of such a model are what they were.
    """
    found = _walk({"": model})
    held = _with_direct(model, _named(found), found.notes)
    _hand_over(found, notes)
    return held


def foreign_callables(owner: object) -> dict[str, dict[str, Any]]:
    """Every :class:`ForeignFunction` *owner* holds, described, by where it is.

    :func:`model_foreign_functions`, as plain data. What
    :func:`~ampere.results.provenance.model_fingerprint` folds into a model's
    identity, so a native model with a foreign piece inside it is identified by
    that piece without its author writing a ``describe()``. A direct attribute is
    named by itself and an item of a container by ``attribute.key``, as before the
    walk went deeper (W8.20). What was left out is reported by the problem's own
    walk (:attr:`~ampere.core.FittingProblem.foreign_functions`), not here.
    """
    found = model_foreign_functions(owner, notes=WalkNotes())
    return {path: function.describe() for path, function in found.items()}


def underivable_functions(
    roots: Mapping[str, object], *, notes: WalkNotes | None = None
) -> dict[str, ForeignFunction]:
    """The foreign functions under *roots* that no gradient passes through, by where they are.

    One is enough to make the piece that holds it non-differentiable
    (``lowering.md`` §8.1). Left out: a function with a derivative on its own
    backend, one declared ``fixed_arguments=True``, and the one a
    :class:`~ampere.core.ForeignModel` calls when no free parameter of that model
    reaches it, which the model works out for itself, whether it is the problem's
    model or a part of another piece. What such a part is called with is checked while
    a gradient is asked for (:class:`HeldArguments`).
    """
    found = _walk(roots)
    named = _named(found)
    for name, root in roots.items():
        if _is(type(root), _known_types()[1][:1]):
            direct = _with_direct(root, {}, found.notes)
            known = {id(function) for function in named.values()}
            for path, function in direct.items():
                if id(function) not in known:
                    named.setdefault(".".join(filter(None, (name, path))), function)
    _hand_over(found, notes)
    settled = _settled(found)
    return {
        path: function
        for path, function in named.items()
        if not (function.DIFFERENTIABLE or function.fixed_arguments or id(function) in settled)
    }


def _settled(found: _Found) -> set[int]:
    """The functions met that some ``ForeignModel`` says no free parameter of its own reaches."""
    settled: set[int] = set()
    for model in found.models:
        with contextlib.suppress(Exception):  # an overridden property: not known to be fixed
            settled.update(map(id, model._foreign_held_fixed()))
    return settled


def functions_held_fixed(roots: Mapping[str, object]) -> dict[str, ForeignFunction]:
    """Those that :func:`underivable_functions` leaves out on a ``ForeignModel``'s word.

    They have no derivative, and what they are called with is for :class:`HeldArguments`
    to check.
    """
    found = _walk(roots)
    settled = _settled(found)
    return {
        path: function
        for path, function in _named(found).items()
        if id(function) in settled and not function.DIFFERENTIABLE
    }
