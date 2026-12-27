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
import pathlib
import sys
import types
import uuid
import warnings
from collections.abc import Callable, Iterator, Mapping, Sequence
from typing import Any, ClassVar

import astropy.units as u
import numpy as np

from .exceptions import TransformationError

__all__ = [
    "FINITE_DIFFERENCE",
    "ForeignDerivativeError",
    "ForeignFunction",
    "callable_identity",
    "foreign_callables",
    "held_foreign_functions",
    "hold_nested_arguments",
    "model_foreign_functions",
    "underivable_functions",
    "warn_unreadable",
]

#: The one string ``jacobian=`` accepts: forward differences with an explicit step.
FINITE_DIFFERENCE = "finite-difference"


#: How many units in the last place a fixed argument may differ by between two
#: calls: what the same arithmetic gives compiled and uncompiled, and no more.
_FIXED_ULPS = 64
#: What the same arithmetic may leave where the other call has an exact zero (1 - 0.9 - 0.1).
_FIXED_ZERO = 1e-15
#: How many grids a function with fixed arguments may be called on before it says so. A grid
#: for each channel and each prediction is a handful; one that follows a parameter is a new
#: one at every evaluation.
_FIXED_GRIDS = 64
_PRECISION = {"float16": 2.0**-10, "bfloat16": 2.0**-7, "float32": 2.0**-23}


class ForeignDerivativeError(TransformationError):
    """A derivative was asked of a foreign function that does not have it.

    Raised for a first derivative when no ``jacobian=`` was declared, for any
    second derivative (a declared Jacobian is itself a host call), and for a
    derivative with respect to the coordinates. Raised too by a finite
    difference whose step is lost in the rounding of the value it is added to,
    or whose quotient is not finite although the routine's outputs are.
    """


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
        ``None`` (no derivative), ``"finite-difference"``, or a callable with
        *fn*'s own signature returning ``{argument: d output / d argument}``,
        each entry of shape ``(*shape, *argument shape)``.
    step
        The forward-difference step, in each argument's own unit: one number
        for every argument, or a mapping naming each. Required by
        ``"finite-difference"`` and refused otherwise. A gradient costs one call
        per differentiated argument element. **The step is absolute**, not a
        fraction of the value, and should be small beside the parameter's scale.

        **A step too small to measure anything is not passed over.** One lost in
        the rounding of the value (1e-5 at 1e12), or one whose difference is not
        finite, raises :class:`ForeignDerivativeError`. One that leaves the whole
        output bit-identical gives a slope of zero and warns, once per parameter:
        *fn* may truly be flat there, or may work in float32 inside and never
        have seen the step.

        **It can leave the prior's support**: at a value within one step of the
        upper bound, *fn* is called beyond it. A negative step differences
        backwards, which moves the trouble to the lower bound. An exception named
        in *failures* makes the gradient NaN there; any other stops the run.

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

    def __init__(
        self,
        fn: Callable[..., Any],
        arguments: Sequence[str],
        *,
        shape: Sequence[int] | None = None,
        dtype: Any = "float64",
        jacobian: str | Callable[..., Mapping[str, Any]] | None = None,
        step: float | Mapping[str, float] | None = None,
        vectorised: bool = False,
        failures: Sequence[type[Exception]] = (),
        version: str | None = None,
        fixed_arguments: bool = False,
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
        if isinstance(jacobian, str) and jacobian != FINITE_DIFFERENCE:
            raise TransformationError(
                f"jacobian= takes a callable, {FINITE_DIFFERENCE!r} or None, got {jacobian!r}."
            )
        if jacobian is not None and not isinstance(jacobian, str) and not callable(jacobian):
            raise TransformationError(f"jacobian= is not callable: {jacobian!r}.")
        if fixed_arguments and jacobian is not None:
            raise TransformationError(
                "fixed_arguments=True says that no argument varies, so there is nothing for "
                "jacobian= to differentiate. Give one or the other."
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
        #: Set by :meth:`hold_arguments`: the same check, on a ``ForeignModel``'s word.
        self._held_fixed = False
        #: Each argument as :meth:`_check_fixed` first saw it, and its dtype's precision.
        self._first: dict[str, tuple[np.ndarray, float]] = {}
        #: A digest of each grid seen, until there are too many: see :meth:`_check_grid`.
        self._grids: set[bytes] | None = set()
        self._identity = callable_identity(fn, version=version)
        self._jacobian_identity: Any = (
            callable_identity(jacobian, version=version) if callable(jacobian) else jacobian
        )

    def _steps(self, step: float | Mapping[str, float] | None) -> dict[str, float] | None:
        if self.jacobian != FINITE_DIFFERENCE:
            if step is not None:
                raise TransformationError(f"step= belongs to jacobian={FINITE_DIFFERENCE!r} only.")
            return None
        if step is None:
            raise TransformationError(
                f"jacobian={FINITE_DIFFERENCE!r} needs an explicit step=, in each argument's own "
                f"unit: a step right for a temperature in kelvin is wrong for an index of order "
                f"one, and ampere will not guess it. Give one number, or a mapping over "
                f"{list(self.arguments)}."
            )
        steps = (
            {str(name): float(value) for name, value in step.items()}
            if isinstance(step, Mapping)
            else dict.fromkeys(self.arguments, float(step))
        )
        if set(steps) != set(self.arguments):
            raise TransformationError(
                f"step= names {sorted(steps)}, but the arguments are {sorted(self.arguments)}."
            )
        if any(not math.isfinite(value) or value == 0.0 for value in steps.values()):
            raise TransformationError(f"every step must be finite and non-zero, got {steps}.")
        return steps

    @property
    def gradient(self) -> str:
        """Where a derivative would come from: ``none``, ``user`` or ``finite-difference``."""
        if self.jacobian is None:
            return "none"
        return FINITE_DIFFERENCE if isinstance(self.jacobian, str) else "user"

    def describe(self) -> dict[str, Any]:
        """The declaration and the callable's identity, as plain data for provenance.

        ``fixed_arguments`` is there only where it was declared, so the record of a
        function that does not use it is what it was before W8.20.
        """
        declared = {"fixed_arguments": True} if self.fixed_arguments else {}
        return {
            **self._identity,
            "arguments": list(self.arguments),
            "shape": None if self.shape is None else list(self.shape),
            "dtype": self.dtype.name,
            "gradient": self.gradient,
            "jacobian": self._jacobian_identity,
            "step": self.step,
            "vectorised": self.vectorised,
            "failures": [f"{kind.__module__}.{kind.__qualname__}" for kind in self.failures],
            **declared,
        }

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
        return self.host_values((points.ndim, *(a.ndim for a in arrays)), points, *arrays)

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
        given: Sequence[float] | None = None,
    ) -> np.ndarray:
        """The output, float64, over whatever leading batch axes the arrays carry.

        *given* is :meth:`precisions` of the values as the caller passed them.
        """
        if self.fixed_arguments or self._held_fixed:
            self._check_fixed(ndims, values, given)
            self._check_grid(ndims, grid)
        lead, grids, shared, stacks = self._unstack(ndims, grid, values)
        result = self._rows(grids, shared, stacks)
        return result.reshape(lead + result.shape[1:])

    def hold_arguments(self, held: bool) -> None:
        """Start, or stop, holding every call to the first one's arguments, as declared ones are.

        For a function whose arguments are fixed by the declarations of the
        ``ForeignModel`` it belongs to, where another piece makes the calls
        (:func:`hold_nested_arguments`). It is no part of :meth:`describe`.
        """
        self._held_fixed = held
        if held:
            self._first.clear()

    @staticmethod
    def precisions(values: Sequence[Any]) -> tuple[float, ...]:
        """How coarse each value's own dtype is, for a backend to ask before it casts them."""
        kinds = (str(getattr(value, "dtype", "")).rpartition(".")[2] for value in values)
        return tuple(_PRECISION.get(kind, 2.0**-52) for kind in kinds)

    def _check_fixed(
        self, ndims: Sequence[int], values: Sequence[Any], given: Sequence[float] | None
    ) -> None:
        """Refuse a call whose arguments are not the first call's, whatever the batch axes.

        Finite values may differ by rounding, in the coarser of the two precisions they
        came in (*given*, before a backend's cast); infinities and NaN may not differ at all.
        """
        arrays = [np.asarray(value) for value in values]
        cast = self.precisions(arrays)
        coarse = [max(pair) for pair in zip(given or cast, cast, strict=True)]
        for name, array, rank, mine in zip(self.arguments, arrays, ndims[1:], coarse, strict=True):
            if not array.size:
                continue
            rows = array.astype(np.float64).reshape((-1, *array.shape[array.ndim - int(rank) :]))
            # setdefault, because a callback may arrive on more than one thread.
            first, kept = self._first.setdefault(name, (rows[0].copy(), mine))
            same = rows.shape[1:] == first.shape
            if same:
                finite = np.isfinite(rows) & np.isfinite(first)
                with np.errstate(invalid="ignore", over="ignore"):
                    apart = np.abs(rows - first)
                    near = apart <= _FIXED_ULPS * max(mine, kept) * np.abs(first)
                    zero = ((rows == 0.0) | (first == 0.0)) & (apart <= _FIXED_ZERO)
                equal = (rows == first) | (np.isnan(rows) & np.isnan(first))
                same = bool(np.all(equal | (finite & (near | zero))))
            if not same:
                raise TransformationError(self.argument_moved(name, first, rows))

    def _check_grid(self, ndims: Sequence[int], grid: Any) -> None:
        """Warn, once, where the grid keeps changing: nothing else would show it."""
        if self._grids is None:
            return
        points = np.asarray(grid, dtype=np.float64)
        for row in points.reshape((-1, *points.shape[points.ndim - int(ndims[0]) :])):
            self._grids.add(hashlib.blake2b(row.tobytes(), digest_size=16).digest())
            if len(self._grids) > _FIXED_GRIDS:
                self._grids = None
                warnings.warn(self.grid_moving(), UserWarning, stacklevel=2)
                return

    def host_jacobian(
        self, ndims: Sequence[int], active: Sequence[bool], output: Any, grid: Any, *values: Any
    ) -> tuple[np.ndarray, ...]:
        """``d output / d argument`` for each *active* argument, batch axes leading.

        *output* is the value already computed at this point, so that a
        finite difference costs one call per argument element and not one more.
        ``None`` spends that one more: what a caller passes when its own copy of
        the value has been rounded below float64.
        """
        lead, grids, shared, stacks = self._unstack(ndims, grid, values)
        chosen = [index for index, wanted in enumerate(active) if wanted]
        shape = self.output_shape(grids[0].shape)
        if self.jacobian == FINITE_DIFFERENCE:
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
        self, grids: Sequence[np.ndarray], shared: bool, stacks: Sequence[np.ndarray]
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
    ) -> list[np.ndarray]:
        """Forward differences, every perturbed point handed to :meth:`_rows` together."""
        assert self.step is not None
        count, shape = len(grids), base.shape[1:]
        batches: list[list[np.ndarray]] = [[] for _ in stacks]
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
                moved = stack.copy()
                flat = moved.reshape(count, size)
                before = flat[:, element].copy()
                flat[:, element] += self.step[name]
                labels.append(self._label(name, stack.shape[1:], element))
                stuck = scored & np.isfinite(before) & (flat[:, element] == before)
                if stuck.any():
                    raise ForeignDerivativeError(
                        self.step_lost(name, labels[-1], float(before[stuck][0]))
                    )
                # The step actually taken, which rounding makes not quite the one asked for.
                taken = np.full(count, np.nan)
                np.subtract(flat[:, element], before, out=taken, where=np.isfinite(before))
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
        broken = (usable & ~np.isfinite(slopes)).reshape(len(widths), count, -1).any(axis=2)
        same = (moved_rows == base[None]) | (np.isnan(moved_rows) & np.isnan(base[None]))
        still = scored & same.reshape(len(widths), count, -1).all(axis=2)
        found, start = [], 0
        for index, size in zip(chosen, sizes, strict=True):
            name, values = self.arguments[index], stacks[index].reshape(count, size)
            for element, column in enumerate(range(start, start + size)):
                if broken[column].any():
                    value = float(values[broken[column], element][0])
                    raise ForeignDerivativeError(self.not_finite(name, labels[column], value))
                if still[column].any():
                    value = float(values[still[column], element][0])
                    self._unresponsive(name, labels[column], value)
            part = np.moveaxis(slopes[start : start + size], 0, -1)
            found.append(part.reshape((count, *shape, *stacks[index].shape[1:])))
            start += size
        return found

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
            f"the second, pass a larger step=, or a callable jacobian=. This is said once per "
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
        for row, grid in enumerate(grids):
            try:
                fill(slice(row, row + 1), jacobian(grid.copy(), **self._keywords(stacks, row)))
            except self.failures:
                for target in found:
                    target[row] = np.nan
        return found

    # -- the refusals, worded once ------------------------------------------

    def step_lost(self, name: str, label: str, value: float) -> str:
        """Why a step that rounding removes altogether is refused."""
        assert self.step is not None
        return (
            f"ampere: {self!r} cannot be differenced in {label}: at {value!r} the step "
            f"{self.step[name]!r} is below the value's own float64 rounding, so value + step is "
            f"the value itself. Pass a larger step= for {name!r}, or a callable jacobian=."
        )

    def not_finite(self, name: str, label: str, value: float) -> str:
        """Why a difference that is not finite, between outputs that are, is refused."""
        assert self.step is not None
        return (
            f"ampere: the finite difference of {self!r} in {label} is not finite at {value!r} "
            f"with the step {self.step[name]!r}, although the routine's output is finite on both "
            f"sides of it: the step is too small for a change of that size. Pass a larger step= "
            f"for {name!r}, or a callable jacobian=."
        )

    def argument_moved(self, name: str, first: np.ndarray, rows: np.ndarray) -> str:
        """Why a call that breaks ``fixed_arguments=True`` is refused."""
        seen = np.unique(rows, axis=0)[:3].tolist()
        if not self.fixed_arguments:
            return (
                f"ampere: {self!r} belongs to a ForeignModel whose parameters are all held fixed, "
                f"inside another piece, and it was called with another {name!r}: it was "
                f"{first.tolist()!r} at the first call and is now among {seen!r}. The problem was "
                f"taken as differentiable because those parameters are fixed, and this routine's "
                f"derivative would be missing from the fit. If {name!r} varies, give that "
                f"ForeignModel a jacobian=, or a prior on the parameter and a gradient-free engine."
            )
        return (
            f"ampere: {self!r} was declared fixed_arguments=True, and its argument {name!r} "
            f"changed: it was {first.tolist()!r} at the first call and is now among {seen!r}. The "
            f"declaration lets a gradient-based engine run without this routine's derivative, "
            f"which would be missing from the fit. If {name!r} varies, drop fixed_arguments and "
            f"pass jacobian=, or use a gradient-free engine; if this is another fit at another "
            f"fixed value, build a ForeignFunction for it."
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
_ATOMS = (
    *(str, bytes, bytearray, bool, int, float, complex, type(None)),
    *(types.ModuleType, types.CodeType, types.MemberDescriptorType, types.GetSetDescriptorType),
)
#: Mapping keys whose text says the same in every process, if their own class did not write it.
_TEXT_KEYS = (
    *(str, bytes, bool, int, float, complex, type(None), np.generic, enum.Enum, uuid.UUID),
    *(datetime.date, datetime.time, datetime.timedelta, decimal.Decimal, fractions.Fraction),
    pathlib.PurePath,
)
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
#: The commonest things that hold nothing, and the containers that hold only their items.
_QUICK = frozenset({str, bytes, bool, int, float, complex, type(None)})
_CONTAINERS = frozenset({dict, list, tuple, set, frozenset, collections.deque})
_DICT_VIEWS = (type({}.keys()), type({}.values()), type({}.items()))
_BOUND_BUILTINS = (types.BuiltinMethodType, types.MethodWrapperType)
#: Objects that are ways of calling something, and not a place where things are kept.
_CALLS = (
    *(types.FunctionType, types.MethodType, *_BOUND_BUILTINS, functools.partial, type),
    *(staticmethod, classmethod, property, functools.cached_property),
)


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


def _instance_dict(obj: Any) -> Mapping[str, Any]:
    """The attributes stored on *obj* itself; empty for one that has no dictionary."""
    for cls in _mro(type(obj)):
        stored = _namespace(cls).get("__dict__")
        if type(stored) in (types.GetSetDescriptorType, types.MemberDescriptorType):
            return _raw_mapping(stored.__get__(obj)) or {}
    return {}


def _raw_mapping(obj: Any) -> dict[Any, Any] | None:
    """The dictionary a mapping keeps its items in, or None where it is not one of Python's own.

    A mapping class of a library's or the user's may make each value on request
    (an open ``.npz`` reads an array from the disk), so those are not iterated.
    """
    kind = type(obj)
    if issubclass(kind, dict):
        return obj
    if kind is types.MappingProxyType:
        return _raw_mapping(gc.get_referents(obj)[0])
    if _is(kind, (collections.UserDict,)):
        return _raw_mapping(_instance_dict(obj).get("data"))
    if _is(kind, (collections.ChainMap,)):
        merged: dict[Any, Any] = {}
        for layer in reversed(_instance_dict(obj).get("maps", [])):
            kept = _raw_mapping(layer)
            if kept is None:
                return None
            merged.update(list(dict.items(kept)))
        return merged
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


def _key(key: Any, position: int) -> str:
    """A mapping key as a path segment: its text where that is the same in every process."""

    def stable(item: Any, method: str) -> bool:
        if type(item) is tuple:
            return all(stable(member, "__repr__") for member in item)
        return issubclass(type(item), _TEXT_KEYS) and _prints_itself(type(item), method)

    if type(key) is str:
        return key
    with contextlib.suppress(Exception):
        if stable(key, "__str__"):
            return str(key)
        if issubclass(type(key), enum.Enum):
            return f"{_field(type, '__name__', type(key))}.{_instance_dict(key)['_name_']}"
    return f"[{position}]"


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


def _function_of(value: Any) -> Any:
    """The Python function behind a method, or None."""
    if issubclass(type(value), (staticmethod, classmethod)):
        value = _field(
            staticmethod if issubclass(type(value), staticmethod) else classmethod,
            "__func__",
            value,
        )
    elif issubclass(type(value), property):
        value = _field(property, "fget", value)
    return value if type(value) is types.FunctionType else None


def _plain_data(value: Any) -> bool:
    """A built-in container of numbers and text, or a numeric array: nothing to look into.

    Only a short cut, for a piece that keeps a large table as tuples or small arrays.
    """
    kind = type(value)
    if kind is np.ndarray:
        return not value.dtype.hasobject
    if kind is dict:
        return _QUICK.issuperset(map(type, value.values())) and _QUICK.issuperset(map(type, value))
    return kind in _CONTAINERS and _QUICK.issuperset(map(type, value))


def _is(kind: type, bases: tuple[type, ...]) -> bool:
    """``issubclass`` by the real base classes, asking no metaclass."""
    return any(base is wanted for base in _mro(kind) for wanted in bases)


def _members(cls: type) -> list[tuple[str, Any, type, str]]:
    """What an instance of *cls* finds on its class: name, value, the class it is on, and why.

    One value for each name, the one attribute lookup finds, so a default that a
    subclass replaced does not count. A base class's version is still used where
    the method over it calls it, by ``super()`` or by the base's name; it is
    listed too, and the last item is the name that led to it.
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
        function = _function_of(value)
        if function is None:
            continue
        called = {used for code in _codes(function) for used in code.co_names}
        for used in sorted((called & first.keys()) - _UNREAD_DUNDERS):
            above = range(index + 1, len(spaces))
            if "super" not in called:
                above = [n for n in above if _field(type, "__name__", spaces[n][0]) in called]
            above = range(above[0], len(spaces)) if above else above
            later = next((n for n in above if used in spaces[n][1]), None)
            if later is not None and (later, used) not in listed:
                listed.add((later, used))
                chosen.append((later, used, why))
    return members


def _held(obj: Any, members: Callable[[type], Any]) -> Iterator[tuple[str, Any, type | None]]:
    """What *obj* holds, one level down: a name, the value, and the class it is on if on one."""
    kind = type(obj)
    if issubclass(kind, np.ndarray):
        if np.ndarray.dtype.__get__(obj).hasobject:
            items = np.ndarray.flat.__get__(obj)
            yield from ((str(index), item, None) for index, item in enumerate(items))
        return
    if issubclass(kind, type):
        for name, value, owner, _ in members(obj):
            yield name, value, owner
        return
    unwrapped = ()
    stored = _raw_mapping(obj)
    if stored is not None:
        for index, (key, item) in enumerate(list(dict.items(stored))):
            if type(item) not in _QUICK:
                yield _key(key, index), item, None
            if type(key) not in _QUICK:
                yield f"key[{index}]", key, None
        unwrapped = () if issubclass(kind, dict) else ("data", "maps")
    elif kind is types.MappingProxyType:
        yield "mapping", gc.get_referents(obj)[0], None
    elif issubclass(kind, _DICT_VIEWS):
        yield "mapping", gc.get_referents(obj)[0], None
    for sequence in (list, tuple, collections.deque):
        if issubclass(kind, sequence):
            for index, item in enumerate(sequence.__iter__(obj)):
                if type(item) not in _QUICK:
                    yield str(index), item, None
    for group in (set, frozenset):
        if issubclass(kind, group):
            # No order that another process would share, so the members share a name.
            yield from (("{}", item, None) for item in group.__iter__(obj))
    if kind in _CONTAINERS:
        return
    if kind is types.FunctionType:
        yield from ((name, value, None) for name, value in _named_globals(obj))
        for name, cell in zip(obj.__code__.co_freevars, obj.__closure__ or (), strict=True):
            try:
                yield name, cell.cell_contents, None
            except ValueError:  # named, and not yet assigned
                continue
        yield from (("defaults", item, None) for item in obj.__defaults__ or ())
        yield from ((name, item, None) for name, item in (obj.__kwdefaults__ or {}).items())
    elif kind is types.MethodType:
        yield "self", obj.__self__, None
        yield "func", obj.__func__, None
    elif kind in _BOUND_BUILTINS:
        yield "self", obj.__self__, None
    elif issubclass(kind, functools.partial):
        yield "func", _field(functools.partial, "func", obj), None
        for index, item in enumerate(_field(functools.partial, "args", obj)):
            yield str(index), item, None
        for name, item in _field(functools.partial, "keywords", obj).items():
            yield name, item, None
    elif issubclass(kind, (staticmethod, classmethod)):
        owner = staticmethod if issubclass(kind, staticmethod) else classmethod
        yield "func", _field(owner, "__func__", obj), None
    elif issubclass(kind, property):
        yield "get", _field(property, "fget", obj), None
    attributes = _instance_dict(obj)
    for index, (name, value) in enumerate(list(dict.items(attributes))):
        if name not in unwrapped:
            yield _key(name, index), value, None
    if kind is types.FunctionType:
        return
    for name, value, owner, why in members(kind):
        if type(value) is types.MemberDescriptorType:  # a slot, its name mangled or not
            with contextlib.suppress(AttributeError):
                yield name, value.__get__(obj, owner), None
        elif (
            why not in attributes
            or _defines(type(value), "__set__")
            or _defines(type(value), "__delete__")
        ):
            yield name, value, owner


@functools.cache
def _known_types() -> tuple[tuple[type, ...], tuple[type, ...], type]:
    """What is never looked into, the pieces a problem is made of, and ``ForeignModel``."""
    from .foreign_model import ForeignModel
    from .kernels import Kernel
    from .likelihood import ChannelCoupling, GPSolver, LikelihoodFamily, NoiseModel
    from .parameter import BufferSet, ParameterSet
    from .transform import Model, Transformation

    pieces = (Model, Transformation, NoiseModel, Kernel, LikelihoodFamily, GPSolver)
    closed = (*_ATOMS, np.generic, np.dtype, ParameterSet, BufferSet)
    return closed, (*pieces, ChannelCoupling), ForeignModel


@dataclasses.dataclass
class _Found:
    """What one walk brings back."""

    #: The functions, by path; several where only a set's members tell the paths apart.
    functions: dict[str, list[ForeignFunction]]
    #: Every ``ForeignModel`` met, and whether it was one of the roots.
    models: list[tuple[Any, bool]]
    #: The objects that could not be read, by path, and why.
    unreadable: dict[str, str]


def _walk(roots: Mapping[str, object]) -> _Found:
    closed, pieces, foreign_model = _known_types()
    # Both for this walk only: a class can change between two.
    members = functools.cache(_members)
    is_a = functools.cache(_is)

    def skipped(value: Any) -> bool:
        kind = type(value)
        if issubclass(kind, type):
            return _library(value) or _module(value) in ("builtins", "ampere")
        return is_a(kind, closed)

    def array(value: Any) -> bool:
        """A library's own array or table, whose contents are data. numpy's are read for objects."""
        kind = type(value)
        return _library(kind) and _defines(kind, "__array__") and not issubclass(kind, np.ndarray)

    def leads_back(gate: Any, anchors: tuple[Any, ...]) -> bool:
        """Whether *gate* holds a piece it was reached from, without going through another."""
        wanted, looked, todo = {id(piece) for piece in anchors}, {id(gate): gate}, [gate]
        while todo:
            with contextlib.suppress(Exception):  # reported when the walk itself comes to it
                for _, value, _ in _held(todo.pop(), members):
                    if id(value) in wanted:
                        return True
                    if (
                        id(value) in looked
                        or skipped(value)
                        or is_a(type(value), (*pieces, ForeignFunction))
                        or array(value)
                    ):
                        continue
                    looked[id(value)] = value
                    todo.append(value)
        return False

    found = _Found({}, [], {})
    order = itertools.count()
    # Least private, then shortest, then by the path's own text, so that two walks agree in any
    # two processes. The rest of an entry: the object, the classes whose attributes led here, the
    # pieces passed through, and the first object after the last of them that keeps things.
    queue: list[tuple[int, int, str, int, Any, tuple[type, ...], tuple[Any, ...], Any]] = [
        (0, 0, name, next(order), root, (), (), None) for name, root in roots.items()
    ]
    seen: dict[int, Any] = {}  # the object too, so that no id is reused during the walk
    back: dict[int, bool] = {}
    while queue:
        private, depth, path, _, obj, owners, anchors, gate = heapq.heappop(queue)
        kind = type(obj)
        if id(obj) in seen:
            continue
        if issubclass(kind, ForeignFunction):
            seen[id(obj)] = obj
            found.functions.setdefault(path, []).append(obj)
            continue
        if skipped(obj):
            continue
        # A class that keeps a list of its instances does not make each hold the others.
        if owners and _is(obj if issubclass(kind, type) else kind, owners):
            continue
        if is_a(kind, pieces):
            # Nor does a project that holds the piece make the piece hold the project's others.
            if anchors and gate is not None:
                if id(gate) not in back:
                    back[id(gate)] = leads_back(gate, anchors)
                if back[id(gate)]:
                    continue
            anchors, gate = (*anchors, obj), None
        elif gate is None and not issubclass(kind, _CALLS):
            gate = obj
        seen[id(obj)] = obj
        if is_a(kind, (foreign_model,)):
            found.models.append((obj, depth == 0))
        if array(obj):
            continue
        try:
            for name, value, owner in _held(obj, members):
                if skipped(value) or _plain_data(value):
                    continue
                entry = (
                    private + name.startswith("_"),
                    depth + 1,
                    f"{path}.{name}" if path else name,
                    next(order),
                    value,
                    owners if owner is None else (*owners, owner),
                    anchors,
                    gate,
                )
                heapq.heappush(queue, entry)
        except Exception as error:
            label = f"a {_field(type, '__name__', kind)}"
            found.unreadable[path] = f"{label}, {type(error).__name__}"
    return found


def warn_unreadable(unreadable: Mapping[str, str]) -> None:
    """Say, once for the lot, which objects the walk had to leave out."""
    if not unreadable:
        return
    listed = "; ".join(f"{path or 'the object itself'} ({why})" for path, why in unreadable.items())
    warnings.warn(
        f"ampere: could not look for foreign functions inside {listed}. If one is held there, "
        f"swapping its routine moves no hash, so a cached artefact could be served for the wrong "
        f"one, and a gradient engine may not refuse it before it starts. Hold the "
        f"ForeignFunction as an attribute of the piece that calls it, or give the piece a number "
        f"that you change with the routine: self.register_buffer('routine_version', 2.0).",
        UserWarning,
        stacklevel=3,
    )


def _named(found: _Found) -> dict[str, ForeignFunction]:
    """The functions by path, those that share one numbered by what they are."""
    named: dict[str, ForeignFunction] = {}
    for path, functions in sorted(found.functions.items()):
        if len(functions) == 1:
            named[path] = functions[0]
            continue
        functions.sort(key=lambda function: json.dumps(function.describe(), sort_keys=True))
        named.update({f"{path}#{n}": function for n, function in enumerate(functions, 1)})
    return named


def held_foreign_functions(
    roots: Mapping[str, object], *, unreadable: dict[str, str] | None = None
) -> dict[str, ForeignFunction]:
    """Every :class:`ForeignFunction` the *roots* hold, at any depth, by where it is.

    A path is the root's name, then the attributes, keys, positions and closure
    variables that lead to the function, dotted; the empty root name adds
    nothing. Each object, a function included, is recorded once, by its least
    private and then shortest path, so a cycle ends the walk and a cache filled
    during a run does not rename what a public attribute already leads to.

    **The walk runs none of the user's code**: no ``__getattr__``, property,
    iterator or ``__str__``. An object that cannot be read is left out and never
    raises; it is put in *unreadable*, by path, or warned about where that is not
    given.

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
    if unreadable is None:
        warn_unreadable(found.unreadable)
    else:
        unreadable.update(found.unreadable)
    return _named(found)


def _directly_held(owner: object) -> dict[str, ForeignFunction]:
    """What W8.0 recorded of a model: its attributes, and the items of its containers."""
    direct: dict[str, Any] = {}
    for name, value in dict.items(_instance_dict(owner)):  # type: ignore[arg-type]
        kind = type(value)
        direct[name] = value
        stored = _raw_mapping(value)
        if stored is not None:
            pairs = enumerate(list(dict.items(stored)))
            direct.update({f"{name}.{_key(key, n)}": item for n, (key, item) in pairs})
        elif issubclass(kind, (list, tuple)):
            items = (list if issubclass(kind, list) else tuple).__iter__(value)
            direct.update({f"{name}.{n}": item for n, item in enumerate(items)})
    return {path: item for path, item in direct.items() if issubclass(type(item), ForeignFunction)}


def model_foreign_functions(
    model: object, *, unreadable: dict[str, str] | None = None
) -> dict[str, ForeignFunction]:
    """:func:`held_foreign_functions` of one model, with every direct holding named.

    A function that a model holds directly in two places, itself or in a list,
    tuple or dictionary, is recorded at both, as it was before the walk (W8.0), so
    that the hashes of such a model are what they were.
    """
    found = held_foreign_functions({"": model}, unreadable=unreadable)
    direct: dict[str, ForeignFunction] = {}
    with contextlib.suppress(Exception):  # which the walk above has reported
        direct = _directly_held(model)
    named = {id(function) for function in direct.values()}
    deeper = {path: function for path, function in found.items() if id(function) not in named}
    return dict(sorted({**deeper, **direct}.items()))


def foreign_callables(owner: object) -> dict[str, dict[str, Any]]:
    """Every :class:`ForeignFunction` *owner* holds, described, by where it is.

    :func:`model_foreign_functions`, as plain data. What
    :func:`~ampere.results.provenance.model_fingerprint` folds into a model's
    identity, so a native model with a foreign piece inside it is identified by
    that piece without its author writing a ``describe()``. A direct attribute is
    named by itself and an item of a container by ``attribute.key``, as before the
    walk went deeper (W8.20). What could not be read is reported by the problem's
    own walk (:attr:`~ampere.core.FittingProblem.foreign_functions`), not here.
    """
    found = model_foreign_functions(owner, unreadable={})
    return {path: function.describe() for path, function in found.items()}


def _settled(models: Sequence[tuple[Any, bool]], *, nested: bool = False) -> list[ForeignFunction]:
    """The functions of those *models* whose own parameters are all held fixed."""
    settled: list[ForeignFunction] = []
    for model, root in models:
        if not (nested and root):
            with contextlib.suppress(Exception):  # an overridden property: not known to be fixed
                settled.extend(model._foreign_held_fixed())
    return settled


def underivable_functions(
    roots: Mapping[str, object], *, unreadable: dict[str, str] | None = None
) -> dict[str, ForeignFunction]:
    """The foreign functions under *roots* that no gradient passes through, by where they are.

    One is enough to make the piece that holds it non-differentiable
    (``lowering.md`` §8.1). Left out: a function with a derivative on its own
    backend, one declared ``fixed_arguments=True``, and the one a
    :class:`~ampere.core.ForeignModel` calls when no free parameter of that model
    reaches it, which the model works out for itself, whether it is the problem's
    model or a part of another piece.
    """
    found = _walk(roots)
    if unreadable is None:
        warn_unreadable(found.unreadable)
    else:
        unreadable.update(found.unreadable)
    settled = {id(function) for function in _settled(found.models)}
    return {
        path: function
        for path, function in _named(found).items()
        if not (function.DIFFERENTIABLE or function.fixed_arguments or id(function) in settled)
    }


def hold_nested_arguments(roots: Mapping[str, object], trusted: bool) -> None:
    """Check from now on the calls of each all-fixed :class:`~ampere.core.ForeignModel` inside.

    The parameters of a model that is part of another piece are not the problem's:
    that piece decides what it is called with. So where a problem was taken as
    differentiable on the word of those parameters (*trusted*), its function is held
    to the first call's arguments, as ``fixed_arguments=True`` holds one (W8.20).
    Any other is let go again, since a model may be in one problem after another.
    """
    models = _walk(roots).models
    fixed = {id(function) for function in _settled(models, nested=True)}
    for model, root in models:
        if not root:
            model.foreign.hold_arguments(trusted and id(model.foreign) in fixed)
