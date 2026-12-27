"""Where a walk over a problem's pieces can find a ``ForeignFunction``, and where not (W8.20).

The table in ``docs/design/lowering.md`` §8.1 is this file's two dictionaries.
"""

from __future__ import annotations

import collections
import contextlib
import ctypes
import dataclasses
import dis
import functools
import heapq
import itertools
import json
import types
import weakref
from collections.abc import Callable, Iterator, Mapping
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.backends.reference import BlackBody, CalibrationScale, FractionalModelNoise
from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    ForeignFunction,
    GaussianFamily,
    GaussianProcessNoise,
    Instrument,
    JointGaussianProcessNoise,
    Likelihood,
    Matern32,
    RotationCoupling,
    Spectrum,
)
from ampere.core.likelihood import DenseGP

GRID = np.array([1.0, 2.0, 4.0])


# -- the walk, tried here before the package has one ------------------------------

#: Libraries whose arrays and classes are never looked into: none of them can hold a routine of
#: the user's except in an attribute of an instance, which is walked like any other.
_LIBRARIES = frozenset({"astropy", "jax", "jaxlib", "numpy", "pandas", "scipy", "torch", "xarray"})
_ATOMS = (str, bytes, bytearray, bool, int, float, complex, type, types.ModuleType, type(None))
_PLAIN_KEYS = (str, bool, int, float, type(None))


def _library(cls: type) -> bool:
    return cls.__module__.partition(".")[0] in _LIBRARIES


def _key(key: Any, position: int) -> str:
    """A mapping key as a path segment: its text where that is the same in every process."""
    plain = all(isinstance(k, _PLAIN_KEYS) for k in (key if isinstance(key, tuple) else (key,)))
    return str(key) if plain else f"[{position}]"


def _named_globals(function: types.FunctionType) -> Iterator[tuple[str, ForeignFunction]]:
    """The module-level foreign functions *function*'s own code names, inner functions included."""
    codes, names = [function.__code__], function.__globals__
    while codes:
        code = codes.pop()
        codes.extend(const for const in code.co_consts if isinstance(const, types.CodeType))
        held = [name for name in code.co_names if isinstance(names.get(name), ForeignFunction)]
        if held:  # co_names holds attribute names too, so ask the instructions
            read = {
                i.argval for i in dis.get_instructions(code) if i.opname.startswith("LOAD_GLOBAL")
            }
            yield from ((name, names[name]) for name in held if name in read)


def _held(obj: Any) -> Iterator[tuple[str, Any]]:
    """What *obj* holds, one level down, by name. Reads; never calls, and consumes nothing."""
    if isinstance(obj, np.ndarray):
        if obj.dtype.hasobject:
            yield from ((str(index), item) for index, item in enumerate(obj.flat))
        return
    if isinstance(obj, Mapping):
        try:
            items = list(obj.items())
        except Exception:  # a lazy mapping that cannot be read now: its attributes still are
            items = []
        yield from ((_key(key, index), item) for index, (key, item) in enumerate(items))
    elif isinstance(obj, (list, tuple, collections.deque)):
        yield from ((str(index), item) for index, item in enumerate(obj))
    elif isinstance(obj, (set, frozenset)):
        # No order that another process would share, so the members share a name.
        yield from (("{}", item) for item in obj)
    elif isinstance(obj, types.FunctionType):
        yield from _named_globals(obj)
        for name, cell in zip(obj.__code__.co_freevars, obj.__closure__ or (), strict=True):
            try:
                yield name, cell.cell_contents
            except ValueError:  # named, and not yet assigned
                continue
        yield from (("defaults", item) for item in obj.__defaults__ or ())
        yield from (obj.__kwdefaults__ or {}).items()
    elif isinstance(obj, types.MethodType):
        yield "self", obj.__self__
        yield "func", obj.__func__
    elif isinstance(obj, functools.partial):
        yield "func", obj.func
        yield from ((str(index), item) for index, item in enumerate(obj.args))
        yield from obj.keywords.items()
    elif isinstance(obj, (staticmethod, classmethod)):
        yield "func", obj.__func__
    elif isinstance(obj, property):
        yield from (("get", getter) for getter in (obj.fget,) if getter is not None)
    attributes = getattr(obj, "__dict__", None)
    if isinstance(attributes, Mapping):
        yield from sorted((str(name), value) for name, value in attributes.items())
    if isinstance(obj, types.FunctionType):
        return
    for cls in type(obj).__mro__:
        if cls.__module__ == "builtins" or _library(cls):
            continue
        for name, value in list(vars(cls).items()):
            if isinstance(value, types.MemberDescriptorType):  # a slot, its name mangled or not
                with contextlib.suppress(AttributeError):
                    yield name, value.__get__(obj, cls)
            elif not (name.startswith("__") and name.endswith("__")) or name == "__call__":
                yield name, value


def held_foreign_functions(roots: Mapping[str, object]) -> dict[str, ForeignFunction]:
    """Every :class:`ForeignFunction` the *roots* hold, at any depth, by where it is.

    A path is the root's name, then the attributes, keys, positions and closure
    variables that lead to the function, dotted; the empty root name adds
    nothing. Each object is looked into once, by its least private and then
    shortest path, so a cycle ends the walk and a cache filled during a run
    does not rename what a public attribute already leads to.

    **Seen**: attributes and ``__slots__``, lists, tuples, sets, deques, object
    arrays and mappings, closures, default arguments, :func:`functools.partial`,
    bound methods, wrappers with ``__wrapped__``, class attributes, and the
    methods of a class defined where the function was. **Not seen**, because
    nothing the piece holds leads there: a function reached through a module
    global, built inside a method at each call, behind a weak reference, in a
    generator, or inside a compiled object; and a routine called without a
    :class:`ForeignFunction` round it. The table is ``lowering.md`` §8.1's.
    """
    from ampere.core.parameter import BufferSet, ParameterSet

    closed = (*_ATOMS, np.generic, np.dtype, ParameterSet, BufferSet)
    order = itertools.count()
    queue: list[tuple[int, int, int, str, Any]] = [
        (0, 0, next(order), name, root) for name, root in roots.items()
    ]
    seen: dict[int, Any] = {}  # the object too, so that no id is reused during the walk
    found: dict[str, list[ForeignFunction]] = {}
    while queue:
        private, depth, _, path, obj = heapq.heappop(queue)
        if isinstance(obj, ForeignFunction):
            if all(obj is not other for other in found.setdefault(path, [])):
                found[path].append(obj)
            continue
        if isinstance(obj, closed) or id(obj) in seen:
            continue
        seen[id(obj)] = obj
        if (
            not isinstance(obj, np.ndarray)
            and _library(type(obj))
            and hasattr(type(obj), "__array__")
        ):
            continue
        for name, value in _held(obj):
            if isinstance(value, closed):
                continue
            hidden = private + name.startswith("_")
            where = f"{path}.{name}" if path else name
            heapq.heappush(queue, (hidden, depth + 1, next(order), where, value))
    named: dict[str, ForeignFunction] = {}
    for path, functions in sorted(found.items()):
        if len(functions) == 1:
            named[path] = functions[0]
            continue
        functions.sort(key=lambda function: json.dumps(function.describe(), sort_keys=True))
        named.update({f"{path}#{n}": function for n, function in enumerate(functions, 1)})
    return named


# -- the holdings ------------------------------------------------------------------


def double(grid: Any, norm: float) -> Any:
    return 2.0 * norm * grid


def triple(grid: Any, norm: float) -> Any:
    return 3.0 * norm * grid


GLOBAL_ROUTINE = ForeignFunction(double, ["norm"])


class Helper:
    def __init__(self, routine: Any) -> None:
        self.routine = routine

    def compute(self, grid: Any, norm: float) -> Any:
        return self.routine(grid, {"norm": norm})


class Slotted:
    __slots__ = ("__hidden", "empty", "routine")

    def __init__(self, routine: Any) -> None:
        self.routine, self.__hidden = routine, routine


@dataclasses.dataclass(frozen=True)
class Record:
    routine: Any


Pair = collections.namedtuple("Pair", ["name", "routine"])


class LazyMapping(Mapping[str, Any]):
    """A mapping whose values are made on request and kept nowhere."""

    def __init__(self, make: Callable[[], Any]) -> None:
        self.make = make

    def __getitem__(self, key: str) -> Any:
        return self.make()

    def __iter__(self) -> Iterator[str]:
        return iter(["line"])

    def __len__(self) -> int:
        return 1


def closure(routine: Any) -> Any:
    def compute(grid: Any, norm: float) -> Any:
        return routine(grid, {"norm": norm})

    return compute


def defaulted(routine: Any) -> Any:
    def compute(grid: Any, norm: float, how: Any = routine) -> Any:
        return how(grid, {"norm": norm})

    return compute


def cycle(routine: Any) -> Any:
    first, second = Helper(None), Helper(routine)
    first.other, second.other = second, first  # type: ignore[attr-defined]
    first.everything = [first, second, {"back": first}]  # type: ignore[attr-defined]
    return first


def with_class_attribute(routine: Any) -> Any:
    return type("Holder", (), {"ROUTINE": routine})()


def with_method_closure(routine: Any) -> Any:
    class Holder:
        def compute(self, grid: Any, norm: float) -> Any:
            return routine(grid, {"norm": norm})

    return Holder()


def object_array(routine: Any) -> Any:
    array = np.empty(2, dtype=object)
    array[1] = routine
    return array


def names_a_global(grid: Any, norm: float) -> Any:
    return GLOBAL_ROUTINE(grid, {"norm": norm})


def calls_one_that_names_a_global(grid: Any, norm: float) -> Any:
    return names_a_global(grid, norm)


#: How a piece's attribute ``held`` holds the routine, and the path it is found by.
SEEN: dict[str, tuple[Callable[[Any], Any], str]] = {
    "attribute": (lambda r: r, "held"),
    "list": (lambda r: [None, r], "held.1"),
    "tuple": (lambda r: (r,), "held.0"),
    "deque": (lambda r: collections.deque([r]), "held.0"),
    "set": (lambda r: {r}, "held.{}"),
    "mapping": (lambda r: {"line": r}, "held.line"),
    "mapping of lists": (lambda r: {"line": [r]}, "held.line.0"),
    "mapping proxy": (lambda r: types.MappingProxyType({"line": r}), "held.line"),
    "lazy mapping": (lambda r: LazyMapping(lambda: r), "held.line"),
    "object array": (object_array, "held.1"),
    "helper object": (Helper, "held.routine"),
    "helper of a helper": (lambda r: Helper(Helper(r)), "held.routine.routine"),
    "slots": (Slotted, "held.routine"),
    "dataclass": (Record, "held.routine"),
    "named tuple": (lambda r: Pair("line", r), "held.1"),
    "closure": (closure, "held.routine"),
    "default argument": (defaulted, "held.defaults"),
    "partial": (lambda r: functools.partial(names_a_dummy, r), "held.0"),
    "partial's keyword": (lambda r: functools.partial(names_a_dummy, how=r), "held.how"),
    "bound method": (lambda r: Helper(r).compute, "held.self.routine"),
    "wrapper": (lambda r: functools.lru_cache(closure(r)), "held.__wrapped__.routine"),
    "class attribute": (with_class_attribute, "held.ROUTINE"),
    "method's closure": (with_method_closure, "held.compute.routine"),
    "cycle": (cycle, "held.other.routine"),
}

#: Holdings no walk over the piece's own objects reaches.
NOT_SEEN: dict[str, Callable[[Any], Any]] = {
    "weak reference": weakref.ref,
    "generator": lambda r: (item for item in [r]),
    "compiled object": lambda r: map(r, []),
    "built at each call": lambda r: lambda grid: ForeignFunction(double, ["norm"])(grid, {}),
    "global of a function called in turn": lambda r: calls_one_that_names_a_global,
    "not a ForeignFunction": lambda r: double,
}


def names_a_dummy(*args: Any, how: Any = None) -> Any:
    return args, how


class Step(CalibrationScale):
    def __init__(self, held: Any) -> None:
        super().__init__(1.0, label="gain")
        self.held = held


class Noise(FractionalModelNoise):
    def __init__(self, held: Any) -> None:
        super().__init__(0.1)
        self.held = held


class Body(BlackBody):
    def __init__(self, held: Any) -> None:
        super().__init__(GRID, temperature=st.uniform(50, 50), scale=st.uniform(0, 5))
        self.held = held


class HeldKernel(Matern32):
    held: Any = None


class HeldSolver(DenseGP):
    held: Any = None


class Family(GaussianFamily):
    def __init__(self, held: Any) -> None:
        super().__init__()
        self.held = held


class JointNoise(JointGaussianProcessNoise):
    held: Any = None


def routine(fn: Any = double) -> ForeignFunction:
    return ForeignFunction(fn, ["norm"])


@pytest.mark.parametrize("piece", [Body, Step, Noise], ids=["model", "step", "noise"])
class TestWhatIsSeen:
    @pytest.mark.parametrize("how", sorted(SEEN))
    def test_a_holding_that_is_found(self, piece: Any, how: str) -> None:
        hold, path = SEEN[how]
        mine = routine()
        found = held_foreign_functions({"": piece(hold(mine))})
        assert found[path] is mine
        assert all(function is mine for function in found.values())

    @pytest.mark.parametrize("how", sorted(NOT_SEEN))
    def test_a_holding_that_is_not(self, piece: Any, how: str) -> None:
        kept = routine()
        assert held_foreign_functions({"": piece(NOT_SEEN[how](kept))}) == {}

    def test_a_module_global_the_held_function_names(self, piece: Any) -> None:
        found = held_foreign_functions({"": piece(names_a_global)})
        assert found == {"held.GLOBAL_ROUTINE": GLOBAL_ROUTINE}


def test_a_compiled_handle_is_found_and_told_apart_by_its_name_and_version() -> None:
    handles = [ctypes.pythonapi.Py_IsInitialized, ctypes.pythonapi.Py_GetVersion]
    records = [
        held_foreign_functions({"": Helper(ForeignFunction(handle, [], version=version))})[
            "routine"
        ].describe()
        for handle, version in [(handles[0], "1"), (handles[1], "1"), (handles[0], "2")]
    ]
    assert len({json.dumps(record, sort_keys=True) for record in records}) == 3


class TestTheNames:
    def test_two_in_a_set_are_named_the_same_way_in_every_process(self) -> None:
        def names(*functions: Any) -> dict[str, str]:
            held = Helper({Helper(function) for function in functions})
            found = held_foreign_functions({"": held})
            return {path: function.describe()["callable"] for path, function in found.items()}

        first, second = routine(double), routine(triple)
        assert sorted(names(first, second)) == ["routine.{}.routine#1", "routine.{}.routine#2"]
        assert names(first, second) == names(second, first)

    def test_a_key_with_no_stable_text_is_named_by_its_position(self) -> None:
        found = held_foreign_functions({"": Helper({object(): 1, double: routine()})})
        assert list(found) == ["routine.[1]"]

    def test_a_cache_filled_later_does_not_rename_what_was_found(self) -> None:
        held = Helper(Helper(routine()))
        before = held_foreign_functions({"": held})
        held._cache = [held.routine]  # type: ignore[attr-defined]
        assert held_foreign_functions({"": held}) == before


def test_every_piece_of_a_problem_can_be_walked() -> None:
    """Models, steps, families, noise models, solvers, kernels and joint groups."""

    def observed() -> Spectrum:
        return Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)

    kernel, solver = HeldKernel(1.0, 1.0), HeldSolver()
    joint = JointNoise(
        Matern32(1.0, 1.0), datasets=("a", "b"), coupling=RotationCoupling(0.1, -1.0, -1.0)
    )
    for part in (kernel, solver, joint):
        object.__setattr__(part, "held", routine())
    datasets = [
        Dataset(
            observed(),
            Instrument([Step(routine())]),
            likelihood=Likelihood(Family(routine()), GaussianProcessNoise(kernel, solver)),
            label="gp",
        ),
        Dataset(observed(), likelihood=Likelihood(GaussianFamily()), label="a"),
        Dataset(observed(), likelihood=Likelihood(GaussianFamily()), label="b"),
    ]
    problem = FittingProblem(
        Body(routine()), DatasetCollection(datasets, joint={"group": joint}), seed=1
    )
    dataset = problem.datasets["gp"]
    roots = {
        "model": problem.models["model"],
        "step": dataset.instrument.steps[0],
        "family": dataset.likelihood.family,
        "solver": dataset.likelihood.noise.solver,  # type: ignore[attr-defined]
        "kernel": dataset.likelihood.noise.kernel,  # type: ignore[attr-defined]
        "noise": dataset.likelihood.noise,
        "joint": problem.datasets.joint["group"],
    }
    assert sorted(held_foreign_functions(roots)) == [
        "family.held",
        "joint.held",
        "kernel.held",
        "model.held",
        "solver.held",
        "step.held",
    ]
    for name, root in roots.items():
        if name != "noise":
            assert list(held_foreign_functions({"": root})) == ["held"], name
