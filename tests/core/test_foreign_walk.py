"""Where a walk over a problem's pieces can find a ``ForeignFunction``, and where not (W8.20).

The table in ``docs/design/lowering.md`` §8.1 is this file's two dictionaries.
"""

from __future__ import annotations

import collections
import ctypes
import dataclasses
import enum
import functools
import json
import operator
import queue
import os
import subprocess
import sys
import textwrap
import threading
import types
import warnings
import weakref
from collections.abc import Callable, Iterator, Mapping
from typing import Any, ClassVar

import astropy.units as u
import numpy as np
import pandas as pd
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
from ampere.core import foreign
from ampere.core.foreign import (
    held_foreign_functions,
    model_foreign_functions,
    underivable_functions,
)
from ampere.core.likelihood import DenseGP
from ampere.results import artefact_key, provenance_attrs

GRID = np.array([1.0, 2.0, 4.0])
#: Where some projects keep their routines.
REGISTRY: dict[str, Any] = {}
REGISTRY_OBJECT: Any = types.SimpleNamespace()


# -- the holdings ------------------------------------------------------------------


def double(grid: Any, norm: float) -> Any:
    return 2.0 * norm * grid


def triple(grid: Any, norm: float) -> Any:
    return 3.0 * norm * grid


GLOBAL_ROUTINE = ForeignFunction(double, ["norm"])
OTHER_LAYER = ForeignFunction(triple, ["norm"])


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


class MadeOnRequest(Mapping[str, Any]):
    """A mapping whose values are made on request and kept nowhere."""

    def __getitem__(self, key: str) -> Any:
        return ForeignFunction(double, ["norm"])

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


def with_attribute(base: type, routine: Any) -> Any:
    """*base* itself where it takes an attribute, or a class of our own made of it."""
    held = base() if base is threading.local else type("Own", (base,), {})()
    held.routine = routine
    return held


def object_array(routine: Any) -> Any:
    array = np.empty(2, dtype=object)
    array[1] = routine
    return array


def keyword_only(routine: Any) -> Any:
    def compute(grid: Any, norm: float, *, how: Any = routine) -> Any:
        return how(grid, {"norm": norm})

    return compute


def with_property(routine: Any) -> Any:
    class Holder:
        @property
        def line(self) -> Any:
            return routine

    return Holder()


def with_static_method(routine: Any) -> Any:
    class Holder:
        line = staticmethod(closure(routine))

    return Holder()


def with_dunder(routine: Any) -> Any:
    class Holder:
        def __getitem__(self, grid: Any) -> Any:
            return routine(grid, {"norm": 1.0})

    return Holder()


def holding_class(routine: Any) -> Any:
    return type("Kind", (), {"ROUTINE": routine})


def with_class_method(routine: Any) -> Any:
    class Kind:
        ROUTINE = routine

        @classmethod
        def compute(cls, grid: Any) -> Any:
            return cls.ROUTINE(grid, {"norm": 1.0})

    return Kind.compute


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
    "user dict": (lambda r: collections.UserDict(line=r), "held.line"),
    "chain map": (lambda r: collections.ChainMap({}, {"line": r}), "held.line"),
    "chain map, two layers": (
        lambda r: collections.ChainMap({"line": r}, {"line": OTHER_LAYER}),
        "held.line",
    ),
    "mapping key": (lambda r: {r: 1}, "held.key[ForeignFunction]"),
    "view of a mapping's values": (lambda r: {"line": r}.values(), "held.mapping.line"),
    "simple namespace": (lambda r: types.SimpleNamespace(line=r), "held.line"),
    "object array": (object_array, "held.1"),
    "helper object": (Helper, "held.routine"),
    "helper of a helper": (lambda r: Helper(Helper(r)), "held.routine.routine"),
    "slots": (Slotted, "held.routine"),
    "attribute of text": (lambda r: with_attribute(str, r), "held.routine"),
    "attribute of a number": (lambda r: with_attribute(int, r), "held.routine"),
    "thread's own attributes": (lambda r: with_attribute(threading.local, r), "held.routine"),
    "attribute of a thread-local subclass": (
        lambda r: with_attribute(type("Local", (threading.local,), {}), r),
        "held.routine",
    ),
    "dataclass": (Record, "held.routine"),
    "named tuple": (lambda r: Pair("line", r), "held.1"),
    "closure": (closure, "held.routine"),
    "default argument": (defaulted, "held.defaults"),
    "keyword-only default": (keyword_only, "held.how"),
    "partial": (lambda r: functools.partial(names_a_dummy, r), "held.0"),
    "partial's keyword": (lambda r: functools.partial(names_a_dummy, how=r), "held.how"),
    "bound method": (lambda r: Helper(r).compute, "held.self.routine"),
    "wrapper": (lambda r: functools.lru_cache(closure(r)), "held.__wrapped__.routine"),
    "class attribute": (with_class_attribute, "held.ROUTINE"),
    "method's closure": (with_method_closure, "held.compute.routine"),
    "property": (with_property, "held.line.get.routine"),
    "static method": (with_static_method, "held.line.func.routine"),
    "special method": (with_dunder, "held.__getitem__.routine"),
    "class": (holding_class, "held.ROUTINE"),
    "bound class method": (with_class_method, "held.self.ROUTINE"),
    "built-in bound method": (lambda r: {"line": r}.get, "held.self.line"),
    "library object": (lambda r: np.vectorize(closure(r)), "held.pyfunc.routine"),
    "cycle": (cycle, "held.other.routine"),
}


def in_a_module(routine: Any) -> types.ModuleType:
    module = types.ModuleType("routines")
    module.line = routine  # type: ignore[attr-defined]
    return module


class WithAttributes(np.ndarray):
    """An array that carries more than its numbers."""


def on_an_array(routine: Any) -> Any:
    array = np.zeros(2).view(WithAttributes)
    array.routine = routine  # type: ignore[attr-defined]
    return array


def in_a_structured_array(routine: Any) -> Any:
    array = np.zeros(1, dtype=[("routine", object)])
    array["routine"][0] = routine
    return array


def on_a_metaclass(routine: Any) -> Any:
    return type("Meta", (type,), {"ROUTINE": routine})("Holder", (), {})()


def in_a_class_default_of_its_own_kind(routine: Any) -> Any:
    kind = type("Holder", (Helper,), {})
    kind.default = kind(routine)  # type: ignore[attr-defined]
    return kind(None)


def named_only_where_it_is_made(routine: Any) -> Any:
    class Holder:
        def __init__(self) -> None:
            self.shape = routine.shape

    return Holder()


def in_a_simple_queue(routine: Any) -> Any:
    kept: Any = queue.SimpleQueue()
    kept.put(routine)
    return kept


def through_a_global_mapping(routine: Any) -> Any:
    REGISTRY["line"] = routine
    return lambda grid: REGISTRY["line"](grid, {"norm": 1.0})


def through_a_global_helper(routine: Any) -> Any:
    REGISTRY_OBJECT.line = routine
    return lambda grid: REGISTRY_OBJECT.line(grid, {"norm": 1.0})


#: Holdings no walk over the piece's own objects reaches.
NOT_SEEN: dict[str, Callable[[Any], Any]] = {
    "weak reference": weakref.ref,
    "generator": lambda r: (item for item in [r]),
    "compiled object": lambda r: map(r, []),
    "table of objects": lambda r: pd.Series([r], dtype=object),
    "argument of an exception": ValueError,
    "slice": lambda r: slice(r),
    "compiled queue": in_a_simple_queue,
    "global mapping": through_a_global_mapping,
    "global helper object": through_a_global_helper,
    "made on request by a mapping": lambda r: MadeOnRequest(),
    "attribute of an array": on_an_array,
    "field of a structured array": in_a_structured_array,
    "attribute of a metaclass": on_a_metaclass,
    "class default of its own kind": in_a_class_default_of_its_own_kind,
    "built at each call": lambda r: lambda grid: ForeignFunction(double, ["norm"])(grid, {}),
    "a module's attribute": in_a_module,
    "named only in __init__": named_only_where_it_is_made,
    "argument of a method caller": lambda r: operator.methodcaller("line", r),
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

    def test_a_function_two_objects_share_is_named_the_same_under_any_string_hash(self) -> None:
        """A set's order follows the interpreter's hash seed, and the name must not (W8.20)."""
        script = textwrap.dedent(
            """
            import dataclasses, sys, typing
            sys.path.insert(0, sys.argv[1])
            from test_foreign_walk import Helper, held_foreign_functions, routine

            @dataclasses.dataclass(frozen=True)
            class A:
                name: str
                alpha: typing.Any = dataclasses.field(compare=False)

            @dataclasses.dataclass(frozen=True)
            class B:
                name: str
                beta: typing.Any = dataclasses.field(compare=False)

            shared = Helper(routine())
            members = {A("a", shared), B("b", shared)}
            found = held_foreign_functions({"": Helper(members)})
            print(type(next(iter(members))).__name__, *found)
            """
        )
        said = set()
        for seed in range(6):
            ran = subprocess.run(
                [sys.executable, "-W", "ignore", "-c", script, os.path.dirname(__file__)],
                env={**os.environ, "PYTHONHASHSEED": str(seed)},
                capture_output=True,
                text=True,
                check=True,
            )
            said.add(tuple(ran.stdout.split()))
        assert {first for first, _ in said} == {"A", "B"}, "no two of the seeds differ in order"
        assert {path for _, path in said} == {"routine.{}.alpha.routine"}

    def test_a_mapping_filled_in_another_order_gives_the_same_name(self) -> None:
        shared = Helper(routine())
        items = {"a": Helper(shared), "b": Slotted(shared)}
        turned = dict(reversed(items.items()))
        assert (
            list(held_foreign_functions({"": items}))
            == list(held_foreign_functions({"": turned}))
            == ["a.routine.routine"]
        )

    @pytest.mark.parametrize("turned", [False, True])
    def test_two_that_share_a_path_are_numbered_by_what_they_are(self, turned: bool) -> None:
        """Whichever comes first: two default arguments share a path, in an order we choose."""
        first, second = (triple, double) if turned else (double, triple)

        one, two = routine(first), routine(second)

        def compute(grid: Any, a: Any = one, b: Any = two) -> Any:
            return a, b

        found = held_foreign_functions({"": compute})
        assert {path: function.fn for path, function in found.items()} == {
            "defaults#1": double,
            "defaults#2": triple,
        }

    def test_a_public_way_in_beats_a_shorter_private_one(self) -> None:
        held = types.SimpleNamespace(_short=routine())
        held.box = [[held._short]]
        assert list(held_foreign_functions({"": held})) == ["box.0.0"]

    def test_a_dotted_key_and_a_nested_one_are_told_apart(self) -> None:
        def names(first: Any, second: Any) -> dict[str, Any]:
            held = {"a.b": routine(first), "a": {"b": routine(second)}, "1": OTHER_LAYER}
            found = held_foreign_functions({"": held})
            return {path: function.fn for path, function in found.items()}

        assert names(double, triple) == {"a.b#1": triple, "a.b#2": double, "1": triple}
        assert names(triple, double) == {"a.b#1": double, "a.b#2": triple, "1": triple}

    def test_a_cache_filled_later_does_not_rename_what_was_found(self) -> None:
        held = Helper(Helper(routine()))
        before = held_foreign_functions({"": held})
        held._cache = [held.routine, held.routine.routine]  # type: ignore[attr-defined]
        assert held_foreign_functions({"": held}) == before


# -- which key goes with which routine -----------------------------------------------------


class Species:
    """A key of the user's own: its text is their code, which the walk does not run."""

    def __init__(self, name: str) -> None:
        self.name = name

    def __str__(self) -> str:
        raise RuntimeError("the walk ran the user's code")


KEYS: dict[str, tuple[Any, Any]] = {
    "text": ("a", "b"),
    "units": (u.um, u.mm),
    "types": (int, Species),
    "frozen sets": (frozenset({"a", "b"}), frozenset({"a", "c"})),
    "ranges": (range(2), range(3)),
    "tuples of these": ((u.um, "a"), (u.um, frozenset({1}))),
    "named tuples": (Pair("a", 1), Pair("a", 2)),
    "text and a number that read the same": ("1", 1),
}


def problem_hash(held: Any) -> str:
    return provenance_attrs(composed("step", held))["ampere_problem_hash"]


class TestWhichKeyGoesWithWhich:
    @pytest.mark.parametrize("how", sorted(KEYS))
    def test_exchanging_two_routines_moves_the_hash_and_reordering_does_not(self, how: str) -> None:
        one, two = KEYS[how]
        first, second = routine(double), routine(triple)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            before = problem_hash({one: first, two: second})
            assert problem_hash({one: second, two: first}) != before
            assert problem_hash({two: second, one: first}) == before

    def test_a_key_with_no_text_is_warned_about_once_by_name(self) -> None:
        one, two = Species("CO"), Species("SiO")
        first, second = routine(double), routine(triple)
        with pytest.warns(UserWarning, match="which key goes with which") as caught:
            problem = composed("step", {one: first, two: second})
            before = provenance_attrs(problem)["ampere_problem_hash"]
        said = [str(w.message) for w in caught if "which key" in str(w.message)]
        assert len(said) == 1
        assert "sed.instrument.gain.held (a builtins.dict)" in said[0]
        with pytest.warns(UserWarning, match="which key goes with which"):
            assert problem_hash({one: second, two: first}) == before

    def test_not_where_there_is_nothing_to_confuse(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            composed("step", {Species("CO"): routine()})
            composed("step", {Species("CO"): 1.0, Species("SiO"): "text"})


# -- it runs none of the user's code, and never raises ---------------------------------------


def refuse(*args: Any, **kwargs: Any) -> Any:
    raise RuntimeError("the walk ran the user's code")


def dead_proxy() -> Any:
    return weakref.proxy(Helper(None))


def hostile(name: str, base: type = object, *args: Any, **members: Any) -> Any:
    return type(name, (base,), members)(*args)


class PropertyDict:
    __slots__ = ()
    __dict__ = property(refuse)  # type: ignore[assignment]


class UnprintableText(str):
    __str__ = __repr__ = refuse  # type: ignore[assignment]


class UnprintableKey(enum.Enum):
    RED = 1
    __str__ = __repr__ = refuse  # type: ignore[assignment]


def no_module() -> Any:
    made = hostile("Nowhere")
    type(made).__module__ = None  # type: ignore[assignment]
    return made


def unhashable_later() -> Any:
    """Two layers with a key whose class refuses, since it was put there, to be compared."""
    key = hostile("Key")
    chain = collections.ChainMap({key: 1.0}, {key: 2.0})
    type(key).__hash__ = type(key).__eq__ = refuse  # type: ignore[assignment,method-assign]
    return chain


class ReplacedDict:
    """An object with attributes that the class hides."""

    __dict__ = property(refuse)  # type: ignore[assignment]

    def __init__(self, line: Any) -> None:
        object.__setattr__(self, "line", line)


HOSTILE: dict[str, Callable[[], Any]] = {
    "__getattr__": lambda: hostile("A", __slots__=("empty",), __getattr__=refuse),
    "__getattribute__": lambda: hostile("A", __getattribute__=refuse),
    "__class__ property": lambda: hostile("A", __class__=property(refuse)),
    "__dict__ property, and no attributes": PropertyDict,
    "list with its own __iter__": lambda: hostile("A", list, [1], __iter__=refuse),
    "dict with its own items": lambda: hostile(
        "A", dict, {"a": 1}, items=refuse, keys=refuse, __iter__=refuse, __getitem__=refuse
    ),
    "set with its own __iter__": lambda: hostile("A", set, [1], __iter__=refuse),
    "partial with its own func": lambda: hostile(
        "A", functools.partial, names_a_dummy, func=property(refuse)
    ),
    "mapping that cannot be read": lambda: hostile(
        "A", Mapping, __iter__=refuse, __len__=refuse, __getitem__=refuse
    ),
    "proxy of such a mapping": lambda: types.MappingProxyType(
        HOSTILE["mapping that cannot be read"]()
    ),
    "text key": lambda: {UnprintableText("a"): Helper(None)},
    "enumeration key": lambda: {UnprintableKey.RED: Helper(None)},
    "attribute of another class's instance": lambda: hostile("A", line=property(refuse)),
    "dead weak proxy": dead_proxy,
    "class without a module": no_module,
    "class that cannot be hashed": lambda: type("Meta", (type,), {"__eq__": refuse})("A", (), {})(),
    "class whose hash raises": lambda: type("Meta", (type,), {"__hash__": refuse})("A", (), {})(),
    "key that cannot be hashed again": unhashable_later,
}


class TestItRunsNoneOfTheUsersCode:
    @pytest.mark.parametrize("how", sorted(HOSTILE))
    def test_an_object_that_answers_nothing_is_passed_over(self, how: str) -> None:
        """Nothing raises and nothing warns, since nothing was asked; its neighbours are found."""
        held = [HOSTILE[how](), Helper(routine())]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert list(held_foreign_functions({"": Helper(held)})) == ["routine.1.routine"]
            record = provenance_attrs(composed("step", held))["ampere_foreign_callables"]
        assert list(json.loads(record)["sed"]) == ["instrument.gain.held.1.routine"]

    def test_an_enumeration_key_keeps_its_name_without_its_own_text(self) -> None:
        found = held_foreign_functions({"": {UnprintableKey.RED: routine()}})
        assert list(found) == ["UnprintableKey.RED"]

    def test_an_open_npz_is_not_read(self, tmp_path: Any, monkeypatch: Any) -> None:
        np.savez(tmp_path / "table.npz", opacity=np.arange(3.0))
        with np.load(tmp_path / "table.npz") as table:
            monkeypatch.setattr(type(table), "__getitem__", refuse)
            problem = composed("step", table)
            assert "ampere_foreign_callables" not in provenance_attrs(problem)
            assert underivable_functions({"": problem.datasets["sed"].instrument}) == {}


class TestOneThatCannotBeRead:
    @staticmethod
    def endless() -> Any:
        """Python's own mapping, whose items never end."""
        chain = collections.ChainMap({})
        chain.maps.append(chain)
        return chain

    def test_it_is_left_out_with_one_warning_that_names_it(self) -> None:
        held = [self.endless(), Helper(routine())]
        with pytest.warns(UserWarning, match="ampere: could not look") as caught:
            found = held_foreign_functions({"gain": Helper(held)})
        assert list(found) == ["gain.routine.1.routine"]
        assert len(caught) == 1
        said = str(caught[0].message)
        assert "gain.routine.0 (a ChainMap, RecursionError)" in said
        assert "register_buffer" in said

    def test_nothing_beside_it_is_lost(self) -> None:
        """Each thing an object holds is guarded by itself."""
        step = Step(self.endless())
        step.line = routine()  # type: ignore[attr-defined]
        with pytest.warns(UserWarning, match="could not look"):
            assert list(held_foreign_functions({"": step})) == ["line"]

    def test_a_class_that_hides_its_attributes_is_reported(self) -> None:
        held = [ReplacedDict(routine()), Helper(routine())]
        with pytest.warns(UserWarning, match=r"routine\.0 \(a ReplacedDict, its class replaces"):
            assert list(held_foreign_functions({"": Helper(held)})) == ["routine.1.routine"]

    def test_the_reference_backend_says_so_at_composition(self) -> None:
        """And not from the record, which is taken when the sampling is over."""
        with pytest.warns(UserWarning, match="could not look"):
            problem = composed("step", self.endless())
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            provenance_attrs(problem)

    def test_a_problem_says_so_once_however_often_it_is_walked(self) -> None:
        with pytest.warns(UserWarning) as caught:
            problem = composed("step", [self.endless(), Helper(routine())])
            first = provenance_attrs(problem)
            second = provenance_attrs(problem)
        said = [str(w.message) for w in caught if "could not look" in str(w.message)]
        assert len(said) == 1
        assert "sed.instrument.gain.held.0" in said[0]
        assert first["ampere_problem_hash"] == second["ampere_problem_hash"]


# -- what a piece does not hold ----------------------------------------------------------------


class Plain(CalibrationScale):
    """A step with a routine as its default, for the classes below to replace."""

    line: Any = GLOBAL_ROUTINE

    def __init__(self) -> None:
        super().__init__(1.0, label="gain")


class Replaced(Plain):
    line = ForeignFunction(triple, ["norm"])


class Cleared(Plain):
    line = None


class NamesOne(CalibrationScale):
    def compute(self, grid: Any) -> Any:
        return GLOBAL_ROUTINE(grid, {"norm": 1.0})


class DoesNot(NamesOne):
    def compute(self, grid: Any) -> Any:
        return grid


class AsksItsBase(NamesOne):
    def compute(self, grid: Any) -> Any:
        return 2.0 * super().compute(grid)


class AsksItsBaseByName(NamesOne):
    def compute(self, grid: Any) -> Any:
        return 2.0 * NamesOne.compute(self, grid)


class NamesOneInside(CalibrationScale):
    def compute(self, grid: Any) -> Any:
        return [(lambda x: GLOBAL_ROUTINE(x, {"norm": 1.0}))(x) for x in grid]


def logged(method: Any) -> Any:
    @functools.wraps(method)
    def inner(*args: Any, **kwargs: Any) -> Any:
        return method(*args, **kwargs)

    return inner


def unmarked(method: Any) -> Any:
    return lambda *args: method(*args)


class Timed:
    """A decorator that is an object, with its function in a slot."""

    __slots__ = ("method",)

    def __init__(self, method: Any) -> None:
        self.method = method

    def __call__(self, *args: Any) -> Any:
        return self.method(*args)

    def __get__(self, obj: Any, owner: Any = None) -> Any:
        return functools.partial(self, obj)


class Compiled(ctypes._CFuncPtr):  # type: ignore[name-defined,misc]
    """A callable written in C, which says nothing of what it calls."""

    _flags_ = ctypes._FUNCFLAG_CDECL  # type: ignore[attr-defined]
    _restype_ = None


DECORATORS: dict[str, Callable[[Any], Any]] = {
    "functools.wraps": logged,
    "closure alone": unmarked,
    "partialmethod": functools.partialmethod,
    "lru_cache": functools.lru_cache,
    "two of them": lambda method: logged(functools.partialmethod(method)),
    "object": Timed,
    "compiled": lambda method: Compiled(),
}


class NamesOneAsAProperty(CalibrationScale):
    @property
    def table(self) -> Any:
        return GLOBAL_ROUTINE


class Registered(CalibrationScale):
    """A class that remembers every step made of it."""

    made: ClassVar[list[Any]] = []

    def __init__(self, line: Any = None) -> None:
        super().__init__(1.0, label="gain")
        self.line = line
        type(self).made.append(self)


class TestWhatAPieceDoesNotHold:
    def test_only_the_name_that_lookup_finds_counts(self) -> None:
        assert held_foreign_functions({"": Plain()}) == {"line": GLOBAL_ROUTINE}
        assert held_foreign_functions({"": Replaced()}) == {"line": Replaced.line}
        assert held_foreign_functions({"": Cleared()}) == {}
        for value in (None, routine(triple)):
            step = Plain()
            step.line = value
            assert held_foreign_functions({"": step}) == ({"line": value} if value else {})

    def test_a_method_that_was_replaced_counts_only_where_it_is_still_called(self) -> None:
        def paths(kind: Any) -> list[str]:
            return list(held_foreign_functions({"": kind(1.0, label="gain")}))

        assert paths(DoesNot) == []
        for kind in (NamesOne, AsksItsBase, AsksItsBaseByName, NamesOneInside):
            assert paths(kind) == ["compute.GLOBAL_ROUTINE"], kind.__name__

    @pytest.mark.parametrize("how", sorted(DECORATORS))
    def test_so_does_one_replaced_under_a_decorator(self, how: str) -> None:
        def compute(self: Any, grid: Any) -> Any:
            return super(type(self), self).compute(grid)

        def alone(self: Any, grid: Any) -> Any:
            return grid

        def paths(method: Any) -> list[str]:
            kind = type("Child", (NamesOne,), {"compute": DECORATORS[how](method)})
            return list(held_foreign_functions({"": kind(1.0, label="gain")}))

        assert paths(compute) == ["compute.GLOBAL_ROUTINE"]
        assert paths(alone) == (["compute.GLOBAL_ROUTINE"] if how == "compiled" else [])

    def test_and_a_cached_property_that_reads_its_base(self) -> None:
        class Cached(NamesOneAsAProperty):
            @functools.cached_property
            def table(self) -> Any:
                return super().table

        class Alone(NamesOneAsAProperty):
            @functools.cached_property
            def table(self) -> Any:
                return None

        found = held_foreign_functions({"": Cached(1.0, label="gain")})
        assert found == {"table.get.GLOBAL_ROUTINE": GLOBAL_ROUTINE}
        assert held_foreign_functions({"": Alone(1.0, label="gain")}) == {}

    def test_a_property_wins_over_what_the_instance_stores_under_its_name(self) -> None:
        step = NamesOneAsAProperty(1.0, label="gain")
        vars(step)["table"] = "stale"
        assert held_foreign_functions({"": step}) == {"table.get.GLOBAL_ROUTINE": GLOBAL_ROUTINE}

    def test_a_registry_on_the_class_does_not_join_its_instances(self) -> None:
        clean = Registered()
        attrs = provenance_attrs(problem_with(clean))
        Registered(routine())
        assert held_foreign_functions({"": clean}) == {}
        assert (
            provenance_attrs(problem_with(clean)).items()
            >= {name: attrs[name] for name in ("ampere_problem_hash", "ampere_model_hash")}.items()
        )

    @pytest.mark.parametrize("nested", [False, True], ids=["project", "project in a helper"])
    def test_a_project_the_piece_points_back_to_does_not_either(self, nested: bool) -> None:
        project = types.SimpleNamespace()
        clean, other = Step(None), Step(None)
        clean.project = Helper(project) if nested else project  # type: ignore[attr-defined]
        project.steps = {"mine": clean, "other": other}
        project.instrument = Instrument([other])
        other.line = routine()  # type: ignore[attr-defined]
        assert held_foreign_functions({"": clean}) == {}
        project.line = routine(triple)
        assert len(held_foreign_functions({"": clean})) == 1

    def test_a_routine_left_out_for_that_reason_is_named_once(self) -> None:
        clean, other = Step(None), Step(None)
        clean.around = types.SimpleNamespace(parent=clean, other=other)  # type: ignore[attr-defined]
        other.line = routine()  # type: ignore[attr-defined]
        with pytest.warns(UserWarning, match="is not recorded") as caught:
            problem = problem_with(clean)
            provenance_attrs(problem)
        said = [str(w.message) for w in caught if "is not recorded" in str(w.message)]
        assert len(said) == 1
        assert "default.instrument.gain.around.other.line" in said[0]
        assert "as an attribute of this one" in said[0]

    def test_but_not_where_the_problem_records_it_for_itself(self) -> None:
        clean, other = Step(None), CalibrationScale(1.0, label="other")
        clean.project = types.SimpleNamespace(steps=[clean, other])  # type: ignore[attr-defined]
        other.held = routine()  # type: ignore[attr-defined]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            problem = problem_with(clean, other)
        assert list(problem.foreign_functions["default"]) == ["instrument.other.held"]

    def test_a_part_that_points_back_is_still_a_part(self) -> None:
        whole, part = Body(None), Body(routine())
        whole.parts = [part]  # type: ignore[attr-defined]
        part.whole = whole  # type: ignore[attr-defined]
        assert list(held_foreign_functions({"": whole})) == ["parts.0.held"]
        whole = Body(Helper(Body(routine())))
        assert list(held_foreign_functions({"": whole})) == ["held.routine.held"]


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


# -- what a run records and a cache is keyed on ------------------------------------------

#: Each place in a problem, and how a run's record names it.
PLACES = {
    "model": ("model", ""),
    "step": ("sed", "instrument.gain."),
    "instrument": ("sed", "instrument."),
    "noise": ("sed", "likelihood.noise."),
    "solver": ("sed", "likelihood.solver."),
    "kernel": ("sed", "likelihood.kernel."),
    "family": ("sed", "likelihood.family."),
    "joint": ("group", ""),
    "joint kernel": ("group", "kernel."),
    "joint coupling": ("group", "coupling."),
}


def problem_with(*steps: Any) -> FittingProblem:
    data = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
    return FittingProblem(Body(None), [Dataset(data, Instrument(list(steps)))], seed=1)


def composed(place: str, held: Any) -> FittingProblem:
    """A problem with every kind of piece, one of which holds *held*."""

    def data() -> Spectrum:
        return Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)

    noise = GaussianProcessNoise(Matern32(1.0, 1.0), DenseGP())
    joint = JointGaussianProcessNoise(
        Matern32(1.0, 1.0), datasets=("a", "b"), coupling=RotationCoupling(0.1, -1.0, -1.0)
    )
    instrument = Instrument([CalibrationScale(1.0, label="gain")])
    family = GaussianFamily()
    model = BlackBody(GRID, temperature=st.uniform(50, 50), scale=st.uniform(0, 5))
    pieces = {
        "model": model,
        "step": instrument.steps[0],
        "instrument": instrument,
        "noise": noise,
        "solver": noise.solver,
        "kernel": noise.kernel,
        "family": family,
        "joint": joint,
        "joint kernel": joint.kernel,
        "joint coupling": joint.coupling,
    }
    object.__setattr__(pieces[place], "held", held)
    datasets = [
        Dataset(data(), instrument, likelihood=Likelihood(family, noise), label="sed"),
        Dataset(data(), likelihood=Likelihood(GaussianFamily()), label="a"),
        Dataset(data(), likelihood=Likelihood(GaussianFamily()), label="b"),
    ]
    collection = DatasetCollection(datasets, joint={"group": joint})
    return FittingProblem(model, collection, seed=1)


def moved(place: str, hold: Callable[[Any], Any], path: str) -> None:
    """Swapping the routine held in *place* moves every key, and the record names both."""
    first, again, second = (composed(place, hold(routine(fn))) for fn in (double, double, triple))
    attrs = [provenance_attrs(problem) for problem in (first, again, second)]
    for name in ("ampere_model_hash", "ampere_problem_hash"):
        assert attrs[0][name] == attrs[1][name]
        assert attrs[0][name] != attrs[2][name]
    settings: dict[str, Any] = {
        "layout": "flat",
        "method": "npe",
        "architecture": "maf",
        "budget": 10,
        "rounds": 1,
    }
    keys = [artefact_key(problem, **settings).digest() for problem in (first, again, second)]
    assert keys[0] == keys[1] != keys[2]
    component, prefix = PLACES[place]
    for record, fn in zip(attrs[1:], (double, triple), strict=True):
        named = json.loads(record["ampere_foreign_callables"])[component][prefix + path]
        assert named["callable"] == f"{__name__}.{fn.__name__}"
        assert named["arguments"] == ["norm"]


@pytest.mark.parametrize("how", sorted(SEEN))
@pytest.mark.parametrize("place", ["model", "step", "noise"])
def test_swapping_a_routine_that_is_seen_moves_the_keys(place: str, how: str) -> None:
    hold, path = SEEN[how]
    moved(place, hold, path)


@pytest.mark.parametrize("place", sorted(set(PLACES) - {"model", "step", "noise"}))
def test_so_does_one_in_every_other_piece(place: str) -> None:
    moved(place, Helper, "held.routine")


def test_two_direct_holdings_whose_names_read_the_same_are_both_kept() -> None:
    """W8.0 kept one of them, so the other could be swapped and no hash moved."""
    clashing = Body({"b": routine(double)})
    clashing.__dict__["held.b"] = routine(triple)
    # The walk records the shared one at its shortest path, so only the other is at the clash.
    shared = Body({"a.routine": (kept := routine(double)), "a": Helper(routine(triple))})
    shared.line = kept
    for model in (Body({"1": routine(double), 1: routine(triple)}), clashing, shared):
        found = model_foreign_functions(model)
        assert {function.fn for function in found.values()} == {double, triple}
        assert len(found) == (3 if model is shared else 2)


def test_a_record_makes_each_walk_once(monkeypatch: pytest.MonkeyPatch) -> None:
    problem = composed("model", Helper(routine()))
    walked: list[tuple[str, ...]] = []
    walk = foreign._walk_now

    def counted(roots: Mapping[str, object], **kwargs: Any) -> Any:
        walked.append(tuple(f"{name} {id(root)}" for name, root in roots.items()))
        return walk(roots, **kwargs)

    monkeypatch.setattr(foreign, "_walk_now", counted)
    provenance_attrs(problem)
    assert len(walked) == len(set(walked)) > 0
    before = len(walked)
    provenance_attrs(problem)  # nothing is remembered from one record to the next
    assert len(walked) == 2 * before


def test_a_walk_kept_is_not_given_for_another_object_of_the_same_name() -> None:
    with foreign.walking_once():
        for fn in (double, triple):
            found = model_foreign_functions(Body(Helper(routine(fn))))
            assert [function.fn for function in found.values()] == [fn]


def test_a_model_s_attribute_that_will_not_say_its_class_is_not_reported() -> None:
    """The walk looks into it all the same; only a mapping's items are then unread."""
    held = type("A", (Helper,), {})(routine())
    model = Body(held)  # which asks for the class itself, of what is assigned
    type(held).__getattribute__ = refuse  # type: ignore[method-assign,assignment]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert list(model_foreign_functions(model)) == ["held.routine"]
    model = Body(HOSTILE["mapping that cannot be read"]())
    type(model.held).__getattribute__ = refuse  # type: ignore[method-assign,assignment]
    with pytest.warns(UserWarning, match="could not look"):
        assert model_foreign_functions(model) == {}


def test_an_evaluation_does_not_move_the_keys() -> None:
    problem = composed("step", Helper(routine()))
    before = provenance_attrs(problem)
    problem.log_prob(problem.sample_prior())
    after = provenance_attrs(problem)
    assert before["ampere_problem_hash"] == after["ampere_problem_hash"]
    assert before["ampere_foreign_callables"] == after["ampere_foreign_callables"]
