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
import os
import subprocess
import sys
import textwrap
import types
import warnings
import weakref
from collections.abc import Callable, Iterator, Mapping
from typing import Any, ClassVar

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
from ampere.core.foreign import held_foreign_functions, underivable_functions
from ampere.core.likelihood import DenseGP
from ampere.results import artefact_key, provenance_attrs

GRID = np.array([1.0, 2.0, 4.0])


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
    "mapping key": (lambda r: {r: 1}, "held.key[0]"),
    "view of a mapping's values": (lambda r: {"line": r}.values(), "held.mapping.line"),
    "simple namespace": (lambda r: types.SimpleNamespace(line=r), "held.line"),
    "object array": (object_array, "held.1"),
    "helper object": (Helper, "held.routine"),
    "helper of a helper": (lambda r: Helper(Helper(r)), "held.routine.routine"),
    "slots": (Slotted, "held.routine"),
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


#: Holdings no walk over the piece's own objects reaches.
NOT_SEEN: dict[str, Callable[[Any], Any]] = {
    "weak reference": weakref.ref,
    "generator": lambda r: (item for item in [r]),
    "compiled object": lambda r: map(r, []),
    "made on request by a mapping": lambda r: MadeOnRequest(),
    "attribute of an array": on_an_array,
    "field of a structured array": in_a_structured_array,
    "attribute of a metaclass": on_a_metaclass,
    "class default of its own kind": in_a_class_default_of_its_own_kind,
    "built at each call": lambda r: lambda grid: ForeignFunction(double, ["norm"])(grid, {}),
    "a module's attribute": in_a_module,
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

    def test_a_key_with_no_stable_text_is_named_by_its_position(self) -> None:
        found = held_foreign_functions({"": Helper({object(): 1, double: routine()})})
        assert list(found) == ["routine.[1]"]

    def test_a_cache_filled_later_does_not_rename_what_was_found(self) -> None:
        held = Helper(Helper(routine()))
        before = held_foreign_functions({"": held})
        held._cache = [held.routine, held.routine.routine]  # type: ignore[attr-defined]
        assert held_foreign_functions({"": held}) == before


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


HOSTILE: dict[str, Callable[[], Any]] = {
    "__getattr__": lambda: hostile("A", __slots__=("empty",), __getattr__=refuse),
    "__getattribute__": lambda: hostile("A", __getattribute__=refuse),
    "__class__ property": lambda: hostile("A", __class__=property(refuse)),
    "__dict__ property": PropertyDict,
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


def problem_with(step: Any) -> FittingProblem:
    data = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
    return FittingProblem(Body(None), [Dataset(data, Instrument([step]))], seed=1)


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


def test_an_evaluation_does_not_move_the_keys() -> None:
    problem = composed("step", Helper(routine()))
    before = provenance_attrs(problem)
    problem.log_prob(problem.sample_prior())
    after = provenance_attrs(problem)
    assert before["ampere_problem_hash"] == after["ampere_problem_hash"]
    assert before["ampere_foreign_callables"] == after["ampere_foreign_callables"]
