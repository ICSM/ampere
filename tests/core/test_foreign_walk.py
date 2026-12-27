"""Where a walk over a problem's pieces can find a ``ForeignFunction``, and where not (W8.20).

The table in ``docs/design/lowering.md`` §8.1 is this file's two dictionaries.
"""

from __future__ import annotations

import collections
import ctypes
import dataclasses
import functools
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
from ampere.core.foreign import held_foreign_functions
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


def in_a_module(routine: Any) -> types.ModuleType:
    module = types.ModuleType("routines")
    module.line = routine  # type: ignore[attr-defined]
    return module


#: Holdings no walk over the piece's own objects reaches.
NOT_SEEN: dict[str, Callable[[Any], Any]] = {
    "weak reference": weakref.ref,
    "generator": lambda r: (item for item in [r]),
    "compiled object": lambda r: map(r, []),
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
