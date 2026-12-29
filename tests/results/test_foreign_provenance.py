"""A foreign function in a run's provenance, wherever a piece holds it (W8.20)."""

from __future__ import annotations

import collections
import enum
import importlib
import importlib.util
import json
import types
from collections.abc import Callable, Iterator, Mapping
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere import core
from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    ForeignFunction,
    GaussianFamily,
    Instrument,
    Likelihood,
    Parameter,
    RotationCoupling,
    Spectrum,
    StudentTFamily,
    Tie,
)
from ampere.inference import EmceeEngine
from ampere.results import provenance, provenance_attrs

GRID = np.array([1.0, 2.0, 4.0])


def observed() -> Spectrum:
    return Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.125) * u.Jy)


def backend_of(name: str) -> Any:
    if name != "reference" and importlib.util.find_spec(name) is None:
        pytest.skip(f"needs ampere[{name}]")
    module = importlib.import_module(f"ampere.backends.{name}")
    if name == "jax":
        module.configure_x64()
    return module


def piece(module: Any, name: str) -> Any:
    """*name* from the backend, or from ``ampere.core`` where that is the reference one."""
    return getattr(module, name, None) or getattr(core, name)


def body(module: Any) -> Any:
    return module.BlackBody(GRID, temperature=st.uniform(50, 50), scale=st.uniform(0, 5))


# -- problems with no foreign function: nothing about them may move ------------------


def _plain(module: Any) -> FittingProblem:
    step = module.CalibrationScale(st.uniform(0.5, 1.0), label="gain")
    noise = module.FractionalModelNoise(st.uniform(0.0, 0.5))
    likelihood = Likelihood(StudentTFamily(st.uniform(2.0, 8.0)), noise)
    return FittingProblem(
        body(module), [Dataset(observed(), Instrument([step]), likelihood=likelihood)], seed=1
    )


def _gp(module: Any) -> FittingProblem:
    kernel = piece(module, "Matern32")(st.uniform(0.0, 1.0), st.uniform(0.5, 4.0))
    noise = piece(module, "GaussianProcessNoise")(kernel, piece(module, "DenseGP")())
    datasets = [
        Dataset(observed(), likelihood=Likelihood(GaussianFamily(), noise), label="sed"),
        Dataset(
            observed(),
            Instrument([module.CalibrationScale(st.uniform(0.5, 1.0), label="gain")]),
            likelihood=Likelihood(GaussianFamily(), piece(module, "IndependentNoise")(jitter=0.25)),
            label="spectrum",
        ),
    ]
    return FittingProblem(body(module), datasets, seed=1)


def _tied(module: Any) -> FittingProblem:
    steps = [module.CalibrationScale(st.uniform(0.5, 1.0), label="gain") for _ in range(2)]
    likelihood = [
        Likelihood(GaussianFamily(), piece(module, "IndependentNoise")()) for _ in range(2)
    ]
    datasets = [
        Dataset(observed(), Instrument([step], label=label), likelihood=score, label=label)
        for step, score, label in zip(steps, likelihood, "ab", strict=True)
    ]
    tie = Tie("gain", ("a.instrument.gain.scale", "b.instrument.gain.scale"))
    return FittingProblem(body(module), datasets, ties=[tie], seed=1)


def _joint(module: Any) -> FittingProblem:
    noise = piece(module, "JointGaussianProcessNoise")(
        piece(module, "Matern32")(1.0, st.uniform(0.5, 4.0)),
        piece(module, "DenseGP")(),
        datasets=("a", "b"),
        coupling=RotationCoupling(0.5, -1.0, -1.0),
    )
    members = [
        Dataset(
            observed(),
            likelihood=Likelihood(GaussianFamily(), piece(module, "IndependentNoise")()),
            label=label,
        )
        for label in "ab"
    ]
    return FittingProblem(body(module), DatasetCollection(members, joint={"group": noise}), seed=1)


UNCHANGED: dict[str, Callable[[Any], FittingProblem]] = {
    "plain": _plain,
    "gp": _gp,
    "tied": _tied,
    "joint": _joint,
}

#: ``(ampere_problem_hash, ampere_model_hash)``, computed on master at a9f39f1, before W8.20.
BEFORE: dict[tuple[str, str], tuple[str, str]] = {
    ("reference", "gp"): ("6a150aedf517b1ff504c0816d354152d", "b1c47aef4b0cda25e9ef0ef6849229c0"),
    ("reference", "joint"): (
        "b0701ed9a2efd077c8f5323db5717e66",
        "476154e1703e820b408390def02434e5",
    ),
    ("reference", "plain"): (
        "91eddf1c89504fe17a28f9b8b8721a74",
        "a51d64715abc60d84afce3744a2ea160",
    ),
    ("reference", "tied"): ("58619ab8aabc58d19206c2fe38f47b70", "f3a941a257da7a285748bf84d0e202d0"),
    ("torch", "gp"): ("2c4589827b9f01bac7930b82420bc9e6", "1f50e04a3f80429bad51e62bb7a64d6f"),
    ("torch", "joint"): ("246d71f7168502feb27ece81d5a9ff1e", "273d0bd89258f1299134d24f1142fde7"),
    ("torch", "plain"): ("efc3fcf74c04bd80fea9f69c6f96e209", "0d020f51d0a4984a8b43a4681e643a87"),
    ("torch", "tied"): ("553a750b1a2103ed19164019f6d88281", "8fc34897ee78f5736b003d2e7dcfa0d1"),
    ("jax", "gp"): ("eb591013b997f1329c4e0bcf932770a7", "dbd0314f3de995b6b01d8932e24ab9b7"),
    ("jax", "joint"): ("dcf69704b04dd0a1296fa765cbf3ab4d", "430a7fb28913d28aed9caf5695497648"),
    ("jax", "plain"): ("409dcb18112be6a530a73881106cdd2b", "c2f8e456833949258504b52930e69c8f"),
    ("jax", "tied"): ("3903e2357ef0873247da59c0c9b36a43", "d310f770f9c0d4c23b56a84a7be885e2"),
}


@pytest.mark.parametrize("backend", ["reference", "torch", "jax"])
@pytest.mark.parametrize("name", sorted(UNCHANGED))
def test_a_hash_taken_before_the_walk_stands(backend: str, name: str) -> None:
    """Byte for byte: no artefact cached against one of these is orphaned."""
    attrs = provenance_attrs(UNCHANGED[name](backend_of(backend)))
    assert (attrs["ampere_problem_hash"], attrs["ampere_model_hash"]) == BEFORE[backend, name]
    assert "ampere_foreign_callables" not in attrs


# -- models that hold one themselves: what W8.0 recorded, by W8.0's own recipe --------------
#
# Not by a stored hash, as above. A function's record has the hash of its Python source in
# it, and for a bare ctypes handle that is the source of a class in Python's own ctypes
# module, which 3.12 and 3.13 write differently.


def as_w8_0_did(owner: object) -> dict[str, dict[str, Any]]:
    """``ampere.core.foreign.foreign_callables`` as it stood at a9f39f1, before the walk."""
    found: dict[str, dict[str, Any]] = {}
    for name, value in sorted(getattr(owner, "__dict__", {}).items()):
        if isinstance(value, ForeignFunction):
            found[name] = value.describe()
        elif isinstance(value, (list, tuple, Mapping)):
            items = value.items() if isinstance(value, Mapping) else enumerate(value)
            for key, item in items:
                if isinstance(item, ForeignFunction):
                    found[f"{name}.{key}"] = item.describe()
    return found


def twice(grid: Any, norm: float) -> Any:
    return 2.0 * norm * grid


def thrice(grid: Any, norm: float) -> Any:
    return 3.0 * norm * grid


SHARED = ForeignFunction(twice, ["norm"])
OTHER = ForeignFunction(thrice, ["norm"])


class Colour(enum.Enum):
    RED = 1


class Tag(enum.StrEnum):
    BLUE = "blue"


class Loud(enum.Enum):
    RED = 1

    def __str__(self) -> str:
        return "red!"


class Species:
    def __str__(self) -> str:
        return "CO"


class Table(Mapping[str, Any]):
    """A mapping of the user's own, which W8.0 read like any other."""

    def __init__(self, **items: Any) -> None:
        self._items = items

    def __getitem__(self, key: str) -> Any:
        return self._items[key]

    def __iter__(self) -> Iterator[str]:
        return iter(self._items)

    def __len__(self) -> int:
        return len(self._items)


#: Models' own attributes, as W8.0 recorded them.
DIRECT: dict[str, dict[str, Any]] = {
    "attribute": {"line": SHARED},
    "private attribute": {"_line": SHARED},
    "two of them": {"line": SHARED, "other": OTHER},
    "one of them twice": {"line": SHARED, "again": SHARED, "_cache": {"line": SHARED}},
    "list and tuple": {"lines": [None, SHARED], "others": (OTHER,)},
    "mapping": {"lines": {"red": SHARED, 2: OTHER, ("a", 1.5): SHARED}},
    "mapping by enumeration": {"lines": {Colour.RED: SHARED, Tag.BLUE: OTHER}},
    "mapping by numpy number": {"lines": {np.int64(3): SHARED}},
    "mapping by unit": {"lines": {u.um: SHARED, u.mm: OTHER, (u.um, 1): OTHER}},
    "mapping by class": {"lines": {int: SHARED, Species: OTHER}},
    "mapping by frozen set or range": {"lines": {frozenset({1}): SHARED, range(3): OTHER}},
    "mapping by an object with its own text": {"lines": {Species(): SHARED, Loud.RED: OTHER}},
    "mapping of the user's own class": {"lines": Table(red=SHARED, blue=OTHER)},
    "list and mapping of one's own class": {
        "a": type("Lines", (list,), {})([SHARED]),
        "b": type("Lines", (dict,), {})(x=OTHER),
    },
    "standard library's mappings": {
        "a": collections.OrderedDict(x=SHARED),
        "b": collections.UserDict(x=SHARED),
        "c": collections.ChainMap({"x": SHARED}, {"y": OTHER}),
        "d": types.MappingProxyType({"x": SHARED}),
    },
}


@pytest.mark.parametrize("backend", ["reference", "torch", "jax"])
@pytest.mark.parametrize("how", sorted(DIRECT))
def test_a_model_that_holds_one_itself_hashes_as_before_the_walk(
    backend: str, how: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = backend_of(backend)

    class Holder(module.BlackBody):
        def __init__(self) -> None:
            super().__init__(GRID, temperature=st.uniform(50, 50), scale=st.uniform(0, 5))
            for name, value in DIRECT[how].items():
                object.__setattr__(self, name, value)

        def line_at(self, grid: Any) -> Any:
            """Names, as a module global, the function that an attribute holds already."""
            return SHARED(grid, {"norm": 1.0})

    model = Holder()
    likelihood = Likelihood(GaussianFamily(), piece(module, "IndependentNoise")())
    problem = FittingProblem(model, [Dataset(observed(), likelihood=likelihood)], seed=1)
    now = provenance_attrs(problem)
    expected = as_w8_0_did(problem.models["model"])
    assert expected
    assert json.loads(now["ampere_foreign_callables"]) == {"model": expected}
    monkeypatch.setattr(provenance, "foreign_callables", as_w8_0_did)
    before = provenance_attrs(problem)
    for name in ("ampere_problem_hash", "ampere_model_hash"):
        assert now[name] == before[name]


def test_a_mapping_a_model_holds_tells_its_keys_apart() -> None:
    """Two keys that read the same: W8.0 kept the later one, and that is still its record."""
    found = []
    for first, second in ((SHARED, OTHER), (OTHER, SHARED)):
        model = body(backend_of("reference"))
        model.lines = {"1": first, 1: second}
        described = core.foreign.foreign_callables(model)
        assert described["lines.1"] == second.describe()
        assert len(described) == 2
        found.append(described)
    assert found[0] != found[1]


def test_a_key_that_prints_its_address_does_not_move_the_hash() -> None:
    """W8.0's text for one was a new one in every process: there was no hash to keep."""
    hashes = set()
    for _ in range(2):
        model = body(backend_of("reference"))
        model.lines = {object(): SHARED}
        attrs = provenance_attrs(FittingProblem(model, [Dataset(observed())], seed=1))
        hashes.add(attrs["ampere_problem_hash"])
    assert len(hashes) == 1


def test_a_foreign_model_hashes_as_before_the_walk(monkeypatch: pytest.MonkeyPatch) -> None:
    model = core.ForeignModel(
        twice, output=GRID, parameters=[Parameter("norm", st.uniform(0, 5))], version="1"
    )
    problem = FittingProblem(model, [Dataset(observed())], seed=1)
    now = provenance_attrs(problem)
    assert list(json.loads(now["ampere_foreign_callables"])["model"]) == ["foreign"]
    monkeypatch.setattr(provenance, "foreign_callables", as_w8_0_did)
    assert provenance_attrs(problem)["ampere_problem_hash"] == now["ampere_problem_hash"]


# -- a run is not lost to the record of it --------------------------------------------------


def test_a_run_whose_step_keeps_an_open_file_is_returned(tmp_path: Any) -> None:
    """The record is taken after the sampling, so an exception there would cost the run."""
    reference = backend_of("reference")
    np.savez(tmp_path / "table.npz", opacity=np.arange(3.0))
    with np.load(tmp_path / "table.npz") as table:
        step = reference.CalibrationScale(1.0, label="gain")
        step.table = table
        problem = FittingProblem(body(reference), [Dataset(observed(), Instrument([step]))], seed=1)
        run = EmceeEngine(problem, walkers=8).run(5, initial="prior")
    assert "posterior" in run.children
