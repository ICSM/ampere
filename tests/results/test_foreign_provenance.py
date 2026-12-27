"""A foreign function in a run's provenance, wherever a piece holds it (W8.20)."""

from __future__ import annotations

import ctypes
import importlib
import importlib.util
from collections.abc import Callable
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
    GaussianFamily,
    Instrument,
    Likelihood,
    Parameter,
    RotationCoupling,
    Spectrum,
    StudentTFamily,
    Tie,
)
from ampere.results import provenance_attrs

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


def _held_by_the_model(module: Any) -> FittingProblem:
    """What W8.0 already recorded: a routine that is a model's own attribute."""
    model = piece(module, "ForeignModel")(
        ctypes.pythonapi.Py_IsInitialized,
        output=GRID,
        parameters=[Parameter("norm", st.uniform(0, 5))],
        version="1",
    )
    likelihood = Likelihood(GaussianFamily(), piece(module, "IndependentNoise")())
    return FittingProblem(model, [Dataset(observed(), likelihood=likelihood)], validate=False)


UNCHANGED: dict[str, Callable[[Any], FittingProblem]] = {
    "plain": _plain,
    "gp": _gp,
    "tied": _tied,
    "joint": _joint,
    "held by the model": _held_by_the_model,
}

#: ``(ampere_problem_hash, ampere_model_hash)``, computed on master at a9f39f1, before W8.20.
BEFORE: dict[tuple[str, str], tuple[str, str]] = {
    ("reference", "gp"): ("6a150aedf517b1ff504c0816d354152d", "b1c47aef4b0cda25e9ef0ef6849229c0"),
    ("reference", "held by the model"): (
        "607c2cca83d44f5b692c5e0fbe567952",
        "dbfffd46c43c688fff40eaf404c19851",
    ),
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
    ("torch", "held by the model"): (
        "b5ed7e50101f72ece4c68d037b313de9",
        "b68eafbe5483c76f81906b788b23aefa",
    ),
    ("torch", "joint"): ("246d71f7168502feb27ece81d5a9ff1e", "273d0bd89258f1299134d24f1142fde7"),
    ("torch", "plain"): ("efc3fcf74c04bd80fea9f69c6f96e209", "0d020f51d0a4984a8b43a4681e643a87"),
    ("torch", "tied"): ("553a750b1a2103ed19164019f6d88281", "8fc34897ee78f5736b003d2e7dcfa0d1"),
    ("jax", "gp"): ("eb591013b997f1329c4e0bcf932770a7", "dbd0314f3de995b6b01d8932e24ab9b7"),
    ("jax", "held by the model"): (
        "657e1efef3129f0d8362577738c0bf1c",
        "d51f0763059b1b61145853f32875fe18",
    ),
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
    assert ("ampere_foreign_callables" in attrs) is (name == "held by the model")
