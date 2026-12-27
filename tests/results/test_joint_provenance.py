"""A joint noise group in a run's provenance (W8.27).

A group belongs to the collection and to no dataset, so nothing that walks the
datasets sees its kernel or solver.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import scipy.stats as st
import xarray as xr
from test_foreign_provenance import GRID, UNCHANGED, backend_of, body, observed, piece

from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Likelihood,
    RotationCoupling,
)
from ampere.inference import EmceeEngine
from ampere.results import (
    Evidence,
    ResultsWarning,
    artefact_key,
    attach_evidence,
    bridge_evidence,
    evidence_table,
    provenance_attrs,
    savage_dickey,
)
from ampere.results.provenance import hash_of

BACKENDS = ["reference", "torch", "jax"]


def joint(
    module: Any,
    *,
    scale: float | None = None,
    kernel: str = "Matern32",
    solver: str = "DenseGP",
    settings: dict[str, Any] | None = None,
    order: tuple[str, str] = ("a", "b"),
) -> FittingProblem:
    noise = piece(module, "JointGaussianProcessNoise")(
        piece(module, kernel)(1.0, st.uniform(0.5, 4.0)),
        piece(module, solver)(**(settings or {})),
        datasets=order,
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
    model = (
        body(module)
        if scale is None
        else module.BlackBody(GRID, temperature=st.uniform(50, 50), scale=scale)
    )
    return FittingProblem(model, DatasetCollection(members, joint={"group": noise}), seed=1)


# -- the record ------------------------------------------------------------------


HSGP: dict[str, Any] = {"solver": "HilbertSpaceGP", "settings": {"basis_size": 8}}


def fitted(problem: FittingProblem, draws: int = 200) -> Any:
    """A short emcee run."""
    return EmceeEngine(problem, walkers=8).run(draws, burn_in=50, progress=False)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize(
    ("solver", "settings", "exact"),
    [
        ("DenseGP", {"jitter": 0.5}, True),
        ("QuasisepGP", {}, True),
        ("HilbertSpaceGP", {"basis_size": 8}, False),
    ],
)
def test_a_joint_run_records_its_group_and_reads_it_back(
    backend: str, solver: str, settings: dict[str, Any], exact: bool, tmp_path: Path
) -> None:
    problem = joint(backend_of(backend), solver=solver, settings=settings)
    path = tmp_path / "run.nc"
    fitted(problem).to_netcdf(path)
    stored = xr.open_datatree(path)
    try:
        record = json.loads(stored.attrs["ampere_joint_noise"])
    finally:
        stored.close()
    assert list(record) == ["group"]
    group = record["group"]
    assert group["members"] == ["a", "b"]
    assert group["noise"] == "JointGaussianProcessNoise"
    assert group["coupling"] == "RotationCoupling"
    assert group["kernel"]["family"] == "matern32"
    assert group["solver"]["class"] == solver
    assert group["solver"]["name"] == problem.datasets.joint["group"].solver.NAME
    assert group["solver"]["exact"] is exact
    for name, value in settings.items():
        assert np.asarray(group["solver"]["config"][name]).ravel().tolist() == [value]
    assert group["solver_config"] == dict(
        problem.datasets.joint["group"].solver.provenance_config()
    )


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("name", sorted(set(UNCHANGED) - {"joint"}))
def test_a_run_with_no_group_has_no_record(backend: str, name: str) -> None:
    assert "ampere_joint_noise" not in provenance_attrs(UNCHANGED[name](backend_of(backend)))


# -- the marks of a comparison ----------------------------------------------------


def nearby(run: Any) -> float:
    """A value of the scale the run visits often, so that a density there is measurable."""
    return float(np.median(np.asarray(run.posterior["model.scale"])))


def test_an_approximate_group_is_marked_and_warned_about() -> None:
    module = backend_of("reference")
    problem = joint(module, **HSGP)
    run = fitted(problem, 2000)
    named = r"approximate GP solver \(HilbertSpaceGP\)"
    with pytest.warns(ResultsWarning, match=named):
        bridged = bridge_evidence(run, problem)
    assert list(bridged.approximate_solvers) == ["group"]
    # An evidence written into the run is traced to the group's solver too.
    traced = Evidence.from_run(attach_evidence(run.copy(), bridged))
    assert list(traced.approximate_solvers) == ["group"]
    with pytest.warns(ResultsWarning, match=named):
        ratio = savage_dickey(run, problem, joint(module, scale=nearby(run), **HSGP))
    assert list(ratio.approximate_solvers) == ["group"]
    exact = fitted(joint(module), 2000)
    with pytest.warns(ResultsWarning, match=r"'flexible' \(HilbertSpaceGP\)"):
        table = evidence_table(
            {"flexible": bridged, "exact": bridge_evidence(exact, joint(module))}
        )
    assert "HilbertSpaceGP" in table.notes["flexible"]
    assert "exact" not in table.notes
    assert "approximate GP solver (HilbertSpaceGP)" in str(table).splitlines()[-1]


def test_an_exact_group_is_not_marked() -> None:
    module = backend_of("reference")
    problem = joint(module)
    run = fitted(problem, 2000)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        bridged = bridge_evidence(run, problem)
        ratio = savage_dickey(run, problem, joint(module, scale=nearby(run)))
        table = evidence_table({"only": bridged})
    assert not [w for w in caught if "approximate GP solver" in str(w.message)]
    assert not bridged.approximate_solvers
    assert not ratio.approximate_solvers
    assert not table.notes
    assert "approximate" not in str(table)


# -- attributes and hashes as they stand before the change -----------------------


def recorded(problem: FittingProblem) -> str:
    """One digest of every attribute a run carries, the installed versions apart."""
    attrs = provenance_attrs(problem)
    skipped = ("ampere_library_versions", "ampere_joint_noise")
    return hash_of({key: value for key, value in attrs.items() if key not in skipped})


#: :func:`recorded`, computed on the package before W8.27.
BEFORE: dict[tuple[str, str], str] = {
    ("reference", "gp"): "8cdd28711439c009730dd844cad4d570",
    ("reference", "held by the model"): "c939d008620a58baa8b3647fa08cd2e8",
    ("reference", "joint"): "74b7998151e1e54466eb65db44a47545",
    ("reference", "plain"): "0e04aae349a053add25639bf456690a1",
    ("reference", "tied"): "1d65fa819ba81a2772bcea40c2aac68e",
    ("torch", "gp"): "f130eab2003d6d3e8203442be5630169",
    ("torch", "held by the model"): "749896bb064513002fab6b55c59a7541",
    ("torch", "joint"): "deec400de85da1136cfb559fb409be85",
    ("torch", "plain"): "38d0cb43d4993adff65e4654bb95291e",
    ("torch", "tied"): "9d0fb3188e1535505a8337ee415803d8",
    ("jax", "gp"): "39b05a65e228d7e9434ecf2e4e0a8da5",
    ("jax", "held by the model"): "4a60396ef6d14c34fee990ce5b44b39b",
    ("jax", "joint"): "1801b721b3909cda3c3c6f058cfd7da4",
    ("jax", "plain"): "0a4890215c1017341b1736f5439d7e88",
    ("jax", "tied"): "b384c84393e7a75a7c4376e80fb2a6c1",
}


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("name", sorted(UNCHANGED))
def test_the_attributes_taken_before_stand(backend: str, name: str) -> None:
    """Every attribute, byte for byte; for the joint problem, every one but the new one."""
    assert recorded(UNCHANGED[name](backend_of(backend))) == BEFORE[backend, name]


# -- the item's first check: does a swap inside a group move any hash? -----------


SWAPS: dict[str, dict[str, Any]] = {
    "kernel": {"kernel": "Matern52"},
    "exact solver": {"solver": "QuasisepGP"},
    "approximate solver": {"solver": "HilbertSpaceGP", "settings": {"basis_size": 8}},
    "solver setting": {"settings": {"jitter": 0.5}},
    "channel order": {"order": ("b", "a")},
}


def identity(problem: FittingProblem) -> tuple[str, ...]:
    """Every hash a cache or a comparison goes by: problem, model, spec, data, artefact key."""
    attrs = provenance_attrs(problem)
    key = artefact_key(
        problem, layout="flat", method="npe", architecture="maf", budget=10, rounds=1
    )
    names = ("problem_hash", "model_hash", "spec_hash", "data_hash")
    return (*(attrs[f"ampere_{name}"] for name in names), key.digest())


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("swap", sorted(SWAPS))
def test_a_swap_inside_a_group_moves_no_hash(backend: str, swap: str) -> None:
    """Records today's behaviour: a stale-cache fault awaiting a ruling (W8.27).

    Two problems that may score the same theta differently share every hash and
    the artefact key. Should a later change make a group's contents hashed, this
    test is the one to turn round.
    """
    module = backend_of(backend)
    assert identity(joint(module, **SWAPS[swap])) == identity(joint(module))


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_swapped_problems_do_score_differently(backend: str) -> None:
    module = backend_of(backend)
    theta = {"model.temperature": 75.0, "model.scale": 2.0, "group.length_scale": 2.0}
    scores = {
        float(joint(module, **change).log_likelihood(theta))
        for change in ({}, SWAPS["kernel"], SWAPS["approximate solver"])
    }
    assert len(scores) == 3
