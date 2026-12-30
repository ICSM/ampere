"""A joint noise group in a run's provenance (W8.27).

A group belongs to the collection and to no dataset, so nothing that walks the
datasets sees its kernel or solver.
"""

from __future__ import annotations

import dataclasses
import json
import warnings
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st
import xarray as xr
from test_foreign_provenance import GRID, UNCHANGED, backend_of, body, observed, piece

from ampere import core
from ampere.core import (
    Dataset,
    DatasetCollection,
    DenseGP,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    JointGaussianProcessNoise,
    Likelihood,
    Matern32,
    RotationCoupling,
    Spectrum,
)
from ampere.inference import EmceeEngine
from ampere.results import (
    Evidence,
    ResultsError,
    ResultsWarning,
    add_pointwise_log_likelihood,
    add_posterior_predictive,
    add_predictions,
    add_residuals,
    append_training_set,
    artefact_key,
    attach_evidence,
    bridge_evidence,
    evidence_table,
    gp_localisation,
    predictive_check,
    provenance_attrs,
    savage_dickey,
    write_training_set,
)
from ampere.results.provenance import canonical_json, hash_of, joint_noise_records

BACKENDS = ["reference", "torch", "jax"]


class Stretched(RotationCoupling):
    """Another coupling with the same parameters: every eigenvalue four times larger."""

    def eigen(self, resolved: Any, *, xp: Any = np) -> tuple[Any, Any]:
        values, vectors = super().eigen(resolved, xp=xp)
        return 4.0 * values, vectors


def channel_data(index: int) -> Spectrum:
    """The first channel is the shared fixture; a later one differs from it."""
    if index == 0:
        return observed()
    return Spectrum(
        GRID * u.um, GRID * (1.0 + 0.1 * index) * u.Jy, uncertainty=np.full(3, 0.125) * u.Jy
    )


def joint(
    module: Any,
    *,
    scale: float | None = None,
    kernel: str = "Matern32",
    combine: str | None = None,
    swapped_coupling: bool = False,
    labels: str = "ab",
    solver: str = "DenseGP",
    settings: dict[str, Any] | None = None,
    order: tuple[str, str] = ("a", "b"),
) -> FittingProblem:
    noise = piece(module, "JointGaussianProcessNoise")(
        piece(module, kernel)(1.0, st.uniform(0.5, 4.0)),
        piece(module, solver)(**(settings or {})),
        datasets=order,
        coupling=(Stretched if swapped_coupling else RotationCoupling)(0.5, -1.0, 0.0),
    )
    if combine is not None:
        noise = piece(module, "JointGaussianProcessNoise")(
            getattr(core, combine)(
                piece(module, "Matern32")(1.0, st.uniform(0.5, 4.0)),
                piece(module, "Matern32")(1.0, 2.0),
            ),
            piece(module, solver)(**(settings or {})),
            datasets=order,
            coupling=RotationCoupling(0.5, -1.0, 0.0),
        )
    members = [
        Dataset(
            channel_data(index),
            likelihood=Likelihood(GaussianFamily(), piece(module, "IndependentNoise")()),
            label=label,
        )
        for index, label in enumerate(labels)
    ]
    model = (
        body(module)
        if scale is None
        else module.BlackBody(GRID, temperature=st.uniform(50, 50), scale=scale)
    )
    return FittingProblem(model, DatasetCollection(members, joint={"group": noise}), seed=1)


# -- the record ------------------------------------------------------------------


HSGP: dict[str, Any] = {"solver": "HilbertSpaceGP", "settings": {"basis_size": 8}}


def fitted(problem: FittingProblem, draws: int = 200, walkers: int = 8) -> Any:
    """A short emcee run."""
    return EmceeEngine(problem, walkers=walkers).run(draws, burn_in=50, progress=False)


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
    attrs = dict(provenance_attrs(problem))
    # W8.37 records a group's solver under the group's own label, in the one
    # attribute nothing hashes. Taken out, the rest stands as it did before.
    configs = json.loads(attrs["ampere_solver_config"])
    for group in problem.datasets.joint:
        configs.pop(group, None)
    attrs["ampere_solver_config"] = canonical_json(configs)
    skipped = ("ampere_library_versions", "ampere_joint_noise")
    return hash_of({key: value for key, value in attrs.items() if key not in skipped})


#: :func:`recorded`, computed on the package before W8.27.
BEFORE: dict[tuple[str, str], str] = {
    ("reference", "gp"): "8cdd28711439c009730dd844cad4d570",
    ("reference", "joint"): "74b7998151e1e54466eb65db44a47545",
    ("reference", "plain"): "0e04aae349a053add25639bf456690a1",
    ("reference", "tied"): "1d65fa819ba81a2772bcea40c2aac68e",
    ("torch", "gp"): "f130eab2003d6d3e8203442be5630169",
    ("torch", "joint"): "deec400de85da1136cfb559fb409be85",
    ("torch", "plain"): "38d0cb43d4993adff65e4654bb95291e",
    ("torch", "tied"): "9d0fb3188e1535505a8337ee415803d8",
    ("jax", "gp"): "39b05a65e228d7e9434ecf2e4e0a8da5",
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


#: Each pair is two problems that differ only inside the joint group.
SWAPS: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {
    "kernel": ({}, {"kernel": "Matern52"}),
    "exact solver": ({}, {"solver": "QuasisepGP"}),
    "approximate solver": ({}, {"solver": "HilbertSpaceGP", "settings": {"basis_size": 8}}),
    "solver setting": ({}, {"settings": {"jitter": 0.5}}),
    "channel order": ({}, {"order": ("b", "a")}),
    "membership": ({"labels": "abc"}, {"labels": "abc", "order": ("b", "c")}),
    "coupling class": ({}, {"swapped_coupling": True}),
    "sum or product": ({"combine": "Sum"}, {"combine": "Product"}),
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

    Two problems that score the same theta differently (but for the exact solver
    swap, where they agree) share every hash and the artefact key. Should a later
    change make a group's contents hashed, this test is the one to turn round.
    """
    module = backend_of(backend)
    first, second = (joint(module, **change) for change in SWAPS[swap])
    assert identity(first) == identity(second)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("swap", sorted(set(SWAPS) - {"exact solver"}))
def test_the_swapped_problems_do_score_differently(backend: str, swap: str) -> None:
    module = backend_of(backend)
    scores = []
    for change in SWAPS[swap]:
        problem = joint(module, **change)
        theta = {"model.temperature": 75.0, "model.scale": 2.0}
        theta |= {n: 2.0 for n in problem.parameters.free_names if n.startswith("group.")}
        scores.append(float(problem.log_likelihood(theta)))
    assert abs(scores[0] - scores[1]) > 1e-3


# -- a problem that is not the run's, though its hashes are -----------------------


@pytest.fixture(scope="module")
def exact_and_other() -> tuple[Any, FittingProblem, FittingProblem]:
    """A run over an exact Matern32 group, its problem, and one with an approximate solver."""
    module = backend_of("reference")
    problem = joint(module)
    return fitted(problem, 600), problem, joint(module, **HSGP)


DERIVED: dict[str, Any] = {
    "add_posterior_predictive": add_posterior_predictive,
    "add_residuals": add_residuals,
    "add_predictions": add_predictions,
    "add_pointwise_log_likelihood": add_pointwise_log_likelihood,
    "gp_localisation": gp_localisation,
    "predictive_check": predictive_check,
    "bridge_evidence": bridge_evidence,
}


@pytest.mark.parametrize("name", sorted(DERIVED))
def test_a_problem_with_another_group_is_refused(name: str, exact_and_other: Any) -> None:
    run, problem, other = exact_and_other
    assert identity(other) == identity(problem)
    with pytest.raises(ResultsError, match=r"joint noise group 'group' differs in solver"):
        DERIVED[name](run.copy(), other)


def test_savage_dickey_refuses_a_wider_problem_with_another_group(exact_and_other: Any) -> None:
    _, _, other = exact_and_other
    run = exact_and_other[0]
    with pytest.raises(ResultsError, match=r"joint noise group 'group' differs in solver"):
        savage_dickey(run, other, joint(backend_of("reference"), scale=2.0))


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_refusal_names_what_differs_and_passes_the_runs_own(backend: str) -> None:
    module = backend_of(backend)
    run = fitted(joint(module))
    add_predictions(run.copy(), joint(module))
    with pytest.raises(ResultsError, match=r"'group' differs in kernel \(recorded"):
        add_predictions(run.copy(), joint(module, kernel="Matern52"))
    with pytest.raises(ResultsError, match=r"'group' differs in members"):
        add_predictions(run.copy(), joint(module, order=("b", "a")))


# -- a run written before the record ----------------------------------------------


def unrecorded(run: Any) -> Any:
    old = run.copy()
    old.attrs = {k: v for k, v in run.attrs.items() if k != "ampere_joint_noise"}
    return old


NOT_RECORDED = r"ampere: the solver of joint noise group\(s\) .*'.*group' was not recorded"


def test_a_run_written_before_the_record_is_warned_about(exact_and_other: Any) -> None:
    _, problem, _ = exact_and_other
    module = backend_of("reference")
    long = fitted(problem, 2000)
    with pytest.warns(ResultsWarning, match=NOT_RECORDED):
        bridged = bridge_evidence(unrecorded(long), problem)
    with pytest.warns(ResultsWarning, match=NOT_RECORDED):
        savage_dickey(unrecorded(long), problem, joint(module, scale=nearby(long)))
    attached = attach_evidence(unrecorded(long), bridged)
    with pytest.warns(ResultsWarning, match=NOT_RECORDED):
        evidence_table({"old": attached})
    alone = Dataset(observed(), likelihood=Likelihood(GaussianFamily()))
    single = FittingProblem(body(module), [alone], seed=1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        evidence_table({"new": attach_evidence(long.copy(), bridged)})
        bridge_evidence(fitted(single, 2000), single)
    assert not [w for w in caught if "was not recorded" in str(w.message)]


# -- a user's own pieces ----------------------------------------------------------


class Loose(JointGaussianProcessNoise):
    """A user's own joint model that keeps something else under kernel and solver."""

    @property
    def kernel(self) -> Any:
        return np.exp

    @property
    def solver(self) -> Any:
        return "mine"


def test_a_users_own_objects_are_named_and_marked_undescribed() -> None:
    noise = Loose(
        Matern32(1.0, st.uniform(0.5, 4.0)),
        DenseGP(),
        datasets=("a", "b"),
        coupling=RotationCoupling(0.5, -1.0, -1.0),
    )
    record = joint_noise_records(SimpleNamespace(datasets=SimpleNamespace(joint={"g": noise})))
    assert record["g"]["kernel"] == {"class": "ufunc", "described": False}
    assert record["g"]["solver"] == {"name": "str", "class": "str", "described": False}
    assert "solver_config" not in record["g"]


@dataclasses.dataclass(frozen=True)
class Hooked(DenseGP):
    hook: Any = None


@pytest.mark.parametrize("where", ["dataset", "group"])
def test_a_solver_setting_with_no_json_form_is_refused_wherever_it_is(where: str) -> None:
    noise: Any
    if where == "group":
        noise = JointGaussianProcessNoise(
            Matern32(1.0, st.uniform(0.5, 4.0)),
            Hooked(hook=len),
            datasets=("a", "b"),
            coupling=RotationCoupling(0.5, -1.0, -1.0),
        )
        members = [
            Dataset(observed(), likelihood=Likelihood(GaussianFamily()), label=label)
            for label in "ab"
        ]
        datasets: Any = DatasetCollection(members, joint={"group": noise})
    else:
        noise = GaussianProcessNoise(Matern32(1.0, st.uniform(0.5, 4.0)), Hooked(hook=len))
        datasets = [Dataset(observed(), likelihood=Likelihood(GaussianFamily(), noise))]
    with pytest.raises(ResultsError, match="cannot record an object of type"):
        provenance_attrs(FittingProblem(body(backend_of("reference")), datasets, seed=1))


# -- training sets ----------------------------------------------------------------


def draws(problem: FittingProblem) -> list[Any]:
    return [problem.simulate(rng=np.random.default_rng(seed)) for seed in (1, 2)]


def test_an_append_with_another_group_is_refused(tmp_path: Path) -> None:
    module = backend_of("reference")
    problem = joint(module)
    path = tmp_path / "bank.nc"
    write_training_set(path, draws(problem), problem)
    append_training_set(path, draws(problem), problem)
    other = joint(module, kernel="Matern52")
    with pytest.raises(ResultsError, match=r"'group' differs in kernel"):
        append_training_set(path, draws(other), other)
    old = xr.load_datatree(path)
    del old.attrs["ampere_joint_noise"]
    old.to_netcdf(tmp_path / "old.nc", engine="h5netcdf")
    with pytest.warns(ResultsWarning, match=r"does not record its joint noise group"):
        append_training_set(tmp_path / "old.nc", draws(problem), problem)


# -- two groups beside a dataset with a process of its own -------------------------


def two_groups(module: Any) -> FittingProblem:
    def group(datasets: tuple[str, str], solver: Any, angle: float) -> Any:
        return piece(module, "JointGaussianProcessNoise")(
            piece(module, "Matern32")(1.0, st.uniform(0.5, 4.0)),
            solver,
            datasets=datasets,
            coupling=RotationCoupling(angle, -1.0, -1.0),
        )

    hilbert = piece(module, "HilbertSpaceGP")
    own = piece(module, "GaussianProcessNoise")(
        piece(module, "Matern32")(st.uniform(0.0, 1.0), st.uniform(0.5, 4.0)),
        hilbert(basis_size=4),
    )
    independent = piece(module, "IndependentNoise")
    members = [
        Dataset(
            channel_data(index),
            likelihood=Likelihood(GaussianFamily(), own if label == "c" else independent()),
            label=label,
        )
        for index, label in enumerate("abcde")
    ]
    groups = {
        "first": group(("a", "b"), piece(module, "DenseGP")(), 0.5),
        "second": group(("d", "e")[::-1], hilbert(basis_size=8), 0.25),
    }
    return FittingProblem(body(module), DatasetCollection(members, joint=groups), seed=1)


@pytest.mark.parametrize("backend", BACKENDS)
def test_two_groups_and_a_datasets_own_process(backend: str) -> None:
    problem = two_groups(backend_of(backend))
    run = fitted(problem, 800, walkers=16)
    record = json.loads(run.attrs["ampere_joint_noise"])
    assert list(record) == ["first", "second"]
    assert record["first"]["members"] == ["a", "b"]
    assert record["second"]["members"] == ["e", "d"]
    for label, angle in (("first", 0.5), ("second", 0.25)):
        noise = problem.datasets.joint[label]
        assert record[label]["parameters"] == json.loads(canonical_json(noise.parameters.to_spec()))
        assert str(angle) in canonical_json(record[label]["parameters"])
    assert record["second"]["solver"]["exact"] is False
    if backend == "reference":
        with pytest.warns(ResultsWarning, match="approximate GP solver"):
            bridged = bridge_evidence(run, problem)
        assert sorted(bridged.approximate_solvers) == ["c", "second"]
