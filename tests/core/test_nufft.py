"""``ampere.core._nufft``: which assembly is taken, and what guards the library (W8.37).

The accuracy of the transform inside the solver is ``tests/backends/
test_fourier_assembly.py``'s. Here: the two calls against the sums they stand for,
the rule and its three failures, and the two hazards that would end or hang a
process — a coordinate that is not finite, and a forked worker.
"""

from __future__ import annotations

import subprocess
import sys
import textwrap
import warnings
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

import ampere
from ampere.backends.reference import PowerLaw
from ampere.core import (
    Dataset,
    DatasetCollection,
    EquispacedFourierGP,
    FittingProblem,
    GaussianProcessNoise,
    JointGaussianProcessNoise,
    Likelihood,
    Matern32,
    RotationCoupling,
    Spectrum,
    _nufft,
    family_named,
)
from ampere.core.exceptions import LikelihoodError
from ampere.core.settings import AmpereAssemblyFallbackWarning
from ampere.results.provenance import model_hash, provenance_attrs, solver_configs, spec_hashes

#: The tree this process imported ampere from, for the process that must import it too.
TREE = Path(ampere.__file__).resolve().parents[1]
POSIX = pytest.mark.skipif(sys.platform == "win32", reason="there is no fork on Windows")


@pytest.fixture
def without_finufft(monkeypatch: pytest.MonkeyPatch) -> Iterator[None]:
    """An interpreter in which ``import finufft`` fails, as if it were not installed."""

    class Blocker:
        def find_spec(self, name: str, path: Any = None, target: Any = None) -> None:
            if name.partition(".")[0] == "finufft":
                raise ModuleNotFoundError(f"No module named {name!r}", name=name)

    for name in [name for name in sys.modules if name.partition(".")[0] == "finufft"]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.setattr(sys, "meta_path", [Blocker(), *sys.meta_path])
    yield


def _call(size: int = 40, axes: int = 1) -> tuple[Any, ...]:
    rng = np.random.default_rng(size)
    kernel = Matern32(0.4, 1.5)
    points = rng.uniform(0.0, 5.0, (size, axes))
    return kernel, points, rng.normal(size=size), np.full(size, 0.05), kernel.resolve(None)


# ---------------------------------------------------------------------------
# The calls
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("shape", [(9,), (5, 7), (3, 5, 3)], ids=str)
@pytest.mark.parametrize("sign", [1, -1])
def test_the_two_types_are_the_sums_they_stand_for(shape: tuple[int, ...], sign: int) -> None:
    """Centred odd orders in C order, one and several transforms at a time."""
    rng = np.random.default_rng(3)
    axes = len(shape)
    points = rng.uniform(-4.0, 9.0, (30, axes))
    centre, spacing = rng.normal(size=axes), rng.uniform(0.2, 0.5, axes)
    scaled = _nufft.transform_coordinates(points, centre, spacing)
    assert scaled.shape == (axes, 30)
    grids = np.meshgrid(*[np.arange(-(n // 2), n // 2 + 1) for n in shape], indexing="ij")
    orders = np.stack([grid.ravel() for grid in grids], axis=-1)
    waves = np.exp(1j * sign * (orders * spacing) @ (points - centre).T)
    strengths = rng.normal(size=(2, 30))
    modes = _nufft.type1(scaled, strengths, shape, sign=sign)
    assert modes.reshape(2, -1) == pytest.approx(strengths @ waves.T, abs=1e-10)
    assert _nufft.type1(scaled, strengths[0], shape, sign=sign) == pytest.approx(modes[0])
    values = _nufft.type2(scaled, modes, sign=sign)
    assert values == pytest.approx(modes.reshape(2, -1) @ waves, abs=1e-9)


def test_many_columns_are_evaluated_a_few_at_a_time(monkeypatch: pytest.MonkeyPatch) -> None:
    rng = np.random.default_rng(4)
    scaled = rng.uniform(-1.0, 1.0, (1, 20))
    modes = rng.normal(size=(7, 5)) + 0j
    whole = _nufft.real_type2(scaled, modes)
    monkeypatch.setattr(_nufft, "_OUTPUT_BUDGET", 16 * 20 * 3)
    assert _nufft.real_type2(scaled, modes) == pytest.approx(whole, abs=1e-12)


# ---------------------------------------------------------------------------
# The rule
# ---------------------------------------------------------------------------


def test_the_threshold_and_the_tolerance_are_the_ruled_ones() -> None:
    """The tolerance is not a setting: in no hash, so it may not wander."""
    assert _nufft.ASSEMBLY_THRESHOLD == 10_000
    assert _nufft.TRANSFORM_TOLERANCE == 1e-12


@pytest.mark.parametrize("assembly", ["fft", "", None, 1])
def test_an_unknown_assembly_is_refused(assembly: Any) -> None:
    with pytest.raises(LikelihoodError, match=r"'auto'.*'direct' and 'nufft'"):
        EquispacedFourierGP(assembly=assembly)


def test_the_assembly_is_by_keyword_and_survives_replace() -> None:
    import dataclasses

    with pytest.raises(TypeError):
        EquispacedFourierGP(33, 2.0, 0.0, "direct")  # type: ignore[misc]
    solver = EquispacedFourierGP(33, assembly="nufft")
    assert dataclasses.replace(solver, basis_size=17).assembly == "nufft"
    assert "assembly" not in {field.name for field in dataclasses.fields(solver)}


def test_without_the_library_a_small_problem_says_nothing(without_finufft: None) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = EquispacedFourierGP(basis_size=33).log_marginal_likelihood(*_call())
    assert got == EquispacedFourierGP(basis_size=33, assembly="direct").log_marginal_likelihood(
        *_call()
    )


def test_without_the_library_a_large_one_warns_by_name_and_is_right(
    without_finufft: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(_nufft, "ASSEMBLY_THRESHOLD", 40)
    call = _call()
    with pytest.warns(AmpereAssemblyFallbackWarning, match=r"^ampere: .*pip install 'finufft"):
        got = EquispacedFourierGP(basis_size=33).log_marginal_likelihood(*call)
    direct = EquispacedFourierGP(basis_size=33, assembly="direct")
    with warnings.catch_warnings():  # asked for by name, it is not a fallback
        warnings.simplefilter("error")
        assert got == direct.log_marginal_likelihood(*call)
    config = EquispacedFourierGP(basis_size=33).provenance_at(40)
    assert config["assembly_used"] == "direct"
    assert config["transform_version"] is None


def test_without_the_library_a_very_large_one_is_refused_before_it_allocates(
    without_finufft: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    call = _call()
    monkeypatch.setattr(_nufft, "ASSEMBLY_THRESHOLD", 40)
    monkeypatch.setattr(_nufft, "DIRECT_TABLE_LIMIT", 16 * 40 * 33 - 1)
    with pytest.raises(LikelihoodError, match=r"GB of cosine.*pip install.*assembly='direct'"):
        EquispacedFourierGP(basis_size=33).log_marginal_likelihood(*call)
    monkeypatch.setattr(_nufft, "DIRECT_TABLE_LIMIT", 16 * 40 * 33)
    with pytest.warns(AmpereAssemblyFallbackWarning):
        EquispacedFourierGP(basis_size=33).log_marginal_likelihood(*call)


def test_without_the_library_asking_for_it_is_an_error(without_finufft: None) -> None:
    with pytest.raises(LikelihoodError, match=r"assembly='nufft'\) needs finufft"):
        EquispacedFourierGP(basis_size=33, assembly="nufft").log_marginal_likelihood(*_call())


def test_an_accelerator_without_the_library_warns_and_does_not_refuse() -> None:
    """Dense matrix products suit it, and there is no wheel to send anybody to."""
    absent = _nufft.TransformLibrary("some-library", None, "build some-library", refuse=False)
    with pytest.warns(AmpereAssemblyFallbackWarning, match="build some-library"):
        path = _nufft.choose_assembly("auto", 10**9, (65,), lambda: absent, owner="Solver")
    assert path == "direct"


# ---------------------------------------------------------------------------
# Provenance, and the hashes it stays out of
# ---------------------------------------------------------------------------


def _problem(assembly: str, size: int, masked: int = 0, **threads: Any) -> FittingProblem:
    grid = np.linspace(1.0, 9.0, size)
    data = Spectrum(
        grid * u.um,
        grid**-1.0 * u.Jy,
        uncertainty=np.full(size, 0.1) * u.Jy,
        mask=np.arange(size) < masked,
    )
    solver = EquispacedFourierGP(basis_size=33, assembly=assembly, **threads)
    noise = GaussianProcessNoise(Matern32(st.halfnorm(0.0, 0.5), 1.5), solver)
    return FittingProblem(
        PowerLaw(grid * u.um, norm=st.lognorm(0.4, scale=2.0), index=st.norm(-1.2, 0.3)),
        [Dataset(data, label="sed", likelihood=Likelihood(family_named("gaussian")(), noise))],
        seed=20261228,
    )


def _joint_problem(*sigmas: float) -> FittingProblem:
    """Two channels of 40 samples under one joint process."""
    grid = np.linspace(1.0, 9.0, 40)
    labels = ("a", "b")
    noise = JointGaussianProcessNoise(
        Matern32(0.5, 1.5),
        EquispacedFourierGP(basis_size=9),
        datasets=labels,
        coupling=RotationCoupling(0.7, -1.0, -2.0),
    )
    members = {
        label: Dataset(
            Spectrum(grid * u.um, grid**-1.0 * u.Jy, uncertainty=np.full(40, sigma) * u.Jy),
            label=label,
            likelihood=Likelihood(family_named("gaussian")()),
        )
        for label, sigma in zip(labels, sigmas, strict=True)
    }
    return FittingProblem(
        PowerLaw(grid * u.um, norm=st.lognorm(0.4, scale=2.0), index=st.norm(-1.2, 0.3)),
        DatasetCollection(members, joint={"pair": noise}),
    )


def test_the_path_is_recorded_and_in_no_hash() -> None:
    configs, hashes, theta = {}, set(), None
    for assembly in ("auto", "direct", "nufft"):
        problem = _problem(assembly, 60)
        attrs = provenance_attrs(problem)
        hashes.add((repr(spec_hashes(problem)), model_hash(problem), attrs["ampere_spec_hash"]))
        assert "nufft" not in attrs["ampere_likelihoods"]
        assert "assembly" not in attrs["ampere_likelihoods"]
        configs[assembly] = solver_configs(problem)["sed"]
        theta = problem.prior_transform(np.array([0.4, 0.5, 0.6])) if theta is None else theta
        assert problem.log_likelihood(theta) == pytest.approx(
            _problem("direct", 60).log_likelihood(theta), abs=1e-8
        )
    assert len(hashes) == 1
    assert configs["auto"]["assembly_used"] == configs["direct"]["assembly_used"] == "direct"
    assert configs["nufft"]["assembly_used"] == "nufft"
    assert configs["nufft"]["transform_library"] == "finufft"
    assert configs["nufft"]["transform_version"].startswith("2.")
    assert configs["nufft"]["transform_tolerance"] == 1e-12
    assert "transform_library" not in configs["direct"]


def test_the_threads_are_recorded_and_in_no_hash(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("AMPERE_NUFFT_THREADS", raising=False)
    hashes, recorded = set(), []
    for threads in ({}, {"nufft_threads": 1}, {"nufft_threads": 4}, {"nufft_threads": None}):
        problem = _problem("nufft", 60, **threads)
        attrs = provenance_attrs(problem)
        hashes.add((repr(spec_hashes(problem)), model_hash(problem), attrs["ampere_spec_hash"]))
        assert "threads" not in attrs["ampere_likelihoods"]
        recorded.append(solver_configs(problem)["sed"]["nufft_threads"])
    assert len(hashes) == 1
    assert recorded == [1, 1, 4, None]
    assert "nufft_threads" not in solver_configs(_problem("direct", 60))["sed"]


def test_a_large_problem_records_that_it_took_the_transform() -> None:
    config = solver_configs(_problem("auto", 10_000))["sed"]
    assert (config["assembly"], config["assembly_used"]) == ("auto", "nufft")


def _rows_solved(monkeypatch: pytest.MonkeyPatch, problem: FittingProblem) -> list[int]:
    """How many rows each call of the solver is given, over one evaluation."""
    rows: list[int] = []
    solve = EquispacedFourierGP.log_marginal_likelihood

    def recorded(self: Any, kernel: Any, points: Any, *rest: Any, **named: Any) -> float:
        rows.append(int(points.shape[0]))
        return solve(self, kernel, points, *rest, **named)

    monkeypatch.setattr(EquispacedFourierGP, "log_marginal_likelihood", recorded)
    assert np.isfinite(problem.log_likelihood(problem.sample_prior(np.random.default_rng(1))))
    return rows


@pytest.mark.parametrize(("masked", "path"), [(5, "nufft"), (6, "direct")])
def test_the_record_counts_the_samples_a_mask_leaves(
    monkeypatch: pytest.MonkeyPatch, masked: int, path: str
) -> None:
    """65 samples about a threshold of 60: the container's size says "nufft" for both."""
    monkeypatch.setattr(_nufft, "ASSEMBLY_THRESHOLD", 60)
    problem = _problem("auto", 65, masked=masked)
    assert solver_configs(problem)["sed"]["assembly_used"] == path
    assert _rows_solved(monkeypatch, problem) == [65 - masked]


@pytest.mark.parametrize(("threshold", "path"), [(40, "nufft"), (41, "direct")])
def test_a_joint_group_records_the_rows_of_one_channel(
    monkeypatch: pytest.MonkeyPatch, threshold: int, path: str
) -> None:
    """Two channels of 40 are two solves of 40 rows, and never one of 80."""
    monkeypatch.setattr(_nufft, "ASSEMBLY_THRESHOLD", threshold)
    problem = _joint_problem(0.1, 0.1)
    configs = solver_configs(problem)
    assert set(configs) == {"pair"}
    assert configs["pair"]["assembly_used"] == path
    assert _rows_solved(monkeypatch, problem) == [40, 40]


def test_a_joint_group_of_unequal_channels_records_no_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """It is scored from the solver's features, and by neither assembly."""
    problem = _joint_problem(0.1, 0.2)
    assert solver_configs(problem)["pair"]["assembly"] == "auto"
    assert "assembly_used" not in solver_configs(problem)["pair"]
    assert _rows_solved(monkeypatch, problem) == []


def test_the_representation_shows_a_chosen_assembly() -> None:
    assert repr(EquispacedFourierGP(basis_size=9)) == (
        "EquispacedFourierGP(basis_size=(9,), boundary_factor=2.0, jitter=0.0)"
    )
    chosen = EquispacedFourierGP(basis_size=9, assembly="nufft")
    assert repr(chosen).endswith("jitter=0.0, assembly='nufft')")
    for threads in (1, None):
        chosen = EquispacedFourierGP(basis_size=9, nufft_threads=threads)
        assert repr(chosen).endswith(f"jitter=0.0, nufft_threads={threads})")


def test_no_data_is_an_error_of_our_own() -> None:
    kernel, points, *rest = _call()
    with pytest.raises(LikelihoodError, match="there are no data"):
        EquispacedFourierGP(basis_size=9).log_marginal_likelihood(
            kernel, points[:0], rest[0][:0], rest[1][:0], *rest[2:]
        )


# ---------------------------------------------------------------------------
# The two hazards
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("value", ["nan", "inf", "-inf", "1e308"])
def test_a_coordinate_that_is_not_finite_raises_and_does_not_end_the_process(value: str) -> None:
    """In a process of its own, because without the check the library aborts it.

    1e308 is finite and its rescaled value is not.
    """
    script = f"""
        import sys

        # An editable install's finder comes before every path, and may name another tree.
        sys.meta_path[:] = [f for f in sys.meta_path if "editable" not in f"{{f!r}}{{type(f)}}"]
        sys.path.insert(0, {str(TREE)!r})

        import ampere
        import numpy as np

        assert ampere.__file__.startswith({str(TREE)!r}), ampere.__file__
        from ampere.core import EquispacedFourierGP, Matern32
        from ampere.core._nufft import transform_coordinates
        from ampere.core.exceptions import LikelihoodError

        kernel = Matern32(0.4, 1.5)
        points = np.linspace(0.0, 5.0, 50)[:, None]
        solver = EquispacedFourierGP(basis_size=17, assembly="nufft")
        call = (np.zeros(50), np.ones(50), kernel.resolve(None))
        bad = points.copy()
        bad[7] = {value} if {value!r} == "1e308" else float({value!r})
        refused = 0
        for attempt in (
            lambda: transform_coordinates(bad, np.zeros(1), np.full(1, 10.0)),
            lambda: solver.log_marginal_likelihood(kernel, bad, *call),
            lambda: solver.condition(kernel, points, *call, at=bad),
            lambda: solver.latent_transform(kernel, bad, np.zeros(17), call[-1]),
        ):
            try:
                attempt()
            except LikelihoodError:
                refused += 1
        print("refused", refused)
    """
    done = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(script)], capture_output=True, text=True, timeout=120
    )
    assert done.returncode == 0, done.stderr[-2000:]
    # A lone 1e308 stretches the grid to match itself, so only the first call sees an overflow.
    assert int(done.stdout.split()[1]) >= (1 if value == "1e308" else 4)


def _worker(seed: int) -> float:
    solver = EquispacedFourierGP(basis_size=65, assembly="nufft")
    return solver.log_marginal_likelihood(*_call(20_000))


@POSIX
@pytest.mark.parametrize("method", ["fork", "spawn"])
def test_a_worker_pool_survives_a_parent_that_has_already_transformed(method: str) -> None:
    """finufft's OpenMP threads do not cross a fork: with more than one, a worker hangs.

    The samplers' pools are what this stands for. The parent runs a transform on
    several threads first, which is what sets the trap.
    """
    script = f"""
        import multiprocessing
        from tests.core.test_nufft import _worker

        if __name__ == "__main__":
            import numpy as np, finufft
            finufft.nufft1d1(np.linspace(-3, 3, 200_000), np.ones(200_000, complex), 65, nthreads=4)
            own = _worker(0)
            with multiprocessing.get_context({method!r}).Pool(2) as pool:
                found = pool.map_async(_worker, range(4)).get(60)
            assert found == [own] * 4  # one thread: the same bits
            print("survived")
    """
    done = subprocess.run(
        [sys.executable, "-W", "ignore", "-c", textwrap.dedent(script)],
        capture_output=True,
        text=True,
        timeout=180,
    )
    assert done.stdout.strip() == "survived", done.stderr[-2000:]


def _threaded_worker(threads: int | None) -> tuple[float, list[str]]:
    solver = EquispacedFourierGP(basis_size=65, assembly="nufft", nufft_threads=threads)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        value = solver.log_marginal_likelihood(*_call(20_000))
    return value, sorted({str(entry.message) for entry in caught})


@POSIX
@pytest.mark.parametrize("method", ["fork", "spawn", "forkserver"])
def test_a_forked_worker_asked_for_several_threads_uses_one_and_says_so(
    method: str, tmp_path: Path
) -> None:
    """Held to one it returns; left alone it waits for ever. The other two need no guard.

    The script is a file, whose main module the fork server imports, ampere with it.
    """
    script = f"""
        import multiprocessing
        import sys

        sys.path.insert(0, {str(TREE)!r})
        from tests.core.test_nufft import _threaded_worker

        if __name__ == "__main__":
            own, said = _threaded_worker(4)
            assert said == []
            with multiprocessing.get_context({method!r}).Pool(1) as pool:
                for value, said in pool.map_async(_threaded_worker, [4, None, 1]).get(60):
                    assert abs(value - own) < 1e-6
                    print(len(said), all(m.startswith("ampere: ") and "fork" in m for m in said))
    """
    path = tmp_path / "pool.py"
    path.write_text(textwrap.dedent(script))
    done = subprocess.run([sys.executable, str(path)], capture_output=True, text=True, timeout=180)
    warned = "1 True" if method == "fork" else "0 True"
    assert done.stdout.splitlines() == [warned, warned, "0 True"], done.stderr[-2000:]


def test_every_transform_asks_for_one_thread(monkeypatch: pytest.MonkeyPatch) -> None:
    """On all cores a small transform is up to a hundred times slower on a busy machine."""
    import finufft

    asked, transform = [], finufft.nufft1d1

    def recorded(*arguments: Any, **options: Any) -> Any:
        asked.append(options["nthreads"])
        return transform(*arguments, **options)

    monkeypatch.setattr(finufft, "nufft1d1", recorded)
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    monkeypatch.delenv("AMPERE_NUFFT_THREADS", raising=False)
    _worker(0)
    assert asked and set(asked) == {1}
