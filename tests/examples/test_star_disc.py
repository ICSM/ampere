"""``examples/star_disc`` reads HD 105's data, builds and fits (W6.13 (6)).

Fast: the votable's twenty-three points (twenty-one library filters, two
top-hats), the dust term against a hand-written reference, the photosphere's
continuity where the emulator hands over to its extrapolation, the IRS arm on
the tracked CASSIS spectrum, and a tiny
``--synthetic`` emcee fit. The full-budget coverage run is recorded in
:mod:`examples.star_disc.star_disc`'s docstring, not run here.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
import scipy.stats as st

from ampere.backends.reference import SyntheticPhotometry
from ampere.core import DenseGP, FittingProblem, Matern32, QuasisepGP, SquaredExponential
from examples.star_disc import generators
from examples.star_disc.star_disc import (
    GRID,
    IRS_CALIBRATION_PRIOR,
    IRS_LABELS,
    PARALLAX,
    QUALIFIED_TRUTH,
    TOPHATS,
    StarDisc,
    build_problem,
    fit,
    main,
    photometry_step,
    recovers_truth,
)

needs_torch = pytest.mark.skipif(
    importlib.util.find_spec("torch") is None, reason="needs ampere[torch]"
)
needs_jax = pytest.mark.skipif(importlib.util.find_spec("jax") is None, reason="needs ampere[jax]")

#: The calibration scales of the three spectra at unity.
UNITY = {f"{label}.instrument.calibration_scale.scale": 1.0 for label in ("rvs", "sl", "ll")}

#: Noise hyperparameters away from the priors' medians: 5 mJy on both IRS arms.
NOISE = {
    "rvs.likelihood.amplitude": 0.05,
    "rvs.likelihood.length_scale": 0.004,
    "sl.likelihood.amplitude": 0.005,
    "sl.likelihood.length_scale": 0.1,
    "ll.likelihood.amplitude": 0.005,
    "ll.likelihood.length_scale": 0.3,
}

TINY = {"walkers": 22, "steps": 12, "burn_in": 4}


class TestTheData:
    def test_the_votable_has_twenty_three_points_twenty_one_in_the_library(self) -> None:
        names, flux, error = generators.read_votable()
        assert len(names) == 23 and flux.shape == error.shape == (23,)
        # PR #83's Strömgren rows under the library's upper-case names (the
        # legacy reader drops a name the library does not hold, silently).
        assert names[:4] == ["STROMGREN_B", "STROMGREN_U", "STROMGREN_V", "STROMGREN_Y"]
        assert set(TOPHATS) - {"APEX/LABOCA.870"} <= set(names)  # LABOCA is the CSV's
        step = photometry_step(names)
        assert list(step.detectors[-2:]) == ["energy", "energy"]
        assert len([n for n in names if n not in TOPHATS]) == 21

    def test_the_top_hats_have_the_stated_widths(self) -> None:
        (a_blue, a_red), (b_blue, b_red) = TOPHATS["ALMA/ALMA.B6"], TOPHATS["ATCA/ATCA.9mm"]
        assert np.allclose([a_blue, a_red], [1090.2, 1420.8], rtol=1e-3)
        assert np.allclose([b_blue, b_red], [7889.3, 9993.1], rtol=1e-3)
        l_blue, l_red = TOPHATS["APEX/LABOCA.870"]
        assert np.allclose([l_blue, l_red], [799.5, 951.7], rtol=1e-3)

    def test_the_library_reproduces_the_hand_stitched_step(self) -> None:
        # What photometry_step did by hand before W8.5: the library's rows, and a
        # top-hat on the grid for each of the three it lacked.
        names = [*generators.read_votable()[0], *generators.read_limits()[0]]
        step = photometry_step(names)
        response = step.buffers["response"].array
        by_hand = {
            "ALMA/ALMA.B6": (299792.458 / 275, 299792.458 / 211),
            "ATCA/ATCA.9mm": (299792.458 / 38, 299792.458 / 30),
            "APEX/LABOCA.870": (299792.458 / 375, 299792.458 / 315),
        }
        pivots = {
            "ALMA/ALMA.B6": 1244.84,
            "ATCA/ATCA.9mm": 8873.58,
            "APEX/LABOCA.870": 869.78,
        }
        for name, (blue, red) in by_hand.items():
            row = names.index(name)
            curve = ((GRID >= blue) & (GRID <= red)).astype(float)
            alone = SyntheticPhotometry([name], GRID, curve[None, :], detector="energy")
            assert np.abs(response[row] - curve).max() <= 1e-12
            weights = step.buffers["weights"].array[row] - alone.buffers["weights"].array[0]
            assert np.abs(weights).max() <= 1e-12
            # Both routes label the point at the energy detector's pivot.
            assert step.pivots()[row] == alone.pivots()[0] == pytest.approx(pivots[name], abs=5e-3)

    def test_the_csv_limits_are_the_two_flagged_rows(self) -> None:
        names, wavelength, flux, error = generators.read_limits()
        assert names == ["HERSCHEL_SPIRE_PLW", "APEX/LABOCA.870"]
        assert np.array_equal(wavelength, [500.0, 880.0])
        assert np.array_equal(flux, [2.1e-3, 1.07e-2]) and np.array_equal(error, [7e-3, 5.9e-3])
        vot_names, _, _ = generators.read_votable()
        step = photometry_step([*vot_names, *names])
        assert step.detectors[-1] == "energy"  # LABOCA, the top-hat
        assert "HERSCHEL_SPIRE_PLW" not in TOPHATS  # SPIRE 500 is the library's row

    def test_the_rvs_window_is_the_legacy_one(self) -> None:
        grid = generators.rvs_grid()
        assert grid[0] == 0.847 and grid[-2] < 0.871 <= grid[-1]

    def test_the_irs_arm_reads_the_legacy_spectrum(self) -> None:
        sl, ll = generators.read_irs()
        assert generators.IRS_FILE.name == "cassis_yaaar_spcfw_5295616t.fits"
        assert (sl.n_samples, ll.n_samples) == (183, 177)
        assert not sl.mask.any() and not ll.mask.any()
        assert (sl.meta["aorkey"], sl.meta["n_duplicate"], ll.meta["n_duplicate"]) == (
            "5295616",
            17,
            10,
        )
        assert sl.spectral_axis.values[[0, -1]] == pytest.approx([5.2475, 13.9874], abs=1e-4)
        assert ll.spectral_axis.values[[0, -1]] == pytest.approx([14.0694, 37.3555], abs=1e-4)


class TestTheModel:
    def test_the_photosphere_at_marshall_matches_the_observed_near_infrared(self) -> None:
        # An absolute check of the flux scale against data the emulator never
        # saw: at HD 105's published parameters and Gaia distance the star
        # alone gives the observed V, J, H and Ks to a few per cent. With the
        # conversion constant ten times too large (3.34e5) it was 10x bright.
        names, flux, _ = generators.read_votable()
        problem = build_problem(gp=False, limits=False)
        values = {
            **QUALIFIED_TRUTH,
            **UNITY,
            "model.log_area": -3.0,
        }
        predicted = problem.simulate(values).predicted["photometry"].values
        for band in ("GROUND_JOHNSON_V", "2MASS_J", "2MASS_H", "2MASS_Ks"):
            index = names.index(band)
            assert predicted[index] == pytest.approx(flux[index], rel=0.05)

    def test_the_dust_term_matches_a_hand_written_reference(self) -> None:
        import astropy.units as u
        from astropy.modeling.physical_models import BlackBody

        model = StarDisc()
        theta = {**generators.SYNTHETIC_TRUTH}
        ctx = model.context(theta)
        wavelength = model.plans["sed"].wavelength
        # QuickSED.py lines 158-164, verbatim apart from the names.
        freq = (wavelength * u.micron).to(u.Hz, equivalencies=u.spectral()).value
        emission = BlackBody().evaluate(freq, theta["t_dust"], 1 * u.Jy / u.sr)
        modified = np.where(wavelength >= theta["lambda_0"])
        emission[modified] = emission[modified] * (theta["lambda_0"] / wavelength[modified]) ** 1.0
        emission *= (
            np.pi
            * 1e23
            * ((10 ** theta["log_area"] * 1.495978707e11) / ((1000.0 / PARALLAX) * 3.0857e16)) ** 2
        )
        produced = model.dust("sed", ctx)
        # Relative agreement wherever the dust is not underflowing in the Wien tail.
        live = emission > 1e-200
        assert np.array_equal(produced[~live] <= 1e-200, np.ones((~live).sum(), bool))
        assert np.allclose(produced[live], emission[live], rtol=1e-10, atol=0.0)

    def test_the_photosphere_is_continuous_at_the_emulator_edge(self) -> None:
        edge = 5.5
        grid = np.array([0.5, edge * (1 - 1e-6), edge * (1 + 1e-6), 6.0])
        model = StarDisc(grid)
        star = model.star("sed", model.context(dict(generators.SYNTHETIC_TRUTH)))
        assert abs(star[2] / star[1] - 1.0) < 1e-4
        # Beyond the edge the extrapolation is F_nu ~ lambda**-2.
        assert np.isclose(star[3] / star[2], (6.0 / (edge * (1 + 1e-6))) ** -2, rtol=1e-12)


class TestTheFit:
    def test_the_problem_builds_in_both_modes(self) -> None:
        for synthetic in (False, True):
            problem = build_problem(synthetic=synthetic, gp=False)
            assert set(QUALIFIED_TRUTH) <= set(problem.parameters.free_names)
            censoring = problem.datasets["photometry"].likelihood.censoring
            assert censoring is not None and censoring.n_censored == 2
        bare = build_problem(gp=False, limits=False)
        assert bare.datasets["photometry"].likelihood.censoring is None

    def test_the_irs_arm_against_the_star_alone(self) -> None:
        # The default problem's IRS datasets hold the real spectrum. At HD 105's
        # published star with no dust the SL module agrees to 8 per cent in
        # scale and LL sits 22 per cent above the star. Much of that is a level
        # offset (the data-to-star ratio is already 1.18 at 14-20 micron, and
        # 2.03 at 32-38 micron); only the rise with wavelength looks like dust.
        # These are the numbers at a fixed point, so no sampler enters them.
        problem = build_problem(gp=False)
        values = {**QUALIFIED_TRUTH, **UNITY, "model.log_area": -3.0}
        predicted = problem.simulate(values).predicted
        got = {}
        for label in ("sl", "ll"):
            observed = problem.datasets[label].observed
            data, sigma = np.asarray(observed.values), np.asarray(observed.uncertainty)
            model = np.asarray(predicted[label].values)
            got[label] = (
                np.sum(((data - model) / sigma) ** 2),
                np.sum(data * model / sigma**2) / np.sum(model**2 / sigma**2),
            )
        assert got["sl"] == pytest.approx((497.21, 1.08139), rel=1e-4)
        assert got["ll"] == pytest.approx((373.16, 1.21605), rel=1e-4)
        contributions = problem.evaluate(values).contributions
        assert contributions["sl"] == pytest.approx(410.598, abs=1e-2)
        assert contributions["ll"] == pytest.approx(528.887, abs=1e-2)

    def test_the_synthetic_irs_fluxes_are_drawn_at_the_truth(self) -> None:
        problem = build_problem(synthetic=True, gp=False)
        predicted = problem.simulate({**QUALIFIED_TRUTH, **UNITY}).predicted
        for label in ("sl", "ll"):
            observed = problem.datasets[label].observed
            residual = (observed.values - predicted[label].values) / observed.uncertainty
            assert np.mean(residual**2) == pytest.approx(1.0, abs=0.35)

    def test_the_irs_spectrum_can_be_left_out(self) -> None:
        assert set(build_problem(gp=False, irs=None).datasets) == {"photometry", "rvs"}

    def test_the_limits_enter_the_likelihood_as_tobit_terms(self) -> None:
        # likelihoods.md section 9: an upper limit contributes logcdf(z) with
        # z = (recorded - predicted) / sigma, not a Gaussian density.
        values = {**QUALIFIED_TRUTH, **UNITY}
        with_limits = build_problem(gp=False)
        without = build_problem(gp=False, limits=False)
        dataset = with_limits.datasets["photometry"]
        censoring = dataset.likelihood.censoring
        assert censoring is not None
        assert (censoring.n_samples, censoring.n_censored) == (25, 2)
        assert dataset.likelihood.to_spec()["censoring"] == {"n_samples": 25, "n_censored": 2}
        predicted = with_limits.simulate(values).predicted["photometry"].values[-2:]
        recorded = np.asarray(dataset.observed.values)[-2:]
        sigma = np.asarray(dataset.observed.uncertainty)[-2:]
        tobit = st.norm.logcdf((recorded - predicted) / sigma)
        expected = without.evaluate(values).contributions["photometry"] + tobit.sum()
        got = with_limits.evaluate(values).contributions["photometry"]
        assert got == pytest.approx(expected, rel=1e-9)
        assert got - without.evaluate(values).contributions["photometry"] == pytest.approx(
            tobit.sum(), abs=1e-6
        )
        # Dropping the declaration would score them as detections instead.
        assert (np.log(st.norm.pdf((recorded - predicted) / sigma) / sigma) != tobit).all()

    def test_the_limits_favour_a_cooler_disc_at_fixed_everything_else(self) -> None:
        # The direction the limits imply, pinned as a sign: the censored terms
        # fall as the disc warms (more flux at 500 and 880 micron), so adding
        # them lowers the log-likelihood more and more with t_dust. The
        # posterior's own shift is below the chains' noise at affordable budgets
        # (the limits' recorded sigmas are 6-7 mJy), so no fit-level sign is
        # pinned; the module docstring records the measurement.
        with_limits = build_problem(gp=False)
        without = build_problem(gp=False, limits=False)
        shift = []
        for t_dust in (35.0, 45.0, 60.0, 90.0):
            values = {
                **QUALIFIED_TRUTH,
                **UNITY,
                "model.t_dust": t_dust,
            }
            shift.append(
                with_limits.evaluate(values).contributions["photometry"]
                - without.evaluate(values).contributions["photometry"]
            )
        assert shift[0] < 0 and (np.diff(shift) < 0).all()

    def test_a_tiny_synthetic_emcee_fit_runs(self) -> None:
        run = fit(build_problem(synthetic=True, gp=False), **TINY)
        assert set(recovers_truth(run)) == set(QUALIFIED_TRUTH)

    def test_main_synthetic_prints_a_report(self, capsys: pytest.CaptureFixture[str]) -> None:
        argv = ["--synthetic", "--no-gp", "--walkers", "22", "--steps", "12", "--burn-in", "4"]
        assert main(argv) == 0
        out = capsys.readouterr().out
        assert "emcee on reference" in out and "wall clock" in out


class TestTheIRSNoiseModel:
    def test_the_priors_are_legacys_defaults(self) -> None:
        # Against the frozen class itself, given none of the three priors, as
        # the legacy script's IRS chunks are: norm(0, 0.01) on log10 of the scale.
        from ampere.legacy.data import Spectrum as LegacySpectrum

        legacy = LegacySpectrum(np.linspace(5.0, 6.0, 9), np.ones(9), np.ones(9), "um", "Jy")
        scale = np.array([0.94, 0.98, 1.0, 1.01, 1.05])
        in_log10 = legacy.scaleFacPrior.logpdf(np.log10(scale))
        jacobian = -np.log(scale * np.log(10.0))
        assert IRS_CALIBRATION_PRIOR.logpdf(scale) == pytest.approx(in_log10 + jacobian, abs=1e-10)
        assert IRS_CALIBRATION_PRIOR.args[0] == pytest.approx(0.0230, abs=1e-4)

        problem = build_problem()
        for label, spectrum in zip(IRS_LABELS, generators.read_irs(), strict=True):
            priors = {
                name: problem.parameters[f"{label}.{name}"].prior
                for name in (
                    "instrument.calibration_scale.scale",
                    "likelihood.amplitude",
                    "likelihood.length_scale",
                )
            }
            for q in (0.1, 0.5, 0.9):
                fitted = priors["instrument.calibration_scale.scale"].ppf(q)
                assert np.log10(fitted) == pytest.approx(legacy.scaleFacPrior.ppf(q), abs=1e-12)
                length = priors["likelihood.length_scale"].ppf(q)
                assert length == pytest.approx(legacy.scaleLengthPrior.ppf(q), rel=1e-12)
            # The amplitude cannot be legacy's exactly (one number in Jy, not a
            # weight on each quoted variance): its prior mean square is
            # legacy's at the arm's median error.
            amplitude = priors["likelihood.amplitude"]
            mean_square = np.mean(amplitude.ppf((np.arange(20000) + 0.5) / 20000) ** 2)
            typical = np.median(np.asarray(spectrum.uncertainty))
            assert mean_square == pytest.approx(legacy.covWeightPrior.mean() * typical**2, rel=1e-3)

    def test_the_rvs_scale_keeps_its_own_prior(self) -> None:
        # Not the IRS arms' 2.3 per cent: calUnc=0.10, read on the natural
        # logarithm, which is 2.3 times narrower than legacy's log10.
        prior = build_problem().parameters["rvs.instrument.calibration_scale.scale"].prior
        assert np.log(prior.ppf(st.norm.cdf([-1.0, 0.0, 1.0]))) == pytest.approx([-0.1, 0.0, 0.1])

    def test_each_arm_has_a_gp_of_its_own(self) -> None:
        problem = build_problem()
        for label, kernel in (
            ("rvs", Matern32),
            ("sl", SquaredExponential),
            ("ll", SquaredExponential),
        ):
            noise = problem.datasets[label].likelihood.noise
            assert isinstance(noise.kernel, kernel) and isinstance(noise.solver, DenseGP)
        assert len(problem.parameters.free_names) == 8 + 3 * 3
        bare = build_problem(gp=False)
        assert not [name for name in bare.parameters.free_names if "likelihood" in name]

    def test_the_contributions_with_the_gp_at_a_fixed_point(self) -> None:
        # The default problem's IRS terms at the point the gp=False row above
        # uses (star alone, unit scales), with 5 mJy GPs: new at W8.30, where
        # the two arms gained their GPs. No sampler enters them.
        values = {**QUALIFIED_TRUTH, **UNITY, **NOISE, "model.log_area": -3.0}
        problem = build_problem()
        contributions = problem.evaluate(values).contributions
        residuals = problem.simulate(values).predicted
        for label in IRS_LABELS:
            observed = problem.datasets[label].observed
            x, sigma = observed.spectral_axis.values, np.asarray(observed.uncertainty)
            length = NOISE[f"{label}.likelihood.length_scale"]
            separation = (x[:, None] - x[None, :]) / length
            covariance = 0.005**2 * np.exp(-0.5 * separation**2) + np.diag(sigma**2)
            expected = st.multivariate_normal(residuals[label].values, covariance).logpdf(
                observed.values
            )
            assert contributions[label] == pytest.approx(expected, rel=1e-8)

    def test_the_quasiseparable_solver_gives_the_same_rvs_likelihood(self) -> None:
        values = {**QUALIFIED_TRUTH, **UNITY, **NOISE}
        problems = [build_problem(solver=name) for name in ("dense", "quasisep")]
        # The two agree, so only the class shows which one was asked for.
        for problem, solver in zip(problems, (DenseGP, QuasisepGP), strict=True):
            assert type(problem.datasets["rvs"].likelihood.noise.solver) is solver
        dense, fast = (problem.evaluate(values) for problem in problems)
        assert fast.contributions["rvs"] == pytest.approx(dense.contributions["rvs"], rel=1e-8)

    @pytest.mark.parametrize("gp", [True, False])
    def test_an_unknown_solver_is_refused_with_or_without_the_gp(self, gp: bool) -> None:
        with pytest.raises(ValueError, match="unknown GP solver 'quasi'"):
            build_problem(gp=gp, solver="quasi")

    def test_nuts_refuses_the_reference_backend(self) -> None:
        with pytest.raises(SystemExit, match="needs gradients"):
            fit(build_problem(gp=False), engine="nuts")


def _agreement(backend: str) -> FittingProblem:
    values = {**QUALIFIED_TRUTH, **UNITY, **NOISE}
    for synthetic in (False, True):
        reference = build_problem(synthetic=synthetic).evaluate(values)
        problem = build_problem(backend, synthetic=synthetic)
        native = problem.evaluate(values)
        assert native.contributions.keys() == reference.contributions.keys()
        for label, expected in reference.contributions.items():
            assert native.contributions[label] == pytest.approx(expected, rel=1e-8)
    assert problem.backend == backend and problem.differentiable
    return problem


def _finite_difference_gradient(point: np.ndarray, step: float = 1e-5) -> np.ndarray:
    """Central differences of the reference backend's density, not of the native one's."""
    density = build_problem(synthetic=True).log_prob_unconstrained
    shifts = step * np.eye(point.size)
    return np.array([(density(point + h) - density(point - h)) / (2.0 * step) for h in shifts])


@needs_torch
def test_torch_agrees_with_the_reference_and_has_its_gradient() -> None:
    import torch

    from ampere.core import realise

    problem = _agreement("torch")
    values = {**QUALIFIED_TRUTH, **UNITY, **NOISE}
    point = torch.tensor(
        np.asarray(problem.unconstrain(values)), dtype=torch.float64, requires_grad=True
    )
    density = realise(problem).log_prob_unconstrained(point)
    density.backward()
    assert float(density.detach()) == pytest.approx(
        problem.log_prob_unconstrained(problem.unconstrain(values)), rel=1e-8
    )
    assert point.grad is not None
    expected = _finite_difference_gradient(point.detach().numpy())
    assert point.grad.numpy() == pytest.approx(expected, rel=1e-5, abs=1e-6)


@needs_jax
def test_jax_agrees_with_the_reference_and_has_its_gradient() -> None:
    import jax

    from ampere.core import realise

    problem = _agreement("jax")
    point = problem.unconstrain({**QUALIFIED_TRUTH, **UNITY, **NOISE})
    density, gradient = jax.value_and_grad(realise(problem).log_prob_unconstrained)(
        jax.numpy.asarray(point)
    )
    assert float(density) == pytest.approx(problem.log_prob_unconstrained(point), rel=1e-8)
    expected = _finite_difference_gradient(np.asarray(point))
    assert np.asarray(gradient) == pytest.approx(expected, rel=1e-5, abs=1e-6)


@needs_jax
def test_the_recorded_runs_find_their_starts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Two starts, on the cheapest problem: the two datasets with no GP and no IRS.
    from examples.phoenix_star import recorded_runs

    monkeypatch.setattr(recorded_runs, "STARTS", 2)
    problem = build_problem("jax", synthetic=True, gp=False, irs=None)
    starts = recorded_runs._starts(problem, tmp_path)
    assert starts.shape == (2, problem.free_size) and np.isfinite(starts).all()
    record = json.loads((tmp_path / "modes.json").read_text())
    found = record["log_prob_unconstrained"]
    assert found == sorted(found, reverse=True) and len(record["modes"]) == 2
    best = problem.unconstrain(np.array(list(record["modes"][0].values())))
    assert problem.log_prob_unconstrained(best) == pytest.approx(found[0], rel=1e-6)
    # Kept: a second call reads the file and optimises nothing.
    assert np.array_equal(recorded_runs._starts(problem, tmp_path), starts)


@needs_jax
def test_the_recorded_runs_resume(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    # A two-chain run made in two sittings: the second leaves the first's chain
    # alone. Five draws say nothing about the posterior, and none is asserted.
    # The starts are given: finding them is most of a short run's time.
    from examples.phoenix_star.recorded_runs import STARTS, run_chains
    from examples.star_disc.recorded_runs import main as recorded

    labels = build_problem().parameters.free_labels()
    start = [{**QUALIFIED_TRUTH, **UNITY, **NOISE}[label] for label in labels]
    (tmp_path / "synthetic").mkdir()
    np.save(tmp_path / "synthetic" / "starts.npy", np.tile(start, (STARTS, 1)))
    argv = ["synthetic", "--output", str(tmp_path), "--warmup", "2", "--draws", "5"]
    argv += ["--max-tree-depth", "2"]
    assert recorded([*argv, "--chains", "1"]) == 0
    first = tmp_path / "synthetic" / "chain_00.npz"
    stamp = first.stat().st_mtime_ns
    assert recorded([*argv, "--chains", "2"]) == 0
    assert first.stat().st_mtime_ns == stamp
    assert (tmp_path / "synthetic" / "chain_01.npz").exists()
    assert "NOT CONVERGED" in capsys.readouterr().out
    with pytest.raises(SystemExit, match="other settings"):
        recorded([*argv, "--draws", "6"])

    # Nor is the run continued with another problem, or when it does not name its own.
    def resume(**changed: bool) -> None:
        run_chains(
            lambda: build_problem("jax", solver="quasisep", synthetic=True, **changed),
            tmp_path / "synthetic",
            chains=2,
            warmup=2,
            draws=5,
            max_tree_depth=2,
        )

    resume()
    with pytest.raises(SystemExit, match="another problem"):
        resume(limits=False)
    settings = tmp_path / "synthetic" / "settings.json"
    held = json.loads(settings.read_text())
    identity = held.pop("problem_hash")
    settings.write_text(json.dumps(held))
    with pytest.raises(SystemExit, match=f"does not say which problem.*{identity}"):
        resume()
