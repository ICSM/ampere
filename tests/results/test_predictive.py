"""W8.17: the posterior predictive check in observation space.

The reference problem is linear and Gaussian, ``y = X w + e``, whose posterior
is known in closed form, so a posterior can be handed to the check exactly,
inflated, or fitted by a real engine. What the check must not do is pass
everything, so the rows come in pairs: the exact posterior is not rejected and
one nine times too broad in covariance is. Every draw is seeded.

The p-value is close to uniform only when the parameters are few beside the
data (the uniformity row has 1 against 60). It has power against a posterior too
broad in many parameters at once (the inflation row has 16 against 32) and
little against one too broad in a single parameter, which the excess shows.
"""

from __future__ import annotations

import warnings
from typing import Any, ClassVar

import astropy.units as u
import matplotlib
import numpy as np
import pytest
import scipy.stats as st
from test_joint_pointwise import _problem as joint_problem

matplotlib.use("Agg")

from ampere.core import (
    Dataset,
    FittingProblem,
    Model,
    Parameter,
    Spectrum,
)
from ampere.core.exceptions import ResultsError
from ampere.inference import EmceeEngine
from ampere.results import (
    ResultsWarning,
    calibration_dataset,
    attach_calibration,
    emit,
    figure_metadata,
    from_netcdf,
    plot_predictive_check,
    plot_sbc_ranks,
    predictive_check,
    to_netcdf,
)
from ampere.results.predictive import validate_predictive_inputs

SIGMA = 0.5
PRIOR_SD = 10.0


class Linear(Model):
    """``X w`` on a fixed design."""

    def __init__(self, design: np.ndarray, prior: Any = None) -> None:
        self.design = design
        prior = st.norm(0.0, PRIOR_SD) if prior is None else prior
        self.register_buffer("grid", np.arange(1.0, len(design) + 1), unit=u.um)
        self.register_parameter(Parameter("w", prior, shape=(design.shape[1],)))

    def evaluate(self, **values: Any) -> Spectrum:
        ctx = self.context(values)
        return Spectrum(ctx["grid"] * u.um, (self.design @ ctx["w"]) * u.Jy)


def spectrum(values: np.ndarray) -> Spectrum:
    n = len(values)
    return Spectrum(
        np.arange(1.0, n + 1) * u.um,
        values * u.Jy,
        uncertainty=np.full(n, SIGMA) * u.Jy,
    )


def linear(
    n: int, k: int, seed: int, *, misfit: float = 0.0
) -> tuple[FittingProblem, np.ndarray, np.ndarray]:
    """A seeded problem with its exact posterior mean and covariance.

    *misfit* is the amplitude of a sine in the data that the model lacks.
    """
    rng = np.random.default_rng(seed)
    design = rng.normal(size=(n, k))
    data = design @ rng.normal(size=k) + SIGMA * rng.normal(size=n)
    data = data + misfit * np.sin(np.arange(n))
    covariance = np.linalg.inv(design.T @ design / SIGMA**2 + np.eye(k) / PRIOR_SD**2)
    mean = covariance @ design.T @ data / SIGMA**2
    problem = FittingProblem(Linear(design), [Dataset(spectrum(data))], seed=seed)
    return problem, mean, covariance


def run_of(problem: FittingProblem, thetas: np.ndarray) -> Any:
    """A one-chain run holding *thetas*, scored."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ResultsWarning)
        return emit(problem, thetas[None], [problem.evaluate(t) for t in thetas])


def exact_run(
    n: int,
    k: int,
    seed: int,
    *,
    inflate: float = 1.0,
    shift: float = 0.0,
    size: int = 200,
    misfit: float = 0.0,
) -> Any:
    """The exact posterior's draws, or a distortion of them.

    *inflate* multiplies the covariance and *shift* moves the mean by that many
    exact standard deviations in every parameter.
    """
    # The draws' own stream: ``linear`` uses ``default_rng(seed)`` for the data.
    problem, mean, covariance = linear(n, k, seed, misfit=misfit)
    mean = mean + shift * np.sqrt(np.diag(covariance))
    thetas = np.random.default_rng([seed, 1]).multivariate_normal(
        mean, inflate * covariance, size=size
    )
    return problem, run_of(problem, thetas)


class TestCalibrationOfTheCheck:
    def test_exact_posterior_gives_uniform_p_values(self) -> None:
        """200 seeds, 1 parameter against 60 points; KS against U(0,1)."""
        values = []
        for seed in range(200):
            problem, run = exact_run(60, 1, seed, size=100)
            values.append(predictive_check(run, problem, draws=100).p_value["total"])
        assert st.kstest(values, "uniform").pvalue > 0.01

    def test_covariance_inflated_ninefold_is_overdispersed(self) -> None:
        for seed in range(5):
            problem, broad = exact_run(32, 16, seed, inflate=9.0)
            check = predictive_check(broad, problem, draws=200)
            assert check.verdict["total"] == "overdispersed"
            # The p-value of 20 000 draws is below 0.001 for each of 2000 data
            # sets; 200 draws resolve it to 0.005, so only the verdict is pinned.
            assert check.median_difference["total"] > 30.0

    def test_the_same_problem_with_its_exact_posterior_is_not(self) -> None:
        for seed in range(5):
            problem, run = exact_run(32, 16, seed)
            check = predictive_check(run, problem, draws=200)
            assert check.verdict["total"] == "ok"
            assert check.p_value["total"] > 0.05

    def test_a_narrow_displaced_posterior_is_overdispersed_too(self) -> None:
        """A tenth of the exact width: caught ten sd away, not when centred."""
        for seed in range(5):
            problem, displaced = exact_run(100, 1, seed, inflate=0.01, shift=10.0)
            check = predictive_check(displaced, problem, draws=200)
            assert check.verdict["total"] == "overdispersed"
            # Too narrow by the same factor but centred: nothing shows.
            problem, centred = exact_run(100, 1, seed, inflate=0.01)
            check = predictive_check(centred, problem, draws=200)
            assert check.verdict["total"] == "ok"

    def test_an_emcee_run_goes_through_the_same_function(self) -> None:
        problem, _, _ = linear(40, 2, 3)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ResultsWarning)
            run = EmceeEngine(problem, walkers=12).run(600, burn_in=300)
        check = predictive_check(run, problem, draws=200)
        assert check.verdict["total"] == "ok"
        assert check.n_draws == 200
        assert check.n_failed == 0


class TestTheExcess:
    """``mean(D_obs) - min(D_obs)``: about k when as narrow as the data allow."""

    #: Bands for an exact posterior and 200 draws. mean(chi^2_k) - min(chi^2_k)
    #: averages 1.0 (sd 0.1) for k = 1 and 4.6 (sd 0.25) for k = 5.
    BANDS: ClassVar = {1: (0.5, 1.6), 5: (3.3, 5.9)}

    def test_one_parameter_23_times_too_wide_is_far_above_k(self) -> None:
        for seed in range(5):
            problem, run = exact_run(100, 1, seed, inflate=23.0**2)
            check = predictive_check(run, problem, draws=200)
            # Expected 23^2 = 529 with sd 53 over 200 draws, against 1 for the
            # exact posterior: 200 is six sd below the one and 200 times the other.
            assert check.excess["total"] > 200.0
            assert check.n_free == 1
            # The verdict is not asserted: it is usually "ok" here (for about nine
            # data sets in ten; the median p is about 0.06).

    @pytest.mark.parametrize("k", [1, 5])
    def test_the_exact_posterior_is_near_k(self, k: int) -> None:
        low, high = self.BANDS[k]
        for seed in range(5):
            problem, run = exact_run(100, k, seed)
            check = predictive_check(run, problem, draws=200)
            assert check.n_free == k
            assert low < check.excess["total"] < high

    def test_misspecification_moves_p_and_not_the_excess(self) -> None:
        low, high = self.BANDS[5]
        for seed in range(5):
            problem, run = exact_run(100, 5, seed, misfit=3.0)
            check = predictive_check(run, problem, draws=200)
            assert check.p_value["total"] < 0.005
            assert low < check.excess["total"] < high

    def test_it_is_stored_shown_and_drawn(self, tmp_path: Any) -> None:
        problem, run = exact_run(32, 2, 4)
        check = predictive_check(run, problem, draws=200)
        assert f"excess={check.excess['total']:.3g}" in repr(check)
        assert "2 free parameter(s)" in repr(check)
        path = tmp_path / "run.nc"
        to_netcdf(run, path)
        stored = from_netcdf(path)["calibration"].dataset
        assert float(stored["predictive_excess"].values[-1]) == check.excess["total"]
        assert "free parameters" in stored["predictive_excess"].attrs["description"]
        assert int(stored.attrs["ampere_predictive_free_parameters"]) == 2
        figure = plot_predictive_check(run, datasets=["total"])
        assert "2 free parameter(s)" in figure.axes[0].get_title()
        assert figure_metadata(figure)["total.predictive_excess"] == f"{check.excess['total']:.6g}"


class TestTheDiscrepancies:
    def test_replicates_and_observations_are_scored_alike(self) -> None:
        """D_obs is -2 x the stored log-likelihood; D_rep is chi-square + const."""
        problem, run = exact_run(400, 1, 7)
        check = predictive_check(run, problem, draws=100)
        picked = run["calibration"]["predictive_draw_index"].values
        stored = run["log_likelihood"]["default"].values[0, picked]
        np.testing.assert_allclose(check.d_obs["default"], -2.0 * stored)
        constant = 400 * np.log(2.0 * np.pi * SIGMA**2)
        chi_square = check.d_rep["default"] - constant
        # chi^2 on 400: mean 400, sd 28; 100 draws put the mean within 20 of it.
        assert abs(chi_square.mean() - 400.0) < 20.0

    def test_an_unscored_run_gives_the_same_answer(self) -> None:
        problem, run = exact_run(32, 3, 11)
        stored = predictive_check(run, problem, draws=120, rng=np.random.default_rng(5))
        assert run["calibration"].attrs["ampere_predictive_d_obs_source"] == "stored"
        run.attrs["ampere_sbi_scored"] = 0
        evaluated = predictive_check(run, problem, draws=120, rng=np.random.default_rng(5))
        assert run["calibration"].attrs["ampere_predictive_d_obs_source"] == "evaluated"
        np.testing.assert_allclose(evaluated.d_obs["total"], stored.d_obs["total"])
        np.testing.assert_allclose(evaluated.d_rep["total"], stored.d_rep["total"])

    def test_the_default_generator_advances_and_a_seeded_one_repeats(self) -> None:
        problem, run = exact_run(32, 1, 3)
        first, second = (predictive_check(run, problem, draws=100) for _ in range(2))
        assert not np.array_equal(first.d_rep["total"], second.d_rep["total"])
        first, second = (
            predictive_check(run, problem, draws=100, rng=np.random.default_rng(1))
            for _ in range(2)
        )
        np.testing.assert_array_equal(first.d_rep["total"], second.d_rep["total"])

    def test_the_total_is_the_sum_over_datasets(self) -> None:
        rng = np.random.default_rng(1)
        design = rng.normal(size=(20, 2))
        datasets = [
            Dataset(spectrum(design @ np.ones(2) + SIGMA * rng.normal(size=20)), label=label)
            for label in ("a", "b")
        ]
        problem = FittingProblem(Linear(design), datasets, seed=1)
        run = run_of(problem, np.ones((120, 2)) + 0.05 * rng.normal(size=(120, 2)))
        check = predictive_check(run, problem, draws=120)
        assert list(check.p_value) == ["a", "b", "total"]
        np.testing.assert_allclose(check.d_rep["total"], check.d_rep["a"] + check.d_rep["b"])
        np.testing.assert_allclose(check.d_obs["total"], check.d_obs["a"] + check.d_obs["b"])

    def test_a_joint_noise_group_is_one_entry(self) -> None:
        problem = joint_problem()
        theta = problem.parameters.pack({"model.pmra": 1.0, "model.pmdec": -1.0})
        run = run_of(problem, np.stack([theta] * 100))
        check = predictive_check(run, problem, draws=100)
        assert list(check.p_value) == ["astrom", "total"]
        np.testing.assert_allclose(check.d_obs["total"], check.d_obs["astrom"])
        assert np.all(np.isfinite(check.d_rep["astrom"]))


class TestWhatCouldNotBeScored:
    """A broad posterior over a model that covers little of it."""

    class _Bounded(Linear):
        def evaluate(self, **values: Any) -> Spectrum:
            if np.max(np.abs(self.context(values)["w"])) > 0.5:
                raise ArithmeticError("off the grid")
            return super().evaluate(**values)

    @staticmethod
    def _broad(model: Model, **options: Any) -> tuple[FittingProblem, Any]:
        rng = np.random.default_rng(8)
        data = SIGMA * rng.normal(size=40)
        problem = FittingProblem(model, [Dataset(spectrum(data))], seed=1, **options)
        return problem, run_of(problem, rng.normal(0.0, 5.0, size=(2000, 1)))

    def test_failed_simulations_are_warned_about(self) -> None:
        problem, run = self._broad(
            self._Bounded(np.ones((40, 1))), simulator_failures=(ArithmeticError,)
        )
        with pytest.warns(ResultsWarning, match="of the 2000 posterior draws.*could not be scored"):
            check = predictive_check(run, problem, draws=2000)
        # P(|N(0, 5)| > 0.5) is 92 %.
        assert 1750 < check.n_failed < 1900
        assert f"{check.n_failed} failed" in repr(check)

    def test_draws_outside_the_prior_are_warned_about(self) -> None:
        problem, run = self._broad(Linear(np.ones((40, 1)), prior=st.uniform(-0.5, 1.0)))
        with pytest.warns(ResultsWarning, match="outside the prior"):
            check = predictive_check(run, problem, draws=2000)
        assert 1750 < check.n_failed < 1900

    def test_few_draws_give_a_p_value_and_no_verdict(self) -> None:
        problem, run = exact_run(40, 1, 2, inflate=1.0e8)
        with pytest.warns(ResultsWarning, match="99 usable draw"):
            check = predictive_check(run, problem, draws=99)
        assert set(check.verdict.values()) == {"inapplicable"}
        assert check.p_value["total"] < 0.01
        assert str(run["calibration"]["predictive_verdict"].values[-1]) == "inapplicable"
        assert predictive_check(run, problem, draws=100).verdict["total"] == "overdispersed"

    def test_a_run_that_scores_everywhere_is_silent(self) -> None:
        problem, run = exact_run(40, 1, 2)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResultsWarning)
            check = predictive_check(run, problem, draws=200)
        assert check.n_failed == 0


class TestTheGroup:
    def test_it_sits_beside_sbc_variables_and_survives_them(self, tmp_path: Any) -> None:
        problem, run = exact_run(32, 2, 4)
        ranks = calibration_dataset(
            np.zeros((5, 2), dtype=int), ["a", "b"], posterior_draws=10, route="refit"
        )
        attach_calibration(run, ranks)
        predictive_check(run, problem, draws=130)
        assert {"ranks", "predictive_p_value"} <= set(run["calibration"].dataset.data_vars)
        # A second calibration keeps the predictive check; a second check replaces itself.
        attach_calibration(run, ranks)
        assert run["calibration"].dataset["predictive_d_obs"].sizes["predictive_draw"] == 130
        predictive_check(run, problem, draws=120)
        assert run["calibration"].dataset["predictive_d_obs"].sizes["predictive_draw"] == 120
        path = tmp_path / "run.nc"
        to_netcdf(run, path)
        stored = from_netcdf(path)["calibration"].dataset
        assert str(stored["predictive_verdict"].values[-1]) in ("ok", "overdispersed")

    def test_the_figure_and_the_refusals(self) -> None:
        problem, run = exact_run(32, 2, 4)
        with pytest.raises(ResultsError, match="predictive_check"):
            plot_predictive_check(run)
        check = predictive_check(run, problem, draws=100)
        figure = plot_predictive_check(run)
        metadata = figure_metadata(figure)
        assert metadata["total.predictive_verdict"] == check.verdict["total"]
        with pytest.raises(ResultsError, match="no ranks to draw"):
            plot_sbc_ranks(run)
        for name in ("predictive_d_obs", "predictive_d_rep"):
            run["calibration"][name] = np.inf * run["calibration"][name]
        with pytest.raises(ResultsError, match="'default' has no finite discrepancy"):
            plot_predictive_check(run)
        other, _, _ = linear(32, 2, 99)
        with pytest.raises(ResultsError, match="different problem"):
            predictive_check(run, other)
        with pytest.raises(ResultsError, match="at least one"):
            predictive_check(run, problem, draws=0)

    def test_a_check_is_never_carried_to_another_run(self) -> None:
        ranks = calibration_dataset(
            np.zeros((5, 2), dtype=int), ["a", "b"], posterior_draws=10, route="refit"
        )
        first_problem, first = exact_run(32, 2, 4)
        attach_calibration(first, ranks)
        predictive_check(first, first_problem, draws=100)
        group = first["calibration"].to_dataset()
        second_problem, second = exact_run(32, 2, 5)
        own = predictive_check(second, second_problem, draws=150)
        attach_calibration(second, group)
        stored = second["calibration"].dataset
        assert "ranks" in stored.data_vars
        assert float(stored["predictive_p_value"].values[-1]) == own.p_value["total"]
        assert stored.sizes["predictive_draw"] == 150
        assert stored.attrs["ampere_predictive_draws"] == 150
        # And a run without a check of its own does not acquire one.
        _, third = exact_run(32, 2, 6)
        attach_calibration(third, group)
        stored = third["calibration"].dataset
        assert "ranks" in stored.data_vars
        names = [*stored.variables, *stored.dims]
        assert not any(str(name).startswith("predictive_") for name in names)
        assert not any(name.startswith("ampere_predictive_") for name in stored.attrs)
        # The dataset handed in is not modified.
        assert "predictive_p_value" in group and group.attrs["ampere_predictive_draws"] == 100

    def test_a_dataset_labelled_total_is_refused_unmodified(self) -> None:
        rng = np.random.default_rng(1)
        problem = FittingProblem(
            Linear(np.ones((20, 1))),
            [Dataset(spectrum(SIGMA * rng.normal(size=20)), label="total")],
            seed=1,
        )
        run = run_of(problem, 0.1 * rng.normal(size=(100, 1)))
        with pytest.raises(ResultsError, match="labelled 'total'"):
            validate_predictive_inputs(run, problem)
        with pytest.raises(ResultsError, match="labelled 'total'"):
            predictive_check(run, problem)
        assert "calibration" not in run.children


class TestAnUnderTrainedNetworkIsFlagged:
    """The case that motivates the check (needs the ``sbi`` extra)."""

    @staticmethod
    def _problem() -> FittingProblem:
        rng = np.random.default_rng(11)
        design = rng.normal(size=(40, 2))
        truth = np.array([3.0, -2.0])
        datasets = [
            Dataset(spectrum(design @ truth + SIGMA * rng.normal(size=40)), label=label)
            for label in ("a", "b")
        ]
        return FittingProblem(Linear(design), datasets, seed=2)

    @pytest.mark.parametrize(("budget", "epochs", "flagged"), [(100, 1, True), (3000, 200, False)])
    def test_npe(self, budget: int, epochs: int, flagged: bool) -> None:
        pytest.importorskip("sbi")
        from ampere.inference import SBIEngine

        problem = self._problem()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            engine = SBIEngine(problem, method="npe", budget=budget)
            run = engine.run(draws=500, training={"max_num_epochs": epochs})
        check = predictive_check(run, problem, draws=200)
        for label in ("a", "b", "total"):
            if flagged:
                # The exact posterior's sd is about 0.06; this network's is tens.
                assert check.verdict[label] == "overdispersed"
                assert check.p_value[label] < 0.001
            else:
                assert check.verdict[label] == "ok"
                assert check.p_value[label] > 0.05
