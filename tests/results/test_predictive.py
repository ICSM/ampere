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
import xarray
from test_joint_pointwise import _problem as joint_problem

matplotlib.use("Agg")

from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    HierarchicalPrior,
    IndependentNoise,
    JointGaussianProcessNoise,
    Likelihood,
    Matern32,
    Model,
    Parameter,
    Population,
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
from ampere.results import predictive as predictive_module
from ampere.results.predictive import (
    EXCESS_REFERENCE_SIZE,
    excess_reference,
    validate_predictive_inputs,
)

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


class TestThePositionOfTheExcess:
    """W8.25: ``excess_tail``, the excess against simulated exact posteriors.

    The rates over 2000 data sets per cell are in ``diagnostics.md`` §11; these
    rows pin a few of them. Every draw is seeded; under a new random stream a
    correct check would break each bound with a probability of at most about 1 in
    1000, which is the level of the KS tests.
    """

    @staticmethod
    def _regressions(k: int, n: int, seeds: int) -> np.ndarray:
        """Excesses of explicit regressions with a flat prior: no chi-square is assumed."""
        excesses = np.empty(seeds)
        for seed in range(seeds):
            rng = np.random.default_rng([25, k, n, seed])
            design = rng.normal(size=(60, k))
            data = design @ np.ones(k) + SIGMA * rng.normal(size=60)
            covariance = np.linalg.inv(design.T @ design) * SIGMA**2
            mean = covariance @ design.T @ data / SIGMA**2
            thetas = rng.multivariate_normal(mean, covariance, size=n)
            d_obs = np.sum((data - thetas @ design.T) ** 2, axis=1) / SIGMA**2
            excesses[seed] = d_obs.mean() - d_obs.min()
        return excesses

    @pytest.mark.parametrize(("k", "n"), [(1, 500), (5, 100), (16, 500)])
    def test_the_reference_is_the_distribution_of_exact_posteriors(self, k: int, n: int) -> None:
        reference = excess_reference(k, n)
        assert len(reference) == EXCESS_REFERENCE_SIZE
        excesses = self._regressions(k, n, 400)
        assert st.ks_2samp(excesses, reference).pvalue > 0.001
        # 4 expected above the 1 % point; more than 12 has probability 4e-4.
        assert np.sum(excesses >= np.quantile(reference, 0.99)) <= 12

    def test_the_reference_is_fixed_by_the_counts(self) -> None:
        again = predictive_module._simulated_reference.__wrapped__(5, 200, EXCESS_REFERENCE_SIZE)
        np.testing.assert_array_equal(again, excess_reference(5, 200))
        assert np.all(np.diff(again) >= 0.0)
        # The averages the documentation quotes for 500 draws, to its rounding.
        for k, mean in ((5, 4.8), (16, 12.0), (50, 25.0)):
            assert excess_reference(k, 500).mean() == pytest.approx(mean, abs=0.2)

    @pytest.mark.parametrize(
        ("counts", "name"),
        [((0, 100), "n_free"), ((5, 0), "n_draws"), ((5, 99.5), "n_draws"), ((5, 100, -1), "size")],
    )
    def test_a_count_that_is_none_is_refused_by_name(self, counts: Any, name: str) -> None:
        with pytest.raises(ResultsError, match=f"{name} must be a positive integer"):
            excess_reference(*counts)

    @pytest.mark.parametrize("ratio", [6.0, 23.0])
    def test_too_wide_is_in_the_tail_and_the_verdict_is_untouched(self, ratio: float) -> None:
        for seed in range(5):
            problem, run = exact_run(100, 1, seed, inflate=ratio**2)
            check = predictive_check(run, problem, draws=200)
            assert check.excess_tail["total"] == 1.0 / (EXCESS_REFERENCE_SIZE + 1)
            assert check.excess_tail["default"] == check.excess_tail["total"]
            assert check.excess["total"] > 10.0 * check.excess_expected
            # The switch is off: the verdict is the p-value's alone.
            assert check.verdict["total"] == (
                "overdispersed" if check.p_value["total"] < 0.01 else "ok"
            )

    def test_the_exact_posterior_is_not(self) -> None:
        tails = []
        for seed in range(40):
            problem, run = exact_run(100, 5, seed)
            tails.append(predictive_check(run, problem, draws=200).excess_tail["total"])
        # Binomial(40, 0.01): more than 4 has probability 6e-5.
        assert np.sum(np.array(tails) <= 0.01) <= 4
        assert np.median(tails) > 0.2

    def test_an_exact_curved_posterior_can_be_in_the_tail_too(self) -> None:
        """Why there is no verdict: a free noise scale, 10 data, sampled exactly.

        The conjugate posterior of a mean and a noise scale under the flat prior
        on both (the scale's logarithm): inverse-chi-square, then normal.
        """
        flagged = 0
        for seed in range(40):
            rng = np.random.default_rng([26, seed])
            data = rng.normal(size=10)
            squares = np.sum((data - data.mean()) ** 2)
            variance = squares / rng.chisquare(9, size=2000)
            centre = data.mean() + np.sqrt(variance / 10) * rng.normal(size=2000)
            d_obs = 10 * np.log(variance) + (squares + 10 * (centre - data.mean()) ** 2) / variance
            excess = float(d_obs.mean() - d_obs.min())
            flagged += predictive_module._excess_tail(excess, 2, 2000, 2000.0) <= 0.01
        # Measured 0.98 over 1000 data sets.
        assert flagged >= 30

    def test_the_verdict_behind_the_switch(self, monkeypatch: pytest.MonkeyPatch) -> None:
        assert predictive_module._EXCESS_VERDICT is False
        problem, broad = exact_run(100, 1, 0, inflate=36.0)
        assert predictive_check(broad, problem, draws=200).verdict["total"] == "ok"
        monkeypatch.setattr(predictive_module, "_EXCESS_VERDICT", True)
        check = predictive_check(broad, problem, draws=200)
        assert check.verdict["total"] == predictive_module._EXCESS_WORD
        # Never a dataset's own entry, never over the p-value's, never from a NaN.
        assert check.verdict["default"] == "ok"
        for verdict, tail in (("overdispersed", 1e-4), ("inapplicable", 1e-4)):
            assert predictive_module._with_excess_verdict(verdict, tail) == verdict
        assert predictive_module._with_excess_verdict("ok", np.nan) == "ok"

    def test_only_the_total_has_a_position_when_there_are_several(self) -> None:
        rng = np.random.default_rng(1)
        design = rng.normal(size=(20, 2))
        datasets = [
            Dataset(spectrum(design @ np.ones(2) + SIGMA * rng.normal(size=20)), label=label)
            for label in ("a", "b")
        ]
        problem = FittingProblem(Linear(design), datasets, seed=1)
        run = run_of(problem, np.ones((120, 2)) + 0.05 * rng.normal(size=(120, 2)))
        check = predictive_check(run, problem, draws=120)
        assert np.isnan(check.excess_tail["a"]) and np.isnan(check.excess_tail["b"])
        # The total's is the total's own excess, not a dataset's, against both counts.
        assert check.excess_tail["total"] == predictive_module._excess_tail(
            check.excess["total"], 2, 120, check.n_effective
        )
        assert len({check.excess[label] for label in ("a", "b", "total")}) == 3

    def test_correlated_draws_are_worth_fewer(self) -> None:
        problem, mean, covariance = linear(40, 1, 3)
        rng = np.random.default_rng(3)
        walk = np.empty(4000)
        walk[0] = rng.normal()
        for i in range(1, len(walk)):
            walk[i] = 0.9 * walk[i - 1] + np.sqrt(1 - 0.81) * rng.normal()
        # 5 % too wide: far out for 4000 independent draws, less so for what these are worth.
        run = run_of(problem, mean + 1.05 * np.sqrt(covariance[0, 0]) * walk[:, None])
        # D is quadratic in the walk: its autocorrelation time is 1.81/0.19 = 9.5.
        every = predictive_check(run, problem, draws=4000)
        # Bounds beyond every one of 20 000 such walks (149 to 706, and 87 to 162).
        assert 120 < every.n_effective < 900
        # 200 taken at random from the 4000 are nearly independent of each other.
        some = predictive_check(run, problem, draws=200)
        assert 70 < some.n_effective < 180
        # The larger of the two tails: here the effective number's, strictly.
        excess = every.excess["total"]
        raw = predictive_module._excess_tail(excess, 1, 4000, 4000.0)
        effective = round(every.n_effective)
        assert every.excess_tail["total"] > raw
        assert every.excess_tail["total"] == predictive_module._excess_tail(
            excess, 1, effective, float(effective)
        )
        # The expected value is for the draws used, not for what they are worth.
        assert every.excess_expected == excess_reference(1, 4000).mean()
        assert every.excess_expected != excess_reference(1, effective).mean()
        assert "4000 draws are correlated or repeated" in every.excess_note

    def test_a_latent_process_and_a_population_are_inapplicable_by_name(self) -> None:
        # Imported here: at module level pytest would collect that class again.
        from test_results import TestArrayValuedParameters

        class Slope(Model):
            def __init__(self, prior: Any) -> None:
                self.register_buffer("grid", np.arange(1.0, 21.0), unit=u.um)
                self.register_parameter(Parameter("slope", prior))

            def evaluate(self, **values: Any) -> Spectrum:
                ctx = self.context(values)
                return Spectrum(ctx["grid"] * u.um, ctx["slope"] * ctx["grid"] * u.Jy)

        rng = np.random.default_rng(2)
        observed = spectrum(np.arange(1.0, 21.0) + SIGMA * rng.normal(size=20))
        population = Population(
            "objects",
            members=[Parameter("slope", HierarchicalPrior("norm", {"loc": "mu"}))],
            hyperpriors=[Parameter("mu", st.norm(1.0, 1.0))],
            over=["model"],
        )
        hierarchical = FittingProblem(
            Slope(st.norm(0.0, 1.0)), [Dataset(observed)], populations=[population], seed=1
        )

        class Hyper(Slope):
            def __init__(self) -> None:
                self.register_parameter(Parameter("mu", st.norm(1.0, 1.0)))
                super().__init__(HierarchicalPrior("norm", {"loc": "mu"}))

        plain = FittingProblem(Hyper(), [Dataset(observed)], seed=1)
        assert not plain.populations
        latent = TestArrayValuedParameters.latent_problem()
        for problem, reason in (
            (hierarchical, "the population 'objects'"),
            (plain, "the hierarchical prior of 'model.slope'"),
            (latent, "the latent Gaussian process of dataset 'counts'"),
        ):
            thetas = 1.0 + 0.01 * rng.normal(size=(100, problem.free_size))
            run = run_of(problem, thetas)
            check = predictive_check(run, problem, draws=100)
            assert check.excess_note.startswith("inapplicable: ")
            assert reason in check.excess_note
            assert np.all(np.isnan(list(check.excess_tail.values())))
            assert np.isnan(check.excess_expected)
            assert "(see excess_note)" in repr(check)
            assert np.isfinite(check.excess["total"])
            assert run["calibration"].attrs["ampere_predictive_excess_note"] == check.excess_note

    @staticmethod
    def _flat(likelihood: Any = None, prior: Any = None, scale: float = 0.02) -> Any:
        """A slope over 20 points with a flat prior, and draws round its best fit."""
        rng = np.random.default_rng(6)
        grid = np.arange(1.0, 21.0)
        observed = spectrum(grid + SIGMA * rng.normal(size=20))
        dataset = (
            Dataset(observed) if likelihood is None else Dataset(observed, likelihood=likelihood)
        )
        prior = st.uniform(-50.0, 100.0) if prior is None else prior
        problem = FittingProblem(Linear(grid[:, None], prior=prior), [dataset], seed=1)
        thetas = np.empty((200, problem.free_size))
        start = 0
        for parameter in problem.parameters:
            if parameter.is_free:
                centre = 1.0 if parameter.name.startswith("model") else 2.0
                thetas[:, start] = centre + scale * rng.normal(size=200)
                start += 1
        return problem, thetas

    def test_a_flat_prior_and_fixed_noise_have_no_note(self) -> None:
        problem, thetas = self._flat()
        check = predictive_check(run_of(problem, thetas), problem, draws=200)
        assert check.excess_note == ""
        assert "excess_note" not in repr(check)
        assert np.isfinite(check.excess_tail["total"])

    @pytest.mark.parametrize(
        ("noise", "names"),
        [
            (
                GaussianProcessNoise(Matern32(st.uniform(0.0, 100.0), st.uniform(0.0, 100.0))),
                ("default.likelihood.amplitude", "default.likelihood.length_scale"),
            ),
            (IndependentNoise(scale=st.uniform(0.0, 100.0)), ("default.likelihood.scale",)),
        ],
    )
    def test_free_noise_parameters_are_a_caution(self, noise: Any, names: Any) -> None:
        """A marginal GP's posterior is not Gaussian: see the table in diagnostics.md."""
        problem, thetas = self._flat(Likelihood(GaussianFamily(), noise))
        run = run_of(problem, thetas)
        check = predictive_check(run, problem, draws=200)
        assert check.excess_note.startswith("caution: ")
        assert "free noise parameters of dataset 'default'" in check.excess_note
        assert all(name in check.excess_note for name in names)
        # The priors are wide and the draws independent: no other reason is given.
        assert "prior" not in check.excess_note and "correlated" not in check.excess_note
        # A caution keeps the tail, and is where the number is read.
        assert np.isfinite(check.excess_tail["total"]) and np.isfinite(check.excess_expected)
        assert "see excess_note" in repr(check)
        assert run["calibration"].attrs["ampere_predictive_excess_note"] == check.excess_note

    def test_fixed_noise_parameters_are_not(self) -> None:
        noise = GaussianProcessNoise(Matern32(0.5, 3.0))
        problem, thetas = self._flat(Likelihood(GaussianFamily(), noise))
        assert predictive_check(run_of(problem, thetas), problem, draws=200).excess_note == ""

    def test_a_joint_noise_group_with_free_parameters_is_named(self) -> None:
        fixed = joint_problem()
        noise = JointGaussianProcessNoise(
            Matern32(st.uniform(0.0, 100.0), 180.0, axes=("time",)),
            datasets=("ra", "dec"),
            coupling=fixed.datasets.joint["astrom"].coupling,
        )
        free = FittingProblem(
            fixed.models["model"],
            DatasetCollection(dict(fixed.datasets.items()), joint={"astrom": noise}),
            seed=1,
        )
        assert predictive_module._free_noise(fixed) == []
        assert predictive_module._free_noise(free) == [
            "joint noise group 'astrom' (astrom.amplitude)"
        ]

    @pytest.mark.parametrize(("ratio", "noted"), [(3.0, True), (9.0, True), (12.0, False)])
    def test_a_prior_not_wide_beside_the_posterior_is_a_caution(
        self, ratio: float, noted: bool
    ) -> None:
        """EXCESS_PRIOR_RATIO is 10; the standard deviation of 200 draws is good to 5 %."""
        problem, thetas = self._flat(prior=st.norm(1.0, 0.02 * ratio))
        note = predictive_check(run_of(problem, thetas), problem, draws=200).excess_note
        assert ("a prior less than 10 times as wide as the posterior for model.w" in note) == noted
        # A prior without a standard deviation has nothing to compare.
        problem, thetas = self._flat(prior=st.cauchy(1.0, 0.02))
        assert predictive_check(run_of(problem, thetas), problem, draws=200).excess_note == ""

    def test_a_markov_chain_is_a_caution(self) -> None:
        problem, thetas = self._flat()
        run = run_of(problem, thetas)
        run.attrs["ampere_engine"] = "emcee"
        check = predictive_check(run, problem, draws=200)
        assert "the correlated draws of a Markov chain" in check.excess_note
        assert np.isfinite(check.excess_tail["total"])
        # An approximation's draws are independent, whatever the engine is called.
        run.attrs["ampere_approximation"] = "variational"
        assert predictive_check(run, problem, draws=200).excess_note == ""

    def test_few_draws_or_a_stuck_chain_withhold_the_tail(self) -> None:
        problem, thetas = self._flat()
        run = run_of(problem, thetas)
        with pytest.warns(ResultsWarning, match="99 usable draw"):
            check = predictive_check(run, problem, draws=99)
        assert check.excess_note == "withheld: 99 usable draw(s), fewer than 100"
        assert np.all(np.isnan(list(check.excess_tail.values())))
        assert np.isfinite(check.excess_expected)
        # Four chains of 50, one of them stuck twenty standard deviations out.
        thetas[150:] = 1.4
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ResultsWarning)
            stuck = emit(
                problem,
                thetas.reshape(4, 50, 1),
                [[problem.evaluate(t) for t in chain] for chain in thetas.reshape(4, 50, 1)],
                engine="emcee",
            )
        check = predictive_check(stuck, problem, draws=200)
        assert check.n_effective < predictive_module.EXCESS_MIN_EFFECTIVE_DRAWS
        assert "withheld: the draws are worth only" in check.excess_note
        # Reasons of different kinds share the note.
        assert "; caution: " in check.excess_note
        assert np.all(np.isnan(list(check.excess_tail.values())))

    def test_it_is_stored_and_drawn(self, tmp_path: Any) -> None:
        problem, run = exact_run(32, 2, 4)
        check = predictive_check(run, problem, draws=200)
        beside = f"expected {check.excess_expected:.3g}, tail {check.excess_tail['total']:.2g}"
        assert f"excess={check.excess['total']:.3g} ({beside})" in repr(check)
        path = tmp_path / "run.nc"
        to_netcdf(run, path)
        stored = from_netcdf(path)["calibration"].dataset
        assert float(stored["predictive_excess_tail"].values[-1]) == check.excess_tail["total"]
        assert float(stored.attrs["ampere_predictive_effective_draws"]) == check.n_effective
        assert float(stored.attrs["ampere_predictive_excess_expected"]) == check.excess_expected
        assert stored.attrs["ampere_predictive_excess_note"] == ""
        description = stored["predictive_excess_tail"].attrs["description"]
        for case in ("flat prior", "informative", "noise parameters", "Markov chain"):
            assert case in description
        metadata = figure_metadata(plot_predictive_check(run))
        assert metadata["total.predictive_excess_tail"] == f"{check.excess_tail['total']:.6g}"
        # A check stored before the position existed is still drawn.
        run["calibration"] = xarray.DataTree(
            run["calibration"].to_dataset().drop_vars("predictive_excess_tail")
        )
        assert "total.predictive_excess_tail" not in figure_metadata(plot_predictive_check(run))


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
        # W8.25: the excess is far above the expected one for both, and rightly. Along
        # the exact posterior's two principal directions the first network is about
        # 880 and 1140 times too wide, the second 1.17 and 1.80 times: they differ in
        # degree, not in kind, and p's "ok" misses the second.
        ratio = check.excess["total"] / check.excess_expected
        if flagged:
            assert check.excess_tail["total"] <= 0.01
            assert ratio > 1000.0
        else:
            # Measured 3.0; it depends on the training, so only the order is pinned.
            assert ratio < 100.0
        for label in ("a", "b", "total"):
            if flagged:
                # The exact posterior's sd is about 0.06; this network's is tens.
                assert check.verdict[label] == "overdispersed"
                assert check.p_value[label] < 0.001
            else:
                assert check.verdict[label] == "ok"
                assert check.p_value[label] > 0.05
