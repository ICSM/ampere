"""``FixedCovarianceNoise`` (**W8.16**): refusals, provenance, and the Student-t's statistics.

The densities against ``scipy`` and the cross-backend rows are in
``tests/conformance/test_fixed_covariance.py``; here are the parts that need
one implementation only.
"""

from __future__ import annotations

import pickle
import re
import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.integrate
import scipy.stats as st

from ampere.backends.reference import PowerLaw
from ampere.core import (
    Censoring,
    ComplexGaussianFamily,
    Dataset,
    DenseGP,
    FittingProblem,
    FixedCovarianceNoise,
    GaussianFamily,
    GaussianProcessNoise,
    IndependentNoise,
    Instrument,
    JointGaussianProcessNoise,
    Likelihood,
    LikelihoodError,
    Matern32,
    Model,
    Parameter,
    PhotometricPoints,
    PoissonFamily,
    QuasisepGP,
    RotationCoupling,
    Spectrum,
    StudentTFamily,
    VisibilitySet,
)
from ampere.core.fixed_covariance import _log_gamma_ratio
from ampere.inference import EngineError, warm_start_gp
from ampere.results.provenance import describe_likelihood, hash_container

COVARIANCE = np.array([[0.04, 0.03, 0.01], [0.03, 0.05, 0.02], [0.01, 0.02, 0.03]])
RESIDUAL = np.array([0.1, -0.2, 0.15])


def pair(
    residual: np.ndarray = RESIDUAL, sigma: float | np.ndarray | None = None
) -> tuple[Spectrum, Spectrum]:
    size = residual.size
    error = None if sigma is None else np.broadcast_to(sigma, size) * u.Jy
    observed = Spectrum(
        np.arange(1.0, size + 1.0) * u.um, (1.0 + residual) * u.Jy, uncertainty=error
    )
    return observed.with_values(np.ones(size)), observed


def score(noise, residual=RESIDUAL, sigma=None) -> float:
    predicted, observed = pair(residual, sigma)
    likelihood = Likelihood(GaussianFamily(), noise)
    likelihood.check_alignment(predicted, observed)
    return likelihood.log_prob(predicted, observed)


def fixed_noise(matrix, **declaration) -> FixedCovarianceNoise:
    """The component with its matrix in Jy**2, the unit of every container here."""
    given = [m * u.Jy**2 for m in matrix] if isinstance(matrix, list) else matrix * u.Jy**2
    return FixedCovarianceNoise(given, **declaration)


class UnitlessModel(Model):
    """A flat spectrum whose values carry no unit."""

    def __init__(self) -> None:
        self.register_parameter(Parameter("level", st.norm(1.0, 0.1)))

    def evaluate(self, **values: Any) -> Spectrum:
        return Spectrum([1.0, 2.0, 3.0] * u.um, np.full(3, self.context(values)["level"]))


class TestRefusedMatrices:
    @pytest.mark.parametrize(
        ("matrix", "message"),
        [
            ([[1.0, 0.5], [0.4, 1.0]], "is not symmetric"),
            ([[1.0, 2.0], [2.0, 1.0]], "not positive semi-definite"),
            ([[-1.0]], "not positive semi-definite"),
            ([[1.0, 0.0]], r"has shape \(1, 2\)"),
            ([1.0, 1.0], r"has shape \(2,\)"),
            ([[1.0, np.nan], [np.nan, 1.0]], "non-finite"),
            ([[1.0, 1.0j], [-1.0j, 1.0]], "a covariance is real"),
            ([np.eye(2), np.ones((2, 3))], r"block 1 has shape \(2, 3\)"),
        ],
    )
    def test_by_name(self, matrix, message) -> None:
        with pytest.raises(LikelihoodError, match=message):
            FixedCovarianceNoise(matrix)

    def test_the_wrong_number_of_samples(self) -> None:
        with pytest.raises(LikelihoodError, match="covers 2 samples but the observed Spectrum has"):
            score(fixed_noise(np.eye(2)))

    def test_the_wrong_unit(self) -> None:
        with pytest.warns(UserWarning, match="has no unit"):
            plain = score(FixedCovarianceNoise(COVARIANCE))
        assert score(FixedCovarianceNoise(COVARIANCE * u.Jy**2)) == plain
        with pytest.raises(LikelihoodError, match="covariance is in mJy2"):
            score(FixedCovarianceNoise((COVARIANCE * u.Jy**2).to(u.mJy**2)))

    @pytest.mark.parametrize("route", ["check_covers", "alone", "with a GP", "problem"])
    @pytest.mark.parametrize(
        ("unit", "named"), [(u.Jy**2, "Jy2"), (u.dimensionless_unscaled, "dimensionless")]
    )
    def test_a_unit_on_the_matrix_only(self, route, unit, named) -> None:
        """Refused by name, saying what to do; it was a bare ``TypeError``."""
        observed = Spectrum([1.0, 2.0, 3.0] * u.um, 1.0 + RESIDUAL)
        noise = FixedCovarianceNoise(COVARIANCE * unit)
        message = rf"covariance is in {named} but the observed Spectrum has no unit.*matrix\.value"
        if route == "with a GP":
            noise = noise + GaussianProcessNoise(Matern32(0.1, 1.0))
        with pytest.raises(LikelihoodError, match=message):
            if route == "check_covers":
                noise.check_covers(GaussianFamily(), observed)
                return
            likelihood = Likelihood(GaussianFamily(), noise)
            if route == "problem":
                instrument = Instrument((), input_kind=Spectrum, label="s")
                dataset = Dataset(observed, instrument, likelihood, label="s")
                FittingProblem(UnitlessModel(), [dataset], seed=1)
            else:
                likelihood.check_alignment(observed, observed)

    def test_a_unit_on_the_container_only(self) -> None:
        """The converse is not refused: the matrix is read in the container's unit."""
        with pytest.warns(UserWarning, match="has no unit"):
            FixedCovarianceNoise(COVARIANCE).check_covers(GaussianFamily(), pair()[1])

    def test_no_unit_on_either(self) -> None:
        """What the refusal offers instead of giving the values a unit."""
        observed = Spectrum([1.0, 2.0, 3.0] * u.um, 1.0 + RESIDUAL)
        noise = FixedCovarianceNoise((COVARIANCE * u.Jy**2).value)
        likelihood = Likelihood(GaussianFamily(), noise)
        predicted = observed.with_values(np.ones(3))
        likelihood.check_alignment(predicted, observed)
        assert likelihood.log_prob(predicted, observed) == score(fixed_noise(COVARIANCE))

    def test_a_singular_matrix_needs_something_beside_it(self) -> None:
        """Positive *semi*-definite is a covariance, but not a density on its own."""
        common = np.full((3, 3), 0.04)
        noise = fixed_noise(common)
        with pytest.raises(LikelihoodError, match="singular over the 3 retained samples"):
            score(noise)
        expected = st.multivariate_normal(np.zeros(3), common + 0.01 * np.eye(3)).logpdf(RESIDUAL)
        assert score(noise, sigma=0.1) == pytest.approx(expected, abs=1e-12)


class TestRefusedCompositions:
    def test_a_reordered_photometric_table(self) -> None:
        """Photometry aligns by filter name, and a matrix has no names to follow."""
        observed = PhotometricPoints(["b", "a"], [2.0, 1.0] * u.um, [5.0, 4.0] * u.Jy)
        predicted = PhotometricPoints(["a", "b"], [1.0, 2.0] * u.um, [4.0, 5.0] * u.Jy)
        likelihood = Likelihood(GaussianFamily(), fixed_noise(np.diag([1.0, 2.0])))
        with pytest.raises(LikelihoodError, match="aligned row by row with the observed container"):
            likelihood.check_alignment(predicted, observed)
        likelihood.check_alignment(predicted, predicted)

    def test_what_it_cannot_be_added_to(self) -> None:
        fixed = fixed_noise(COVARIANCE)
        gp = GaussianProcessNoise(Matern32(0.1, 1.0))
        with pytest.raises(LikelihoodError, match="add the matrices"):
            fixed + fixed
        with pytest.raises(LikelihoodError, match="add the matrices"):
            fixed + (fixed + gp)
        with pytest.raises(LikelihoodError, match="already in the sum"):
            fixed + IndependentNoise(jitter=0.1)
        joint = JointGaussianProcessNoise(
            Matern32(1.0, 1.0), datasets=("a", "b"), coupling=RotationCoupling(0.3, 0.0, 0.1)
        )
        for add in (lambda: fixed + joint, lambda: joint + fixed):
            with pytest.raises(LikelihoodError, match="got JointGaussianProcessNoise"):
                add()
        with pytest.raises(LikelihoodError, match="QuasisepGP cannot add a FixedCovarianceNoise"):
            fixed + GaussianProcessNoise(Matern32(0.1, 1.0), QuasisepGP())
        blocks = fixed_noise(
            [COVARIANCE[:2, :2], COVARIANCE[2:, 2:]], family="student_t", n_realisations=20
        )
        for add in (lambda: blocks + gp, lambda: gp + blocks):
            with pytest.raises(LikelihoodError, match="with 2 blocks cannot be summed with"):
                add()

    def test_a_family_whose_error_is_not_gaussian(self) -> None:
        with pytest.raises(LikelihoodError, match="latent-variable model"):
            Likelihood(StudentTFamily(), fixed_noise(COVARIANCE))
        counts = Spectrum([1.0, 2.0, 3.0] * u.um, [4.0, 7.0, 2.0])
        with pytest.raises(LikelihoodError, match="the poisson family's error is not Gaussian"):
            Likelihood(PoissonFamily(), fixed_noise(COVARIANCE)).check_alignment(counts, counts)

    def test_an_estimate_on_complex_data(self) -> None:
        """The circular pair shares one covariance, so its two halves are not independent."""
        grid = np.arange(1.0, 4.0)
        data = VisibilitySet(grid, grid, grid * u.um, (RESIDUAL + 1.0j) * u.Jy)
        noise = fixed_noise(COVARIANCE, family="student_t", n_realisations=20)
        for refused in (noise, noise + GaussianProcessNoise(Matern32(0.1, 1.0, axes=("u", "v")))):
            with pytest.raises(LikelihoodError, match="is for real data"):
                likelihood = Likelihood(ComplexGaussianFamily(), refused)
                likelihood.check_alignment(data, data)
                likelihood.log_prob(data, data)

    def test_the_gp_warm_start(self) -> None:
        """It fits a kernel to residuals through a solver that has no matrix."""
        noise = fixed_noise(COVARIANCE) + GaussianProcessNoise(
            Matern32(st.loguniform(0.01, 1.0), st.loguniform(0.1, 10.0))
        )
        _, observed = pair()
        model = PowerLaw(np.arange(1.0, 4.0), norm=st.norm(1.0, 0.1), index=0.0)
        dataset = Dataset(
            observed,
            Instrument((), input_kind=Spectrum, label="s"),
            Likelihood(GaussianFamily(), noise),
            label="s",
        )
        problem = FittingProblem(model, [dataset], seed=1)
        with pytest.raises(EngineError, match="adds a FixedCovarianceNoise to its GP"):
            warm_start_gp(problem)

    def test_a_limit(self) -> None:
        predicted, observed = pair()
        likelihood = Likelihood(
            GaussianFamily(),
            fixed_noise(COVARIANCE),
            censoring=Censoring.upper_limits([False, True, False]),
        )
        with pytest.raises(LikelihoodError, match="censoring declaration on correlated noise"):
            likelihood.check_alignment(predicted, observed)

    def test_the_family_and_its_sample_size_go_together(self) -> None:
        for declaration in ({"family": "student_t"}, {"n_realisations": 20}):
            with pytest.raises(LikelihoodError, match="takes n_realisations with"):
                fixed_noise(COVARIANCE, **declaration)
        with pytest.raises(LikelihoodError, match="family is one of"):
            fixed_noise(COVARIANCE, family="cauchy")

    def test_too_few_realisations(self) -> None:
        def noise(count: int) -> FixedCovarianceNoise:
            return fixed_noise(COVARIANCE, family="student_t", n_realisations=count)

        with pytest.raises(LikelihoodError, match="more realisations than samples"):
            score(noise(3))
        assert np.isfinite(score(noise(4)))
        gp = GaussianProcessNoise(Matern32(0.1, 1.0))
        with pytest.raises(LikelihoodError, match="more realisations than samples"):
            score(noise(3) + gp)
        for beside in (noise(4), noise(4) + gp):  # the exact sum needs no moment to exist
            assert np.isfinite(score(beside, sigma=0.1))


class TestRowOrder:
    """``from_unsorted`` moves the samples and cannot move the matrix."""

    GRID = np.array([3.0, 1.0, 2.0])

    def observed(self, **extra) -> Spectrum:
        return Spectrum.from_unsorted(self.GRID * u.um, (1.0 + RESIDUAL) * u.Jy, **extra)

    @staticmethod
    def score(noise, observed) -> float:
        predicted = observed.with_values(np.ones(3))
        likelihood = Likelihood(GaussianFamily(), noise)
        likelihood.check_alignment(predicted, observed)
        return likelihood.log_prob(predicted, observed)

    def test_a_sorted_container_is_refused(self) -> None:
        observed = self.observed()
        gp = GaussianProcessNoise(Matern32(0.1, 1.0))
        for container in (
            observed,
            observed.with_values(observed.values, mask=[False] * 3),
            observed.with_values(observed.values * 1e3).to_unit(u.mJy),
            pickle.loads(pickle.dumps(observed)),
        ):
            fixed = FixedCovarianceNoise(COVARIANCE * container.unit**2)
            for noise in (fixed, fixed + gp):
                with pytest.raises(LikelihoodError, match="sorted its samples when it was built"):
                    self.score(noise, container)

    def test_the_matrix_sorted_with_it_gives_the_right_density(self) -> None:
        observed = self.observed()
        order = observed.meta["sort_order"]
        assert order == [1, 2, 0]
        matrix = COVARIANCE[np.ix_(order, order)]
        got = self.score(fixed_noise(matrix, order=order), observed)
        in_file_order = st.multivariate_normal(np.zeros(3), COVARIANCE).logpdf(RESIDUAL)
        assert in_file_order == pytest.approx(-0.37038, abs=1e-5)
        assert got == pytest.approx(in_file_order, abs=1e-12)
        by_hand = Spectrum(self.GRID[order] * u.um, (1.0 + RESIDUAL)[order] * u.Jy)
        assert got == self.score(fixed_noise(matrix), by_hand)

    def test_the_wrong_order_is_refused(self) -> None:
        with pytest.raises(LikelihoodError, match="by a permutation that is not the order"):
            self.score(fixed_noise(COVARIANCE, order=[2, 0, 1]), self.observed())
        with pytest.raises(LikelihoodError, match="records no reordering"):
            score(fixed_noise(COVARIANCE, order=[1, 2, 0]))
        assert score(fixed_noise(COVARIANCE, order=[0, 1, 2])) == score(fixed_noise(COVARIANCE))
        for order in ([0, 1], [0, 0, 1], [1, 2, 3], [[0, 1, 2]]):
            with pytest.raises(LikelihoodError, match="the integers 0 to 2, each once"):
                fixed_noise(COVARIANCE, order=order)

    def test_the_record_moves_no_hash(self) -> None:
        order = [1, 2, 0]
        by_hand = Spectrum(self.GRID[order] * u.um, (1.0 + RESIDUAL)[order] * u.Jy)
        assert hash_container(self.observed()) == hash_container(by_hand)


class TestTheDoubleCount:
    def test_error_bars_that_repeat_the_diagonal_are_warned_about(self) -> None:
        with pytest.warns(UserWarning, match=r"ampere\.FixedCovarianceNoise: .*counted twice"):
            score(fixed_noise(COVARIANCE), sigma=np.sqrt(np.diag(COVARIANCE)))

    def test_an_independent_error_is_not(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            score(fixed_noise(COVARIANCE), sigma=0.1)


class TestTheUnitlessMatrix:
    """Plain numbers on a container with a unit are read in it, and said to be."""

    MESSAGE = r"ampere\.FixedCovarianceNoise: the covariance matrix has no unit"

    @staticmethod
    def evaluate(noise, *observed: Spectrum) -> list[str]:
        """Every warning from checking and scoring each container, unfiltered."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            likelihood = Likelihood(GaussianFamily(), noise)
            for container in observed:
                predicted = container.with_values(np.ones(3))
                likelihood.check_alignment(predicted, container)
                for _ in range(3):
                    likelihood.log_prob(predicted, container)
        return [str(w.message) for w in caught if w.category is UserWarning]

    @pytest.mark.parametrize("gp", [False, True])
    def test_plain_numbers_are_warned_about_once(self, gp) -> None:
        noise = FixedCovarianceNoise(COVARIANCE)
        if gp:
            noise = noise + GaussianProcessNoise(Matern32(0.1, 1.0))
        (message,) = self.evaluate(noise, pair()[1])
        assert re.match(self.MESSAGE, message)
        assert "(Jy)**2" in message

    def test_scoring_alone_warns(self) -> None:
        predicted, observed = pair()
        likelihood = Likelihood(GaussianFamily(), FixedCovarianceNoise(COVARIANCE))
        with pytest.warns(UserWarning, match=self.MESSAGE):
            likelihood.log_prob(predicted, observed)

    def test_converting_the_container_afterwards(self) -> None:
        observed = pair()[1]
        converted = observed.to_unit(u.mJy)
        first, second = self.evaluate(FixedCovarianceNoise(COVARIANCE), observed, converted)
        assert "matrix * u.Jy**2" in first
        assert "squared" in first
        assert "squared" in second

    def test_each_new_unit_is_warned_about_once(self) -> None:
        noise = FixedCovarianceNoise(COVARIANCE)
        observed = pair()[1]
        converted = observed.to_unit(u.mJy)
        (first,) = self.evaluate(noise, observed)
        assert "(Jy)**2" in first
        assert "earlier" not in first
        (second,) = self.evaluate(noise, converted)
        assert "being read as (mJy)**2" in second
        assert "earlier read as being in (Jy)**2" in second
        assert not self.evaluate(noise, converted, observed)

    def test_a_quantity_is_not_warned_about(self) -> None:
        assert not self.evaluate(FixedCovarianceNoise(COVARIANCE * u.Jy**2), pair()[1])

    @pytest.mark.parametrize("unit", [None, u.dimensionless_unscaled])
    def test_a_container_without_a_unit_is_not_warned_about(self, unit) -> None:
        flux = 1.0 + RESIDUAL
        observed = Spectrum([1.0, 2.0, 3.0] * u.um, flux if unit is None else flux * unit)
        assert not self.evaluate(FixedCovarianceNoise(COVARIANCE), observed)


class TestTheDeclaration:
    def test_the_spec_and_the_fingerprint(self) -> None:
        def described(noise) -> dict:
            return describe_likelihood(Likelihood(GaussianFamily(), noise))

        fixed = fixed_noise(COVARIANCE)
        spec = described(fixed)
        assert spec["fixed_covariance"] == {
            "blocks": [3],
            "family": "gaussian",
            "n_realisations": None,
        }
        moved = described(fixed_noise(COVARIANCE * 1.01))
        assert spec["buffers"]["noise"] != moved["buffers"]["noise"]
        gp = GaussianProcessNoise(Matern32(0.1, 1.0))
        assert "fixed_covariance" not in described(gp)
        combined = described(fixed + gp)
        assert combined["noise"] == "GaussianProcessNoise"
        assert combined["solver"] == described(gp)["solver"]
        assert combined["buffers"]["noise"] == spec["buffers"]["noise"]

    def test_it_has_no_parameters(self) -> None:
        assert not list(fixed_noise(COVARIANCE).parameters)


class TestTheGPBesideIt:
    def test_the_conditioned_mean_treats_the_matrix_as_noise(self) -> None:
        predicted, observed = pair()
        kernel = Matern32(0.3, 1.0)
        noise = fixed_noise(COVARIANCE) + GaussianProcessNoise(kernel, DenseGP())
        found = Likelihood(GaussianFamily(), noise).conditional(predicted, observed)
        points = np.arange(1.0, 4.0)[:, None]
        prior = kernel.matrix(points, points, kernel.resolve(None))
        gain = prior @ np.linalg.inv(prior + COVARIANCE)
        assert found.mean == pytest.approx(gain @ RESIDUAL, abs=1e-12)
        assert found.variance == pytest.approx(np.diag(prior - gain @ prior), abs=1e-12)

    def test_the_matrix_alone_has_no_process(self) -> None:
        likelihood = Likelihood(GaussianFamily(), fixed_noise(COVARIANCE))
        with pytest.raises(LikelihoodError, match="has no process to condition"):
            likelihood.conditional(*pair())


class TestLeaveOneOut:
    @pytest.mark.parametrize("gp", [False, True])
    @pytest.mark.parametrize("sigma", [None, 0.1])
    @pytest.mark.parametrize("estimated", [False, True])
    def test_each_term_is_the_joint_over_the_marginal(self, sigma, estimated, gp) -> None:
        extra = {"family": "student_t", "n_realisations": 15} if estimated else {}
        noise = fixed_noise(COVARIANCE, **extra)
        if gp:
            noise = noise + GaussianProcessNoise(Matern32(0.3, 1.0))
        predicted, observed = pair(sigma=sigma)
        terms = Likelihood(GaussianFamily(), noise).pointwise_log_prob(predicted, observed)
        joint = score(noise, sigma=sigma)
        for index in range(3):

            def density(value: float, index: int = index) -> float:
                residual = RESIDUAL.copy()
                residual[index] = value
                return np.exp(score(noise, residual, sigma))

            marginal = scipy.integrate.quad(density, -np.inf, np.inf, epsabs=0.0, epsrel=1e-9)[0]
            assert terms[index] == pytest.approx(joint - np.log(marginal), abs=1e-6)


class TestTheGammaRatio:
    @pytest.mark.parametrize("large", [0.5, 8.5, 999.0, 1001.0, 1e6, 1e13])
    def test_against_the_recurrence(self, large) -> None:
        """``Gamma(a + 3) / Gamma(a) = a (a + 1) (a + 2)``, across the switch and far past it."""
        expected = np.sum(np.log(large + np.arange(3)))
        assert _log_gamma_ratio(large, 3.0) == pytest.approx(expected, rel=1e-13)


class TestTheStudentT:
    """What the density claims to be, checked without its own formula."""

    N = 14

    def test_it_is_the_gaussian_averaged_over_the_true_covariance(self) -> None:
        """The marginal over the inverse-Wishart posterior, by Monte Carlo.

        With the Jeffreys prior ``|C|**(-(p+1)/2)`` the posterior of the true
        covariance given the sample one is inverse-Wishart, ``N - 1`` degrees of
        freedom and scale ``(N - 1) S``; the likelihood is the mean of the
        Gaussian density over it.
        """
        noise = fixed_noise(COVARIANCE, family="student_t", n_realisations=self.N)
        posterior = st.invwishart(df=self.N - 1, scale=(self.N - 1) * COVARIANCE)
        draws = posterior.rvs(200_000, random_state=np.random.default_rng(1))
        chi_square = np.einsum("i,nij,j->n", RESIDUAL, np.linalg.inv(draws), RESIDUAL)
        logs = -0.5 * (chi_square + np.linalg.slogdet(2.0 * np.pi * draws)[1])
        densities = np.exp(logs)
        error = densities.std() / np.sqrt(densities.size) / densities.mean()
        assert score(noise) == pytest.approx(np.log(densities.mean()), abs=5.0 * error)
        assert error < 0.01

    def test_its_regions_are_calibrated_where_the_gaussians_are_not(self) -> None:
        """68 % regions when each data set comes with its own estimate."""
        p, n, trials = 3, self.N, 600
        rng = np.random.default_rng(5)
        factor = np.linalg.cholesky(COVARIANCE)
        inside = np.zeros(2)
        for _ in range(trials):
            estimate = np.cov((factor @ rng.standard_normal((p, n))), ddof=1)
            residual = factor @ rng.standard_normal(p)
            peak = np.zeros(p)
            student = fixed_noise(estimate, family="student_t", n_realisations=n)
            drop = score(student, peak) - score(student, residual)
            # q / p of a multivariate t is F-distributed; of a Gaussian, chi-square.
            nu = n - p
            quadratic = nu * np.expm1(2.0 * drop / n)
            inside[0] += st.f(p, nu).cdf(quadratic / p) < 0.683
            gaussian = fixed_noise(estimate)
            drop = score(gaussian, peak) - score(gaussian, residual)
            inside[1] += st.chi2(p).cdf(2.0 * drop) < 0.683
        student_t, gaussian_t = inside / trials
        assert student_t == pytest.approx(0.683, abs=0.06)
        assert gaussian_t < 0.60
