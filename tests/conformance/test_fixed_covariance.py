"""Conformance rows for ``FixedCovarianceNoise`` (**W8.16**; ``likelihoods.md`` §5).

Every density row compares against ``scipy.stats`` over a covariance assembled
here, and the coverage row draws its data from a smoothed noise map rather than
from the covariance under test.
"""

from __future__ import annotations

import itertools
import logging
import math
import warnings
from typing import Any

import numpy as np
import pytest
import scipy.integrate
import scipy.signal
import scipy.stats as st

from ampere.core import (
    ComplexGaussianFamily,
    Dataset,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    LikelihoodError,
    LoweringFallbackWarning,
    Spectrum,
    VisibilitySet,
    realise,
    registered_realisations,
)
from ampere.core.scale_mixture import largest_step

from .backends.reference import ReferenceBackend
from .composition import COORDINATE_UNIT, FLUX_UNIT
from .oracles import covariance_matrix
from .protocol import (
    ConformanceBackend,
    CovarianceSpec,
    KernelFamily,
    ModelSpec,
    SolverKind,
    Tolerances,
)

SIZE = 7
GRID = np.linspace(1.0, 7.0, SIZE)
#: A correlated, heteroscedastic covariance that no stationary kernel gives.
SD = np.linspace(0.08, 0.2, SIZE)
COVARIANCE = np.outer(SD, SD) * np.exp(-0.7 * np.abs(np.subtract.outer(GRID, GRID)))
SIGMA = np.linspace(0.05, 0.12, SIZE)
RESIDUAL = np.array([0.1, -0.05, 0.2, 0.12, -0.3, 0.02, 0.15])
REALISATIONS = 24
KERNEL = CovarianceSpec(KernelFamily.MATERN32, 0.15, 2.0)


def given(matrix: Any) -> Any:
    """*matrix*, or each block of it, in the unit of the containers squared."""
    if isinstance(matrix, list):
        return [block * FLUX_UNIT**2 for block in matrix]
    return matrix * FLUX_UNIT**2


def pair(
    residual: np.ndarray = RESIDUAL,
    sigma: np.ndarray | None = None,
    mask: np.ndarray | None = None,
) -> tuple[Spectrum, Spectrum]:
    """``(predicted, observed)`` with ``observed - predicted = residual``."""
    grid = np.linspace(1.0, 7.0, residual.size)
    observed = Spectrum(
        grid * COORDINATE_UNIT,
        (1.0 + residual) * FLUX_UNIT,
        uncertainty=None if sigma is None else sigma * FLUX_UNIT,
        mask=mask,
    )
    return observed.with_values(np.ones(residual.size)), observed


def score(noise: Any, predicted: Spectrum, observed: Spectrum) -> float:
    likelihood = Likelihood(GaussianFamily(), noise)
    likelihood.check_alignment(predicted, observed)
    return likelihood.log_prob(predicted, observed)


def convolved(scale: np.ndarray, rest: np.ndarray, nu: float) -> float:
    """``log int Gamma(l; nu/2, nu/2) N(RESIDUAL; 0, rest + scale / l) dl``, by adaptive quadrature.

    A Student-t of scale matrix *scale* plus a normal of covariance *rest*, with a
    dense factorisation at every point the rule asks for.
    """
    prior = st.gamma(nu / 2, scale=2 / nu)

    def integrand(v: float) -> float:
        normal = st.multivariate_normal(np.zeros(len(scale)), rest + scale * math.exp(-v))
        return math.exp(normal.logpdf(RESIDUAL[: len(scale)]) + prior.logpdf(math.exp(v)) + v)

    pieces = [
        scipy.integrate.quad(integrand, a, b, epsabs=0.0, epsrel=1e-12)[0]
        for a, b in itertools.pairwise(np.linspace(-6.0, 2.0, 5))
    ]
    return math.log(sum(pieces))


class TestTheDensity:
    """The likelihood against ``scipy.stats`` on a dense covariance."""

    def test_a_known_covariance_is_multivariate_normal(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        got = score(backend.fixed_covariance_noise(given(COVARIANCE)), *pair())
        expected = st.multivariate_normal(np.zeros(SIZE), COVARIANCE).logpdf(RESIDUAL)
        assert got == pytest.approx(expected, abs=tolerances.exact)

    def test_the_containers_uncertainties_join_the_diagonal(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        got = score(backend.fixed_covariance_noise(given(COVARIANCE)), *pair(sigma=SIGMA))
        total = COVARIANCE + np.diag(SIGMA**2)
        expected = st.multivariate_normal(np.zeros(SIZE), total).logpdf(RESIDUAL)
        assert got == pytest.approx(expected, abs=tolerances.exact)

    def test_blocks_are_the_block_diagonal_matrix(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        blocks = [COVARIANCE[:3, :3], COVARIANCE[3:, 3:]]
        dense = COVARIANCE.copy()
        dense[:3, 3:] = dense[3:, :3] = 0.0
        got = score(backend.fixed_covariance_noise(given(blocks)), *pair())
        expected = st.multivariate_normal(np.zeros(SIZE), dense).logpdf(RESIDUAL)
        assert got == pytest.approx(expected, abs=tolerances.exact)

    @pytest.mark.parametrize("sigma", [None, SIGMA], ids=["matrix-only", "with-uncertainties"])
    def test_the_sum_with_a_gp_is_the_dense_sum(
        self, backend: ConformanceBackend, sigma: np.ndarray | None, tolerances: Tolerances
    ) -> None:
        gp = backend.gp_noise(backend.kernel(KERNEL), backend.gp_solver(SolverKind.DENSE))
        fixed = backend.fixed_covariance_noise(given(COVARIANCE))
        total = COVARIANCE + covariance_matrix(KERNEL, GRID)
        if sigma is not None:
            total = total + np.diag(sigma**2)
        expected = st.multivariate_normal(np.zeros(SIZE), total).logpdf(RESIDUAL)
        for noise in (fixed + gp, gp + fixed):
            assert score(noise, *pair(sigma=sigma)) == pytest.approx(
                expected, abs=tolerances.linear_algebra
            )
        assert gp.fixed_covariance is None  # the sum is a new object

    def test_an_estimated_covariance_is_the_sellentin_heavens_t(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        """Against ``scipy``'s multivariate t, and against the published form."""
        noise = backend.fixed_covariance_noise(
            given(COVARIANCE), family="student_t", n_realisations=REALISATIONS
        )
        n, p = REALISATIONS, SIZE
        dense = st.multivariate_t(np.zeros(p), COVARIANCE * (n - 1) / (n - p), df=n - p)
        chi_square = RESIDUAL @ np.linalg.inv(COVARIANCE) @ RESIDUAL
        published = (
            math.lgamma(n / 2)
            - p / 2 * math.log(math.pi * (n - 1))
            - math.lgamma((n - p) / 2)
            - 0.5 * np.linalg.slogdet(COVARIANCE)[1]
            - n / 2 * math.log(1.0 + chi_square / (n - 1))
        )
        got = score(noise, *pair())
        assert got == pytest.approx(dense.logpdf(RESIDUAL), abs=tolerances.exact)
        assert got == pytest.approx(published, abs=tolerances.exact)

    @pytest.mark.parametrize("beside", ["errors", "gp", "gp+errors"])
    def test_an_estimated_covariance_beside_other_noise_is_the_convolution(
        self, backend: ConformanceBackend, beside: str, tolerances: Tolerances
    ) -> None:
        """The exact density of the sum (**W8.28**), whatever is in it."""
        noise = backend.fixed_covariance_noise(
            given(COVARIANCE), family="student_t", n_realisations=REALISATIONS
        )
        rest = np.zeros((SIZE, SIZE))
        if "gp" in beside:
            noise = noise + backend.gp_noise(
                backend.kernel(KERNEL), backend.gp_solver(SolverKind.DENSE)
            )
            rest = rest + covariance_matrix(KERNEL, GRID)
        if "errors" in beside:
            rest = rest + np.diag(SIGMA**2)
        nu = REALISATIONS - SIZE
        expected = convolved(COVARIANCE * (REALISATIONS - 1) / nu, rest, nu)
        got = score(noise, *pair(sigma=SIGMA if "errors" in beside else None))
        assert got == pytest.approx(expected, abs=tolerances.linear_algebra)

    def test_estimated_blocks(self, backend: ConformanceBackend, tolerances: Tolerances) -> None:
        """Beside uncertainties each block is its own integral; beside a GP they are not."""
        blocks = [COVARIANCE[:3, :3], COVARIANCE[3:, 3:]]
        noise = backend.fixed_covariance_noise(
            given(blocks), family="student_t", n_realisations=REALISATIONS
        )
        expected = 0.0
        for block, where in zip(blocks, (slice(0, 3), slice(3, None)), strict=True):
            alone = backend.fixed_covariance_noise(
                given(block), family="student_t", n_realisations=REALISATIONS
            )
            expected += score(alone, *pair(RESIDUAL[where], SIGMA[where]))
        assert score(noise, *pair(sigma=SIGMA)) == pytest.approx(expected, abs=tolerances.exact)
        gp = backend.gp_noise(backend.kernel(KERNEL), backend.gp_solver(SolverKind.DENSE))
        with pytest.raises(LikelihoodError, match="with 2 blocks cannot be summed with"):
            noise + gp

    @pytest.mark.filterwarnings("ignore:.*quadrature_step=.* is coarser:UserWarning")
    @pytest.mark.parametrize(
        ("setting", "value"),
        [
            ("quadrature_tolerance", lambda bound: bound),
            ("quadrature_step", lambda bound: largest_step(0.5 * REALISATIONS, bound)),
        ],
    )
    def test_a_given_quadrature_spacing_is_the_same_on_every_backend(
        self, setting, value, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        """One coarse enough to change the value changes it alike."""
        estimated = {"family": "student_t", "n_realisations": REALISATIONS}
        coarse = {setting: value(0.99e-6)}
        values = [
            score(
                other.fixed_covariance_noise(given(COVARIANCE), **estimated, **step),
                *pair(sigma=SIGMA),
            )
            for other, step in (
                (backend, coarse),
                (ReferenceBackend(), coarse),
                (backend, {}),
            )
        ]
        assert values[0] == pytest.approx(values[1], abs=tolerances.exact)
        assert abs(values[0] - values[2]) > 1e-9

    def test_the_quadrature_is_set_and_shown_alike_on_every_backend(
        self, backend: ConformanceBackend, caplog: pytest.LogCaptureFixture
    ) -> None:
        def made(which: ConformanceBackend, **setting):
            return which.fixed_covariance_noise(
                given(COVARIANCE), family="student_t", n_realisations=REALISATIONS, **setting
            )

        with caplog.at_level(logging.INFO, logger="ampere"):
            noise = made(backend, quadrature_tolerance=1e-8)
        assert sum("quadrature spacing" in r.getMessage() for r in caplog.records) == 1
        reference = made(ReferenceBackend(), quadrature_tolerance=1e-8)
        assert repr(noise) == repr(reference)
        for name in ("spacing", "nodes", "bound", "tolerance", "step"):
            assert getattr(noise, f"quadrature_{name}") == getattr(reference, f"quadrature_{name}")
        step = noise.quadrature_spacing
        assert step is not None
        with pytest.warns(UserWarning, match="is coarser"):
            by_step = made(backend, quadrature_step=step)
        assert score(by_step, *pair(sigma=SIGMA)) == score(noise, *pair(sigma=SIGMA))
        with pytest.raises(LikelihoodError, match="Pass one"):
            made(backend, quadrature_tolerance=1e-8, quadrature_step=step)
        with pytest.raises(LikelihoodError, match="too loose"):
            made(backend, quadrature_tolerance=1e-5)
        with pytest.raises(LikelihoodError, match="quadrature_tolerance is the most"):
            made(backend, quadrature_tolerance=-1.0)

    def test_a_masked_sample_struck_from_the_matrix_is_excised(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        mask = np.zeros(SIZE, dtype=bool)
        mask[2] = True
        kept = ~mask
        struck = COVARIANCE.copy()
        struck[2, :] = struck[:, 2] = 0.0
        predicted, observed = pair(mask=mask)
        got = score(backend.fixed_covariance_noise(given(struck)), predicted, observed)
        inner = COVARIANCE[np.ix_(kept, kept)]
        expected = st.multivariate_normal(np.zeros(SIZE - 1), inner).logpdf(RESIDUAL[kept])
        assert got == pytest.approx(expected, abs=tolerances.exact)
        with pytest.raises(LikelihoodError, match=r"still names 1 masked sample\(s\) \(index 2\)"):
            score(backend.fixed_covariance_noise(given(COVARIANCE)), predicted, observed)


def native_problem(
    backend: ConformanceBackend, noise: Any, sigma: np.ndarray | None
) -> FittingProblem:
    model = ModelSpec(coordinates=tuple(GRID))
    observed = Spectrum(
        GRID * COORDINATE_UNIT,
        (GRID + RESIDUAL) * FLUX_UNIT,
        uncertainty=None if sigma is None else sigma * FLUX_UNIT,
    )
    dataset = Dataset(
        observed,
        Instrument((), channel="default", input_kind=Spectrum, label="sed"),
        Likelihood(GaussianFamily(), noise),
        label="sed",
    )
    return FittingProblem(backend.model(model), [dataset], seed=11)


CASES = [
    "matrix",
    "matrix+sigma",
    "matrix+gp",
    "student_t",
    "student_t+sigma",
    "student_t+gp",
    "student_t+gp+sigma",
]


def case(backend: ConformanceBackend, name: str) -> FittingProblem:
    estimated = {"family": "student_t", "n_realisations": REALISATIONS}
    noise = backend.fixed_covariance_noise(
        given(COVARIANCE), **(estimated if "student" in name else {})
    )
    if "gp" in name:
        noise = noise + backend.gp_noise(
            backend.kernel(KERNEL), backend.gp_solver(SolverKind.DENSE)
        )
    return native_problem(backend, noise, SIGMA if "sigma" in name else None)


def drawn(problem: FittingProblem, count: int, **options: Any) -> np.ndarray:
    """*count* simulated observations at one point, less the prediction."""
    theta = np.zeros(problem.free_size)
    batch = problem.simulate_many(count, values=[theta] * count, observe=True, **options)
    draws = np.stack([np.asarray(item.observations["sed"].values) for item in batch])
    return draws - np.asarray(problem.simulate(theta).predicted["sed"].values)


def mahalanobis(draws: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """``r^T scale^-1 r`` of every row."""
    return np.sum(draws * np.linalg.solve(scale, draws.T).T, axis=1)


class TestOnAProblem:
    """The composed problem: the native realisation, and the draws SBI trains on."""

    @pytest.mark.parametrize("name", CASES)
    def test_the_realisation_agrees_with_the_contract_path(
        self, backend: ConformanceBackend, name: str, tolerances: Tolerances
    ) -> None:
        problem = case(backend, name)
        if problem.backend not in registered_realisations():
            pytest.skip(f"the {problem.backend!r} backend registers no realisation")
        realised = realise(problem)
        rng = np.random.default_rng(3)
        for row in rng.uniform(0.05, 0.95, size=(5, problem.free_size)):
            y = problem.unconstrain(problem.prior_transform(row))
            got = float(np.asarray(backend.to_numpy(realised.log_prob_unconstrained(y))))
            assert got == pytest.approx(
                problem.log_prob_unconstrained(y), abs=tolerances.cross_backend
            )

    @pytest.mark.filterwarnings("ignore::ampere.core.LoweringFallbackWarning")
    @pytest.mark.parametrize("name", CASES)
    def test_simulated_observations_have_the_declared_covariance(
        self, backend: ConformanceBackend, name: str, tolerances: Tolerances
    ) -> None:
        """Through ``simulate_many``, on whichever path the backend draws by."""
        nu = REALISATIONS - SIZE
        # The Student-t's row must tell nu / (nu - 2) and (N - 1) / N from 1.
        draws = drawn(case(backend, name), 20_000 if name == "student_t" else 4_000)
        expected = COVARIANCE.copy()
        excess = 0.0
        if "student" in name:
            expected = expected * (REALISATIONS - 1) / (nu - 2)
            excess = 2.0 / (nu - 4)
        fourth = excess * (np.outer(np.diag(expected), np.diag(expected)) + 2.0 * expected**2)
        if "gp" in name:
            expected = expected + covariance_matrix(KERNEL, GRID)
        if "sigma" in name:
            expected = expected + np.diag(SIGMA**2)
        empirical = draws.T @ draws / len(draws)
        variance = np.diag(expected)
        # Isserlis for the sum, plus the fourth cumulant of its Student-t part.
        error = np.sqrt((np.outer(variance, variance) + expected**2 + fourth) / len(draws))
        assert np.max(np.abs(empirical - expected) / error) < tolerances.monte_carlo_sigmas

        # The whole distribution of the Mahalanobis form, where it is known.
        if name == "student_t":
            scale = COVARIANCE * (REALISATIONS - 1) / nu
            reference, form = st.f(SIZE, nu), mahalanobis(draws, scale) / SIZE
        elif "student" not in name:
            reference, form = st.chi2(SIZE), mahalanobis(draws, expected)
        else:
            return
        assert st.kstest(form, reference.cdf).pvalue > 1e-3

    @pytest.mark.parametrize("name", ["student_t", "student_t+sigma", "student_t+gp"])
    def test_an_estimated_covariance_drawn_by_numpy_says_so(
        self, backend: ConformanceBackend, name: str
    ) -> None:
        """Torch and jax hand the draw to the numpy path: once, loudly, and unchanged."""
        problem = case(backend, name)
        if problem.backend not in registered_realisations():
            pytest.skip(f"the {problem.backend!r} backend registers no realisation")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            draws = drawn(problem, 20, chunk_size=5)
        fired = [str(w.message) for w in caught if w.category is LoweringFallbackWarning]
        assert len(fired) == 1
        assert "ampere.FixedCovarianceNoise" in fired[0]
        assert f"not {problem.backend!r}" in fired[0]
        reference = drawn(case(ReferenceBackend(), name), 20)
        assert draws == pytest.approx(reference, abs=1e-12)
        with warnings.catch_warnings():
            warnings.simplefilter("error", LoweringFallbackWarning)
            drawn(case(backend, "matrix"), 2)

    def test_the_circular_pair_shares_the_covariance(
        self, backend: ConformanceBackend, tolerances: Tolerances
    ) -> None:
        """Complex data: each component has the matrix, and the two are independent."""
        likelihood = Likelihood(
            ComplexGaussianFamily(), backend.fixed_covariance_noise(given(COVARIANCE))
        )
        grid = GRID * COORDINATE_UNIT
        values = 1.0 + RESIDUAL + 0.5j * RESIDUAL[::-1]
        observed = VisibilitySet(GRID, GRID[::-1], grid, values * FLUX_UNIT)
        predicted = observed.with_values(np.ones(SIZE, dtype=complex))
        likelihood.check_alignment(predicted, observed)
        normal = st.multivariate_normal(np.zeros(SIZE), COVARIANCE)
        expected = normal.logpdf(RESIDUAL) + normal.logpdf(0.5 * RESIDUAL[::-1])
        assert likelihood.log_prob(predicted, observed) == pytest.approx(
            expected, abs=tolerances.exact
        )


# ---------------------------------------------------------------------------
# The azimuthal average of radial_profiles.md §4
# ---------------------------------------------------------------------------

PIXELS = 128
BEAM = 13.0 / 2.0 / 2.354820045  # FWHM 13", 2" pixels, as a sigma in pixels
BINS = 15


def azimuthal_average() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``(A, covariance, naive_sd, radius)`` of the memo's probe.

    ``A C A^T`` with ``C_pq = exp(-d_pq**2 / 4 s**2)``, formed by convolving
    each row of the averaging matrix ``A`` with ``C``'s stationary kernel.
    """
    offset = np.arange(PIXELS) - 0.5 * (PIXELS - 1)
    radius = 2.0 * np.hypot(*np.meshgrid(offset, offset))
    member = np.stack([(radius >= 6.0 * i) & (radius < 6.0 * (i + 1)) for i in range(BINS)])
    count = member.sum(axis=(1, 2))
    average = member / count[:, None, None]
    lag = np.arange(-PIXELS + 1, PIXELS)
    kernel = np.exp(-(lag[:, None] ** 2 + lag[None, :] ** 2) / (4.0 * BEAM**2))
    smoothed = np.stack([scipy.signal.fftconvolve(row, kernel, mode="same") for row in average])
    covariance = np.einsum("ixy,jxy->ij", average, smoothed)
    covariance = 0.5 * (covariance + covariance.T)
    return average, covariance, 1.0 / np.sqrt(count), 6.0 * (np.arange(BINS) + 0.5)


def smoothed_noise_profiles(average: np.ndarray, count: int) -> np.ndarray:
    """Profiles of white noise convolved with the beam, at unit rms per pixel."""
    rng = np.random.default_rng(20261015)
    reach = np.arange(-12, 13)
    beam = np.exp(-(reach[:, None] ** 2 + reach[None, :] ** 2) / (2.0 * BEAM**2))
    beam /= np.sqrt(np.sum(beam**2))
    side = PIXELS + reach.size - 1
    return np.stack(
        [
            np.einsum(
                "ixy,xy->i",
                average,
                scipy.signal.fftconvolve(rng.standard_normal((side, side)), beam, mode="valid"),
            )
            for _ in range(count)
        ]
    )


@pytest.fixture(scope="module")
def probe() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    average, covariance, naive, radius = azimuthal_average()
    return covariance, naive, radius, smoothed_noise_profiles(average, 400)


class TestCoverageOnAnAzimuthalAverage:
    """The memo's probe: beam-correlated bins, fitted with and without the matrix."""

    def test_the_fixture_is_the_memos_table(self, probe: tuple[np.ndarray, ...]) -> None:
        covariance, naive, _, profiles = probe
        sd = np.sqrt(np.diag(covariance))
        assert sd[[0, 2, 6, 10, 14]] == pytest.approx([0.863, 0.454, 0.276, 0.217, 0.185], abs=2e-3)
        assert (sd / naive)[[2, 6, 10, 14]] == pytest.approx([5.4, 5.4, 5.3, 5.3], abs=0.1)
        assert covariance[6, 7] / (sd[6] * sd[7]) == pytest.approx(0.77, abs=0.01)
        assert np.std(profiles, axis=0) == pytest.approx(sd, rel=0.15)

    def test_intervals_are_calibrated_where_the_diagonals_are_not(
        self, backend: ConformanceBackend, probe: tuple[np.ndarray, ...]
    ) -> None:
        """68 % intervals on a straight line's two coefficients, over 400 noise maps.

        The model is linear and the prior flat, so the posterior is Gaussian
        and its moments follow from ``log_prob`` at a few points: no sampler,
        and nothing here knows the covariance the likelihood used.
        """
        covariance, naive, radius, profiles = probe
        design = np.stack([np.ones(BINS), radius / 50.0], axis=1)

        def coverage(noise: Any, sigma: np.ndarray | None) -> np.ndarray:
            likelihood = Likelihood(GaussianFamily(), noise)
            axis = radius * COORDINATE_UNIT
            error = None if sigma is None else sigma * FLUX_UNIT
            template = Spectrum(axis, np.zeros(BINS) * FLUX_UNIT, uncertainty=error)

            def log_prob(profile: np.ndarray, beta: np.ndarray) -> float:
                return likelihood.log_prob(
                    template.with_values(design @ beta), template.with_values(profile)
                )

            step = np.eye(2)
            zero = np.zeros(BINS)
            at = {(i, j): log_prob(zero, step[i] + step[j]) for i in (0, 1) for j in (0, 1)}
            single = [log_prob(zero, step[i]) for i in (0, 1)]
            origin = log_prob(zero, np.zeros(2))
            hessian = np.array(
                [[at[i, j] - single[i] - single[j] + origin for j in (0, 1)] for i in (0, 1)]
            )
            posterior = np.linalg.inv(-hessian)
            hits = np.zeros(2)
            for profile in profiles:
                gradient = [
                    0.5 * (log_prob(profile, step[i]) - log_prob(profile, -step[i])) for i in (0, 1)
                ]
                hits += np.abs(posterior @ gradient) < np.sqrt(np.diag(posterior))
            return hits / len(profiles)

        exact = coverage(backend.fixed_covariance_noise(given(covariance)), None)
        diagonal = coverage(backend.independent_noise(), naive)
        # The binomial error at 400 maps is 0.023.
        assert np.all(np.abs(exact - 0.683) < 0.08), exact
        assert np.all(diagonal < 0.35), diagonal
