"""An estimated covariance beside other noise: the exact marginal (**W8.28**).

The reference path of ``likelihoods.md`` §5's quadrature, against integrals that
share nothing with it: a dense factorisation per node and scipy's adaptive rule,
or draws in which the Student-t is made from a Wishart sample and no scale
variable appears.
"""

from __future__ import annotations

import itertools
import math
import pickle
import warnings

import astropy.units as u
import numpy as np
import pytest
import scipy.integrate
import scipy.stats as st

from ampere.core import (
    EquispacedFourierGP,
    FixedCovarianceNoise,
    GaussianFamily,
    GaussianProcessNoise,
    HilbertSpaceGP,
    Likelihood,
    LikelihoodError,
    Matern32,
    QuasisepGP,
    Spectrum,
    VecchiaGP,
)
from ampere.core.fixed_covariance import _log_gamma_ratio
from ampere.core.scale_mixture import (
    TOLERANCE,
    error_bound,
    evaluate,
    first_node,
    largest_step,
    mixture_rule,
    node_block,
)
from ampere.results.provenance import describe_likelihood, hash_of

SIZE = 5
GRID = np.arange(1.0, SIZE + 1.0)
SD = np.array([0.2, 0.22, 0.17, 0.25, 0.2])
COVARIANCE = np.outer(SD, SD) * 0.6 ** np.abs(np.subtract.outer(GRID, GRID))
KERNEL = Matern32(0.3, 1.5)
SIGMA = 0.15
#: What is beside the matrix: ``(uncertainties, a process)``.
BESIDE = {"errors": (SIGMA, False), "gp": (None, True), "gp+errors": (SIGMA, True)}


def composed(
    count: int,
    beside: str | tuple[float | None, bool] = "gp+errors",
    matrix: np.ndarray = COVARIANCE,
    residual: np.ndarray | None = None,
    kernel: Matern32 = KERNEL,
    **declaration,
):
    """``(likelihood, predicted, observed)`` for *matrix* estimated from *count* realisations."""
    sigma, gp = BESIDE[beside] if isinstance(beside, str) else beside
    size = len(matrix)
    residual = np.zeros(size) if residual is None else residual
    observed = Spectrum(
        np.arange(1.0, size + 1.0) * u.um,
        residual * u.Jy,
        uncertainty=None if sigma is None else np.full(size, sigma) * u.Jy,
    )
    noise = FixedCovarianceNoise(
        matrix * u.Jy**2, family="student_t", n_realisations=count, **declaration
    )
    whole = noise + GaussianProcessNoise(kernel) if gp else noise
    likelihood = Likelihood(GaussianFamily(), whole)
    predicted = observed.with_values(np.zeros(size))
    likelihood.check_alignment(predicted, observed)
    return likelihood, predicted, observed


def score(count: int, residual: np.ndarray, *args, **options) -> float:
    likelihood, predicted, observed = composed(count, *args, residual=residual, **options)
    return likelihood.log_prob(predicted, observed)


def other(beside: str) -> np.ndarray:
    """The covariance of everything beside the matrix."""
    sigma, gp = BESIDE[beside]
    points = GRID[:, None]
    total = np.zeros((SIZE, SIZE))
    if sigma is not None:
        total += sigma**2 * np.eye(SIZE)
    if gp:
        total += KERNEL.matrix(points, points, KERNEL.resolve(None))
    return total


def brute_force(scale: np.ndarray, rest: np.ndarray, nu: float, residual: np.ndarray) -> float:
    """``log int Gamma(l) N(r; 0, rest + scale / l) dl``, a dense factorisation per point."""
    prior = st.gamma(0.5 * nu, scale=2.0 / nu)

    def log_integrand(v: float) -> float:
        total = rest + scale * math.exp(-v)
        lower = np.linalg.cholesky(total)
        white = np.linalg.solve(lower, residual)
        return float(
            prior.logpdf(math.exp(v))
            + v
            - 0.5 * (white @ white + len(residual) * math.log(2.0 * math.pi))
            - np.sum(np.log(np.diag(lower)))
        )

    coarse = np.linspace(-14.0, 3.5, 351)
    values = np.array([log_integrand(v) for v in coarse])
    top = values.max()
    alive = coarse[values > top - 40.0]
    edges = np.linspace(alive[0] - 0.05, min(alive[-1] + 0.05, 3.5), 9)
    pieces = [
        scipy.integrate.quad(
            lambda v: math.exp(log_integrand(v) - top), a, b, epsabs=1e-13, epsrel=1e-12
        )[0]
        for a, b in itertools.pairwise(edges)
    ]
    return top + math.log(sum(pieces))


class TestTheBound:
    """The spacing's guarantee is a theorem: these are its lemma and its consequence."""

    def test_the_strip_inequality(self) -> None:
        """``|f(x + iy)| <= cos(y)**-a f(x + log cos y)``, wherever and whatever is in it."""
        rng = np.random.default_rng(828)
        for _ in range(2000):
            size = int(rng.integers(1, 8))
            nu = 10.0 ** rng.uniform(-0.3, 4.0)
            e = rng.choice([rng.uniform(size=size), 10.0 ** rng.uniform(-12, 0, size)])
            z = rng.standard_normal(size) * 10.0 ** rng.uniform(-1.0, 3.0)
            x, y = rng.uniform(-30.0, 4.0), rng.uniform(0.0, 1.55)

            def log_modulus(w: complex, nu=nu, e=e, z=z) -> float:
                m = 1.0 - e + e * np.exp(-w)
                terms = np.log(np.abs(m)) + z**2 * np.real(1.0 / m)
                return float(np.real(0.5 * nu * (w - np.exp(w))) - 0.5 * np.sum(terms))

            moved = x + math.log(math.cos(y))
            bound = log_modulus(moved + 0j) - 0.5 * (nu + size) * math.log(math.cos(y))
            slack = 1e-12 * (1.0 + abs(bound) + nu * math.exp(x))
            assert log_modulus(complex(x, y)) <= bound + slack

    @pytest.mark.parametrize("tolerance", [1e-2, 1e-6, 1e-9])
    def test_no_lattice_misses_it(self, tolerance) -> None:
        """At a spacing coarse enough for the error to be measured in float64."""
        rng = np.random.default_rng(5)
        worst = 0.0
        for _ in range(400):
            size = int(rng.choice([1, 2, 5, 30, 200]))
            nu = float(rng.choice([1.0, 2.5, 5.0, 30.0, 300.0]))
            e = rng.choice([rng.uniform(size=size), rng.beta(0.1, 0.1, size)])
            z = rng.standard_normal(size) * rng.choice([1.0, 5.0])
            shape = 0.5 * (nu + size)
            step = largest_step(shape, tolerance)
            assert error_bound(step, shape) == pytest.approx(tolerance, rel=1e-3)
            exact = evaluate(mixture_rule(nu, size), e, z).log_density
            rule = mixture_rule(nu, size, step)
            coarse = evaluate(rule, e, z).log_density
            worst = max(worst, abs(math.expm1(coarse - exact)))
        assert 0.1 * tolerance < worst < 1.001 * tolerance

    def test_the_window_leaves_nothing_out(self) -> None:
        """Forty nodes more at each end change nothing, for any residual."""
        rng = np.random.default_rng(6)
        for _ in range(300):
            size = int(rng.choice([1, 3, 20]))
            nu = float(rng.choice([1.0, 3.0, 30.0, 1e4]))
            e = 10.0 ** rng.uniform(-8.0, 0.0, size)
            z = rng.standard_normal(size) * 10.0 ** rng.uniform(-1.0, 3.0)
            rule = mixture_rule(nu, size)
            start = int(first_node(np, rule, np.float64(np.sum(z**2 / e)), np.float64(z @ z)))
            nodes = rule.step * np.arange(start - 40, rule.last + 41)
            terms = node_block(np, rule, nodes, e, z)[0]
            wide = np.max(terms) + math.log(np.sum(np.exp(terms - np.max(terms))))
            assert evaluate(rule, e, z).log_density == pytest.approx(wide, rel=1e-13, abs=1e-13)


class TestAgainstTheIntegral:
    @pytest.mark.parametrize("beside", BESIDE)
    @pytest.mark.parametrize("nu", [5, 10, 21, 50])
    def test_to_a_hundred_millionth(self, nu, beside) -> None:
        """Mahalanobis distances from 0 to 6 in the whole covariance."""
        count = nu + SIZE
        scale = COVARIANCE * (count - 1) / nu
        rest = other(beside)
        root = np.linalg.cholesky(rest + scale)
        rng = np.random.default_rng(nu)
        for distance in (0.0, 1.0, 3.0, 6.0):
            direction = rng.standard_normal(SIZE)
            residual = distance * root @ (direction / np.linalg.norm(direction))
            assert score(count, residual, beside) == pytest.approx(
                brute_force(scale, rest, nu, residual), abs=1e-8
            )

    def test_two_modes(self) -> None:
        """A misfit the process cannot take: a rule centred on one mode is 0.7 nats out here."""
        scale, rest = np.eye(4), np.diag([1e-3, 1e-3, 1e-3, 300.0])
        residual = np.array([25.0, 0.5, -0.4, 10.0])
        nu = 5
        e = np.diag(scale) / (np.diag(scale) + np.diag(rest))
        z = residual / np.sqrt(np.diag(scale + rest))
        rule = mixture_rule(nu, 4)
        found = evaluate(rule, e, z).log_density - 0.5 * np.sum(
            np.log(2.0 * math.pi * np.diag(scale + rest))
        )
        assert found == pytest.approx(brute_force(scale, rest, nu, residual), abs=1e-9)

    def test_several_blocks_beside_uncertainties(self) -> None:
        """The blocks' scales are independent and nothing couples them: a product."""
        blocks = [COVARIANCE[:3, :3], COVARIANCE[3:, 3:]]
        residual = np.array([0.1, -0.4, 0.2, 0.5, 0.1])
        noise = FixedCovarianceNoise(
            [block * u.Jy**2 for block in blocks], family="student_t", n_realisations=9
        )
        observed = Spectrum(GRID * u.um, residual * u.Jy, uncertainty=np.full(SIZE, SIGMA) * u.Jy)
        got = Likelihood(GaussianFamily(), noise).log_prob(
            observed.with_values(np.zeros(SIZE)), observed
        )
        expected = sum(
            brute_force(
                block * 8.0 / (9 - len(block)), SIGMA**2 * np.eye(len(block)), 9 - len(block), part
            )
            for block, part in zip(blocks, (residual[:3], residual[3:]), strict=True)
        )
        assert got == pytest.approx(expected, abs=1e-9)


class TestTheLimits:
    RESIDUAL = np.array([0.1, -0.3, 0.25, 0.4, -0.1])

    @pytest.mark.parametrize("nu", [1, 3, 5, 50, 1000])
    def test_nothing_beside_it_is_the_closed_form(self, nu) -> None:
        """The lattice at ``A = 0``, against the Student-t it is then the integral of."""
        z = np.linspace(-2.0, 3.0, SIZE)
        rule = mixture_rule(nu, SIZE)
        closed = (
            _log_gamma_ratio(0.5 * nu, 0.5 * SIZE)
            - 0.5 * SIZE * math.log(0.5 * nu)
            - 0.5 * (nu + SIZE) * math.log1p(z @ z / nu)
        )
        found = evaluate(rule, np.ones(SIZE), z).log_density
        assert found == pytest.approx(closed, abs=1.2e-12)

    def test_uncertainties_that_vanish(self) -> None:
        alone = score(12, self.RESIDUAL, (None, False))
        assert score(12, self.RESIDUAL, (1e-9, False)) == pytest.approx(alone, abs=1e-12)

    @pytest.mark.parametrize("beside", BESIDE)
    def test_many_realisations_are_the_gaussian(self, beside) -> None:
        """It is reached as ``1 / nu``, with nothing lost to rounding on the way."""
        normal = st.multivariate_normal(np.zeros(SIZE), other(beside) + COVARIANCE)
        gaps = [
            abs(score(count, self.RESIDUAL, beside) - normal.logpdf(self.RESIDUAL)) * count
            for count in (10**4, 10**6, 10**8)
        ]
        assert gaps[1] == pytest.approx(gaps[0], rel=0.01)
        assert gaps[2] == pytest.approx(gaps[0], rel=0.02)
        far = score(10**12, self.RESIDUAL, beside)
        assert far == pytest.approx(normal.logpdf(self.RESIDUAL), abs=1e-10)

    def test_a_matrix_that_vanishes_leaves_the_rest(self) -> None:
        rest = other("gp+errors")
        normal = st.multivariate_normal(np.zeros(SIZE), rest).logpdf(self.RESIDUAL)
        gone = score(12, self.RESIDUAL, matrix=np.zeros((SIZE, SIZE)))
        assert gone == pytest.approx(normal, abs=1e-12)
        gaps = [
            score(12, self.RESIDUAL, matrix=COVARIANCE * factor) - normal for factor in (1e-6, 1e-9)
        ]
        assert abs(gaps[0]) < 1e-4
        assert gaps[1] == pytest.approx(1e-3 * gaps[0], rel=0.01)

    def test_a_struck_row_keeps_its_gaussian_tail(self) -> None:
        """A sample the matrix says nothing about, 30 sigma out beside the uncertainties."""
        struck = COVARIANCE.copy()
        struck[2] = struck[:, 2] = 0.0
        residual = self.RESIDUAL.copy()
        residual[2] = 30.0 * SIGMA
        rest = SIGMA**2 * np.eye(SIZE)
        expected = brute_force(struck * 11.0 / 7.0, rest, 7, residual)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert score(12, residual, "errors", matrix=struck) == pytest.approx(expected, abs=1e-9)


def realisations_story(count: int, trials: int, rest: np.ndarray, seed: int) -> np.ndarray:
    """Residuals given the matrix, with the true covariance drawn from its posterior.

    The posterior under the Jeffreys prior is an inverse-Wishart: no Gamma scale,
    no Student-t and no quadrature is used.
    """
    rng = np.random.default_rng(seed)
    truth = st.invwishart(df=count - 1, scale=(count - 1) * COVARIANCE)
    drawn = np.linalg.cholesky(truth.rvs(trials, random_state=rng))
    own = np.einsum("nij,nj->ni", drawn, rng.standard_normal((trials, SIZE)))
    beside = rng.standard_normal((trials, SIZE)) @ np.linalg.cholesky(rest).T
    return own + beside


class TestDrawsFromTheSum:
    """The density is that of what it says it is."""

    @pytest.mark.parametrize("beside", BESIDE)
    def test_it_is_normalised_over_the_generative_story(self, beside) -> None:
        """``E[phi(r) / p(r)] = 1`` over draws of ``r``, for any normalised ``phi``."""
        count, rest = 10, other(beside)
        draws = realisations_story(count, 4000, rest, seed=1)
        likelihood, predicted, observed = composed(count, beside)
        logs = np.array(
            [likelihood.log_prob(predicted, observed.with_values(row)) for row in draws]
        )
        for width in (0.3, 0.7):
            phi = st.multivariate_normal(np.zeros(SIZE), width * (rest + COVARIANCE))
            ratio = np.exp(phi.logpdf(draws) - logs)
            error = ratio.std() / math.sqrt(ratio.size)
            assert error < 0.08
            assert ratio.mean() == pytest.approx(1.0, abs=4.0 * error)

    @pytest.mark.parametrize("source", ["story", "simulated"])
    @pytest.mark.parametrize("beside", BESIDE)
    def test_projections_have_the_densitys_distribution(self, beside, source) -> None:
        """One direction of ``r``: a sum of the same kind, whose degrees of freedom stay ``nu``."""
        count, rest = 10, other(beside)
        nu = count - SIZE
        if source == "story":
            draws = realisations_story(count, 4000, rest, seed=2)
        else:
            likelihood, _, observed = composed(count, beside)
            rng = np.random.default_rng(3)
            retain = np.ones(SIZE, dtype=bool)
            noise = likelihood.noise.noise_params(observed, retain, {}, coordinates=GRID[:, None])
            draws = np.stack(
                [likelihood.family.sample(np.zeros(SIZE), noise, rng) for _ in range(4000)]
            )
        for direction in (np.ones(SIZE), np.array([1.0, -1.0, 0.5, 0.0, 2.0])):
            own = direction @ COVARIANCE @ direction * (count - 1) / nu
            width = math.sqrt(direction @ rest @ direction)
            grid = np.linspace(-60.0, 60.0, 6001) * math.sqrt(own + width**2) / 4.0
            rule = mixture_rule(nu, 1)
            share = np.array([own / (own + width**2)])
            whitened = grid / math.sqrt(own + width**2)
            density = np.exp([evaluate(rule, share, np.array([z])).log_density for z in whitened])
            cumulative = scipy.integrate.cumulative_simpson(density, x=grid, initial=0.0)
            cumulative /= cumulative[-1]
            projected = draws @ direction
            ranks = np.interp(projected, grid, cumulative)
            assert st.kstest(ranks, "uniform").pvalue > 1e-3


class TestTheProcess:
    def test_its_conditional_is_the_mixtures_mean_and_variance(self) -> None:
        """Against the density of ``(r, f*)`` on one point more, integrated on a grid."""
        count, residual = 11, np.array([0.2, -0.5, 0.9, 0.3, -0.2])
        likelihood, predicted, observed = composed(count, residual=residual)
        where = np.array([2.4])
        found = likelihood.conditional(predicted, observed, at=where[:, None])
        points = np.append(GRID, where)[:, None]
        joint = KERNEL.matrix(points, points, KERNEL.resolve(None))
        nu = count - SIZE
        scale = np.zeros((SIZE + 1, SIZE + 1))
        scale[:SIZE, :SIZE] = COVARIANCE * (count - 1) / nu
        joint[:SIZE, :SIZE] += SIGMA**2 * np.eye(SIZE)
        grid = np.linspace(-1.8, 1.8, 121)
        lower = np.linalg.cholesky(joint + scale)
        inverse = np.linalg.inv(lower)
        e, vectors = np.linalg.eigh(inverse @ scale @ inverse.T)
        rule = mixture_rule(nu, SIZE + 1)
        logs = np.array(
            [
                evaluate(
                    rule,
                    np.where(e < 1e-14, 0.0, e),
                    vectors.T @ inverse @ np.append(residual, value),
                ).log_density
                for value in grid
            ]
        )
        density = np.exp(logs - logs.max())
        total = scipy.integrate.simpson(density, x=grid)
        mean = scipy.integrate.simpson(density * grid, x=grid) / total
        spread = scipy.integrate.simpson(density * (grid - mean) ** 2, x=grid) / total
        assert found.mean[0] == pytest.approx(mean, abs=1e-6)
        assert found.variance[0] == pytest.approx(spread, abs=1e-6)

    @pytest.mark.parametrize(
        "solver", [QuasisepGP(), HilbertSpaceGP(), EquispacedFourierGP(), VecchiaGP()]
    )
    def test_the_solvers_that_never_form_the_matrix(self, solver) -> None:
        estimated = FixedCovarianceNoise(
            COVARIANCE * u.Jy**2, family="student_t", n_realisations=20
        )
        with pytest.raises(LikelihoodError, match=rf"{solver.NAME} cannot add"):
            estimated + GaussianProcessNoise(KERNEL, solver)
        with pytest.raises(LikelihoodError, match=rf"{solver.NAME} cannot add an estimated"):
            solver.with_estimated_covariance(None)


class TestTheOverride:
    def test_the_derived_spacing_and_a_given_one(self) -> None:
        residual = np.array([0.2, -0.5, 0.9, 0.3, -0.2])
        derived = mixture_rule(10 - SIZE, SIZE).step
        exact = score(10, residual)
        assert score(10, residual, quadrature_step=derived) == exact
        assert score(10, residual, quadrature_step=derived / 2.0) == pytest.approx(exact, abs=2e-12)
        coarse = abs(score(10, residual, quadrature_step=3.0 * derived) - exact)
        assert 1e-9 < coarse < 2.0 * error_bound(3.0 * derived, 5.0)
        assert mixture_rule(5, 5).error_bound == pytest.approx(TOLERANCE, rel=1e-6)

    def test_it_is_declared_only_when_it_is_given(self) -> None:
        def spec(**declaration) -> dict:
            return describe_likelihood(composed(10, **declaration)[0])

        plain, given = spec(), spec(quadrature_step=0.1)
        assert plain["fixed_covariance"] == {
            "blocks": [SIZE],
            "family": "student_t",
            "n_realisations": 10,
        }
        assert given["fixed_covariance"]["quadrature_step"] == 0.1
        assert hash_of(plain) == hash_of(spec(quadrature_step=None))
        assert hash_of(given) != hash_of(plain)
        assert hash_of(given) != hash_of(spec(quadrature_step=0.2))

    @pytest.mark.parametrize("step", [0.0, -0.1, math.nan, math.inf, True, "0.1"])
    def test_a_spacing_that_is_not_one(self, step) -> None:
        with pytest.raises(LikelihoodError, match="quadrature_step is a spacing"):
            composed(10, quadrature_step=step)

    @pytest.mark.parametrize("beside", BESIDE)
    @pytest.mark.parametrize(
        ("step", "message"), [(5.0, "not one digit is guaranteed"), (1e-4, "needs .* nodes")]
    )
    def test_a_spacing_that_makes_no_sense_here(self, beside, step, message) -> None:
        with pytest.raises(LikelihoodError, match=message):
            composed(10, beside, quadrature_step=step)

    def test_a_known_covariance_has_no_quadrature(self) -> None:
        with pytest.raises(LikelihoodError, match="only with family='student_t'"):
            FixedCovarianceNoise(COVARIANCE, quadrature_step=0.1)


class TestWhatFloat64Loses:
    """The guarantee is the quadrature's; where the decomposition falls short, it is said."""

    @staticmethod
    def one_sample(scale: float, residual: float, nu: int) -> tuple[float, list[str]]:
        """One sample of unit error beside a matrix of *scale*, scored three times."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            likelihood, predicted, observed = composed(
                nu + 1, (1.0, False), np.array([[scale]]), np.array([residual])
            )
            for _ in range(3):
                value = likelihood.log_prob(predicted, observed)
        return value, [str(w.message) for w in caught if w.category is UserWarning]

    @pytest.mark.parametrize(
        ("residual", "loss"), [(8.0, 6.94), (12.0, 46.1), (20.0, 173.0)], ids=str
    )
    def test_a_tail_too_faint_to_represent(self, residual, loss) -> None:
        """``T = 1e-18``, ``nu = 1``: in exact arithmetic the outlier finds a Cauchy tail."""
        value, messages = self.one_sample(1e-18, residual, 1)
        # Far from the centre the sum's density is the t's own.
        exact = st.t(1, scale=1e-9).logpdf(residual)
        assert exact - value == pytest.approx(loss, rel=0.01)
        (message,) = messages  # once, not three times
        assert message.startswith("ampere.FixedCovarianceNoise: ")
        assert "treated as zero" in message
        reported = float(message.split("by up to about ")[1].split(" ")[0])
        assert loss < reported < 2.0 * loss

    @pytest.mark.parametrize(("scale", "residual"), [(1e-18, 3.0), (1e-6, 8.0), (2.0, 40.0)])
    def test_where_nothing_is_lost_nothing_is_said(self, scale, residual) -> None:
        assert not self.one_sample(scale, residual, 1)[1]

    def test_an_eigenvalue_of_a_few_digits(self) -> None:
        """Fifteen sigma along a direction the matrix has at 1e-13 of the rest."""
        turn = np.linalg.qr(np.random.default_rng(1).standard_normal((3, 3)))[0]
        matrix = (turn * np.array([1.0, 1e-6, 1e-13])) @ turn.T
        for reach, warned in ((1.0, 0), (15.0, 1)):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                score(4, reach * turn[:, 2], (1.0, False), matrix=0.5 * (matrix + matrix.T))
            assert len(caught) == warned

    def test_a_process_far_larger_than_the_matrix(self) -> None:
        """The same loss from a kernel's amplitude, and one warning for the noise model."""
        residual = np.array([1e9, 0.0, 0.0, 0.0, 0.0])
        likelihood, predicted, observed = composed(
            SIZE + 1, (None, True), residual=residual, kernel=Matern32(1e8, 1e-3)
        )
        with pytest.warns(UserWarning, match=r"ampere\.FixedCovarianceNoise: in some direction"):
            likelihood.log_prob(predicted, observed)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            likelihood.log_prob(predicted, observed)
            likelihood.pointwise_log_prob(predicted, observed)

    def test_a_lattice_cut_short(self) -> None:
        likelihood, predicted, observed = composed(
            10**9, "errors", residual=np.full(SIZE, 1e6 * SIGMA)
        )
        with pytest.warns(UserWarning, match="this log-density is a lower bound"):
            assert np.isfinite(likelihood.log_prob(predicted, observed))


def test_a_scored_noise_model_pickles() -> None:
    likelihood, predicted, observed = composed(10, residual=np.full(SIZE, 0.1))
    value = likelihood.log_prob(predicted, observed)
    assert pickle.loads(pickle.dumps(likelihood)).log_prob(predicted, observed) == value
