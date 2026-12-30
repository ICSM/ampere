"""An estimated covariance beside other noise: the exact marginal (**W8.28**).

The reference path of ``likelihoods.md`` §5's quadrature, against integrals that
share nothing with it: a dense factorisation per node and scipy's adaptive rule,
or draws in which the Student-t is made from a Wishart sample and no scale
variable appears.
"""

from __future__ import annotations

import csv
import itertools
import logging
import math
import pathlib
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
    IndependentNoise,
    JointGaussianProcessNoise,
    Likelihood,
    LikelihoodError,
    Matern32,
    QuasisepGP,
    RotationCoupling,
    Spectrum,
    VecchiaGP,
)
from ampere.core.fixed_covariance import _log_gamma_ratio, _rule
from ampere.core.scale_mixture import (
    TOLERANCE,
    error_bound,
    evaluate,
    fewest_nodes,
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

    @pytest.mark.parametrize("swapped", [False, True])
    def test_a_second_process_or_a_joint_one(self, swapped) -> None:
        summed = FixedCovarianceNoise(
            COVARIANCE, family="student_t", n_realisations=20
        ) + GaussianProcessNoise(KERNEL)
        joint = JointGaussianProcessNoise(
            KERNEL, datasets=("a", "b"), coupling=RotationCoupling(0.3, 0.0, 0.0)
        )
        for other_noise, message in (
            (
                GaussianProcessNoise(KERNEL),
                r"GaussianProcessNoise\(Sum\(first_kernel, second_kernel",
            ),
            (joint, "the noise of a joint group"),
            (IndependentNoise(), "uncertainties are already in the sum"),
        ):
            pair = (other_noise, summed) if swapped else (summed, other_noise)
            with pytest.raises(LikelihoodError, match=message):
                pair[0] + pair[1]
        with pytest.raises(TypeError):
            summed + 1.0


class TestTheOverride:
    def test_the_derived_spacing_and_a_given_one(self) -> None:
        residual = np.array([0.2, -0.5, 0.9, 0.3, -0.2])
        rule = mixture_rule(10 - SIZE, SIZE)
        assert rule.error_bound == pytest.approx(TOLERANCE, rel=1e-6)
        exact = score(10, residual)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert score(10, residual, quadrature_step=rule.step) == exact
            half = score(10, residual, quadrature_step=rule.step / 2.0)
        assert half == pytest.approx(exact, abs=2e-12)

    def test_one_coarser_than_the_derived_warns_with_its_bound(self) -> None:
        """Once, at construction, where the bound is already known: a mask does not move it."""
        step = largest_step(5.0, 1e-7)
        with pytest.warns(UserWarning, match=r"ampere\..* by 1e-07 only") as w:
            likelihood, predicted, observed = composed(
                10, residual=np.array([0.2, -0.5, 0.9, 0.3, -0.2]), quadrature_step=step
            )
        assert len(w) == 1
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            coarse = likelihood.log_prob(predicted, observed)
        assert 1e-12 < abs(coarse - score(10, np.array([0.2, -0.5, 0.9, 0.3, -0.2]))) < 1e-7
        for size in (1, 3, SIZE):
            assert mixture_rule(10 - size, size, step).error_bound == pytest.approx(1e-7)

    @pytest.mark.parametrize("step", [1.01, 1.5, 5.0])
    def test_one_past_a_millionth_is_refused_at_construction(self, step) -> None:
        """1.5 moved a log-density by 0.19 while its bound, 0.55, was below one."""
        if step == 1.01:
            step *= largest_step(5.0, 1e-6)
        with pytest.raises(LikelihoodError, match=r"too coarse: .* the most accepted is 1e-06"):
            FixedCovarianceNoise(
                COVARIANCE, family="student_t", n_realisations=10, quadrature_step=step
            )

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
        assert hash_of(given) != hash_of(spec(quadrature_step=0.05))

    @pytest.mark.parametrize("step", [0.0, -0.1, math.nan, math.inf, True, "0.1", 10**400])
    def test_a_spacing_that_is_not_one(self, step) -> None:
        with pytest.raises(LikelihoodError, match="quadrature_step is a spacing"):
            composed(10, quadrature_step=step)

    @pytest.mark.parametrize("beside", BESIDE)
    def test_one_so_fine_that_the_nodes_run_away(self, beside) -> None:
        with pytest.raises(LikelihoodError, match=r"needs .* nodes .* where the limit is 4096"):
            composed(10, beside, quadrature_step=1e-4)

    @pytest.mark.parametrize("keyword", ["quadrature_step", "quadrature_tolerance"])
    def test_a_known_covariance_has_no_quadrature(self, keyword) -> None:
        with pytest.raises(LikelihoodError, match=f"takes {keyword} only with family='student_t'"):
            FixedCovarianceNoise(COVARIANCE, **{keyword: 1e-7})
        known = FixedCovarianceNoise(COVARIANCE)
        assert known.quadrature_spacing is known.quadrature_nodes is known.quadrature_bound is None
        assert repr(known) == "FixedCovarianceNoise(5x5)"

    def test_a_tolerance_and_a_step_are_one_setting(self) -> None:
        with pytest.raises(LikelihoodError, match=r"both quadrature_tolerance and .* Pass one"):
            composed(10, quadrature_tolerance=1e-8, quadrature_step=0.1)

    @pytest.mark.parametrize("tolerance", [0.0, -1e-9, math.nan, math.inf, True, "1e-9", 10**400])
    def test_a_tolerance_that_is_not_one(self, tolerance) -> None:
        with pytest.raises(LikelihoodError, match="quadrature_tolerance is the most"):
            composed(10, quadrature_tolerance=tolerance)

    def test_a_tolerance_past_a_millionth_is_refused(self) -> None:
        composed(10, quadrature_tolerance=1e-6)
        with pytest.raises(LikelihoodError, match=r"too loose: the most accepted is 1e-06 nats"):
            composed(10, quadrature_tolerance=1.01e-6)

    def test_a_tolerance_so_fine_that_the_nodes_run_away(self) -> None:
        with pytest.raises(LikelihoodError, match=r"needs .* nodes .* Leave quadrature_tolerance"):
            composed(6, quadrature_tolerance=1e-300)
        with pytest.raises(LikelihoodError, match=r"too small a number to share between 2 blocks"):
            FixedCovarianceNoise(
                [COVARIANCE] * 2,
                family="student_t",
                n_realisations=10,
                quadrature_tolerance=5e-324,
            )

    def test_too_many_nodes_are_refused_only_where_they_are_used(self) -> None:
        """A matrix with nothing beside it has a closed form, whatever the setting."""
        plain = score(6, SD, (None, False))
        fine = {"quadrature_step": 1e-4}
        assert score(6, SD, (None, False), **fine) == plain
        noise = FixedCovarianceNoise(COVARIANCE, family="student_t", n_realisations=6, **fine)
        assert noise.quadrature_nodes is None
        assert "quadrature_nodes=None" in repr(noise)

    def test_one_degree_of_freedom_and_thousands_of_samples(self) -> None:
        """The derived spacing itself passes the limit: scored alone, refused by its cause."""
        size = 3500
        likelihood, predicted, observed = composed(size + 1, (None, False), np.eye(size))
        expected = _log_gamma_ratio(0.5, 0.5 * size) - 0.5 * size * math.log(size * math.pi)
        assert likelihood.log_prob(predicted, observed) == pytest.approx(expected, abs=1e-6)
        noise = likelihood.noise
        assert (noise.quadrature_nodes, noise.quadrature_step) == (None, None)
        with pytest.raises(LikelihoodError, match="N - p = 1, that many samples") as refused:
            _rule(size, size + 1, noise.quadrature_spacing, size)
        assert "quadrature_" not in str(refused.value)

    @pytest.mark.parametrize("count", [6, 10, 57, 450, 5000])
    @pytest.mark.parametrize("blocks", [1, 3])
    def test_the_default_tolerance_is_the_default(self, count, blocks) -> None:
        def described(**setting) -> dict:
            matrix = COVARIANCE if blocks == 1 else [COVARIANCE] * blocks
            return FixedCovarianceNoise(
                matrix, family="student_t", n_realisations=count, **setting
            ).describe_covariance()

        assert described(quadrature_tolerance=blocks * TOLERANCE) == described()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            near = largest_step(0.5 * count) * (1.0 + 4e-16)
            assert described(quadrature_step=near) == described()

    @pytest.mark.parametrize("count", [6, 10, 57, 450, 5000])
    @pytest.mark.parametrize("tolerance", [1e-15, 3e-10, 1e-6])
    def test_a_tolerance_does_not_hash_a_machines_last_bits(
        self, count, tolerance, monkeypatch
    ) -> None:
        """What another machine's logarithm would do to the spacing, done to it here."""

        def made() -> FixedCovarianceNoise:
            return FixedCovarianceNoise(
                COVARIANCE,
                family="student_t",
                n_realisations=count,
                quadrature_tolerance=tolerance,
            )

        here = made()
        recorded = here.describe_covariance()["quadrature_step"]
        assert recorded == here.quadrature_spacing == float(f"{recorded:.6g}")
        assert 0.999 * tolerance < here.quadrature_bound <= tolerance
        for off in (1.0 - 1e-15, 1.0 + 1e-15):
            monkeypatch.setattr(
                "ampere.core.fixed_covariance.largest_step",
                lambda *given, off=off: largest_step(*given) * off,
            )
            assert made().describe_covariance() == here.describe_covariance()

    @pytest.mark.parametrize("beside", BESIDE)
    @pytest.mark.parametrize("tolerance", [1e-15, 1e-9, 1e-6])
    @pytest.mark.filterwarnings("ignore:.*quadrature_step=.* is coarser:UserWarning")
    def test_a_tolerance_is_the_step_it_resolves_to(self, beside, tolerance) -> None:
        """The same number to the last bit, the same hash, and within what was asked."""
        residual = np.array([0.2, -0.5, 0.9, 0.3, -0.2])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = score(10, residual, beside, quadrature_tolerance=tolerance)
            noise = FixedCovarianceNoise(
                COVARIANCE, family="student_t", n_realisations=10, quadrature_tolerance=tolerance
            )
        step = noise.quadrature_spacing
        assert found == score(10, residual, beside, quadrature_step=step)
        assert abs(found - score(10, residual, beside)) <= tolerance + 1e-13
        specs = [
            describe_likelihood(composed(10, beside, **setting)[0])
            for setting in ({"quadrature_tolerance": tolerance}, {"quadrature_step": step})
        ]
        assert hash_of(specs[0]) == hash_of(specs[1])
        assert hash_of(specs[0]) != hash_of(describe_likelihood(composed(10, beside)[0]))

    def test_the_derived_spacing_given_by_hand_is_the_default(self) -> None:
        plain = describe_likelihood(composed(10)[0])
        given = describe_likelihood(composed(10, quadrature_step=largest_step(5.0))[0])
        assert hash_of(given) == hash_of(plain)

    @pytest.mark.parametrize("blocks", [1, 3])
    def test_what_was_resolved_is_shown(self, blocks) -> None:
        matrix = COVARIANCE if blocks == 1 else [COVARIANCE] * blocks

        def made(**setting) -> FixedCovarianceNoise:
            return FixedCovarianceNoise(matrix, family="student_t", n_realisations=10, **setting)

        noise = made(quadrature_tolerance=1e-8)
        assert (noise.quadrature_tolerance, noise.quadrature_step) == (1e-8, None)
        assert 0.999e-8 < noise.quadrature_bound <= 1e-8
        rule = mixture_rule(10 - SIZE, SIZE, noise.quadrature_spacing)
        used = evaluate(rule, np.full(SIZE, 0.5), np.zeros(SIZE)).weights.size
        assert noise.quadrature_nodes == blocks * fewest_nodes(rule) == blocks * used
        for shown in (
            f"quadrature_spacing={noise.quadrature_spacing:.6g}",
            f"quadrature_nodes={noise.quadrature_nodes}",
            "quadrature_bound=1e-08 nats",
        ):
            assert shown in repr(noise)
        plain, given = made(), made(quadrature_step=0.1)
        assert plain.quadrature_spacing == largest_step(5.0)
        assert plain.quadrature_bound == pytest.approx(blocks * TOLERANCE, rel=1e-6)
        assert (given.quadrature_tolerance, given.quadrature_step) == (None, 0.1)
        assert given.quadrature_spacing == 0.1
        assert given.quadrature_nodes > plain.quadrature_nodes > noise.quadrature_nodes

    @pytest.mark.parametrize(
        ("setting", "origin"),
        [
            ({}, "derived"),
            ({"quadrature_tolerance": 1e-8}, "from quadrature_tolerance=1e-08"),
            ({"quadrature_step": 0.1}, "as given by quadrature_step"),
        ],
    )
    def test_it_is_logged_once_whichever_way_it_was_set(self, setting, origin, caplog) -> None:
        with caplog.at_level(logging.INFO, logger="ampere"):
            likelihood, predicted, observed = composed(10, **setting)
            for _ in range(3):
                likelihood.log_prob(predicted, observed)
        records = [r for r in caplog.records if "FixedCovarianceNoise" in r.getMessage()]
        assert [(r.name, r.levelname) for r in records] == [("ampere.core", "INFO")]
        message = records[0].getMessage()
        noise = FixedCovarianceNoise(COVARIANCE, family="student_t", n_realisations=10, **setting)
        assert f"spacing {noise.quadrature_spacing:.6g} ({origin})" in message
        assert f"nodes {noise.quadrature_nodes} or more" in message
        assert f"at most {noise.quadrature_bound:.2g} nats" in message

    @pytest.mark.parametrize(("name", "count"), [("small", 35), ("large", 450), ("errors", 450)])
    def test_the_tables_of_the_user_page_are_what_the_code_resolves(self, name, count) -> None:
        plots = pathlib.Path(__file__).parents[2] / "docs" / "source" / "plots"
        with (plots / f"quadrature_{name}.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        size = {"small": 30, "large": 400, "errors": 400}[name]
        for row in rows:
            asked = row["tolerance (nats)"]
            setting = {} if asked == "default" else {"quadrature_tolerance": float(asked)}
            noise = FixedCovarianceNoise(
                np.eye(size), family="student_t", n_realisations=count, **setting
            )
            assert row["step"] == f"{noise.quadrature_spacing:.4f}"
            assert row["nodes"] == str(noise.quadrature_nodes)
            assert row["bound (nats)"] == f"{noise.quadrature_bound:.1e}"
        assert len(rows) == 6


def diagonal_truth(scale: np.ndarray, residual: np.ndarray, nu: float) -> float:
    """``diag(scale)`` beside unit errors: the integral with no linear algebra in it."""
    v = np.linspace(-90.0, 6.0, 960001)
    logs = -0.5 * nu * (np.exp(v) - v)
    for t, r in zip(scale, residual, strict=True):
        variance = 1.0 + t * np.exp(-v)
        logs -= 0.5 * (np.log(variance) + r * r / variance)
    top = logs.max()
    constant = 0.5 * nu * math.log(0.5 * nu) - math.lgamma(0.5 * nu)
    total = float(top) + math.log(float(np.sum(np.exp(logs - top))) * (v[1] - v[0]))
    return total + constant - 0.5 * len(scale) * math.log(2.0 * math.pi)


class TestWhatFloat64Loses:
    """The guarantee is the quadrature's; where the decomposition falls short, it is said."""

    @staticmethod
    def scored(scale: np.ndarray, residual: np.ndarray, nu: int) -> tuple[float, list[str]]:
        """Unit errors beside the t of scale matrix *scale*, scored three times."""
        size = len(residual)
        observed = Spectrum(
            np.arange(1.0, size + 1.0) * u.um, residual * u.Jy, uncertainty=np.ones(size) * u.Jy
        )
        noise = FixedCovarianceNoise(
            scale * nu / (nu + size - 1.0) * u.Jy**2, family="student_t", n_realisations=nu + size
        )
        likelihood = Likelihood(GaussianFamily(), noise)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for _ in range(3):
                value = likelihood.log_prob(observed.with_values(np.zeros(size)), observed)
        return value, [str(w.message) for w in caught if w.category is UserWarning]

    @pytest.mark.parametrize("size", [1, 30, 100])
    @pytest.mark.parametrize("scale", [1e-18, 1e-15, 1e-14, 1e-10])
    @pytest.mark.parametrize(("nu", "reach"), [(1, 20.0), (5, 6.0), (5, 3.0)])
    def test_a_matrix_far_below_the_rest_keeps_its_tail(self, size, scale, nu, reach) -> None:
        """A misfit in every sample at once: 28 to 203 nats were lost here in silence."""
        spread = scale * np.random.default_rng(7).uniform(0.5, 2.0, size)
        residual = np.full(size, reach)
        value, messages = self.scored(np.diag(spread), residual, nu)
        assert value == pytest.approx(diagonal_truth(spread, residual, nu), rel=1e-11, abs=1e-9)
        assert not messages

    def test_a_matrix_with_no_direction_to_spare(self) -> None:
        """Rank two in five, a million times the errors: rounding is not a third direction."""
        rng = np.random.default_rng(828)
        half = 1e3 * rng.standard_normal((SIZE, 2))
        rotation = np.linalg.qr(half, mode="complete")[0]
        # Beside unit errors the pencil is the matrix's own: two t directions, three normal.
        inner = np.linalg.eigvalsh(half.T @ half)
        z = np.array([0.5, -1.0, 9.0, -12.0, 15.0])
        scale = half @ half.T
        vectors = np.linalg.eigh(rotation[:, :2].T @ scale @ rotation[:, :2])[1]
        residual = rotation[:, :2] @ vectors @ z[:2] + rotation[:, 2:] @ z[2:]
        value, messages = self.scored(scale, residual, 2)
        expected = diagonal_truth(np.append(inner, np.zeros(3)), z, 2)
        assert value == pytest.approx(expected, abs=1e-7)
        assert not messages

    @pytest.mark.parametrize("reach", [0.0, 20.0])
    def test_a_direction_lost_beside_another_is_said_once(self, reach) -> None:
        """Whatever the residual: the next one may be the outlier."""
        scale = np.array([1.0, 1.0, 1e-18])
        residual = np.array([0.1, -0.2, reach])
        value, messages = self.scored(np.diag(scale), residual, 1)
        (message,) = messages  # once, not three times
        assert message.startswith("ampere.FixedCovarianceNoise: ")
        assert "treated as zero" in message
        assert "set their rows and columns of the matrix to zero" in message
        short = diagonal_truth(scale, residual, 1) - value
        assert short > 100.0 if reach else abs(short) < 1e-9
        # The remedy it names: the same density, declared, and nothing to say.
        struck, silent = self.scored(np.diag([1.0, 1.0, 0.0]), residual, 1)
        assert struck == pytest.approx(value, abs=1e-9)
        assert not silent

    def test_ordinary_problems_are_silent(self) -> None:
        rng = np.random.default_rng(11)
        for size, nu, ratio, reach in itertools.product(
            (5, 30), (1, 5, 30), (1e-4, 1.0, 1e4), (1.0, 6.0)
        ):
            half = rng.standard_normal((size, size + 3))
            _, messages = self.scored(
                ratio * half @ half.T / size, reach * rng.standard_normal(size), nu
            )
            assert not messages, (size, nu, ratio, reach)

    def test_a_process_far_larger_than_the_matrix(self) -> None:
        """The same loss from a kernel's amplitude, and one warning for the noise model."""
        likelihood, predicted, observed = composed(
            SIZE + 1, residual=np.full(SIZE, 0.1), kernel=Matern32(1e7, 1e6)
        )
        with pytest.warns(UserWarning, match=r"ampere\.FixedCovarianceNoise: relative to the"):
            likelihood.log_prob(predicted, observed)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            likelihood.log_prob(predicted, observed)
            likelihood.pointwise_log_prob(predicted, observed)

    def test_a_lattice_cut_short(self) -> None:
        likelihood, predicted, observed = composed(
            10**9, "errors", residual=np.full(SIZE, 1e6 * SIGMA)
        )
        with pytest.warns(UserWarning, match="this log-density is too low"):
            assert np.isfinite(likelihood.log_prob(predicted, observed))


def test_a_scored_noise_model_pickles() -> None:
    likelihood, predicted, observed = composed(10, residual=np.full(SIZE, 0.1))
    value = likelihood.log_prob(predicted, observed)
    assert pickle.loads(pickle.dumps(likelihood)).log_prob(predicted, observed) == value
