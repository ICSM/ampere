"""The estimated covariance's quadrature on torch and jax (**W8.28**).

``tests/core/test_scale_mixture.py`` holds the reference path to integrals that
share nothing with it, and ``tests/conformance/test_fixed_covariance.py`` holds every
backend to the same convolution. This file covers what those have no vocabulary
for: the gradient and the Hessian, which each backend is *given* rather than left
to find (a derivative of an eigendecomposition divides by the differences of its
eigenvalues); each backend's transforms over them; the refusal of a third
derivative; and the engines that use them.
"""

from __future__ import annotations

import dataclasses
import importlib
import warnings
from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    LikelihoodError,
    Spectrum,
)
from ampere.core.exceptions import CapabilityError
from ampere.core.scale_mixture import evaluate, mixture_rule
from ampere.inference import NUTSEngine, VIEngine, optimise
from ampere.inference import _optimise
from ampere.inference._optimise import finite_difference_hessian

GRID = np.array([1.0, 1.7, 3.1, 4.0])
SIZE = GRID.size
COVARIANCE = np.array(
    [
        [0.04, 0.03, 0.01, 0.004],
        [0.03, 0.05, 0.02, 0.01],
        [0.01, 0.02, 0.03, 0.015],
        [0.004, 0.01, 0.015, 0.04],
    ]
)
RESIDUAL = np.array([0.1, -0.2, 0.15, 0.05])
#: ``(amplitude, length scale, offset taken from the residual)``.
POINT = np.array([0.3, 1.2, 0.02])

#: The log-density, its gradient and its Hessian at POINT in 50-digit arithmetic
#: (mpmath, outside this repository: the kernel's own derivatives, the mixture's
#: integral by a lattice of a third of the derived spacing). Keyed by
#: ``(realisations, uncertainty, factor on the residual)``.
TRUTH: dict[tuple[int, float, float], tuple[float, list[float], list[list[float]]]] = {
    (5, 0.0, 8.0): (
        -9.641001359837219,
        [0.29642435407500484, -0.09723336045222415, 0.7246188826371821],
        [
            [1.02530409455553, -0.6783780960232219, -0.06937735302499062],
            [-0.6783780960232219, 0.19809741474744114, -0.04665343001140469],
            [-0.06937735302499062, -0.04665343001140469, -0.5273274116264959],
        ],
    ),
    (9, 0.1, 1.0): (
        -0.26833464611764213,
        [-4.912483825544158, 0.06402219140677945, 0.7028528047648477],
        [
            [-2.928508137645144, 1.6039712827359225, -3.559529413401964],
            [1.6039712827359225, -0.1118410928911963, 0.21933073501165049],
            [-3.559529413401964, 0.21933073501165049, -12.680066849989634],
        ],
    ),
    (9, 0.1, 8.0): (
        -14.356580147642138,
        [1.3393235643994224, -0.32805999902468264, 1.3238727266877182],
        [
            [5.1332271817582855, -2.4255782257848097, -0.08623120771019235],
            [-2.4255782257848097, 0.673936192674382, -0.15212928824910696],
            [-0.08623120771019235, -0.15212928824910696, -1.0189027905570462],
        ],
    ),
    (54, 0.0, 8.0): (
        -45.457926641686626,
        [60.18609888310578, -12.88063168703613, 6.573727495566962],
        [
            [353.4611804756039, -129.76550948772731, -6.631154690398829],
            [-129.76550948772731, 33.785958330370036, -2.50933816159421],
            [-6.631154690398829, -2.50933816159421, -7.304210057242424],
        ],
    ),
}


@dataclasses.dataclass(frozen=True)
class Kit:
    """One backend's pieces and transforms, by name, so no row names a library."""

    name: str
    module: Any

    @property
    def mixture(self) -> Any:
        return importlib.import_module(f"ampere.backends.{self.name}._mixture")

    def array(self, values: Any) -> Any:
        if self.name == "torch":
            torch = importlib.import_module("torch")
            return torch.as_tensor(np.array(values, dtype=float))
        return importlib.import_module("jax.numpy").asarray(np.array(values, dtype=float))

    def grad(self, function: Callable[[Any], Any]) -> Callable[[Any], Any]:
        if self.name == "torch":
            return importlib.import_module("torch").func.grad(function)
        return importlib.import_module("jax").grad(function)

    def jacobian(self, function: Callable[[Any], Any]) -> Callable[[Any], Any]:
        """Reverse mode, on both."""
        if self.name == "torch":
            return importlib.import_module("torch").func.jacrev(function)
        return importlib.import_module("jax").jacrev(function)

    def hessian(self, function: Callable[[Any], Any]) -> Callable[[Any], Any]:
        """The one ``ampere.inference.optimise`` calls: forward over reverse on jax."""
        if self.name == "torch":
            torch = importlib.import_module("torch")
            return lambda x: torch.autograd.functional.hessian(function, x)
        return importlib.import_module("jax").hessian(function)

    def mapped(self, function: Callable[[Any], Any]) -> Callable[[Any], Any]:
        if self.name == "torch":
            return importlib.import_module("torch").vmap(function)
        jax = importlib.import_module("jax")
        return jax.jit(jax.vmap(function))


def _installed_kits() -> list[Kit]:
    found: list[Kit] = []
    for name in ("jax", "torch"):
        try:
            module = importlib.import_module(f"ampere.backends.{name}")
        except ImportError:  # the extra is not installed in this environment
            continue
        if name == "jax":
            module.configure_x64()
        found.append(Kit(name, module))
    return found


KITS = _installed_kits()

pytestmark = pytest.mark.skipif(not KITS, reason="neither torch nor jax is installed here")


@pytest.fixture(scope="module", params=KITS, ids=[kit.name for kit in KITS])
def kit(request: pytest.FixtureRequest) -> Kit:
    return request.param


def density(
    kit: Kit, count: int, sigma: float, factor: float = 1.0, *, gp: bool = True
) -> Callable[[Any], Any]:
    """``log p`` as a function of POINT, through the solver a native problem calls."""
    observed = Spectrum(
        GRID * u.um,
        np.zeros(SIZE) * u.Jy,
        uncertainty=np.full(SIZE, sigma) * u.Jy if sigma else None,
    )
    kernel = kit.module.Matern32(1.0, 1.0)
    noise = kit.module.FixedCovarianceNoise(
        COVARIANCE * u.Jy**2, family="student_t", n_realisations=count
    )
    if gp:
        noise = noise + kit.module.GaussianProcessNoise(kernel)
    retain = np.ones(SIZE, dtype=bool)
    solver = noise.solver_for(observed, retain)
    variance = kit.array(noise.sigma(observed, retain, {}) ** 2)
    entry = "log_marginal_likelihood_" + ("native" if kit.name == "torch" else "jax")

    def evaluate(theta: Any) -> Any:
        residual = kit.array(factor * RESIDUAL) - theta[2]
        values = {"amplitude": theta[0], "length_scale": theta[1]}
        return getattr(solver, entry)(kernel, kit.array(GRID[:, None]), residual, variance, values)

    return evaluate


def differences(function: Callable[[float], float], step: float = 1e-3) -> float:
    """The five-point derivative at zero."""
    near, far = function(step) - function(-step), function(2 * step) - function(-2 * step)
    return (8.0 * near - far) / (12.0 * step)


class TestAgainstFiftyDigits:
    @pytest.mark.parametrize("key", TRUTH, ids=str)
    def test_the_value_the_gradient_and_the_hessian(self, kit: Kit, key) -> None:
        value, gradient, hessian = TRUTH[key]
        function, at = density(kit, *key), kit.array(POINT)
        assert float(function(at)) == pytest.approx(value, abs=2e-12)
        found = np.asarray(kit.grad(function)(at))
        assert found == pytest.approx(np.array(gradient), rel=1e-11, abs=1e-11)
        for route in (kit.hessian(function), kit.jacobian(kit.grad(function))):
            curvature = np.asarray(route(at))
            assert curvature == pytest.approx(np.array(hessian), rel=1e-10, abs=1e-10)


class TestTheDerivativesAreWritten:
    """Where one found by differentiating a decomposition would be infinite, or noise."""

    @pytest.mark.parametrize("which", ["equal eigenvalues", "singular rest", "singular matrix"])
    def test_a_degenerate_pencil(self, kit: Kit, which) -> None:
        rng = np.random.default_rng(828)
        size, rule = 5, mixture_rule(4, 5)
        half = rng.standard_normal((size, 2))
        thin, square = half @ half.T, rng.standard_normal((size, size))
        scale, rest, change = {
            "equal eigenvalues": (np.eye(size), np.eye(size), 0.5 * (square + square.T)),
            "singular rest": (np.eye(size), thin, 0.5 * thin),
            "singular matrix": (thin, np.eye(size), 0.5 * (square + square.T)),
        }[which]
        residual, moved = 2.0 * rng.standard_normal(size), rng.standard_normal(size)

        def along(t: Any) -> Any:
            return kit.mixture.log_density(
                rule,
                kit.array(scale),
                kit.array(scale + rest) + t * kit.array(change),
                kit.array(residual) + t * kit.array(moved),
            )

        slope = kit.grad(along)
        assert float(slope(kit.array(0.0))) == pytest.approx(
            differences(lambda t: float(along(kit.array(t)))), abs=1e-9
        )
        assert float(kit.grad(slope)(kit.array(0.0))) == pytest.approx(
            differences(lambda t: float(slope(kit.array(t)))), abs=1e-8
        )

    def test_beside_uncertainties_alone(self, kit: Kit) -> None:
        """No kernel, so the decomposition is a constant and the solver a third one."""
        function = density(kit, 9, 0.1, gp=False)

        def along(t: Any) -> Any:
            return function([0.0, 0.0, t])

        slope = kit.grad(along)
        at = kit.array(0.0)
        assert float(slope(at)) == pytest.approx(
            differences(lambda t: float(along(kit.array(t)))), abs=1e-8
        )
        expected = differences(lambda t: float(slope(kit.array(t))))
        assert float(kit.grad(slope)(at)) == pytest.approx(expected, abs=1e-7)
        assert float(kit.hessian(along)(at)) == pytest.approx(expected, abs=1e-7)
        with pytest.raises(CapabilityError, match="first and second derivatives"):
            kit.grad(kit.grad(slope))(at)

    @pytest.mark.parametrize("gp", [True, False])
    def test_mapped_over_points(self, kit: Kit, gp) -> None:
        """Each point keeps its own window of nodes: the residuals differ thirtyfold."""
        function = density(kit, 9, 0.1, gp=gp)
        points = np.array([[0.3, 1.2, 0.02], [0.1, 2.0, 3.0], [1.0, 0.4, -0.1]])
        values = np.asarray(kit.mapped(function)(kit.array(points)))
        slopes = np.asarray(kit.mapped(kit.grad(function))(kit.array(points)))
        for row, value, slope in zip(points, values, slopes, strict=True):
            assert value == pytest.approx(float(function(kit.array(row))), abs=1e-12)
            alone = np.asarray(kit.grad(function)(kit.array(row)))
            assert slope == pytest.approx(alone, abs=1e-11)

    def test_a_third_derivative_is_refused_by_name(self, kit: Kit) -> None:
        function = density(kit, 9, 0.1)
        third = kit.jacobian(kit.jacobian(kit.jacobian(function)))
        with pytest.raises(CapabilityError, match="first and second derivatives"):
            third(kit.array(POINT))
        assert issubclass(CapabilityError, NotImplementedError)

    @pytest.mark.parametrize("scale", [1e-15, 1e6])
    def test_eigenvalues_that_rounding_could_hide_or_invent(self, kit: Kit, scale) -> None:
        """A faint matrix keeps its tails, and one of rank two in five gets no third."""
        size, rank = 5, 5 if scale < 1.0 else 2
        present = np.arange(size) < rank
        turn = np.linalg.qr(np.random.default_rng(828).standard_normal((size, size)))[0]
        own = scale * np.linspace(0.5, 2.0, size) * present
        matrix = (turn * own) @ turn.T
        z = np.array([6.0, -8.0, 7.0, 9.0, -6.0])
        found = kit.mixture.log_density(
            mixture_rule(5, size, rank=rank),
            kit.array(matrix),
            kit.array(np.eye(size) + matrix),
            kit.array(turn @ (z * np.sqrt(1.0 + own))),
        )
        expected = evaluate(mixture_rule(5, size), own / (1.0 + own), z).log_density
        expected -= 0.5 * np.sum(np.log1p(own))
        assert float(found) == pytest.approx(expected, abs=1e-7)

    def test_no_factorisation_is_no_density_and_no_slope(self, kit: Kit) -> None:
        """As ``DenseGP`` alone: ``-inf``, whose gradient is NaN and not a stationary zero."""
        function = density(kit, 9, 0.1)
        assert float(function(kit.array([np.nan, 1.0, 0.0]))) == -np.inf
        for refused in ([np.nan, 1.0, 0.0], [1e200, 1.0, 0.0]):
            assert np.isnan(np.asarray(kit.grad(function)(kit.array(refused)))[0])

    def test_less_than_float64_is_refused(self, kit: Kit) -> None:
        if kit.name == "torch":
            single = {"TENSOR_DTYPE": importlib.import_module("torch").float32}
            solver = type("SingleDenseGP", (kit.module.DenseGP,), single)()
        else:
            solver = kit.module.DenseGP(precision="float32")
        noise = kit.module.FixedCovarianceNoise(
            COVARIANCE * u.Jy**2, family="student_t", n_realisations=9
        )
        with pytest.raises(LikelihoodError, match="needs float64"):
            noise + kit.module.GaussianProcessNoise(kit.module.Matern32(1.0, 1.0), solver)

    def test_less_than_float64_beside_uncertainties_alone(self, kit: Kit) -> None:
        if kit.name != "torch":
            pytest.skip("a jax noise model has no precision of its own")
        single = importlib.import_module("torch").float32
        noise = kit.module.FixedCovarianceNoise(
            COVARIANCE * u.Jy**2, family="student_t", n_realisations=9, dtype=single
        )
        errors = np.full(SIZE, 0.1) * u.Jy
        everything = np.ones(SIZE, dtype=bool)
        with pytest.raises(LikelihoodError, match="needs float64"):
            noise.solver_for(Spectrum(GRID * u.um, RESIDUAL * u.Jy, uncertainty=errors), everything)
        # With nothing beside it there is no quadrature, and nothing changes.
        assert noise.solver_for(Spectrum(GRID * u.um, RESIDUAL * u.Jy), everything).terms


def problem(kit: Kit, *, gp: bool = True) -> FittingProblem:
    """A power law, a process and a covariance measured from sixteen realisations."""
    rng = np.random.default_rng(3)
    grid = np.linspace(1.0, 8.0, 12)
    truth = 0.05**2 * 0.5 ** np.abs(np.subtract.outer(grid, grid))
    drawn = rng.multivariate_normal(np.zeros(12), truth, size=17)
    values = 2.0 * grid**-0.5 + drawn[0] + 0.05 * np.sin(grid)
    observed = Spectrum(grid * u.um, values * u.Jy, uncertainty=np.full(12, 0.02) * u.Jy)
    noise = kit.module.FixedCovarianceNoise(
        np.cov(drawn[1:], rowvar=False) * u.Jy**2, family="student_t", n_realisations=16
    )
    if gp:
        noise = noise + kit.module.GaussianProcessNoise(
            kit.module.Matern32(st.lognorm(0.7, scale=0.05), st.lognorm(0.5, scale=2.0))
        )
    model = kit.module.PowerLaw(grid, norm=st.norm(2.0, 0.5), index=st.norm(-0.5, 0.3))
    dataset = Dataset(
        observed, Instrument(()), Likelihood(GaussianFamily(), noise), label="spectrum"
    )
    return FittingProblem(model, [dataset], seed=828)


@pytest.fixture(scope="module")
def composed(kit: Kit) -> FittingProblem:
    return problem(kit)


@pytest.fixture(scope="module")
def mode(composed: FittingProblem) -> Any:
    return optimise(composed, method="map")


class TestTheEngines:
    def test_the_mode_and_the_curvature_there(self, composed, mode) -> None:
        """``optimise`` differentiates twice; the numpy path, differenced, agrees."""
        assert mode.converged
        assert mode.covariance is not None
        direct = finite_difference_hessian(
            lambda v: -composed.log_prob_unconstrained(v), np.asarray(mode.unconstrained)
        )
        assert mode.covariance == pytest.approx(np.linalg.inv(direct), rel=0.02, abs=1e-6)

    @pytest.mark.parametrize("gp", [True, False])
    def test_the_curvature_is_the_written_one(self, kit: Kit, gp, monkeypatch) -> None:
        """Not the central differences that ``optimise`` falls back on without a Hessian."""

        def fall_back(*_: Any) -> Any:
            raise AssertionError("the gradient was differenced")

        monkeypatch.setattr(_optimise, "gradient_difference_hessian", fall_back)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = optimise(problem(kit, gp=gp), method="map")
        assert found.covariance is not None
        assert "differences" not in found.message

    def test_nuts_and_vi_find_the_same_posterior(self, composed, mode) -> None:
        """Against importance sampling from the mode, which uses no gradient at all."""
        rng = np.random.default_rng(1)
        proposal = st.multivariate_t(np.asarray(mode.unconstrained), 1.5 * mode.covariance, df=5)
        points = proposal.rvs(4000, random_state=rng)
        logs = np.array([composed.log_prob_unconstrained(v) for v in points])
        logs = logs - proposal.logpdf(points)
        weights = np.exp(logs - logs.max())
        weights /= weights.sum()
        assert 1.0 / np.sum(weights**2) > 800.0
        physical = np.array([composed.mapping.merged.constrain(v) for v in points])
        names = list(composed.mapping.merged.free_names)
        mean = weights @ physical
        spread = np.sqrt(weights @ (physical - mean) ** 2)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sampled = NUTSEngine(composed).run(300, warmup=300, chains=1, progress=False)
            fitted = VIEngine(composed).run(draws=1000, steps=1500)
        for index, name in enumerate(names):
            chain = np.asarray(sampled["posterior"][name]).ravel()
            assert np.mean(chain) == pytest.approx(mean[index], abs=0.4 * spread[index]), name
            assert 0.6 < np.std(chain) / spread[index] < 1.6, name
            guide = np.asarray(fitted["posterior"][name]).ravel()
            assert np.mean(guide) == pytest.approx(mean[index], abs=0.6 * spread[index]), name
            assert 0.4 < np.std(guide) / spread[index] < 2.0, name
