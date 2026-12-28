"""``QuasisepGP`` under ``optimise(method="map")``: the covariance without a Hessian (W8.38).

celerite2's compiled recursions have a first derivative and no second. On torch
the missing one was taken as zero, silently; on jax (default provider) it
raised after the fit. Now it is refused by name on torch, and on both the
optimiser differences the exact gradient and says so, once per fit.
"""

from __future__ import annotations

import importlib
import importlib.util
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
    Likelihood,
    Matern32,
    Parameter,
    Spectrum,
)
from ampere.core.exceptions import CapabilityError
from ampere.inference import HessianFallbackWarning, _optimise, optimise
from ampere.inference._optimise import (
    _fallback_hessian,
    _lacks_second_derivative,
    finite_difference_hessian,
    gradient_difference_hessian,
)
from ampere.results import Optimum

GRID = np.linspace(1.0, 11.5, 80)


@pytest.fixture(params=["torch", "jax"])
def native(request: pytest.FixtureRequest) -> Any:
    if importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    module = importlib.import_module(f"ampere.backends.{request.param}")
    if request.param == "jax":
        module.configure_x64()
    return module


def problem_on(native: Any, solver: Any, signal_to_noise: float, model: Any = None) -> Any:
    """A power law and a Matern-3/2 process: five free parameters, a mode inside the priors."""
    kernel = Matern32(0.4, 2.0)
    covariance = np.asarray(kernel.value(np.abs(GRID[:, None] - GRID), kernel.resolve({})), float)
    sigma = np.full(GRID.size, 1.0 / signal_to_noise)
    rng = np.random.default_rng(11)
    flux = 2.0 / GRID + np.linalg.cholesky(covariance + 1e-12 * np.eye(GRID.size)) @ (
        rng.standard_normal(GRID.size)
    )
    flux += sigma * rng.standard_normal(GRID.size)
    noise = native.GaussianProcessNoise(
        native.Matern32(st.lognorm(0.5, scale=0.4), st.lognorm(0.5, scale=2.0)),
        solver,
        scale=st.lognorm(0.3),
    )
    likelihood = Likelihood(GaussianFamily(), noise)
    if model is None:
        model = native.PowerLaw(
            GRID, norm=st.norm(2.0, 0.5), index=st.uniform(-2.5, 3.0), reference_wavelength=1.0
        )
    observed = Spectrum(GRID * u.um, flux * u.Jy, uncertainty=sigma * u.Jy)
    return FittingProblem(model, [Dataset(observed, likelihood=likelihood)], seed=3)


def fitted(problem: Any) -> tuple[Optimum, list[warnings.WarningMessage]]:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        optimum = optimise(problem, method="map", starts=1)
    return optimum, [w for w in caught if issubclass(w.category, HessianFallbackWarning)]


@pytest.fixture
def at_the_medians(monkeypatch: pytest.MonkeyPatch) -> None:
    """No search: the "mode" is the prior medians, which the data were drawn from.

    For the rows about the Hessian alone. A fit on jax is mostly compilation.
    """

    def stay(problem: Any, *_: Any) -> tuple[np.ndarray, float, bool, str, int]:
        return problem.unconstrain(problem.reference_values), 0.0, True, "stayed", 1

    monkeypatch.setattr(_optimise, "_torch_fit", stay)
    monkeypatch.setattr(_optimise, "_jax_fit", stay)


@pytest.mark.parametrize("signal_to_noise", [1.0, 1e2, 1e3])
def test_the_covariance_is_dense_gps_with_one_warning(native: Any, signal_to_noise: float) -> None:
    dense, silent = fitted(problem_on(native, native.DenseGP(), signal_to_noise))
    optimum, said = fitted(problem_on(native, native.QuasisepGP(), signal_to_noise))
    assert silent == []
    (warning,) = said
    message = str(warning.message)
    assert message.startswith("ampere: optimise('map')")
    assert "differences of the gradient (10 gradient calls)" in message
    assert "QuasisepGP" in message
    assert dense.covariance is not None and optimum.covariance is not None
    widths, expected = (np.sqrt(np.diag(o.covariance)) for o in (optimum, dense))
    # Measured at 2e-6 at worst, two to twelve parameters.
    np.testing.assert_allclose(widths, expected, rtol=3e-5)
    np.testing.assert_allclose(
        optimum.covariance / np.outer(widths, widths),
        dense.covariance / np.outer(expected, expected),
        atol=3e-5,
    )


@pytest.mark.usefixtures("at_the_medians")
def test_each_fit_warns_at_the_users_line(native: Any) -> None:
    """Under Python's own filter a line of ampere's would silence the second fit."""
    problem = problem_on(native, native.QuasisepGP(), 1e2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("default")
        optimise(problem, method="map", starts=1)
        optimise(problem, method="map", starts=1)
    said = [w for w in caught if issubclass(w.category, HessianFallbackWarning)]
    assert [w.filename for w in said] == [__file__] * 2
    assert said[1].lineno == said[0].lineno + 1


@pytest.mark.usefixtures("at_the_medians")
@pytest.mark.skipif(importlib.util.find_spec("jax") is None, reason="needs ampere[jax]")
def test_the_scan_provider_keeps_its_exact_hessian() -> None:
    from ampere.backends import jax as native

    native.configure_x64()
    dense, _ = fitted(problem_on(native, native.DenseGP(), 1e2))
    optimum, said = fitted(problem_on(native, native.QuasisepGP(provider="scan"), 1e2))
    assert said == []
    assert dense.covariance is not None
    np.testing.assert_allclose(optimum.covariance, dense.covariance, rtol=1e-7)


@pytest.mark.usefixtures("at_the_medians")
@pytest.mark.parametrize("solver", ["DenseGP", "HilbertSpaceGP", "EquispacedFourierGP"])
def test_the_other_solvers_are_exact_and_silent(native: Any, solver: str) -> None:
    optimum, said = fitted(problem_on(native, getattr(native, solver)(), 1e2))
    assert optimum.covariance is not None
    assert said == []


def test_a_foreign_function_beside_it_is_not_differenced_twice(native: Any) -> None:
    """Its slope may be a finite difference already, so the density is differenced."""

    def line(grid: Any, slope: float) -> Any:
        return slope / grid

    model = native.ForeignModel(
        line,
        output=GRID,
        parameters=[Parameter("slope", st.norm(2.0, 0.5))],
        jacobian=lambda grid, slope: {"slope": 1.0 / grid},
        version="test",
    )
    problem = problem_on(native, native.QuasisepGP(), 1e2, model)
    mode = np.asarray(problem.unconstrain(problem.reference_values), dtype=float)

    def gradient(_: Any) -> Any:
        raise AssertionError("the gradient was differenced")

    with pytest.warns(HessianFallbackWarning, match="differences of the density"):
        hessian, _ = _fallback_hessian(problem, gradient, mode, CapabilityError("no second"))
    expected = finite_difference_hessian(lambda v: float(problem.log_prob_unconstrained(v)), mode)
    np.testing.assert_array_equal(hessian, expected)


# -- the refusal on torch -----------------------------------------------------


def _operations() -> dict[str, Callable[[Any], Any]]:
    import torch

    from ampere.backends.torch import _celerite

    size = 12
    axis = torch.linspace(0.0, 5.0, size, dtype=torch.float64)
    ones = torch.ones(size, 1, dtype=torch.float64)

    def factored(index: int) -> Callable[[Any], Any]:
        def loss(theta: Any) -> Any:
            left = theta[0] * ones
            diagonal = theta[0] ** 2 * ones[:, 0] + 1.0
            return _celerite.factor(axis, theta[1:], diagonal, left, left)[index].sum()

        return loss

    def linear(name: str) -> Callable[[Any], Any]:
        # Linear in the output, so the cotangent carries no graph: the case
        # torch's own once_differentiable does not see.
        return lambda theta: getattr(_celerite, name)(
            axis, theta[1:], theta[0] * ones, 0.3 * theta[0] * ones, ones
        ).sum()

    names = ("solve_lower", "solve_upper", "matmul_lower", "matmul_upper")
    return {"d": factored(0), "W": factored(1), **{name: linear(name) for name in names}}


@pytest.mark.skipif(importlib.util.find_spec("torch") is None, reason="needs ampere[torch]")
@pytest.mark.parametrize(
    "name", ["d", "W", "solve_lower", "solve_upper", "matmul_lower", "matmul_upper"]
)
def test_torch_refuses_a_second_derivative_by_name(name: str) -> None:
    import torch

    loss = _operations()[name]
    point = torch.tensor([0.7, 1.3], dtype=torch.float64)
    assert torch.autograd.gradcheck(loss, (point.clone().requires_grad_(),))

    def twice(theta: Any) -> Any:
        leaf = theta.clone().requires_grad_()
        (slope,) = torch.autograd.grad(loss(leaf), leaf, create_graph=True)
        return torch.autograd.grad(slope.sum(), leaf)

    for route in (
        twice,
        lambda theta: torch.autograd.functional.hessian(loss, theta),
        lambda theta: torch.autograd.functional.hessian(loss, theta, vectorize=True),
        lambda theta: torch.autograd.functional.hvp(loss, theta, torch.ones_like(theta)),
    ):
        with pytest.raises(CapabilityError, match=r"QuasisepGP on torch .* no second"):
            route(point)
    with pytest.raises(RuntimeError):  # torch.func does not enter such a function at all
        torch.func.hessian(loss)(point)


# -- the difference rule ------------------------------------------------------


@pytest.mark.parametrize("scale", [1.0, 1e-3, 1e-9, 1e7])
def test_the_step_follows_a_coordinates_own_scale(scale: float) -> None:
    """A flux of 1e-9 Jy is not differenced across its whole width, nor a wide one into rounding."""
    widths = np.array([scale, 0.5])
    precision = np.linalg.inv(np.outer(widths, widths) * np.array([[1.0, 0.6], [0.6, 1.0]]))
    centre = np.array([3.0 * scale, -0.2])

    def gradient(x: np.ndarray) -> np.ndarray:  # of -d.P.d/2 - sum((d/w)**4)/40
        offset = x - centre
        return -precision @ offset - (offset / widths) ** 3 / widths / 10.0

    hessian, calls = gradient_difference_hessian(gradient, centre)
    np.testing.assert_allclose(hessian, -precision, rtol=1e-5)
    assert calls % 2 == 0
    assert calls >= 4
    if scale == 1.0:
        assert calls == 4


def test_what_counts_as_a_missing_second_derivative() -> None:
    assert _lacks_second_derivative(CapabilityError("no second"))
    assert _lacks_second_derivative(NotImplementedError("Batching rule for 'x' not implemented"))
    assert _lacks_second_derivative(TypeError("forward-mode (jvp) to a custom_vjp function"))
    assert _lacks_second_derivative(RuntimeError("trying to differentiate twice a function"))
    assert not _lacks_second_derivative(TypeError("unsupported operand"))
    assert not _lacks_second_derivative(RuntimeError("out of memory"))
    assert not _lacks_second_derivative(ValueError("no"))
