"""``QuasisepGP`` under ``optimise(method="map")``: the covariance without a Hessian (W8.38).

celerite2's compiled recursions have a first derivative and no second. On torch
the missing one was taken as zero, silently; on jax (default provider) it
raised after the fit. Now it is refused by name on torch, and on both the
optimiser differences the gradient and says so, once per fit.
"""

from __future__ import annotations

import importlib
import importlib.util
import re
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
    Spectrum,
)
from ampere.core.exceptions import CapabilityError
from ampere.core.realisation import realise
from ampere.inference import HessianFallbackWarning, VIEngine, _optimise, optimise
from ampere.inference._optimise import (
    _lacks_second_derivative,
    covariance_from_hessian,
    finite_difference_hessian,
    gradient_difference_hessian,
    jacobian_term,
)
from ampere.results import Optimum, from_netcdf, to_netcdf

GRID = np.linspace(1.0, 11.5, 80)


@pytest.fixture(params=["torch", "jax"])
def native(request: pytest.FixtureRequest) -> Any:
    if importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    module = importlib.import_module(f"ampere.backends.{request.param}")
    if request.param == "jax":
        module.configure_x64()
    return module


def problem_on(
    native: Any,
    solver: Any,
    signal_to_noise: float,
    grid: np.ndarray = GRID,
    index: Any = None,
) -> Any:
    """A power law and a Matern-3/2 process: five free parameters, a mode inside the priors."""
    kernel = Matern32(0.4, 2.0)
    covariance = np.asarray(kernel.value(np.abs(grid[:, None] - grid), kernel.resolve({})), float)
    sigma = np.full(grid.size, 1.0 / signal_to_noise)
    rng = np.random.default_rng(11)
    flux = 2.0 / grid + np.linalg.cholesky(covariance + 1e-12 * np.eye(grid.size)) @ (
        rng.standard_normal(grid.size)
    )
    flux += sigma * rng.standard_normal(grid.size)
    noise = native.GaussianProcessNoise(
        native.Matern32(st.lognorm(0.5, scale=0.4), st.lognorm(0.5, scale=2.0)),
        solver,
        scale=st.lognorm(0.3),
    )
    likelihood = Likelihood(GaussianFamily(), noise)
    if index is None:
        index = st.uniform(-2.5, 3.0)
    model = native.PowerLaw(grid, norm=st.norm(2.0, 0.5), index=index, reference_wavelength=1.0)
    observed = Spectrum(grid * u.um, flux * u.Jy, uncertainty=sigma * u.Jy)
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


def assert_the_same_covariance(optimum: Optimum, dense: Optimum, tolerance: float) -> None:
    assert dense.covariance is not None and optimum.covariance is not None
    widths, expected = (np.sqrt(np.diag(o.covariance)) for o in (optimum, dense))
    np.testing.assert_allclose(widths, expected, rtol=tolerance)
    np.testing.assert_allclose(
        optimum.covariance / np.outer(widths, widths),
        dense.covariance / np.outer(expected, expected),
        atol=tolerance,
    )


def the_figure(text: str) -> str:
    """The one accuracy figure of a warning or of a message."""
    (figure,) = re.findall(r"\d+e[+-]\d+", text)
    return figure


def hessian_warning(said: list[warnings.WarningMessage]) -> str:
    (warning,) = said
    return str(warning.message)


@pytest.mark.parametrize("signal_to_noise", [1.0, 1e2, 1e3])
def test_the_covariance_is_dense_gps_with_one_warning(native: Any, signal_to_noise: float) -> None:
    """From two searches, so two modes a little apart: hence a wider tolerance than below."""
    dense, silent = fitted(problem_on(native, native.DenseGP(), signal_to_noise))
    optimum, said = fitted(problem_on(native, native.QuasisepGP(), signal_to_noise))
    assert silent == []
    message = hessian_warning(said)
    assert message.startswith("ampere: optimise('map')")
    assert "differences of the gradient (10 gradient calls)" in message
    assert "Two estimates of the covariance from those differences agree to" in message
    assert "QuasisepGP" in message
    assert_the_same_covariance(optimum, dense, 3e-5)


@pytest.mark.usefixtures("at_the_medians")
def test_the_covariance_at_high_signal_to_noise(native: Any) -> None:
    """300 points at a signal-to-noise ratio of 10^4, where the gradient's own rounding shows.

    At one point, so the solver's Hessian is all that differs. The error measured
    in such cells was up to 4e-6, from 50 points to 3000 up to 1.2e-5; a step ten
    times smaller gives 1e-5 to 5e-5.
    """
    grid = np.linspace(1.0, 11.5, 300)
    dense, _ = fitted(problem_on(native, native.DenseGP(), 1e4, grid))
    optimum, said = fitted(problem_on(native, native.QuasisepGP(), 1e4, grid))
    assert "agree to" in hessian_warning(said)
    assert_the_same_covariance(optimum, dense, 1e-5)


@pytest.mark.parametrize("depth", [-22.0, -25.0, -28.0])
def test_a_mode_on_a_bound_is_a_ridge_as_with_dense_gp(
    native: Any, monkeypatch: pytest.MonkeyPatch, depth: float
) -> None:
    """The index's prior ends at -0.5 and the data want -1: such a fit ends near u = -25.

    The curvature in that coordinate is nearly nothing, and a step scaled to it
    crossed the whole prior: "a saddle", or a covariance, where there is a ridge.
    The depth is set and not searched for, since a search ends where it likes.
    """

    def pinned(problem: Any, *_: Any) -> tuple[np.ndarray, float, bool, str, int]:
        point = np.array(problem.unconstrain(problem.reference_values), dtype=float)
        point[problem.free_labels().index("model.index")] = depth
        return point, 0.0, True, "stayed", 1

    monkeypatch.setattr(_optimise, "_torch_fit", pinned)
    monkeypatch.setattr(_optimise, "_jax_fit", pinned)
    index = st.uniform(-0.5, 2.5)
    dense, _ = fitted(problem_on(native, native.DenseGP(), 1e2, index=index))
    optimum, said = fitted(problem_on(native, native.QuasisepGP(), 1e2, index=index))
    for found in (dense, optimum):
        assert found.covariance is None
        assert found.covariance_refusal is not None
        assert "zero (to finite precision)" in found.covariance_refusal
    warned = hessian_warning(said).split(" The cause: ")[0]
    assert "The covariance is refused" in warned
    assert dense.message == "stayed"
    assert optimum.message == (
        "stayed; covariance refused, from central differences of the gradient "
        f"({optimum.evaluations - 1} gradient calls), scaled asymmetry {the_figure(warned)}"
    )


@pytest.mark.usefixtures("at_the_medians")
def test_the_saved_message_records_the_differences(native: Any, tmp_path: Any) -> None:
    """The warning is gone once the result is on disk: the message keeps its figure."""
    optimum, said = fitted(problem_on(native, native.QuasisepGP(), 1e2))
    figure = the_figure(hessian_warning(said).split(" The cause: ")[0])
    assert optimum.message == (
        "stayed; covariance from central differences of the gradient (10 gradient calls), "
        f"two estimates agree to {figure}"
    )
    path = to_netcdf(optimum.to_datatree(), f"{tmp_path}/optimum.nc")
    back = Optimum.from_datatree(from_netcdf(path))
    assert back.message == optimum.message
    assert back.identity == optimum.identity
    np.testing.assert_array_equal(back.covariance, optimum.covariance)


@pytest.mark.usefixtures("at_the_medians")
def test_the_gradient_calls_are_counted(native: Any) -> None:
    optimum, _ = fitted(problem_on(native, native.QuasisepGP(), 1e2))
    assert optimum.evaluations == 1 + 10


@pytest.mark.usefixtures("at_the_medians")
def test_rows_that_disagree_are_reported(native: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """A "gradient" that is not one: the warning says how far the covariance can be trusted."""
    problem = problem_on(native, native.QuasisepGP(), 1e2)
    mode = np.asarray(problem.unconstrain(problem.reference_values), dtype=float)
    twist = np.zeros((mode.size, mode.size))
    twist[0, 1], twist[1, 0] = 0.3, -0.3
    for name in ("_torch_gradient", "_jax_gradient"):
        original = getattr(_optimise, name)

        def twisted(realised: Any, original: Any = original) -> Callable[[np.ndarray], np.ndarray]:
            slope = original(realised)
            return lambda u: slope(u) + twist @ (u - mode)

        monkeypatch.setattr(_optimise, name, twisted)
    optimum, said = fitted(problem)
    assert optimum.covariance is not None
    message = hessian_warning(said)
    assert "The covariance is approximate" in message
    assert "20 gradient calls" in message
    figure = the_figure(message.split(" The cause: ")[0])
    assert optimum.message == (
        "stayed; approximate covariance from central differences of the gradient "
        f"(20 gradient calls), two estimates disagree by up to {figure}"
    )


@pytest.mark.usefixtures("at_the_medians")
def test_each_fit_warns_at_the_users_line(native: Any) -> None:
    """Under Python's own filter a line of ampere's would silence the second fit.

    Equal messages from one line of the user's are shown once: that is Python's rule.
    """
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
    """Bit for bit the backend's own Hessian, computed here."""
    problem = problem_on(native, getattr(native, solver)(), 1e2)
    optimum, said = fitted(problem)
    assert said == []
    assert optimum.message == "stayed"
    assert optimum.evaluations == 1
    mode = np.asarray(optimum.unconstrained, dtype=float)
    density = realise(problem).log_prob_unconstrained
    if problem.backend == "torch":
        import torch

        exact = torch.autograd.functional.hessian(density, torch.tensor(mode)).numpy()
    else:
        import jax

        exact = np.asarray(jax.hessian(density)(mode))
    jacobian = finite_difference_hessian(lambda v: jacobian_term(problem, v), mode)
    expected, _ = covariance_from_hessian(-(exact - jacobian))
    assert expected is not None
    np.testing.assert_array_equal(optimum.covariance, expected)


@pytest.mark.parametrize("route", ["engine", "optimise"])
def test_the_laplace_guide_refuses_and_says_what_to_do(native: Any, route: str) -> None:
    problem = problem_on(native, native.QuasisepGP(), 1e2)
    with pytest.raises(CapabilityError, match=r"optimise\(method='map'\)") as caught:
        if route == "engine":
            VIEngine(problem).run(guide="laplace", steps=2, draws=2)
        else:
            optimise(problem, method="vi", starts=1, steps=2)
    message = str(caught.value)
    assert "QuasisepGP" in message
    assert "DenseGP" in message
    assert "take finite differences" not in message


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

    found = gradient_difference_hessian(gradient, centre)
    np.testing.assert_allclose(found.hessian, -precision, rtol=1e-5)
    assert found.calls % 2 == 0
    assert 4 <= found.calls <= 24
    if scale == 1.0:
        assert found.calls == 4


def test_the_step_is_central_and_the_size_it_says() -> None:
    """A known third derivative of the gradient gives the error ``g''' h^2 / 6``, h = 1e-4.

    A forward difference would add ``g'' h / 2 = 5e-4``, and a step ten times
    larger or smaller change the error a hundredfold.
    """

    def gradient(x: np.ndarray) -> np.ndarray:
        return -x + 10.0 * x**2 / 2.0 + 600.0 * x**3 / 6.0

    found = gradient_difference_hessian(gradient, np.zeros(2))
    np.testing.assert_allclose(np.diag(found.hessian) + 1.0, 600.0 * 1e-8 / 6.0, rtol=1e-3)
    assert found.calls == 4


def test_no_step_is_widened_for_a_flat_coordinate() -> None:
    """A curvature of 1e-10 has a scale of 10^5, and the density is not quadratic over that."""
    slope = np.array([[-1.0, 1e-4], [0.0, -1e-10]])  # asymmetric, so the wider step is taken
    point = np.array([0.0, -25.0])
    farthest = np.zeros(2)

    def gradient(x: np.ndarray) -> np.ndarray:
        np.maximum(farthest, np.abs(x - point), out=farthest)
        return slope @ (x - point)

    assert gradient_difference_hessian(gradient, point).calls == 8
    np.testing.assert_allclose(farthest, [1e-3, 25e-3], rtol=1e-9)


def test_the_rows_are_symmetrised_and_their_asymmetry_kept() -> None:
    slope = np.array([[-2.0, 0.9], [0.1, -1.0]])
    found = gradient_difference_hessian(lambda x: slope @ x, np.zeros(2))
    np.testing.assert_allclose(found.hessian, [[-2.0, 0.5], [0.5, -1.0]], rtol=1e-9)
    assert found.asymmetry == pytest.approx(0.8 / np.sqrt(2.0), rel=1e-9)
    assert found.calls == 8


@pytest.mark.parametrize("size", [1, 3])
def test_a_gradient_that_rounds_early_gets_a_wider_step(size: int) -> None:
    exact = -np.eye(size) - np.ones((size, size)) / np.pi
    point = np.linspace(0.1, 0.7, size) / np.e

    def gradient(x: np.ndarray) -> np.ndarray:
        return np.round(exact @ x / 1e-8) * 1e-8

    found = gradient_difference_hessian(gradient, point)
    assert found.calls == 4 * size
    assert found.asymmetry > 0.0 or size == 1
    # Half a unit of 1e-8 at each end, over two steps of 1e-3.
    np.testing.assert_allclose(found.hessian, exact, atol=6e-6)


def test_a_float32_gradient_gets_a_wider_step_still() -> None:
    exact = np.array([[-1.3, -0.4, 0.2], [-0.4, -0.9, 0.1], [0.2, 0.1, -1.7]])
    point = np.array([0.31, -0.47, 0.83])

    def gradient(x: np.ndarray) -> np.ndarray:
        return exact.astype(np.float32) @ x.astype(np.float32)

    found = gradient_difference_hessian(gradient, point)
    assert found.calls == 12
    np.testing.assert_allclose(found.hessian, exact, atol=3e-5)


def test_what_counts_as_a_missing_second_derivative() -> None:
    assert _lacks_second_derivative(CapabilityError("no second"))
    assert _lacks_second_derivative(NotImplementedError("Batching rule for 'x' not implemented"))
    assert _lacks_second_derivative(TypeError("forward-mode (jvp) to a custom_vjp function"))
    assert not _lacks_second_derivative(TypeError("unsupported operand"))
    assert not _lacks_second_derivative(RuntimeError("out of memory"))
    assert not _lacks_second_derivative(ValueError("no"))


@pytest.mark.usefixtures("at_the_medians")
def test_the_warning_names_where_the_cause_was_raised(
    native: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A user's own NotImplementedError is not to pass for a missing derivative."""

    def unfinished(*_: Any) -> Any:
        raise NotImplementedError("later")

    monkeypatch.setattr(_optimise, "_torch_hessian", unfinished)
    monkeypatch.setattr(_optimise, "_jax_hessian", unfinished)
    _, said = fitted(problem_on(native, native.QuasisepGP(), 1e2))
    assert f"NotImplementedError, raised in {__name__}.unfinished: later" in hessian_warning(said)
