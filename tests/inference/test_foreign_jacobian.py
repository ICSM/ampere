"""What the engines say about a foreign function's slope (W8.21).

An engine with no accept step follows an approximate Jacobian to a wrong answer, and says so;
NUTS corrects for it and does not. The optimiser's Hessian, which a foreign function does not
have, falls back to finite differences of the density aloud.
"""

from __future__ import annotations

import importlib
import importlib.util
import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, GaussianFamily, Likelihood, Parameter, Spectrum
from ampere.inference import (
    ApproximateJacobianWarning,
    BlackjaxEngine,
    HessianFallbackWarning,
    NUTSEngine,
    VIEngine,
    optimise,
)
from ampere.inference._optimise import (
    covariance_from_hessian,
    finite_difference_hessian,
    jacobian_term,
)

GRID = np.linspace(1.0, 4.0, 12)


def line(grid: Any, slope: float, offset: float) -> Any:
    return slope * grid + offset


def line_slope(grid: Any, slope: float, offset: float) -> Any:
    return {"slope": grid, "offset": np.ones_like(grid)}


@pytest.fixture(params=["jax", "torch"])
def backend(request: pytest.FixtureRequest) -> Any:
    if importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    module = importlib.import_module(f"ampere.backends.{request.param}")
    if request.param == "jax":
        module.configure_x64()
    return module


def problem_on(module: Any, *, approximate: bool = True, native: bool = False) -> FittingProblem:
    parameters = [
        Parameter("slope", st.norm(1.0, 2.0)),
        Parameter("offset", st.norm(0.0, 2.0)),
    ]
    if native:

        class Line(module.PortableModel):
            def __init__(self) -> None:
                super().__init__(GRID)
                self.register_parameters(*parameters)

            def _flux(self, grid: Any, context: Any) -> Any:
                return context["slope"] * grid + context["offset"]

        model = Line()
    else:
        model = module.ForeignModel(
            line,
            output=GRID,
            parameters=parameters,
            jacobian=line_slope,
            approximate_jacobian=approximate,
        )
    noise = np.random.default_rng(3).normal(0.0, 0.1, GRID.size)
    observed = Spectrum(
        GRID * u.um, (line(GRID, 1.2, 0.3) + noise) * u.Jy, uncertainty=np.full(12, 0.1) * u.Jy
    )
    likelihood = Likelihood(GaussianFamily(), module.IndependentNoise())
    return FittingProblem(model, [Dataset(observed, likelihood=likelihood)], seed=5)


def said(run: Any, kind: type[Warning]) -> list[str]:
    """The messages of *kind* that *run* gives."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run()
    return [str(w.message) for w in caught if issubclass(w.category, kind)]


def vi(problem: FittingProblem) -> Any:
    return VIEngine(problem).run(draws=10, steps=20)


def map_route(problem: FittingProblem) -> Any:
    return optimise(problem, method="map", starts=2)


def mclmc(problem: FittingProblem) -> Any:
    return BlackjaxEngine(problem, method="mclmc").run(draws=20, warmup=50)


def pathfinder(problem: FittingProblem) -> Any:
    return BlackjaxEngine(problem, method="pathfinder").run(draws=20)


@pytest.mark.parametrize(
    ("engine", "name"),
    [
        (vi, "vi"),
        (map_route, "optimise('map')"),
        (mclmc, "blackjax (method='mclmc')"),
        (pathfinder, "blackjax (method='pathfinder')"),
    ],
    ids=["vi", "optimise", "mclmc", "pathfinder"],
)
def test_an_engine_with_no_accept_step_warns_once(backend: Any, engine: Any, name: str) -> None:
    if engine in (mclmc, pathfinder) and (
        backend.BACKEND != "jax" or importlib.util.find_spec("blackjax") is None
    ):
        pytest.skip("needs blackjax, on jax")
    problem = problem_on(backend)
    (message,) = said(lambda: engine(problem), ApproximateJacobianWarning)
    assert message.startswith(f"ampere: {name}")
    assert "model.foreign" in message  # where it is held
    assert "line(slope, offset)" in message  # and which it is
    assert "NUTSEngine" in message  # and what to do
    exact = problem_on(backend, approximate=False)
    assert said(lambda: engine(exact), ApproximateJacobianWarning) == []


def test_nuts_does_not_warn(backend: Any) -> None:
    problem = problem_on(backend)
    run = lambda: NUTSEngine(problem).run(draws=10, warmup=10, chains=1)  # noqa: E731
    assert said(run, ApproximateJacobianWarning) == []


def test_the_optimisers_fallback_is_said_once_and_changes_nothing(backend: Any) -> None:
    problem = problem_on(backend, approximate=False)
    found: list[Any] = []
    (message,) = said(
        lambda: found.append(optimise(problem, method="map", starts=3)), HessianFallbackWarning
    )
    assert message.startswith("ampere: optimise('map')")
    assert "line(slope, offset)" in message
    assert "NUTSEngine" in message
    (optimum,) = found
    mode = optimum.unconstrained
    # What the fall-back computed when it was silent.
    curvature = finite_difference_hessian(lambda v: float(problem.log_prob_unconstrained(v)), mode)
    curvature -= finite_difference_hessian(lambda v: jacobian_term(problem, v), mode)
    expected, refusal = covariance_from_hessian(-curvature)
    assert refusal is None
    np.testing.assert_allclose(optimum.covariance, expected, rtol=1e-10)

    native = problem_on(backend, native=True)
    assert said(lambda: found.append(map_route(native)), HessianFallbackWarning) == []
    np.testing.assert_allclose(mode, found[-1].unconstrained, atol=1e-5)
    np.testing.assert_allclose(optimum.covariance, found[-1].covariance, rtol=1e-3)
