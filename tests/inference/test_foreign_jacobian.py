"""What the engines say about a foreign function's slope (W8.21).

An engine with no accept step follows an approximate Jacobian to a wrong answer, and says so;
NUTS corrects for it and does not. The optimiser's Hessian, which a foreign function does not
have, falls back to finite differences of the density aloud.
"""

from __future__ import annotations

import contextlib
import importlib
import importlib.util
import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    ForeignDerivativeError,
    GaussianFamily,
    Instrument,
    Likelihood,
    Parameter,
    Spectrum,
)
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


def level(grid: Any, value: float) -> Any:
    return np.full(grid.shape, value)


def level_slope(grid: Any, value: float) -> Any:
    return {"value": np.ones(grid.shape)}


def foreign_gain(module: Any, *, approximate: bool = True, label: str = "gain") -> Any:
    """An instrument step that calls a foreign function."""

    class Gain(module.CalibrationScale):
        def __init__(self) -> None:
            super().__init__(st.uniform(0.5, 1.0), label=label)
            self.routine = module.ForeignFunction(
                level, ["value"], jacobian=level_slope, approximate_jacobian=approximate
            )

        def apply_flux(self, flux: Any, grid: Any, values: Any) -> Any:
            return flux * self.routine(grid, {"value": self.context(values)["scale"]}), grid

        def apply(self, samples: Any, values: Any) -> Any:
            scale = self.context(values)["scale"]
            factor = self.routine(np.array(samples.spectral_axis.values), {"value": scale})
            return samples.with_values(np.asarray(samples.values) * np.asarray(factor))

    return Gain()


def problem_on(
    module: Any,
    *,
    approximate: bool = True,
    native: bool = False,
    fixed: bool = False,
    steps: tuple[Any, ...] = (),
) -> FittingProblem:
    parameters = [
        Parameter("slope", st.norm(1.0, 2.0)),
        Parameter("offset", st.norm(0.0, 2.0)),
    ]
    if fixed:
        parameters = [
            Parameter("slope", value=1.2, fixed=True),
            Parameter("offset", value=0.3, fixed=True),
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
    dataset = Dataset(observed, Instrument(list(steps)), likelihood=likelihood)
    return FittingProblem(model, [dataset], seed=5)


def said(run: Any, kind: type[Warning]) -> list[str]:
    """The messages of *kind* that *run* gives, each shown at the line here that asked."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run()
    found = [w for w in caught if issubclass(w.category, kind)]
    assert {w.filename for w in found} <= {__file__}
    return [str(w.message) for w in found]


def vi(problem: FittingProblem) -> Any:
    return VIEngine(problem).run(draws=10, steps=20)


def map_route(problem: FittingProblem) -> Any:
    return optimise(problem, method="map", starts=2)


def auto_route(problem: FittingProblem) -> Any:
    return optimise(problem, starts=2)


def vi_route(problem: FittingProblem) -> Any:
    with contextlib.suppress(ForeignDerivativeError):  # its covariance, after the fit
        optimise(problem, method="vi", starts=1, steps=20)


def mclmc(problem: FittingProblem) -> Any:
    return BlackjaxEngine(problem, method="mclmc").run(draws=20, warmup=50)


def pathfinder(problem: FittingProblem) -> Any:
    return BlackjaxEngine(problem, method="pathfinder").run(draws=20)


@pytest.mark.parametrize(
    ("engine", "name"),
    [
        (vi, "vi"),
        (map_route, "optimise('map')"),
        (auto_route, "optimise('map')"),
        (vi_route, "vi"),
        (mclmc, "blackjax (method='mclmc')"),
        (pathfinder, "blackjax (method='pathfinder')"),
    ],
    ids=["vi", "optimise", "optimise-auto", "optimise-vi", "mclmc", "pathfinder"],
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


def test_each_fit_warns_under_pythons_own_filter(backend: Any) -> None:
    """It shows a warning once per line, so a line of ampere's would silence the second fit."""
    problem = problem_on(backend)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("default")
        optimise(problem, method="map", starts=1)
        optimise(problem, method="map", starts=1)
    for kind in (ApproximateJacobianWarning, HessianFallbackWarning):
        lines = [w.lineno for w in caught if issubclass(w.category, kind)]
        assert len(lines) == 2
        assert lines[1] == lines[0] + 1


@pytest.mark.parametrize("native", [False, True], ids=["beside-an-exact-model", "alone"])
def test_an_approximate_slope_in_an_instrument_step(backend: Any, native: bool) -> None:
    steps = (foreign_gain(backend, approximate=False, label="exact"), foreign_gain(backend))
    problem = problem_on(backend, approximate=False, native=native, steps=steps)
    (message,) = said(lambda: vi(problem), ApproximateJacobianWarning)
    assert message.count("level(value)") == 1  # the second of the two steps
    assert "instrument.gain" in message
    assert "line(slope, offset)" not in message


def test_a_slope_that_no_gradient_uses_is_not_warned_of(backend: Any) -> None:
    scale = backend.CalibrationScale(st.uniform(0.5, 1.0), label="gain")
    held = problem_on(backend, fixed=True, steps=(scale,))
    assert said(lambda: vi(held), ApproximateJacobianWarning) == []
    # Fixed parameters of the model say nothing of a function that a step calls.
    both = problem_on(backend, fixed=True, steps=(foreign_gain(backend),))
    (message,) = said(lambda: vi(both), ApproximateJacobianWarning)
    assert "line(slope, offset)" not in message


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
