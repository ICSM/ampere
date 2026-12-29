"""The finite difference's step on all three backends (W8.21): bounds, central, relative.

``tests/core/test_foreign_steps.py`` pins the arithmetic, which is one numpy implementation.
These rows are what a user's gradient sees of it: ``grad`` through the crossing on torch and
jax, and the host's own Jacobian on the reference backend, which has no other.
"""

from __future__ import annotations

import importlib
import importlib.util
import math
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
    Parameter,
    RelativeStep,
    Spectrum,
    check_jacobian,
)
from ampere.inference import NUTSEngine
from examples.foreign_opacity.fit import GRID as FAR_INFRARED
from examples.foreign_opacity.opacity import grain_opacity
from examples.foreign_opacity.surrogate import fitted_slope

GRID = np.array([1.0, 2.0, 4.0])
UPPER = 4.0


@pytest.fixture(params=["reference", "jax", "torch"])
def backend(request: pytest.FixtureRequest) -> str:
    if request.param != "reference" and importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    if request.param == "jax":
        importlib.import_module("ampere.backends.jax").configure_x64()
    return request.param


def module(backend: str) -> Any:
    name = "ampere.core" if backend == "reference" else f"ampere.backends.{backend}"
    return importlib.import_module(name)


def jacobian(backend: str, call: Any, grid: np.ndarray, at: float) -> np.ndarray:
    """``d output / d argument`` of a function of one scalar, by the backend's own route."""
    (name,) = call.arguments
    if backend == "reference":
        return call.host_jacobian((1, 0), (True,), None, grid, np.array(at))[0]
    if backend == "jax":
        import jax

        found = jax.jacrev(lambda a: call(jax.numpy.asarray(grid), {name: a}))(at)
        return np.asarray(found)
    import torch

    points = torch.as_tensor(grid)
    value = torch.tensor(at, dtype=torch.float64)
    found = torch.autograd.functional.jacobian(lambda a: call(points, {name: a}), value)
    return np.asarray(found)


def table(grid: Any, a: float) -> Any:
    """Valid on the prior's range and nowhere else, as a tabulated model is."""
    if not 0.0 <= a <= UPPER:
        raise ValueError(f"a={a} is outside the table")
    return a**2 * grid


def tabulated(backend: str, step: Any, kind: str = "finite-difference") -> Any:
    return module(backend).ForeignModel(
        table,
        output=GRID,
        parameters=[Parameter("a", st.uniform(0.0, UPPER))],
        jacobian=kind,
        step=step,
    )


STEP = 1e-3


@pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
@pytest.mark.parametrize("step", [STEP, -STEP, RelativeStep(1e-3, smallest=STEP)])
def test_a_bounded_table_is_differentiated_up_to_its_edges(
    backend: str, kind: str, step: Any
) -> None:
    model = tabulated(backend, step, kind)
    near = (0.0, 0.3 * STEP, STEP, 2.0, UPPER - STEP, UPPER - 0.3 * STEP, UPPER)
    # A forward difference of a square is out by the step taken, a central one by rounding.
    error = 1.01 * (UPPER * 1e-3 if isinstance(step, RelativeStep) else STEP)
    for a in near:
        found = jacobian(backend, model.foreign, GRID, a)  # the table raises outside
        allowed = GRID * (error if kind == "finite-difference" else 1e-9)
        assert np.all(np.abs(found - 2.0 * a * GRID) <= allowed), a


@pytest.mark.parametrize("step", [1e-3, -1e-3, 1e-6])
@pytest.mark.parametrize("a", [0.5, 1.7, 3.2])
def test_a_forward_difference_away_from_the_bounds_is_todays_bit_for_bit(
    backend: str, step: float, a: float
) -> None:
    expected = (table(GRID, a + step) - table(GRID, a)) / ((a + step) - a)
    assert np.array_equal(jacobian(backend, tabulated(backend, step).foreign, GRID, a), expected)


def test_central_differences_of_the_opacity_routine(backend: str) -> None:
    """At a step of 1e-4, against Richardson's extrapolation of two wider central ones."""

    def found(kind: str, step: float) -> np.ndarray:
        call = module(backend).ForeignFunction(
            grain_opacity, ["log_size"], jacobian=kind, step=step
        )
        return jacobian(backend, call, FAR_INFRARED, 2.3)

    wide, half = (found("central-difference", step) for step in (1e-2, 5e-3))
    truth = (4.0 * half - wide) / 3.0

    def error(kind: str) -> float:
        return float(np.max(np.abs(found(kind, 1e-4) / truth - 1.0)))

    forward, central = error("finite-difference"), error("central-difference")
    assert forward == pytest.approx(4.9e-3, rel=0.05)
    assert central < 1e-6
    assert forward > 100.0 * central


def root(grid: Any, a: float) -> Any:
    return math.sqrt(a) * grid


@pytest.mark.parametrize(
    ("kind", "tolerance"), [("finite-difference", 3e-5), ("central-difference", 1e-8)]
)
def test_a_relative_step_where_an_absolute_one_fails(
    backend: str, kind: str, tolerance: float
) -> None:
    a, expected = 1e-8, GRID / (2.0 * math.sqrt(1e-8))
    call = module(backend).ForeignFunction(root, ["a"], jacobian=kind, step=RelativeStep(1e-4))
    np.testing.assert_allclose(jacobian(backend, call, GRID, a), expected, rtol=tolerance)
    absolute = module(backend).ForeignFunction(root, ["a"], jacobian="finite-difference", step=1e-4)
    assert np.all(jacobian(backend, absolute, GRID, a) < 0.1 * expected)


def test_a_relative_step_in_a_batch_is_each_rows_own(backend: str) -> None:
    """Four decades of values mapped together: one step for all of them fails most."""
    if backend == "reference":
        pytest.skip("nothing maps over a function on the reference backend")
    values = np.array([1e-8, 1e-4, 1.0, 1e4])
    call = module(backend).ForeignFunction(
        root, ["a"], jacobian="finite-difference", step=RelativeStep(1e-4)
    )
    if backend == "jax":
        import jax

        total = lambda a: call(jax.numpy.asarray(GRID), {"a": a}).sum()  # noqa: E731
        found = np.asarray(jax.vmap(jax.grad(total))(jax.numpy.asarray(values)))
    else:
        import torch

        total = lambda a: call(torch.as_tensor(GRID), {"a": a}).sum()  # noqa: E731
        found = np.asarray(torch.func.vmap(torch.func.grad(total))(torch.as_tensor(values)))
    np.testing.assert_allclose(found, GRID.sum() / (2.0 * np.sqrt(values)), rtol=3e-5)


def single(grid: Any, a: float) -> Any:
    return (a * grid**0.37).astype(np.float32).astype(np.float64)


def flat(grid: Any, a: float) -> Any:
    return 0.0 * a + grid


def wrong(grid: Any, a: float) -> Any:
    return {"a": 3.0 * a * grid}


@pytest.mark.parametrize(
    ("fn", "options", "at", "verdict"),
    [
        (single, {"jacobian": "finite-difference", "step": 4e-6}, 60.1, "unstable"),
        (flat, {"jacobian": "finite-difference", "step": 1e-3}, 1.0, "zero"),
        (table, {"jacobian": wrong}, 1.0, "disagrees"),
    ],
    ids=["float32", "flat", "wrong"],
)
def test_check_jacobian_flags(backend: str, fn: Any, options: Any, at: float, verdict: str) -> None:
    call = module(backend).ForeignFunction(fn, ["a"], **options)
    step = 1e-4 if callable(options["jacobian"]) else None
    report = check_jacobian(call, {"a": at}, grid=np.geomspace(1.0, 9.7, 24), step=step)
    assert [slope.verdict for slope in report.problems] == [verdict]


@pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
def test_check_jacobian_passes_the_opacity_routine(backend: str, kind: str) -> None:
    call = module(backend).ForeignFunction(grain_opacity, ["log_size"], jacobian=kind, step=1e-4)
    for size in (0.0, 1.0, 2.3, 4.0):
        assert check_jacobian(call, {"log_size": size}, grid=FAR_INFRARED).ok


def test_check_jacobian_sees_that_a_fitted_slope_is_approximate(backend: str) -> None:
    call = module(backend).ForeignFunction(
        grain_opacity,
        ["log_size"],
        jacobian=fitted_slope(FAR_INFRARED),
        approximate_jacobian=True,
        version="t",
    )
    (only,) = check_jacobian(call, {"log_size": 2.3}, grid=FAR_INFRARED, step=1e-3).slopes
    assert only.verdict == "disagrees"
    assert 0.01 < only.disagreement < 0.2


@pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
def test_nuts_against_the_edge_of_a_table(backend: str, kind: str) -> None:
    """Before W8.21 this run stopped with the table's own error, at a = 3.9997."""
    if backend == "reference":
        pytest.skip("no gradient on the reference backend")
    pieces: Callable[..., Any] | Any = module(backend)
    observed = Spectrum(GRID * u.um, UPPER**2 * GRID * u.Jy, uncertainty=np.full(3, 0.5) * u.Jy)
    problem = FittingProblem(
        tabulated(backend, 1e-2, kind),
        [
            Dataset(
                observed,
                likelihood=Likelihood(GaussianFamily(), pieces.IndependentNoise()),
            )
        ],
        seed=1,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        run = NUTSEngine(problem).run(draws=100, warmup=100, chains=1, initial=np.array([[3.9]]))
    draws = np.asarray(run["posterior"]["model.a"])
    assert draws.max() > UPPER - 1e-2  # within a step of the bound, which is what is tested
