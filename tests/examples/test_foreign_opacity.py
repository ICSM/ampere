"""``examples/foreign_opacity``: a foreign routine inside a native dust model (W8.0)."""

from __future__ import annotations

import importlib.util
import warnings
from typing import Any

import numpy as np
import pytest

from ampere.inference import ApproximateJacobianWarning, EngineError, NUTSEngine
from examples.foreign_opacity import OpacityDust, grain_opacity
from examples.foreign_opacity.surrogate import fit_surrogate
from examples.foreign_opacity.fit import (
    GRID,
    TRUTH,
    backend_module,
    build_problem,
    fit_emcee,
    fit_nuts,
    model_class,
)

native_backend = pytest.mark.parametrize(
    "backend",
    [
        pytest.param(
            name,
            marks=pytest.mark.skipif(
                importlib.util.find_spec(name) is None, reason=f"needs ampere[{name}]"
            ),
        )
        for name in ("jax", "torch")
    ],
)


def _recovers(run: Any) -> None:
    for name, truth in TRUTH.items():
        draws = np.asarray(run["posterior"][f"model.{name}"])
        assert abs(float(draws.mean()) - truth) < 5.0 * float(draws.std()), name


def test_the_routine_behaves_as_grains_do() -> None:
    small, large = grain_opacity(GRID, 0.0), grain_opacity(GRID, 3.0)
    slope = np.log(small[0] / small[-1]) / np.log(GRID[-1] / GRID[0])
    assert slope == pytest.approx(1.8, abs=0.05)  # Rayleigh: the emissivity index
    assert large[0] / large[-1] < 0.1 * small[0] / small[-1]  # large grains are greyer


def test_the_gradient_free_fit() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _recovers(fit_emcee(steps=600, burn_in=200))


@native_backend
def test_the_twin_agrees_with_the_source(backend: str) -> None:
    backend_module(backend)
    expected = OpacityDust(GRID)(**TRUTH).single().values
    twin = model_class(backend)(GRID)
    np.testing.assert_allclose(twin(**TRUTH).single().values, expected, rtol=1e-12)


@native_backend
def test_nuts_through_the_routine(backend: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _recovers(fit_nuts(backend, draws=200, warmup=200))


@native_backend
def test_without_a_jacobian_nuts_names_the_model(backend: str) -> None:
    with pytest.raises(EngineError, match="OpacityDust"):
        NUTSEngine(build_problem(backend, jacobian=None))


@native_backend
def test_nuts_on_a_fitted_slope_agrees_with_emcee(backend: str) -> None:
    """The slope is wrong by several per cent; the posterior is emcee's all the same (W8.21)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reference = fit_emcee()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        warnings.simplefilter("error", ApproximateJacobianWarning)  # NUTS has nothing to say
        run = fit_surrogate(backend)
    for name in TRUTH:
        ours, theirs = (np.asarray(tree["posterior"][f"model.{name}"]) for tree in (run, reference))
        assert abs(ours.mean() - theirs.mean()) < 0.35 * theirs.std(), name
        assert 0.7 < ours.std() / theirs.std() < 1.4, name
