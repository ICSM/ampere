"""Compose and fit the foreign-opacity dust model, on any backend.

Run ``python -m examples.foreign_opacity.fit [reference|jax|torch]``: emcee on
the reference backend, NUTS on the other two.
"""

from __future__ import annotations

import importlib
import sys
from types import ModuleType
from typing import Any

import astropy.units as u
import numpy as np

from ampere.core import Dataset, FittingProblem, GaussianFamily, Instrument, Likelihood, Spectrum

from .model import OpacityDust

__all__ = ["GRID", "TRUTH", "build_problem", "fit_emcee", "fit_nuts", "model_class"]

#: Far infrared to millimetre, micron: the range the largest grain shapes.
GRID = np.geomspace(30.0, 3000.0, 24)
TRUTH = {"temperature": 60.0, "log_mass": -1.5, "log_size": 2.3}


def backend_module(name: str) -> ModuleType:
    """``ampere.backends.<name>``, with jax's float64 switched on first."""
    module = importlib.import_module(f"ampere.backends.{name}")
    if name == "jax":
        module.configure_x64()
    return module


def model_class(name: str) -> type[OpacityDust]:
    """The one source, or its one-line native twin."""
    if name == "reference":
        return OpacityDust
    twin = importlib.import_module(f"{__package__}.model_{name}")
    return getattr(twin, {"jax": "JaxOpacityDust", "torch": "TorchOpacityDust"}[name])


def build_problem(name: str = "reference", **model: Any) -> FittingProblem:
    """The spectrum at :data:`TRUTH` with 5 per cent noise, and the model on *name*."""
    pieces = backend_module(name)
    clean = np.asarray(OpacityDust(GRID)(**TRUTH).single().values)
    sigma = 0.05 * clean
    noise = np.random.default_rng(20261224).normal(0.0, sigma)
    observed = Spectrum(GRID * u.micron, (clean + noise) * u.Jy, uncertainty=sigma * u.Jy)
    noise_model = (
        importlib.import_module("ampere.core") if name == "reference" else pieces
    ).IndependentNoise()
    return FittingProblem(
        model_class(name)(GRID, **model),
        [
            Dataset(
                observed,
                Instrument([], channel="sed", input_kind=Spectrum, label="sed"),
                Likelihood(GaussianFamily(), noise_model),
                label="sed",
            )
        ],
        seed=1,
    )


def fit_emcee(name: str = "reference", *, steps: int = 1500, burn_in: int = 500) -> Any:
    """Gradient-free, which needs nothing declared about the routine."""
    from ampere.inference import EmceeEngine

    return EmceeEngine(build_problem(name, jacobian=None), walkers=16).run(steps, burn_in=burn_in)


def fit_nuts(name: str, *, draws: int = 500, warmup: int = 500) -> Any:
    """NUTS: the temperature and mass by the backend's autodiff, the grain size by differences.

    Started from the optimiser's mode, because the posterior has a second one
    (cold, massive, small-grained) a thousand nats down that a chain started
    from a prior draw can fall into and not leave.
    """
    from ampere.inference import NUTSEngine, optimise

    problem = build_problem(name)
    mode = optimise(problem, method="scipy")
    return NUTSEngine(problem).run(draws=draws, warmup=warmup, chains=1, initial=mode)


def main(name: str = "reference") -> None:
    """Fit and print the recovered parameters beside the truth."""
    run = fit_emcee() if name == "reference" else fit_nuts(name)
    for parameter, truth in TRUTH.items():
        draws = np.asarray(run["posterior"][f"model.{parameter}"])
        print(f"{parameter:12s} {draws.mean():8.3f} +/- {draws.std():.3f}   (truth {truth})")


if __name__ == "__main__":
    main(*sys.argv[1:2])
