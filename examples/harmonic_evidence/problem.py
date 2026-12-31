"""The problem the recipe is shown on: a straight line with a bounded slope."""

from __future__ import annotations

from typing import Any

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum

GRID = np.linspace(1.0, 3.0, 20)
SIGMA = 0.5


class Line(Model):
    """A straight line whose slope is bounded, so that the Jacobian matters."""

    def __init__(self, widest: float = 2.5) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        self.register_parameter(Parameter("slope", st.uniform(0.0, widest)))
        self.register_parameter(Parameter("offset", st.norm(0.0, 1.0)))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + c["offset"]) * u.Jy)


def build_problem(seed: int = 1, widest: float = 2.5) -> FittingProblem:
    noise = np.random.default_rng(20261228).normal(0.0, SIGMA, GRID.size)
    flux = 2.0 * GRID + 0.2 + noise
    observed = Spectrum(GRID * u.um, flux * u.Jy, uncertainty=np.full(GRID.size, SIGMA) * u.Jy)
    return FittingProblem(Line(widest), [Dataset(observed, label="spec")], seed=seed)
