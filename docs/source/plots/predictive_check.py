"""The posterior predictive check on a linear-Gaussian problem, exact against broad.

Sixteen parameters against 32 points, so that both the exact posterior and one
with nine times its covariance are computed in closed form: no sampler and no
network is run. The first figure is the exact posterior, the second the broad
one. ``tests/results/test_predictive.py`` asserts the two verdicts.
"""

# ruff: noqa: E402

import warnings

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum
from ampere.results import ResultsWarning, emit, plot_predictive_check, predictive_check

rng = np.random.default_rng(0)
design = rng.normal(size=(32, 16))
grid = np.arange(1.0, 33.0)
data = design @ rng.normal(size=16) + 0.5 * rng.normal(size=32)


class Linear(Model):
    def __init__(self):
        self.register_buffer("grid", grid, unit=u.um)
        self.register_parameter(Parameter("w", st.norm(0.0, 10.0), shape=(16,)))

    def evaluate(self, **values):
        ctx = self.context(values)
        return Spectrum(ctx["grid"] * u.um, (design @ ctx["w"]) * u.Jy)


observed = Spectrum(grid * u.um, data * u.Jy, uncertainty=np.full(32, 0.5) * u.Jy)
problem = FittingProblem(Linear(), [Dataset(observed)], seed=1)
covariance = np.linalg.inv(design.T @ design / 0.25 + np.eye(16) / 100.0)
mean = covariance @ design.T @ data / 0.25

for inflation in (1.0, 9.0):
    thetas = rng.multivariate_normal(mean, inflation * covariance, size=500)
    with warnings.catch_warnings():
        # One chain of independent draws: no R-hat to speak of.
        warnings.simplefilter("ignore", ResultsWarning)
        run = emit(problem, thetas[None], [problem.evaluate(t) for t in thetas])
    predictive_check(run, problem)
    plot_predictive_check(run, datasets=["total"])
