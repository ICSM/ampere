"""NUTS on a slope that was fitted beforehand: the routine supplies every value (W8.21).

Run ``python -m examples.foreign_opacity.surrogate [jax|torch]``.

The opacity is tabulated at a dozen grain sizes, a polynomial is fitted to its logarithm, and
the *derivative of the polynomial* is the ``jacobian=``. The density that NUTS accepts or
refuses each step on is still the routine's own, so an error of the fit costs efficiency and
does not move the posterior, on two conditions: the routine is deterministic, and the fit is
finished before the first kept draw. "A fitted slope" in ``docs/source/advanced.rst`` says
when this pays and when it fails.
"""

from __future__ import annotations

import sys
from collections.abc import Callable
from typing import Any

import numpy as np
from numpy.polynomial import Chebyshev, chebyshev

from .fit import GRID, TRUTH, build_problem
from .opacity import grain_opacity

__all__ = ["fit_surrogate", "fitted_slope"]


def fitted_slope(
    grid: np.ndarray, *, low: float = 0.0, high: float = 4.0, nodes: int = 12, degree: int = 7
) -> Callable[..., dict[str, np.ndarray]]:
    """``d kappa / d log_size`` from *nodes* calls of the routine, made here and never again."""
    sizes = 0.5 * (low + high) + 0.5 * (high - low) * chebyshev.chebpts1(nodes)
    table = np.log([grain_opacity(grid, size) for size in sizes])
    curves = [Chebyshev.fit(sizes, column, degree, domain=[low, high]) for column in table.T]
    slopes = [curve.deriv() for curve in curves]

    def jacobian(wavelength: np.ndarray, log_size: float) -> dict[str, np.ndarray]:
        if not np.array_equal(wavelength, grid):
            raise ValueError("the slope was fitted on another wavelength grid")
        kappa = np.exp([curve(log_size) for curve in curves])
        return {"log_size": kappa * np.array([slope(log_size) for slope in slopes])}

    return jacobian


def fit_surrogate(name: str, *, draws: int = 500, warmup: int = 500) -> Any:
    """:func:`.fit.fit_nuts` with the fitted slope in place of the finite difference."""
    from ampere.inference import NUTSEngine, optimise

    problem = build_problem(name, jacobian=fitted_slope(GRID), approximate_jacobian=True)
    mode = optimise(problem, method="scipy")
    return NUTSEngine(problem).run(draws=draws, warmup=warmup, chains=1, initial=mode)


def main(name: str = "jax") -> None:
    """Fit and print the recovered parameters beside the truth."""
    run = fit_surrogate(name)
    for parameter, truth in TRUTH.items():
        draws = np.asarray(run["posterior"][f"model.{parameter}"])
        print(f"{parameter:12s} {draws.mean():8.3f} +/- {draws.std():.3f}   (truth {truth})")


if __name__ == "__main__":
    main(*sys.argv[1:2])
