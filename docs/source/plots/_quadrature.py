"""What a quadrature tolerance costs and buys, for the figures of ``sed_composition.rst``.

Not a figure script (the leading underscore keeps it out of the page). Three
problems, each an estimated covariance beside other noise:

* ``small``: 30 samples, 35 realisations, uncertainties and a Gaussian process;
* ``large``: 400 samples, 450 realisations, the same;
* ``errors``: 400 samples, 450 realisations, uncertainties alone.

Everything but the timings is computed when the page is built. The timings need
torch and jax, which the docs environment does not have, so they are measured by
running this file, once in each environment, from the repository root::

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
    pixi run -e dev python docs/source/plots/_quadrature.py reference
    pixi run -e torch python docs/source/plots/_quadrature.py torch
    pixi run -e jax python docs/source/plots/_quadrature.py jax

Each run replaces its own columns of ``quadrature_{small,large,errors}.csv``, which
are the page's tables. ``tests/core/test_scale_mixture.py`` holds their other
columns to the code.
"""

from __future__ import annotations

import csv
import functools
import importlib
import math
import pathlib
import sys
import time
import warnings

import astropy.units as u
import numpy as np
import scipy.linalg

from ampere.core import Spectrum
from ampere.core.scale_mixture import error_bound, evaluate, largest_step, mixture_rule

HERE = (
    pathlib.Path(__file__).parent if "__file__" in globals() else pathlib.Path("docs/source/plots")
)
#: ``None`` is the default.
TOLERANCES = (1e-15, None, 1e-10, 1e-8, 1e-7, 1e-6)
#: Samples, realisations, whether a process stands beside the matrix.
CASES = {"small": (30, 35, True), "large": (400, 450, True), "errors": (400, 450, False)}
TITLES = {
    "small": "30 samples, with a process",
    "large": "400 samples, with a process",
    "errors": "400 samples, uncertainties alone",
}
SIGMA, AMPLITUDE, LENGTH = 0.05, 0.1, 1.5
FIXED = ["tolerance (nats)", "step", "nodes", "bound (nats)", "actual error (nats)"]
BACKENDS = ("reference", "torch", "jax")


@functools.cache
def data(case: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(grid, matrix, residual)``: a correlated error, a process and noise, drawn once."""
    size, count, process = CASES[case]
    rng = np.random.default_rng(828)
    grid = np.linspace(1.0, 1.0 + 0.25 * size, size)
    apart = np.abs(np.subtract.outer(grid, grid))
    truth = 0.1**2 * np.exp(-apart / 0.4)
    draws = rng.multivariate_normal(np.zeros(size), truth, size=count + 1)
    residual = draws[0] + SIGMA * rng.standard_normal(size)
    if process:
        residual = residual + rng.multivariate_normal(np.zeros(size), kernel(apart, AMPLITUDE))
    return grid, np.cov(draws[1:], rowvar=False), residual


def kernel(apart: np.ndarray, amplitude: float) -> np.ndarray:
    """The Matern-3/2 of ``ampere.core.Matern32``."""
    scaled = math.sqrt(3.0) * apart / LENGTH
    return amplitude**2 * (1.0 + scaled) * np.exp(-scaled)


class Curve:
    """The log-likelihood of one amplitude at any spacing, refused ones included.

    The public classes refuse a spacing whose error could be seen; this calls the
    quadrature itself, on one decomposition per amplitude.
    """

    def __init__(self, case: str, amplitude: float = AMPLITUDE) -> None:
        size, count, process = CASES[case]
        grid, matrix, residual = data(case)
        scale = matrix * (count - 1) / (count - size)
        rest = SIGMA**2 * np.eye(size)
        if process:
            rest = rest + kernel(np.abs(np.subtract.outer(grid, grid)), amplitude)
        self.count, self.size = count, size
        values, vectors = scipy.linalg.eigh(scale, rest + scale)
        self.eigenvalues, self.z = np.clip(values, 0.0, 1.0), vectors.T @ residual
        root = np.linalg.cholesky(rest + scale)
        self.constant = -float(np.sum(np.log(np.diag(root)))) - 0.5 * size * math.log(2 * math.pi)

    def __call__(self, step: float) -> float:
        rule = mixture_rule(self.count - self.size, self.size, step)
        return self.constant + evaluate(rule, self.eigenvalues, self.z).log_density


def derived_step(case: str) -> float:
    return largest_step(0.5 * CASES[case][1])


def coarsest_step(case: str) -> float:
    """The widest spacing ampere accepts."""
    return largest_step(0.5 * CASES[case][1], 1e-6)


def errors(case: str, steps: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The error at each spacing, against a quarter of the derived one, and its bound."""
    curve = Curve(case)
    exact = curve(derived_step(case) / 4.0)
    found = np.array([abs(curve(step) - exact) for step in steps])
    return found, np.array([error_bound(step, 0.5 * CASES[case][1]) for step in steps])


def outcome(case: str, steps: np.ndarray) -> np.ndarray:
    """How far each spacing moves the fitted ln(amplitude), in posterior standard deviations."""
    grid = np.log(AMPLITUDE) + np.linspace(-2.5, 2.5, 81)
    curves = [Curve(case, math.exp(x)) for x in grid]

    def moments(step: float) -> tuple[float, float]:
        logs = np.array([curve(step) for curve in curves])
        weights = np.exp(logs - logs.max())
        weights /= weights.sum()
        mean = float(weights @ grid)
        return mean, math.sqrt(float(weights @ (grid - mean) ** 2))

    mean, deviation = moments(derived_step(case) / 4.0)
    return np.array([abs(moments(step)[0] - mean) / deviation for step in steps])


# -- the figures ----------------------------------------------------------------

INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
#: Fixed per entity: blue and orange, then aqua, each with a marker of its own.
STYLES = {
    "reference": ("#257de0", "o", "reference (numpy)"),
    "torch": ("#f47230", "s", "torch"),
    "jax": ("#00b894", "^", "jax"),
}


def panels(cases: tuple[str, ...], label: str):
    """One axis per problem, in the figures' common dress."""
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        1, len(cases), figsize=(3.4 * len(cases), 3.6), sharey=True, layout="constrained"
    )
    for axis, case in zip(axes, cases, strict=True):
        axis.set_title(TITLES[case], fontsize=10, color=INK)
        axis.set_xlabel("spacing, in log(scale)", color=MUTED)
        axis.tick_params(colors=MUTED)
        axis.grid(color=GRID, linewidth=0.6)
        axis.set_axisbelow(True)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(label, color=MUTED)
    return figure, axes


def mark_the_range(axis, case: str, top: float) -> None:
    """The default spacing, and the ones ampere refuses."""
    axis.axvline(derived_step(case), color=MUTED, linewidth=1.0, linestyle=":")
    axis.axvspan(coarsest_step(case), top, color="#efefef", linewidth=0.0, zorder=0)
    axis.set_xlim(right=top)
    text = {"transform": axis.get_xaxis_transform(), "fontsize": 8, "color": INK, "rotation": 90}
    axis.text(derived_step(case), 0.98, "default ", ha="right", va="top", **text)
    axis.text(coarsest_step(case), 0.98, " refused", ha="left", va="top", **text)


# -- the tables -----------------------------------------------------------------


def composed(case: str, backend: str, **setting: float):
    """``(noise, evaluate)`` through the public classes; *evaluate* scores the data once."""
    module = importlib.import_module(
        "ampere.core" if backend == "reference" else f"ampere.backends.{backend}"
    )
    grid, matrix, residual = data(case)
    size, count, process = CASES[case]
    observed = Spectrum(grid * u.um, residual * u.Jy, uncertainty=np.full(size, SIGMA) * u.Jy)
    covariance = module.FixedCovarianceNoise(
        matrix * u.Jy**2, family="student_t", n_realisations=count, **setting
    )
    form = module.Matern32(AMPLITUDE, LENGTH)
    noise = covariance + module.GaussianProcessNoise(form) if process else covariance
    everything = np.ones(size, dtype=bool)
    solver = noise.solver_for(observed, everything)
    values = {"amplitude": AMPLITUDE, "length_scale": LENGTH}
    arguments = (form, grid[:, None], residual, np.full(size, SIGMA**2), values)
    if backend == "torch":
        torch = importlib.import_module("torch")
        tensors = [torch.as_tensor(a) if isinstance(a, np.ndarray) else a for a in arguments]
        return covariance, lambda: float(solver.log_marginal_likelihood_native(*tensors))
    if backend == "jax":
        jax = importlib.import_module("jax")
        compiled = jax.jit(
            lambda r, a: solver.log_marginal_likelihood_jax(
                form, arguments[1], r, arguments[3], {"amplitude": a, "length_scale": LENGTH}
            )
        )
        return covariance, lambda: float(compiled(residual, AMPLITUDE))
    return covariance, lambda: float(solver.log_marginal_likelihood(*arguments))


def rows(case: str, backend: str) -> list[tuple[object, float]]:
    """``(noise, log-likelihood, evaluate)`` for every tolerance."""
    made = []
    for tolerance in TOLERANCES:
        setting = {} if tolerance is None else {"quadrature_tolerance": tolerance}
        made.append(composed(case, backend, **setting))
    return made


def fixed_columns(case: str, backend: str = "reference") -> list[list[str]]:
    """Everything in a table that no clock measures."""
    exact = composed(case, backend, quadrature_step=derived_step(case) / 4.0)[1]()
    found = []
    for tolerance, (noise, score) in zip(TOLERANCES, rows(case, backend), strict=True):
        found.append(
            [
                "default" if tolerance is None else f"{tolerance:.0e}",
                f"{noise.quadrature_spacing:.4f}",
                str(noise.quadrature_nodes),
                f"{noise.quadrature_bound:.1e}",
                "below 1e-13" if (error := abs(score() - exact)) < 1e-13 else f"{error:.0e}",
            ]
        )
    return found


def time_all(case: str, backend: str, repeats: int = 40) -> list[float]:
    """The median time of an evaluation at each tolerance, in ms, the rows taken in turn."""
    scores = [score for _, score in rows(case, backend)]
    for score in scores:
        score(), score()
    clocks = np.empty((repeats, len(scores)))
    for repeat in range(repeats):
        for index, score in enumerate(scores):
            start = time.perf_counter()
            for _ in range(3):
                score()
            clocks[repeat, index] = (time.perf_counter() - start) / 3.0
    return list(1e3 * np.median(clocks, axis=0))


def read(case: str) -> list[dict[str, str]]:
    with (HERE / f"quadrature_{case}.csv").open(newline="") as handle:
        return list(csv.DictReader(handle))


def main(backend: str) -> None:
    header = FIXED + [f"{name} {what}" for name in BACKENDS for what in ("(ms)", "(relative)")]
    for case in CASES:
        path = HERE / f"quadrature_{case}.csv"
        table = read(case) if path.exists() else [dict.fromkeys(header, "") for _ in TOLERANCES]
        if backend == "reference":
            for row, cells in zip(table, fixed_columns(case), strict=True):
                row.update(zip(FIXED, cells, strict=True))
        times = time_all(case, backend)
        for row, taken in zip(table, times, strict=True):
            row[f"{backend} (ms)"] = f"{taken:.3g}"
            row[f"{backend} (relative)"] = f"{taken / times[TOLERANCES.index(None)]:.2f}"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, header, lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
        print(case, backend, path.read_text(), sep="\n")


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    if sys.argv[1] == "jax":
        importlib.import_module("ampere.backends.jax").configure_x64()
    main(sys.argv[1])
