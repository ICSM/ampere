"""Compose, find, fit and compare: one binary, four datasets, three backends.

**The problem.** A star's two files give two sets of squared visibilities and
two of closure phases. One shipped ``Binary`` predicts all four through four
instruments on its one ``sky`` channel, so the companion's position and flux
ratio are shared across the files by construction. Squared visibilities are
scored by a Gaussian family, closure phases by a von Mises.

**The noise models** (:data:`ARMS`):

``"independent"``
    The errors in the files, taken as they are.
``"flexible"``
    A Gaussian process over ``(u, v)`` on each file's squared visibilities, on
    top of those errors: calibration errors are shared by neighbouring samples,
    and the errors in the file do not say so.
``"flexible_phases"``
    The same, and a **latent** Gaussian process on each file's closure phases. A
    process added to a wrapped angle has no closed-form marginal, so every closure
    phase brings one latent value and the fit needs a gradient: torch and jax only.

**The width.** ``Binary`` gives both stars one Gaussian width; the paper gives them
two discs, whose limb darkening is ignored here. A uniform disc of diameter ``d`` and a
Gaussian of full width ``w`` have the same visibility to second order in the baseline
when ``w = d sqrt(ln 2 / 2)``, so the width is **fixed** (it is a buffer) at that of
the flux-weighted mean square of the paper's diameters (:func:`equivalent_width`).
:func:`width_cost` measures what the shared width does to the answer.

**Where the chains start.** The likelihood of a binary on six baselines has a local
maximum at every fringe, and nearly all of them are hopeless, so a chain started from
the prior stays where it lands. :func:`find_companion` does what CANDID does: it scores a
grid of offsets over the whole prior, both flux ratio and position free of any
published number, and polishes the best. Chains start around that point; their R-hat
therefore says that they agree about *that* maximum, and the grid, with the nested
sampler that draws from the whole prior, says that no other is worth having.

**What is taken from the paper.** Only :func:`compare` reads the published offset.
The width takes the paper's two diameters, which it held fixed, and weights them by the
flux ratio it *found*: a result, then, though one that hardly matters
(:func:`equivalent_width`).

**One file at a time.** A star's two files are two measurements of one companion.
:func:`split` fits each file, and each observable in it, by least squares, and
:func:`run_arm` takes a ``files`` argument to sample one alone.
"""

from __future__ import annotations

import dataclasses
import time
from collections.abc import Mapping, Sequence
from typing import Any

import astropy.units as u
import numpy as np
import scipy.optimize
import scipy.stats as st

from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    VonMisesFamily,
)

from .data import STARS, TOLERANCE, Star, read

__all__ = [
    "ARMS",
    "BACKENDS",
    "BUDGETS",
    "CI_BUDGET",
    "FIELD",
    "PRIORS",
    "SEED",
    "Budget",
    "Comparison",
    "build_problem",
    "chi_square",
    "compare",
    "equivalent_width",
    "find_companion",
    "fit",
    "offsets",
    "split",
    "unequal_pair",
    "width_cost",
]

ARMS: tuple[str, ...] = ("independent", "flexible", "flexible_phases")
BACKENDS: tuple[str, ...] = ("reference", "torch", "jax")
SEED = 20261230

#: The same priors for both stars. The position angle covers the whole circle, so a
#: companion on the wrong side of the primary is inside the prior and can be found.
#: The flux ratio stops short of one: a pair with ratio ``1/f`` at the opposite offset is
#: the *same picture* moved, and no visibility amplitude or closure phase can tell them
#: apart, so allowing both would give two equal maxima for one answer.
PRIORS: dict[str, Any] = {
    "separation": st.uniform(0.5, 5.5),  # mas: 0.5 to 6
    "position_angle": st.uniform(-np.pi, 2.0 * np.pi),  # radians east of north
    "flux_ratio": st.uniform(0.05, 0.93),
}
#: The image's width: twice the largest separation, and room for the star itself.
FIELD = 13.0 * u.mas
#: Pixel size in units of the components' Gaussian sigma. On an evenly spaced grid the
#: rectangle rule's error on a Gaussian is about ``4 exp(-2 pi^2 / PIXEL^2)``: 1e-5 of
#: the flux, far below the errors.
PIXEL = 1.25

#: The flexible arms' kernel priors. Amplitudes are in the units of the data (a squared
#: visibility; radians), length scales in wavelengths, from a fraction of the shortest
#: baseline to more than the longest.
GP_AMPLITUDE = {"vis2": st.halfnorm(scale=0.05), "t3": st.halfnorm(scale=0.05)}
GP_LENGTH_SCALE = st.loguniform(3.0e6, 2.0e8)

MAS = float((1.0 * u.mas).to(u.rad).value)


@dataclasses.dataclass(frozen=True)
class Budget:
    """An engine and its settings: walkers or chains, kept draws, and warm-up."""

    engine: str
    chains: int
    draws: int
    warmup: int

    def __str__(self) -> str:
        if self.engine == "dynesty":
            return f"{self.draws} live points"
        what = "walkers" if self.engine == "emcee" else "chains"
        return f"{self.chains} {what} x {self.draws} (after {self.warmup})"


#: NUTS's doubling limit. The position is known to a thousandth of its prior and the GP's
#: hyperparameters hardly at all, so until the mass matrix has learnt that, a trajectory
#: at the default limit of ten takes a thousand steps; seven is ample afterwards.
TREE_DEPTH = 7

#: The documented runs.
BUDGETS: dict[str, Budget] = {
    "emcee": Budget("emcee", chains=32, draws=2000, warmup=500),
    "nuts": Budget("nuts", chains=4, draws=1000, warmup=500),
    "dynesty": Budget("dynesty", chains=1, draws=400, warmup=0),
}
#: The per-PR run (``tests/interferometry/test_vlti_binaries.py``).
CI_BUDGET = Budget("emcee", chains=8, draws=1000, warmup=150)


# ---------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------


def _modules(backend: str) -> tuple[Any, Any]:
    """The backend's noise pieces and its ``interferometry`` module, imported lazily."""
    if backend == "reference":
        import ampere.backends.reference.interferometry as itf
        import ampere.core as pieces
    elif backend == "torch":
        import ampere.backends.torch as pieces  # type: ignore[no-redef]
        import ampere.backends.torch.interferometry as itf  # type: ignore[no-redef]
    elif backend == "jax":
        import ampere.backends.jax as pieces  # type: ignore[no-redef]

        pieces.configure_x64()
        import ampere.backends.jax.interferometry as itf  # type: ignore[no-redef]
    else:
        raise ValueError(f"unknown backend {backend!r}; the three are {BACKENDS!r}.")
    return pieces, itf


def equivalent_width(star: Star) -> float:
    """The one Gaussian FWHM, mas, that stands for the paper's two discs.

    To second order a uniform disc's visibility is ``1 - (pi d rho)^2 / 8`` and a
    Gaussian's ``1 - (pi w rho)^2 / (4 ln 2)``; the pair's envelope takes the
    flux-weighted mean of the squared diameters. The paper's diameters are
    limb-darkened ones, taken here as uniform. The weight is the *published* flux
    ratio, which the paper fitted; any
    weight from 0.05 to one moves the fitted offset by at most 0.0002 mas.
    """
    first, second = star.diameters
    ratio = star.flux_ratio
    mean_square = (first**2 + ratio * second**2) / (1.0 + ratio)
    return float(np.sqrt(mean_square * np.log(2.0) / 2.0))


def _grid_size(width: float) -> int:
    """Pixels across the field that resolve a component of FWHM *width* mas."""
    return int(np.ceil(FIELD.value / (PIXEL * width / np.sqrt(8.0 * np.log(2.0))))) + 1


def _instrument(itf: Any, container: Any, kind: str, label: str) -> Instrument:
    """Fourier sampling at the observed baselines, then the observable."""
    sample = itf.FourierSample.from_observed(container, field_of_view=FIELD)
    observable = (
        itf.SquaredAmplitude(normalisation=1.0 * u.Jy) if kind == "vis2" else itf.ClosurePhase()
    )
    return Instrument([sample, observable], channel="sky", label=label)


def _noise(pieces: Any, arm: str, kind: str) -> Any:
    if arm not in ARMS:
        raise ValueError(f"unknown arm {arm!r}; the three are {ARMS!r}.")
    if arm == "independent" or (kind == "t3" and arm != "flexible_phases"):
        return pieces.IndependentNoise()
    axes = ("u", "v") if kind == "vis2" else ("u1", "v1", "u2", "v2")
    kernel = pieces.Matern32(GP_AMPLITUDE[kind], GP_LENGTH_SCALE, axes=axes)
    return pieces.GaussianProcessNoise(kernel, pieces.DenseGP())


def build_problem(
    star: Star,
    backend: str = "reference",
    arm: str = "independent",
    *,
    width: float | None = None,
    files: Sequence[int] = (1, 2),
    seed: int = SEED,
) -> FittingProblem:
    """One shared ``Binary`` and the star's four datasets, on *backend*, under *arm*.

    *files* keeps only the datasets of those files, numbered from one.
    """
    pieces, itf = _modules(backend)
    fwhm = equivalent_width(star) if width is None else float(width)
    # The model keeps its own, evenly spaced grid. The four instruments ask only for the
    # Nyquist step of the baselines, about 1 mas, and the stars are a tenth of that
    # across; and the union of four slightly different requests is an unevenly spaced
    # grid, on which a Gaussian this narrow is integrated less accurately.
    model = itf.Binary.on_field(
        FIELD,
        _grid_size(fwhm),
        channels="sky",
        component_fwhm=fwhm,
        flux=1.0,
        adopt_grid=False,
        **PRIORS,
    )
    datasets = {}
    for label, container in read(star).items():
        kind, number = label.split("_")
        if int(number) not in files:
            continue
        family = GaussianFamily() if kind == "vis2" else VonMisesFamily()
        datasets[label] = Dataset(
            container,
            _instrument(itf, container, kind, label),
            likelihood=Likelihood(family, _noise(pieces, arm, kind)),
            label=label,
        )
    return FittingProblem(model, DatasetCollection(datasets), seed=seed)


# ---------------------------------------------------------------------------
# Predictions, residuals and chi-squares, through ampere's own model and steps
# ---------------------------------------------------------------------------


def _point(east: float, north: float, ratio: float) -> dict[str, float]:
    return {
        "model.separation": float(np.hypot(east, north)),
        "model.position_angle": float(np.arctan2(east, north)),
        "model.flux_ratio": float(ratio),
    }


def _residuals(observed: Mapping[str, Any], predicted: Mapping[str, Any]) -> dict[str, np.ndarray]:
    """Residuals in units of the files' errors, closure phases wrapped, by observable."""
    collected: dict[str, list[np.ndarray]] = {"vis2": [], "t3": []}
    for label, data in observed.items():
        kind = label.split("_")[0]
        difference = np.asarray(data.values) - np.asarray(predicted[label].values)
        if kind == "t3":
            difference = np.angle(np.exp(1j * difference))
        keep = np.ones(difference.shape, bool) if data.mask is None else ~np.asarray(data.mask)
        collected[kind].append((difference / np.asarray(data.uncertainty))[keep])
    return {kind: np.concatenate(parts) for kind, parts in collected.items() if parts}


def _predict(
    problem: FittingProblem, star: Star, point: tuple[float, float, float], unequal: bool
) -> Mapping[str, Any]:
    if unequal:
        return unequal_pair(star, *point)
    # Not ``problem.predict``, which refuses a point outside the priors: an inverted
    # flux ratio is one, and it is worth asking about.
    sky = problem.models["model"].evaluate(**_strip(_point(*point)))
    return {label: dataset.predict(sky) for label, dataset in problem.datasets.items()}


def unequal_pair(star: Star, east: float, north: float, ratio: float) -> Mapping[str, Any]:
    """Predictions for components of two different widths, out of ``Binary`` alone.

    An image is linear in brightness, so a pair whose components differ is a sum of
    three equal-width ones: the primary alone at its own width, plus a whole pair at
    the secondary's width, minus that pair's primary. What this costs is three
    evaluations; what it buys is the paper's assumption (two stars, two sizes),
    through the same model, steps and data as the fit.
    """
    widths = [diameter * np.sqrt(np.log(2.0) / 2.0) for diameter in star.diameters]
    # The narrower component sets the grid, and every term must share it.
    problem = build_problem(star, width=min(widths))
    _, itf = _modules("reference")
    image = problem.models["model"].evaluate(**_strip(_point(east, north, ratio)))["sky"]
    x, y = image.x, image.y

    def pair(width: float, flux_ratio: float, flux: float) -> np.ndarray:
        point = {**_strip(_point(east, north, ratio)), "flux_ratio": flux_ratio, "flux": flux}
        model = itf.Binary(x.values, y.values, component_fwhm=width, adopt_grid=False, **point)
        return np.asarray(model.evaluate()["sky"].values)

    primary = 1.0 / (1.0 + ratio)
    total = (
        pair(widths[0], 0.0, primary) + pair(widths[1], ratio, 1.0) - pair(widths[1], 0.0, primary)
    )
    from ampere.core import ModelResult

    sky = ModelResult({"sky": image.with_values(total)})
    return {label: dataset.predict(sky) for label, dataset in problem.datasets.items()}


def _strip(point: Mapping[str, float]) -> dict[str, float]:
    return {name.removeprefix("model."): value for name, value in point.items()}


def chi_square(
    star: Star,
    east: float,
    north: float,
    ratio: float,
    *,
    unequal: bool = False,
    problem: FittingProblem | None = None,
) -> dict[str, float]:
    """Chi-square per sample of each observable for a companion at (*east*, *north*).

    *unequal* gives the two components the paper's two sizes (:func:`unequal_pair`);
    the default is the model the fits use.
    """
    if problem is None:
        problem = build_problem(star)
    residuals = _residuals(read(star), _predict(problem, star, (east, north, ratio), unequal))
    return {kind: float(np.mean(values**2)) for kind, values in residuals.items()}


def width_cost(star: Star) -> dict[str, np.ndarray]:
    """Least-squares ``(east, north, flux ratio)`` with one width, and with the paper's two.

    The difference is what sharing one Gaussian width costs. Least squares rather than
    sampling, because the difference is far smaller than a posterior's Monte Carlo error.
    """
    observed = read(star)
    problem = build_problem(star)
    start = find_companion(star, problem=problem)
    found = {}
    for name, unequal in (("one width", False), ("two widths", True)):

        def residual(point: np.ndarray, unequal: bool = unequal) -> np.ndarray:
            predicted = _predict(problem, star, tuple(point), unequal)
            return np.concatenate(list(_residuals(observed, predicted).values()))

        found[name] = scipy.optimize.least_squares(
            residual, start, x_scale=(1e-2, 1e-2, 1e-2), diff_step=1e-4
        ).x
    return found


def split(star: Star) -> dict[tuple[str, str], tuple[np.ndarray, np.ndarray, float]]:
    """Least squares on parts of the data, keyed by (files, observables).

    Each value is ``(east, north, flux ratio)``, the covariance the files' errors imply,
    and chi-square per sample. Every part starts from the best fit to all the data, so a
    part is asked where *it* would move the companion, not whether it could find it.
    """
    observed = read(star)
    problem = build_problem(star)
    start = find_companion(star, problem=problem)
    found = {}
    for files in ("1 and 2", "1", "2"):
        for kinds in ("both", "vis2", "t3"):
            chosen = {
                label: data
                for label, data in observed.items()
                if label.split("_")[1] in files and kinds in ("both", label.split("_")[0])
            }

            def residual(point: np.ndarray, chosen: dict[str, Any] = chosen) -> np.ndarray:
                predicted = _predict(problem, star, tuple(point), False)
                return np.concatenate(list(_residuals(chosen, predicted).values()))

            result = scipy.optimize.least_squares(residual, start, x_scale=1e-2, diff_step=1e-4)
            covariance = np.linalg.inv(result.jac.T @ result.jac)
            found[files, kinds] = (result.x, covariance, float(np.mean(result.fun**2)))
    return found


# ---------------------------------------------------------------------------
# Finding the companion
# ---------------------------------------------------------------------------


def find_companion(
    star: Star, *, problem: FittingProblem | None = None, spacing: float = 0.4
) -> np.ndarray:
    """``(east, north, flux ratio)`` of the best companion anywhere in the prior.

    A grid of offsets *spacing* mas apart (the fringe spacing of the longest baseline is
    2.4) at one flux ratio, scored by the independent-noise posterior on the
    reference backend, then a simplex from each of the best five.
    """
    if problem is None:
        problem = build_problem(star)
    outer = float(PRIORS["separation"].support()[1])
    axis = np.arange(-outer, outer + 0.5 * spacing, spacing)

    def score(point: Sequence[float]) -> float:
        value = -problem.log_prob(_point(*point))
        return value if np.isfinite(value) else 1e30

    grid = [(east, north, 0.5) for east in axis for north in axis]
    ranked = sorted(grid, key=score)[:5]
    polished = [
        scipy.optimize.minimize(
            score,
            point,
            method="Nelder-Mead",
            options={
                "initial_simplex": np.array(point)
                + np.array([[0, 0, 0], [0.2, 0, 0], [0, 0.2, 0], [0, 0, 0.1]]),
                "xatol": 1e-4,
                "fatol": 1e-3,
            },
        )
        for point in ranked
    ]
    return np.asarray(min(polished, key=lambda result: result.fun).x)


# ---------------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------------


def _starts(problem: FittingProblem, best: np.ndarray, chains: int) -> np.ndarray:
    """Start positions: a small ball at *best*, and prior draws for everything else."""
    rng = np.random.default_rng(SEED)
    centre = _point(*best)
    scatter = {"model.separation": 0.01, "model.position_angle": 0.005, "model.flux_ratio": 0.01}
    prior = np.array(
        [problem.prior_transform(row) for row in rng.random((chains, problem.free_size))]
    )
    for column, name in enumerate(problem.parameters.free_names):
        if name in centre:
            prior[:, column] = centre[name] + scatter[name] * rng.standard_normal(chains)
    return prior


def fit(
    star: Star,
    backend: str = "reference",
    arm: str = "independent",
    *,
    budget: Budget | None = None,
    best: np.ndarray | None = None,
    files: Sequence[int] = (1, 2),
) -> tuple[Any, float]:
    """Sample one arm; the run, and its wall time in seconds (sampling only)."""
    from ampere.inference import DynestyEngine, EmceeEngine, NUTSEngine

    if budget is None:
        budget = BUDGETS["emcee" if backend == "reference" else "nuts"]
    problem = build_problem(star, backend, arm, files=files)
    if budget.engine == "dynesty":
        started = time.perf_counter()
        run = DynestyEngine(problem, live_points=budget.draws).run()
        return run, time.perf_counter() - started
    if best is None:
        best = find_companion(star, problem=build_problem(star, files=files))
    starts = _starts(problem, best, budget.chains)
    started = time.perf_counter()
    if budget.engine == "emcee":
        run = EmceeEngine(problem, walkers=budget.chains).run(
            budget.warmup + budget.draws, burn_in=budget.warmup, initial=starts
        )
    else:
        run = NUTSEngine(problem).run(
            budget.draws,
            warmup=budget.warmup,
            chains=budget.chains,
            initial=starts,
            max_tree_depth=TREE_DEPTH,
        )
    return run, time.perf_counter() - started


def offsets(run: Any) -> dict[str, np.ndarray]:
    """``east``, ``north`` (mas) and ``flux_ratio`` draws, ``(chain, draw)``."""
    posterior = run["posterior"]
    separation = np.asarray(posterior["model.separation"].values, dtype=float)
    angle = np.asarray(posterior["model.position_angle"].values, dtype=float)
    return {
        "east": separation * np.sin(angle),
        "north": separation * np.cos(angle),
        "flux_ratio": np.asarray(posterior["model.flux_ratio"].values, dtype=float),
    }


@dataclasses.dataclass(frozen=True)
class Comparison:
    """One arm against the paper. Intervals are the 16th, 50th and 84th percentiles."""

    star: str
    backend: str
    arm: str
    budget: Budget
    seconds: float
    #: The worst R-hat and the smallest bulk ESS over **every** sampled parameter; NaN
    #: for a nested sampler, whose draws are not a chain.
    rhat: float
    ess: float
    divergences: int
    east: tuple[float, float, float]
    north: tuple[float, float, float]
    flux_ratio: tuple[float, float, float]
    #: From the median offset to the published one, mas.
    distance: float
    #: Fitted minus published flux ratio, over the two errors added in quadrature.
    flux_sigma: float
    #: The fraction of draws nearer the published offset than its mirror image.
    right_side: float
    #: Which of the star's files were fitted.
    files: tuple[int, ...] = (1, 2)

    @property
    def passes(self) -> bool:
        return self.distance <= TOLERANCE


def compare(
    star: Star,
    run: Any,
    *,
    backend: str,
    arm: str,
    budget: Budget,
    seconds: float,
    files: Sequence[int] = (1, 2),
) -> Comparison:
    """Summarise *run* and set it beside the published row."""
    import arviz

    draws = offsets(run)
    quantiles = {
        name: tuple(float(q) for q in np.quantile(values, (0.16, 0.5, 0.84)))
        for name, values in draws.items()
    }
    rhat = ess = float("nan")
    if budget.engine != "dynesty":
        posterior = run["posterior"].dataset
        rhats, esses = arviz.rhat(posterior), arviz.ess(posterior, method="bulk")
        rhat = max(float(np.max(rhats[name].values)) for name in rhats.data_vars)
        ess = min(float(np.min(esses[name].values)) for name in esses.data_vars)
    divergences = 0
    if budget.engine == "nuts" and "diverging" in run["sample_stats"]:
        divergences = int(np.sum(run["sample_stats"]["diverging"].values))
    distance = float(np.hypot(quantiles["east"][1] - star.east, quantiles["north"][1] - star.north))
    flux_error = float(np.hypot(np.std(draws["flux_ratio"]), star.flux_ratio_error))
    side = draws["east"] * star.east + draws["north"] * star.north > 0.0
    return Comparison(
        star=star.name,
        backend=backend,
        arm=arm,
        budget=budget,
        seconds=seconds,
        rhat=rhat,
        ess=ess,
        divergences=divergences,
        east=quantiles["east"],
        north=quantiles["north"],
        flux_ratio=quantiles["flux_ratio"],
        distance=distance,
        flux_sigma=(quantiles["flux_ratio"][1] - star.flux_ratio) / flux_error,
        right_side=float(np.mean(side)),
        files=tuple(files),
    )


def run_arm(
    name: str,
    backend: str,
    arm: str,
    budget: Budget | None = None,
    best: np.ndarray | None = None,
    files: Sequence[int] = (1, 2),
) -> Comparison:
    """:func:`fit` and :func:`compare` for the star called *name*."""
    star = STARS[name]
    if budget is None:
        budget = BUDGETS["emcee" if backend == "reference" else "nuts"]
    run, seconds = fit(star, backend, arm, budget=budget, best=best, files=files)
    return compare(star, run, backend=backend, arm=arm, budget=budget, seconds=seconds, files=files)
