"""How good is the recipe? The learnt harmonic mean and the bridge against known answers.

Each problem here has an evidence known in closed form or by quadrature. Both
estimators read the same draws, and the table reports how far each lands from the
truth, and that distance in units of its own error::

    python -m examples.harmonic_evidence.measure line --seeds 20
    python -m examples.harmonic_evidence.measure two-modes-far --draws exact --seeds 20

``--draws exact`` takes independent draws from the closed-form posterior, which
isolates the estimator from the sampler; ``--draws emcee`` is what a user has.
About a minute a seed. ``docs/source/compare.rst`` quotes the results. Nothing
in the test suites calls this: ``harmonic`` is not installed there.
"""

from __future__ import annotations

import argparse
import dataclasses
import math
import warnings
from collections.abc import Callable, Sequence
from typing import Any

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum

from .recipe import GRID, SIGMA, build_problem, draws_and_density, learnt_harmonic_mean

WALKERS, STEPS, BURN_IN = 32, 1500, 500
PRIOR = {"slope": (1.5, 1.0), "offset": (0.0, 1.0)}


@dataclasses.dataclass(frozen=True)
class Case:
    """A problem, its exact ln Z, and a sampler of its exact posterior where there is one."""

    problem: Callable[[int], FittingProblem]
    exact: float
    sample: Callable[[np.random.Generator, tuple[int, int]], np.ndarray] | None = None
    #: ``None`` is emcee's default, a ball at the optimiser's mode.
    initial: str | None = None


class NormalLine(Model):
    """The conjugate line of ``tests/results/test_compare.py``."""

    def __init__(self) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        for name, given in PRIOR.items():
            self.register_parameter(Parameter(name, st.norm(*given)))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + c["offset"]) * u.Jy)


def conjugate_line() -> Case:
    data = 2.0 * GRID + 0.2 + np.random.default_rng(20261224).normal(0.0, SIGMA, GRID.size)
    observed = Spectrum(GRID * u.um, data * u.Jy, uncertainty=np.full(GRID.size, SIGMA) * u.Jy)
    design = np.stack([GRID, np.ones_like(GRID)], axis=1)
    mean = np.array([m for m, _ in PRIOR.values()])
    precision = np.diag([s**-2 for _, s in PRIOR.values()])
    marginal = SIGMA**2 * np.eye(GRID.size) + design @ np.linalg.inv(precision) @ design.T
    covariance = np.linalg.inv(precision + design.T @ design / SIGMA**2)
    centre = covariance @ (precision @ mean + design.T @ data / SIGMA**2)
    return Case(
        lambda seed: FittingProblem(NormalLine(), [Dataset(observed, label="spec")], seed=seed),
        float(st.multivariate_normal(design @ mean, marginal).logpdf(data)),
        lambda rng, shape: rng.multivariate_normal(centre, covariance, size=shape),
    )


def bounded_line() -> Case:
    """The recipe's own problem, by quadrature over its two parameters."""
    slopes, offsets = np.linspace(0.0, 2.5, 1001), np.linspace(-3.0, 4.0, 1001)
    problem = build_problem()
    dataset = problem.datasets["spec"].observed
    flux = np.asarray(dataset.values, dtype=float)
    residual = flux[:, None, None] - slopes[:, None] * GRID[:, None, None] - offsets
    log_q = (
        st.norm(0.0, SIGMA).logpdf(residual).sum(axis=0)
        + st.uniform(0.0, 2.5).logpdf(slopes)[:, None]
        + st.norm(0.0, 1.0).logpdf(offsets)
    )
    density = np.exp(log_q - log_q.max())
    integral = np.trapezoid(np.trapezoid(density, offsets, axis=1), slopes)
    return Case(build_problem, float(math.log(integral) + log_q.max()))


#: Two normal modes of the likelihood: weights, widths, and the prior's width.
WEIGHTS, WIDTHS, PRIOR_WIDTH = np.array([0.7, 0.3]), np.array([1.0, 0.5]), 5.0


class TwoModes(Model):
    """One datum whose Gaussian likelihood is a two-component normal mixture in theta.

    The datum is 0 +/- 1 and the prediction is sqrt(2 (ln C - ln mixture)), so the
    likelihood is the mixture over C sqrt(2 pi), exactly. C is a bound on the mixture.
    """

    def __init__(self, size: int, separation: float) -> None:
        self.centres = np.zeros((2, size))
        self.centres[:, 0] = [-0.5 * separation, 0.5 * separation]
        self.log_bound = math.log(np.sum(WEIGHTS * (2.0 * math.pi * WIDTHS**2) ** (-0.5 * size)))
        self.names = [f"t{i}" for i in range(size)]
        for name in self.names:
            self.register_parameter(Parameter(name, st.norm(0.0, PRIOR_WIDTH)))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        theta = np.array([float(c[name]) for name in self.names])
        terms = (
            np.log(WEIGHTS)
            - 0.5 * theta.size * np.log(2.0 * math.pi * WIDTHS**2)
            - 0.5 * np.sum((theta - self.centres) ** 2, axis=1) / WIDTHS**2
        )
        deficit = self.log_bound - np.logaddexp(*terms)
        return Spectrum([1.0] * u.um, [math.sqrt(2.0 * max(deficit, 0.0))] * u.Jy)


def two_modes(size: int, separation: float, initial: str | None = "prior") -> Case:
    model = TwoModes(size, separation)
    datum = Spectrum([1.0] * u.um, [0.0] * u.Jy, uncertainty=[1.0] * u.Jy)
    prior, own = PRIOR_WIDTH**2, WIDTHS**2
    square = np.sum(model.centres**2, axis=1)
    masses = (
        np.log(WEIGHTS)
        - 0.5 * size * np.log(2.0 * math.pi * (own + prior))
        - 0.5 * square / (own + prior)
    )
    share = np.exp(masses - np.logaddexp(*masses))
    variance = 1.0 / (1.0 / own + 1.0 / prior)
    means = model.centres * (variance / own)[:, None]

    def sample(rng: np.random.Generator, shape: tuple[int, int]) -> np.ndarray:
        which = rng.choice(2, p=share, size=shape)
        noise = rng.standard_normal((*shape, size))
        return means[which] + np.sqrt(variance)[which][..., None] * noise

    return Case(
        lambda seed: FittingProblem(
            TwoModes(size, separation), [Dataset(datum, label="datum")], seed=seed
        ),
        float(np.logaddexp(*masses) - model.log_bound - 0.5 * math.log(2.0 * math.pi)),
        sample,
        initial,
    )


CASES: dict[str, Callable[[], Case]] = {
    "line": conjugate_line,
    "bounded-line": bounded_line,
    "two-modes": lambda: two_modes(2, 5.0),
    "two-modes-far": lambda: two_modes(2, 12.0),
    "two-modes-5d": lambda: two_modes(5, 5.0),
    "two-modes-far-default-start": lambda: two_modes(2, 12.0, None),
}


def a_run(case: Case, draws: str, seed: int) -> tuple[Any, FittingProblem]:
    from ampere.inference import EmceeEngine
    from ampere.results import emit

    problem = case.problem(seed)
    if draws == "emcee":
        engine = EmceeEngine(problem, walkers=WALKERS)
        return engine.run(STEPS, burn_in=BURN_IN, initial=case.initial), problem
    if case.sample is None:
        raise SystemExit("this problem has no exact sampler: use --draws emcee")
    theta = case.sample(np.random.default_rng(seed), (WALKERS, STEPS - BURN_IN))
    return emit(problem, theta, [[problem.evaluate(row) for row in c] for c in theta]), problem


def m2_pair(seeds: int) -> int:
    """ln Z(slope fixed) - ln Z(slope free) on the M2 toy of ``test_compare_m2.py``."""
    from ampere.inference import EmceeEngine
    from ampere.results import bridge_evidence
    from examples.m2_misspecification import study
    from examples.m2_misspecification.generators import generate

    data = generate("none", size=200)
    likelihood = study.build_likelihood("standard")
    for seed in range(seeds):
        found: dict[str, list[tuple[float, float]]] = {"harmonic": [], "bridge": []}
        for fixed in ({"B": 3.0}, {}):
            model = study.model_for("reference", data.wavelength, **fixed)
            datasets = [Dataset(data.container(), likelihood=likelihood, label="spec")]
            problem = FittingProblem(model, datasets, seed=study.SEED + seed)
            run = EmceeEngine(problem, walkers=WALKERS).run(STEPS, burn_in=BURN_IN)
            found["harmonic"].append(learnt_harmonic_mean(*draws_and_density(run, problem)))
            bridge = bridge_evidence(run, problem)
            found["bridge"].append((bridge.log_evidence, bridge.log_evidence_err))
        for name, (narrow, wide) in found.items():
            print(
                f"seed {seed}: {name:8}  ln Z fixed {narrow[0]:.4f} +/- {narrow[1]:.4f}  "
                f"free {wide[0]:.4f} +/- {wide[1]:.4f}  "
                f"ln BF {narrow[0] - wide[0]:.4f} +/- {math.hypot(narrow[1], wide[1]):.4f}",
                flush=True,
            )
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    from ampere.results import bridge_evidence

    parser = argparse.ArgumentParser(prog="python -m examples.harmonic_evidence.measure")
    parser.add_argument("case", choices=[*CASES, "m2"])
    parser.add_argument("--draws", choices=("emcee", "exact"), default="emcee")
    parser.add_argument("--seeds", type=int, default=20)
    args = parser.parse_args(argv)
    if args.case == "m2":
        return m2_pair(args.seeds)
    case = CASES[args.case]()
    print(f"{args.case}, {args.draws} draws: exact ln Z = {case.exact:.4f}", flush=True)
    rows: dict[str, list[tuple[float, float]]] = {"harmonic": [], "bridge": []}
    for seed in range(1, args.seeds + 1):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run, problem = a_run(case, args.draws, seed)
            bridge = bridge_evidence(run, problem)
        learnt = learnt_harmonic_mean(*draws_and_density(run, problem), seed=seed)
        rows["harmonic"].append(learnt)
        rows["bridge"].append((bridge.log_evidence, bridge.log_evidence_err))
        cells = "  ".join(f"{n} {v[-1][0]:.4f} +/- {v[-1][1]:.4f}" for n, v in rows.items())
        print(f"seed {seed}: {cells}", flush=True)
    print("method    mean dev  rms dev  median err  mean pull  rms pull  max |pull|")
    for name, values in rows.items():
        deviation, error = np.array(values).T - np.array([[case.exact], [0.0]])
        pull = deviation / error
        print(
            f"{name:8}  {deviation.mean():+8.4f}  {np.sqrt(np.mean(deviation**2)):7.4f}  "
            f"{np.median(error):10.4f}  {pull.mean():+9.2f}  "
            f"{np.sqrt(np.mean(pull**2)):8.2f}  {np.abs(pull).max():10.2f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
