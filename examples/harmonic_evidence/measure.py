"""How good is the recipe? The learnt harmonic mean and the bridge against known answers.

Each problem here has an evidence known in closed form or by quadrature. Every
estimator reads the same draws. The results are written a seed at a time, and
``table`` reads them back::

    python -m examples.harmonic_evidence.measure run far-exact --seeds 1 40 --out FILE
    python -m examples.harmonic_evidence.measure table FILE [FILE ...]

"exact" rows take independent draws from the closed-form posterior, which isolates
the estimator from the sampler; the "emcee" rows are what a user has. Two minutes a
seed. ``docs/source/compare.rst`` quotes the table. Nothing in the test suites
calls this: ``harmonic`` is not installed there.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import logging
import math
import time
import warnings
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum

from .problem import GRID, SIGMA, build_problem
from .recipe import draws_and_density, learnt_harmonic_mean, share_outside, warn_if_outside

PRIOR = {"slope": (1.5, 1.0), "offset": (0.0, 1.0)}


@dataclasses.dataclass(frozen=True)
class Budget:
    """An ensemble run: walkers, steps in all, steps discarded, thinning."""

    walkers: int
    steps: int
    burn_in: int
    thin: int = 1


#: The recipe's own.
SHORT = Budget(32, 1500, 500)


@dataclasses.dataclass(frozen=True)
class Case:
    """A problem and its exact ln Z, with its posterior in closed form where there is one."""

    problem: Callable[[int], FittingProblem]
    exact: float
    #: Independent draws of the posterior, given a generator and a shape.
    sample: Callable[[np.random.Generator, tuple[int, int]], np.ndarray] | None = None
    #: ln(prior times likelihood) of many points at once, constants included.
    log_density: Callable[[np.ndarray], np.ndarray] | None = None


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


def two_modes(size: int, separation: float) -> Case:
    model = TwoModes(size, separation)
    datum = Spectrum([1.0] * u.um, [0.0] * u.Jy, uncertainty=[1.0] * u.Jy)
    prior, own = PRIOR_WIDTH**2, WIDTHS**2
    masses = (
        np.log(WEIGHTS)
        - 0.5 * size * np.log(2.0 * math.pi * (own + prior))
        - 0.5 * np.sum(model.centres**2, axis=1) / (own + prior)
    )
    constant = -model.log_bound - 0.5 * math.log(2.0 * math.pi)
    exact = float(np.logaddexp(*masses) + constant)
    share = np.exp(masses - np.logaddexp(*masses))
    variance = 1.0 / (1.0 / own + 1.0 / prior)
    means = model.centres * (variance / own)[:, None]

    def sample(rng: np.random.Generator, shape: tuple[int, int]) -> np.ndarray:
        which = rng.choice(2, p=share, size=shape)
        noise = rng.standard_normal((*shape, size))
        return means[which] + np.sqrt(variance)[which][..., None] * noise

    def log_density(theta: np.ndarray) -> np.ndarray:
        distance = np.sum((theta[..., None, :] - means) ** 2, axis=-1)
        terms = np.log(share) - 0.5 * size * np.log(2.0 * math.pi * variance)
        return exact + np.logaddexp(*np.moveaxis(terms - 0.5 * distance / variance, -1, 0))

    return Case(
        lambda seed: FittingProblem(
            TwoModes(size, separation), [Dataset(datum, label="datum")], seed=seed
        ),
        exact,
        sample,
        log_density,
    )


Draws = Callable[[Case, int], tuple[Any, FittingProblem, "float | None", "float | None"]]


def autocorrelation(chain: np.ndarray) -> float:
    """The longest integrated autocorrelation time over the parameters of (step, walker, dim)."""
    import emcee

    return float(np.max(emcee.autocorr.integrated_time(chain, tol=0)))


def emitted(problem: FittingProblem, theta: np.ndarray) -> Any:
    from ampere.results import emit

    return emit(problem, theta, [[problem.evaluate(row) for row in chain] for chain in theta])


def independent(case: Case, seed: int) -> tuple[Any, FittingProblem, float | None, float | None]:
    """32 chains of 1000 independent draws."""
    assert case.sample is not None
    problem = case.problem(seed)
    return (
        emitted(problem, case.sample(np.random.default_rng(seed), (32, 1000))),
        problem,
        None,
        None,
    )


def engine(budget: Budget = SHORT) -> Draws:
    """ampere's emcee engine, from its default start (the optimiser's mode)."""

    def draw(case: Case, seed: int) -> tuple[Any, FittingProblem, float, float]:
        from ampere.inference import EmceeEngine

        problem = case.problem(seed)
        sampler = EmceeEngine(problem, walkers=budget.walkers)
        run = sampler.run(budget.steps, burn_in=budget.burn_in)
        time_ = autocorrelation(sampler.sampler.get_chain(discard=budget.burn_in))
        return run, problem, time_, (budget.steps - budget.burn_in) / time_

    return draw


def ensemble(budget: Budget) -> Draws:
    """emcee on the closed-form density, many points at a time, starting from the prior.

    The same sampler as the engine's, and quick enough for long chains. Each draw
    kept is then scored by the problem, as an engine's is.
    """

    def draw(case: Case, seed: int) -> tuple[Any, FittingProblem, float, float]:
        import emcee

        assert case.log_density is not None
        problem = case.problem(seed)
        start = np.random.default_rng(seed).normal(
            0.0, PRIOR_WIDTH, (budget.walkers, problem.free_size)
        )
        if not np.allclose(case.log_density(start), [problem.log_prob(row) for row in start]):
            raise RuntimeError("the closed-form density is not the problem's")
        sampler = emcee.EnsembleSampler(*start.shape, case.log_density, vectorize=True)
        sampler.random_state = np.random.RandomState(seed).get_state()
        sampler.run_mcmc(start, budget.steps)
        time_ = autocorrelation(sampler.get_chain(discard=budget.burn_in))
        kept = np.swapaxes(sampler.get_chain(discard=budget.burn_in, thin=budget.thin), 0, 1)
        return emitted(problem, kept), problem, time_, (budget.steps - budget.burn_in) / time_

    return draw


@dataclasses.dataclass(frozen=True)
class Row:
    label: str
    case: Callable[[], Case]
    draws: Draws


ROWS: dict[str, Row] = {
    "line-exact": Row("line, normal priors; independent", conjugate_line, independent),
    "line-emcee": Row("line, normal priors; emcee", conjugate_line, engine()),
    "bounded-emcee": Row("line, bounded slope; emcee", bounded_line, engine()),
    "near-exact": Row("two modes, 5 apart; independent", lambda: two_modes(2, 5.0), independent),
    "near-emcee": Row(
        "two modes, 5 apart; emcee, long chains",
        lambda: two_modes(2, 5.0),
        ensemble(Budget(100, 14000, 2000, 24)),
    ),
    "near-emcee-short": Row(
        "two modes, 5 apart; emcee, chains too short",
        lambda: two_modes(2, 5.0),
        ensemble(SHORT),
    ),
    "5d-exact": Row("two modes, 5 apart, 5-D; independent", lambda: two_modes(5, 5.0), independent),
    "5d-emcee": Row(
        "two modes, 5 apart, 5-D; emcee, long chains",
        lambda: two_modes(5, 5.0),
        ensemble(Budget(100, 45000, 5000, 80)),
    ),
    "far-exact": Row("two modes, 12 apart; independent", lambda: two_modes(2, 12.0), independent),
    "far-emcee": Row(
        "two modes, 12 apart; emcee, did not mix", lambda: two_modes(2, 12.0), ensemble(SHORT)
    ),
    "far-emcee-default": Row(
        "two modes, 12 apart; emcee, saw one mode", lambda: two_modes(2, 12.0), engine()
    ),
}


def gaussian_mixture(y: np.ndarray, log_density: np.ndarray, seed: int) -> tuple[float, float]:
    """The recipe with ``harmonic``'s modified Gaussian mixture in place of the flow.

    One to four components, chosen by ``harmonic``'s own cross-validation on the
    training half.
    """
    import harmonic as hm

    level = log_density.max()
    chains = hm.Chains(y.shape[-1])
    chains.add_chains_3d(y, log_density - level)
    training, inference = hm.utils.split_data(chains, training_proportion=0.5)
    mixture = hm.model_legacy.ModifiedGaussianMixtureModel
    domains, choices = [np.array([0.1, 5.0])], [[k, 1e-8, 0.1, 10, 10] for k in (1, 2, 3, 4)]
    scores = hm.utils.cross_validation(
        training, domains, choices, nfold=2, modelClass=mixture, seed=seed
    )
    model = mixture(training.ndim, domains, hyper_parameters=choices[int(np.nanargmin(scores))])
    model.fit(training.samples, training.ln_posterior)
    estimate = hm.Evidence(inference.nchains, model)
    estimate.add_chains(inference)
    log_z, log_deviation = estimate.compute_ln_evidence()
    error = math.exp(log_deviation - log_z)

    rng = np.random.default_rng(seed)
    weights = np.exp(model.beta_weights - np.logaddexp.reduce(model.beta_weights))
    which = rng.choice(len(weights), p=weights, size=10_000)
    width = np.sqrt(model.alphas[:, None] / model.inv_covariance)
    learnt = model.centres[which] + width[which] * rng.standard_normal((10_000, y.shape[-1]))
    warn_if_outside(share_outside(learnt, y[training.nchains :]), error)
    return float(log_z) + level, error


def recorded(kinds: dict[str, str], call: Callable[[], Any]) -> tuple[Any, float, dict[str, int]]:
    """The result of *call*, its seconds, and how many warnings of each kind it gave."""
    began = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = call()
    seconds = time.perf_counter() - began
    messages = [str(warning.message) for warning in caught]
    return result, seconds, {k: sum(text in m for m in messages) for k, text in kinds.items()}


def one_seed(row: Row, case: Case, seed: int) -> dict[str, Any]:
    """Every estimator on one set of draws."""
    from ampere.results import bridge_evidence

    with warnings.catch_warnings():
        # The run's own notice says what the recipe's check, counted below, says again.
        warnings.simplefilter("ignore")
        run, problem, time_, kept = row.draws(case, seed)
    (y, q), read, mixing = recorded(
        {"mixing": "Not converged"}, lambda: draws_and_density(run, problem)
    )
    arms: dict[str, dict[str, Any]] = {}
    learnt: dict[str, Callable[[], tuple[float, float]]] = {
        "spline, 15 epochs": lambda: learnt_harmonic_mean(y, q, epochs=15, seed=seed),
        "spline, 50 epochs": lambda: learnt_harmonic_mean(y, q, epochs=50, seed=seed),
        "Gaussian mixture": lambda: gaussian_mixture(y, q, seed),
    }
    for name, call in learnt.items():
        (value, error), seconds, outside = recorded({"outside": "of the learnt density"}, call)
        arms[name] = {
            "value": float(value),
            "error": float(error),
            "seconds": read + seconds,
            "evaluations": 0,
            "warnings": {**mixing, **outside},
        }
    kinds = {"mixing": "independent", "error": "too large for its own", "edge": "no posterior"}
    for draws in (5_000, 50_000):

        def bridge(draws: int = draws) -> Any:
            return bridge_evidence(run, problem, proposal_draws=draws)

        found, seconds, given = recorded(kinds, bridge)
        arms[f"bridge, {draws} points"] = {
            "value": found.log_evidence,
            "error": found.log_evidence_err,
            "seconds": seconds,
            "evaluations": found.n_proposal,
            "warnings": given,
        }
    return {"seed": seed, "autocorrelation": time_, "kept": kept, "exact": case.exact, "arms": arms}


COLUMNS = (
    "problem and draws",
    "method",
    "mean dev",
    "rms dev",
    "error",
    "mean pull",
    "rms pull",
    "max pull",
    "warned: mixing",
    "warned: outside",
    "extra evaluations",
    "seconds",
)


def table(paths: Sequence[Path]) -> str:
    """The results in *paths* as a reStructuredText list-table."""
    rows: list[tuple[str, ...]] = [COLUMNS]
    for path in paths:
        lines = [json.loads(line) for line in path.read_text().splitlines()]
        label = f"{ROWS[lines[0]['row']].label}; {len(lines)} seeds"
        if lines[0]["autocorrelation"] is not None:
            label += (
                f"; autocorrelation time {np.median([e['autocorrelation'] for e in lines]):.0f} "
                f"steps, {np.median([e['kept'] for e in lines]):.0f} of them kept"
            )
        for name in lines[0]["arms"]:
            arms = [line["arms"][name] for line in lines]
            deviation = np.array(
                [a["value"] - e["exact"] for a, e in zip(arms, lines, strict=True)]
            )
            error = np.array([a["error"] for a in arms])
            pull = deviation / error
            rms = float(np.sqrt(np.mean(pull**2)))
            counted = {key: sum(a["warnings"][key] for a in arms) for key in arms[0]["warnings"]}
            outside = counted.get("outside", counted.get("edge"))
            rows.append(
                (
                    label,
                    name,
                    f"{deviation.mean():+.4f}",
                    f"{np.sqrt(np.mean(deviation**2)):.4f}",
                    f"{np.median(error):.4f}",
                    f"{pull.mean():+.2f}",
                    f"{rms:.2f} ± {rms / math.sqrt(2 * len(pull)):.2f}",
                    f"{np.abs(pull).max():.1f}",
                    str(counted["mixing"]),
                    str(outside),
                    str(round(np.median([a["evaluations"] for a in arms]))),
                    f"{np.median([a['seconds'] for a in arms]):.0f}",
                )
            )
            label = ""
    text = [".. list-table::", "   :header-rows: 1", ""]
    for cells in rows:
        text += [f"   {'* -' if i == 0 else '  -'} {cell}".rstrip() for i, cell in enumerate(cells)]
    return "\n".join(text)


def m2_pair(seeds: Sequence[int]) -> None:
    """ln Z(slope fixed) - ln Z(slope free) on the M2 toy of ``test_compare_m2.py``."""
    from ampere.inference import EmceeEngine
    from ampere.results import bridge_evidence
    from examples.m2_misspecification import study
    from examples.m2_misspecification.generators import generate

    data = generate("none", size=200)
    likelihood = study.build_likelihood("standard")
    for seed in seeds:
        found: dict[str, list[tuple[float, float]]] = {"harmonic": [], "bridge": []}
        for fixed in ({"B": 3.0}, {}):
            model = study.model_for("reference", data.wavelength, **fixed)
            datasets = [Dataset(data.container(), likelihood=likelihood, label="spec")]
            problem = FittingProblem(model, datasets, seed=study.SEED + seed)
            sampler = EmceeEngine(problem, walkers=SHORT.walkers)
            run = sampler.run(SHORT.steps, burn_in=SHORT.burn_in)
            time_ = autocorrelation(sampler.sampler.get_chain(discard=SHORT.burn_in))
            print(f"seed {seed}: autocorrelation time {time_:.0f} steps", flush=True)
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


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m examples.harmonic_evidence.measure")
    commands = parser.add_subparsers(dest="command", required=True)
    runs = commands.add_parser("run", help="measure one row")
    runs.add_argument("row", choices=[*ROWS, "m2"])
    runs.add_argument("--seeds", type=int, nargs=2, default=(1, 20), metavar=("FIRST", "LAST"))
    runs.add_argument("--out", type=Path, help="append the results here, one line a seed")
    commands.add_parser("table", help="print the table").add_argument("files", type=Path, nargs="+")
    args = parser.parse_args(argv)
    if args.command == "table":
        print(table(args.files))
        return 0
    seeds = range(args.seeds[0], args.seeds[1] + 1)
    if args.row == "m2":
        m2_pair(seeds)
        return 0
    logging.getLogger("harmonic").setLevel(logging.ERROR)
    row = ROWS[args.row]
    case = row.case()
    for seed in seeds:
        line = json.dumps({"row": args.row, **one_seed(row, case, seed)})
        print(line, flush=True)
        if args.out is not None:
            with args.out.open("a") as stream:
                stream.write(line + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
