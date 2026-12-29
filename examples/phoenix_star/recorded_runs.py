"""The NUTS runs recorded in this twin's docstring and in ``examples.star_disc``'s.

A run is a set of independent chains, each its own ``NUTSEngine`` run with its
own sampler seed, written to its own file as it ends. Running the same command
again computes only the chains that are missing, so an interrupted run resumes
and a run can be extended by asking for more ``--chains``. ``settings.json`` keeps
the sampler settings and the problem's hash (``ampere_problem_hash``: data, priors,
model and its tables, noise and solver, and ampere's provenance schema), and a
directory made with other settings, from another problem, or without the hash is
refused; ``--summary`` still reads it. Nothing is written into the repository: the
files go to ``--output``.

Sixteen L-BFGS-B runs from prior draws look for the modes of the unconstrained
density (``modes.json`` lists their end points, best first), and chain ``i`` starts
from the ``i``-th end point within :data:`NEAR` of the best, jittered by the
posterior's width there. End points that are copies of one optimum are not merged,
and most runs end at the best one, so in practice every chain starts at the best
optimum, with a different jitter. That is true of all four recorded runs.
**R-hat therefore does not test separate basins**: it says that chains from one
optimum agree. What speaks for the rest of the posterior is the end points
themselves. In the two real-data runs of :mod:`examples.star_disc` the other optima
lie 72.7 or more below the best in log density, except one 8.4 below at
``lambda_0`` 77 micron, in the run without the limits; each of the eight chains
spends 8 to 13 per cent of its draws below 77. In that twin's synthetic run the
other optimum lies 893 below, and in this twin's run there is no other.

::

    python -m examples.phoenix_star.recorded_runs --output DIR           # pixi run -e jax
    python -m examples.phoenix_star.recorded_runs --output DIR --summary  # the table alone
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

from ampere.core import FittingProblem
from ampere.results import hash_of, problem_fingerprint

from .phoenix_star import QUALIFIED_TRUTH, build_problem

__all__ = ["add_arguments", "load", "main", "run_chains", "summary"]

#: Each chain's sampler seed is this far from the last; the data's never moves.
CHAIN_SEED_STEP = 1000

#: How many starts are optimised, and so the largest number of chains.
STARTS = 16

#: Modes this close to the best, in log density, each start a chain.
NEAR = 10.0


def _starts(problem: FittingProblem, directory: Path) -> np.ndarray:
    """:data:`STARTS` constrained start points, found once and kept in *directory*.

    L-BFGS-B on the realisation's own unconstrained density, from as many prior
    draws. That density carries the change of variables, so its mode is interior
    where the constrained one sits on a bound of the prior.
    """
    import jax
    from scipy.optimize import minimize

    from ampere.core import realise
    from ampere.inference import NUTSEngine

    path = directory / "starts.npy"
    if path.exists():
        return np.load(path)
    density = realise(problem).log_prob_unconstrained
    objective = jax.jit(jax.value_and_grad(lambda u: -density(u)))

    def curvature(u: np.ndarray, step: float = 1e-4) -> np.ndarray:
        # Central differences of the gradient: celerite2's jax primitives have
        # no batching rule, which jax.hessian needs.
        shifts = step * np.eye(u.size)
        rows = [
            (np.asarray(objective(u + h)[1]) - np.asarray(objective(u - h)[1])) / (2.0 * step)
            for h in shifts
        ]
        return 0.5 * (np.stack(rows) + np.stack(rows).T)

    began = time.perf_counter()
    found = []
    for theta in NUTSEngine(problem).initial_positions(STARTS):
        fit = minimize(
            lambda u: tuple(np.asarray(part, dtype=float) for part in objective(u)),
            problem.unconstrain(theta),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 3000, "maxfun": 5000},
        )
        found.append((float(fit.fun), np.asarray(fit.x)))
    found.sort(key=lambda item: item[0])
    # Chain i starts at the i-th best end point near the best. Copies of one
    # optimum are not merged, so the first chains all start at the best optimum
    # and differ by the jitter alone: R-hat does not compare separate basins.
    near = [u for value, u in found if value - found[0][0] < NEAR]
    rng = np.random.default_rng(int(problem.seed or 0))
    positions = []
    for index in range(STARTS):
        mode = near[index % len(near)]
        # The width where the density is concave; no jitter in the directions
        # where it is not.
        values, vectors = np.linalg.eigh(curvature(mode))
        scale = np.where(values > 1e-2, 1.0 / np.sqrt(np.abs(values) + 1e-300), 0.0)
        positions.append(
            problem.constrain(mode + vectors @ (scale * rng.standard_normal(mode.size)))
        )
    record = {
        "seconds": time.perf_counter() - began,
        "log_prob_unconstrained": [-value for value, _ in found],
        "modes": [
            dict(
                zip(problem.parameters.free_labels(), map(float, problem.constrain(u)), strict=True)
            )
            for _, u in found
        ],
        "chains_start_from": len(near),
    }
    (directory / "modes.json").write_text(json.dumps(record, indent=1))
    np.save(path, np.stack(positions))
    return np.stack(positions)


def run_chains(
    build: Callable[[], FittingProblem],
    directory: Path,
    *,
    chains: int,
    warmup: int,
    draws: int,
    target_accept_prob: float = 0.9,
    max_tree_depth: int = 10,
) -> None:
    """Run the chains *directory* does not hold yet, one file each."""
    from ampere.inference import NUTSEngine

    directory.mkdir(parents=True, exist_ok=True)
    problem = build()
    settings = {
        "warmup": warmup,
        "draws": draws,
        "target_accept_prob": target_accept_prob,
        "max_tree_depth": max_tree_depth,
    }
    identity = hash_of(problem_fingerprint(problem))
    recorded = directory / "settings.json"
    if recorded.exists():
        held = json.loads(recorded.read_text())
        held_identity = held.pop("problem_hash", None)
        if held != settings:
            raise SystemExit(f"{directory} holds a run with other settings; use another directory.")
        if held_identity is None:
            raise SystemExit(
                f"{directory} holds a run that does not say which problem it fitted, so its chains "
                f"may not belong with new ones. Use another directory; or, if you know that the "
                f'problem is unchanged, add "problem_hash": "{identity}" to {recorded}.'
            )
        if held_identity != identity:
            raise SystemExit(
                f"{directory} holds a run of another problem: the data, a prior, the model, the "
                f"noise or ampere's provenance schema has changed since (hash {held_identity}, "
                f"now {identity}). Use another directory."
            )
    else:
        recorded.write_text(json.dumps({**settings, "problem_hash": identity}))
    if chains > STARTS:
        raise SystemExit(f"at most {STARTS} chains, got {chains}.")
    starts = _starts(problem, directory)
    for index in range(chains):
        path = directory / f"chain_{index:02d}.npz"
        if path.exists():
            continue
        began = time.perf_counter()
        seeded = FittingProblem(
            problem.model,
            problem.datasets,
            seed=int(problem.seed or 0) + CHAIN_SEED_STEP * (index + 1),
        )
        run = NUTSEngine(seeded).run(
            draws,
            warmup=warmup,
            chains=1,
            dense_mass=True,
            target_accept_prob=target_accept_prob,
            max_tree_depth=max_tree_depth,
            initial=starts[index : index + 1],
        )
        posterior = run["posterior"].dataset
        kept = {name: np.asarray(posterior[name], dtype=float)[0] for name in posterior.data_vars}
        meta = {
            "seconds": time.perf_counter() - began,
            "date": time.strftime("%Y-%m-%d"),
            "divergences": int(run.attrs["ampere_nuts_divergences"]),
            "tree": float(run.attrs["ampere_nuts_mean_tree_size"]),
        }
        partial = path.with_suffix(".partial.npz")
        np.savez(partial, meta=json.dumps(meta), **kept)
        partial.rename(path)
        print(f"{path.name}: {meta}", flush=True)


def load(directory: Path) -> tuple[dict[str, np.ndarray], list[dict[str, Any]]]:
    """``({name: (chain, draw)}, [each chain's record])`` from *directory*."""
    paths = [p for p in sorted(directory.glob("chain_*.npz")) if ".partial" not in p.name]
    if not paths:
        raise SystemExit(f"{directory} holds no finished chain.")
    files = [np.load(path) for path in paths]
    names = [name for name in files[0].files if name != "meta"]
    draws = {name: np.stack([held[name] for held in files]) for name in names}
    return draws, [json.loads(str(held["meta"])) for held in files]


def summary(directory: Path, truth: Mapping[str, float] = QUALIFIED_TRUTH) -> str:
    """Every parameter's mean, 95 % interval, truth, R-hat and ESS, and the run's cost."""
    import arviz as az

    draws, records = load(directory)
    settings = json.loads((directory / "settings.json").read_text())
    rows, rhats, sizes = [], [], []
    for name in sorted(draws):
        values = draws[name]
        rhat, size = float(az.rhat(values)), float(az.ess(values))
        rhats.append(rhat)
        sizes.append(size)
        lower, median, upper = np.percentile(values, [2.5, 50.0, 97.5])
        known = truth.get(name)
        verdict = "" if known is None else ("ok" if lower <= known <= upper else "MISS")
        rows.append(
            f"{name:42s} {values.mean():12.6g} {median:12.6g} [{lower:.6g}, {upper:.6g}]  "
            f"{'' if known is None else format(known, '.5g')} {verdict}  {rhat:.4f}  {size:.0f}"
        )
    chains, kept = next(iter(draws.values())).shape
    gradients = sum(record["tree"] * kept for record in records)
    converged = max(rhats) < 1.05 and min(sizes) > 400
    seconds = sum(record["seconds"] for record in records)
    divergences = sum(record["divergences"] for record in records)
    trees = [round(record["tree"], 1) for record in records]
    header = f"""\
NUTS on jax, {chains} chains x ({settings["warmup"]} warm-up + {kept} kept), dense mass matrix
target_accept_prob {settings["target_accept_prob"]}, max_tree_depth {settings["max_tree_depth"]}
dates {sorted({record["date"] for record in records})}; {seconds:.0f} s summed over the chains
{gradients:.3g} gradients in the kept draws, mean tree sizes {trees}; {divergences} divergences
R-hat {min(rhats):.4f}-{max(rhats):.4f}, minimum bulk ESS {min(sizes):.0f}
{"converged" if converged else "NOT CONVERGED"} (R-hat < 1.05 and ESS > 400)
parameter, mean, median, 95 % interval, truth, R-hat, bulk ESS"""
    return "\n".join([header, *rows])


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """The options both twins' scripts share."""
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--warmup", type=int, default=1000)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--target-accept", type=float, default=0.9)
    parser.add_argument("--max-tree-depth", type=int, default=10)
    parser.add_argument("--summary", action="store_true", help="print what is there; run nothing")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    add_arguments(parser)
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    if not args.summary:
        run_chains(
            lambda: build_problem("jax", solver="quasisep"),
            args.output,
            chains=args.chains,
            warmup=args.warmup,
            draws=args.draws,
            target_accept_prob=args.target_accept,
            max_tree_depth=args.max_tree_depth,
        )
    print(summary(args.output))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
