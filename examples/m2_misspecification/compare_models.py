"""Does the evidence prefer the right likelihood? (W8.6)

The study's question put to :mod:`ampere.results.compare`: the standard and the
flexible likelihood are two models of one spectrum, and the data are made with
a fringe of known strength. With no fringe the standard likelihood generated
the data and should win; with a strong one it did not, and the flexible
likelihood should. This script counts how often that happens, over several noise
realisations at each strength, and prints the table that
``docs/source/compare.rst`` has a place for.

Both evidences are bridge estimates from emcee runs
(:func:`~ampere.results.bridge_evidence`)::

    python -m examples.m2_misspecification.compare_models
    python -m examples.m2_misspecification.compare_models --realisations 2 --strengths 0 0.07

It is a long run, serial, and nothing in the test suite calls it at its default
budget. Each strength's row is printed as soon as it is measured.
"""

from __future__ import annotations

import argparse
import warnings
from collections.abc import Sequence

import numpy as np

from ampere.results import BayesFactor, bridge_evidence, evidence_table

from . import study
from .generators import NOISE_FRACTION, SEED, Scenario, generate

#: Fractional fringe amplitudes. The per-point noise is 1 %, and the study's
#: "mild" and "strong" scenarios are 0.025 and 0.07.
STRENGTHS: tuple[float, ...] = (0.0, 0.005, 0.01, 0.025, 0.07)

#: The study's fringe period, micron.
PERIOD = 0.0028


def compare_once(strength: float, seed: int, budget: study.EmceeBudget) -> BayesFactor:
    """``ln(Z_flexible / Z_standard)`` for one realisation."""
    scenario = Scenario(
        f"fringe_{strength:g}",
        f"fringe of {strength:g}",
        amplitude=strength,
        period=PERIOD if strength else None,
    )
    data = generate(scenario, size=200, seed=seed)
    evidences = {}
    for kind in study.LIKELIHOODS:
        problem = study.build_problem(data, likelihood=kind)
        evidences[kind] = bridge_evidence(study.run(problem, budget), problem)
    return evidence_table(evidences).bayes_factor("flexible", "standard")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m examples.m2_misspecification.compare_models")
    parser.add_argument("--realisations", type=int, default=20)
    parser.add_argument("--strengths", type=float, nargs="+", default=list(STRENGTHS))
    parser.add_argument("--walkers", type=int, default=study.TEST_EMCEE.walkers)
    parser.add_argument("--steps", type=int, default=study.TEST_EMCEE.steps)
    parser.add_argument("--burn-in", type=int, default=study.TEST_EMCEE.burn_in)
    args = parser.parse_args(argv)
    budget = study.EmceeBudget(walkers=args.walkers, steps=args.steps, burn_in=args.burn_in)

    widths = (10, 13, 18, 12, 12)
    rule = "  ".join("=" * width for width in widths)
    header = ("fringe", "fringe/noise", "flexible preferred", "median ln BF", "median error")
    row = "  ".join(f"{{:<{width}}}" for width in widths)
    print(rule, row.format(*header).rstrip(), rule, sep="\n", flush=True)
    for strength in args.strengths:
        with warnings.catch_warnings():
            # A short chain's convergence notice, once per fit: the bridge's own
            # error already carries it, and is in the table.
            warnings.simplefilter("ignore")
            factors = [
                compare_once(strength, SEED + index, budget) for index in range(args.realisations)
            ]
        values = np.array([factor.log_bayes_factor for factor in factors])
        cells = (
            f"{strength:g}",
            f"{strength / NOISE_FRACTION:g}",
            f"{np.sum(values > 0)} of {len(values)}",
            f"{np.median(values):+.2f}",
            f"{np.median([factor.log_bayes_factor_err for factor in factors]):.2f}",
        )
        print(row.format(*cells).rstrip(), flush=True)
    print(rule)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
