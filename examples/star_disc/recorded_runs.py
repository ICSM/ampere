"""The NUTS runs recorded in :mod:`examples.star_disc.star_disc`'s docstring.

Three arms, each a resumable set of chains
(:func:`examples.phoenix_star.recorded_runs.run_chains`, whose module says how the
chains start and what is kept) in its own directory under ``--output``:

``synthetic``
    The coverage run, on ``build_problem(synthetic=True)``.
``real-limits``, ``real-no-limits``
    HD 105's own data with the two flagged upper limits declared as censored
    points, and without them.

::

    python -m examples.star_disc.recorded_runs synthetic --output DIR   # pixi run -e jax
    python -m examples.star_disc.recorded_runs real-limits --output DIR
    python -m examples.star_disc.recorded_runs real-no-limits --output DIR
    python -m examples.star_disc.recorded_runs compare --output DIR     # the two real arms
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import numpy as np

from examples.phoenix_star.recorded_runs import add_arguments, load, run_chains, summary

from .star_disc import QUALIFIED_TRUTH, build_problem

__all__ = ["ARMS", "compare", "main"]

ARMS: dict[str, dict[str, Any]] = {
    "synthetic": {"synthetic": True},
    "real-limits": {"limits": True},
    "real-no-limits": {"limits": False},
}


def compare(output: Path) -> str:
    """The two real arms side by side: medians, 95 % intervals, and the limits' model flux."""
    held = {arm: load(output / arm)[0] for arm in ("real-limits", "real-no-limits")}
    lines = ["parameter: median [95 % interval], with the declaration | without it"]

    def cell(values: np.ndarray) -> str:
        lower, median, upper = np.percentile(values, [2.5, 50.0, 97.5])
        return f"{median:.5g} [{lower:.5g}, {upper:.5g}]"

    for name in sorted(held["real-limits"]):
        lines.append(f"{name:42s} " + " | ".join(cell(draws[name]) for draws in held.values()))
    # The model at the two limits' bands, whichever arm the draws came from.
    problem = build_problem(solver="quasisep")
    fluxes = []
    for draws in held.values():
        flat = {name: values.reshape(-1) for name, values in draws.items()}
        size = next(iter(flat.values())).size
        picked = np.linspace(0, size - 1, min(400, size)).astype(int)
        fluxes.append(
            np.array(
                [
                    problem.simulate({name: values[i] for name, values in flat.items()})
                    .predicted["photometry"]
                    .values[-2:]
                    for i in picked
                ]
            )
            * 1e3
        )
    for column, band in enumerate(("SPIRE 500 micron, mJy", "LABOCA 870 micron, mJy")):
        lines.append(f"{band:42s} " + " | ".join(cell(flux[:, column]) for flux in fluxes))
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("arm", choices=[*ARMS, "compare"])
    add_arguments(parser)
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    if args.arm == "compare":
        print(compare(args.output))
        return 0
    directory = args.output / args.arm
    if not args.summary:
        run_chains(
            lambda: build_problem("jax", solver="quasisep", **ARMS[args.arm]),
            directory,
            chains=args.chains,
            warmup=args.warmup,
            draws=args.draws,
            target_accept_prob=args.target_accept,
            max_tree_depth=args.max_tree_depth,
        )
    print(summary(directory, QUALIFIED_TRUTH if args.arm == "synthetic" else {}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
