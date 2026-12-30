"""Fit the two VLTI binaries: ``python -m examples.vlti_binary``.

    python -m examples.vlti_binary                            # emcee, both stars
    python -m examples.vlti_binary --arms independent --backend jax    # NUTS
    python -m examples.vlti_binary --engine dynesty --arms independent # whole prior
    python -m examples.vlti_binary --published                 # no fit, seconds

Restricts every BLAS thread pool to one thread before numpy is imported, as
``examples/interferometry`` does, for its reason.
"""

from __future__ import annotations

import os

for _threads in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_threads, "1")

import argparse  # noqa: E402
import dataclasses  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
from collections.abc import Sequence  # noqa: E402

from . import study  # noqa: E402
from .data import STARS, TOLERANCE  # noqa: E402


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m examples.vlti_binary")
    parser.add_argument("--stars", nargs="+", default=list(STARS), choices=list(STARS))
    parser.add_argument("--backend", default="reference", choices=list(study.BACKENDS))
    parser.add_argument(
        "--arms", nargs="+", default=["independent", "flexible"], choices=list(study.ARMS)
    )
    parser.add_argument(
        "--engine",
        default=None,
        choices=list(study.BUDGETS),
        help="emcee on the reference backend and NUTS on the others unless said",
    )
    parser.add_argument("--draws", type=int, default=None, help="kept draws (live points)")
    parser.add_argument("--warmup", type=int, default=None, help="discarded draws")
    parser.add_argument("--chains", type=int, default=None, help="walkers or chains")
    parser.add_argument("--json", default=None, help="append each arm to this file, one per line")
    parser.add_argument(
        "--published",
        action="store_true",
        help="score the published parameters and what the shared width costs, and stop",
    )
    return parser


def _published(names: Sequence[str]) -> None:
    """Chi-square per sample at the published parameters, and the cost of one width."""
    for name in names:
        star = STARS[name]
        point = (star.east, star.north, star.flux_ratio)
        cases = {
            "published, one width": study.chi_square(star, *point),
            "published, two widths": study.chi_square(star, *point, unequal=True),
            "mirrored companion": study.chi_square(star, -star.east, -star.north, star.flux_ratio),
            "inverted flux ratio": study.chi_square(
                star, star.east, star.north, 1.0 / star.flux_ratio
            ),
        }
        print(f"# {name}: chi-square per sample")
        for label, values in cases.items():
            print(f"{label:24s} V2 {values['vis2']:9.3f}   closure phase {values['t3']:9.3f}")
        for label, (east, north, ratio) in study.width_cost(star).items():
            print(f"best fit, {label:14s} east {east:.4f} north {north:.4f} ratio {ratio:.4f}")


def _row(result: study.Comparison) -> str:
    def interval(values: tuple[float, float, float]) -> str:
        low, middle, high = values
        return f"{middle:.4f} +{high - middle:.4f} -{middle - low:.4f}"

    verdict = "pass" if result.passes else "FAIL"
    return (
        f"{result.star} | {result.backend} | {result.arm} | {result.budget.engine} | "
        f"{result.budget} | {result.seconds:.0f} s | R-hat {result.rhat:.4f} | "
        f"ESS {result.ess:.0f} | east {interval(result.east)} | north {interval(result.north)} | "
        f"{result.distance:.4f} mas from the paper ({verdict} at {TOLERANCE}) | "
        f"ratio {interval(result.flux_ratio)} ({result.flux_sigma:+.2f} sigma) | "
        f"right side {result.right_side:.4f} | divergences {result.divergences}"
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Run the arms asked for; 1 if any offset is out of tolerance."""
    arguments = _parser().parse_args(argv)
    if arguments.published:
        _published(arguments.stars)
        return 0
    engine = arguments.engine or ("emcee" if arguments.backend == "reference" else "nuts")
    budget = study.BUDGETS[engine]
    changes = {
        name: value
        for name in ("draws", "warmup", "chains")
        if (value := getattr(arguments, name)) is not None
    }
    budget = dataclasses.replace(budget, **changes)
    passed = True
    for name in arguments.stars:
        best = None if engine == "dynesty" else study.find_companion(STARS[name])
        for arm in arguments.arms:
            result = study.run_arm(name, arguments.backend, arm, budget, best)
            passed = passed and result.passes
            print(_row(result), flush=True)
            if arguments.json:
                with open(arguments.json, "a", encoding="utf-8") as handle:
                    handle.write(json.dumps(dataclasses.asdict(result)) + "\n")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
