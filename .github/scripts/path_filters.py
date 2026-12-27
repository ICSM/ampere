#!/usr/bin/env python3
"""W4.10: the single source of truth for CI's path-gating rules.

``.github/workflows/ci.yml``'s ``changes`` job calls this script to decide
which of the path-gated jobs actually do their work on a given pull
request; this file — not a duplicated set of glob patterns pasted into the
workflow's ``if:`` conditions — is the one place the rule table lives, so a
change to the rules is a one-file diff and a local run reproduces exactly
what CI decided. The path-filter table below is also reproduced in
``ci.yml``'s header comment and in ``docs/development.md``'s CI section
(three copies of the same table would drift; this script is the one that
is actually executed, the other two are read by humans).

Usage
-----
In CI (``ci.yml``'s ``changes`` job)::

    python .github/scripts/path_filters.py \\
        --event-name "$EVENT_NAME" --ref "$REF" \\
        --base "$BASE_SHA" --head "$HEAD_SHA" \\
        --github-output "$GITHUB_OUTPUT"

Locally, against a synthetic diff (this is the acceptance evidence for
W4.10 — "the report shows the job list for three synthetic diffs")::

    printf 'docs/source/index.rst\\nREADME.md\\n' | \\
        python .github/scripts/path_filters.py --stdin

    python .github/scripts/path_filters.py --paths ampere/backends/torch/problem.py

Both forms print the same two things: which bucket each changed path fell
into, and which named CI jobs/checks would run as a result. Nothing here
calls the GitHub API or needs network access — it is pure path
classification, which is what makes it usable outside CI.

The path-filter table
----------------------
Buckets, in priority order (a path is classified by the first rule that
matches it):

  BLACKJAX -- ``ampere/inference/_blackjax.py``,
              ``tests/inference/test_blackjax.py`` (W5.14). Checked BEFORE
              CORE, for the reason the NESTED entry below gives, and gated
              to the **jax** leg rather than a leg of its own: blackjax is
              a jax library (memo §2.2: there is no torch counterpart to
              borrow) and it installs into the existing ``jax``
              environment, so there is no new environment to run and
              nothing for a fourth leg to do. Runs dev -- whose
              ``test-all`` still imports the namespace and parses its
              import graph -- and the jax leg.
  NESTED   -- ``ampere/inference/_nested.py``,
              ``tests/inference/test_nested.py`` (W5.14). Checked BEFORE
              CORE, which would otherwise claim them: these two files are
              the whole of the nautilus/ultranest drivers, they are reached
              only through ``ampere/inference/__init__.py`` (itself CORE, so
              a change there still runs everything), and nothing under
              ``ampere/backends`` can be affected by them. Runs dev -- whose
              ``test-all`` still imports the namespace and parses its import
              graph -- and the nested leg.
  CORE     -- ``pyproject.toml``, ``pixi.lock``, ``ampere/__init__.py``,
              ``ampere/_legacy_aliases.py`` (W6.0: the top-level package and
              the finder that aliases the old legacy names touch the whole
              import surface, v2 and legacy alike -- the same reasoning as
              the shared/backend-neutral code below, so they are named here
              explicitly rather than left to fall through to OTHER, which
              runs the same jobs anyway), ``.github/**``, ``ampere/core/**``,
              ``ampere/results/**``, ``ampere/inference/**``, and the
              shared/backend-neutral test suites (``tests/core``,
              ``tests/results``, ``tests/inference``, ``tests/conformance``,
              ``tests/m2``, ``tests/interferometry``, ``tests/astrometry``
              (both W5.26), ``tests/benchmarks``, ``tests/scaling``,
              ``tests/gpu``, ``tests/characterisation``). Runs EVERYTHING:
              dev, torch, jax, sbi, nested and the docs build.
              (A registry-leak regression in shared code is exactly what
              ``test-all``'s single-process suites exist to catch across
              every backend -- see ``pyproject.toml``'s ``test-all`` task
              comment -- so a shared-code change cannot skip any leg.)
  TORCH    -- ``ampere/backends/torch/**``, ``tests/backends/*torch*``.
              Runs the torch leg, and the sbi leg (sbi's environment
              installs torch and typechecks ``ampere/backends/torch`` too
              -- see ``backend-typecheck``'s job comment in ci.yml).
  JAX      -- ``ampere/backends/jax/**``, ``tests/backends/*jax*``.
              Runs the jax leg only.
  DEV_ONLY -- ``ampere/backends/reference/**`` and anything else under
              ``tests/backends/`` not caught above (the reference backend's
              own tests, ``tests/backends/__init__.py``). The reference
              backend is exercised inside the *dev* environment's
              ``test-all`` (tests/conformance's reference fixture,
              tests/backends/test_reference*.py); it shares no code path
              with the torch/jax legs' own fixtures, so it need not run
              them. Runs dev only.
  EX_SBI   -- ``examples/sbi/**``. These need the ``sbi`` extra (several
              are skip-marked without it) and are exercised by
              ``tests/examples`` inside ``test-all`` on every environment,
              but only actually run on the sbi leg. Runs dev and sbi.
  EX_IFM   -- ``examples/interferometry/**`` -- W4.4's study, not landed at
              W4.10. MARKED SLOT: until W4.4 defines which model file
              belongs to which backend, this bucket conservatively runs
              dev plus every backend leg (torch, jax, sbi); W4.4 should
              narrow it to the backend(s) each example file actually
              exercises rather than widen it further.
  EXAMPLES -- ``examples/**`` (anything not caught above),
              ``tests/examples/**``. Runs dev only.
  PROSE    -- the repository's own prose, which no test, build or job
              reads: an exact list of root files (``AGENTS.md``,
              ``CLAUDE.md``, ``CODE_OF_CONDUCT.md``, ``CONTRIBUTING.md``,
              ``DEVELOPMENT_PLAN.md``, ``SECURITY.md``, ``WORK_ITEMS.md``),
              ``docs/{development,handoff-archive,orchestration}.md``, and
              ``docs/design/**/*.md`` **except** ``docs/design/contracts/**``.
              Runs nothing beyond the always-on lint and actionlint jobs.
              This is an allow-list: a new prose file runs the heavier
              DOCS row until somebody adds it here.
              ``tests/core/test_path_filters.py`` fails if a test names one
              of these files.
  SITE     -- ``docs/source/**``, the published pages. Runs the docs build
              and the doctest legs: ``tests/core/test_spec_doctests.py``
              executes every ``.. code-block:: pycon`` of
              ``docs/source/*.rst``, some of them only where torch (or jax)
              is installed, so the ``core`` group runs in dev, torch and jax.
  DOCS     -- the rest of ``docs/**`` and any other ``*.md``: the contract
              pages (every example in them is a test), ``README.md`` (the
              distribution's metadata), the harvested scripts. Runs dev,
              the doctest legs and the docs build.
  OTHER    -- anything not matched above (root files with no extension,
              etc.) -- an unrecognised path is exactly the case this table
              cannot afford to get wrong, so it is treated like CORE and
              runs everything. Since W6.0 the legacy code (``ampere/legacy/**``)
              falls through to here too, by the same fallthrough rather than
              a named rule -- it is exercised by ``tests/characterisation``,
              itself a CORE path, so a change under it already runs
              everything regardless.

``run_dev``    = CORE | DEV_ONLY | EXAMPLES | EX_SBI | EX_IFM | DOCS | NESTED
                 | BLACKJAX | OTHER
``run_torch``  = CORE | TORCH | EX_IFM | OTHER
``run_jax``    = CORE | JAX | EX_IFM | BLACKJAX | OTHER
``run_sbi``    = CORE | TORCH | EX_SBI | EX_IFM | OTHER
``run_nested`` = CORE | NESTED | OTHER
``run_docs``   = CORE | SITE | DOCS | OTHER
``run_doctests`` = CORE | SITE | DOCS | OTHER (the ``core`` group alone, in
                 dev, torch and jax, where the leg's own flag is not set)

Pushes
------
A push to ``master`` is narrowed in one case only: **every** path it changes
is PROSE or SITE. Anything else in the push -- one line of code, a merge that
brings code in, an unrecognised path -- runs everything, as every push did
before. The diff is ``github.event.before..github.sha``, i.e. all the commits
of the push and not just its last. That is sound only because each push to
``master`` keeps its own run: ``ci.yml``'s concurrency group includes the
commit for a push, so a prose-only push cannot cancel the run of the code
pushed before it and then report green without having tested it.

Tag pushes, workflow_dispatch, schedule and any failure to compute a diff
(missing base/head, a base that is not an ancestor of the head -- a forced
push -- a git error, or a genuinely empty diff) fall back to "everything", by
design.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import PurePosixPath

# --- job/check names, exactly as they appear in ci.yml's `name:` fields ---
ALWAYS_JOBS = [
    "lint + format-check",
    "actionlint",
]
# W5.26: `suites`/`backend-suites` each gained a `group` matrix dimension
# (`core`, `backends`, `studies` -- pyproject.toml's `test-group-*` tasks),
# so the one "new-namespace suites (<environment>)" check per environment
# below is now three, one per group.
_SUITE_GROUPS = ("core", "backends", "studies")


def _suite_jobs(environment: str) -> list[str]:
    return [f"new-namespace suites ({environment}, {group})" for group in _SUITE_GROUPS]


DEV_JOBS = [
    "typecheck (pyrefly, new namespaces)",
    # W5.18: py3.11 was dropped from the `test:` job's matrix on 2026-09-22
    # (ci.yml ~258-264: arviz 1.x needs 3.12; the freed leg became 3.14) --
    # this list still named the retired job and never gained the new one,
    # so a py3.11-only PR reported "run everything" here while `test:`
    # itself had nothing to run under that name.
    "test (py312)",
    "test (py313)",
    "test (py314)",
    *_suite_jobs("dev"),
    "minimal install (no extras)",
]
# CI speed (2026-12-27): torch's `backends` group is two cells. The half that
# keeps the old name runs pyproject.toml's `test-group-backends-rest`; the new
# cell runs `test-group-backends-nuts`.
TORCH_JOBS = [
    "typecheck (pyrefly, torch)",
    *_suite_jobs("torch"),
    "new-namespace suites (torch, backends-nuts)",
]
JAX_JOBS = ["typecheck (pyrefly, jax)", *_suite_jobs("jax")]
SBI_JOBS = ["typecheck (pyrefly, sbi)", *_suite_jobs("sbi")]
# W5.14: the nautilus/ultranest environment. A small, numpy-only
# environment (no torch, no jax), which is what makes a leg of its own
# affordable rather than folding two nested samplers into `dev`.
NESTED_JOBS = ["typecheck (pyrefly, nested)", *_suite_jobs("nested")]
DOCS_JOBS = ["docs build"]
# The documentation's own tests live in the `core` group (see the SITE entry
# of the module docstring); `needs-torch`/`needs-jax` blocks run only where
# the library is, hence three environments and not one.
DOCTEST_JOBS = [f"new-namespace suites ({env}, core)" for env in ("dev", "torch", "jax")]
# Note: `characterisation suite (with sbi extra)` (sbi-characterisation) is
# not listed here -- it is never path-gated (see ci.yml's job comment); it
# keeps its own schedule/workflow_dispatch-only `if:`, independent of this
# script.

CORE = "CORE"
NESTED = "NESTED"
BLACKJAX = "BLACKJAX"
TORCH = "TORCH"
JAX = "JAX"
DEV_ONLY = "DEV_ONLY"
EX_SBI = "EX_SBI"
EX_IFM = "EX_IFM"
EXAMPLES = "EXAMPLES"
PROSE = "PROSE"
SITE = "SITE"
DOCS = "DOCS"
OTHER = "OTHER"

#: The buckets a push to master may be narrowed for (module docstring, "Pushes").
DOCUMENTATION_ONLY = frozenset({PROSE, SITE})

# Allow-list, exact names on purpose: no `*.md` glob, so a file added at the
# root or directly under docs/ is not skippable until it is listed.
_PROSE_EXACT = {
    "AGENTS.md",
    "CLAUDE.md",
    "CODE_OF_CONDUCT.md",
    "CONTRIBUTING.md",
    "DEVELOPMENT_PLAN.md",
    "SECURITY.md",
    "WORK_ITEMS.md",
    "docs/development.md",
    "docs/handoff-archive.md",
    "docs/orchestration.md",
}
_CORE_EXACT = {
    "pyproject.toml",
    "pixi.lock",
    # W6.0: the top-level package and the legacy-alias finder touch the
    # whole import surface, v2 and legacy alike -- see the module
    # docstring's CORE entry.
    "ampere/__init__.py",
    "ampere/_legacy_aliases.py",
}
_NESTED_EXACT = {"ampere/inference/_nested.py", "tests/inference/test_nested.py"}
_BLACKJAX_EXACT = {"ampere/inference/_blackjax.py", "tests/inference/test_blackjax.py"}
_CORE_PREFIXES = (
    ".github/",
    "ampere/core/",
    "ampere/results/",
    "ampere/inference/",
    "tests/core/",
    "tests/results/",
    "tests/inference/",
    "tests/conformance/",
    "tests/m2/",
    # W5.26: joined `test-all` (and the `test-group-studies` cell of the new
    # CI matrix); both are backend-neutral shared suites in the same sense
    # as `tests/m2` above (their per-backend rows skip themselves via
    # `pytest.importorskip`/`needs_torch`/`needs_jax`, exactly like the rest
    # of this bucket), so they run in every environment's gate.
    "tests/interferometry/",
    "tests/astrometry/",
    "tests/benchmarks/",
    "tests/scaling/",
    "tests/gpu/",
    "tests/characterisation/",
)


def classify(path: str) -> str:
    """Classify one changed path into a bucket. See the module docstring's table."""
    p = PurePosixPath(path)
    posix = p.as_posix()

    # Before CORE, deliberately: see the module docstring's NESTED entry.
    if posix in _NESTED_EXACT:
        return NESTED
    # Same rule, gated to the jax leg: see the BLACKJAX entry.
    if posix in _BLACKJAX_EXACT:
        return BLACKJAX

    if posix in _CORE_EXACT or posix.startswith(_CORE_PREFIXES):
        return CORE

    if posix.startswith("ampere/backends/torch/"):
        return TORCH
    if posix.startswith("tests/backends/") and "torch" in p.name:
        return TORCH

    if posix.startswith("ampere/backends/jax/"):
        return JAX
    if posix.startswith("tests/backends/") and "jax" in p.name:
        return JAX

    if posix.startswith("ampere/backends/reference/") or posix.startswith("tests/backends/"):
        return DEV_ONLY

    # W4.4 marked slot -- see EX_IFM in the module docstring.
    if posix.startswith("examples/interferometry/"):
        return EX_IFM

    if posix.startswith("examples/sbi/"):
        return EX_SBI

    if posix.startswith("examples/") or posix.startswith("tests/examples/"):
        return EXAMPLES

    # The contract pages are executed as doctests by tests/core and
    # tests/results: never prose, whatever their suffix.
    if posix in _PROSE_EXACT or (
        posix.startswith("docs/design/")
        and not posix.startswith("docs/design/contracts/")
        and posix.endswith(".md")
    ):
        return PROSE

    if posix.startswith("docs/source/"):
        return SITE

    if posix.startswith("docs/") or posix.endswith(".md"):
        return DOCS

    return OTHER


def compute_flags(buckets: set[str]) -> dict[str, bool]:
    return {
        "run_dev": bool(
            buckets & {CORE, DEV_ONLY, EXAMPLES, EX_SBI, EX_IFM, DOCS, NESTED, BLACKJAX, OTHER}
        ),
        "run_torch": bool(buckets & {CORE, TORCH, EX_IFM, OTHER}),
        "run_jax": bool(buckets & {CORE, JAX, EX_IFM, BLACKJAX, OTHER}),
        "run_sbi": bool(buckets & {CORE, TORCH, EX_SBI, EX_IFM, OTHER}),
        "run_nested": bool(buckets & {CORE, NESTED, OTHER}),
        "run_docs": bool(buckets & {CORE, SITE, DOCS, OTHER}),
        "run_doctests": bool(buckets & {CORE, SITE, DOCS, OTHER}),
    }


def job_list(flags: dict[str, bool]) -> tuple[list[str], list[str]]:
    """Return (jobs that run, jobs skipped) given the computed flags."""
    running = list(ALWAYS_JOBS)
    skipped: list[str] = []
    buckets_and_jobs = (
        ("run_dev", DEV_JOBS),
        ("run_torch", TORCH_JOBS),
        ("run_jax", JAX_JOBS),
        ("run_sbi", SBI_JOBS),
        ("run_nested", NESTED_JOBS),
        ("run_docs", DOCS_JOBS),
    )
    for key, jobs in buckets_and_jobs:
        for job in jobs:
            if flags[key] or (flags["run_doctests"] and job in DOCTEST_JOBS):
                running.append(job)
            else:
                skipped.append(job)
    return running, skipped


def git_diff_paths(base: str, head: str) -> list[str]:
    # `--no-renames`: with rename detection on (git's default), `--name-only`
    # prints the new name alone, so `ampere/core/x.py` moved under docs/ would
    # look like a documentation change. `-z`: no quoting of unusual names.
    result = subprocess.run(
        ["git", "diff", "--name-only", "--no-renames", "-z", base, head],
        capture_output=True,
        text=True,
        check=True,
    )
    return [path for path in result.stdout.split("\0") if path]


def is_ancestor(base: str, head: str) -> bool:
    """Whether ``base`` is in ``head``'s history (False too if it is not in the clone)."""
    command = ["git", "merge-base", "--is-ancestor", base, head]
    return subprocess.run(command, capture_output=True, check=False).returncode == 0


def decide(paths: list[str] | None, *, push: bool = False) -> dict[str, bool]:
    """The flags for a set of changed paths; ``None`` or nothing runs everything."""
    if not paths:
        # An empty diff is unusual (an empty commit) and not worth a special
        # case that skips everything -- run everything rather than nothing.
        return run_all_flags()
    buckets = {classify(p) for p in paths}
    if push and not buckets <= DOCUMENTATION_ONLY:
        return run_all_flags()
    return compute_flags(buckets)


def run_all_flags() -> dict[str, bool]:
    return {
        "run_dev": True,
        "run_torch": True,
        "run_jax": True,
        "run_sbi": True,
        "run_nested": True,
        "run_docs": True,
        "run_doctests": True,
    }


def report(paths: list[str] | None, flags: dict[str, bool], reason: str) -> None:
    print(f"# path-filter decision ({reason})", file=sys.stderr)
    if paths is None:
        print("  (no diff computed -- running everything)", file=sys.stderr)
    else:
        if not paths:
            print("  (empty diff)", file=sys.stderr)
        for path in paths:
            print(f"  {path}  -> {classify(path)}", file=sys.stderr)
    print(
        "  flags: " + " ".join(f"{k}={'true' if v else 'false'}" for k, v in flags.items()),
        file=sys.stderr,
    )
    running, skipped = job_list(flags)
    print("  jobs that run:", file=sys.stderr)
    for name in running:
        print(f"    - {name}", file=sys.stderr)
    print("  jobs skipped (step-level; the job itself still reports success):", file=sys.stderr)
    for name in skipped:
        print(f"    - {name}", file=sys.stderr)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--event-name",
        default="",
        help="github.event_name, e.g. pull_request, push, schedule, workflow_dispatch",
    )
    parser.add_argument("--ref", default="", help="github.ref; a push is narrowed on master only")
    parser.add_argument(
        "--base", default="", help="SHA to diff from: the PR's base, or a push's `before`"
    )
    parser.add_argument("--head", default="", help="SHA to diff to")
    parser.add_argument(
        "--stdin",
        action="store_true",
        help="read a newline-separated list of changed paths from stdin (synthetic-diff testing)",
    )
    parser.add_argument(
        "--paths",
        nargs="*",
        default=None,
        help="explicit changed paths (synthetic-diff testing)",
    )
    parser.add_argument(
        "--github-output",
        default="",
        help="path to $GITHUB_OUTPUT; if given, the flags are appended there",
    )
    args = parser.parse_args()

    paths: list[str] | None
    reason: str
    # With --stdin/--paths too, so `--event-name push` shows what a push would do.
    push = args.event_name == "push"
    pull_request = args.event_name == "pull_request"

    if args.stdin:
        paths = [line.strip() for line in sys.stdin if line.strip()]
        reason = "synthetic diff via --stdin"
    elif args.paths is not None:
        paths = args.paths
        reason = "synthetic diff via --paths"
    elif push and args.ref != "refs/heads/master":
        paths = None
        reason = f"push to {args.ref or '(unset)'} -- not master, running everything"
    elif push and not (args.base and args.head and is_ancestor(args.base, args.head)):
        paths = None
        reason = "push whose previous head is unknown or not an ancestor -- running everything"
    elif (push or pull_request) and args.base and args.head:
        try:
            paths = git_diff_paths(args.base, args.head)
            reason = f"{args.event_name} diff {args.base[:12]}..{args.head[:12]}"
        except subprocess.CalledProcessError as exc:
            msg = f"warning: git diff failed ({exc}); falling back to 'everything'"
            print(msg, file=sys.stderr)
            paths = None
            reason = "git diff failed -- fallback"
    else:
        event = args.event_name or "(unset)"
        paths = None
        reason = f"event_name={event} -- not a diff to narrow, running everything"

    flags = decide(paths, push=push)

    report(paths, flags, reason)

    if args.github_output:
        with open(args.github_output, "a", encoding="utf-8") as fh:
            for key, value in flags.items():
                fh.write(f"{key}={'true' if value else 'false'}\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
