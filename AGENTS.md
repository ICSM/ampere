# Ampere — agent guide

Ampere is a Bayesian fitting environment for heterogeneous astronomical data
(SEDs, spectra, and more), whose distinguishing feature is a flexible,
GP-based likelihood providing robustness to model misspecification.

The project is undergoing a major redesign ("v2"). **Phases 0–4 are
complete** (Phase 3, the SBI layer, closed 2026-09-10; Phase 4, the
interferometric-visibility modality end to end, closed 2026-09-13): the
core contracts are frozen (`spec-v1.0`, 2026-09-03), both modern backends
(`ampere.backends.torch`, `.jax`) implement them alongside the numpy
reference backend, milestone M2 (the flagship misspecification validation)
is reached, `ampere.inference.SBIEngine` fits any problem by simulation-based
inference with calibration, caching and reproducible runs, visibilities and
closure phases fit through the same stack, and the documentation reflects
what landed. **Phase 5 (scale-out and advanced inference) is complete**
(approved 2026-09-15, closed 2026-09-28 with W5.19's merge): thirty-two
items merged in waves of two agents — approximate GP solvers, image data,
warped kernels and the sparsity prior, joint noise, context amortisation
and the batched native path, `Population` and population reweighting, the
tier-1 engines behind extras, the latent GP on closure phases, the
many-lines M2 extension, the optimisation pass, `test-fast` — with W5.16
(the RHMF trial) deferred to Phase 6; the plan's §5 Phase 5 section is the
landed summary. **Phase 6 (docs, migration, release) is complete**
(drafted and ruled 2026-09-28, closed 2026-10-05 with W6.12's merge):
nineteen items merged — legacy kept indefinitely under `ampere.legacy`
behind its old names, the documentation rebuilt and versioned on Read the
Docs, the migration guide and the v2 twins of the paper's examples, the
optimisers, the CI-as-gate policy, the GPU rows on the cluster, the
community-health files, the first reader (`ampere.interferometry`,
OIFITS) — and **the beta `ampere-astro 1.0.0b1` is released on PyPI**
(tag `v1.0.0b1`, GitHub release, Zenodo concept DOI
10.5281/zenodo.23151412). **Phase 7 (hierarchy, derived parameters, the second reader) is
complete** (drafted 2026-10-05, closed 2026-10-15 with the release of
**`ampere-astro 1.0.0b2`** — tag `v1.0.0b2`, Zenodo version DOI
10.5281/zenodo.23384271; eighteen items W7.0–W7.17: the `Derived` node,
populations over a dataset's own parameters, the JWST reader and
`ampere.spectroscopy`, line fluxes, the jax quasiseparable scan provider
on an accelerator, the optimiser's mode as the ensembles' default start,
the user-journeys fillers). **Phase 8 (any model, any data) is in progress**
(drafted and ruled 2026-10-15, D1–D12; opened 2026-12-24; twenty items
W8.0–W8.19 and forty-seven follow-ups W8.20–W8.66 in `WORK_ITEMS.md`).
Merged by 2026-12-31: the foreign function and its two follow-ups (steps,
the Jacobian check, `executor=`), numpyro's other kernels, the emulator
memo, `ampere.photometry` and the filter library, model comparison
(`ampere.results.compare`, Savage–Dickey at an edge), the CASSIS reader,
`FixedCovarianceNoise` and its exact Student-t marginal beside other
noise, the predictive check in observation space, the logarithmic bounds
check, `add_predictions`, the uv-table reader (`read_uvtable`, CASA's
exports read natively), `from_specutils`, joint-noise provenance,
`EquispacedFourierGP` on torch and jax, assembled by non-uniform FFT
(`finufft`; its GPU table waits for a cluster run), the typecheck gate on
pyrefly's `default` preset, the learnt harmonic mean as a recipe, and two
VLTI binaries fitted from ESO's files (W8.36's first part). Still to come:
the emulator itself, radial profiles
(`docs/design/modalities/radial_profiles.md` is the design; held), the
model zoo, the debris-disc flagship, the rest of W8.36 (ALMA), the
remaining follow-ups (those required before the beta are
marked in `WORK_ITEMS.md`), `1.0.0b3`. The
horizon beyond it is `docs/design/horizon_beyond_phase7.md` §9 (Phases
9–10) re-ranked by `docs/design/user_journeys_memo.md` §6.
Development happens on `master` locally and `origin/master` carries the
v2 line (since D15, 2026-10-05; the `v2` mirror is retired); the
orchestrator pushes at every state change and CI on the push is the gate
of record. The live state, what is in flight and what comes next are in
`docs/development.md`'s "⚡ Pick up here". Before any non-trivial work,
read:

- **`DEVELOPMENT_PLAN.md`** — the source of truth: decisions taken, target
  architecture (backend-neutral core + reference/torch/jax backends), phased
  roadmap, and known traps (§7 — read it, they are easy to fall into).
- **`WORK_ITEMS.md`** — the agent-sized work items for the current phases,
  with the working agreement and per-item acceptance criteria.

## Ground rules

1. **Legacy is frozen.** Do not modify anything under `ampere/legacy/`
   (`data/`, `models/`, `infer/`, `utils/`, `logger.py` — relocated there at
   W6.0; the old top-level names are aliases) unless your work item
   explicitly says so.
2. **One work item = one branch = one PR.** Branch naming: `w0.2-repo-hygiene`
   style (item id + slug). Peter Scicluna reviews and merges everything.
3. **Never** push to `master`, push tags, delete branches, or publish
   anything externally. Do not push at all unless your dispatcher says to.
4. **Stay in scope.** Do only what the work item says. If you find other
   problems, record them in your report/PR description — do not fix them.
5. Acceptance criteria are the definition of done. Run them and report the
   evidence; never claim completion without it.
6. **British English** in all documentation and prose.
7. No binary artefacts, run outputs, logs, or checkpoints in git.
8. New namespaces (`ampere/core`, `ampere/backends`, `ampere/inference`,
   `ampere/results`) are typed from the first line (pyrefly); legacy is
   exempt and never gets typed.
9. **In force since the freeze (2026-09-03)**: any change to a §4
   contract requires a decision-log entry in `DEVELOPMENT_PLAN.md` in the
   same PR, and must keep the conformance suite green or update it in the
   same PR with justification.
10. End commit messages with:
    `Co-Authored-By: Claude Fable 5.1 <noreply@anthropic.com>` (or the
    equivalent for your agent/tool).
11. **Handoffs must survive an interruption.** Any session may be cut off
    without warning, so the resumable state lives in the repository, never
    only in a conversation. The orchestrating session refreshes
    `docs/development.md`'s "⚡ Pick up here" section at every state
    change — a merge, a dispatch, a ruling, a blocker — recording what is
    in flight (branches, agents, pending reviews, open rulings) and what a
    clean session should do next; the WORK_ITEMS.md status table is
    updated at merge as before. Working agents contribute by committing
    logical units as they complete them and keeping their branch's final
    report reproducible from the branch alone.

## Environment

- **pixi is the supported route** (W0.8): `pixi install -e dev` sets up the
  daily-use environment (Python 3.13 + `dev`, `zeus`, `extinction`,
  `netcdf` features; pandoc and ipykernel for the docs build) from a clean
  clone with only `pixi` installed; pyproject.toml's `[tool.pixi.*]`
  tables wrap `[project.dependencies]` / `[project.optional-dependencies]`
  rather than duplicating them — `pixi.lock` is committed, `.pixi/` is not.
  **Three real environments**: `dev` (no torch, no jax), `torch` and `jax`
  (each the `dev` feature set plus its backend; torch resolves from
  PyTorch's CPU index in pixi only). The gate is `pixi run -e <env>
  test-all` — core, results, conformance, backends, inference, examples
  and m2 in ONE pytest process — in **each** environment; a backend
  package is typechecked with its real types only in its own environment
  (`pixi run -e torch typecheck`), and excluded from the `dev` typecheck.
  Other tasks: `pixi run test` (fast import sweep), `test-fast` (the
  local pre-commit run, W5.18: core, results, conformance, backends,
  inference and the M2 agreement rows minus the study, SBI-training and
  two slow results classes, about 3 min in dev), `test-core` /
  `test-results` / `conformance` / `test-inference` / `test-examples` /
  `test-m2` individually, `bench` (pytest-benchmark → `benchmark.json`),
  `scaling`, `test-characterisation` (legacy still works), `lint`,
  `format-check`, `typecheck`, `docs`. Plain `pixi run <task>` equals
  `pixi run -e dev <task>`. `test-py312`/`test-py313`/`test-py314` are the
  CI matrix; `sbi` adds the `sbi` extra. **Run five-suite gates one at a
  time** — two at once exhaust a 13 GB machine; torch's takes ~9 minutes.
- Plain-pip alternative: `pip install -e ".[dev]"` (Python ≥ 3.12; CI
  targets 3.12–3.14).
- Conda env **`ampere`** (`~/miniforge3/envs/ampere`, Python 3.13):
  `conda run -n ampere python ...`. Caution: that env has an editable
  install pointing at the main checkout — if you are working in a worktree
  and need to *import* your changed code, use pixi or `pip install -e .`
  into a fresh env/venv from your worktree instead.
- Tests: `pytest tests/` (characterisation suite: `pytest
  tests/characterisation`, slower; it defines "legacy still works") — or
  the equivalent pixi tasks above.
- Lint/format: `ruff check .` / `ruff format` (or `pixi run lint` /
  `pixi run format-check`). Types: `pixi run typecheck`, which is scoped to
  the new namespaces; a bare `pyrefly check` from the root is not, and also
  reports on legacy, tests, docs and examples.

## Workflow for a work item

See the `work-item` skill (`.claude/skills/work-item/SKILL.md`) — it is the
step-by-step procedure. Codex agents: follow that file manually; it is
short.

## Delegation & model selection

`docs/orchestration.md` is the policy for which model tier gets which
work — read it before dispatching anything. In short: Sonnet for
well-specified items, Opus for judgement-within-spec, Haiku/luna for
mechanical bulk, Fable for contracts and integration, and cross-model
adversarial reviews via the Codex CLI — `gpt-5.6-sol` where available,
with **`gpt-5.6-terra` as the ruled stand-in** on this account (sol is
refused on ChatGPT-auth codex; the Fable + terra pairing was proven at
the W1.13 freeze).

Claude agents may delegate well-scoped, self-contained subtasks to the
OpenAI Codex CLI (installed: `codex`). See
`.claude/skills/delegate-codex/SKILL.md` (use `-m gpt-5.6-luna` for cheap
mechanical work), and `.claude/skills/sol-review/SKILL.md` for detailed or
adversarial reviews with gpt-5.6-sol. Codex reads this AGENTS.md
automatically. Always review Codex's diff before committing it; Codex never
pushes.

## Repository map

- `DEVELOPMENT_PLAN.md`, `WORK_ITEMS.md` — plan + items (see above).
- `docs/development.md` — onboarding + the live "⚡ Pick up here" restart
  point; `docs/handoff-archive.md` — superseded session records.
- `examples/m2_misspecification/` — the M2 study (generators, models per
  backend, driver, figures); `examples/wstat_comparison.py` — the WStat
  example; `docs/source/` — the Sphinx site (`pixi run docs`).
- `docs/design/` — Phase 1 output, **frozen at `spec-v1.0`**: architecture
  spec, per-contract specs (`contracts/`), lowering rules, the
  serialisation review, modality sketches, prior-art memo, harvest of old
  branches.
- `ampere/` — the package. Legacy (frozen, kept indefinitely — D1 (b)):
  `legacy/{data,models,infer,utils}` and `legacy/logger.py`, the old
  top-level names served as aliases by `_legacy_aliases.py`; the policy is
  `docs/source/legacy.rst`. v2: `core/` (the frozen contracts, implemented — parameters,
  containers, transformations, likelihoods with `DenseGP`/`QuasisepGP`,
  datasets and `FittingProblem`, the lowering and realisation registries),
  `backends/{reference,torch,jax}/` (one name per backend everywhere; a
  native problem is composed entirely from one backend's pieces, noise
  models and solvers included), `inference/` (emcee/dynesty/zeus on the
  numpy path; NUTS and VI through `ampere.core.realise`; imports no
  backend), `results/` (ArviZ `DataTree` emission with provenance schema
  5, derived groups, diagnostics, the six plots, training sets),
  `interferometry/` (the observable's front door: re-exports plus
  `read_oifits`; the pattern `astrometry`/`image` follow when their readers
  land). `ampere.diagnostics` (RHMF pre-fit screening) is deferred, not
  landed.
- `tests/` — `core`, `results`, `conformance` (the lockstep battery: one
  column per registered backend fixture, `backends/__init__.py` is the one
  place a backend is named), `backends`, `inference`, `examples`, `m2`
  (the M2 study's assertions), `benchmarks`, `scaling`, `gpu` (API-level
  smoke tests, skipped without an accelerator; run on the cluster at a
  release through `scripts/cluster/run.sh`), `interferometry`, `data` (small
  public files with their provenance in `tests/data/README.md`),
  `characterisation` (legacy).
- `examples/` — legacy examples; `minimal_working_example*.py` are the
  characterisation-test anchors. `examples/examples_paper/` is
  paper-revision work in progress — leave it alone.
