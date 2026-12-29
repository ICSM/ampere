# The benchmark-driven optimisation pass — profile and levers

*W5.17, drafted 2026-09-27 by Opus. The plan's last Phase 5 bullet
(`DEVELOPMENT_PLAN.md` §5): "profile against the CI benchmark baselines
established in Phase 2, then attack the levers in evidence order". This memo
is the profile (§§1–4), the ranked lever list it produces (§5), the
proposals that would need a contract change (§6), and — once the levers have
been tried — what landed and what did not (§7). No lever lands without its
before/after row; nothing in `tests/benchmarks` asserts a time, and nothing
here changes that.*

## 0. The short answer

The lifecycle docstring's claim holds: **nothing in the hot loop
re-negotiates, re-compiles or re-merges at the problem level** (measured, §3.1).
Construction — negotiation, compilation, the merge and the one validating
evaluation — costs 6–16 ms per problem, once. The time goes elsewhere, and
where it goes depends on the load:

| Load (the study's own small budget) | Where the time goes, in order |
|---|---|
| M2, 200 points, flexible, reference | the six scalar prior densities (scipy frozen `logpdf`), ~45 %; the quasiseparable solve, ~17 %; building the model's `Spectrum`, ~15 % |
| M2 on jax, the numpy-facing contract path | **XLA recompiling celerite2's `lax.cond` on every call**, ~95 % (31 ms per call against 0.28 ms realised) |
| Interferometry, flexible arm, reference | `FourierSample.apply` re-deriving its DFT matrices and cell solid angles every call, ~33 %; the priors, ~25 %; the dense GP, ~13 % |
| Image, 24², flexible, reference | the dense kernel matrix, ~60 %; Cholesky factor and solve, ~15 % |
| Image, 64², flexible, reference | `cho_factor` ~40 %, **`cho_solve` ~31 % — a layout copy, not arithmetic**, the kernel matrix ~25 % |
| Any spectrum through `Resample` (issue #12) | the weight matrix, **re-planned every call**: 47 % of the step at 2 000 → 200 points, 92 % at 20 000 → 2 000 |

Five levers are on the plan's candidate list, are exactly-zero changes,
and landed (§5, §7): the jax contract path compiles once (up to 6.8×), the
dense solve drops a layout copy (2.6× at 64²), `Resample` and
`FourierSample` plan once per grid (30–65× on the step; up to 2.1× on the
interferometry `log_prob`), and the M2 models reuse their container
(1.2–1.35×). The biggest remaining item on the M2 reference load — the
scalar prior densities, 37 % — is measured with an 11× floor under it but
needs either a scipy private-API coupling or a non-bit-identical closed
form, so it is a proposal (§6, P1), with four others.

## 1. The machine and the loads

**Machine.** AMD Ryzen 9 6900HS (8 cores, 16 threads), 13 GB RAM, WSL2 on
Linux 6.6. Python 3.13.15, numpy 2.5.2, scipy 1.18.1 (scipy-openblas
0.3.34, 64-bit ints, dynamic arch), celerite2 0.3.3, torch 2.13.0+cpu,
jax/jaxlib 0.11.1. No accelerator (GPU placement is out of scope). A second
agent (W5.15) shared the machine throughout; every timing run went through
`flock /tmp/ampere-gate.lock`, so no two measurements overlapped, but the
machine was not otherwise idle, and the benchmark rows' inter-quartile
ranges (§2) show it. A lever therefore has to beat that scatter, not merely
move a median.

**Base commit.** `3320eef` (master at dispatch).

**The loads**, each at the study's own small budget:

* **M2** — `examples.m2_misspecification.study.build_problem("strong_smooth",
  size=200, likelihood="flexible")`: the Matérn-3/2 `QuasisepGP` at 200
  points, the problem `python -m examples.m2_misspecification --quick` runs
  first. On the reference backend, torch and jax.
* **Interferometry** — `examples.interferometry.study.build_problem(backend,
  "flexible")`: visibilities under the complex GP (`DenseGP`, 2-column
  right-hand side) plus closure phases under von Mises noise.
* **Image** — `examples.image.study.build_problem(backend, "flexible",
  pixels=...)` at `SMALL_PIXELS` (24², N = 576) and `--pixels 64` (N = 4 096),
  `DenseGP` over a two-axis Matérn-3/2.

**The loop.** 300 proposals drawn from the problem's own prior
(`problem.sample_prior`, seed 1), scored by `problem.log_prob` (the
contract path every gradient-free engine uses) or, for the modern
backends, by `realise(problem).log_prob_unconstrained` with its gradient
(`backward()` on torch; `jax.jit(jax.value_and_grad(...))` on jax — one
NUTS leapfrog step's work). One warm-up call first. Each loop is run twice:
once under `cProfile` (the tables, sorted by cumulative time, top 40), once
bare (the ms/call below). The harness is reproduced in Appendix A.

## 2. The baselines (pytest-benchmark, base commit)

`pixi run -e <env> bench` for dev, torch and jax, one at a time through the
lock; the JSON files are kept outside git at
`~/.cache/ampere-gates/w5.17/baseline-<env>.json`. Medians and IQR in ms;
only the rows a lever below touches, plus the headline rows. The full
tables are in the JSON.

| Row | dev median (IQR) | torch median (IQR) | jax median (IQR) |
|---|---|---|---|
| `test_reference_dense[200]` | 1.32 (0.35) | 1.40 (0.37) | 1.46 (0.52) |
| `test_reference_dense[2000]` | 308 (269) | 497 (66) | 248 (202) |
| `test_reference_dense` (GP marginal, n1000) | 47.1 (22.9) | 67.7 (37.2) | 48.7 (10.5) |
| `test_dense_anchor` (image `DenseGP`, n1024) | 208 (30) | 199 (19) | 63.7 (86.3) |
| `test_route_cholesky` (EFGP normal equations, m1089) | 326 (574) | 564 (75) | 79.9 (67.2) |
| `test_reference_quasisep[200]` | 0.722 (0.101) | 0.735 (0.108) | 0.717 (0.107) |
| `test_reference_quasisep[20000]` | 2.99 (0.74) | 2.49 (0.34) | 2.68 (0.53) |
| `test_reference_emcee[flexible]` | 1716 (14) | 1773 (26) | 1977 (421) |
| `test_backend_quasisep_contract[200-jax]` | — | — | 30.2 (3.3) |
| `test_backend_quasisep_contract[20000-jax]` | — | — | 31.7 (1.4) |
| `test_one_proposal[contract-QuasisepGP-jax]` | — | — | 28.5 (3.3) |
| `test_one_proposal[realised-QuasisepGP-jax]` | — | — | 0.671 (0.174) |
| `test_backend_quasisep_realised[200-jax]` | — | — | 0.286 (0.043) |
| `test_backend_nuts[flexible-torch/jax]` | — | 7962 (110) | 3167 (2231) |

Two readings. First, the scatter: several dense rows have an IQR of the
same order as their median, which is the shared machine, and a lever that
moves such a row by less than a factor of about two cannot be told from
noise on it. Second, and already a finding: **the jax contract row is flat
at ~30 ms from 200 to 20 000 points** while the realised row is 0.29 ms at
200 — a per-call constant that has nothing to do with N (§3.2).

## 3. Where the time goes, per load

Per-call times, bare loop (profiled in brackets), base commit:

| Load | reference contract | torch | jax |
|---|---|---|---|
| M2, n = 200 | 1.05 ms (1.23) | contract 1.19; realised v+g 3.50 | **contract 31.3**; realised v+g 0.283 |
| Interferometry, flexible | 1.19 ms (2.05) | realised v+g 8.10 | realised v+g 0.473 |
| Image 24², flexible | 18.2 ms | realised v+g 34.6 | contract 24.0; realised v+g 45.9 |
| Image 64², flexible | 1 789 ms | — | — |
| Construction (`FittingProblem`) | M2 5.8 ms; interferometry 16.2 ms; image 64² 10.2 ms | | |

### 3.1 The lifecycle claim

`ampere/core/dataset.py`'s docstring says negotiation, compilation, the merge
and alignment checking happen once, in `FittingProblem.__init__`. Counting
calls over 50 `log_prob` evaluations of each load: **zero** calls to
`negotiate`, `compile_for`, `ParameterSet.merge`, `check_alignment` or the
instrument's `_declarations` fingerprint. The claim holds. What *is* redone
per call is below the problem level, inside steps and solvers, and is what
§5's levers are about. Construction itself is dominated by building scipy
frozen distributions (M2) and by the one validating evaluation
(interferometry): 6–16 ms, never worth a lever.

### 3.2 M2

* **Reference, 1.05 ms.** `ParameterSet.lnprior` is 47 % of the profiled
  loop: six scalar parameters, each through a scipy *frozen* distribution's
  generic `logpdf` (`_distn_infrastructure.py:2093` — argument parsing,
  `argsreduce`, broadcasting, support masking), ~40 µs apiece for one
  number. The quasiseparable solve (`QuasisepGP.log_marginal_likelihood`,
  celerite2) is 17 %. The model's own `evaluate` is 20 %, three quarters of
  it constructing and validating a fresh `Spectrum` (`results_schema.py`
  `_build_axes`/`_spacing`/`allclose`).
* **torch realised, 3.50 ms.** `backward()` is 34 %; the prior
  (`log_prior_unconstrained_tensor`, torch.distributions plus the
  bijector's Jacobian) 31 %; the GP 19 %. Small-tensor dispatch overhead,
  not arithmetic; nothing in ampere's code is redone.
* **jax contract, 31.3 ms.** 300 calls, **300 XLA compilations**
  (`compiler.py:backend_compile_and_load`, 20 ms each, plus lowering).
  The cause is inside celerite2.jax: `GaussianProcess._do_compute` builds
  `lax.cond(bad, _bad, _good)` whose `_good` branch closes over the freshly
  computed log-determinant, a concrete array. Called eagerly — which is what
  `ampere.backends.jax.QuasisepGP.log_marginal_likelihood`, the numpy-facing
  contract path, does — the closure's constant is baked into the branch
  jaxpr, so every call presents jax with a new jaxpr and a compile-cache
  miss. The realised path is unaffected because it runs under `jit`, where
  the closure captures a tracer. The fit is **98 % compile**.
* **jax realised, 0.283 ms.** Nothing to take out at this size.

### 3.3 Interferometry

* **Reference, 1.19 ms.** `FourierSample.apply` (`ampere/backends/reference/
  interferometry.py`) is 33 % of the profiled loop. Per call it recomputes
  `cell_solid_angle(x, y)` (the grid's quadrature weights: widths, an outer
  product, a unit-free scale), and the two DFT factors
  `exp(-2πi · outer(v, y))` and `exp(-2πi · outer(u, x))` — every one a
  function of the model grid and the (u, v) sampling alone, both fixed after
  compilation — and it forms a composite astropy unit (`unit * u.sr`) and
  compares it with the template's. The priors are 25 %, the complex GP's
  dense solve 13 %.
* **torch realised, 8.10 ms**: `backward()` 50 %, `native_flux`
  (the torch model's DFT) 17 %. **jax realised, 0.473 ms**: compiled.

### 3.4 Image

* **24², 18.2 ms.** `DenseGP.log_marginal_likelihood` is 78 %: the kernel
  matrix 60 % (`kernels.py` `separation` 30 %, `exp` 22 %, `_covariance`
  7 %), the Cholesky factor 9 %, the solve 5 %. `PSFConvolution.apply` 8 %,
  the priors 5 %.
* **64², 1 789 ms.** `cho_factor` 41 %, **`cho_solve` 31 %**, the kernel
  matrix 25 %. A solve with one right-hand side is O(N²) against the
  factor's O(N³), so a solve costing three quarters of the factorisation is
  not arithmetic. It is a layout copy: scipy 1.18's batched `cho_factor`
  returns a **C-ordered** factor, and `cho_solve` hands it to LAPACK
  `potrs`, which f2py must first copy into Fortran order — a transposing
  copy of an N × N matrix, 128 MB at N = 4 096, which the measurement puts at
  ~0.9 s. Handing `potrs` the transpose instead (an F-ordered view of the
  same memory, with `lower=False`) does the same solve with no copy
  (§5, L2).
* **torch realised 34.6 ms, jax realised 45.9 ms** at 24² (value and
  gradient of a dense 576-point GP): backward/XLA arithmetic, no ampere
  overhead worth a lever.

### 3.5 Resampling — issue #12

None of the three loads resamples, so #12 is measured directly: the
reference `Resample` on an evenly sampled `Spectrum`,

| Input → output | per call | of which the weight matrix | the product |
|---|---|---|---|
| 2 000 → 200 | 8.52 ms | 3.97 ms (47 %) | 0.042 ms |
| 20 000 → 2 000 | 471 ms | 433 ms (92 %) | 13.5 ms |

`Resample.apply` calls `influence(samples.spectral_axis.values)` on every
evaluation, rebuilding the dense `(n_out, n_in)` overlap matrix from bin
edges although, after negotiation, the input grid is the compiled model's
and does not change between draws. The v2 core has **not** inherited
legacy's SpectRes loop, but it has inherited the issue's shape: the
expensive half of resampling is planning, and it is re-planned per call.
The jax `Resample` already avoids this — its `_influence_jax` caches the
matrix keyed on the input grid's exact bytes, citing W2.3's measurement of
exactly this waste in the reference backend — so the reference class is
the one that inherited the problem. The torch `Resample` builds its matrix
in torch (`influence_tensor`) on every call too (§6, P4).

### 3.6 The three issues, against the v2 core

* **#12 (resampling).** Inherited in shape, not in implementation: see §3.5.
  Lever L3.
* **#29 (covariance solves).** Largely answered by construction —
  `QuasisepGP` is O(N) and exact for the quasiseparable kernels (the M2
  rows: 0.57 ms at 10⁴ points, 3.0 ms at 2 × 10⁴), and W5.4/W5.6 ship
  `HilbertSpaceGP`, EFGP and Vecchia for the rest. What the profile adds is
  that the *dense* anchor was paying a layout copy as large as its
  arithmetic (§3.4). Lever L2.
* **#67 (loops pretending to be vectorised; distribution evaluation).**
  Two halves. The engines do not pretend: emcee, zeus and dynesty call the
  scalar contract path once per proposal and none claims otherwise (the
  nested driver passes `vectorized=False` explicitly), and the realised path
  is where batching lives (`vmap` on jax). What *is*
  inherited is the issue's other observation — "a lot of time is spent …
  evaluating probability distributions": the six scalar scipy `logpdf`
  calls are the largest single item on the M2 reference load. §6, P1.

## 4. Candidate levers not taken, and why

* **Solver selection.** The image study's flexible arm uses `DenseGP`, the
  exact anchor, by choice; the bake-off (W5.6) already measures the
  approximate solvers against it. Switching a default to an approximate
  solver changes answers, which no optimisation pass may do. M2 is already
  on `QuasisepGP`.
* **Precision policy.** Float64 stays the default for likelihood linear
  algebra (§7's trap). The opt-out is already reachable (the float32 route
  recorded at the x64 decision); no load spends measurable time on
  precision bookkeeping, so there is nothing to make cheaper.
* **GPU placement.** Out of scope: no accelerator on this machine.

## 5. The levers, ranked by measured share

Each lever is an **exactly-zero** change: the same floating-point
operations on the same operands, so every conformance row keeps its value
bit for bit. That is checked per lever, not assumed.

| # | Lever (plan category) | Where | Measured share | Rows it should move |
|---|---|---|---|---|
| L1 | jax contract path: compile once, not per call (compilation caching) | `ampere/backends/jax/gp.py`, `QuasisepGP.log_marginal_likelihood` / `_factorise` | ~98 % of the jax contract loop | `test_backend_quasisep_contract[*-jax]`, `test_one_proposal[contract-QuasisepGP-jax]` |
| L2 | Dense solve without the layout copy (#29) | `ampere/core/likelihood.py`, `DenseGP` and every other `cho_solve` on a real factor | 31 % of image 64², 5 % of image 24² | `test_reference_dense[2000]`, `test_reference_dense`, `test_dense_anchor`, not `test_route_cholesky` (EFGP's normal matrix is complex Hermitian, which falls through) |
| L3 | `Resample`: plan the weights once per input grid (#12) | `ampere/backends/reference/instrument.py`, `Resample.apply` | 47–92 % of the step | a timed loop (§3.5); no benchmark row resamples |
| L4 | `FourierSample`: derive the DFT factors and solid angles once per grid (compilation caching; the units trap) | `ampere/backends/reference/interferometry.py`, `FourierSample.apply` | ~33 % of the interferometry loop | a timed loop (§3.3) |
| L5 | The M2 models: build the container template once on the un-negotiated path (re-allocated per call) | `examples/m2_misspecification/model*.py`, `evaluate` | ~15 % of the M2 reference loop | `test_reference_standard[*]`, `test_reference_quasisep[*]`, `test_reference_emcee[*]` |

## 6. Proposals — measured, not landed

Measured, on the candidate list, and not landed — each for the reason
given. The decision-log row each would need is drafted in the W5.17 report.

**P1 — scalar prior evaluation (issue #67's "evaluating probability
distributions").** The largest single item on the M2 reference load:
`ParameterSet.lnprior` is **262 µs of a 701 µs `log_prob`** (37 %; six
scalar priors, four uniform and two half-normal, through scipy frozen
`logpdf`). The arithmetic underneath — the distribution's private
`_logpdf` on the standardised value, minus `log(scale)` — costs **20.5 µs**
for all six, and agrees with `logpdf` bit for bit on all 300 × 6 draws
measured. So an 11× faster prior, and ~1.5× on this `log_prob`, is there.
Not landed because the only exactly-zero route calls scipy's private
`_parse_args`, `_argcheck`, `_support_mask` and `_logpdf`, reproducing
`rv_continuous.logpdf`'s wrapper; a private-API coupling across the CI
matrix's three Pythons (and whatever scipy each resolves) is a maintenance
decision, not an optimisation. The public alternative — ampere's own
closed forms for its common priors — is not bit-identical, so it would move
conformance values within tolerance, which this pass may not do. Either
needs a ruling; `parameters.md` §4 (a prior is any object satisfying the
`Prior` protocol, evaluated through `logpdf`/`logpmf`) and §13's
conformance row (`lnprior` against summed scipy `logpdf`) are the texts a
closed-form route would touch.

*Ruled by Peter 2026-09-27 (on the orchestrator's recommendation to decline
the private-API route): before anything is decided, **evaluate the
performance of scipy's new public distribution infrastructure** (scipy ≥
1.15: `scipy.stats.Normal`, `Uniform`, `make_distribution`, the
`ContinuousDistribution` base), which is designed with far less per-call
overhead than `rv_continuous`'s legacy wrapper and is public. To measure:
the same six-prior M2 reference `lnprior` through the new objects against
the 262 µs legacy figure and the 20.5 µs private-route floor; whether the
values are bit-identical to the frozen `logpdf` (if not, what the
conformance row's tolerance would have to absorb); which of ampere's
common priors (`uniform`, `norm`, `halfnorm`, `lognorm`, `loguniform`,
`truncnorm`, `halfcauchy`, `beta`, `gamma`) the new infrastructure
covers, and how a user's frozen legacy prior would be accepted alongside
(`parameters.md` §4's `Prior` protocol is evaluated through
`logpdf`/`logpmf`; the new objects spell it `logpdf` too, so the protocol
may already be satisfied). A Phase 6 item, not this pass — placed there by Peter the same day (`DEVELOPMENT_PLAN.md`, Phase 6, "The scipy distribution exploration").*

*Measured at W6.8, §8: the gain is real and exact but the protocol is only
half-satisfied (`sample`/`prior_transform`/`describe_prior` all fail by
name), so the recommendation is not to adopt.*

**P2 — batched evaluation (issue #67's shape).** The contract path is
scalar by design (`log_prob(values) -> float`), every problem on it
declares `batchable=False`, and the engines call it once per proposal
without pretending otherwise. Batching exists where the plan put it: the
realised path, where jax `vmap`s. Two facts bound it: the reference
backend has no batched evaluation to call, and `ampere.backends.jax.
QuasisepGP` declares `BATCHABLE = False` because celerite2's primitives
register no `vmap` rule (`DEVELOPMENT_PLAN.md` §2, the jax quasiseparable
row). A batched contract path would be a §4.5 addition (a stacked
`log_prob`); nothing here measured what it would buy on a numpy model, so
it is recorded, not ranked.

**P3 — solver selection on the image.** The image study's flexible arm
defaults to `DenseGP`, and at 64² that is the whole cost (§3.4). The
baseline's own rows say what the alternatives cost at N = 2 304:
`HilbertSpaceGP` (m = 256) 80 ms, Vecchia (k = 30) 207 ms, EFGP
(m = 289) 249 ms. Choosing an approximate solver by default changes
answers, so it is a science decision (W5.6's bake-off is where it is
made), not an optimisation.

**P4 — the torch `Resample`.** `influence_tensor` rebuilds the weights in
torch on every call, as the reference class did before L3. The same
exact-bytes cache would apply, but the matrix there can sit inside an
autograd graph, and whether a cached tensor may be reused across graphs
without `detach` is a torch-backend question this pass did not measure.

**P5 — the jax contract path's remaining overhead.** After L1 the M2 jax
contract `log_prob` is ~4–6 ms against 0.28 ms realised: eager dispatch of
~30 small jax operations per call, plus `float()` synchronisations.
Jitting the whole contract-path solve takes it to ~2 ms but is **not**
bit-identical (XLA fuses, measured max difference 8e-11 on the same
draws), so it cannot land under this pass's rule. The realised path is
already the fast route for anyone using jax.

## 7. Results

Five levers landed, one commit each, every one **bit-for-bit**: each
before/after pair below was measured in one process on the same draws,
and the values compared with `np.array_equal`, not a tolerance. After
each, `tests/conformance` in dev (and the lever's own test files) stayed
green; torch and jax conformance ran once at the end (§7.3).

### 7.1 The timed loops (one process, same machine, values bitwise equal)

| Lever | Load | before | after | × |
|---|---|---|---|---|
| L1 jax cond compiled once | M2 jax contract, Matérn-3/2 (200 draws) | 30.89 ms | 4.51 ms | 6.8 |
| | M2 jax contract, `Sum` | 31.80 ms | 6.32 ms | 5.0 |
| | M2 jax contract, warped | 36.30 ms | 11.61 ms | 3.1 |
| L2 dense solve, no layout copy (#29) | image 24², flexible (100 draws) | 18.90 ms | 17.46 ms | 1.08 |
| | image 48², flexible (10 draws) | 261.8 ms | 232.7 ms | 1.12 |
| | image 64², flexible (6 draws) | 1 970 ms | 760 ms | 2.59 |
| | interferometry, flexible (200 draws) | 1.59 ms | 1.12 ms | 1.42 |
| L3 `Resample` planned once (#12) | 2 000 → 200 | 8.856 ms | 0.137 ms | 65 |
| | 20 000 → 2 000 | 450.0 ms | 15.0 ms | 30 |
| L4 `FourierSample` planned once | interferometry correct (300 draws) | 1.328 ms | 0.641 ms | 2.07 |
| | interferometry incomplete | 0.808 ms | 0.536 ms | 1.51 |
| | interferometry flexible | 1.201 ms | 0.878 ms | 1.37 |
| | interferometry chromatic, product kernel (100 draws) | 7.855 ms | 5.924 ms | 1.33 |
| L5 M2 template on the simple path (min of 7 interleaved rounds) | M2 reference standard | 0.436 ms | 0.322 ms | 1.35 |
| | M2 reference flexible | 0.691 ms | 0.557 ms | 1.24 |
| | M2 torch standard / flexible | 0.504 / 1.054 ms | 0.390 / 0.924 ms | 1.29 / 1.14 |
| | M2 jax standard / flexible | 0.887 / 3.774 ms | 0.767 / 3.858 ms | 1.16 / — |

L5's jax flexible row is the one "tried, no gain" in the table: after L1
the jax contract path's remaining eager overhead (P5) dwarfs the
container, and the difference is inside the scatter. It is kept because
the same one-line change is a measured gain on the other five rows and the
three M2 models share it by construction (`model._template_for`).

The M2 reference `log_prob` at 200 points, the study's own first rung,
went from ~0.70 ms to ~0.56 ms with L5; the rest of it is now the priors
(P1) and the quasiseparable solve.

### 7.2 The benchmark rows

`pixi run -e <env> bench` at the branch head, same machine, same lock
discipline as the baselines (§2); JSON at
`~/.cache/ampere-gates/w5.17/after-<env>.json`. Medians in ms, baseline →
head. The rows each lever targets:

| Row | Lever | dev | torch | jax |
|---|---|---|---|---|
| `test_backend_quasisep_contract[200-jax]` | L1 | — | — | 30.2 → **3.65** |
| `test_backend_quasisep_contract[2000-jax]` | L1 | — | — | 33.0 → **6.38** |
| `test_backend_quasisep_contract[20000-jax]` | L1 | — | — | 31.7 → **7.45** |
| `test_one_proposal[contract-QuasisepGP-jax]` | L1 | — | — | 28.5 → **4.61** |
| `test_backend_quasisep_realised[*-jax]` | (untouched) | — | — | 0.29 / 0.68 / 5.08 → 0.29 / 0.63 / 4.82 |
| `test_dense_anchor` (image `DenseGP`, n1024) | L2 | 208 → **83.8** | 199 → **39.1** | 63.7 → 256 |
| `test_reference_dense[2000]` | L2 | 308 → 209 | 497 → 315 | 248 → 171 |
| `test_reference_standard[200]` | L5 | 0.476 → 0.339 | 0.437 → 0.317 | 0.450 → 0.323 |
| `test_reference_quasisep[200]` | L5 | 0.722 → 0.590 | 0.735 → 0.605 | 0.717 → 0.578 |
| `test_reference_emcee[flexible]` | L5 | 1716 → **1435** | 1773 → **1391** | 1977 → 1517 |

**How far to believe them.** The jax contract rows move by 4–8× against an
IQR of 1–3 ms: L1 is unambiguous. The M2 reference rows move by 1.2–1.4×
in all three environments, consistently, against IQRs of 0.07–0.2 ms, and
`test_reference_emcee[flexible]` — the one sampling row with a tight IQR
(14–26 ms) — moves by 1.2–1.3×: L5 is real on the benchmark too. The
dense rows are where the shared machine shows: `test_dense_anchor` runs
the *same numpy code* in all three environments, and its baseline alone
spans 64–208 ms between them; its head moved 2.5× and 5.1× down in dev and
torch and 4× *up* in jax. Rows no lever touches moved just as far in the
same runs (the legacy dense RBF row by anything from 0.06× to 9×; EFGP,
whose normal matrix is complex and so falls through L2, by up to 3×).
L2's evidence is therefore the in-process timed loop (§7.1), not these
rows.

**A regression that was not one.** The torch `test_one_proposal` rows
came back 1.4–4× slower at the head. None of the five levers is on the
torch realised path, so this was re-measured as an A/B in one session:
`tests/benchmarks/test_engine_fast_path.py` run alternately against an
export of the base commit's tree (shadowing the editable install through
`PYTHONPATH`) and the head, twice each, in torch and jax. torch
`contract-DenseGP`: base 8.00 / 6.47 ms, head 4.88 / 7.89 ms;
`realised-DenseGP`: base 8.18 / 5.69, head 6.19 / 8.56 — the base itself
had slowed by the same factor, so it was the machine, not the code. The
same A/B confirms L1 in isolation: jax `contract-QuasisepGP` base
35.6 / 33.4 ms, head 5.39 / 5.81 ms.
`test_the_fast_path_beats_the_contract_path` (a ratio, realised against
contract, floor 3×) still passes on jax: the contract path is now ~7× the
realised one rather than ~40×, comfortably above the floor.

### 7.3 Conformance and the gates

At the head, every conformance row passes in all three environments —
dev 669 passed / 75 skipped, torch 1 073 / 75, jax 1 073 / 75 — and no
row's value moved: every lever was checked bit-for-bit against its
unchanged twin on the loads above before it was committed. Collected
tests: 3 869 before and after (plus the one pre-existing legacy collection
error, `ampere/models/test_Dusty.py`, which needs the absent `Dusty`
module and is not this item's). Lint, format-check, the import sweep and
pyrefly (dev, torch and jax: 0 errors) are clean. No §4 contract and no
frozen `docs/design/contracts/` page changed; float64 remains the default
everywhere; no GPU placement was attempted.

**Effect on W5.15's measurements.** L4 speeds up the reference
interferometry forward model that any fit sharing it would use; values
are bit-identical, so only timings move.

## 8. The scipy distribution infrastructure, measured (W6.8)

*W6.8, drafted 2026-09-28. Answers the ruling on §6 P1 (Peter, 2026-09-27):
whether scipy's new public distribution infrastructure (scipy ≥ 1.15:
`scipy.stats.Normal`, `Uniform`, `make_distribution`, the
`ContinuousDistribution` base) closes P1's gap without the declined
private-API route. Same machine as §1 (unchanged: Ryzen 9 6900HS, WSL2,
Python 3.13.15, numpy 2.5.2, scipy 1.18.1); no other job was sharing it
this run. Report only — nothing under `ampere/` changes, and the memo's
own rule holds: no lever lands without its own before/after row.*

### 8.1 The three-column table

The six M2 reference priors — `Uniform` (or `make_distribution(halfnorm)`
scaled by `*`) standing in for the study's `st.uniform`/`st.halfnorm` — timed
the same way as §7.1 (one process, this machine, min of 7 interleaved
rounds), at one θ and batched at 200 θ:

| Route | single θ, six priors | 200 θ, six priors (per θ) | vs legacy |
|---|---|---|---|
| (i) legacy, frozen `rv_continuous.logpdf` (reproduced here) | 250.04 µs | 282.27 µs (1.411 µs) | 1.0× |
| (ii) scipy's new distribution infrastructure | 34.73 µs | 105.41 µs (0.527 µs) | 7.20× |
| (iii) the arithmetic floor (P1's declined private-API route, reproduced here for comparison, not proposed) | 13.49 µs | — | 18.54× |

Column (i) reproduces W5.17's 262 µs on this machine as 250 µs — the same
order, the residual difference is ordinary run-to-run scatter (§1's
inter-quartile-range caveat), not a different measurement. The new
infrastructure (ii) **does vectorise**: called on a length-200 array per
prior it drops to 0.527 µs/θ, a further 2.7× over its own single-θ figure,
the same shape of gain the legacy frozen route already shows (1.411 µs/θ
batched against 41.7 µs/θ single — batching amortises the wrapper, old or
new). Column (iii) is **not** a proposal — Peter declined the private-API
route at the freeze that produced this item — it is reproduced only so (ii)
has a floor to be measured against: the new infrastructure recovers 7.2× of
the 18.5× available through the public API alone, leaving a ~2.6× gap to
the private route that nothing in this item closes.

Run against the live M2 reference problem
(`examples.m2_misspecification.study.build_problem("strong_smooth",
size=200, likelihood="flexible")`, `backend="reference"`,
`likelihood="flexible"`) rather than the six priors standing alone, with
the substitution made in a second `ParameterSet` built from the same six
`Parameter` declarations but the new-infrastructure priors:

| Quantity | value |
|---|---|
| `log_prob`, total (min of 7 × 300 draws) | 545.39 µs |
| `lnprior`, legacy, live (`problem.log_prior`) | 318.06 µs (58.3 % of `log_prob`) |
| `lnprior`, legacy, standalone `ParameterSet.lnprior` | 279.53 µs |
| `lnprior`, new infrastructure, standalone `ParameterSet.lnprior` | 55.74 µs |
| gain | 223.79 µs/call = **41.0 % of `log_prob`** |
| `log_prob` projected with the substitution | 321.60 µs (**1.70×**) |

The live share (58.3 %) sits above §3.2's 47 % and §6 P1's 37 %, both
measured on earlier commits/loads; the point is not the exact share but
that it is again the largest single item, and that removing it is a real
1.7× on the whole M2 reference `log_prob` at this study's own rung — bigger
than any single lever landed in §7.1 except L1 and L3, and available
without touching celerite2 or `Resample`.

### 8.2 Identity

**Bit-identical.** All six priors, 10 000 draws each drawn across the
prior's own support (`np.random.default_rng(42)`), plus six support-edge
points (one below and one above each bounded prior's limits, and one
negative point for each half-normal): `np.array_equal(legacy.logpdf(xs),
new.logpdf(xs))` is `True` for every prior, maximum absolute difference
`0.0`. Edge points return `-inf` on both routes. The same check, repeated
for `lognorm`, `truncnorm`, `beta`, `gamma` and `halfcauchy` via
`make_distribution` (§8.3), also returns exact equality — the six M2
priors are not a special case.

**The conformance row.** `tests/conformance/test_parameters.py`
(140–154) `test_lnprior_is_the_summed_scipy_logpdf` compares
`space.lnprior(theta)` against `tests/conformance/oracles.py`'s
`analytic_lnprior`, which sums `parameter.prior.logpdf(...)` over the free
parameters — **the same call ampere's own `lnprior` makes** (`log_density`,
`ampere/core/parameter.py:325`, dispatches to whichever of `logpdf`/`logpmf`
the prior object exposes). Both sides read off whatever prior object the
fixture declares, so the row is insensitive to which prior *family* of
object is used — legacy or new-infrastructure — by construction; it would
only move if `ParameterSet.lnprior`'s own summation diverged from a plain
sum of `logpdf` calls, which this item does not touch. `tolerances.analytic
= 1e-9` (`tests/conformance/protocol.py:121`) needs **no change**: not
because the tolerance happens to be wide enough, but because bit-identity
(above) means the two sides would agree to the last bit even before any
tolerance is applied.

### 8.3 Coverage

Which of ampere's common priors the new infrastructure covers, in 1.18.1:

| Family | First-class class | Via `make_distribution` | Loc/scale/shape convention |
|---|---|---|---|
| `uniform` | `Uniform(a=, b=)` | — | bounds directly, not `loc`/`scale` |
| `norm` | `Normal(mu=, sigma=)` | — | own names, not `loc`/`scale` |
| `halfnorm` | — | yes (0 shape params) | scale via `* value` (arithmetic), not a kwarg |
| `lognorm` | — | yes (`s=`) | bit-identical, checked |
| `loguniform` | — | yes (`a=, b=`) | bit-identical, checked |
| `truncnorm` | — | yes (`a=, b=`) | bit-identical, checked |
| `halfcauchy` | — | yes (0 shape params) | scale via `* value`, as `halfnorm` |
| `beta` | — | yes (`a=, b=`) | bit-identical, checked |
| `gamma` | — | yes (`a=`) | bit-identical, checked |

Only `Uniform`, `Normal` and `Logistic` are first-class in 1.18.1
(`[c for c in dir(scipy.stats) if isinstance(getattr(scipy.stats, c), type)
and issubclass(..., ContinuousDistribution)]`); every other family ampere
uses is reachable only through `make_distribution`, which — confirmed
against scipy's own "Random Variable Transition Guide"
(`docs.scipy.org/doc/scipy/tutorial/stats/rv_infrastructure.html`) —
**does not accept `loc`/`scale` as keywords at all**: "these are no longer
accepted"; a location-scale family with no other shape parameters
(`halfnorm`, `halfcauchy`) is built with zero keyword arguments and then
shifted/scaled with `+`/`*` operators, a different declaration shape from
today's `st.halfnorm(scale=0.3)`. Families with real shape parameters
(`lognorm`, `loguniform`, `truncnorm`, `beta`, `gamma`) take them as
keywords under the same names scipy already uses.

**No usable name survives `make_distribution`.** Every `make_distribution`
product — `loguniform`, `beta`, `gamma`, `truncnorm`, `halfcauchy`,
`lognorm`, all of them — is an instance of a class literally named
`CustomDistribution` (`type(obj).__name__`), with no `.dist` and no `.name`
attribute of any kind. This is the fact that answers `parameters.md` §4/§6's
question directly: `describe_prior` (`ampere/core/parameter.py:442`) reads
`prior.dist.name`, which is specific to a frozen `rv_continuous`/
`rv_discrete` object; a `make_distribution` object cannot be described
neutrally by any means available on the object itself, because the
family identity that made it is not retained anywhere ampere can read —
not a bug to work around, a design choice of the new infrastructure (a
`CustomDistribution` is deliberately anonymous; only the first-class
classes carry their own name, e.g. `type(Normal(...)).__name__ ==
"Normal"`, and even that is a class name, not scipy's family string
`"norm"` that `PriorSpec.family` and the torch/jax lowering registries
(`ampere/backends/torch/lowering.py`'s `_BUILTIN_PRIORS`, keyed on
`spec.family`) both expect).

### 8.4 The protocol

Tried directly: `Parameter("x", scipy.stats.Normal(mu=0.0, sigma=1.0))`
through `ParameterSet`.

| Operation | Needs | Result |
|---|---|---|
| `Parameter` declaration | nothing prior-specific | OK |
| `ParameterSet.lnprior` | `logpdf`/`logpmf` | **OK** — bit-identical to legacy (§8.2) |
| `default_bijection_for` / `unconstraining_bijection` | `support()` (called as a method) | **OK** — support-based, not name-based, so it does not need `describe_prior` at all |
| `ParameterSet.constrain`/`unconstrain` | the bijection above | **OK** |
| `ParameterSet.sample` | `.rvs(size=, random_state=)` | **FAILS**: `AttributeError: 'Normal' object has no attribute 'rvs'` (the new infrastructure calls it `.sample(shape, rng=)`) |
| `ParameterSet.prior_transform` | `.ppf(q)` | **FAILS**: `AttributeError: 'Normal' object has no attribute 'ppf'` (the new infrastructure calls it `.icdf(p)`) |
| `describe_prior` (hence `to_spec`, provenance, torch/jax lowering) | `prior.dist.name` | **FAILS**: `ParameterError: ... is not a frozen scipy.stats distribution ...` |

`isinstance(Normal(...), Prior)` is `False`: the `runtime_checkable` `Prior`
protocol (`ampere/core/parameter.py:293`) requires `ppf` and `support`, and
a new-infrastructure object has the second but not the first. So the
protocol as written is **not** satisfied without an adapter — it is
satisfied exactly halfway: everything that only needs `logpdf`/`logpmf`
and `support()` works (constrained-space `lnprior`, hence `log_prob`, hence
gradient-based engines that never call `prior_transform` and are given an
explicit start rather than one drawn from `ParameterSet.sample`); anything
that draws from the prior (`sample`, used by `SBIEngine`'s simulation
budget and by `sample_prior`-based initialisation) or needs nested
sampling's `prior_transform`, or needs the prior described for provenance
or lowered to another backend, fails outright, by name, with no ampere
code path currently catching it.

**A user's frozen legacy prior is unaffected either way.** Nothing in
`ampere/core/parameter.py` changed for this item; `describe_prior`,
`default_bijection_for`, `Prior`, `log_density` and the torch/jax lowering
registries all read exactly as they did before this measurement. A
`scipy.stats.norm(...)`-declared prior keeps working exactly as documented
in `parameters.md` §4/§6.

### 8.5 The recommendation

**(C) — not worth adopting, as default or as a documented option, in
1.18.1.** The gain is real and exact (§8.1–8.2: 7.2× on the six-prior
`lnprior` alone, 1.70× on the whole M2 reference `log_prob`, bit-identical
to the last bit), but the new infrastructure satisfies only half of what a
prior needs to do in ampere: constrained-space evaluation works, but
`ParameterSet.sample` (§4's own worked example, `SBIEngine`'s simulation
budget) and `prior_transform` (every nested-sampling engine) fail outright
with an `AttributeError` naming a method the new objects simply do not
have (`rvs`, `ppf`), and `describe_prior` — hence serialisation,
provenance, and both backends' lowering registries — fails because a
`make_distribution` product carries no recoverable family identity at all
(§8.3), not even for the shipped M2 study's own `default_priors()`, whose
`sample_prior` calls exercise exactly the method (`.rvs`) that breaks.
Recommending it even as an opt-in ("use the new objects if you only ever
call `log_prob`") would be recommending a prior declaration that raises an
`AttributeError` the moment a user's workflow touches nested sampling,
SBI, or a run's provenance record — none of them edge cases in ampere's own
engine surface — which is a worse default than saying so plainly.

**What would have to change before this is reconsidered:** either (a)
scipy adds `ppf`/`rvs` aliases to the new infrastructure (the transition
guide frames `icdf`/`sample` as the intended names, not a gap it plans to
close), or (b) ampere writes and maintains a small adapter — wrapping
`icdf` as `ppf` and `sample` as `rvs` is mechanical, but recovering a
`describe_prior`-usable family name for a `make_distribution` product is
not: it would have to be supplied at the call site (`make_distribution`
returns an anonymous `CustomDistribution`), which turns "declare a prior"
into "declare a prior and separately tell ampere what it is." Either is a
§4-adjacent contract change (ground rule 9: a decision-log entry plus the
conformance suite kept green) and neither is this item's to make. No
follow-up item is drafted: recommendation (C) asks for nothing to land.

**Appendix — the probe script**, run as `pixi run -e dev python w68.py`
from the repository root (not committed; ground rule 7 — the numbers above
are reproducible from this text alone):

```python
import sys, time
import numpy as np
import scipy, scipy.stats as st
sys.path[:0] = [".", "tests/backends"]

PRIOR_LIMITS = {"A": (0.5, 1.5), "B": (-5.0, 12.0), "d1": (0.0, 0.5), "d2": (0.0, 0.5)}
GP_AMPLITUDE_SCALE, GP_LENGTH_SCALE = 0.3, 0.003
ORDER = ["A", "B", "d1", "d2", "gp_amp", "gp_len"]

legacy = {n: st.uniform(lo, hi - lo) for n, (lo, hi) in PRIOR_LIMITS.items()}
legacy["gp_amp"] = st.halfnorm(scale=GP_AMPLITUDE_SCALE)
legacy["gp_len"] = st.halfnorm(scale=GP_LENGTH_SCALE)

HalfNormalMD = st.make_distribution(st.halfnorm)  # no rv_continuous shape params
new = {n: st.Uniform(a=lo, b=hi) for n, (lo, hi) in PRIOR_LIMITS.items()}
new["gp_amp"] = HalfNormalMD() * GP_AMPLITUDE_SCALE  # loc/scale: arithmetic, not kwargs
new["gp_len"] = HalfNormalMD() * GP_LENGTH_SCALE

def time_rounds(fn, *args, rounds=7, repeats=1000):
    best = float("inf")
    for _ in range(rounds):
        t0 = time.perf_counter()
        for _ in range(repeats):
            fn(*args)
        best = min(best, (time.perf_counter() - t0) / repeats)
    return best

theta = np.array([1.0, 3.0, 0.15, 0.10, 0.1, 0.001])
legacy_lnprior = lambda t: sum(legacy[n].logpdf(v) for n, v in zip(ORDER, t))
new_lnprior = lambda t: sum(new[n].logpdf(v) for n, v in zip(ORDER, t))
print(time_rounds(legacy_lnprior, theta), time_rounds(new_lnprior, theta))

# Identity, 10,000 draws per prior:
rng = np.random.default_rng(42)
for n in ORDER:
    xs = (rng.uniform(*PRIOR_LIMITS[n], 10_000) if n in PRIOR_LIMITS
          else np.abs(rng.normal(0, 3 * (GP_AMPLITUDE_SCALE if n == "gp_amp" else GP_LENGTH_SCALE), 10_000)))
    assert np.array_equal(legacy[n].logpdf(xs), new[n].logpdf(xs))

# Live M2 comparison and the protocol probe follow the same shape: build
# examples.m2_misspecification.study.build_problem("strong_smooth", size=200,
# backend="reference", likelihood="flexible"), read problem.parameters for
# the free labels, build a parallel ParameterSet from the new-infrastructure
# priors, and compare ParameterSet.lnprior on both (§8.1's table); then try
# Parameter("x", scipy.stats.Normal(mu=0.0, sigma=1.0)) through
# ParameterSet.sample/prior_transform/describe_prior to reproduce §8.4's
# three failures by name.
```

## 9. The jax scan provider on the CPU, measured (W7.10)

*W7.10, 2026-10-14, Opus. The item: "the CPU speed of the scan measured
against celerite2 at 10³–10⁶ points and recorded in `performance_memo.md`,
with the device rule chosen from that table".*

**Machine and versions.** §1's machine (Ryzen 9 6900HS, 13 GB, WSL2), the
`jax` environment from the committed lock: Python 3.13, jax/jaxlib 0.11.1,
celerite2 0.3.3, CPU only, float64. The timings below were taken at the
review (2026-10-14) on a shared machine — W7.2's torch review leg at 100 %
of one core beside the first table, another project's jobs intermittently —
so absolute numbers carry perhaps 20 % of noise; the ratios between the two
providers in the same run, and the exponents, are what the memo relies on.

**What is timed.** `tests/scaling/test_gp_scaling.py`'s problem (an
irregular Matérn-3/2 problem, ten points per length scale, so every N is the
same physical problem sampled longer): the **jitted value and gradient** of
`QuasisepGP(provider=...).log_marginal_likelihood_jax` with respect to
**both hyperparameters** (the amplitude and the length scale — what a
sampler differentiates; the second table says why that matters), best of
five, compilation excluded and reported as its own column (the first call's
wall time). Each (provider, N) ran in its own process through the harness
`~/.cache/ampere-gates/w7.10/now/memo_harness2.py`, so the peak RSS
(`ru_maxrss`) is that run's alone; the process's RSS before the first jit —
the interpreter, jax and ampere imported — is the baseline column. The
10³–10⁵ rows are also `pixi run -e jax scaling`'s
`test_the_jax_scan_provider_scales_linearly`, which prints the same table;
10⁶ lives only in the harness, because its peak memory needs a process of
its own.

| N | celerite2 (ms) | compile (s) | peak RSS (MB) | scan (ms) | compile (s) | peak RSS (MB) | scan / celerite2 | scan (µs per point) |
|---|---|---|---|---|---|---|---|---|
| 10³ | 0.37 | 0.31 | 373 | 2.14 | 1.23 | 420 | 5.8 | 2.14 |
| 10⁴ | 4.10 | 0.29 | 371 | 24.49 | 1.15 | 430 | 6.0 | 2.45 |
| 10⁵ | 27.96 | 0.56 | 414 | 241.73 | 1.56 | 522 | 8.6 | 2.42 |
| 10⁶ | 394.14 | 1.21 | 697 | 2 685.22 | 4.50 | 1 334 | 6.8 | 2.69 |

The baseline RSS was 268–291 MB in every process. The two providers'
values agree to 2e-16 relative at 10³, 2e-11 at 10⁴, 1.4e-9 at 10⁵ and
1.3e-8 at 10⁶ — the same N terms summed in a different order, the gap
growing with N and far inside `tolerances.cross_solver`.

The scaling row's own print, in one process (both providers at each size,
after the tie):

```
jax QuasisepGP providers on the CPU (value and gradient, jitted, best of 5):
       N  celerite2 ms  compile s    scan ms  compile s  scan/celerite2  scan us/pt
    1000          0.33       0.23       2.35       0.92             7.1        2.35
    3000          0.73       0.27       5.72       1.00             7.8        1.91
   10000          2.10       0.21      19.68       0.93             9.4        1.97
   30000          6.95       0.23      61.54       1.10             8.9        2.05
  100000         22.54       0.42     220.22       1.35             9.8        2.20
fitted slopes: celerite2 N**0.93, scan N**1.00

jax scan provider, the amplitude alone differentiated (value+grad, jitted):
    3000       4.94 ms      1.65 us/pt
   10000      21.81 ms      2.18 us/pt
   30000      61.53 ms      2.05 us/pt
```

**Linear, once unrolled — and once the decays carry a tangent.** The scan is
linear — 2.1–2.7 µs per point for a value and gradient from 10³ to 10⁶, the
fitted exponent 1.03 against celerite2's 1.01 — and **5.8–8.6× slower than
celerite2 at every size**, celerite2 holding 0.3–0.4 µs per point. Two
things had to be true for that, and the review found the second.

*The unroll.* It was not linear as first written. With
`lax.scan(..., unroll=1)`, the default, the forward factorisation alone cost
2.2 µs per point at 10³, 7.9 at 4×10³ and 29.7 at 1.6×10⁴, and a value and
gradient at 10⁴ did not finish in four minutes: **"quadratic in practice"**,
exactly W2.5 slice 2's measurement of tinygp. Isolated, the cost belongs to
the scan's *stacked outputs*, not to its arithmetic: a scan that carries a
2×2 state and emits nothing costs 6–22 ns a step at every N, while the same
scan emitting its state per step costs 1.1, 8.7 and 59.6 µs a step at 10³,
8×10³ and 6.4×10⁴ — linear growth in the per-step cost. Unrolling the loop by
any factor from two upwards removes the growth (the factorisation's loop
body: 0.36–0.47 µs a step at 10³ to 5.1×10⁵ with unroll 2; 0.65–0.86 at 8;
3–6 at 16–64, larger bodies costing more), and two is the fastest, so
`_quasisep._UNROLL = 2`. The compiled HLO is the same shape at unroll 1 and
2 — one fused `dynamic-update-slice` per stacked output, no explicit copy
of the output buffer — so the per-iteration O(N) cost is in how XLA's CPU
backend executes the one-step loop rather than in anything jax emits; this
memo records the measurement and the workaround, not a diagnosis of XLA.
The decision-log row of 2026-09-07 named "an XLA:CPU fix for scan output
aliasing" as what would change the balance; the unroll is a cheaper route to
the same place, and it is what a re-measurement should try first on a new
jax. Re-measured at the review with both hyperparameters traced: `unroll=1`
costs 52 µs per point at 10⁴ and 134 at 3×10⁴ against 2.5 and 2.1 with two,
so the finding stands independently of the next one.

*The tangent.* The agent's measurement of the scan was linear; the
orchestrator's harness, written to differentiate the amplitude alone with
the length scale a constant (as `tests/scaling`'s rows had always done for
celerite2), was not — and the branch's new scaling row failed on it at
N**1.85, 2.68 µs per point at 10³ growing to 120 at 10⁵, 2 217 at 10⁶
(37 minutes for one value and gradient, after a 41-minute compile). Five
variants of one standalone loop over the provider's own `factor` and
`solve_lower`, jitted, best of three (`~/.cache/ampere-gates/w7.10/now/probe_const.py`,
`probe_f.py`), located it:

| what is differentiated / traced | 10³ (µs per point) | 10⁴ | 3×10⁴ |
|---|---|---|---|
| amplitude and length scale (A) | 2.43 | 2.29 | 2.30 |
| amplitude and length scale, through the solver (E) | 2.56 | 2.32 | 2.43 |
| amplitude alone, length scale a constant (B) | 2.74 | 12.76 | 35.6 |
| amplitude alone, coordinates an argument (C) | 2.90 | 11.06 | 38.2 |
| amplitude alone, through the solver (D, the harness) | 2.93 | 13.22 | 36.1 |
| amplitude alone, length scale a traced argument (F) | — | 11.73 | 36.9 |
| amplitude alone, length scale under `stop_gradient` (G) | — | 11.48 | 36.9 |

Linear whenever the length scale is differentiated; superlinear whenever it
is not, however it is held — so neither XLA constant folding (C, F) nor the
provider's arithmetic (A) but **jax's reverse mode through a `scan` whose
per-step decays `p_n` carry no tangent**. This memo records the measurement
and the workaround, not a diagnosis of jax's partial evaluation. The
workaround is one line: `_quasisep._with_tangent` adds `0.0 × (a generator's
first element)` to the rates before the decays are formed, which changes no
value (XLA does not fold a floating-point `x × 0`; the measurement is the
proof it survived) and gives the decays a zero tangent whenever the
generators have one — whenever anything at all is differentiated through
the operation. With the tie, the amplitude-alone loop costs 2.02 µs per
point at 10⁴ and 2.27 at 3×10⁴ (`probe_k.py`), and the new scaling row
`test_the_jax_scan_provider_is_linear_with_the_length_scale_fixed` holds it
at 3×10³–3×10⁴ on every jax. The case is not exotic: a fit with the length
scale fixed and the amplitude free is an ordinary fit, and on an accelerator
the scan is the only provider.

**Memory at 10⁶.** The scan's peak RSS at 10⁶ is 1 334 MB against
celerite2's 697 and a 291 MB baseline: about 1.04 GB above baseline against
0.41, or roughly 1 kB per point against celerite2's 0.4 kB. Reverse mode through a `scan` saves the
carry of every step — a J×J state and a J-vector for the factorisation, a
J-vector for each substitution — which is O(N J²), and it is the whole of
the difference; no custom VJP was written (ruling 1: none unless a
measurement shows the autodiff one is the bottleneck, and the gap is the
loop's per-step cost, which a custom VJP's own scan would pay again).

**The device rule.** On the CPU celerite2 is the faster at every size
measured, by 5.8–8.6×, so **`provider="auto"` chooses celerite2 on the
CPU** and the scan stays available there by name — for batching (it is the
one quasiseparable route `vmap` can map) and for CI, which runs every
solver row and the conformance battery on both. **Off the CPU the rule is
not a speed choice**: celerite2's jax primitives have CPU lowerings alone
(W6.18), so on an accelerator the scan is the only provider that runs, and
`"auto"` chooses it. No accelerator number is claimed here: the cluster's
GPU rows (`tests/gpu`) check agreement and placement, not speed, and a GPU
column for this table would need `tests/scaling`'s jax rows run in a
modified `gpu_rows.sbatch`.

**What would change it.** A scan within a factor of about two of celerite2
on the CPU would make celerite2 optional as a jax dependency (the horizon
memo's "single point of failure" bullet); at six to nine times it is not,
and celerite2 stays a base dependency and the CPU default. A fused
factor-and-solve scan (one pass instead of two for the density) and a
blocked recursion (several samples per step, the loop count divided) are the
two levers left untried.

**The benchmark rows (ruling 2).** `pixi run bench`'s eight jax
quasiseparable rows on snapshots of the tree before (`e4ab6d0`) and after
the refactor, two rounds, one process per snapshot
(`~/.cache/ampere-gates/w7.10/bench_driver.py`): the realised-density row
0.84 → 0.98 ms, the value-and-gradient rows 0.33 → 0.39, 0.79 → 0.90 and
6.14 → 6.71 ms at 200, 2 000 and 20 000 points (0.82–1.17×, one resolved
round), the contract-path rows 5.02 → 5.39, 7.97 → 7.21 and 10.69 → 19.68
ms. That last ratio (1.84×) was re-timed in three further rounds and is
noise: the contract-path rows swing between 6.7 and 17 ms at 200 points
across rounds on this shared machine, and the medians of three moved
1.47 / 1.14 / 0.77× at 200 / 2 000 / 20 000 points. No regression is
resolved above the noise; the celerite2 provider's values and gradients are
bit-identical to the wrapper's, which is the property ruling 2 asked for.

## 10. The solver-by-device table (W8.7)

*W8.7, 2026-12-27, Opus. The item: every GP solver at 10³ to 10⁶ points, value
and gradient, single and `vmap` of 32, on the CPU and on an accelerator, so that
`docs/source/solvers.rst` can say which solver suits which data shape and device
from measurements.* **The CPU column is measured below. The GPU column is
pending the cluster run (§10.3); no GPU number appears here until then.**

### 10.1 What is timed

`tests/scaling/solver_table.py`; its docstring is the definition. The native log
marginal likelihood of a Matérn-3/2 kernel, and its value with the gradient, in
three parameters: amplitude, length scale and **a noise scale**. The last matters:
with the uncertainties fixed, a reduced-rank solver's sums over the data are the
same for every member of a batch, and the table would report that special case as
the method's speed. Two shapes, each held at a fixed extent while N grows: a
**spectrum** eight length scales long (`HilbertSpaceGP` m = 64,
`EquispacedFourierGP` m = 65) and a square **image** four length scales across
(24² = 576 and 25² = 625). Each cell runs in a process of its own, so its peak
memory (`ru_maxrss`, the interpreter and libraries included) is its own.

**Machine and versions.** §1's machine (12 cores visible, 13 GB, WSL2), CPU,
float64; jax 0.11.1, torch 2.13.0+cpu. **The timings are indicative only**: other
agents' sampling runs and tests shared the machine throughout (one-minute load
3.8 to 9.6 at the start of each cell). Each figure is the best of five
repeats, three at 10⁶; compilation is excluded and has its own column.

**What was dropped, and why.** No cell was allowed more than 3 GB of resident
memory, because the machine is shared; one that passed it was stopped and reads
"> 3 GB". `DenseGP` is not attempted above 10⁴ (one covariance is 80 GB at 10⁵),
and its 10⁴ cells passed the limit too. "Not batchable" is the solver's own
declaration: celerite2 has no `vmap` rule, nor has torch's `HilbertSpaceGP`. All
the dropped sizes belong to the cluster run.

**The solvers compute one number.** In every cell the exact solvers agree, across
both backends, to 1e-6 nats or better, and the approximate ones differ from them by
the truncated basis: on the spectrum by 2.3 nats (`HilbertSpaceGP`) and 2.2
(`EquispacedFourierGP`) at 10³, 19.4 and 19.0 at 10⁴, 74.2 and 73.7 at 10⁵, and
213 (`EquispacedFourierGP`) at 10⁶; on the image by 6.0 and 6.8 at 1 024. **That
error grows with N**, at first in proportion. At a fixed basis these cells
measure speed, and a fit at 10⁵ points of this process would need a finer basis,
which costs more than the table says.

### 10.2 The CPU column

Milliseconds unless marked "s".

**jax, spectrum** (jitted; one OpenBLAS thread, see below)

| N | solver | value | value + gradient | value × 32 | value + gradient × 32 | compile (s) | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|
| 10³ | `DenseGP` | 16.5 | 157 | > 3 GB | > 3 GB | 0.7 | 555 / — |
| 10³ | `QuasisepGP` (celerite2) | 0.20 | 0.39 | not batchable | not batchable | 0.7 | 378 / — |
| 10³ | `QuasisepGP` (scan) | 0.73 | 2.6 | 2.4 | 18.9 | 2.0 | 430 / 504 |
| 10³ | `HilbertSpaceGP` | 2.6 | 5.4 | 40.6 | 99.6 | 0.9 | 409 / 635 |
| 10³ | `EquispacedFourierGP` | 3.1 | 3.3 | 3.2 | 11.4 | 1.4 | 413 / 456 |
| 10⁴ | `DenseGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |
| 10⁴ | `QuasisepGP` (celerite2) | 1.7 | 4.2 | not batchable | not batchable | 0.7 | 380 / — |
| 10⁴ | `QuasisepGP` (scan) | 12.6 | 27.8 | 33.1 | 235 | 1.9 | 444 / 777 |
| 10⁴ | `HilbertSpaceGP` | 9.4 | 22.6 | 402 | 647 | 0.8 | 463 / 1779 |
| 10⁴ | `EquispacedFourierGP` | 6.7 | 8.6 | 9.6 | 20.4 | 1.0 | 446 / 591 |
| 10⁵ | `QuasisepGP` (celerite2) | 8.1 | 26.3 | not batchable | not batchable | 0.9 | 441 / — |
| 10⁵ | `QuasisepGP` (scan) | 796 | 203 | > 3 GB | > 3 GB | 1.3 | 565 / — |
| 10⁵ | `HilbertSpaceGP` | 125 | 253 | > 3 GB | > 3 GB | 1.0 | 865 / — |
| 10⁵ | `EquispacedFourierGP` | 129 | 129 | 189 | 273 | 1.3 | 595 / 1247 |
| 10⁶ | `QuasisepGP` (celerite2) | 106 | 300 | not batchable | not batchable | 1.1 | 796 / — |
| 10⁶ | `QuasisepGP` (scan) | 73.8 s | 1.99 s | > 3 GB | > 3 GB | 3.1 | 1445 / — |
| 10⁶ | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |
| 10⁶ | `EquispacedFourierGP` | 1.30 s | 1.38 s | > 3 GB | > 3 GB | 1.7 | 2259 / — |

**jax, image**

| N | solver | value | value + gradient | value × 32 | value + gradient × 32 | compile (s) | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|
| 1 024 | `DenseGP` | 24.0 | 184 | > 3 GB | > 3 GB | 0.7 | 568 / — |
| 1 024 | `HilbertSpaceGP` | 16.3 | 56.3 | 455 | 1.65 s | 0.7 | 512 / 2458 |
| 1 024 | `EquispacedFourierGP` | 5.7 | 28.4 | 334 | 1.56 s | 1.3 | 489 / 1875 |
| 10 000 | `DenseGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |
| 10 000 | `HilbertSpaceGP` | 141 | 332 | > 3 GB | > 3 GB | 0.5 | 763 / — |
| 10 000 | `EquispacedFourierGP` | 8.2 | 41.0 | 313 | 1.45 s | 1.0 | 535 / 2276 |
| 99 856 | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |
| 99 856 | `EquispacedFourierGP` | 80.4 | 161 | > 3 GB | > 3 GB | 1.0 | 796 / — |
| 1 000 000 | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |
| 1 000 000 | `EquispacedFourierGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — | — / — |

**torch, spectrum** (eager; the default thread count)

| N | solver | value | value + gradient | value × 32 | value + gradient × 32 | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|
| 10³ | `DenseGP` | 26.5 | 129 | 912 | 6.26 s | 446 / 2591 |
| 10³ | `QuasisepGP` (celerite2) | 0.83 | 1.8 | not batchable | not batchable | 325 / — |
| 10³ | `HilbertSpaceGP` | 2.0 | 3.9 | not batchable | not batchable | 333 / — |
| 10³ | `EquispacedFourierGP` | 2.1 | 5.2 | 8.2 | 21.9 | 329 / 347 |
| 10⁴ | `DenseGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 10⁴ | `QuasisepGP` (celerite2) | 3.3 | 4.8 | not batchable | not batchable | 329 / — |
| 10⁴ | `HilbertSpaceGP` | 6.4 | 42.7 | not batchable | not batchable | 385 / — |
| 10⁴ | `EquispacedFourierGP` | 11.1 | 15.8 | 15.7 | 30.9 | 344 / 372 |
| 10⁵ | `QuasisepGP` (celerite2) | 18.1 | 36.4 | not batchable | not batchable | 361 / — |
| 10⁵ | `HilbertSpaceGP` | 153 | 511 | not batchable | not batchable | 744 / — |
| 10⁵ | `EquispacedFourierGP` | 108 | 140 | 294 | 514 | 485 / 684 |
| 10⁶ | `QuasisepGP` (celerite2) | 167 | 290 | not batchable | not batchable | 661 / — |
| 10⁶ | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 10⁶ | `EquispacedFourierGP` | 789 | 1.11 s | > 3 GB | > 3 GB | 1869 / — |

**torch, image**

| N | solver | value | value + gradient | value × 32 | value + gradient × 32 | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|
| 1 024 | `DenseGP` | 49.0 | 206 | 1.06 s | 5.20 s | 452 / 2716 |
| 1 024 | `HilbertSpaceGP` | 21.9 | 88.8 | not batchable | not batchable | 394 / — |
| 1 024 | `EquispacedFourierGP` | 11.8 | 50.8 | 456 | 1.80 s | 383 / 1196 |
| 10 000 | `DenseGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 10 000 | `HilbertSpaceGP` | 108 | 468 | not batchable | not batchable | 723 / — |
| 10 000 | `EquispacedFourierGP` | 16.7 | 47.3 | 601 | 2.41 s | 390 / 1193 |
| 99 856 | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 99 856 | `EquispacedFourierGP` | 145 | 262 | 2.17 s | 8.76 s | 506 / 1970 |
| 1 000 000 | `HilbertSpaceGP` | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 1 000 000 | `EquispacedFourierGP` | 2.32 s | 3.67 s | > 3 GB | > 3 GB | 1611 / — |

What the CPU column says:

1. **On one ordered axis `QuasisepGP` on celerite2 is the fastest at every size
   and exact.** The reduced-rank solvers are for what it cannot do.
2. **For a batch of parameter vectors on one axis, `EquispacedFourierGP` is the
   fastest from 10³ points up**: 20 ms for 32 gradients at 10⁴ points against
   235 ms for the scan and about 130 ms for 32 calls of celerite2 in turn. The
   products over the data are shared by the batch and only the m × m algebra is
   repeated.
3. **On an image `EquispacedFourierGP` is faster than `HilbertSpaceGP` in every
   cell where both ran**: by 1.7 to 17 times for one evaluation, more at 10⁴
   pixels than at 10³, and by 1.1 to 1.4 times for jax's batch at 10³. It reaches
   10⁵ pixels where `HilbertSpaceGP` passes 3 GB.
4. **A batch buys nothing on the CPU for an image**: at m = 625 the cost is 32
   Cholesky factorisations, and the 32 gradients at once take 1.0 to 1.7 times as
   long as 32 in turn.

**Threads.** jaxlib calls scipy's OpenBLAS, whose default thread count slows the
small triangular solves of a gradient badly. The harness therefore sets
`OPENBLAS_NUM_THREADS=1` for its jax CPU cells unless the variable is set. The
value with its gradient, measured both ways:

| N | solver | one, all threads | one, 1 thread | × 32, all threads | × 32, 1 thread |
|---|---|---|---|---|---|
| spectrum, 10³ | `DenseGP` | 396 | 157 | > 3 GB | > 3 GB |
| spectrum, 10³ | `QuasisepGP` (celerite2) | 0.38 | 0.39 | not batchable | not batchable |
| spectrum, 10³ | `QuasisepGP` (scan) | 2.4 | 2.6 | 17.7 | 18.9 |
| spectrum, 10³ | `HilbertSpaceGP` | 29.8 | 5.4 | 407 | 99.6 |
| spectrum, 10³ | `EquispacedFourierGP` | 10.1 | 3.3 | 355 | 11.4 |
| spectrum, 10⁴ | `QuasisepGP` (celerite2) | 3.1 | 4.2 | not batchable | not batchable |
| spectrum, 10⁴ | `QuasisepGP` (scan) | 21.8 | 27.8 | 210 | 235 |
| spectrum, 10⁴ | `HilbertSpaceGP` | 53.6 | 22.6 | 804 | 647 |
| spectrum, 10⁴ | `EquispacedFourierGP` | 29.7 | 8.6 | 368 | 20.4 |
| spectrum, 10⁵ | `QuasisepGP` (celerite2) | 28.5 | 26.3 | not batchable | not batchable |
| spectrum, 10⁵ | `QuasisepGP` (scan) | 189 | 203 | > 3 GB | > 3 GB |
| spectrum, 10⁵ | `HilbertSpaceGP` | 275 | 253 | > 3 GB | > 3 GB |
| spectrum, 10⁵ | `EquispacedFourierGP` | 123 | 129 | 624 | 273 |
| spectrum, 10⁶ | `QuasisepGP` (celerite2) | 397 | 300 | not batchable | not batchable |
| spectrum, 10⁶ | `QuasisepGP` (scan) | 3.39 s | 1.99 s | > 3 GB | > 3 GB |
| spectrum, 10⁶ | `EquispacedFourierGP` | 1.66 s | 1.38 s | > 3 GB | > 3 GB |
| image, 10³ | `DenseGP` | 444 | 184 | > 3 GB | > 3 GB |
| image, 10³ | `HilbertSpaceGP` | 108 | 56.3 | 1.52 s | 1.65 s |
| image, 10³ | `EquispacedFourierGP` | 79.0 | 28.4 | 1.23 s | 1.56 s |
| image, 10⁴ | `HilbertSpaceGP` | 630 | 332 | > 3 GB | > 3 GB |
| image, 10⁴ | `EquispacedFourierGP` | 97.7 | 41.0 | 1.65 s | 1.45 s |
| image, 10⁵ | `EquispacedFourierGP` | 291 | 161 | > 3 GB | > 3 GB |

A fit on the jax CPU backend with a reduced-rank solver is worth starting with
`OPENBLAS_NUM_THREADS=1`.

**One defect of another solver, seen here and not fixed.** jax's
`QuasisepGP(provider="scan")` is linear in N for the value with its gradient,
which is what §9 measured, but on the CPU the **value alone** grows as N²: 0.8 s
at 10⁵ and 74 s at 10⁶, against 0.2 s and 2.0 s with the gradient. The cause was
not looked for. It does not touch `provider="auto"`, which picks celerite2 on the
CPU.

### 10.2a Both assemblies of `EquispacedFourierGP` (W8.37)

*W8.37, 2026-12-28, Opus.* §10.2 is W8.7's measurement, when the solver had the direct
sums alone. This is the whole table again at 10³ to 10⁶ points with its non-uniform FFT
beside them (`finufft` 2.6.0, `jax-finufft` 1.4.0, one thread a transform), on the
same machine and the same shared, noisy terms: **indicative only**, one-minute load 3.7
to 9.7. `OMP_NUM_THREADS` was 4. Milliseconds unless marked "s"; the best of five. The
`EquispacedFourierGP` rows come from a second run, after the change to one thread
described below, and torch's `QuasisepGP` rows at 10⁴ and 10⁵ were repeated because
another job had disturbed them (19 ms and 1.30 s for the gradient in the first run).

**jax, spectrum**

| N | solver | assembly | value | value + gradient | value × 32 | value + gradient × 32 | compile, one / 32 (s) | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|---|
| 10³ | `DenseGP` | — | 10.5 | 93.0 | > 3 GB | > 3 GB | 0.4 / — | 566 / — |
| 10³ | `QuasisepGP` (celerite2) | — | 0.21 | 0.32 | not batchable | not batchable | 0.5 / — | 369 / — |
| 10³ | `QuasisepGP` (scan) | — | 0.63 | 2.2 | 2.5 | 18.0 | 2.0 / 2.9 | 414 / 491 |
| 10³ | `HilbertSpaceGP` | — | 3.1 | 7.6 | 46.4 | 110 | 1.0 / 1.2 | 395 / 632 |
| 10³ | `EquispacedFourierGP` | direct | 2.1 | 2.5 | 2.8 | 9.4 | 1.1 / 1.1 | 403 / 448 |
| 10³ | `EquispacedFourierGP` | nufft | 0.53 | 1.3 | 4.9 | 16.6 | 1.1 / 1.2 | 410 / 450 |
| 10⁴ | `DenseGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — | — / — |
| 10⁴ | `QuasisepGP` (celerite2) | — | 0.77 | 2.3 | not batchable | not batchable | 0.4 / — | 369 / — |
| 10⁴ | `QuasisepGP` (scan) | — | 13.2 | 23.8 | 27.5 | 221 | 2.0 / 2.7 | 427 / 770 |
| 10⁴ | `HilbertSpaceGP` | — | 13.5 | 22.1 | 512 | 994 | 1.1 / 1.3 | 452 / 1800 |
| 10⁴ | `EquispacedFourierGP` | direct | 5.6 | 7.0 | 10.9 | 21.7 | 0.8 / 0.8 | 438 / 583 |
| 10⁴ | `EquispacedFourierGP` | nufft | 1.1 | 2.0 | 23.2 | 44.2 | 0.8 / 0.9 | 410 / 477 |
| 10⁵ | `QuasisepGP` (celerite2) | — | 10.1 | 29.6 | not batchable | not batchable | 1.2 / — | 434 / — |
| 10⁵ | `QuasisepGP` (scan) | — | 973 | 258 | > 3 GB | > 3 GB | 1.5 / — | 549 / — |
| 10⁵ | `HilbertSpaceGP` | — | 115 | 251 | > 3 GB | > 3 GB | 0.9 / — | 856 / — |
| 10⁵ | `EquispacedFourierGP` | direct | 86.0 | 95.0 | 135 | 200 | 1.0 / 1.0 | 592 / 1314 |
| 10⁵ | `EquispacedFourierGP` | nufft | 7.5 | 14.9 | 254 | 581 | 1.1 / 0.9 | 457 / 909 |
| 10⁶ | `EquispacedFourierGP` | direct | 1.41 s | 1.58 s | > 3 GB | > 3 GB | 2.7 / — | 2246 / — |
| 10⁶ | `EquispacedFourierGP` | nufft | 78.2 | 143 | > 3 GB | > 3 GB | 2.0 / — | 1017 / — |

**jax, image**

| N | solver | assembly | value | value + gradient | value × 32 | value + gradient × 32 | compile, one / 32 (s) | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|---|
| 1 024 | `DenseGP` | — | 19.7 | 167 | > 3 GB | > 3 GB | 0.6 / — | 580 / — |
| 1 024 | `HilbertSpaceGP` | — | 24.0 | 71.4 | 613 | 2.04 s | 0.8 / 0.7 | 515 / 2325 |
| 1 024 | `EquispacedFourierGP` | direct | 7.1 | 31.7 | 284 | 1.35 s | 1.4 / 2.1 | 473 / 2050 |
| 1 024 | `EquispacedFourierGP` | nufft | 5.8 | 31.5 | 260 | 1.29 s | 1.2 / 1.1 | 479 / 2124 |
| 10 000 | `DenseGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — | — / — |
| 10 000 | `HilbertSpaceGP` | — | 208 | 485 | > 3 GB | > 3 GB | 0.6 / — | 757 / — |
| 10 000 | `EquispacedFourierGP` | direct | 10.4 | 54.8 | 317 | 1.28 s | 1.4 / 1.1 | 559 / 2334 |
| 10 000 | `EquispacedFourierGP` | nufft | 6.8 | 29.4 | 274 | 1.18 s | 0.8 / 0.7 | 478 / 1873 |
| 99 856 | `HilbertSpaceGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — | — / — |
| 99 856 | `EquispacedFourierGP` | direct | 106 | 205 | > 3 GB | > 3 GB | 1.4 / — | 900 / — |
| 99 856 | `EquispacedFourierGP` | nufft | 31.8 | 83.6 | 691 | 2.90 s | 1.3 / 0.8 | 535 / 2088 |
| 10⁶ | `EquispacedFourierGP` | direct | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — | — / — |
| 10⁶ | `EquispacedFourierGP` | nufft | 365 | 732 | > 3 GB | > 3 GB | 2.4 / — | 1010 / — |

**torch, spectrum**

| N | solver | assembly | value | value + gradient | value × 32 | value + gradient × 32 | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|
| 10³ | `DenseGP` | — | 32.4 | 119 | 955 | 6.51 s | 444 / 2576 |
| 10³ | `QuasisepGP` (celerite2) | — | 0.84 | 1.6 | not batchable | not batchable | 329 / — |
| 10³ | `HilbertSpaceGP` | — | 0.99 | 2.7 | not batchable | not batchable | 334 / — |
| 10³ | `EquispacedFourierGP` | direct | 1.5 | 3.5 | 5.0 | 17.2 | 332 / 348 |
| 10³ | `EquispacedFourierGP` | nufft | 3.1 | 5.9 | 12.4 | 26.2 | 334 / 349 |
| 10⁴ | `DenseGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 10⁴ | `QuasisepGP` (celerite2) | — | 1.4 | 2.9 | not batchable | not batchable | 331 / — |
| 10⁴ | `HilbertSpaceGP` | — | 6.8 | 38.0 | not batchable | not batchable | 386 / — |
| 10⁴ | `EquispacedFourierGP` | direct | 14.1 | 17.2 | 18.0 | 26.8 | 346 / 373 |
| 10⁴ | `EquispacedFourierGP` | nufft | 2.5 | 5.4 | 31.6 | 68.2 | 335 / 372 |
| 10⁵ | `QuasisepGP` (celerite2) | — | 11.7 | 18.8 | not batchable | not batchable | 364 / — |
| 10⁵ | `HilbertSpaceGP` | — | 159 | 485 | not batchable | not batchable | 741 / — |
| 10⁵ | `EquispacedFourierGP` | direct | 77.1 | 107 | 222 | 402 | 486 / 685 |
| 10⁵ | `EquispacedFourierGP` | nufft | 12.8 | 22.5 | 277 | 586 | 347 / 613 |
| 10⁶ | `EquispacedFourierGP` | direct | 2.58 s | 2.33 s | > 3 GB | > 3 GB | 1871 / — |
| 10⁶ | `EquispacedFourierGP` | nufft | 208 | 358 | 4.62 s | 10.3 s | 465 / 2610 |

**torch, image**

| N | solver | assembly | value | value + gradient | value × 32 | value + gradient × 32 | peak RSS, one / 32 (MB) |
|---|---|---|---|---|---|---|---|
| 1 024 | `DenseGP` | — | 43.5 | 155 | 1.11 s | 7.60 s | 458 / 2670 |
| 1 024 | `HilbertSpaceGP` | — | 21.7 | 157 | not batchable | not batchable | 397 / — |
| 1 024 | `EquispacedFourierGP` | direct | 7.6 | 37.7 | 383 | 2.02 s | 384 / 1195 |
| 1 024 | `EquispacedFourierGP` | nufft | 19.0 | 66.5 | 546 | 1.99 s | 376 / 1125 |
| 10 000 | `DenseGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 10 000 | `HilbertSpaceGP` | — | 143 | 607 | not batchable | not batchable | 720 / — |
| 10 000 | `EquispacedFourierGP` | direct | 24.5 | 87.1 | 722 | 2.01 s | 401 / 1185 |
| 10 000 | `EquispacedFourierGP` | nufft | 14.6 | 55.6 | 438 | 1.59 s | 382 / 1151 |
| 99 856 | `HilbertSpaceGP` | — | > 3 GB | > 3 GB | > 3 GB | > 3 GB | — / — |
| 99 856 | `EquispacedFourierGP` | direct | 235 | 376 | 3.17 s | 7.22 s | 507 / 1919 |
| 99 856 | `EquispacedFourierGP` | nufft | 57.1 | 124 | 1.48 s | 4.00 s | 388 / 1291 |
| 10⁶ | `EquispacedFourierGP` | direct | 3.31 s | 5.34 s | > 3 GB | > 3 GB | 1585 / — |
| 10⁶ | `EquispacedFourierGP` | nufft | 366 | 728 | 10.0 s | 31.7 s | 496 / 3019 |

The rows at 10⁶ are a third run, the same day, of this solver alone, at a load of 4 to 7;
§10.2 has the others at that size. The million-pixel image is 1000 × 1000.

**reference** (numpy; it has no gradient and no batch), from the same data, load 7 to 8:

| N | assembly | spectrum: value | peak RSS (MB) | image: value | peak RSS (MB) |
|---|---|---|---|---|---|
| 10³ | direct | 11.9 | 116 | 37.0 | 136 |
| 10³ | nufft | 1.4 | 116 | 41.0 | 139 |
| 10⁴ | direct | 98.6 | 162 | 144 | 141 |
| 10⁴ | nufft | 2.7 | 117 | 47.7 | 140 |
| 10⁵ | direct | 914 | 609 | 913 | 408 |
| 10⁵ | nufft | 19.3 | 124 | 86.5 | 145 |
| 10⁶ | direct | > 3 GB | > 3 GB | 8.37 s | 2806 |
| 10⁶ | nufft | 249 | 215 | 582 | 218 |

What it says:

1. **One evaluation: the transform wins from 10⁴ points up in every cell**, by 1.6 to
   3.5 times for a gradient at 10⁴, 2.5 to 6.4 at 10⁵ and 6.5 to 11 at 10⁶, where its
   memory is also a half to a quarter of the direct sums'. At 10³ it wins or is level on
   jax and loses on torch, whose eager wrapper has more overhead. That is what
   `ASSEMBLY_THRESHOLD = 10 000` rests on, provisionally.
2. **A batch of 32 on one axis: the direct sums win everywhere**, by 1.5 to 2.9 times
   for a gradient. One matrix product serves the batch, where the transform spreads
   every member's strengths separately. The rule counts points and cannot see a
   `vmap`, so `solvers.rst` tells the reader to ask for `assembly="direct"`.
3. **A batch of 32 on an image: the transform is level at 10³ and ahead from 10⁴** for a
   gradient, and jax's fits in 3 GB at 10⁵, where the direct sums' does not.

**Threads: one, by default.** The first run left the count to the library. On this machine,
with other jobs running and `OMP_NUM_THREADS` unset, a type-1 transform of 10³ points
then took 28 ms instead of 0.25, and one of 10⁴ in two dimensions 432 ms instead of
2.2: twelve OpenMP threads waiting for one another. With `OMP_NUM_THREADS=4` one
transform of 10⁶ points took 17 ms (one axis) and 54 ms (two) on four threads against
50 and 127 on one, which is what the default gives up. `nufft_threads=` and
`AMPERE_NUFFT_THREADS` ask for more (`likelihoods.md` §7).

### 10.3 The GPU column: pending the cluster run

**Not measured.** This machine has no usable accelerator. The rows are
`tests/gpu/test_solver_table.py`, one per cell, which skip without one and print
both backends' tables at the end of the job's log. With the branch or tag pushed,
from a checkout that has `scripts/cluster/config.yaml`:

```sh
scripts/cluster/run.sh nufft                     # once: the CUDA libraries (W8.37)
scripts/cluster/run.sh submit <tag-or-commit>
scripts/cluster/run.sh fetch <tag-or-commit>
```

The job runs the whole of `tests/gpu`, these rows included; its time limit is now
three hours. `EquispacedFourierGP`'s transform rows skip, by name, without
`cufinufft` (torch) and a CUDA build of `jax-finufft` (jax), which `run.sh nufft`
installs; `tests/gpu/test_fourier_assembly.py` checks their numbers against the CPU.
`ASSEMBLY_THRESHOLD` is to be set again from this column. There is no torch `QuasisepGP` row, because it is CPU-only,
and no batched torch `HilbertSpaceGP`. When the log is back, paste its two tables
here and write the accelerator paragraph of `docs/source/solvers.rst` §4.

| Device | jax | torch |
|---|---|---|
| CPU | §10.2, §10.2a | §10.2, §10.2a |
| GPU | **pending the cluster run** | **pending the cluster run** |

## Appendix A. The harness

The profiling loop, run as `pixi run -e <env> python prof.py <load> <backend>
[n] [pixels] [--realised] [--build]` from the repository root:

```python
import cProfile, io, pstats, sys, time
sys.path[:0] = [".", "tests/backends"]          # examples/, interferometry_fixtures
import numpy as np

def build(load, backend, pixels=None):
    if load == "m2":
        from examples.m2_misspecification import study
        return study.build_problem("strong_smooth", size=200, backend=backend,
                                   likelihood="flexible")
    if load == "itf":
        from examples.interferometry import study
        return study.build_problem(backend, "flexible")
    from examples.image import study
    solver = None if backend == "reference" else study._backend_module(backend).DenseGP()
    return study.build_problem(backend, "flexible",
                               pixels=pixels or study.SMALL_PIXELS, solver=solver)

problem = build(load, backend, pixels)
rng = np.random.default_rng(1)
draws = [problem.sample_prior(rng) for _ in range(n)]
problem.log_prob(draws[0])                       # warm-up
profiler = cProfile.Profile()
profiler.enable(); values = [problem.log_prob(d) for d in draws]; profiler.disable()
pstats.Stats(profiler).strip_dirs().sort_stats("cumulative").print_stats(40)
# --realised: theta = problem.unconstrain(d); torch: backward() on
# realise(problem).log_prob_unconstrained(tensor); jax: jit(value_and_grad(...)).
```

(The image study's flexible arm defaults its solver to `ampere.core.DenseGP`,
which a native torch or jax problem refuses as a foreign part; the harness
passes the backend's own `DenseGP`. Recorded as an out-of-scope finding in
the W5.17 report.)
