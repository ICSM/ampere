# The design intake of 24 December 2026: the notes, prototypes and reading list against the code, and where each piece sits in the plan

*Drafted 2026-12-24 by Fable at Peter's request, reading the folder
`ampere-design-intake` (design notes, prototype scripts and a reading list
collected from Peter's chats; its `README.md` and `CROSSWALK.md` are the
index) against the merged code at `519ceaa` (master = origin/master — the
commit the crosswalk was written against, so nothing has moved under it) and
against `DEVELOPMENT_PLAN.md` §5–§7 and `WORK_ITEMS.md`'s ruled Phase 8. The
folder is not in the repository and is not copied into it; this memo quotes
what it needs. As first written nothing here changed a ruled item, `WORK_ITEMS.md` or the
plan; after Peter's rulings of 2026-12-24 the branch applies them there
(§5 says what was lifted), and no frozen contract is touched — §6 lists the decisions and §5 drafts the texts for
Peter to lift once ruled. ENFR and CF-NPE are ruled
(`amortised_evidence_memo.md`, D1–D13) and are not reopened.*

*Written in two parts on the same day. Part 1 (findings 1–3, 6 and 7) was
read by Peter before part 2 (findings 4, 5 and 8–11, and the reading list)
was added; §2.1a was added between them when the folder gained the October
prototypes. Decisions D1–D8 are part 1's and D9–D16 part 2's.*

## 0. The short answer

**Worth taking now.** (1) The October result that an emulator whose error
is a quarter of the per-pixel noise still moves the posterior by 1.5σ, and
that carrying the error as a few correlated modes *on the model's own
output* restores calibration — **by widening the posterior, not by
removing the shift** (rerun here, §2.1a) — belongs in W8.3's question list
before the memo is written. A diagonal error term, fitted here for the
first time on the same stars, does not restore it. The modes fit ampere
more cheaply than the crosswalk supposes: modes with N(0, 1) coefficients are parameters of the emulated
model, they pass through every dataset's instrument chain, and so they are
shared across datasets with no contract change. (2) `saturated_bounds` does
misfire on a log-uniform box, it reproduces on `519ceaa`, and it is worse
than a false warning: the same flag silently changes an ensemble engine's
default start. The fix is four lines and already exists in the same file —
the minimiser's own coordinates switch to the logarithm for such a box and
the check does not. (3) The saved-state idea needs no schema change: a
model channel that no dataset observes is accepted, evaluated, written to
the training set and read back today (run on `519ceaa`, §2.5).

**Worth taking as measured input, not as a conclusion.** The three
emulator studies do not pick an architecture; read together they say the
*library's sampling* picks it, and all three are toys (3–5 parameters,
two CPU cores, MAP-plus-Laplace posteriors, 6–16 stars). The December
separable network is one more row for W8.3's table: it was never compared
with PCA, and its 0.009 dex is ten times the error the October study
showed to be too large at S/N 100.

**Already covered or already decided.** Mismatched training grids are
refused by the training-set writer by design (`results.md` §11), and the
refusal's own message gives the route — one set per grid. The recommendation
is to keep it. Noise-free channel outputs are already stored. ENFR and
CF-NPE are ruled.

**From part 2.** The three exact GP solver additions are sound — both of
the note's identities reproduce here against a dense Cholesky, and the
third, which the folder had not checked, does too — and none belongs in
Phase 8. The first two (proportional-noise whitening; a semiseparable
route for joint channels on any 1-D sampling) lift limits
`likelihoods.md` §15 records by name and reuse the quasiseparable
recursions unchanged; they are Phase 9's, and the second is also the
noise-side answer to finding 1's cross-dataset question. The third (an
exact Kronecker solver) is the IFU cube's solve, with one caveat the note
states and the crosswalk does not carry: it is exact only for *separable*
noise, which a per-pixel variance map is not. A stored noise-free
prediction per draw is a real gap and a small item. The run viewer is
better outside the package. "Fit native pixels" is a docs paragraph. Of
the four unassessed papers, two are reading for Phase 9's drafting, one is
a small diagnostics idea, and one does not bear on ampere.

**Not worth taking.** The retrieval-augmented plans of June (overtaken; one
row survives as a no-training baseline), and any reading of the PoC rankings
as a verdict on neural fields at GPU budgets.

**Two things the notes do not say and the plan should know.** The
December note measures the separable network against "the PHOENIX
prototype's own error figures", but the twin's emulator has two known
defects (handoff, 2026-12-07: a log g length scale at the optimiser's
bound, and a flux constant ten times too large), so the baseline is not
yet a fair one. And the D6 hook's "fidelity column" in the shared bank is
only usable when the fidelities share a grid — under §11 a fidelity on a
different grid is a different file.

## 1. What was read, and how far each piece can be trusted

| Piece | What it is | Evidence class |
| --- | --- | --- |
| `supporting/emulator-poc-1-spectral-emulators.md` (28 Oct) | Four emulators of a toy dusty-star spectrum, three instruments, parameter recovery | **Toy.** 4 parameters, 4,000 runs, 16 stars (6 for the neural field and for the hybrid with modes), MAP + Laplace, fits started at the exact optimum. Written for another project: its `AC-*` identifiers and "Document 5" mean nothing here. Code, weights and results arrived in the folder's update of 24 December (`code/emulator_poc/`): the saved `e3.json` reproduces the note's E3 tables exactly, and **the emulator-error test was rerun here** (§2.1a) |
| `supporting/emulator-poc-2-grid-free.md` (28 Oct) | Four emulators on per-spectrum grids, multi-epoch fits | **Toy.** 5 parameters, 3,000 spectra, 12 stars (8, 1, 1 for the slower emulators). Code and results now in `code/emulator_poc2/`: the saved `t3.json` reproduces the note's T3 table (read here); **not rerun**, and the one-star grid-field row was entered by hand from a log, as its README says |
| `for-ampere/separable-emulators-and-sbi.md` (17 Dec) | The separable coordinate network proposed as W8.4's decoder | A proposal plus three **toy** runs (3 parameters, one seed, noiseless training, no tuning). The folder's `RESULTS.md` reports the scripts rerun to the recorded numbers; I read the scripts and did not rerun them |
| `for-ampere/ti-sbi-and-saved-state.md` (24 Dec) | "Save the physical state between simulator stages" | An argument, untested. The paper (arXiv:2612.37245) postdates what I can check and I have not read it |
| `supporting/retrieval-emulation-digest.md` | Digest of the June plans | Pre-v2; nothing tested |
| `code/saturated_bounds_loguniform.py` | Reproduction of finding 6 | **Rerun here on `519ceaa`** (dev environment): the crosswalk's table to the row |

Master has not moved since the crosswalk was written, so no crosswalk
claim is stale for that reason.

## 2. Claims against the code

### 2.1 Finding 1 — emulator error as correlated modes: **confirmed as stated; the open question has a cheaper answer than asked**

| Claim | Against the repository |
| --- | --- |
| W8.3 names a `FractionalModelNoise` term or a GP component with a fitted amplitude, and takes W8.16's Student-t route for an estimated residual covariance | **Confirmed** — `WORK_ITEMS.md:4438` (the item), the error-model clause and the D6 hook in its text; `WORK_ITEMS.md:4748` (W8.16's `family="student_t"`) |
| The December note proposes a coordinate-dependent amplitude and does not mention the October result | **Confirmed** — its "Emulator error as a noise component" names held-out residuals "entering as `FractionalModelNoise` or a GP amplitude" and a branch ensemble; the modes are nowhere in it |
| `FractionalModelNoise` exists | **Confirmed**, and it is **diagonal**: `ampere/backends/reference/noise.py:109`, a subclass of `IndependentNoise` (`likelihoods.md` §5, line 605). A per-pixel variance proportional to the prediction |
| "Can one set of coefficients be shared across datasets, or does each dataset's noise model get its own?" | **Both exist, and they are different objects.** A *noise component* belongs to a dataset's likelihood; correlation across datasets needs a joint group (`JointGaussianProcessNoise(kernel, solver, datasets=…, coupling=…)`, `likelihoods.md:1705`) with §15's limits (the subject of findings 4–5). But the October modes were added **to the native spectrum, before the instruments** — in ampere that is not a noise component at all. It is K parameters with `norm(0, 1)` priors and a fixed basis held as a buffer on the emulated model; every dataset's chain reads the perturbed channel, so the sharing the experiment tested is what a model parameter does by construction. No §4 change |
| The diagonal route fails | **Not measured by the study — measured here** (§2.1a): a per-pixel emulator variance added in quadrature leaves the fits miscalibrated. The study still never ran a GP component per dataset, which is ampere's own answer, and the toy's code has no GP likelihood to run it with |
| (Crosswalk, as updated) "The modes do not remove the shift… calibration comes from the wider posterior" | **Confirmed** by the saved results and by the rerun here |

What the study does establish, as a toy result: per-pixel error well under
the noise is not an acceptance criterion; posterior widths give no warning
(σ ratios 0.93–1.07); 16 modes restored calibration for the PCA emulator
(rms z 0.7–1.0, posteriors 1.4–3× wider) and did not for the line-list
hybrid (rms z up to 1.8 on 6 stars).

### 2.1a The emulator-error test, rerun and extended (added 2026-12-24, after the folder's update)

`code/emulator_error_rerun/run.py` was run here on a copy outside the
repository (the jax pixi environment — jax 0.11.1, equinox 0.13.8 — about
11 minutes); the recomputed error modes match the saved ones to 2 × 10⁻¹⁰.
Then one script of mine (Appendix A.3) fitted the same 16 stars with the
error models the study left out. All with the saved PCA+MLP "box"
emulator; four values are Teff, log τ₁₀, Tdust, log Z; shifts and widths
are in units of the exact-simulator fit's σ.

| Fit (original 16 stars, this machine) | rms z against truth | Median shift from the exact fit | Median width / exact |
| --- | --- | --- | --- |
| Exact simulator | 1.00, 1.11, 0.92, 1.04 | — | 1 |
| Emulator, no error model | 2.02, 1.33, 1.40, 3.00 | 1.64, 0.48, 0.56, 1.79 | 1.01, 0.99, 0.98, 1.00 |
| **+ diagonal variance** (held-out residual rms per observed pixel, in quadrature) | 1.57, 1.25, 1.31, 2.44 | 1.35, 0.37, 0.54, 1.70 | 1.13, 1.04, 1.03, 1.15 |
| + 4 modes | 1.29, 1.11, 1.05, 1.40 | 1.23, 0.36, 0.44, 1.46 | 1.36, 1.09, 1.10, 1.97 |
| + 16 modes (the study's) | 0.74, 0.91, 0.77, 0.86 | 1.27, 0.44, 0.34, 0.98 | 2.25, 1.34, 1.37, 3.02 |
| + 64 modes | 0.65, 0.91, 0.74, 0.81 | 1.01, 0.40, 0.33, 1.04 | 2.31, 1.37, 1.44, 3.10 |

On the 16 new stars of the folder's script (this machine): exact 0.91,
1.74, 1.51, 0.99; emulator 1.43, 1.56, 1.48, 1.87 with median shifts 1.02,
0.36, 0.31, 1.90; with 16 modes 0.61, 1.31, 1.26, 0.49, shifts 0.85, 0.40,
0.36, 1.26, widths 2.22, 1.20, 1.18, 2.88.

What this adds to the note and the crosswalk:

- **The diagonal term is now measured, and it fails.** It widens the
  posterior by 3–15 % and leaves Teff and log Z at rms z of 1.6 and 2.4.
  This is the `FractionalModelNoise`-shaped route of W8.3's text (a
  per-pixel variance), on one toy.
- **The modes buy honesty, not accuracy.** With 16 or 64 modes the best
  fit still sits about 1σ (of the exact fit) from the exact answer in Teff
  and log Z; calibration returns because the posterior is 2–3× wider. An
  acceptance rule of "shift below 0.3σ" is therefore a rule about the
  *emulator*, which the error model cannot meet for it — the two
  quantities need separate lines (H1, reworded below).
- **The modes over-cover the parameters they protect.** rms z of
  0.74 and 0.86 in Teff and log Z on the original stars (16 modes; 0.65
  and 0.81 with 64) and 0.61 and 0.49 on the new ones, against a standard
  error of about 0.18 at 16 stars: over-coverage is clear on the new stars
  and weak on the original ones. K
  unit-variance modes estimated from 500 spectra are a blunt prior; a
  fitted amplitude on them, or D6's finite-sample correction, is the
  obvious refinement and is untested.
- **K saturates, and says where the error lives.** 4 modes hold 45 % of
  the held-out residual variance, 16 hold 90 %, 64 hold all of it to three
  figures — the emulator has 64 PCA coefficients, so its error is, almost
  entirely, *error in its own coefficients*. For a basis-plus-head
  emulator the error modes need no separate estimate: they are the basis,
  and the "N(0, 1) coefficients" are the head's predictive covariance over
  the weights. A GP head — the PHOENIX twin's — supplies that covariance
  per θ for free. This joins two of W8.3's listed sources ("a GP
  emulator's posterior variance", "a held-out residual model") into one
  mechanism, and it is the form D2's probe should test first.
- **The toy's own reproducibility is about 0.3σ.** Three runs of the same
  16 stars (the saved October results, the folder's rerun, this one) give
  median Teff shifts of 1.51, 1.47 and 1.64 and log Z shifts of 1.44, 1.52
  and 1.79 for the same emulator; the exact fits' rms z move by up to 0.1.
  The fits stop at a fixed iteration count or a loose gradient norm
  (`inference.py`'s `fit`), and library versions differ. Every conclusion
  above survives that; a 0.3σ acceptance threshold measured this way would
  not. ampere's probe must use converged fits (or samples).
- **The effect is smaller on new stars** (rms z 1.4–1.9 against 2.0–3.0),
  and there the dust parameters are overdispersed even with the exact
  simulator (1.5–1.7): the Laplace approximation, as the note itself
  suspects, sets a noise floor on what 16 stars can show.

### 2.2 Finding 2 — the architecture depends on the library's sampling: **confirmed as a reading of the three notes; four corrections to the December note's picture of ampere**

The crosswalk's table reproduces the notes' numbers correctly (PoC 1 E1:
0.0009 dex for PCA+MLP against 0.0111 for the plain field; PoC 2 T1:
0.0066 / 0.0021 / 0.0010 dex on narrow lines with the undersampled
library; December: 0.009 dex). The December scripts contain no PCA or SVD
baseline (searched), so "not compared with PCA" is exact.

The December note's "What ampere does today" table, checked:

| Its claim | Against the repository |
| --- | --- |
| PHOENIX twin: PCA of log spectra, a GP per weight, grids of 582 and 387 points, log-log interpolation to other grids | **Confirmed** — `examples/phoenix_star/emulator.py:20–26` |
| Its error: 7.9 % at nodes, 14 % leave-one-out at a corner, 2.0 % in the RVS window | **Confirmed as recorded** (`emulator.py:53–58`) — **but the artefact is known to be defective** (handoff, 2026-12-07: the first component's log g length scale sits at the optimiser's lower bound, which the leave-one-out cannot see; `FNU_FACTOR = 3.34e5` at `emulator.py:112` should be `3.34e4`). "Adopt only if it beats PCA plus GP on that problem" is a low bar until the twin is fixed |
| The plan says emulators may be coordinate-conditioned, "neural-operator style", and shares operator branch networks with embeddings | **Confirmed** — `DEVELOPMENT_PLAN.md:1086–1090` (horizon (c)) and `:1373–1374` (§6) |
| Value and gradient of a 20,000-point GP likelihood in 4.7 ms on jax | **Confirmed** — `README.md:26–27` |
| The memo file is not yet in the repository | **Confirmed** — no `docs/design/emulator_memo.md` |
| The encoding has `layout="flat"`, `"set"` and `"transformer"` | **Corrected.** The encoding contract's layouts are `"set"` and `"flat"` (`encoding.md:76–77`, `:238`); `"transformer"` is an *embedding network* over the `"set"` layout (`ampere/inference/_sbi.py:351–358`), not a third layout |
| "The model's output grid is fixed at composition by requirements negotiation", so "the PHOENIX prototype's fixed grid cannot" take part | **Half right, and it matters.** The twin *does* answer on any requested grid — by interpolating its fixed-grid output (`emulator.py:25`). What a fixed grid cannot do is answer *without an interpolation error set by its native sampling*. PoC 1 and PoC 2 measured that error as negligible when the native grid resolves the features (0.0007 dex; 1–2 × 10⁻⁵ dex) and dominant when it does not. So "answers on any sampling" is a property two designs can have; W8.3's text (`WORK_ITEMS.md:4438`) reads as though only a coordinate decoder has it |
| "Cost per likelihood call is small" for the separable network | **Unmeasured.** Plausible for this form (a cached K × N basis and one branch pass), but no fit was run with it; PoC 2's generic coordinate fields took 15–23 minutes per fit on CPU against 15–30 s for PCA |
| W5.10 left grid and instrument settings open for `ObservationContext` | **Confirmed** in part 2 (§2.11) |
| Coordinate networks vary 50–200 % between seeds (from arXiv:2612.24439) | **Unverified** — the paper postdates what I can check, and the December runs used one seed |

### 2.3 Finding 3 — mismatched banks are refused: **confirmed, with two additions**

- **The refusal.** `ampere/results/training.py:36–40` states the design
  ("the coordinate arrays are stored once for the whole set… which this
  writer therefore *enforces*"); `_check_slot` (`:281–304`) refuses a sample
  on a different grid from the first and says **"Write one set per grid"**
  (`:303`); `_check_coordinates` (`:1396–1406`) refuses an appended batch on
  another grid. `results.md` §11 is the contract; the test module's docstring
  names the property. Confirmed, and the December note indeed does not
  mention it.
- **Addition 1: ampere's own simulator cannot produce such a bank.** A
  problem's model grid is fixed at composition, so `simulate_many` returns
  one grid throughout. A mismatched bank comes only from outside: an
  adaptive-grid radiative-transfer code, several problems' sets merged, or
  two fidelities on two grids. That narrows who the customer of a
  per-sample format would be.
- **Addition 2: gaps are already storable.** "NaN is native, so a masked
  or crashed sample needs no sentinel" (`training.py:34–36`): partial
  coverage on a *common* grid is a NaN-masked sample, not a refusal. PoC 2's
  "25 % of the training set could not be used by PCA" (gaps, short
  coverage) is a property of that PCA fit, not of ampere's format. What the
  format cannot hold is grids with different *offsets or spacings* per
  sample — the case where PoC 2's coordinate emulators won.

### 2.4 Finding 6 — `saturated_bounds` on a log-uniform box: **confirmed and reproduced; the crosswalk understates the effect and overstates the risk of the fix**

Rerun on `519ceaa` (`pixi run --frozen -e dev python …/saturated_bounds_loguniform.py`):

| True norm | Optimum | Decades above the floor | Flagged | `BoundSaturationWarning` |
| --- | --- | --- | --- | --- |
| 0.005 | 0.00500 | 0.70 | yes | yes |
| 0.008 | 0.00800 | 0.90 | yes | yes |
| 0.010 | 0.01000 | 1.00 | yes | yes |
| 0.012 | 0.01200 | 1.08 | no | no |
| 0.050 | 0.05000 | 1.70 | no | no |

The cause is as the crosswalk says. `_bounded_entries` gives a box the scale
`upper - lower` (`ampere/inference/_optimise.py:247`), and
`saturated_bounds` measures `(θ - lower) / scale ≤ tolerance`
(`:393–394`) with `SATURATION_TOLERANCE = 1e-3` (`:155`): for
`loguniform(1e-3, 10)` everything below `1e-3 + 1e-3 × 9.999 ≈ 0.011` is "at
the bound" — a quarter of the prior's mass.

**Correction 1 — it is not only a warning.** `Engine._default_optimum`
calls the same function (`ampere/inference/engine.py:903`) to decide
W7.17's *mixed start*, and does so with the warning suppressed. Run on the
same problem with `EmceeEngine`'s default start (32 walkers): at truth
0.008 the start kind is `"mixed"` with `model.norm` drawn from the prior
side (walker spread 0.12 dex, against a posterior of about 0.004 dex); at
truth 0.05 it is `"optimum"` (spread under 0.001 dex). So a well-measured
log-uniform scale in the lowest decade of its box silently loses the
optimiser's start that W7.12 gave it — recorded in
`ampere_start_kind`/`ampere_start_fallback`, but with nothing said.

**Correction 2 — `_bounded_entries`' other use needs no change.** The
crosswalk warns that the function also sets the scipy route's coordinates.
It does, and that route *already* handles this case: `_Coordinates` moves a
positive box spanning a decade or more (`_DECADE`, `:163`) in its
normalised logarithm, `log(θ / lower) / log(upper / lower)` (`:293–297`,
W7.6). The minimiser works in the logarithm; the check that reads its
answer works in the value. The fix is to make `saturated_bounds` apply the
same rule — "the check measures position in the coordinate the minimiser
moved in" — through one shared helper. `_bounded_entries` is untouched.

Under that rule the example's lower threshold moves from 0.011 to
`1e-3 × 10^(0.004) ≈ 0.00101`, and the upper one from 9.990 to 9.908. The
existing rows are unaffected in kind: `tests/inference/test_optimise.py:312`
uses `loguniform(1e-16, 1e-14)` but tests `_Coordinates` alone, which does
not change (corrected after review: it has no saturation pin to
re-derive), the half-line rows (`:397–400`) do not change, and
`tests/examples/test_ngc6302.py:498–500` asserts a count that does not
move, since none of that problem's boxes is a positive one spanning a
decade. The rule is a trade at the upper end, not a pure reduction: 9.95 on
the example is unflagged today and flagged under it, and it applies to a
wide positive `uniform` box as well.

**The docs sentence.** `docs/source/reading_the_diagnostics.rst:78` ("under
the permissive prior the normalisation runs to its bound… which is why
ampere warns") is the gross-misspecification example. Whether that
`model.norm` is a log-uniform box whose flag would not survive the log rule
I have not established; the fix's acceptance re-derives it (§5.2).

### 2.5 Finding 7 — intermediate physical state: **confirmed, and the open question is answered: extra channels work today**

- **Noise-free outputs are stored**: one group per model channel, the
  noisy draws under `observations` — `training.py`'s `_containers_of`
  (`:635–644`) writes every channel of every model's `ModelResult`.
  Confirmed (the note's own correction of the chat is right).
- **"Can a model expose these as extra channels that no dataset
  observes?" — yes.** Run on `519ceaa` (dev environment, the reference
  path; the script is Appendix A): a model returning two channels, `sed`
  and `state`, with one dataset bound to `sed` through
  `Instrument(channel="sed")`. The problem composes, `log_prob` evaluates,
  `write_training_set` stores both (`channels: ('model.sed', 'model.state')`)
  and `read_training_set(...).result(0)["state"]` returns the 40-point
  container. So this is a documentation recipe, as the note hoped, not a
  schema change.
- **What the run does not show.** (i) The first run exercised the numpy path only. **Added
  2026-12-24, run in the torch and jax environments on `519ceaa`:** the M2
  model built with `channels=("default", "state")` and one dataset bound to
  `default` composes natively on both backends (`log_prob` −858.3129710879
  on each), `simulate` and `simulate_many(native=True)` carry the unbound
  channel, the training set written from either reads back
  `('model.default', 'model.state')`, and a ten-draw NUTS run completes.
  The native surface asks for a channel by name (`flux(channel, values)`),
  so an unbound one costs nothing in the likelihood there. The limit of the
  run: the state channel sits on the observed channel's grid (the M2 model
  has one grid); a different grid is shown on the reference path only. (ii) The container kinds today are
  `Spectrum`, `PhotometricPoints`, `TimeSeries`, `Image`, `Cube`,
  `VisibilitySet`, `ClosurePhases` and `LineFluxes`; a `T_d(r)` or `ρ_d(r)`
  channel has no honest kind until W8.2's `RadialProfile` lands. (iii) An
  unobserved channel is evaluated on every likelihood call — free when the
  simulator computes it anyway, a cost otherwise. (iv) The reuse itself — a
  second-stage model that reads stored state and applies new opacities —
  is the user's model; nothing in the package does it.

### 2.6 Findings 4 and 5 — the exact GP solvers: **confirmed; one identity checked here for the first time; one limit the crosswalk drops**

`code/offgrid_checks.py` rerun here (dev environment, numpy only): the four
log-likelihoods of the note's table to every printed digit — semiseparable
rank-1 −88.14262899, full ICM −534.65320748, the rank-1 rescaling
−291.77121133, Kronecker with a Schur complement −1315.93772461 — with
differences from the dense route of 9 × 10⁻¹³, 2 × 10⁻¹³, 2 × 10⁻¹² and
8 × 10⁻¹¹ (the note says "about 1e-12"; the last is looser here and still
at rounding). **Item 1's own identity is not among those checks** — the
"rank-1 rescaling" row is a different shortcut — so I checked it: four
channels with a full coupling and proportional variances `S ⊗ D`, whitened
by `S^(-1/2)` and rotated, against the dense `B ⊗ K_x + S ⊗ D`:
−270.35167369 both ways, difference 3 × 10⁻¹³ (Appendix A.4).

| Claim (the note's "Where ampere stands") | Against the repository |
| --- | --- |
| `JointGaussianProcessNoise`: `"rotated"`, `"dense"`, `"reduced_rank"` routes; unequal variances under `QuasisepGP` refused by name | **Confirmed** — `ampere/core/likelihood.py:2774–2776`, `route` at `:3144–3163` |
| `route()` compares columns exactly, so the fast path is never silently approximate | **Confirmed**, and stated as policy — `_columns_agree` (`:2786–2791`, `np.array_equal`); the docstring: "a tolerance would make it silently approximate" (`:3148–3150`). This settles the note's first open question in favour of a **declared** `channel_scale=` |
| The general LMC and mismatched grids are refused (`likelihoods.md` §15) | **Confirmed** — `likelihoods.md:2733–2738`; the shared-grid refusal at `likelihood.py:3302–3313` |
| The quasiseparable recursions take arbitrary generators: `factor(t, c, a, U, V)` | **Confirmed** — `ampere/backends/jax/_quasisep.py:182`, `:210`, `:273` (three providers); `ampere/backends/torch/_celerite.py:285` |
| Images: 64 × 64 under `DenseGP` at 640 MiB; 128 × 128 not run, projected ≈ 10 GiB; "neither solver exploits the grid" | **Confirmed** — `docs/source/image.rst:298–312` |
| `StructuredGridGP` (SKI) is an empty slot | **Confirmed** — `likelihood.py:1890–1894`, with `EXACT = False`: an exact solver cannot fill it without changing what the slot promises, which answers the note's fourth open question (a new class) |
| The IFU cube needs a separable spatial ⊗ spectral kernel with a Kronecker solve; Phase 9 | **Confirmed** — `horizon_beyond_phase7.md:333–341`; the plan already names "the Kronecker structure of dispersed data as the structured-solver route" (`DEVELOPMENT_PLAN.md:701`) |
| Masks are applied by excision before the noise model sees the data | **Confirmed** — `likelihood.py:2400–2401` |
| The source has not changed since `82dd5af` | **Confirmed** — the commits since are documentation and example scripts |
| arXiv:2611.09198 is not cited in the repository | **Confirmed** (searched for the number, `luas` and "Kronecker") |
| `luas`: licence and maintenance to check | **Checked, second-hand** (the repository page read by a fetch agent, not by me): MIT; jax only; last commit 9 November 2026, a `v0.0.1` docs build in October; its README says the 2-D method "assumes the data is rectangular and without missing values" |

**The limit the crosswalk drops.** Finding 5 is headed "exact Kronecker
solver for images and cubes… with masked pixels handled exactly". The note
is careful where the crosswalk is not: the solver is exact for *separable*
white noise `σ²(x) ⊗ σ²(y)`, which includes homoscedastic noise and
excludes a per-pixel variance map. Most of what ampere's `Image` and `Cube`
kinds will carry in practice — a JWST `s3d` cube's `ERR` extension, a
primary-beam-corrected ALMA map — is not separable. The note's own routing
table sends that case to "none" (fit a separable approximation, or
conjugate gradients preconditioned by the Kronecker solve, with an
approximate log-determinant). So the exact solver's customers are
uniform-noise maps and dispersed 2-D spectra, and the cube needs a
decision about its noise before it needs the solver.

**A connection the notes do not make.** Item 2's fourth listed use — "one
object's spectra from two instruments on different wavelength grids
sharing a model-error term" — is finding 1's question from the noise side:
a GP component correlated *across datasets*. Today that needs a joint group
on a shared grid; the semiseparable route would give it on native grids.
It is the form in which ampere's own mechanism (the GP that absorbs model
error) could carry emulator error across instruments, where §2.1a's modes
do it from the model side. It serves only spectra-like datasets on one
1-D axis with a quasiseparable kernel; photometry, being band integrals,
is outside it.

### 2.7 Finding 8 — a stored noise-free prediction per draw: **confirmed**

`results.md` §7 (`:574–`) reserves `posterior_predictive` (noisy
replicates, `add_posterior_predictive`, `ampere/results/derived.py:276`),
`residuals` (`add_residuals`, `:414`), `gp_localisation` and
`calibration`. None holds `predicted_d(θ_k)` itself, though `add_residuals`
computes it for every retained draw (`simulation.predicted`, `:522`) and
discards it after forming `(observed − predicted) / σ`. The viewer's
reconstruction (`ampere_run_explorer.py:129–135`,
`predicted = observed − residual · σ`) is therefore correct and lossy in the
two ways one would expect: masked samples are NaN, and it exists only at
the observed coordinates. Nothing stores the model's own channels per draw
(the intrinsic curve on the model's grid), which is what a "model over
data" plot wants. W8.17's check uses `D(y_obs, θ)` and `D(y_rep, θ)` —
scalars per draw — so it neither needs nor supplies this.

### 2.8 Finding 9 — the run viewer and the docs companions: **the audit's facts confirmed; the prototypes not run**

`nbsphinx_execute = "auto"` (`docs/source/conf.py:172`), the docs build
under `-W` (`pyproject.toml:698`) and the 72 MB `ampere_allfilters.hd5` in
the package are as the audit says. I did not run `make_ampere_runs.py` or
the notebooks against `519ceaa` (they write into the folder); the
viewer's premise — a run opens with xarray and h5netcdf alone — is what
`results.md` §10 promises. One link the audit could not have made: the
slim, Pyodide-sized install it asks for is what W8.5's open D13 (the
filter library relocated out of the wheel) would deliver.

### 2.9 Finding 10 — fit native pixels: **confirmed as a toy result; nothing in the docs says it**

`code/emulator_poc2/results/t3.json` reproduces the note's table (read
here, not rerun): regrid-and-coadd with the exact model gives rms z of
3.4, 3.0, 6.4, 0.9, 2.2 against 0.97–1.16 grid-free, the line-width shift
a median 2.1σ and at most 14.4σ. Twelve stars, one coadd recipe (cubic
spline, no covariance propagated), MAP plus Laplace. No page under
`docs/source/` mentions coadding or regridding observed data (searched).
W8.16's text already names "a binned spectrum with a resampling
covariance" as a customer of `FixedCovarianceNoise`, which is the honest
route for data that arrive already resampled.

### 2.10 Finding 11 — composing separately trained posteriors: **confirmed as out of scope today; one place it already touches**

ampere fits one object's datasets jointly, so the note's failure modes
(shared photons, shared calibration, shared phase) do not arise within an
object. They arise wherever per-object results are multiplied:
`Population` by reweighting archived fits (W5.13) assumes the per-object
posteriors are independent given the hyperparameters, and a calibration
zero-point shared by every star in a survey is the note's "shared
calibration also couples stars". That is a caveat for the population
page, not a defect. The December classifier's disjoint-coverage result
(0.908 and 0.914 separately, 0.975 combined, 21 of 1,722 confident pairs
contradicting) is an instance of the composition the note audits.
Everything else — lineage records, seeds split three ways, the `AC-*` and
`VA-*` gates — is another pipeline's architecture.

### 2.11 The December note's W5.10 claim, and the reading list

**W5.10.** "`ObservationContext` amortises over the σ pattern; grid and
instrument settings are still open" — **confirmed**: W5.10's row
(`WORK_ITEMS.md:5042`) lands per-dataset σ arrays only, and
`horizon_notes.md:274–280` records the instrument's own settings and a
per-context grid as the next level, unbuilt.

**The four unassessed papers.** From their abstracts only, fetched today
by a fetch agent; I have read none of them, and each summary below is the
authors' claim.

| Paper | What it is | For ampere | Verdict |
| --- | --- | --- | --- |
| Gu, Lakatos & Hamis, arXiv:2609.37352, *The MCMC convergence graph* | Pairwise R-hat between chains drawn as a graph, so chains sharing a mode form a set and multimodality is not read as poor mixing; an R package | The convergence verdict (W7.12, W7.17) reads split-R̂ over all chains and so calls a well-sampled bimodal posterior unconverged — the periodic-model case W5.15 documents. A pairwise-R̂ clustering inside the verdict is a few dozen lines of numpy; the R package is not a dependency | **Defer** — an S idea for Phase 9's diagnostics strand |
| Egidi & Ntzoufras, arXiv:2608.29154, *Stochastic Bayes factors* | The Bayes factor's distribution over posterior-predictive replicates of the data, as a robustness statement | It needs an evidence per replicate, which is unaffordable with nested sampling and cheap with an amortised evidence — so it is a reading for **W9.D** (the noise-model selection study), not for W8.6, whose scope is ruled (D8) | **Defer** — reading at Phase 9's drafting; no hook into W8.6 |
| Ye et al., arXiv:2609.33114, *Can tabular foundation models amortize statistical inference?* | Confidence intervals for tabular datasets from a foundation model in one pass | Frequentist intervals on tables; no connection to a forward model or a likelihood. The triage's guess (a tabular-foundation-model posterior estimator) is a different line of work | **Reject** |
| Stevenson, Bürkner, Heathcote & Radev, arXiv:2610.18945, *Semi-amortized Bayesian inference with reusable local posteriors* | Neural estimators for the expensive or repeated blocks' full conditionals inside a Gibbs-style chain; one estimator reused wherever the conditional structure recurs | The shape of Phase 9's hierarchical SBI: an amortised per-object conditional reused across a `Population`'s members, conventional updates on the hyperparameters. It is the alternative to reweighting archived fits when the hyperprior moves far | **Read at Phase 9's drafting**; a candidate probe there |

The truncated entry: `arxiv.org/abs/2610.18` completes to 2610.18945, which
exists under the title the triage gives; whether it is the paper Peter
meant is his to confirm (D16).

**The nine already assessed for the other pipeline, re-judged for ampere
in one line each.** *Training outside the prior* (2608.12470): bears on
W8.3 now — PoC 1 measured the trade on its toy (error 37 % lower outside
the box, twice as large inside, at fixed capacity), so a tailed training
proposal is a question for the emulator memo, not a default (H5).
*Compositional SBI* (2609.36950), *latent SBI* (2609.37381), *neural
summaries* (2610.13031), *OASIS* (2606.22572): Phase 9 drafting reading
(hierarchical SBI, function-valued parameters, the refinement tier,
selection). *GenSBI* (2605.27499): already answered "not yet" by the
October survey; nothing here changes it. *MA-SBI* (2606.16923), *robust
OT* (2605.18741), *compressed active subspaces* (2609.19539): no item.

### 2.12 Four supporting notes read afterwards (2026-12-24)

Read because their titles touch items in the plan; none is a crosswalk
finding. `dust-opacity-gaps.md` and `pgmuvi-multiband-gp.md` in full; the
other two by their summaries and the sections named.

| Note | What it is | Claims about ampere, checked | For ampere | Verdict |
| --- | --- | --- | --- | --- |
| `dust-opacity-gaps.md` (22 Oct) | A survey of missing dust-scattering software: a differentiable opacity layer, GPU DDA, conductors, aligned grains, aggregates, emulators with error bars | None made | Not a fitting-package matter: ampere takes opacities as a model's buffers (`DEVELOPMENT_PLAN.md:263`; the NGC6302 twin). Two things carry over. Its gap 7 asks opacity emulators for predictive error bars — W8.3's error-model question seen from the supplier's side, so an emulated opacity is a use the memo can name. And it puts the spread between plausible optical-constant sets at factors of 2–10 in the millimetre, larger than the differences between methods: for the U Ant paper the choice of opacity set is a model to compare (W8.6) or a nuisance to carry, not a fixed input | **No plan item.** A note for the U Ant paper's preparation (D17) |
| `pgmuvi-multiband-gp.md` (9 Nov) | The semiseparable construction of finding 4b, written for pgmuvi's roadmap | `ampere/backends/torch/_celerite.py` exists and records the pure-torch loop as "~1 800x slower" (:55) — **confirmed**; both packages GPL-3.0-or-later (`pyproject.toml:12`) — **confirmed** for ampere | Three things beyond §2.6. (i) Its "Lorentzian spectral mixture" is what ampere already has: `SpectralMixture` is a sum of `SHO` terms (`kernels.py:1954`), so every time kernel W9.y needs exists. (ii) Per-channel phase lags cost no rank — the lag shifts the generators — which is a row W9.y's draft does not have. (iii) Batched fits of unequal length want a masked recursion step that carries the state forward, not padded points with large noise (their log-determinant would have to be subtracted); neither quasiseparable provider has a mask today (no such word in `_quasisep.py` or `_celerite.py`) | **Adopt (ii) and (iii) as two sentences in §5.4's W9.y draft** — done below |
| `vecchia-correlation-embeddings-plan.md` | A twenty-week research plan for two papers on neighbour selection in Vecchia GPs | None made | ampere's Vecchia is a reference-only measurement prototype whose neighbour sets "are a function of the coordinates alone — no fitted value enters" (`vecchia.py:73–75`), so the plan's second paper's failure (a model choosing its own conditioning sets and becoming overconfident) cannot occur here. It would become possible the day neighbours were chosen in a `WarpedKernel`'s fitted coordinates, which is the natural way to make Vecchia work for a non-stationary kernel | **No plan item.** One caution for whoever opens the `VecchiaGP` slot: neighbour sets stay independent of fitted values, or the note's diagnostics come with them |
| `scoring-rules-and-losses.md` | A tutorial on proper scoring rules with simulated worked examples | None made; nothing in ampere or the plan names a scoring rule | (i) W8.17's discrepancy is the log score, which the guide's own decision sequence gives where a trusted density exists — consistent, no change. (ii) For W8.3: an emulator trained on a squared error is trained on the mean alone (the guide's β = 2 case), so a predictive error has to come from somewhere else — the head's covariance or the residual modes — which is what H1 already asks. (iii) Its example 3.3 (an ELBO is a poor model-comparison proxy) agrees with W8.6's vocabulary, which has no variational evidence. (iv) Score-based (generalised-Bayes) posteriors as a robustness route are a different likelihood family from the one the paper and W8.16 build on | **No plan item.** (iv) rejected for now: no customer, and it would need a learning-rate calibration the package has no place for |

## 3. Verdict per finding

| # | Finding | Verdict | Why | Size | Home |
| --- | --- | --- | --- | --- | --- |
| 1a | Error modes on the model's output, shared across datasets | **Probe first, inside W8.3** | The only error model in the material with a measured calibration result, and it needs no contract change — but the result is a toy, it failed for one of two emulators, and ampere's own candidate (a GP component per dataset) was never run against it | Hook: XS. The probe: S, added to W8.3's two | W8.3 (hook H1), then W8.4's acceptance |
| 1b | Acceptance by posterior shift, not rms error | **Adopt as a W8.3 question** | W8.4's acceptance already measures coverage with and without the error component (the M2 row); shift through the real chain is the same run read differently. The 0.3σ figure is one toy's suggestion — the memo sets the number | XS | W8.3 (H1); W8.4's drafted text |
| 2a | "Sampling picks the architecture": fixed-grid PCA first, coordinate decoders where the library undersamples or mixes grids, structure where it exists | **Adopt as the architecture table's organising question** | Three studies agree once their conditions are lined up; none contradicts the plan's coordinate-conditioned horizon, but together they say it is not the default | XS (text) | W8.3 (H2) |
| 2b | The separable network as W8.4's decoder | **Probe first** — one row, with a PCA baseline on the same problem | Never compared with PCA; 0.009 dex is 10× the error PoC 1 found too large at S/N 100 (adequate for 5–10 % photometry, not for high-S/N spectra); no fit run; one seed | S (a probe) | W8.3 (H2) |
| 2c | The note's uses 2–8 (SBI simulator, coefficient embedding, classification, populations, NESS) | **Defer** | Each depends on W8.4 existing; uses 4–6 belong to Phase 9's drafting (the evidence strand, the embedding study of plan §6) | — | Phase 9 drafting; part 2 returns to the classifier with finding 11 |
| 2d | Local surrogate (nearest simulations) as a no-training baseline | **Adopt as one table row** | Cheap, gives a held-out error directly, calibrates what the trained rows buy | XS | W8.3 (H2) |
| 2e | The rest of the June retrieval plans (RA-SBI, the HDF5 database, the token encoding) | **Reject** | Overtaken by v2's training-set format, artefact store and frozen encoding; no customer, nothing tested | — | — |
| 3 | Per-sample coordinates in the training set | **Defer; keep §11** | A frozen contract, a deliberate property, and the writer already names the route (one set per grid). The one case it cannot serve — per-simulation offsets from an adaptive-grid code — has no customer in Phase 8 | Hook: XS | W8.3 (H3); revisit at Phase 9 if an adaptive-grid simulator arrives |
| 6 | `saturated_bounds` on a log-uniform box | **Adopt** | A reproduced defect in released code (`1.0.0b2`) that changes a default start silently; the fix reuses a rule already in the file | S | A new Phase 8 filler (§5.2); not W8.13, whose lines change no behaviour |
| 7a | Unobserved state channels in the bank | **Adopt as a recipe** | Works today on the three backends (§2.5; a state channel on its own grid shown on the reference path only) | S (a docs paragraph and one conformance-style row per backend) | W8.4's docs, or W8.13's successor; question for W8.3 (H4) |
| 7b | Emulate `T_d(r)` and optical depth beside the spectrum | **Question for W8.3** | Plan horizon (c) already says an emulator "satisfies the same contract (channels included)" (`DEVELOPMENT_PLAN.md:1082–1083`), so a multi-channel emulator is in scope; whether the first cut builds it is the memo's call | — | W8.3 (H4) |
| 7c | The NESS sub-mm opacity test | **Not a plan item** | A science experiment on user data; it becomes possible once 7a is documented | — | Peter's (the U Ant / NESS work) |
| 4a | Proportional-noise whitening on the rotated route, with a declared `channel_scale=` | **Adopt** | Exact (checked here), small, no new solver; lifts the commonest reason a joint group falls off the O(N) path — a per-channel inflation | S | Phase 9, with 4b (§5.4); a Phase 8 filler only if a Phase 8 example needs it, and none does |
| 4b | The semiseparable route for joint channels on any 1-D sampling | **Adopt, reference backend first** | Exact (reproduced here), reuses the recursions unchanged, lifts three recorded §15 limits, and is the noise-side route to a model-error term shared across instruments | M–L | Phase 9, first wave (§5.4) |
| 5 | The exact Kronecker solver, with the Schur complement for masks | **Probe first** | The algebra is right; the question is the customer — exact only for separable noise, so the cube's noise model decides whether this, a preconditioned iterative solve, or both are built | L | Phase 9, with the IFU cube (§5.5); in-house, a new class, not `luas` and not the SKI slot |
| 8 | A stored noise-free prediction per draw | **Adopt** | A real gap in the derived groups, found by a real consumer; the values are already computed and thrown away | S | **Phase 8 filler W8.19** (ruled 2026-12-24; drafted in §5.6) |
| 9a | The run viewer | **Keep outside the package** | Its point is that a collaborator needs no ampere install; in the package it would add marimo and altair to nobody's benefit | — | Peter's repository of choice; the docs link to it |
| 9b | The kernel-priors companion and the marimo audit | **Defer** | The audit's own answer is "most pages stay static"; the one strong candidate needs a slim install (W8.5's D13) and a `-W`-safe embedding first | M when taken | Phase 10's cookbook, revisited after D13 |
| 10 | "Fit native pixels; do not regrid or coadd resolved spectra" | **Adopt** | True for a reason that needs no toy (interpolation smooths lines and correlates noise), and ampere's chain already supports the right thing | XS | A hook on W8.11 (§5.7) |
| 11 | The composition audit | **Defer** | No composition of separately trained posteriors exists in ampere; the one live caveat is a sentence for the population page | XS now | Phase 9's drafting; the sentence with W8.13's successor |
| — | Tailed training proposals (reading list; PoC 1) | **Question for W8.3** | Measured as a trade, not a gain | XS | W8.3 (H5) |

## 4. Conflicts

### 4.1 The emulator architecture

- **The notes against each other.** October PoC 1: PCA+MLP best, the plain
  neural field 12× worse after 24× the training. October PoC 2: PCA with
  interpolation equal to the coordinate emulators when the library resolves
  its lines, 3–7× worse on narrow lines when it does not. December: a
  separable coordinate network "works", with no PCA comparison, and
  recommends itself as the decoder. These reconcile as the crosswalk says —
  different sampling conditions — but the December note's recommendation
  reads more strongly than its evidence: its own table says PCA plus GP "is
  likely better for few parameters and small banks", which is the
  carbon-star case W8.4 names.
- **The notes against the ruled text.** W8.3 (`WORK_ITEMS.md:4438`) and
  the plan (`:1086–1090`) put the coordinate-conditioned decoder in the
  contract because the emulator must "take part in requirements
  negotiation, which the PHOENIX prototype's fixed grid cannot". The two
  October studies say a fixed-grid emulator plus interpolation onto the
  requested grid is as accurate as a coordinate decoder whenever the native
  grid resolves the features, and far cheaper to train and to call. That
  does not contradict the ruling — the ruling asks for a *property* — but it
  means the memo should state the property ("the emulated model answers on
  any requested sampling, with a declared native resolution below which it
  refuses or warns") and let both implementations satisfy it. Proposed as
  D3, not assumed.
- **Speed.** The December note's "cost per likelihood call is small" and
  PoC 2's "generic coordinate fields were too slow for routine fitting on
  CPU" are about different networks (a cached separable basis against a
  FiLM field evaluated at 140,000 nodes). Neither was timed inside an
  ampere fit.
- **A table error in the December note.** "PCA + GP per weight: cubic in
  training nodes" is true of the GP head and not of the PCA+MLP head both
  October studies used; the architecture table should separate the *basis*
  (PCA, learned, spline, line list) from the *head* (GP, MLP).

### 4.2 The emulator error model

Four positions, none tested against another on one problem:

| Source | Error model | Carries correlation along the coordinate? | Across datasets? | Measured? |
| --- | --- | --- | --- | --- |
| W8.3's text | `FractionalModelNoise` term | No (diagonal) | No | **Here, as a per-pixel variance on the toy: fails** (§2.1a) |
| W8.3's text | A GP noise component with a fitted amplitude | Yes | Only through a joint group, within §15's limits | No (it is ampere's M2 mechanism, measured for physics error, not emulator error) |
| W8.3's D6 hook (ruled) | The estimated residual covariance through W8.16, Student-t | Yes, exactly | No — `FixedCovarianceNoise` is a table over one dataset's samples | No |
| December note | A coordinate-dependent amplitude from held-out residuals, or a branch ensemble's spread | No as stated (an amplitude) | No | No |
| October PoC 1 | K residual principal components on the native output, N(0, 1) coefficients | Yes | **Yes, by construction** | **Yes** — toy, 16 + 16 stars, rerun here; calibrated by widening 2–3×, over-covers; failed for the hybrid |

The conflict with a ruling is narrow and I do not reopen it: D6 makes the
Student-t route "its concrete recipe" for an *estimated* residual
covariance, and that recipe is per dataset. The October result says the
damage is done by error that is coherent *across* instruments. The two are
compatible if W8.3 reads D6 as it is worded — the correction for
finite-sample estimation — and applies the same caution to the modes, which
are also estimated from a finite held-out set (500 spectra in the study).
What W8.3 should not do is treat the per-dataset covariance as the whole
error model without measuring the cross-dataset case. The cost side is
real too: K modes are K more dimensions for every sampler — harmless under
NUTS, which is what an emulator is for, and a burden on emcee and the
nested samplers.

### 4.3 Mismatched training grids

- **December note against the code.** It proposes `train_emulator`
  consuming "simulations whose output grids differ"; the writer refuses
  such a batch (§2.3).
- **The ruled D6 hook against the code.** W8.3's bank carries "a fidelity
  column for multi-fidelity training". Under §11 one file is one grid per
  channel, so the column distinguishes fidelities only when they share a
  grid; a low-resolution run on its own grid is a second file. The hook is
  satisfiable — `train_emulator` takes several sets — but W8.3 must say so,
  or the first multi-fidelity user meets the refusal.
- **PoC 2 against the recommendation to keep §11.** The strongest
  coordinate-emulator result (undersampled library, each model at its own
  offset) is exactly the case one-set-per-grid serves worst: 3,000 spectra
  would be 3,000 sets. If a real library of that kind appears (a
  line-by-line code with per-model adaptive sampling), the format question
  reopens; today it is a toy.

### 4.4 Smaller disagreements

- The December note asks for the emulator to be tested with "emulator
  error inside a GP likelihood" and lists it as untested; the crosswalk's
  finding 1 treats the modes as the answer. Both are right about their own
  halves; nobody has run the comparison (§5.1, probe).
- The saved-state note says a flux-only emulator "is tied to one opacity
  set"; W8.4's worked example is a flux emulator of the carbon star. No
  conflict for W8.4's first cut — a limitation to state in its docs.

### 4.5 The exact solvers against the plan and against each other

- **The crosswalk against the note** on the Kronecker solver's reach
  (§2.6): "images and cubes" against "separable noise only".
- **The note against the code's own policy** on detecting proportional
  variances: the note offers a relative tolerance of 10⁻¹² as one option;
  `route`'s docstring rules a tolerance out by name. The declared form is
  the only one consistent with the code.
- **The note against W5.6's ruling.** `image.rst:309–312` says "a Kronecker
  or SKI solver would use the lattice, and that is W5.6's bake-off"; W5.6
  measured the reduced-rank solvers and left the structured slot empty. An
  exact Kronecker class is a new §4.4 solver, not the filling of a slot
  the bake-off already judged — a decision-log row either way.
- **Finding 10 against finding 5.** Both warn against resampling, and they
  pull apart on what to do with 2-D data: the Kronecker solver *needs* a
  common grid, so dispersed spectra resampled onto one lose exactly the
  separable noise the solver requires. The note says so in one line ("use
  the semiseparable route on the native grids instead"); the routing table
  in any future docs must say it too.

### 4.6 The viewer's gap against W8.17

The crosswalk asks that the per-draw prediction and W8.17's predictive
check be "considered together". They share a loop over retained draws and
nothing else: W8.17 is ruled, scalar-valued and writes into `calibration`;
the prediction group is array-valued and belongs with `residuals`. Folding
one into the other would reopen a ruled item for no saving. Kept apart.

## 5. Draft texts

Kept here as drafted. **Lifted 2026-12-24 on Peter's rulings:** H1–H5 into W8.3's text (as one hooks block, with D2's option A in its acceptance), §5.2 as W8.18, §5.3 and D2's option B into W8.4, §5.7 into W8.11, D15's sentence into W8.13, the twin's repair into the waves paragraph. §5.6 as W8.19 (D12). §5.4–5.5 stay here for Phase 9's drafting (D9–D11 ruled: D10 on 2026-12-24, D9 and D11 on 2026-12-25); `horizon_beyond_phase7.md` §9 points at them.

### 5.1 Hooks for W8.3 (the emulator memo)

**H1 — the error model's question list** (one sentence after "…and the
M2 methodology measures whether it did"):

> **Hook (design-intake memo §2.1, D1):** the memo assesses a third route
> beside the two named — the emulator's held-out residuals as K
> principal modes on the model's *native output*, their coefficients
> `norm(0, 1)` parameters of the emulated model, so the error is carried
> through every dataset's instrument chain and is correlated across
> datasets by construction (a per-dataset noise component is not) — and
> states which route is the default and when, including the case where
> the modes are the emulator's own basis and their covariance is the
> head's predictive covariance over the weights; acceptance is two
> separate quantities, each with a threshold the memo sets — the
> **posterior shift the emulator induces through the real instrument
> chain** (a property of the emulator, which an error model reduces but does not remove) and
> the **coverage and the widening** under the error model (what honesty
> costs).

**H2 — the architecture table** (one sentence after "…which the PHOENIX
prototype's fixed grid cannot"):

> **Hook (design-intake memo §2.2, D3):** the architecture table separates
> the basis (PCA on a native grid, a learned coordinate basis — the
> separable network among them — a spline basis, a line list) from the
> head (GP, MLP) and carries a no-training local-surrogate row as the
> baseline; "answers on any sampling" is stated as a property with a
> declared native resolution, which a fixed-grid basis with interpolation
> and a coordinate decoder both satisfy, and the memo says what in the
> *library's sampling* selects between them.

**H3 — mismatched banks** (one sentence after the D6 hook's "fidelity
column"):

> **Hook (design-intake memo §2.3, D5):** `results.md` §11's one grid per
> channel per set stands; `train_emulator` accepts several training sets
> (one per grid or per fidelity) and NaN-masked samples on a common grid,
> and the memo says so where it names the fidelity column.

**H4 — state channels** (one sentence before "the questions for Peter"):

> **Hook (design-intake memo §2.5, D8):** whether an emulator emulates
> channels no dataset observes (a temperature or density profile beside
> the spectrum), so that a later stage can be swapped without re-running
> the simulator.

**The probe H1 asks for**, as a third beside W8.3's two (so the item's
size moves from M towards M–L — D2): on the *repaired* PHOENIX twin, with
the twin's two datasets, fit synthetic stars drawn from the true grid with
the emulator under four error models — none, `FractionalModelNoise`, a GP
component per dataset, the GP head's predictive covariance over the PCA
weights carried as shared coefficients — and report per parameter the
shift from the exact-model fit in σ, the rms z against truth and the
width ratio, from converged fits. §2.1a has already run three of the four
on the toy (none, diagonal, modes); what only ampere can run is the GP
component, and what only the twin can show is whether a GP head's own
variance is calibrated enough to be the error model. Sixteen stars shows a
1.5σ median shift; thirty-two is the size at which an rms z of 0.7 is
distinguishable from 1.

### 5.2 A new item — the saturation check in the minimiser's own coordinates

> ### W8.18 (proposed) — `saturated_bounds` on a logarithmic box [S; Sonnet] (design-intake memo §2.4; a filler)
> `saturated_bounds` measures a boxed coordinate's distance from its bounds
> as a fraction of the box's linear width (`_optimise.py:393`), while the
> scipy route's `_Coordinates` moves a positive box spanning `_DECADE` or
> more in its normalised logarithm (`:293–297`, W7.6). On
> `loguniform(1e-3, 10)` a well-measured value of 0.010 — a decade above the
> floor — is reported at the bound, `optimise` warns, and an ensemble
> engine's default start silently goes `"mixed"` on that coordinate
> (`engine.py:903`, W7.17). The check takes the minimiser's rule: one
> helper gives a boxed coordinate's position in `[0, 1]` — the normalised
> logarithm where `_Coordinates` uses it, the normalised value otherwise —
> and both callers use it; `_bounded_entries` and the half-line case are
> unchanged. The docstring and `optimisers.rst`'s paragraph say which
> measure applies. **Not in scope:** a prior-CDF measure (it would move the
> half-normal rows and the half-line reference; recorded as the
> alternative), any change to `SATURATION_TOLERANCE`. **Depends:** nothing.
> **Accept:** the five-row table of the reproduction as a test (no flag at
> 0.005, 0.008, 0.010; a flag within `1e-3` of either end in the
> logarithm); the default-start row — `EmceeEngine` on that problem at
> truth 0.008 starts `"optimum"`, not `"mixed"`; `test_optimise.py`'s
> existing saturation rows green with the `loguniform(1e-16, 1e-14)` pins
> re-derived and justified; `test_ngc6302`'s count unchanged or lower;
> `reading_the_diagnostics.rst:78`'s sentence re-derived (is `model.norm`
> still named?) and the page corrected if not; a changelog line under
> "Unreleased"; gates dev (+ the examples leg).

### 5.3 A docs recipe — carrying physical state in the bank

Not an item of its own; a clause for W8.4's docs (or for the housekeeping
item of the phase that follows, if W8.4's text is not to grow):

> …and the "Very slow models" section gains the recipe for carrying
> physical state: a model returns the quantities a later stage would need
> (the intrinsic spectrum, a temperature profile) as extra channels that no
> dataset binds; they are written to the training set beside the observed
> channels and read back by `TrainingSet.result`. One row per backend
> shows an unobserved channel surviving lowering and the batched path.

**H5 — a further hook for W8.3, from part 2** (one clause in the sentence
on acquisition):

> …and whether the training proposal carries tails beyond the prior
> (design-intake memo §2.11: measured on a toy as lower error outside the
> box at the cost of higher error inside, at fixed capacity).

### 5.4 Draft items for Phase 9 — joint noise off the shared grid

> ### W9.x — Proportional channel noise on the rotated route [S; Sonnet] (design-intake memo §2.6; `likelihoods.md` §15)
> `JointGaussianProcessNoise` gains `channel_scale=` — one positive
> parameter per channel, fixed or free — declaring per-channel variances
> `s_t² · σ²(x)`. The rotated route whitens the residuals and the coupling
> by `S^(-1/2)` before it diagonalises (`B' = S^(-1/2) B S^(-1/2)`), adds
> `N Σ_t log s_t²` to the log-determinant, and stays exact and O(N) under
> `QuasisepGP`. `route()`'s exact column comparison is unchanged: the
> proportionality is declared, never detected. A §4.4 addition with its
> decision-log row. **Depends:** nothing. **Accept:** conformance rows on
> the three backends — proportional channels against `DenseGP` at `exact`;
> `channel_scale` of ones bit-identical to today's rotated route; a fitted
> scale recovered on a synthetic Stokes Q/U pair; `sample` drawing the
> scaled noise; `likelihoods.md` §7 and §15 amended; gates all three.

> ### W9.y — The semiseparable route: joint channels on any 1-D sampling [M–L; Opus] (design-intake memo §2.6; `likelihoods.md` §15; after W9.x)
> A fourth route, `"semiseparable"`, for a joint group bound to
> `QuasisepGP`: the members' samples merged and sorted along the shared
> axis, each coupling factored `B_q = L_q L_qᵀ`, the scalar kernel's
> generators scaled by the rows of `L_q`, and the existing
> `factor(t, c, a, U, V)` and solves called unchanged — exact, O(N J_tot²)
> with `J_tot = Σ_q R_q J_q`. It lifts, for one-dimensional axes and
> kernels in the quasiseparable registry: unequal per-point uncertainties
> under `QuasisepGP`, the general LMC, and members on different grids
> (ties included). Route priority is rotated, then semiseparable, then
> dense. The joint group accepts members with differing coordinates on
> this route and refuses by name, with the fix, a kernel outside the
> registry or an axis of more than one dimension. Reference backend first
> against `DenseGP`, then jax (every provider) and torch. The memo's open
> points are the item's: whether couplings expose a factor directly (a
> rank-deficient `B` stays well defined) and whether the `"joint"`
> pointwise decomposition comes from the merged system's conditionals. A
> §4.4 addition with its decision-log row. **Added from the pgmuvi note (§2.12):** a per-channel phase lag on an oscillatory term shifts the generators and costs no rank, so the item says whether the coupling carries lags; and a batch of unequal-length members takes a masked recursion step that carries the state forward (padding with large noise would leave a log-determinant to subtract) — neither quasiseparable provider has one today. **Depends:** W9.x (the route
> table). **Accept:** conformance rows against `DenseGP` for a rank-1
> coupling, a full ICM and a two-term LMC, on mismatched grids and with
> tied coordinates; gradients against finite differences on jax and torch;
> the refusals; a scaling row showing linear cost to N = 10⁵; the worked
> example — two spectra of one object on different wavelength grids
> sharing one model-error GP, against two independent GPs, coverage
> measured; `likelihoods.md` §15's two limitations struck; gates all three.

### 5.5 A draft item for Phase 9 — the exact Kronecker solver

> ### W9.z — `KroneckerGP`: exact solves on a grid with separable noise [L; Opus] (design-intake memo §2.6; horizon §7's IFU cube; after the cube's noise is ruled)
> A new exact solver (`EXACT = True`; the `StructuredGridGP` slot stays
> reserved for approximate SKI) for a `Layout.GRID` container, a kernel
> that is a product of per-axis kernels (optionally plus a second such
> product) and white noise separable across the axes: per-axis whitening
> and eigendecomposition, cost O(Σ N_a³ + N Σ N_a), the n-D form for a
> `Cube`; masked samples exactly through the Schur complement up to a
> declared cap, refused by name above it; non-separable noise refused by
> name with the alternatives named. Written in-house on the three backends
> (the paper cited; `luas` is jax-only and assumes no missing values).
> **Before the item is dispatched**, a probe on the reference backend
> answers what decides its value: on a real cube and a real map, how far
> is the variance from separable, and what does the separable
> approximation cost in coverage. **Depends:** that probe; the cube's
> ruling. **Accept:** conformance rows against `DenseGP` on full and masked
> grids at `exact`; the refusals; gradients checked near repeated
> eigenvalues; `image.rst` §7's table with a `KroneckerGP` row at 24, 64,
> 128 and 512 pixels; the decision-log row; gates all three.

### 5.6 A draft item — the prediction group

> ### (proposed) — `add_predictions`: the model per retained draw [S; Sonnet] (design-intake memo §2.7)
> A reserved derived group `predictions` beside `residuals`, on demand and
> on the same terms (`results.md` §7): for each retained draw, each
> dataset's `predicted_d(θ_k)` at the observed coordinates in the data's
> own units (the quantity `add_residuals` already computes and discards),
> masked samples included; and with `channels=True`, each model channel on
> the model's own grid. `component=` as the other three take it.
> `plot_posterior_predictive` gains the model band from it when present.
> A §4.6 addition with its decision-log row; no schema bump if the reserved
> list is open (check, as W8.17 does). **Depends:** nothing. **Accept:**
> rows on a two-dataset problem — the group against a direct
> `Dataset.predict` at three draws; `observed − predictions` reproducing
> the unstandardised `residuals` group; a masked sample carried, not NaN;
> a file with the group opened by xarray and h5netcdf alone with no ampere
> import; `results.md` §7 and the results page amended; gates dev.

### 5.7 A hook for W8.11 (`from_specutils`) — native pixels

> **Hook (design-intake memo §2.9):** the reader's docs section says why a
> spectrum is fitted on the pixels it was observed on — a resampled or
> coadded spectrum has smoothed lines and correlated noise, so each epoch
> is its own `Dataset` with its own `Resample` and radial-velocity step,
> and data that arrive already resampled carry their covariance through
> `FixedCovarianceNoise` (W8.16) — with the same paragraph on
> `photometry_spectra.rst`.

## 6. Decisions for Peter

- **D1 — the error-model hook (H1).** Add the correlated-modes route and
  the posterior-shift acceptance to W8.3's text. **Recommended: yes** —
  it is the one measured result in the material and costs a sentence; the
  memo, not this hook, decides the default.
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D2 — the third probe, and W8.3's size.** W8.3 is "the memo… two
  probes… no code" at M. The four-way error-model comparison on the
  PHOENIX twin (§5.1) is example-level code under `examples/`, as the two
  ruled probes are, and takes the item towards M–L. The alternative is to
  leave the comparison to W8.4's M2 row, which means the L item is built
  before the error model is chosen. §2.1a lowers the risk of either choice
  — the diagonal route's failure and the modes' behaviour are now measured
  on the toy — and narrows the probe to the two things the toy cannot
  say. **Recommended: the probe in W8.3.**
  **Ruled 2026-12-24 (Peter), after the options were set out again: option A in W8.3 and option B in W8.4.** Later the same day, on his word to address it, option A gained a second hold-out (every other Teff node) as a separate test of the Teff axis, and after an adversarial review its objects and budget were pinned (the twin's fixed `feh` and `U(6000, 8000)` Teff prior do not cover the held-out plane as it stands; 32 objects per hold-out; log g out of the verdict; W8.4's study on two emulators). A — on the repaired twin, the log g = 4.5 plane held out (52 spectra), fitted through the twin's two instruments under four error models, rms z and coverage against the known parameters (PHOENIX has no truth between nodes, so there is no exact-model fit to measure a shift from). B — in W8.4's acceptance: a cheap analytic model emulated through the package class, with the exact reference, the GP noise component against the shared coefficients, at least thirty-two objects. W8.3 was to stay M; **re-ruled the same day after review: M–L**, the full 256 fits run.

- **D3 — the architecture hook (H2).** Basis and head separated, the
  local-surrogate baseline, the separable network as one row with a PCA
  baseline beside it, and "any sampling" as a property both designs can
  meet. **Recommended: yes.** It does not pick an architecture; it stops
  the memo assuming one.
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D4 — repair the PHOENIX twin before W8.3's probes.** The two defects
  are ruled as Phase 8 housekeeping on a branch of their own (2026-12-07);
  this asks only for the *order*: that branch first, because every probe
  measures against the twin. **Recommended: yes — it becomes the first
  thing done when Phase 8 opens, beside wave 1.**
  **Ruled 2026-12-24 (Peter): do it first.** The repair is the paper retrain's one change ported (`examples/examples_paper/phoenix_emulator_paper.py`: length scales in log g and [Fe/H] bounded below by the grid spacing, and the held-out-plane check), the `.npz` retrained from the cached grid (157 files, in this machine's astropy cache), `FNU_FACTOR` to `3.34e4` in the twin and `examples/star_disc/`; S, Sonnet, gates dev, torch and jax. **Ruled 2026-12-24 (Peter): the frozen legacy copies get a `legacy.rst` note, not a fix — the legacy files will be superseded.**

- **D5 — mismatched grids (H3).** Keep §11; several sets and NaN masks;
  the fidelity column read as same-grid. Or open a format change
  (per-sample coordinates — a `results.md` §11 amendment, a decision-log
  row, a schema bump). **Recommended: keep §11**; reopen only when an
  adaptive-grid simulator is a named customer.
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D6 — the `saturated_bounds` fix (§5.2).** As a Phase 8 filler under a
  new number (recommended — S, Sonnet, no dependencies, and it should be in
  `1.0.0b3` since `1.0.0b2` carries the defect), or as a patch release
  before Phase 8 opens, or held for Phase 9. And the measure: the
  minimiser's logarithmic rule (recommended) or the prior's CDF.
  **Recommended: the filler, the logarithmic rule.**
  **Ruled 2026-12-24 (Peter): a Phase 8 filler** — W8.18, with the minimiser's logarithmic rule as recommended.

- **D7 — state channels (H4, §5.3).** The recipe into W8.4's docs and the
  question into W8.3. **Recommended: yes to both**; the NESS opacity test
  stays outside the plan as science.
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D8 — the October prototype code: found, so the question is now where
  it lives.** `code/emulator_poc/` and `code/emulator_poc2/` arrived in the
  folder on 24 December (code, trained weights, saved results, figures —
  about 50 MB and 15 MB, binary weights among them, so not for git: ground
  rule 7). W8.3's probe ports `error_modes` and the E3 loop (some sixty
  lines) onto the PHOENIX twin; it does not need the toy itself. **Recommended:
  the folder stays outside the repository as the record; W8.3 cites it by
  name and date, as this memo does.**
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D9 — the two joint-noise items (§5.4).** Phase 9's first wave
  (recommended: they are independent of everything in Phase 8, Phase 8
  already holds eighteen items and this memo's proposed filler, and the
  second is an Opus M–L with a §4.4 row), or the small one pulled into
  Phase 8 as a filler. And its form: a declared `channel_scale=`
  (recommended; the only form consistent with `route`'s exactness rule) or
  detected proportionality. **Recommended: Phase 9, declared.**
  **Ruled 2026-12-25 (Peter): as recommended — the two joint-noise items open Phase 9, with a declared `channel_scale=`.**
- **D10 — the semiseparable route as the cross-dataset model-error term.**
  If D2's probe finds a per-dataset GP component insufficient for emulator
  error, the semiseparable route is the noise-side remedy and the shared
  modes the model-side one. Should W8.3's memo name both and leave the
  choice to W9.y's worked example, or should W9.y be pulled forward to
  sit beside W8.4? **Recommended: W8.3 names both; W9.y stays in Phase 9**
  — W8.4 can ship on the model-side route, which needs no contract change.
  **Ruled 2026-12-24 (Peter): yes — W8.3 names both; W9.y stays in Phase 9.**
- **D11 — the Kronecker solver (§5.5).** With the cube in Phase 9, after a
  probe of how separable real variance maps are (recommended); a new
  `KroneckerGP`, not the SKI slot; written in-house, `luas` cited and not
  adopted (jax only, no missing values, three backends required here).
  **Recommended: as drafted.**
  **Ruled 2026-12-25 (Peter): as recommended — with the cube in Phase 9, after the probe of how separable real variance maps are, as an in-house `KroneckerGP` (`luas` cited, not adopted).**
- **D12 — the prediction group (§5.6).** Phase 9's housekeeping
  (recommended — the viewer's reconstruction works meanwhile), or a Phase 8
  filler if the viewer is wanted for collaborators on the U Ant paper.
  **Recommended: Phase 9, unless the paper wants it.**
  **Ruled 2026-12-24 (Peter): a Phase 8 filler — W8.19.** The U Ant paper's figures want the model on its own grid from the archived runs, whether or not collaborators use the viewer; the item lands before W8.2's example is written.
- **D13 — where the viewer lives, and the marimo companions.** The viewer
  in a repository of its own (or the paper's), linked from the results
  page; the kernel-priors companion deferred until W8.5's D13 gives a slim
  install; nothing added to the docs build now. **Recommended: as stated.**
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D14 — the native-pixels paragraph (§5.7).** As a hook on W8.11
  (recommended), or a line for W8.13. **Recommended: W8.11.**
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D15 — the Phase 9 reading.** The composition audit, semi-amortised
  inference, stochastic Bayes factors (for W9.D) and the convergence graph
  go on the list read when Phase 9 is drafted; H5 (the tailed proposal)
  goes to W8.3 now; the population page gains the shared-calibration
  sentence at the next housekeeping. **Recommended: yes to all three.**
  **Ruled 2026-12-24 (Peter): as recommended.**

- **D16 — the truncated reading-list entry.** Is arXiv:2610.18945
  (Stevenson, Bürkner, Heathcote and Radev) the paper meant?
  **Ruled 2026-12-24 (Peter): yes, that is the paper.**

- **D17 — the U Ant paper and the opacity set (§2.12).** The dust-opacity
  note puts the spread between plausible optical-constant sets at factors
  of 2–10 in the millimetre. Should the paper's preparation (Phase 8's D12)
  record that the opacity set is compared or marginalised over, with
  W8.6's `compare` as the tool, or is that a science choice to leave out of
  the plan? **Recommended: one sentence under D12's preparation list**; it
  changes no item.
  **Ruled 2026-12-24 (Peter): yes** — the sentence is in Phase 8's D12.

## 7. What was not done

- **Not rerun:** the second October study (`emulator_poc2` — its saved
  results were read against the note); the first study's hybrid and
  neural-field fits; the three December scripts (read, not run; the
  folder's `RESULTS.md` reports them reproduced); the run-explorer
  notebooks and `make_ampere_runs.py`.
- **Not read:** the papers behind the notes (arXiv:2611.09198, 2612.24439,
  2612.37245) and the thirteen of the reading list, beyond the five
  abstracts a fetch agent returned; `luas`'s code.
- **Read only in part:** `supporting/compositional-sbi.md` (the summary,
  the audit and the nine papers) and `combining-heterogeneous-spectra.md`
  (the summary). **Not opened:** `diffusion-priors.md`,
  `functional-diffusion-vs-gps.md`, `functional-data-2026-update.md`,
  and `enfr-and-cfnpe.md` (`scoring-rules-and-losses.md`,
  `dust-opacity-gaps.md`, `vecchia-correlation-embeddings-plan.md` and
  `pgmuvi-multiband-gp.md` were read afterwards: §2.12) — the README files each as
  background, low priority or already ruled, and no crosswalk finding
  rests on them.
- **Not tested:** an unobserved channel on a grid of its own through
  lowering on torch and jax (§2.5 has the same-grid case); a GP noise component as an emulator-error model (§2.1a); the
  run-explorer against a current run.

## Appendix A. The runs made for this memo

All on `519ceaa` (the dev environment unless a run says otherwise); none is in the repository
beyond this listing.

**A.1 An unobserved channel through the training set (§2.5).**

```python
import os, tempfile
import astropy.units as u, numpy as np, scipy.stats as st
from ampere.core import (Dataset, DatasetCollection, FittingProblem, Instrument,
                         Model, ModelResult, Parameter, Spectrum)
from ampere.results import read_training_set, write_training_set

GRID, FINE = np.linspace(1.0, 4.0, 6), np.linspace(0.5, 100.0, 40)

class Two(Model):
    def __init__(self):
        self.register_buffer("grid", GRID, unit=u.micron)
        self.register_buffer("fine", FINE, unit=u.micron)
        self.register_parameter(Parameter("norm", st.loguniform(0.5, 2.0)))

    def evaluate(self, **values):
        ctx = self.context(values)
        return ModelResult({
            "sed": Spectrum(ctx["grid"] * u.micron, ctx["norm"] * ctx["grid"] ** -1.0 * u.Jy),
            "state": Spectrum(ctx["fine"] * u.micron, ctx["norm"] * ctx["fine"] ** -2.0 * u.Jy),
        })

obs = Spectrum(GRID * u.micron, GRID ** -1.0 * u.Jy, uncertainty=np.full(6, 0.02) * u.Jy)
problem = FittingProblem(
    Two(), DatasetCollection({"sed": Dataset(obs, Instrument(channel="sed"), label="sed")}), seed=1)
batch = [problem.simulate(observe=True) for _ in range(3)]
path = os.path.join(tempfile.mkdtemp(), "t.nc")
write_training_set(path, batch, problem)
ts = read_training_set(path)
print(ts.channels, ts.result(0)["state"].values.shape)
# ('model.sed', 'model.state') (40,)
```

**A.2 The default start on the reproduction's problem (§2.4).** The
`Line` model and data of `code/saturated_bounds_loguniform.py`, then
`EmceeEngine(problem)._ensemble_start(None, 32, checked)` with `checked` the
identity, reading `_start_kind` and `_start_fallback`: truth 0.008 gives
`mixed` / `model.norm` with a walker spread of 0.119 dex in the norm; truth
0.05 gives `optimum` / `None` with a spread under 0.001 dex. (A private
method called directly — a probe, not a pattern for the item's test, which
should read `ampere_start_kind` from a run.)

**A.3 The error models the October study did not run (§2.1a).** Run from
the working copy that `code/emulator_error_rerun/run.py WORKDIR` leaves
(it regenerates `data.npz` and writes `same_stars.json`); the modules are
the folder's `emulator_poc`, untouched.

```python
import json, os, sys, time
import numpy as np
work = os.path.abspath(sys.argv[1]); poc = os.path.join(work, "emulator_poc"); sys.path.insert(0, poc)
import jax, jax.numpy as jnp
import experiments as X
I, S, T, O = X.I, X.S, X.T, X.O
data = T.load_data()
model = T.load("pca_box", data)
pred = X.native_predictor(model, chunk=8)
th_ho, y_ho = data["theta_test_box"], data["y_test_box"]
r_ho = pred(th_ho) - y_ho                      # held-out residuals, native grid, log10
r0 = r_ho - r_ho.mean(0)
evals, evecs = np.linalg.eigh(r0 @ r0.T); order = np.argsort(evals)[::-1]
def modes(K): return (evecs[:, order[:K]].T @ r0) / np.sqrt(len(r0))
frac = np.cumsum(evals[order]) / evals.sum()
print("variance fraction in K modes:", {K: round(float(frac[K-1]), 3) for K in (4, 16, 64)}, flush=True)
NHO = 100
yp_ho, yt_ho = jnp.asarray(pred(th_ho[:NHO])), jnp.asarray(y_ho[:NHO].astype(np.float64))

def diag_sigma(ds):
    out = []
    for op in ds.ops:
        f = jax.jit(jax.vmap(lambda y: op(y)))
        d = np.asarray(f(yp_ho)) - np.asarray(f(yt_ho))
        out.append(jnp.asarray(np.sqrt((d ** 2).mean(0))))
    return out

def run(tag, stars, seed0, exact_fits, counter=None):
    res = {k: [] for k in ("diag", "modes4", "modes64")}
    for i, theta in enumerate(stars):
        rng = np.random.default_rng(seed0 + i) if counter is None else np.random.default_rng(50000 + 3 * i + 1)
        ds = I.make_dataset(theta, rng, sampling_kw=X.PERTURB)
        u_true = S.to_unit(theta); ex = exact_fits[i]; p_ex = np.asarray(ex["p"]); sd_ex = np.asarray(ex["sd_u"])
        em = X.subset_emulator(model, np.unique(np.concatenate([op.native_used for op in ds.ops])))
        def rec(p, cov):
            sd = np.sqrt(np.diag(cov))[:4]
            return dict(z=((p[:4] - u_true) / sd).tolist(), shift=((p[:4] - p_ex[:4]) / sd_ex).tolist(), ratio=(sd / sd_ex).tolist())
        s = diag_sigma(ds)
        ds2 = I.Dataset(ds.ops, ds.samplings, ds.d, [jnp.sqrt(a ** 2 + b ** 2) for a, b in zip(ds.sigma, s)], ds.truth)
        p, cov, _ = I.fit(ds2, em, jnp.asarray(p_ex), iters=200); res["diag"].append(rec(p, cov))
        for K in (4, 64):
            m = modes(K)
            p, cov, _ = I.fit(ds, em, jnp.asarray(np.concatenate([p_ex, np.zeros(K)])), iters=200, err_modes=m)
            res[f"modes{K}"].append(rec(p, cov))
        print(tag, i, {k: np.round(v[-1]["z"], 2).tolist() for k, v in res.items()}, flush=True)
    for k, v in res.items():
        z = np.array([r["z"] for r in v]); sh = np.abs([r["shift"] for r in v]); ra = np.array([r["ratio"] for r in v])
        print(f"{tag} {k:8s} rms z {np.round(np.sqrt((z**2).mean(0)),2)} med|shift| {np.round(np.median(sh,0),2)} width {np.round(np.median(ra,0),2)}", flush=True)
    json.dump(res, open(os.path.join(work, f"probe_{tag}.json"), "w"))

same = json.load(open(os.path.join(work, "same_stars.json")))
# check the data are the ones the exact fit saw: refit-free check via the stars
stars = X.pick_stars(16); assert np.allclose(stars, same["stars"])
run("same", stars, 1000, same["fits"]["exact"])
```

**A.4 The proportional-noise whitening identity (§2.6).**

```python
import numpy as np
rng = np.random.default_rng(3)
T, N = 4, 60
x = np.sort(rng.uniform(0, 10, N))
Kx = np.exp(-np.abs(x[:, None] - x[None, :]) / 1.3)
L = rng.normal(size=(T, T)); B = L @ L.T
s2 = rng.uniform(0.3, 3.0, T); d = rng.uniform(0.01, 0.2, N)
K = np.kron(B, Kx) + np.kron(np.diag(s2), np.diag(d))        # channel-major ordering
y = np.linalg.cholesky(K) @ rng.normal(size=T * N)
def dense(K, y):
    C = np.linalg.cholesky(K); z = np.linalg.solve(C, y)
    return -0.5 * (z @ z + 2 * np.log(np.diag(C)).sum() + len(y) * np.log(2 * np.pi))
ref = dense(K, y)
Bp = B / np.sqrt(np.outer(s2, s2)); lam, Q = np.linalg.eigh(Bp)
Y = (y.reshape(T, N) / np.sqrt(s2)[:, None]); R = Q.T @ Y      # whiten channels, rotate
tot = sum(dense(lam[k] * Kx + np.diag(d), R[k]) for k in range(T)) - 0.5 * N * np.log(s2).sum()
print("item 1 whitening: dense", round(ref, 8), "rotated", round(tot, 8), "diff", abs(ref - tot))
# item 1 whitening: dense -270.35167369 rotated -270.35167369 diff 3.4e-13
```
