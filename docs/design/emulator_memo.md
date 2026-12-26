# The emulator memo: from a training set to a model, and what the emulator's own error costs

*Drafted 2026-12-24 by Fable (an agent working for the orchestrating session,
which reviews this draft) as work item W8.3 (`WORK_ITEMS.md:4440`), on branch
`w8.3-emulator-memo` stacked on `phase8-phoenix-twin-repair` (`e43698c`) — the
repaired PHOENIX twin every probe here measures against. It follows the form
of `amortised_evidence_memo.md` and `design_intake_memo.md`: the answer first,
claims checked against the code with file and line, options with costs, a
numbered decision list, and a section saying what was not done. As drafted it
changed no ruled item and proposed only. The code behind it is
example-level, under `examples/emulator_probes/`; there is no package code.*

*Revised 2026-12-25. Peter ruled §9's decisions that day, and a Fable
adversarial review of §2 and §4 (two blockers, fifteen should-fix) was applied
in the same revision with his agreement: "the review" below is that one.
`WORK_ITEMS.md`'s W8.4 was amended from §10. No frozen contract is changed;
what needs one is listed in §9.1, ruled later the same day and left to W8.4
to make.*

*Evidence classes, used throughout and never mixed: **[code]** read in this
repository at the line cited; **[run]** run here on this branch, with the
command in the appendix; **[toy]** a result of the October and December
prototypes as reported in `design_intake_memo.md` §2 — three to five
parameters, MAP-plus-Laplace posteriors, 6 to 16 stars, not ampere code;
**[lit]** a paper as quoted in `sbi_state_of_the_art_2026.md`, not read for
this memo; **[proposal]** a design choice made here — ruled where §9 says so.*

*One thing is pending and is stated wherever it matters: the error-model
probe's fits — 256, and 64 more for the fifth row — are **prepared and
smoke-tested, not run** (§8). The default error model (D7) is therefore
chosen after them, by a reading rule that is ruled in advance (§4.5).*

## 0. The short answer

**The contract.** An emulator in ampere is three things: an *artefact* (the
trained arrays — a basis, a head, each channel's native grid, the box of
inputs it was trained on — and one provenance record), a *stage* (the
artefact's arithmetic written once against `ArrayOps`), and a *model*
(`EmulatedModel`: one parameter per simulator input under the simulator's own
names, one channel per trained channel, the trained arrays as buffers).
`train_emulator` takes a bank — a problem and a budget, or one or several
`results.md` §11 training sets, or `(θ, ModelResult)` pairs from a library
ampere did not simulate — and returns the model with a report. The artefact is
saved as arrays plus JSON to a file the user names, which records its own
ingredients; the artefact store is left out of W8.4, with the door open (D4).
The PHOENIX prototype fits this contract: rebuilt over a sketch of it, the
twin's problem has the same `log_prob` to the last digit on the reference
backend and on jax (§A.1) **[run]**, and a §11 training set goes through to a
trained model (§A.2) **[run]**.

**Four things the prototype taught that the item text did not say.**
(1) The prototype uses its emulator as a *stage inside* a hand-written model —
luminosity, distance and extinction are analytic and are not emulated — so
the contract has that use as well as the whole-model one (D1). (2) The
prototype's trained arrays are plain attributes, not buffers, so **its model
hash does not move when the weights do** (§A.1, check 4) **[run]**; as
buffers they are in the model hash with no new machinery (D3). (3) "The spec
hash invalidates a stale emulator" (W8.4's text) named the wrong hash: the
spec hash is the *problem's* merged parameter declaration, instrument and
noise parameters included, and an emulator is trained once and used in many
problems; what is compared is the simulator's model fingerprint
(`ampere/results/provenance.py:606`) without its priors, plus the parameter
names and units, when an artefact is loaded beside its simulator (D3). (4)
`train_emulator(model, prior, budget)` cannot be the signature as written:
`simulate_many` and the training-set writer are the *problem's*
(`ampere/core/dataset.py:3424`, `ampere/results/training.py:376`), and the
PHOENIX library was never simulated by ampere at all (D2).

**The architecture.** The table (§3) separates the basis from the head and
carries a no-training local surrogate as the row every emulator must beat.
"Answers on any sampling" is a property with a declared native range and
resolving power: a fixed-grid basis with interpolation has it (§A.1, check 3,
including the two refusals) and so does a coordinate decoder. What selects
between them is the *bank's* sampling — whether it resolves the narrowest
feature any instrument will see, and whether its samples share a grid.
As ruled, W8.4 ships the PCA basis with GP and MLP heads and the
baseline row; a coordinate basis waits for a library that fails one of the
two tests (D5, D6).

**The error model.** Five routes are assessed (§4). The one that needs no
contract change and is correlated across datasets by construction is the
shared coefficients on the model's native output; with a basis-plus-head
emulator the modes are the basis and the scale comes from the head's
predictive standard deviation. It runs today — 18 free parameters on the twin,
a gradient through the coefficients on jax (§A.1) **[run]**. But measured here,
before any fit, **the GP head's own variance is not calibrated as it comes**:
on the two retrained emulators the held-out weight errors are 2.2 and 2.5
predictive standard deviations rms, the failure is concentrated in one region
of the box on one of them (8.7 at 5100 K, below 0.8 from 5900 K upwards), the
errors are correlated across components, and 10 % and 8 % of the held-out
residual variance lies outside the basis altogether (§4.4) **[run]**. So the
variance is not used raw: it is calibrated on held-out nodes and residual
modes are added for what the basis cannot reach (D8, ruled); the shape of the
calibration is left to W8.4's study, because a factor per component would not
repair what was measured. Which route is the *default* waits for the fits
(D7).

**Acceptance is two quantities** (§5), as ruled (D9): the posterior shift the
emulator induces with no error model (a median under 0.25σ of the exact
fit, from converged fits on at least 32 objects), and, under an error model,
calibration within the band 32 objects can resolve with a median widening
no larger than 1.5 (above which the report says retrain).

**The probe.** `examples/emulator_probes/error_probe.py` retrains the twin
without each hold-out's nodes from the cached PHOENIX files (no download),
builds the probe's own problem, fits one object under one error model, and
has a resumable driver and a summariser. A smoke test of four fits ran
(§8.4). It found that the ensemble's default start fails outright on the
sixteen-parameter coefficients problem (repaired in the script), that none
of the four fits converged in 3000 steps, and that the full 256 at a budget
likely to converge are **about 57 hours run serially, 14 as four drivers**,
with about 26 serial hours more for the fifth row — more than the item
assumed. As ruled (D15), a single NUTS trial comes first, then the first
quarter with two drivers; the plan is in §8.5.

**The three points the review left open are ruled too** (§9.1, late on
2026-12-25): a run names its emulator readably through a conditional attribute
(O1), and `results.md` §11 is amended in two places (O2, O3). W8.4 makes those
amendments; this branch makes none.

## 1. What is true today

Checked on this branch (`phase8-phoenix-twin-repair` plus this item's
commits).

| Claim | Against the repository |
| --- | --- |
| The prototype is a PCA of `log10` unit-bolometric spectra with one GP per weight over (Teff, log g, [Fe/H]); two channels on native grids of 582 and 387 points | **[code]** `examples/phoenix_star/emulator.py:3–22`; the arithmetic is `log_shape` (`:172–186`), written against `ArrayOps` so the three backends run one sequence of operations |
| The committed file has 10 components and a box of 5000–8000 K, log g 4–5, [Fe/H] 0–0.5 | **[run]** §A.1, check 1 |
| The twin answers on any requested grid by interpolating its fixed-grid output, and extrapolates beyond 5.5 micron as λ⁻² | **[code]** `emulator.py:266–309` (`channel_plan`), `phoenix_star.py:311–318` (`compile_for` adopts the negotiated grid) |
| The emulator's weights are **not** buffers | **[code]** `emulator.py:395` and `phoenix_star.py:288` keep `self.arrays` as an attribute; only `feh` and `distance` are registered (`phoenix_star.py:286–287`). **[run]** the model hash is unchanged when the weights are perturbed by 1 % (§A.1, check 4) |
| A buffer is in provenance | **[code]** `ampere/core/parameter.py:4165–4183` ("an array attribute that is never registered… will not… appear in provenance"); `ampere/results/provenance.py:504` (`buffer_fingerprint`), `:606` (`model_fingerprint`), `:765` (`model_hash`) |
| A per-model identity that two backends share already exists, for exactly this purpose | **[code]** `provenance.py:633–656`: `neutral_model_identity` and `model_identity_hash` — "a reference-backend emulator and a torch fit of the same declaration can be recognised as candidates for one another… offering a cached artefact… never silently serving one" |
| The native twins declare `DIFFERENTIABLE = True`, `BATCHABLE = False` | **[code]** `emulator_torch.py:43–47`, `emulator_jax.py:31–35` |
| A model that engages with a requirement it cannot honour must raise | **[code]** `ampere/core/transform.py:1554–1580` (`Model.compile_for`); a requirement states coverage and density per interval, `AxisRequirement.segments` (`:578–588`) |
| The training set stores every channel of every model, θ under merged names, failures, and the problem's spec and model hashes | **[code]** `ampere/results/training.py:376` (`write_training_set(path, simulations, problem)`), `:635–644`, `:914–1039` (`TrainingSet`: `theta`, `failed`, `channels`, `result(i)`, `spec_hash`); `results.md` §11 (`:1342–1470`) |
| One grid per channel per set is enforced, and gaps are NaN | **[code]** `training.py:281–304` ("Write one set per grid", `:303`); `:35` ("NaN is native") |
| An appended batch must come from the same model as well as the same prior | **[code]** `training.py:518–529` (the model-hash check, W3.12). **[run]** §A.2, check 6: a batch from the same simulator on another grid is refused *on the model hash*, before the grid is looked at |
| `simulate_many` simulates at given θ as well as at prior draws | **[code]** `ampere/core/dataset.py:3428` (`values=`), `:3461–3464` |
| A problem needs at least one dataset | **[code]** `dataset.py:1785` ("a DatasetCollection needs at least one dataset") |
| The artefact store is built for SBI | **[code]** `ampere/results/artefacts.py:156–182`: `ArtefactKey` has `prior_hash`, `model_hash`, `data_hash`, `layout`, `method` ("npe", "nle" or "nre"); an entry is one object pickled to `<digest>.pkl` with a JSON sidecar (`:441`, `:500`, `put` from `:510`), and `get`, `put` and `train_or_load` (`:660`) take an `ArtefactKey` |
| `SBIEngine(training_set=…)` writes a set and does not read one | **[code]** `ampere/inference/_sbi.py:1498–1502` ("Write the simulated pairs to this netCDF path"), `:3009–3010` (every chunk of every round), `:3067–3074` (written, then appended to); nothing under `ampere/inference` calls `read_training_set` |
| Capability flags are read off the class; there is no lowering of a model | **[code]** `dataset.py:5028` (`getattr(type(model), "BATCHABLE", False)`); `ampere/core/lowering.py` registers prior families (`:296`) and bijections (`:368`) only |
| `FractionalModelNoise` is diagonal; `GaussianProcessNoise` and `JointGaussianProcessNoise` are the correlated components | **[code]** `ampere/backends/reference/noise.py:109` (a subclass of `IndependentNoise`; torch `:314`, jax `:146`); `ampere/core/likelihood.py:2156`, `:2807`; `FractionalModelGPNoise` composes the two (`reference/noise.py:164`) |
| `FixedCovarianceNoise` with `family="student_t"` is W8.16, not yet landed | **[code]** `WORK_ITEMS.md:4876–4905` |
| The ensembles start from the optimiser's mode by default, and a run carries a convergence verdict | **[code]** `ampere/inference/_emcee.py:123–136`; `ampere/results/diagnostics.py:1069` (`check_convergence`: R-hat below 1.1 and bulk ESS at least 100 on every variable) |
| The twin's own torch NUTS run took five hours and did not converge | **[code]** `phoenix_star.py:111–120` — recorded with the *previous* emulator and flux constant, and not re-run (`:81–86`) |
| The 157 PHOENIX files are in this machine's astropy cache | **[run]** `is_url_in_cache` true for all 157 (949 MB); the probe's `train` refuses to start otherwise |

## 2. The contract

`examples/emulator_probes/contract.py` is this section written down far
enough to run. W8.4 builds the package class; the sketch is not its
implementation and several of its choices are the sketch's limits, not
proposals: a three-input GP fit borrowed from the prototype; NaN samples
dropped; an input's default prior uniform over the box and not the training
proposal's (`contract.py:337`); the box taken as the minimum and maximum of the
draws; the inputs sorted by name; an even power standing in for the protocol's
`absolute` in the variance (`:264–265`); the head evaluated once per bound
channel instead of once per θ (`:418`).

### 2.1 Three objects

- **The artefact** — what training leaves behind, as plain arrays and one
  record: the input names in order and the box they were trained on; a
  channel table (name, container kind, native grid with its unit, value unit,
  the transform applied before the basis was fitted, the declared native
  resolving power, the channel's slice of the output vector); the basis; the
  head; the report (§2.5). No pickled object: arrays in an `.npz` and a JSON
  sidecar, on the pattern of the prototype's `.npz` with a JSON string inside
  (`emulator.py:156–162`), and `EmulatorArtefact.from_phoenix` reads the
  committed file into the proposed layout unchanged.
- **The stage** — the artefact's arithmetic on one array namespace: the
  head's prediction of the basis weights at the inputs, then the basis. One
  definition serves the three backends, as W8.4's text asks and as the
  prototype already does. The stage is what a hand-written model calls.
- **The model** — `EmulatedModel(artefact, priors=…, error=…)`, a
  `ampere.core.Model`.

**How the three backends' classes arise.** `EmulatedModel` is a `Model` subclass
of its own, with the stage in `ampere.core` and one class per backend under the
one name (`ampere.core`, `ampere.backends.torch`, `ampere.backends.jax`), the
capability flags class attributes as the engines read them (§1).
`train_emulator` returns the reference class; each backend's class is built
from the artefact. `device=` and `dtype=` are per instance on torch and jax,
with the head's variance arithmetic in float64 whatever the dtype. It is
*not* a `PortableModel` (`ampere/core/transform.py:1611`), which fits neither
the channels nor the placement: that base takes one `wavelength` grid for all
its channels, emits spectra in Jy, calls `_flux(grid, context)` without saying
which channel it is for, and "carries no per-instance dtype: `DEVICE` stays
`"cpu"`" (`:1666`). Nothing here changes a §4 contract.

### 2.2 What `EmulatedModel` presents

- **Parameters.** One per simulator input, **under the simulator's own
  names**, so a problem swaps the simulator for its emulator without touching
  priors, ties or results (the plan's "model interchangeability" hook,
  `DEVELOPMENT_PLAN.md:1085`). A prior not given defaults to the training
  proposal's; a prior whose support leaves the trained box draws a loud,
  package-named warning that names the fix (the W5.32 (j) rule — a silent
  extrapolation is a silent fallback). The warning covers the prior's support
  and nothing else: outside the box a GP head's mean reverts to the training
  mean and its slope vanishes, so a sampler that gets there meets a flat
  surface and no error. An input can be held fixed or kept as a
  buffer and promoted later, as the twin's `feh` is (`phoenix_star.py:286`).
- **Channels.** One per trained channel, under the simulator's channel names,
  on the native grid until `compile_for` adopts a negotiated one (§3.2).
  Channels no dataset observes are emulated too (§6.3).
- **Buffers.** Every array the output depends on: the basis, the head's
  arrays (with the variance's factor when `error=` asks for it), each channel's
  native grid, the calibration of §4.4 (factors or matrix) and the residual
  modes. This is what puts the emulator in the model hash (§1) and what moves
  with device and dtype.
- **`describe()`.** Everything else that changes the output and is not an
  array: the artefact's schema, the architecture's name and version, each
  channel's transform and units and its slice of the output vector, the input
  order, the box, the error mode. The sketch has no `describe()` and applies
  `10**` whatever the artefact's transform says (`contract.py:423`), so there a
  changed transform would change neither the output nor the hash; the package
  class applies the declared transform and hashes it.
- **Flags.** `BACKEND` on each backend's class; `DIFFERENTIABLE = True` on
  torch and jax, which is the point of the exercise, and `False` on the
  reference class; `DEVICE` as any native model.
  `BATCHABLE` is `False` on the prototype and is `True` on all three package
  classes: an emulator is the one model whose batched evaluation is certain to
  be whole-array arithmetic, and the batched path (`simulate_many`, the
  amortised routes) is where its speed is collected (D14). On torch and jax the
  flag is honoured through `vmap`; on the reference backend it has an effect
  only where `evaluate_batch` is implemented too (`dataset.py:5028–5030`), so
  the reference class implements it.
- **Gradients.** On torch and jax the gradient is the exact derivative of the
  emulator's own arithmetic (the head's mean, and with `error=` the term
  `s_k(θ) e_k`) by automatic differentiation; it is not the simulator's
  derivative, and nothing checks it against one. The reference class declares
  `DIFFERENTIABLE = False`. An emulator of a foreign model (W8.0) is
  differentiable whatever that model declared.
- **The error model**, when it is carried on the model: `error=` adds the
  coefficients as parameters (§4.3).
- **As a stage.** The same object exposes the stage, so a hand-written model
  emulates only what is expensive. The twin is the case: `PhoenixStar` owns
  `teff` and `logg` as parameters and `feh` as a buffer, calls the emulator
  for the unit-bolometric shape, and applies luminosity, distance, CCM89 and
  the λ⁻² extrapolation itself (`phoenix_star.py:330–341`). Emulating those
  too would turn a three-input emulator into a seven-input one for nothing.
  The rule for the docs: *emulate the expensive stage, keep the analytic
  ones*. W8.4's carbon star has the same split (the Hyperion run against the
  luminosity and distance scaling). **A hand-written model adopts a stage
  through one call that registers its buffers and its error parameters and
  contributes its `describe()` entry; the stage computes from the model's
  buffers.** The sketch does neither: its star registers both by hand
  (`contract.py:456–464`), which is how the prototype came to have weights
  outside its hash, and its arithmetic reads a second copy of the arrays
  (`self.stage.arrays`), which can diverge from the buffers and, closed over in
  a jitted function, is the plan's §7 trap for large constants.

### 2.3 `train_emulator`: what it takes and returns

The item's text writes `train_emulator(model, prior, budget, architecture=…)`.
Against the code that signature cannot stand: a model does not simulate a
budget or write a training set — the problem does — and a problem needs a
dataset (§1). **[proposal]**

```python
emulated = train_emulator(
    source,                 # a FittingProblem | a TrainingSet or path | a sequence of them
                            # | an iterable of (theta, ModelResult) pairs
    *,
    model="model",          # which of the problem's models to emulate
    budget=None,            # with a problem: how many simulations to draw
    proposal=None,          # default: the prior (§6.4)
    architecture=Architecture(basis="pca", head="gp"),
    channels=None,          # default: every channel in the bank, observed or not
    basis_groups=None,      # which channels share a basis (§6.3)
    transform=None,         # per channel; default log10 for a positive channel
    native_resolution=None, # per channel; default from the grid (§3.2)
    holdout=0.2,            # the share of the bank kept for the report
    bank=None,              # with a problem: the path the training set is written to
    seed=None,
)                           # -> the reference backend's EmulatedModel
emulated.artefact           # the arrays and the record
emulated.report             # held-out error per channel, against the baseline row;
                            # the head's calibration, pooled and by region;
                            # the share of residual in the basis
emulated.artefact.save(path)                 # arrays and a JSON sidecar, no pickle
EmulatedModel.load(path, simulator=None, …)  # on any backend's class (§2.4, §2.5)
```

Three routes in, one object out:

1. **A problem and a budget.** `train_emulator` calls `simulate_many`, writes
   the §11 set *first*, to the path the user names (`bank=`, required on this
   route), and trains from the file. The bank therefore always exists on disk
   before anything is trained on it, which is what a second customer needs —
   Phase 9's evidence engine, and SBI once it can read a stored set, which it
   cannot today (§6.1). `train_emulator` stamps the set with how θ was drawn, a
   root attribute `ampere_proposal` (`"prior"`, or a description of the
   proposal); nothing in a training set says so today.
2. **One or several training sets.** What §A.2 runs. Only the named model's
   own parameters are inputs: the bank's `theta` also holds the instruments'
   and the noise models' parameters (in the probe,
   `rvs.instrument.calibration_scale.scale` and `sed.likelihood.f`), and the
   emulator of the model takes none of them.
3. **Pairs from outside.** The PHOENIX library is 157 files from Göttingen,
   not a `simulate_many` budget, and writing it as a §11 set would need a
   problem and `Simulation` objects it never had. Layer 1 of §11 (a plain
   `(θ, ModelResult)` pair, `results.md:1350–1375`) is the entry for such a
   library. This route has no spec hash to record; the record carries a
   user-given source instead, as the committed file's does (file list,
   PHOENIX version, date), and a digest of the pairs' content.

A practical consequence of route 1 that the docs must state: the bank is on
the grid *that problem* negotiated, so the emulator's native grid is that
grid. Build the bank from a problem whose instruments ask for the finest
sampling the emulator will ever be asked for — or from a model that computes
on its own native grid — not from the first problem to hand.

### 2.4 Storage and versioning

- **A file the user names** (D4, ruled 2026-12-25). `EmulatorArtefact.save`
  writes the arrays to an `.npz` and everything else to a JSON sidecar beside
  it; `EmulatedModel.load` reads the pair back on any backend. No pickle, for
  any head: an MLP's weights are arrays and its shape is a record, so the
  reference backend loads what torch trained.
- **The file records its own ingredients** (§2.5) and a digest of its arrays,
  so a mismatch is found at load: arrays that are not the ones the sidecar
  describes, a newer schema, an unknown architecture — each refused by name —
  and a simulator that has moved (§2.5, Staleness).
- **The bank is a path recorded in the sidecar**, with the set's hashes. It is
  the user's file, in §11's format, and is not copied into the artefact.
- **The artefact store is left out of W8.4.** As it stands it cannot hold an
  emulator without a pickle: an entry is one pickled object under an
  `ArtefactKey` that hashes observed data, an encoding layout and an SBI method,
  none of which an emulator depends on (§1), and it has no entry for a netCDF
  bank at all. **The door stays open.** Emulators in the store are a named
  possible follow-on (§10): an entry kind that is not a pickle and a protocol
  for keys (`digest()`, `ingredients()`) of which the emulator's would be a
  second, which is a `results.md` amendment with a decision-log row. Nothing in
  the file format above has to change for it.
- **Nothing retrains silently.** With no store there is no key and no miss:
  training happens when `train_emulator` is called and at no other time. On
  route 1 it announces the budget before it simulates.
- **A schema integer** on the artefact (`EMULATOR_SCHEMA_VERSION`) and a name
  and version per architecture.
- **The MLP head's activation is one the protocol expresses.** `ArrayOps` has
  `exp`, `clip`, `log1p`, `where`, `sqrt` and `absolute` and neither `tanh` nor a
  matrix product (`ampere/core/kernels.py:194–343`), and it is a §4 protocol.
  So W8.4's MLP uses SiLU (through `exp`, its argument clipped) or ReLU
  (through `clip`), SiLU the default because its gradient is continuous; its
  matrix products are written with `sum`, or with the arrays' own `@` as the
  sketch does. `tanh` would be an amendment to the protocol and is not asked
  for.

### 2.5 What provenance carries

- **In the artefact's record:** the bank — each training set's path,
  `ampere_spec_hash` and `ampere_model_hash`, the number of samples used,
  failed and dropped, the proposal, the budget, the seed and `holdout`, or the
  user-given source and the content digest on route 3; the simulator's
  `model_fingerprint` and its backend-neutral
  `model_identity_hash`, and the label (`model=`) it had in its problem; the
  architecture, its version and its settings; the library versions, which
  §7 of the plan asks of any trained artefact and `ArtefactKey` already
  carries; the channel table with the declared native resolutions; the
  **report** — held-out error per channel (rms and maximum, in
  the transform's units and as a fraction), the same for the baseline row,
  the share of held-out residual variance inside the basis, the head's
  held-out calibration pooled and by region of the box (§4.4), and the
  acceptance quantities when they have been measured (§5); and which error
  model the report recommends.
- **On a run:** the hash moves with the emulator and nothing new is needed for
  that. The trained arrays are buffers and the configuration is `describe()`
  (§2.2), and `model_fingerprint` reads both (`provenance.py:606–631`). But a
  run stores *digests*: `ampere_model_hash` and `ampere_model_identity_hashes`
  and no readable description of a model. A results file can therefore be
  compared with an artefact in hand and cannot say which artefact it used, on
  what it was trained, or that no error model was declared. Whether it should
  was open and is ruled (§9.1, O1): W8.4 writes a conditional
  `ampere_emulators` attribute. Until it lands, the artefact file is the record
  and the user must keep it.
- **Staleness.** W8.4's text said "the spec hash in provenance invalidating a
  stale emulator loudly". The comparison that means something is between the
  simulator *as it is now* and the simulator the bank was drawn from, and not
  on the whole of `model_fingerprint`: that includes the parameters' `to_spec()`,
  hence every prior, value and `fixed` flag (`provenance.py:628`,
  `ampere/core/parameter.py:3146–3159`), so narrowing a prior on the simulator
  would read as a stale emulator — the objection to the spec hash again, and
  the reason `model_hash_fingerprint` strips the same entry
  (`provenance.py:726–762`). So: **the fingerprint without its `parameters`
  entry, plus the parameter names and units**; the proposal is recorded and
  compared separately.
- **Where it fires.** `emulated.check_against(simulator)`, called by
  `EmulatedModel.load(path, simulator=…)` when a simulator is given and
  available to the user at any time. A mismatch is a loud, package-named
  warning that says which entry moved — the class, a buffer (a different grid
  is one), the configuration, a parameter — and names the fix, retraining.
  Across backends the comparison is on the neutral identity, stripped the same
  way, and licenses
  *offering* the artefact, never serving it silently, which is the ruling
  already attached to that function (§1). Where the simulator is not to hand
  — a shipped PHOENIX emulator — there is nothing to compare, and the record
  is what the user has. The fingerprint does not hash a native simulator's
  source; for a foreign one W8.0's branch folds the callable's name and source
  hash into it (`provenance.py:630–639` on `w8.0-foreign-model`), so the check
  covers it with nothing added here.

### 2.6 The three points the horizon memo left undecided

`horizon_beyond_phase7.md` §2 (b) names what a package-level class adds over
the prototype and costs the memo as settling "the emulator contract:
training set → model, the error model, the coordinate-conditioned decoder,
what provenance carries". Read as three open points and the record:

| Point | Settled where | In one line |
| --- | --- | --- |
| `train_emulator` over the training-set writer and the artefact store | §2.3, §2.4; D2, D4 | A problem, sets or pairs in; a model and a report out; the bank written first; the artefact a file the user names, the store left out |
| Coordinate-conditioned output, so the emulator takes part in negotiation | §3; D5, D6 | A property with a declared native range and resolving power; fixed grid plus interpolation ships, the coordinate basis waits for a library that needs it |
| The emulator's error in the likelihood | §4, §5, §8; D7–D9 | Shared coefficients on a calibrated head is the provisional default; the fits decide |
| What provenance carries | §2.5; D3 | The bank's hashes, the simulator's fingerprint without its priors, the architecture, the report; arrays as buffers |

## 3. The architecture table

### 3.1 Basis and head, separately

The basis says what an output *is* (a point in a low-dimensional family of
functions of the coordinate); the head says how the point depends on the
inputs. The December note's "PCA + GP per weight: cubic in training nodes" is
a property of the GP head, not of the PCA basis (`design_intake_memo.md`
§4.1), which is why the two are separate rows.

| Basis | Needs one grid for the whole bank? | Answers on a requested sampling by | Its own error modes | Evidence |
| --- | --- | --- | --- | --- |
| **PCA on a native grid** | Yes (NaN-masked samples need a mask-aware fit) | Interpolation from the native grid, inside a declared range and resolving power | The components themselves | **[code] [run]** the prototype: 10 components, 0.39 % and 0.21 % rms at the nodes, 0.62 % and 0.31 % with a log g plane held out (`emulator.py:54–74`; §8.2). **[toy]** PoC 1: 0.0009 dex with an MLP head, against 0.0111 for a plain neural field; PoC 2: equal to the coordinate emulators when the library resolves its lines |
| **A learned coordinate basis** (a trunk network of the coordinate times the head's weights; the separable network is one) | No — each sample brings its own coordinates | Evaluation at the requested coordinates | The trunk's functions, evaluated where asked | **[toy]** December: 0.009 dex, one seed, no PCA baseline beside it; PoC 2: 3 to 7 times better than PCA on narrow lines *when the library undersamples them*. Speed inside a fit unmeasured; PoC 2's generic coordinate fields took 15 to 23 minutes a fit on CPU against 15 to 30 s for PCA |
| **A spline basis** (B-splines on declared knots) | No — fitted per sample by least squares on that sample's grid | Evaluation at the requested coordinates, to the knots' resolution | The spline coefficients | None measured. Listed because it is the cheap way to a coordinate-free basis for a *smooth* output (a continuum, a radial profile) |
| **A line list** (a smooth basis plus parametrised lines) | No | The line profiles, analytically | Not the residual's principal modes: **[toy]** 16 modes did not calibrate the hybrid (rms z up to 1.8 on 6 stars) | **[toy]** PoC 1 only |

| Head | Training cost | Cost per call | Predictive variance | Where it fits | Evidence |
| --- | --- | --- | --- | --- | --- |
| **A GP per weight** | Cubic in the bank's size; seconds for 156 nodes with scipy alone in `dev` (`train_emulator.py:59–64`) | Per weight, linear in the bank's size m for the mean and **quadratic with `error=`**: the variance multiplies an m × m factor into the kernel vector (`contract.py:184–200`, `:262`), K m² per call and K m² numbers held as buffers | Free, per input — but not calibrated as it comes (§8.2) | Few inputs (to about eight) and small banks: to a few thousand samples for the mean, **to about a thousand with `error=`** (below) — the radiative-transfer case, W8.4's carbon star | **[code] [run]** the prototype |
| **An MLP** | A training loop in torch or jax; not available in `dev` | Constant in the bank's size | None; an ensemble's spread costs one network per member | Large banks, more inputs | **[toy]** PoC 1 and PoC 2 |

*The ceiling on the stored factor* **[proposal]**. In float64 the factor is
1.4 GB at m = 3000 and K = 20, held as buffers and hashed into provenance, on
machines of 13 GB; at m = 1000 it is 160 MB. So a GP head keeps the variance's
factor up to about 1000 training samples; above that `train_emulator` keeps the
mean only, the report says so, and `error=` is refused by name with the
remedies (route 3a's residual modes, an MLP ensemble, a smaller bank). The head
is evaluated once per θ and shared by the bound channels, which the sketch does
not do (§2).

| Baseline | What it is | Why it is in the table |
| --- | --- | --- |
| **The local surrogate** (no training) | The bank itself: distance-weighted or locally linear interpolation of the stored outputs at the query's nearest neighbours | The row an emulator must beat at the same bank, on the same held-out nodes, to justify existing. It costs the bank in memory and a neighbour search per call, and it is what a user has before training anything. The one row that survives from the June retrieval-augmented plans (`design_intake_memo.md` §0) |

The report of every `train_emulator` call carries the baseline's held-out
error beside the emulator's (§2.5). **[proposal]**

### 3.2 "Answers on any sampling" is a property, with a declared native resolution

The item's text and the plan (`DEVELOPMENT_PLAN.md:1086–1090`) ask for a
coordinate-conditioned decoder "so the emulator answers on any sampling of
its output function and takes part in requirements negotiation, which the
PHOENIX prototype's fixed grid cannot". The prototype *does* answer on any
requested grid, by interpolation (§1). What a fixed grid cannot do is answer
without an interpolation error set by its native sampling. So the contract
states the property and lets both designs meet it **[proposal]**:

- Each channel declares a **native range** and a **native resolving power**
  (or step). The resolving power is the trainer's statement of what the bank
  resolves, not only a number read off the grid: the prototype's RVS segment
  is sampled once per resolution element of the R = 11 000 line-spread
  function it was convolved with (`train_emulator.py:29–33`), so the grid
  alone would say 5500 at two pixels per element (§A.1, check 1).
- `compile_for` adopts any requested grid inside the range by interpolation
  in the transform's space.
- A requirement for a resolving power above the native one is **refused**,
  with the remedy named; so is a grid beyond the range, unless the model
  declares an extrapolation law (the twin's λ⁻² is one, and it belongs to the
  hand-written star, not to the emulator). This is `Model.compile_for`'s
  existing rule, not a new one (§1), and `lenient_compile=True` on the
  problem remains the caller's opt-out.
- **What is compared.** `AxisRequirement.segments()` carries two statements of
  density per interval, `max_step` and `min_resolving_power`
  (`transform.py:578–588`), and they do not mean the same thing. A
  `min_resolving_power` is a statement about resolved features and is compared
  with the declared native resolving power directly. A `max_step` is an
  instrument's sampling density and says nothing about features by itself, so
  it is **never a refusal**: it is read at two samples per resolution element
  at the interval's low end, `R = low / (2 max_step)`, and where that exceeds
  the declared native resolving power the emulator interpolates and warns by
  name. The row that pins it is the twin's own RVS request, which states a
  step: 0.842–0.8721 micron at 3.827 × 10⁻⁵, 787 points against the native
  387 **[run]**. Read by the rule it is R = 11 000, the declared value, and it
  is adopted without a warning. At the red end the same step reads 11 390, so
  a rule taken there would object to the prototype's own dataset; and the
  sketch, which looks at `min_resolving_power` only (`contract.py:395–396`),
  takes any step at all in silence.
- A coordinate basis meets the same property with a native *range* and a
  resolving power set by its training coordinates.

§A.1, check 3 runs this on the sketch: a coarser grid is adopted (44 points
from the native 582, equal to numpy's interpolation to 10⁻¹⁵ dex) and the two
refusals fire by name. **[run]**

### 3.3 What in the library's sampling selects between them

Three tests on the **bank**, in this order. **[proposal]**, resting on
**[toy]** results for the first two:

1. **Does the bank's grid resolve the narrowest feature any instrument will
   see?** If yes, a fixed-grid basis with interpolation loses nothing that
   matters — interpolation error measured at 0.0007 dex and at
   1–2 × 10⁻⁵ dex on the two toys when the grid resolved the features — and is
   far cheaper to train and to call. If no, the error is dominated by the
   sampling and a coordinate basis wins (PoC 2's narrow lines).
2. **Do the samples share a grid, or can they be put on a common one with
   NaN where a sample has no coverage?** If yes, PCA applies. If each sample
   has its own offsets or spacing — an adaptive-grid code — a coordinate or
   spline basis takes them as they are, and §11's one grid per set makes such
   a bank one file per sample, which is the case D5 of the design-intake memo
   left closed until a named customer appears.
3. **How large is the bank and how many inputs?** This picks the head, not
   the basis (the table above).

None of ampere's present or ruled customers fails test 1 or 2: the PHOENIX
library is on one grid and resolved at the twin's resolutions; ampere's own
`simulate_many` returns one grid throughout, because a problem's model grid
is fixed at composition (`design_intake_memo.md` §2.3); Hyperion's SEDs are
smooth and low-resolution. Hence D6: ship PCA with the two heads and the
baseline, and write the basis as a slot so a coordinate basis is an addition
and not a rewrite.

## 4. The error model

An emulator is a misspecified model by construction. The question is where
its error is declared and what that declaration can and cannot express.

### 4.1 The routes

| Route | What is declared | Correlated along the coordinate? | Across datasets? | Passes through the instrument chain? | Exists today? | Measured? |
| --- | --- | --- | --- | --- | --- | --- |
| **0. None** | — | — | — | — | Yes | **[toy]** an emulator at a quarter of the per-pixel noise moved the posterior by 1.5σ, with posterior widths giving no warning (`design_intake_memo.md` §2.1) |
| **1. A diagonal term per dataset** | `FractionalModelNoise(f)` on each dataset | No | No | No — it is added after the chain | Yes, three backends (§1) | **[toy]** as a per-pixel variance: **fails** (rms z 1.6 and 2.4 on the two worst parameters, widening 3–15 %) |
| **2. A GP component per dataset** | `GaussianProcessNoise(kernel, solver)` with a fitted amplitude | Yes | No (a joint group could, within `likelihoods.md` §15's limits) | No | Yes — ampere's M2 mechanism | For physics error, yes (M2). **For emulator error, no — the probe's third row** |
| **2b. A fixed covariance per dataset** | The held-out residuals' covariance, pushed through that dataset's chain, as `FixedCovarianceNoise(Σ, family="student_t")` with the number of realisations it was estimated from — the held-out nodes — which that family requires (`WORK_ITEMS.md:4895–4903`) | Yes, exactly | No — a table over one dataset's samples | Once, at construction, at one θ | No — W8.16 | No |
| **3. Shared coefficients on the native output** | K parameters with `norm(0, 1)` priors on the *model*; the output is displaced by K fixed modes times scaled coefficients | Yes | **Yes, by construction** — every dataset's chain reads the displaced channel | **Yes** | Yes, with no contract change — a model parameter is all it is (§A.1, check 2: 18 free parameters, a gradient through a coefficient on jax) **[run]** | **[toy]** as residual principal modes: 16 modes restored calibration for the PCA emulator *by widening the posterior two- to threefold*, did not remove the shift (about 1σ of the exact fit remained), and over-covered. **On the twin, with the head's covariance: the probe's fourth row** |
| **4. A joint noise component across datasets** | The semiseparable route — joint channels on any 1-D sampling (`design_intake_memo.md` §5.4, W9.y) | Yes | Yes | No | No — Phase 9 | No |

Route 3 has two forms, and the item asks for both:

- **3a, residual modes.** The modes are the leading principal components of
  the emulator's held-out residuals on the native output, each scaled by its
  singular value over √n, from the *uncentred* matrix of the n held-out
  residuals (the bare singular value is √n too large, and centring would drop
  a bias the modes should carry). One fixed scale per mode, the same at every
  input. This is the October toy's form.
- **3b, the emulator's own basis with the head's covariance.** For a
  basis-plus-head emulator the residual is, mostly, error in its own weights
  (**[toy]** 64 residual modes held all of the residual variance for an
  emulator with 64 components; **[run]** on the twin 90 % and 92 % of the
  held-out residual variance lies in the span of the 10 components, §8.2).
  So the modes are the basis, and the scale of mode k at input θ is the
  head's predictive standard deviation of weight k at θ:
  `weights = mean_k(θ) + s_k(θ) e_k`, `e_k ~ norm(0, 1)`. A GP head supplies
  `s_k(θ)` in closed form; an MLP head needs an ensemble. The committed file
  stores only `(K + jitter)⁻¹ y` per weight, enough for the mean; the factor
  the variance needs is recomputed from the stored nodes and hyperparameters
  with no refit (`contract.py`, `head_factors`), and the artefact should
  store it, up to §3.1's ceiling. `s_k(θ)` is not used as it comes (§4.4). The
  non-centred form needs no Jacobian or log-determinant term, and the nugget
  keeps the variance away from zero, so its square root is differentiable.

Route 4 is named here, as D10 of the design-intake memo rules, as the
**noise-side** way to the same cross-dataset correlation: where route 3 puts
the error on the model and lets the instruments carry it, route 4 puts a
joint covariance on the data. It stays in Phase 9 with W9.y; W8.4 ships on
the model-side route, which needs no contract change.

### 4.2 What each route cannot say

- **Routes 1, 2 and 2b are per dataset.** The emulator's error is one
  function on the native output; photometry and a spectrum of the same star
  see the *same* error through different instruments. A per-dataset component
  treats the two as independent and so under-counts what is shared. The toy's
  damage came from exactly that coherence (`design_intake_memo.md` §4.2). The
  D6 hook's Student-t recipe (2b) is the right *finite-sample* correction for
  an estimated covariance and is still per dataset; this memo reads the hook
  as worded — the correction — and applies the same caution to route 3's
  modes and scales, which are also estimated from a finite held-out set (§4.4).
- **Route 2 is stationary in the data's coordinate** with one fitted
  amplitude; the emulator's error is neither (the twin's worst pixels are at
  the blue end and in the coolest stars, `emulator.py:50–60`). It can absorb
  what it cannot describe, which is what M2 measures for physics error and
  what the probe's third row measures here.
- **Route 3 costs K dimensions on every sampler.** Harmless under NUTS, which
  is what an emulator is for; a burden on an ensemble (the probe's fourth row
  has 16 free parameters against 6) and on a nested sampler. And it can only
  say what its modes span: 3b says nothing about the part of the residual
  outside the basis.
- **Route 3 beside a GP noise component.** The coefficients live on the model,
  so they compose with any noise model and any solver, and the combination
  ampere would run on real data has both: the twin's own problem keeps
  `rvs.likelihood.amplitude` and `length_scale` beside the ten coefficients (the
  18 free parameters of §A.1). The two are **not separately identifiable**:
  both explain a residual coherent along the coordinate, and within one
  dataset only their priors tell them apart. Neither amplitude is then to be
  read as "the emulator's error" or "the physics' error", and the coefficients
  may be absorbed by the GP or the reverse. The probe does not test this — its
  `coefficients` row has `IndependentNoise` on both datasets
  (`error_probe.py:397–402`) — so W8.4's study carries a row with both (§10).
- **Route 3 marginalised analytically is not expressible today.** For small
  coefficients the displacement is linear, so the coefficients integrate out
  to a low-rank covariance `J(θ) S(θ) J(θ)ᵀ` over *all* datasets jointly (J
  the instruments' Jacobian of the basis, S the diagonal of `s_k(θ)²`) — K
  fewer dimensions for the sampler and a Woodbury solve of size K. The package
  has no noise term of that shape: `JointGaussianProcessNoise` takes a kernel
  (`likelihoods.md:1705`) and W8.16's component is a fixed table per dataset.
  It was not built at example level either, since it would have had to bypass
  `FittingProblem` and the engines. It is recorded as a Phase 9 candidate
  beside W9.y (D16).

### 4.3 How the user declares it

W8.4's text says "the error model as a noise component the user declares in
one line". For the per-dataset routes that is literally true today. For
route 3 the one line is on the model — `EmulatedModel(artefact,
error="coefficients")` — because that is where the error is. The sketch's
`EmulatedPhoenixStar(error="coefficients")` is the twin with that line, and
the item's text should say "declared in one line, on the model or on the
dataset" (§10).

### 4.4 The head's variance is not calibrated as it comes — measured here

Before any fit, the retraining step of the probe compares, on every held-out
node, the true spectrum's projection onto the retrained basis with the
head's prediction, in units of the head's own predictive standard deviation
(nugget included). If the head's variance were the right error model those
ratios (z, one per node and component) would have unit rms and would be
independent across components. **[run]** (§8.2):

| Hold-out | Held-out nodes | Weight errors over the head's σ, rms (worst component) | Share of held-out residual variance inside the basis (pooled; lowest single node) |
| --- | --- | --- | --- |
| log g = 4.5 plane | 52 | 2.16 (3.72) | 90 % (26 %) |
| Every other Teff node | 78 | 2.54 (5.32) | 92 % (43 %) |

Two consequences, both for route 3b:

1. **The variance is wrong in a way one factor per component does not
   repair.** The pooled figures hide the structure, which the review of
   2026-12-25 brought out; its scripts were re-run for this revision and the
   numbers below reproduce (§A.4) **[run]**. The per-component rms z spans 0.39
   to 5.32 over the two hold-outs' twenty components, four of them below one,
   so "too small" describes the pooled value and the worst components, not
   all of them.
   - *On `teff-alternate` the failure is a region of the box, not a set of
     components.* The six nodes at 5100 K have rms z 8.68; the other twelve
     Teff values (six nodes each) have 0.33 to 1.66, and 0.33 to 0.79 from
     5900 K upwards, where the head's σ is too *large*. The worst 10 % of the
     78 nodes carry 91 % of the sum of z²; the median |z| is 0.40 and 79 % of
     the |z| are below one.
   - *Per-component factors leave both errors in place.* Fitted on the 72
     nodes with Teff strictly inside the range and scored on the same nodes —
     **in-sample, so optimistic** — with no factor below one, they leave rms z
     2.77 at 5100 K (6 nodes) and 0.45 elsewhere (66 nodes); 68 % of the nodes
     then have an rms z below 0.5.
   - *The errors are correlated across components.* On `logg45` (48 interior
     nodes) the off-diagonal Spearman correlations of z have an rms of 0.43
     against 0.14 expected of independent components, with a maximum of 0.87,
     and the two leading eigenvalues of z's covariance carry 75 % of its
     trace. On `teff-alternate` (72 nodes) the figures are 0.26 against 0.12, a
     maximum of 0.57, and 93 %; there the 5100 K nodes drive part of it (the
     Pearson correlations' rms is 0.55 with them and 0.27 without).
     Independent `norm(0, 1)` coefficients with a scale each can get the
     marginals right and the joint distribution wrong.
   - *On `logg45` the head's σ hardly depends on the input.* It varies by a
     factor of 1.00 to 1.14 over the held-out nodes, and for the three leading
     components the nugget's standard deviation is 86 to 92 % of it: there
     "the predictive standard deviation at θ" is close to the training jitter.
     For the other seven the share is 4 to 75 %, so the jitter is not the
     whole account. The largest z on this hold-out are at 7400 and 7600 K (rms
     4.41 and 4.14, two nodes each): here too the failure is uneven over the
     box.

   The sizes rest on 48 and 72 nodes, two emulators and factors fitted
   in-sample; the direction is what is robust. Both hold-outs are harsher than
   the shipped emulator on their axis, and a GP whose length scales sit on
   floors set by the grid spacing (`train_emulator.py:82–93`) can be expected
   to be over-confident between nodes, so none of the sizes carries over to
   another emulator. This is the item's "what only the twin can show is
   whether a GP head's own variance is calibrated enough to be the error
   model" answered ahead of the fits: on these two hold-outs, it is not.
2. **About a tenth of the residual is not in the basis at all**, and for
   single nodes most of it is not. The head's covariance cannot describe
   that part however it is scaled.

Hence what is ruled for W8.4 (D8): the head's variance is **not used raw** —
it is calibrated on held-out nodes — and a few residual modes (route 3a) are
added for what is left outside the basis. **The shape of the calibration is
not fixed here.** W8.4's study chooses among three, and reports calibration by
region of the box as well as pooled:

- **per-component factors** on `s_k(θ)` — the cheapest, and on the evidence
  above unlikely to be enough on its own;
- **a full K × K held-out factor**, `weights = mean(θ) + S(θ) L e` with S the
  diagonal of the head's deviations and L a Cholesky factor of z's held-out
  covariance — it carries the correlations, not the dependence on the input;
- **an input-dependent correction**, a scale that varies over the box — the
  only one of the three that addresses the 5100 K nodes, and the one that asks
  most of a small held-out set.

A single fitted amplitude multiplying every scale is not a fourth
calibration. It is informed only through the coefficients the data constrain,
and in the smoke test seven of the ten had their priors for posteriors (§8.4),
so it will mostly return its own prior: in effect a heavier-tailed prior on
the coefficients. The probe's fifth error model, `coefficients-scaled` (one
`lognorm(0.75)` parameter about one multiplying every scale), is that option at
example level. It is outside the item's four and in the run by D8's ruling;
what it can show is whether a heavier tail is enough, not whether a
calibration works.

### 4.5 Which route is the default, and when

Provisional, and conditional on §8 where marked. **[proposal]**

- **No error model** when the emulator passes the first acceptance quantity
  for the use in hand (§5): the report says so. Whether the *run* also records
  that no error model was declared was open and is ruled: it does (§2.5;
  §9.1, O1).
- **Otherwise the shared coefficients (route 3b, calibrated as in §4.4)** —
  *if* the probe shows them calibrated within §5's band at no greater
  widening than route 2. They are the only route that is correlated across
  datasets, they need no contract change, and they are the route the one
  measured result favours. **Conditional on the fourth row of the probe**
  (and, given §4.4, on the fifth, and on W8.4's study of the calibration).
- **A GP component per dataset (route 2)** as the documented alternative: for
  an emulator with no basis or no head variance, for an ensemble or nested
  sampler where K more dimensions cost more than they buy, and for a problem
  with one dataset, where "across datasets" is moot. It becomes the default
  instead if the probe shows it calibrated where the coefficients are not.
- **`FractionalModelNoise` is not recommended for emulator error**: the one
  measurement of a diagonal term is a failure **[toy]**; the probe's second
  row either confirms that on the twin or reopens it.
- **Route 2b** when W8.16 has landed and the problem has one dataset whose
  chain is fixed: the exact held-out covariance with the Student-t correction
  is then the D6 hook's recipe and nothing is lost by its being per dataset.

**The rule for reading the fits**, written before they are run and ruled on
2026-12-25 (D7), with the three qualifications the review asked for:

- On each hold-out and for each of Teff, luminosity and A_V, a route is
  *calibrated* if its rms z over its n converged fits is inside 1 ± 2/√(2n),
  two standard errors — 0.75–1.25 at 32, 0.71–1.29 at 24, 0.5–1.5 at 8 — with
  the unconverged fits counted and shown. The band is the cell's own: a cell
  that lost fits to the convergence verdict is not read against 32.
- The table is given **with and without the 5100 K objects** — one of the 32
  on `logg45`, two on `teff-alternate` **[run]** (§A.4) — because §4.4 predicts
  that the verdict on `teff-alternate` is set by them. A verdict that changes
  between the two is reported as resting on those objects.
- A route faces **six tests** (three parameters, two hold-outs) at two
  standard errors each, so a perfectly calibrated one fails at least one of
  them about a quarter of the time (1 − 0.9545⁶ = 0.24, if they were
  independent; they are not quite). The rate is stated beside the table and
  the number of failed tests is given per route.
- The default is the calibrated route with the smallest median widening; a tie
  goes to the coefficients; if no route is calibrated on both hold-outs, W8.4
  ships with no default and its own study (option B, with an exact reference)
  decides.

## 5. Acceptance: two quantities

The toy's lesson is that these are different things and one cannot stand in
for the other: with 16 or 64 modes the fits were calibrated *and* still sat
about 1σ from the exact answer (`design_intake_memo.md` §2.1a). **[toy]**

### 5.1 The induced shift — a property of the emulator

*What:* for each of at least 32 synthetic objects, the difference between
the posterior mean under the emulator **with no error model** and under the
exact simulator, through the real instrument chain and at the noise level of
the intended use, in units of the exact fit's posterior standard deviation.
From converged fits or samples: the toy's own reproducibility was about 0.3σ
with fits stopped at a fixed iteration count, which is the size of the
threshold.

*Threshold* **[proposal]**: per parameter, **a median absolute shift of at
most 0.25σ and a 95th percentile of at most 0.5σ**. An emulator that meets it
is "trained to the shipped standard" and may be used with no error model.

*Why these numbers.* A systematic shift of δσ raises the rms z of an
otherwise calibrated fit from 1 to √(1 + δ²): 1.03 at 0.25 and 1.12 at 0.5.
The first is a quarter of the 0.125 standard error with which 32 objects
measure an rms z, so at that size the emulator's presence cannot be detected
by the coverage test this project uses; the second is still inside one
standard error. Put as variance, 0.25σ adds 6 % to the mean squared error.

*What it is not.* It is not a per-pixel criterion: the toy's emulator was at
a quarter of the per-pixel noise and failed by a factor of six. And it is a
statement at one signal-to-noise: the shift in σ grows as the data improve.
The report therefore records the noise level it was measured at, and a use
at higher signal-to-noise re-measures it. For a population of N objects
sharing one emulator the shift is coherent and the hyperparameters' σ shrinks
as 1/√N, so the same emulator fails the same threshold about N times sooner;
a population fit should carry the error model unless the shift has been
measured on the hyperparameters.

*Where no exact model exists* — PHOENIX between its nodes — the shift cannot
be measured and its stand-in is the **mean z** against known truths with no
error model, on held-out nodes: the same threshold, 0.25, on its absolute
value, with a standard error of 1/√n (0.18 at 32) that makes it a weaker
test. The probe's summariser prints it.

### 5.2 Coverage and widening under the error model — what honesty costs

*What:* with the error model declared, the rms z against truth and the
coverage of the central 68 % and 95 % intervals, and the median ratio of the
posterior width to the width with no error model (to the exact fit's width
where there is one).

*Thresholds* **[proposal]**: at 32 objects, **rms z inside 0.75–1.25** and
**68 % coverage inside 52–84 %** per verdict parameter (two standard errors
each; they scale as 1/√n for a larger study); and **a median widening of at
most 1.5**. Under 1.2 the report says nothing; between 1.2 and 1.5 it says
what the emulator is costing; above 1.5 it says *retrain*.

*Why 1.5.* A width ratio w means the error model adds (w² − 1) of the data's
own posterior variance: 0.44 at 1.2, 1.25 at 1.5. The emulator becomes a
larger source of uncertainty than the observation at w = √2, about 1.41, so
1.5 is just past the crossover; and by §7's scaling law a
factor of five in training compute halves its error — cheaper than the
telescope time the widening has thrown away. The toy's calibrated fits were
at 2.2 to 3.0 on the parameters the modes protected: honest, and a signal to
retrain.

Over-coverage counts as a failure of the band too (the toy's modes gave rms z
of 0.5 to 0.7 on new stars): it is widening paid for nothing.

### 5.3 How W8.4's acceptance uses them

W8.4's text already has the two rows: a deliberately coarse emulator on which
"the default error model [is] calibrated where no error model is not" — that
is §5.2's band — and one trained to the shipped standard with "the induced
shift under W8.3's threshold with no error model" — §5.1's 0.25σ and 0.5σ. The
first of them presumes a default, which §4.5 allows W8.4 to ship without; §10
makes it conditional.

## 6. Banks, state channels, proposals and acquisition

### 6.1 One bank, three customers

The amortised-evidence memo's D6 hook (ruled 2026-10-22) makes the
simulation bank a shareable artefact for the emulator, for `SBIEngine` and for
Phase 9's evidence engine, so the budget is paid once. Against what each
customer does on this branch:

- The emulator reads the `<model>.<channel>` groups and the model's own
  columns of `theta` (§A.2) **[run]**. It is a regression: it does not care what
  distribution θ was drawn from, only where the draws are.
- **`SBIEngine(training_set=…)` is a sink, not a source** **[code]**: it writes
  the engine's own simulations to the path (§1), and
  `amortised_evidence_memo.md:78` calls it that. No engine reads a stored set,
  so "paid once" is **not true today** for SBI: it needs a read route — θ and
  `observations` in from a file, the file's hashes checked against the
  problem's — which is new work in `ampere.inference`, belongs to no Phase 8
  item and is named as a follow-on in §10. Until then the option must not be
  pointed at an emulator's bank: the engine would write its own draws to that
  path.
- When that route exists, NPE **assumes θ was drawn from the prior** (a
  property of the method). `training_set=` with `rounds > 1` already writes later
  rounds' draws, which are not prior draws, into the same file.

So "paid once" will hold without qualification only for a bank drawn from the
prior. A padded, tailed or acquired batch (§6.4, §6.5) is good for the
emulator and wrong for NPE unless the proposal's log-density is stored per
draw, which the plan already reserves room for (`DEVELOPMENT_PLAN.md:1077–1080`)
and nothing writes today. The rule **[proposal]**: the prior-drawn budget is
one set and stays clean; anything drawn otherwise goes in a set of its own,
which `train_emulator` takes beside the first and SBI is not to take. So that
the rule rests on the file and not on the user's memory, `train_emulator` writes
the root attribute `ampere_proposal` on every set it makes (§2.3), and never
appends to a set whose attribute differs. The writer already carries a batch's
provenance into the root attributes (`training.py:675–686`), which is how the
SBI engine records its encoding layout, so no version constant moves; the
entry in `results.md` §11 is §9.1's O2, ruled and W8.4's to write.

### 6.2 Mismatched banks, and the fidelity column (hook d)

`results.md` §11's one grid per channel per set stands (D5 of the
design-intake memo). `train_emulator` accepts:

- **Several training sets.** They must agree on **the emulated model's own
  parameter names and units and its channel names**, and on nothing else. Not
  the spec hash, which is what the sketch asks for (`contract.py:542–544`): it is
  the problem's merged declaration, instrument and noise parameters and all
  priors included, so it would refuse two banks of one simulator made through
  different instruments or noise models — which is what §2.3 tells the user to
  make. Nor the model hash: the same simulator asked for another grid has a
  different one, which is what §A.2 measured (check 6) **[run]**. Every set's
  two hashes go in the record.
- **One grid per channel, across the sets.** W8.4 accepts same-grid sets and
  **refuses the others by name**, as the sketch does (`contract.py:562–566`).
  Interpolating the coarser onto the finer, or a basis that takes the sets as
  they are, is mixed-grid training, a named follow-on (§10).
- **NaN-masked samples on a common grid.** A sample with gaps is storable
  (§1) and a PCA fit needs to be told what to do with it: a mask-aware basis
  (iterated imputation) uses it; the sketch drops it. W8.4's first version
  may drop such samples, **loudly and with the count in the report** — PoC 2
  lost a quarter of a bank that way **[toy]** — with the mask-aware fit a
  named follow-on.
- **Fidelity.** Where the simulator exposes its fidelity as a
  parameter (a photon count, a grid refinement level) it is an input like any
  other: that parameter's column of `theta`, one set, one grid, and the
  emulator predicts at whatever value it is given. Where the fidelity is a
  property of the simulator's configuration it is a different model hash, so
  `append_training_set` refuses it (`training.py:518–529`) and it is a set of its
  own. W8.4 **records** a label per set (`fidelity=[0, 1]` at the call) and does
  nothing else with it: the label is not a head input, the sets are pooled as
  one simulator, and the report says so by name when the labels differ. A head
  that knows the fidelity, and a statement of which fidelity it predicts at, is
  multi-fidelity training — the same follow-on. The first multi-fidelity user
  is thereby told where the route stops, which is the gap
  `design_intake_memo.md` §4.3 pointed at.

### 6.3 State channels (hook e)

*Should an emulator emulate channels no dataset observes?* **Yes, by
default** **[proposal]**. The bank holds them at no extra cost — an unbound
channel is accepted, evaluated, written and read back today, on all three
backends for a channel on the observed grid (`design_intake_memo.md` §2.5) —
and they are what lets a later stage be swapped (new opacities on a stored
temperature profile) without re-running the simulator. Three conditions:

- **Their own basis group.** A temperature profile and a spectrum share
  neither units nor dynamic range; in one joint basis the state channel's
  variance competes with the observed channels' for components. The groups are
  an explicit argument, `basis_groups=`, and not read off "observed" at fit
  time: an emulator is trained once and used in many problems, and which
  channels are observed is a property of each problem. The *default* takes the
  bank's own list where there is one — the channels its datasets bound, which
  the set's `ampere_dataset_channels` attribute records, share a basis and every
  other channel has its own — and on route 3, where there is none, one group
  holding every channel; the report prints the groups used. Each group has its
  own basis on the same head inputs and **its own set of error coefficients**,
  so the coefficients of §4 are shared across datasets exactly where the
  datasets' channels share a group.
- **No cost in the likelihood.** The native surface asks for a channel by
  name, so an unbound channel is never evaluated on torch or jax; on the
  reference path `evaluate` returns every channel, at the cost of one more
  small matrix product.
- **An honest kind.** A `T(r)` or `ρ(r)` channel has no container kind until
  W8.2's `RadialProfile` lands, and W8.2 is held out of the present window.
  Until then a state channel is whatever kind the simulator emitted.

`channels=` on `train_emulator` restricts the set. W8.4's acceptance already
has the row ("an unobserved channel surviving lowering and the batched
path").

### 6.4 Does the training proposal carry tails beyond the prior? (hook f)

**[toy]** PoC 1 measured the trade at fixed capacity: error 37 % lower
outside the box and twice as large inside. **[code]** The prototype's own
worst leave-one-out error is at a corner of its grid, "an extrapolation when
held out" (`emulator.py:57–58`): the edges of the box are where a GP head is
weakest and where posteriors pile up when a prior is too narrow.

**[proposal]** The default proposal is **the prior**, exactly — it keeps the
bank shareable (§6.1) and spends no capacity where the posterior cannot go.
`proposal=` is the opt-in, and the mechanism needs nothing new:
`simulate_many(values=…)` simulates at given θ (§1). Two uses the docs name:
a modest *padding* of a bounded box, in a set of its own, when the report's
edge error (held-out error within a tenth of the box's width of a bound,
reported apart from the interior's) is worse than the interior's and the
simulator accepts inputs there; and heavier tails when the emulator is to
serve priors wider than the one it was trained under. Tails are never a
default: at fixed capacity they are paid for inside the box.

### 6.5 Bayesian optimisation as acquisition

The inference memo's §10 ruling stands: "acquisition only — BO is not an
engine" (`inference_extensions_memo.md:755–757`). For an emulator the
acquisition is where to simulate next, and a head with a predictive variance
gives the obvious score — the variance, weighted by a posterior when there is
a target dataset. The contract leaves the room: a batch of chosen θ is
simulated through `values=`, written as a set of its own (§6.1) and the
emulator retrained from all sets. **[proposal]** W8.4 trains in one round;
the acquisition loop is a follow-on item (D13), and §4.4 is a caution for it —
a variance that is 8.7 predictive standard deviations wrong in one corner of
the box and too large over most of the rest sends the acquisition to the
wrong places until it is calibrated by region.

## 7. The budgeting rules

1. **The scaling law.** **[lit]** Różański and Ting (arXiv:2503.18617, as
   quoted at `sbi_state_of_the_art_2026.md:74`): for TransformerPayne on
   stellar spectra, ten times the training compute gives about seven times
   lower mean squared error, needing about 2.5 times the data and a model 3.8
   times larger. In the units a user budgets in: the rms error falls as
   compute to the power −0.42, so **halving the emulator's error costs about
   five times the compute**, and a factor of ten buys 2.6. One architecture
   on one kind of spectrum; a planning figure, not a guarantee for a PCA with
   a GP head on a radiative-transfer bank.
2. **"Residuals below the survey's uncertainty, or model them."** **[lit]**
   (arXiv:2609.03004, same source.) Adopted with the correction the toy
   forces: **the comparison is made in parameter space, not per pixel.** An
   error that is coherent over N pixels moves a well-constrained direction by
   roughly √N times its per-pixel size in units of the per-pixel noise, which
   is how a quarter of the noise became 1.5σ **[toy]**. The per-pixel test is
   therefore necessary and far from sufficient; the test that decides is
   §5.1. On the twin the per-pixel rule *passes* comfortably — 0.3 % held-out
   error against 1 % noise on 387 RVS pixels — and the probe says whether
   that was enough.
3. **Model them, up to a point.** When §5.1 fails, the error model is
   mandatory and §5.2 prices it. Past a widening of 1.5 the budget is better
   spent on rule 1 than on telescope time.
4. **Pay for the bank once** (§6.1), from the prior, on the finest grid the
   emulator will be asked for (§2.3).
5. **Thirty-two objects** is the smallest validation that separates an rms z
   of 0.7 from 1 (a standard error of 0.125); sixteen shows a 1.5σ median
   shift and no more (`design_intake_memo.md` §5.1).

## 8. The error-model probe (design-intake D2, option A)

### 8.1 What it is

`examples/emulator_probes/error_probe.py`, as the item's Accept line
specifies it, with the choices the text left open stated in §8.3.

- **Two hold-outs.** `logg45`: the whole log g = 4.5 plane removed (52 of 156
  nodes; 104 train). `teff-alternate`: every other Teff node removed — 5100,
  5300, …, 6900, 7200, 7600 and 8000 K at all three log g and both
  metallicities (78 of 156) — which doubles the Teff spacing.
- **Retraining, both stages.** The PCA basis (`choose_components`) and the GPs
  (`fit_all`) are refitted on the kept nodes with the repaired recipe, from
  the 157 cached files. `train` checks the astropy cache first and stops if
  a file is missing; it never downloads.
- **The objects.** 32 per hold-out, drawn with the recorded seed
  `OBJECT_SEED = 20261224` from the held-out nodes with Teff strictly inside
  5000–8000 K. Each object's true PHOENIX spectrum (on the emulator's two
  native segments) is scaled by a luminosity and reddened by an extinction
  drawn from the twin's priors with the same seed, observed through the
  twin's two instruments (eight-band photometry at 5 %, the RVS spectrum at
  1 %, with the twin's calibration scale) with a per-object noise seed.
- **The probe's own problem.** `feh` is a buffer at the object's node value;
  Teff has the grid's `U(5000, 8000)` prior; the other priors are the twin's.
- **Four error models:** `none`; `fractional`
  (`FractionalModelNoise(halfnorm(0.05))` on each dataset); `gp` (a dense
  Matérn-3/2 `GaussianProcessNoise` on each dataset, the amplitude prior a
  half-normal at 5 % of the photometry's median flux and 1 % of the
  spectrum's, the length-scale priors half-normals at 1 and 0.01 micron);
  `coefficients` (route 3b: ten `norm(0, 1)` parameters on the model scaled
  by the head's predictive standard deviation, `IndependentNoise` on both
  datasets). All four compose and evaluate today with no package code
  **[run]**: 6, 8, 10 and 16 free parameters.
- **The engine:** by default (NUTS on jax was added after D15's ruling, §8.5)
  emcee on the reference backend, at its default four
  walkers per dimension, started at the optimiser's mode — the route the item
  expects — with `check_convergence`'s verdict (R-hat below 1.1, bulk ESS at
  least 100, every variable) recorded per fit. Unconverged fits are kept in
  the table and listed by name. The mode is an **eight-start** one, not the
  ensemble's single-start default, and for the coefficient rows it is the
  mode of the same object's `none` problem with the coefficients in a small
  ball about zero; §8.4 says what the smoke test saw that made this necessary.
- **Outputs:** one JSON record per fit under
  `~/.cache/ampere-emulator-probes/fits/` (outside the repository): truths,
  the posterior mean, standard deviation and intervals, z, coverage at 68 %
  and 95 %, the verdict and its failing variables, the wall time, the
  revision. `summarise` turns them into the table: per hold-out and error
  model, the rms z, mean z, coverage and median widening of each parameter,
  for all fits and for converged fits apart.
- **The verdict's parameters** are Teff, luminosity and A_V. log g is
  reported and is outside the verdict, as the item rules (every `logg45`
  truth is at the centre of its prior). R_V is reported too.

Neither hold-out bounds the shipped emulator's error from below. Both remove
nodes the shipped emulator has, so both are harsher than it on their axis,
and neither says anything about the shipped emulator *between* its own
nodes, where PHOENIX offers no truth. The probe ranks error models on two
emulators of known, larger error; it does not certify the shipped one.

### 8.2 What the retraining step already shows **[run]**

`python -m examples.emulator_probes.error_probe train` (under a minute;
output in §A.3):

| | `logg45` | `teff-alternate` |
| --- | --- | --- |
| Training / held-out nodes | 104 / 52 | 78 / 78 |
| Components kept | 10 | 10 |
| Length-scale floors (standardised; Teff, log g, [Fe/H]) | 0.05, 2.0, 2.0 | 0.05, 1.22, 2.0 |
| Held-out fractional error, segment A: rms (max) | 0.62 % (7.4 %) | 0.69 % (16.0 %) |
| Held-out fractional error, segment B: rms (max) | 0.32 % (2.4 %) | 0.49 % (6.0 %) |
| Held-out residual variance inside the basis: pooled (median node; lowest node) | 90 % (89 %; 26 %) | 92 % (87 %; 43 %) |
| Weight errors over the head's predictive σ: rms (worst component) | 2.16 (3.72) | 2.54 (5.32) |

The `logg45` column reproduces the repaired twin's own check (iii) (7.1 % and
0.62 % on A, 2.3 % and 0.31 % on B, `emulator.py:62–63`) to within the
difference that here the basis is refitted too. The last two rows are §4.4.
The `teff-alternate` maxima include the 8000 K nodes, which are
extrapolations and are never objects.

### 8.3 Choices the item text left open — confirmed

**Ruled 2026-12-25 (Peter): all seven confirmed as built.**

1. **`teff-alternate`'s objects cannot be "on the same terms".** Only 24
   held-out nodes there have Teff strictly inside the range *and* log g = 4.5;
   the other 48 have log g = 4.0 or 5.0, on the bound of the `U(4, 5)` prior,
   where a truth on the bound can drag correlated parameters. The script takes
   all 24 and draws 8 of the 48 (six at 4.0 and two at 5.0 with this seed),
   and the summary reports all 32 and the 24 apart. The alternative is 24
   objects and a standard error of 0.14 in place of 0.125 (D15).
2. **Which Teff nodes are "every other".** The odd positions of the grid's 26
   values, so the bottom edge (5000 K) stays and the top edge (8000 K) is held
   out. The even positions would hold out 5000 K instead.
3. **The length-scale floors follow the kept grid.** With the log g = 4.5
   plane removed the spacing on that axis is 1.0, not 0.5, and the repaired
   recipe ("the grid spacing") is applied to the grid the emulator is given.
   The twin's own check (iii) keeps the full grid's floors; the two agree to
   the figures above.
4. **Luminosity, A_V and R_V truths are drawn from their priors**, which is
   what makes rms z a calibration statement for them. Teff truths are nodes.
5. **The true spectra are on the emulator's native segments**, so the probe
   tests the basis and the head and not the native sampling.
6. **The noise priors** of the `fractional` and `gp` rows are stated in §8.1;
   the twin's own Jy-valued GP amplitude prior could not be reused because
   each object has its own luminosity.
7. **The start and the budget per fit.** The eight-start optimum, and for
   the coefficient rows the `none` problem's optimum (§8.4) — the order a
   user would work in, needing no truth. 3000 steps with 1500 discarded in
   the smoke test; the script's default for the full run is set from it
   (§8.4).

### 8.4 The smoke test **[run]**

Four fits, as the brief allows, all on `logg45` object 0 (Teff 5100 K,
log g 4.5, [Fe/H] 0.0, log L 0.299, A_V 0.074, R_V 2.904 — a star at the cool
edge of the range with almost no extinction, so a hard one), each under
`flock /tmp/ampere-gate.lock` with single-threaded BLAS in the `dev`
environment, 3000 steps with 1500 discarded. The wall time excludes the wait
for the lock. Four fits say nothing about calibration; they were run to find
out whether the machinery works and what it costs.

| # | Error model | Free parameters, walkers | Start | Wall time | Verdict (R-hat below 1.1, ESS at least 100) | Teff (truth 5100 K) | z: Teff, log L, A_V |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | `none` | 6, 24 | The engine's default (one-start optimum; mixed, log g on a bound) | 90.9 s | **Not converged**, narrowly: log g R-hat 1.10 (ESS 172), R_V R-hat 1.10 (ESS 177) | 5132 ± 16 | +2.02, +0.42, +0.09 |
| 2 | `coefficients` | 16, 64 | The engine's default | 391.3 s | **Not converged**: all 16 variables, R-hat 1.21–1.33 | 7494 ± 2 | +1072, +49, +34 |
| 3 | `coefficients` | 16, 64 | The `none` problem's eight-start optimum, coefficients about zero | 405.8 s | **Not converged**: all 16 variables, R-hat 1.19–1.44, ESS 126–252 | 5128 ± 23 | +1.23, +0.60, +0.30 |
| 4 | `gp` | 10, 40 | Its own eight-start optimum (R_V from the prior: mode on a bound) | 708.3 s | **Not converged**: all 10 variables, R-hat 1.15–1.46, ESS 77–191 | 5135 ± 17 | +2.12, +0.59, +0.36 |

What the four showed:

- **The machinery works end to end**: retraining, the object and its
  observation, all four problems, the engine, the verdict, the record, the
  resumable driver taking and releasing the lock between fits (other agents'
  gates ran between every pair of these fits).
- **The ensemble's default start fails on the coefficients row** (fit 2). One
  scipy start from one prior draw stopped at 7494 K with coefficients of up to
  23 prior standard deviations, and 3000 steps of 64 walkers did not leave.
  Evaluated afterwards: `log_prob` is −1175.5 there and +1181.2 at the truth
  with zero coefficients, 2357 lower, and a local optimisation from the truth
  reaches +1185.4 at 5135 K. It is a start failure, not a property of the
  error model; the fit's record is kept
  (`fits-smoke/logg45/00_coefficients.default-start.record`). The script now
  optimises with eight starts and, for the coefficient rows, starts from the
  `none` problem's optimum (fit 3).
- **With a sound start the coefficients do what the toy said**, on this one
  object: the Teff posterior is 1.43 times wider than under `none` (23 K
  against 16 K) and its centre barely moves (5128 K against 5132 K), so z
  falls from 2.0 to 1.2 by widening. Most coefficients' posteriors are their
  priors (standard deviations of 0.95 to 1.08 for seven of the ten; three are
  held tighter, at 0.48, 0.78 and 0.80) — the data do not ask for more displacement than the head's scales
  allow, which is consistent with §4.4's finding that those scales are small.
  One object; no conclusion.
- **A mode on a bound must not be handed to an ensemble as a ball.** In fit 3
  the eight-start optimum had R_V on its upper bound; the ball there had
  almost no spread in R_V and the walkers never left it (R_V 3.985 ± 0.035
  for a truth of 2.90, z of 31). R_V is outside the verdict, but a coordinate
  that cannot move is a defect of the start. The script now starts any
  coordinate `saturated_bounds` names from the prior, as the engine's own
  default start does. Fit 4 ran with a first form of that repair and its R_V
  mixed; the final form (the `saturated_bounds` test) was checked by building
  the positions for fit 3's problem (R_V then spans 2.94–3.99 across the
  walkers) and **not by a fifth fit**.
- **3000 steps are not enough.** The six-parameter fit missed the verdict by a
  hair and the sixteen-parameter one by a wide margin. The script's defaults
  are now 6000 steps for `none`, `fractional` and `gp` and 12 000 for the
  coefficient rows, half discarded. Whether those converge is not known: it
  is an extrapolation from these fits, and the engine's own warning
  (`EnsembleSizeWarning`, from 16 free coordinates) says an ensemble is the
  wrong tool at that size.

- **The GP component did not absorb the error on this object** (fit 4): Teff
  5135 ± 17 K against 5132 ± 16 K under `none`, a widening of 1.04 and a z of
  2.1 where `none` has 2.0. From unconverged chains on one star; it is the
  row the full run is for. In fit 4 R_V, started from the prior, mixed as it
  should (3.47 ± 0.32).

**The estimate for the full run.** From the four wall times, at the script's
new defaults and with the eight-start optimiser included (about 60–95 s for
the six-parameter problem, measured apart):

| Error model | Measured | Steps in the full run | Estimated per fit |
| --- | --- | --- | --- |
| `none` | 90.9 s at 3000 steps, one-start default | 6000 | about 4 min |
| `fractional` | not measured; 8 parameters, 32 walkers, 15 % more per call than `none` | 6000 | about 6 min |
| `gp` | 708.3 s at 3000 steps, start included | 6000 | about 20 min |
| `coefficients` | 405.8 s at 3000 steps, start included | 12 000 | about 23 min |

That is about 53 minutes for one object's four fits and **about 57 hours for
the 256 fits (64 objects) run one at a time**, single-threaded — and about 14 hours as four drivers on
disjoint object ranges, which the driver supports (records are per fit and
the ranges do not collide) and this twelve-core machine can carry when no
gate is running. The fifth row would add about 26 hours serial. At the smoke
test's 3000 steps throughout the same set is about 24 hours serial, with
every fit expected to fail the verdict as these four did. These are
extrapolations from one object: the uncertainty is easily a factor of 1.5,
and whether 6000 and 12 000 steps converge is not known.

This is more than the item's M–L sizing assumed, and it was put to Peter as
part of D15 (ruled 2026-12-25; the plan is in §8.5). The lever that would
change the order of
magnitude is the engine, not the budget: the `gp` and `coefficients` rows on
the jax backend under NUTS, which §A.1 shows compose and differentiate. That
was **not tried** before D15's ruling (§8.5 has the route added since) — the
twin's only NUTS record is the pre-repair run that did not converge in five
hours — and a quarter-run on emcee (`--objects 0-7`:
eight objects on each hold-out, about 14 hours serial and under 4 as four
drivers) would say whether the default budget converges before the rest is
committed.

### 8.5 The full run — pending; the plan as ruled

**The 256 fits have not been run, nor the 64 of the fifth row.** D8 adds
`coefficients-scaled`, so the full table is 320 fits. D15's ruling (2026-12-25)
sets the order:

1. **A single NUTS trial first.** One object, one hold-out, each error-model
   row, fitted with NUTS, to learn whether it converges where the ensemble
   needs thousands of steps and what a fit costs. The script now has the route
   (`--engine nuts`, below); **the trial has not been run**.
2. **Then the first quarter, `--objects 0-7`, with two drivers**: eight objects
   on each hold-out under the five error models, 80 fits. On this machine or
   on the cluster, depending on when it is reached; nothing here has been
   tried on the cluster, which would need `train`'s outputs beside the script.
3. **The rest is decided on what those show**: the budget, and the engine for
   the `gp` and coefficient rows.

**The trial**, in the `jax` environment, on `logg45` object 0 because §8.4's
ensemble fits are on it (a hard star, at 5100 K). The `gp` row is last because
it is much the dearest:

```
cd <the worktree>
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe train    # if its outputs are not there
pixi run --frozen -e jax python -m examples.emulator_probes.error_probe run --engine nuts \
  --holdouts logg45 --objects 0 --models none fractional coefficients coefficients-scaled gp
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe summarise
```

**The quarter**, two drivers on disjoint objects, after the trial. As written
it is the ensemble; for NUTS, `-e jax` in place of `-e dev` and `--engine nuts`
after `run`:

```
for r in 0-3 4-7; do
  nohup setsid pixi run --frozen -e dev python -m examples.emulator_probes.error_probe run --objects $r \
    --models none fractional gp coefficients coefficients-scaled \
    > ~/.cache/ampere-emulator-probes/run-$r.log 2>&1 &
done
pixi run --frozen -e dev python -m examples.emulator_probes.error_probe summarise
```

**The NUTS route.** The same object, data, priors and start as the ensemble's,
with `NUTSEngine` on a problem composed on jax. Jax and not torch because the
sketch's classes already run there with nothing ported (`native_twin`, §A.1),
because the engine's numpyro route reports the tree sizes a cost needs and its
pyro route does not, and because the twin's torch NUTS run is the one that took
five hours. The five problems have the reference backend's `log_prob` at the
priors' reference point to a relative 1e-10 or better **[run]**. The chains
start from the first of the ensemble's own walker positions, so all of them
start near one mode, and R-hat cannot reveal another. The default budget is
four chains of 500 warm-up and 500 kept draws at a maximum tree depth of 10;
`--warmup`, `--draws`, `--chains`, `--max-tree-depth`, `--target-accept` and
`--dense-mass` change it. A record has the ensemble's quantities and a `nuts`
block: divergences, step size per chain, tree depths, draws at the depth limit,
gradient evaluations (warm-up included) and the start's and the sampler's
seconds. It is written beside the ensemble's as `00_none_nuts.json`, so neither
engine's `run` skips the other's fits.

**One smoke fit** **[run]**: `coefficients` on `logg45` object 0, two chains of
150 warm-up and 100 kept draws, depth limit 8 (`fit --engine nuts --holdout
logg45 --object 0 --model coefficients --warmup 150 --draws 100 --chains 2
--max-tree-depth 8`). 93.7 s: 50.7 s for the eight-start optimum and 43.0 s to
compile and sample, 114 227 gradients. No divergences; step sizes 0.025 and
0.028; **all 200 kept draws at the depth limit**. **Not converged**, as expected
at that budget (R-hat up to 2.18, ESS 3 to 27). Teff 5129 ± 18 K, z of +1.58,
+0.77 and +0.48 in Teff, log L and A_V, near §8.4's fit 3 (+1.23, +0.60,
+0.30). It shows that the route works. It says nothing about convergence at a
real budget, but the saturated trees are a warning: the trajectories want to be
longer than 255 steps with a diagonal mass matrix. If the trial's draws sit at
depth 10 too, `--dense-mass` is the first thing to try. That was not tried, and
`fit` overwrites the record of the same fit.

**What the trial can cost.** The cost is the gradients', timed single-threaded
one at a time **[run]**, against a ceiling in which every one of the 4000
iterations takes the full 1023 steps:

| Error model | Per gradient | Ceiling at the default budget | If the trees stop at depth 8 |
| --- | --- | --- | --- |
| `none` | 0.38 ms | 26 min | 6 min |
| `fractional` | 0.38 ms | 26 min | 6 min |
| `coefficients` | 0.55 ms (0.38 ms in the smoke fit) | 38 min | 9 min |
| `coefficients-scaled` | 0.55 ms | 38 min | 9 min |
| `gp` | 8.4 ms (a dense Cholesky of the spectrum) | 9.5 h | 2.4 h |

and about a minute per fit for the start. So the four cheap rows are at most
about two hours together and the `gp` row decides the trial's length: between
about 3 and 12 hours in all on these two columns, less if the trees are
shorter. Whether NUTS is cheaper than the ensemble *per converged fit* is what
the trial measures.

From §8.4's per-fit estimates the quarter is about 20 hours serial and about
10 with two drivers, with that section's uncertainty (a factor of 1.5 or
more). `--models` must be given: the script's default is the item's four.

`run` is resumable (a fit with a record is skipped) and prints one line per
fit; `--lock /tmp/ampere-gate.lock` makes it take the gate lock per fit, so a
test gate can run between fits, at the price of the two drivers taking turns.
The smoke test's records were moved
aside (`~/.cache/ampere-emulator-probes/fits-smoke/`) so the run starts
clean; they were made at 3000 steps and two of them with starts the script
no longer uses.

**The quarter ranks nothing by itself.** At eight objects the band of §4.5 is
0.5–1.5; the quarter tests convergence and cost.

The table the full run fills, per hold-out and per engine (the summariser prints
it for all fits, for converged fits, and for `teff-alternate`'s 24 objects at
log g = 4.5, each with and without the 5100 K objects). Beside it the summariser
now prints §4.5's verdict, also twice, on both hold-outs: rms z over the n
converged fits against 1 ± 2/√(2n), any verdict that rests on the 5100 K objects
named, and the number of failed tests per route with the family-wise rate:

| Error model | fits | converged | Teff | log L | A_V | R_V | log g |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `none` | *pending* | | | | | | |
| `fractional` | *pending* | | | | | | |
| `gp` | *pending* | | | | | | |
| `coefficients` | *pending* | | | | | | |
| `coefficients-scaled` | *pending* | | | | | | |

Each cell: rms z / mean z / 68 % coverage / 95 % coverage / median width over
the same object's width under `none`. §4.5 gives the rule for reading it.
What the probe is expected to show, stated now so it can be wrong: `none`
miscalibrated in Teff on both hold-outs; `fractional` little better;
`coefficients` under-covering because of §4.4 — on `teff-alternate` at the 5100 K
objects, and over-covering, if anything, at the hotter ones;
`coefficients-scaled` close to it, since one amplitude cannot be right in both
places; `gp` unknown, and the row the default turns on.

## 9. Decisions — ruled 2026-12-25

- **D1 — the shape of the contract.** An artefact, a stage and a model
  (§2.1), with `EmulatedModel` usable both as a whole model and as a stage
  inside a hand-written one, because the PHOENIX prototype is the second kind
  and W8.4's carbon star will be too. **Recommended: yes, both uses in
  W8.4.**
  **Ruled 2026-12-25 (Peter): as recommended.**

- **D2 — `train_emulator`'s signature.** The item's `(model, prior, budget)`
  becomes `train_emulator(source, *, model=…, budget=…, proposal=…,
  architecture=…, channels=…, …)` with three routes in — a problem and
  a budget (the bank written first, then trained from the file), one or
  several training sets, or `(θ, ModelResult)` pairs for a library ampere did
  not simulate — and an `EmulatedModel` with its report out (§2.3).
  **Recommended: as drafted.** The alternative, a bank written from a bare
  model with no problem, is a `results.md` §11 amendment and is not needed
  by any ruled customer.
  **Ruled 2026-12-25 (Peter): as recommended.** With D4's ruling the draft's
  `store=` is gone and `bank=` names the file the training set is written to; the
  review added `basis_groups=` (§6.3).

- **D3 — staleness and provenance.** The trained arrays are buffers, so they
  are in the model hash (the prototype's are not, and its hash does not move
  with its weights — §A.1). The staleness comparison is the simulator's
  `model_fingerprint`, not the problem's spec hash as W8.4's text had it; the
  bank's spec and model hashes are recorded; across backends the neutral
  identity offers and never serves (§2.5). **Recommended: yes, and W8.4's
  sentence amended (§10).**
  **Ruled 2026-12-25 (Peter): as recommended.** The review then found that the
  fingerprint includes the priors, so the comparison is made without its
  `parameters` entry and with the parameter names and units, by a named check
  that fires at load (§2.5).

- **D4 — storage.** As drafted this went through `ArtefactStore.train_or_load`
  with a key of the emulator's own, *and* asked for arrays and JSON with no
  pickle. The review showed that the store as it exists cannot do both: it
  pickles its payload and takes only SBI's key, and a netCDF bank is not
  something it can hold (§1, §2.4). Two options followed. (a) The artefact is
  its own `.npz` plus JSON, and the store gains an entry kind that is not a
  pickle and a protocol for keys: a `results.md` amendment with a decision-log
  row, inside W8.4. (b) The store is left out of W8.4, and the emulator is a
  file the user names.
  **Ruled 2026-12-25 (Peter): (b).** `EmulatorArtefact.save` and a load on the model;
  arrays plus JSON, no pickle; the file records its own ingredients, so a
  mismatch is found at load; the bank is a path in the sidecar. A schema
  integer and named, versioned architectures stay as drafted. The door is kept
  open for other options later, **emulators in the artefact store among
  them** — a named possible follow-on (§10), which would be a `results.md`
  amendment with a decision-log row.

- **D5 — "any sampling" as a property.** A declared native range and
  resolving power per channel; any grid inside adopted by interpolation; a
  finer requirement or a grid beyond the range refused under
  `compile_for`'s existing rule (§3.2). **Recommended: yes.** It satisfies
  the plan's requirement — the emulator takes part in negotiation — without
  committing W8.4 to a coordinate decoder.
  **Ruled 2026-12-25 (Peter): as recommended.** "A finer requirement" is a
  `min_resolving_power`; how a `max_step` is read is stated in §3.2.

- **D6 — what W8.4 ships of the table.** The PCA basis; the GP head (in
  `dev`, the default below a few thousand samples and about eight inputs) and
  the MLP head (torch and jax); the local-surrogate baseline in every report;
  the basis written as a slot. A coordinate or spline basis is a later item,
  opened when a library fails §3.3's first or second test. **Recommended:
  yes.** The cost of the alternative — a coordinate basis in W8.4 — is an
  architecture whose only measurements are toys, one of them at ten times the
  error the error-model toy found too large, with no ruled customer that
  needs it.
  **Ruled 2026-12-25 (Peter): as recommended.** Two limits from the review: the
  GP head keeps its variance to about a thousand samples (§3.1), and the MLP's
  activation is one `ArrayOps` already expresses (§2.4).

- **D7 — the default error model.** *Conditional on the fits.*
  Provisionally: none when §5.1 is met; otherwise the shared coefficients
  on a calibrated head; a GP component per dataset as the documented
  alternative and the fallback default if the probe shows it calibrated where
  the coefficients are not; `FractionalModelNoise` not recommended for
  emulator error; W8.16's Student-t covariance for one dataset with a fixed
  chain (§4.5). **Recommended: rule the *reading rule* of §4.5 now, and the
  default when the table is filled.** Nothing in W8.4's build order depends
  on the choice: both routes are needed for its study either way.
  **Ruled 2026-12-25 (Peter): the reading rule is ruled now; the default route is
  chosen after the fits.** The rule as it stands in §4.5 carries the review's
  three qualifications (the band scales with n; with and without the 5100 K
  objects; the family-wise rate stated).

- **D8 — the head's variance is not used raw.** Measured here: 2.2 and 2.5
  predictive standard deviations rms on held-out weights, and a tenth of the
  residual outside the basis (§4.4). As drafted, W8.4's coefficients took
  per-component inflation factors from held-out nodes and a few residual modes
  for the remainder; the artefact stores the factor the variance needs. And for
  this item: run the fifth row `coefficients-scaled` (64 more fits)?
  **Recommended: yes to the form, and yes to the fifth row** — the fourth is
  predicted to under-cover, and without the fifth the probe would show that
  the raw variance fails without showing whether a repair works.
  **Ruled 2026-12-25 (Peter): the head's variance is not used raw — calibrated
  variance plus residual modes — and the probe gains the fifth row
  `coefficients-scaled` (+64 fits).** The ruling stands after the review; **the
  shape of the calibration is left to W8.4's study**, because the review
  (finding B1, numbers re-run in §4.4) showed that a factor per component would
  over-cover most of the box, still under-cover the bad region, and miss the
  correlations. The study chooses among per-component factors, a full K × K
  held-out factor and an input-dependent correction, and reports calibration
  by region.

- **D9 — the acceptance thresholds.** The induced shift with no error model:
  a median of at most 0.25σ and a 95th percentile of at most 0.5σ of the
  exact fit, per parameter, from converged fits on at least 32 objects; where
  no exact model exists, a mean z of at most 0.25 in absolute value. Under an
  error model: rms z inside 0.75–1.25 and 68 % coverage inside 52–84 % at 32
  objects, and a median widening of at most 1.5, above which the report says
  retrain (§5). **Recommended: as proposed**, as W8.4's two acceptance rows.
  **Ruled 2026-12-25 (Peter): as proposed.**

- **D10 — banks.** As drafted: several sets share the spec hash and the channel
  names and may differ in model hash; the fidelity column is the fidelity
  parameter's column of `theta` where the simulator has one, and a set per
  fidelity with a label at the call otherwise; NaN-masked samples are dropped
  loudly and counted in W8.4's first version, a mask-aware basis following;
  the prior-drawn budget stays a clean set for SBI and anything drawn
  otherwise is a set of its own (§6.1, §6.2). **Recommended: yes to all
  four.**
  **Ruled 2026-12-25 (Peter): as recommended.** The review corrected the first
  point: what must agree is the emulated model's own parameter names, units
  and channel names, not the spec hash (§6.2). It narrowed the second: the
  label is recorded and is not a head input. And it found that no engine reads
  a stored set yet, so "for SBI" waits for a follow-on (§6.1, §10).

- **D11 — state channels.** Emulated by default, each in a basis group of its
  own on the same head inputs, never evaluated by a likelihood that does not
  bind them; `channels=` restricts (§6.3). **Recommended: yes.**
  **Ruled 2026-12-25 (Peter): as recommended.** The groups are an explicit argument
  (§6.3).

- **D12 — the training proposal.** The prior by default; `proposal=` opts
  into padding or tails, in a set of their own; the report gives the edge
  error apart from the interior's so the user can see when padding is worth
  it (§6.4). **Recommended: yes — tails are never the default.**
  **Ruled 2026-12-25 (Peter): as recommended.**

- **D13 — acquisition.** W8.4 trains in one round; the Bayesian-optimisation
  loop over the head's (calibrated) variance is a follow-on item, the
  contract leaving room for it through `simulate_many(values=…)` and several
  sets (§6.5). **Recommended: defer; draft the item when W8.4 has landed.**
  **Ruled 2026-12-25 (Peter): as recommended.**

- **D14 — `BATCHABLE`.** The package class declares `BATCHABLE = True` and
  W8.4's acceptance has a row for it (the prototype declares `False`).
  **Recommended: yes.**
  **Ruled 2026-12-25 (Peter): as recommended.** That is all three classes, the
  reference one implementing `evaluate_batch`, without which the flag does
  nothing there (§2.2).

- **D15 — the probe as built.** The choices of §8.3: `teff-alternate`'s 24
  objects at log g = 4.5 plus 8 on the prior's bounds, reported together and
  apart (or 24 objects only); the odd Teff positions held out; floors from
  the kept grid; Teff, luminosity and A_V as the verdict with R_V and log g
  reported; the eight-start optimum as the walkers' start. **And the cost:**
  about 57 hours serial (14 as four drivers) at 6000 and 12 000 steps, on an
  extrapolation from four unconverged fits (§8.4). The options were to run it
  as built; to run a quarter first (`--objects 0-7`) and decide on its
  convergence; or to move the `gp` and `coefficients` rows to
  NUTS on jax, which is the engine's own advice at sixteen parameters and is
  untested here. **Recommended: confirm the choices as built, run the quarter
  first as four drivers, and decide the engine for the rest on what it
  shows.**
  **Ruled 2026-12-25 (Peter): a single NUTS trial first, then the first quarter
  (`--objects 0-7`) with two drivers, on this machine or the cluster depending
  on when it is reached.** The plan is in §8.5. The ruling is about the run; it
  says nothing against §8.3's choices, and the plan takes them as built.
  **Ruled 2026-12-25 (Peter), later the same day: §8.3's seven choices are
  confirmed as built, and a NUTS route is added to the probe script.** The
  route is described in §8.5.

- **D16 — the marginalised coefficients.** A low-rank joint covariance
  `J S Jᵀ` across datasets would carry route 3 without K extra dimensions,
  and is not expressible today (§4.2). **Recommended: record it for Phase 9's
  drafting beside W9.y; nothing in Phase 8.**
  **Ruled 2026-12-25 (Peter): as recommended.**

### 9.1 Raised by the review — ruled 2026-12-25

Three points the review raised, or that applying it raised, each touching a
frozen contract's text. **All three are ruled**, late on the same day. The
amendments themselves — `results.md` and one decision-log row — are made by
W8.4, the item that implements them, and not on this branch (§10).

- **O1 — should a run name its emulator readably?** A run stores digests of
  its models and no description (§2.5), so a results file cannot say which
  artefact it used or that no error model was declared. (a) *A conditional
  attribute*, say `ampere_emulators`: per emulated model the artefact's
  fingerprint, schema, architecture, error mode and the bank's hashes, written
  only when a problem holds one. The precedent is `ampere_foreign_parts`, which
  by the rule in its own comment — a key that cannot appear on any run an
  existing reader has seen — "rides no `PROVENANCE_SCHEMA_VERSION` bump"
  (`provenance.py:1072–1091`). Cost: a small addition to W8.4, a `results.md`
  amendment and its decision-log row; no schema bump on that precedent. (b)
  *Nothing*: the user keeps the artefact file, and the docs say so. Costs no
  code; an archived run whose artefact is lost cannot be explained, only
  compared. **Recommended: (a)** — the record costs little, and "no error model
  was declared" is exactly what a reader of an old fit needs to be told.
  **Ruled 2026-12-25 (Peter): (a) — yes, the conditional `ampere_emulators`
  attribute**, with no schema bump, on the `ampere_foreign_parts` precedent.
- **O2 — `ampere_proposal` on a training set.** The writer already takes such an
  attribute with no code change and no version moves (§6.1), but `results.md`
  §11 lists a set's root attributes and has recorded earlier additions as
  amendments. (a) Write the attribute and amend §11 in W8.4's own decision-log
  row. (b) Keep the proposal in the emulator's sidecar only: free of the
  contract, and of no use to an SBI read route, which sees the set and not the
  sidecar. **Recommended: (a).**
  **Ruled 2026-12-25 (Peter): (a) — yes**, §11 amended, with a decision-log row.
- **O3 — §11's closing sentence.** `results.md` §11 ends by saying that an
  emulator is "validated against the spec hash", which D3's ruling supersedes.
  (a) Amend the sentence in W8.4's decision-log row. (b) Leave it, and let the
  contract and the package disagree. **Recommended: (a);** it is a correction
  of the text and changes no format.
  **Ruled 2026-12-25 (Peter): (a) — yes**, in the same decision-log row as O2.

## 10. Amendments to W8.4's text

**Lifted into `WORK_ITEMS.md` on 2026-12-25**, on this branch: the item's
description and Accept lines (`WORK_ITEMS.md:4528`); the status table is
untouched. The item's text was as this section assumed. The record of what
changed, by decision and review finding:

> **(D1, D14; S2, S4, S15)** for "present on the three backends (the trained
> weights a buffer, the decoder's arithmetic through `ArrayOps` so one
> definition serves all three)" read "present on the three backends, one class
> per backend under the one name (a `Model` subclass of its own, not a
> `PortableModel`; every trained array a buffer and the configuration in
> `describe()`; the arithmetic through `ArrayOps` so one definition serves all
> three), usable as a whole model and as a stage a hand-written model adopts in
> one call, `BATCHABLE` on all three, the reference class implementing
> `evaluate_batch`".

> **(D2, D4; B2, S13)** for "`train_emulator` over the training-set writer and the
> artefact store with the memo's architecture table" read "`train_emulator`
> with the memo's architecture table, taking a problem and a budget (the
> training set written first, to a path the user names, the proposal recorded
> with it), one or several training sets, or `(θ, ModelResult)` pairs, with the
> basis groups an explicit argument, and returning the `EmulatedModel` with its
> report — held-out error beside the local-surrogate baseline's, the head's
> held-out calibration pooled and by region of the box, the share of residual
> inside the basis; the artefact saved to a file the user names as arrays plus
> JSON, no pickle, recording its own ingredients so that a mismatch is found at
> load (the artefact store is left out, a possible follow-on)".

> **(D7, D8; B1)** for "the error model as a noise component the user declares
> in one line" read "the error model declared in one line — `error=` on the
> model for the shared coefficients (the head's predictive covariance over the
> weights calibrated on held-out nodes — the study below chooses among
> per-component factors, a full K × K held-out factor and an input-dependent
> correction, and reports calibration by region of the box as well as pooled —
> plus residual modes for what the basis does not span), a noise component on
> the dataset for the per-dataset routes".

> **(D3; S3)** for "the spec hash in provenance invalidating a stale emulator
> loudly (the W5.32 (j) rule)" read "the training sets' spec and model hashes
> and the simulator's model fingerprint in the artefact's record, a simulator
> whose fingerprint without its priors, or whose parameter names or units, have
> moved flagging the emulator as stale loudly when the two are loaded together
> (the W5.32 (j) rule), and a prior reaching outside the trained box warned of
> by name".

> **(D7; S8)** for "the M2 row measuring that the error component absorbed the
> emulation error (coverage with and without it)" read the same with "the
> default error model, or each error model the study carries if the memo's fits
> leave no default, absorbed the emulation error"; and to the study's list of
> error models add "a row with both the coefficients and a GP noise component,
> which are not separately identifiable, and the shapes of the head's
> calibration".

> **(D7; S8, S10)** in **Accept**, for "a deliberately coarse one (the default
> error model calibrated where no error model is not)" read "a deliberately
> coarse one (**if D7's fits have chosen a default error model**, that model
> calibrated where no error model is not; if they have not, the calibration of
> every error model in the study reported and the default chosen from it, or
> its absence stated)", and after "no error model)" add ", read by the memo's
> §4.5 rule (the band 1 ± 2/√(2n) at the n converged fits, by region of the box
> as well as pooled, the family-wise rate stated) and §5 thresholds, with one
> row carrying both the coefficients and a GP noise component".

> **(D5, D10, D11, D14; S6, S7, S12)** add to **Accept**: "a `min_resolving_power`
> above a channel's declared native resolving power and a grid beyond its
> range refused by name, and the PHOENIX twin's RVS request — a `max_step` —
> accepted; two training sets of one model with two model hashes trained
> together, sets on different grids refused by name, and a set with NaN-masked
> samples trained with the dropped count reported; a batched evaluation on
> every backend; an artefact saved on one backend and loaded on the others, and
> a moved simulator flagged at load while a narrowed prior is not".

S10's split "with and without the 5100 K objects" belongs to the probe's own
fits (§4.5) and has no counterpart in the analytic study; its general form,
calibration by region of the box, is what the Accept line carries.

**Lifted later the same day, once ruled** (§9.1):

> **(O1–O3)** add to the description: "a run of a problem holding an emulated
> model naming it readably through a conditional `ampere_emulators` attribute
> (per emulated model the artefact's fingerprint, schema, architecture, error
> mode and the bank's hashes; written only then, so no
> `PROVENANCE_SCHEMA_VERSION` bump, on the `ampere_foreign_parts` precedent);
> `results.md` §11 amended to list `ampere_proposal` among a training set's root
> attributes, and its closing sentence, which has an emulator "validated against
> the spec hash", corrected to the comparison above"; and in **Accept**, for
> "the decision-log row" read "a run with an emulated model carrying
> `ampere_emulators`, its error mode stated when none was declared, and a run
> without one not carrying it; one decision-log row covering the
> `ampere_emulators` attribute and both `results.md` §11 amendments".

**Follow-on items named by this memo** — named, not designed, and not in
`WORK_ITEMS.md`'s tables; the sizes are guesses:

- **An SBI read route for a stored training set** (S1): `SBIEngine` training from
  a §11 set instead of simulating, with the hash and proposal checks — M.
- **Multi-fidelity and mixed-grid training** (S12): fidelity as a head input
  with a stated prediction fidelity, and sets on different grids — M–L.
- **Emulators in the artefact store** (D4): an entry kind that is not a pickle
  and a key protocol, a `results.md` amendment with a decision-log row — S–M.

## 11. What was not done

- **The 256 fits were not run, nor the 64 of the fifth row.** Four smoke fits
  were (§8.4), none of which
  converged. Every statement about which error model calibrates on the twin
  is therefore a prediction or a toy result, and D7's default is not chosen. The
  `fractional` row, the `teff-alternate` hold-out and the fifth row were
  composed and evaluated and never fitted; the script's default budgets were
  never run.
- **One fit was run on a native backend**, a smoke test of the NUTS route at a
  budget that could not converge (§8.5). D15's trial was not run, a dense mass
  matrix was not tried, and the twin's recorded non-convergence under torch
  NUTS predates the repair and was not revisited.
- **The torch backend was not run** for probe 1; jax was the native backend
  chosen. The sketch's `native_twin` has a torch branch that is untested.
- **The shipped emulator's own error between its nodes is unmeasured**, here
  and anywhere: PHOENIX has no truth there. §5.1's shift needs W8.4's
  analytic study.
- **No calibration of D8's kind was built** — only the one-amplitude
  version (`coefficients-scaled`), which itself was composed and not fitted.
  §4.4's per-component factors were fitted and scored on the same nodes;
  nothing was cross-validated, neither the K × K factor nor an input-dependent
  correction was tried, and no residual modes were appended.
- **The review's other findings were checked against the code and not run**:
  the package behaviour they lead to (`check_against`, `basis_groups=`, the
  reading of `max_step`, the ceiling on the stored factor) exists in this text
  only.
- **The marginalised coefficients were not built** (§4.2).
- **No MLP head, coordinate basis, spline basis or local-surrogate baseline
  was trained.** The architecture table's rows for them rest on the toys and
  on argument; the baseline row is a proposal with no number on the twin.
- **`train_emulator`'s problem-and-budget route and the saved file were not
  exercised**; probe 2 writes the bank by hand and trains from the file. The
  sketch's GP fit is the prototype's and takes three inputs only.
- **The sketch drops NaN-masked samples and refuses sets on different
  grids**; neither interpolation between sets nor a mask-aware basis was
  written. No bank with a fidelity parameter was made.
- **State channels were not emulated**; §6.3 rests on the design-intake
  memo's runs of an unbound channel.
- **The papers were not read** — the two budgeting rules are quoted from
  `sbi_state_of_the_art_2026.md` — and the October and December prototype
  folders were not opened; their results are taken from
  `design_intake_memo.md` as toy results.
- **Design documents were read by section**, as the budget rules require:
  `results.md` §11 only, `likelihoods.md` by grep, `dataset.py` and
  `likelihood.py` by grep.
- **Three observations outside this item's scope, not fixed.** (i) The
  twin's docstring still records coverage runs made with the previous
  emulator (`phoenix_star.py:81–86` says so itself); they want re-running when
  the twin is rewritten over the package class in W8.4. (ii) The ensembles'
  default start — one scipy start from one prior draw
  (`ampere/inference/engine.py:801–807`) — left a sixteen-parameter problem
  2360 log units below its mode with no warning beyond the size warning and
  the convergence verdict (§8.4); whether the default should take more starts
  above some dimension is a question for the engine's owner. (iii) The
  documented eight-start route, `run(initial=optimise(problem))`, is "the
  caller's" (`engine.py:810–811`, `:852–854`) and does not get the mixed
  start a default run gets, so a mode on a bound collapses the ball in that
  coordinate; the optimiser's `BoundSaturationWarning` says not to start an
  ensemble there, and the probe builds its own positions for that reason.

## Appendix A. The runs

All on this branch, this machine, single-threaded BLAS
(`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), with `ampere` and `examples`
imported from this worktree.

### A.1 Contract probe 1 — the prototype under the sketched contract

```
$ pixi run --frozen -e dev python -m examples.emulator_probes.probe_contract
1. bare emulator, channel sed: max relative difference 0
1. bare emulator, channel rvs: max relative difference 0
   artefact: inputs ('teff', 'logg', 'feh') box [[5000.0, 8000.0], [4.0, 5.0], [0.0, 0.5]] components 10 native R {'sed': 99.9, 'rvs': 5500.2}
2. problem on reference: differentiable False, free parameters ('model.log_luminosity', 'model.teff', 'model.logg', 'model.a_v', 'model.r_v', 'rvs.instrument.calibration_scale.scale', 'rvs.likelihood.amplitude', 'rvs.likelihood.length_scale')
   log_prob at the truth: sketch 1147.4605139336, prototype 1147.4605139336, difference 0
   log_prob at 8 prior draws: worst relative difference 0
   with error='coefficients': 18 free parameters; log_prob at zero coefficients, less their prior, 1147.4605139336
   and with the first coefficient at one: 1139.064920
3. negotiation: R = 30 over 0.5-2 micron adopted, 44 points (native 582); against numpy's interpolation 8.88e-16 dex
   refused: channel 'sed': a resolving power of 5000 was asked for, above the emulator's native 99.8723; retrain on a finer grid.
   refused: channel 'sed': asked for 0.5 to 9, but the emulator was trained on 0.3 to 5.5.
4. staleness: weights perturbed by 1 %. prototype's model hash UNCHANGED (6a7d491da4c7 / 6a7d491da4c7); sketch's changed (76c61b1f1183 / a4aa79365761)
probe 1 passed on reference
```

```
$ pixi run --frozen -e jax python -m examples.emulator_probes.probe_contract --backend jax
An NVIDIA GPU may be present on this machine, but a CUDA-enabled jaxlib is not installed. Falling back to cpu.
1. bare emulator, channel sed: max relative difference 0
1. bare emulator, channel rvs: max relative difference 0
   artefact: inputs ('teff', 'logg', 'feh') box [[5000.0, 8000.0], [4.0, 5.0], [0.0, 0.5]] components 10 native R {'sed': 99.9, 'rvs': 5500.2}
2. problem on jax: differentiable True, free parameters ('model.log_luminosity', 'model.teff', 'model.logg', 'model.a_v', 'model.r_v', 'rvs.instrument.calibration_scale.scale', 'rvs.likelihood.amplitude', 'rvs.likelihood.length_scale')
   log_prob at the truth: sketch 1147.4605139338, prototype 1147.4605139338, difference 0
   log_prob at 8 prior draws: worst relative difference 0
   with error='coefficients': 18 free parameters; log_prob at zero coefficients, less their prior, 1147.4605139338
   and with the first coefficient at one: 1139.064920
   d(sum of the rvs channel)/d(e00) by jax.grad: -1.57782
probe 1 passed on jax
```

### A.2 Contract probe 2 — a §11 training set into `train_emulator`

```
$ pixi run --frozen -e dev python -m examples.emulator_probes.probe_training_set
1. the bank's problem: free parameters ('model.teff', 'model.logg', 'model.feh', 'sed.likelihood.f', 'rvs.instrument.calibration_scale.scale')
2. written and appended: 120 samples, 0 failed, channels ('model.rvs', 'model.sed'), observed ('rvs', 'sed'), 2.88 MB
   theta holds ['model.feh', 'model.logg', 'model.teff', 'rvs.instrument.calibration_scale.scale', 'sed.likelihood.f']
3. round trip at four samples, both channels: worst absolute difference 0
   spec hash d5d586acffec399c, model hash afe69f75a0cbaab6
4. what train_emulator consumes: inputs ('feh', 'logg', 'teff'), theta (120, 3), rvs (120, 387), sed (120, 582)
   trained in 2.4 s: 8 components, architecture {'basis': 'pca', 'head': 'gp-se-ard'}, provenance spec hash d5d586acffec399c, fingerprint 5705f2ee2953e58c
5. emulator of the emulator, channel sed, 20 fresh draws: rms 0.00179, max 0.0316 (fractional)
5. emulator of the emulator, channel rvs, 20 fresh draws: rms 0.00134, max 0.0139 (fractional)
6. refused, a batch on another grid appended: this training set was written from a different model: it records model_hash 'afe69f75a0cbaab66c9401a97c738fa7' and the problem given hashes to 'a7b9a0...
   the other grid as a set of its own: written; spec hash the same, model hash different
   refused by the sketch, the two trained together: channel 'sed' is on different grids in different sets; interpolate onto one grid before training this architecture.
probe 2 passed
```

Check 6's first refusal is by model hash: the batch on another grid came from
a problem whose model and instrument differ, and the writer compares the
model hash before it compares grids.

### A.3 The error-model probe's retraining

```
$ pixi run --frozen -e dev python -m examples.emulator_probes.error_probe train
logg45: 104 training and 52 held-out nodes, 10 components, length-scale floors 0.05, 2, 2
  held-out fractional error: A rms 0.0062 max 0.0740; B rms 0.0032 max 0.0240
  held-out residual variance inside the basis: pooled 0.897, median node 0.894, lowest node 0.256
  weight errors over the head's predictive sigma: rms 2.16; per component 1.27 1.79 2.10 1.26 0.94 3.10 2.75 3.72 1.40 1.48
teff-alternate: 78 training and 78 held-out nodes, 10 components, length-scale floors 0.05, 1.22, 2
  held-out fractional error: A rms 0.0069 max 0.1598; B rms 0.0049 max 0.0599
  held-out residual variance inside the basis: pooled 0.915, median node 0.871, lowest node 0.435
  weight errors over the head's predictive sigma: rms 2.54; per component 0.83 1.21 2.34 2.95 3.45 1.66 0.76 5.32 0.39 2.06
```

### A.4 The review's calibration scripts, re-run

The two scripts are the reviewer's and are not in the repository
(`~/.cache/ampere-gates/w83-memo-review/zcheck.py` and `zcheck2.py`); they read
the files §A.3's run left under `~/.cache/ampere-emulator-probes/`. Re-run from
this worktree on 2026-12-25, a few seconds each; an excerpt:

```
$ pixi run --frozen -e dev python zcheck.py
logg45: all nodes 52, rms z 2.16; Teff strictly inside 48
  per component 1.27 1.79 2.10 1.26 0.94 3.10 2.75 3.72 1.40 1.48
  Teff 7400 n 2 rms z 4.41; Teff 7600 n 2 rms z 4.14
  sigma_k max/min across nodes 1.13 1.14 1.11 1.03 1.03 1.05 1.00 1.02 1.00 1.00
  nugget sd / median predictive sd 0.92 0.90 0.86 0.42 0.43 0.75 0.19 0.60 0.16 0.04
teff-alternate: all nodes 78, rms z 2.54; Teff strictly inside 72
  per component 0.83 1.21 2.34 2.95 3.45 1.66 0.76 5.32 0.39 2.06
  share of sum z^2 from top 10% of nodes 0.91, median |z| 0.40, |z|<1 0.79
  rms z by Teff (6 nodes each): 5100 8.68, 5300 1.66, 5500 1.18, 5700 0.95, 5900 0.53, 6100 0.67,
    6300 0.75, 6500 0.36, 6700 0.37, 6900 0.33, 7200 0.61, 7600 0.79, 8000 0.73
$ pixi run --frozen -e dev python zcheck2.py
logg45: factors 1.30 1.85 2.16 1.26 1.00 3.20 2.70 3.61 1.41 1.39 (in-sample, floored at one)
  after: Teff<=5100 1.29 (n 2), elsewhere 0.98 (n 46)
  Spearman cross-component rms 0.43, max 0.87, independent expectation 0.14
  eigenvalues of cov(z) 20.54 9.58 6.87 1.73 0.76 0.37 0.23 0.14 0.06 0.03, top two 0.75
  objects at 5100 K: 1 of 32
teff-alternate: factors 1.00 1.24 2.44 3.07 3.59 1.73 1.00 5.54 1.00 2.13 (in-sample, floored at one)
  after: Teff<=5100 2.77 (n 6), elsewhere 0.45 (n 66); nodes with rms z<0.5 0.68
  Spearman cross-component rms 0.26, max 0.57, independent expectation 0.12
  Pearson cross-component rms 0.55 (zcheck.py), 0.27 excluding Teff<=5100
  eigenvalues of cov(z) 54.84 6.89 2.20 0.87 0.56 0.39 0.29 0.26 0.19 0.05, top two 0.93
  objects at 5100 K: 2 of 32
```

The scripts' output is condensed above (their lines are longer); no number is
altered.
