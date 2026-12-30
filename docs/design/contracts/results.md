# Ampere v2 — Results, Provenance & Plotting Contract (W1.8)

Status: **frozen at `spec-v1.0`** (the tag created at the W1.13 merge,
2026-09; any later change to a §4 contract requires a decision-log entry in
`DEVELOPMENT_PLAN.md` in the same PR — ground rule 9; the §15 rulings of
2026-09-03 are all landed). Implements `DEVELOPMENT_PLAN.md` §4.6,
and discharges the obligations `inference.md` §18, `likelihoods.md` §16,
`parameters.md` §13, `results_schema.md` §16/§17.6, `lowering.md` §9.2 and
`diagnostics.md` §7 place on this item. Code: `ampere/results/`. Tests:
`tests/results/test_results.py`.

Every worked example below is executed as a doctest by
`tests/results/test_results_doctests.py`, so this document cannot drift from the
implementation without the suite going red. The examples share one namespace and
build on each other; read them in order.

Where this document and `DEVELOPMENT_PLAN.md` disagree, the plan wins and this
document is wrong — file it as a decision-log correction.

---

## 1. What this contract is for

Everything upstream of here produces one number and a handful of arrays per
draw. This contract decides what is *kept*, in what shape, and what may be
concluded from it later.

`DEVELOPMENT_PLAN.md` §4.6 makes the remit small and absolute: **ArviZ is the
single results format**, every engine emits it, all plotting is written once
against it, and serialisation is netCDF. That is a reaction to a specific
failure. Legacy ampere's `mixins.py` gave each sampler driver its own results
handling and its own plotting, so a fix to one never reached the others and
"sampler plotting parity" was a thing that had to be maintained by hand and
therefore was not. The cure is not a tidier monolith; it is that **every
function here takes the emitted run and nothing else**. A plotting function that
knew which sampler produced its input would be reintroducing the bug.

The second half of the remit is provenance, and it is not book-keeping.
`lowering.md` §9.2 establishes that a lowered model's random draws depend on the
*order* ampere emits its parameters in, so a seed alone does not identify a run;
`DEVELOPMENT_PLAN.md` §7 requires trained-artefact cache keys to hash the
model/prior/data spec so stale artefacts invalidate themselves. Both land here,
in the same hash.

It is **backend-neutral**, and its one dependency is optional: `ampere.results`
imports arviz lazily and never at module import (§10).

*(**Amended W2.15**, 2026-09-08: arviz has not been optional since W2.2.
Peter's ruling on §15 R1 promoted arviz **and** h5netcdf into
`[project.dependencies]` at the moment the engine drivers made emission
load-bearing, and the `arviz` extra was deleted rather than kept as an empty
alias. Backend neutrality is unchanged, and so is the mechanism — the import
is still lazy and still raises `OptionalDependencyError` on use. What changed
is the reason for the laziness: import cost on the provenance-only path many
callers take, and a legible failure in a hand-assembled environment, rather
than optionality.)*

### Setup for the examples

```pycon
>>> import json
>>> import pathlib
>>> import tempfile
>>> from typing import Any, ClassVar
>>> import numpy as np
>>> import scipy.stats as st
>>> import astropy.units as u
>>> from ampere.core import (
...     Dataset, DatasetCollection, FittingProblem, Instrument, Model, ModelResult,
...     Parameter, Spectrum, Tie, Transformation,
... )
>>> from ampere.results import (
...     DrawRecorder, canonical_json, container_from_dict, container_to_dict,
...     describe_likelihood, emit, from_netcdf, gp_localisation_caveat, hash_of,
...     model_result_to_dict, plot_gp_localisation, problem_fingerprint,
...     provenance_attrs, to_netcdf, training_pair_to_dict,
... )

```

The problem every example below is emitted from is `inference.md` §15's — two
datasets, one two-channel model, an instrument chain each, and a calibration
nuisance tied across them. It is chosen because it is the smallest composition
that exercises everything this contract has to get right: a tie (one merged name
with two leaves), a per-dataset decomposition with more than one term, and two
observed containers with different coordinates and different units.

```pycon
>>> class Powerlaw(Model):
...     def __init__(self, **grids):
...         self._channels = tuple(grids)
...         for name, grid in grids.items():
...             self.register_buffer(name, np.asarray(grid, dtype=float), unit=u.micron)
...         self.register_parameter(Parameter("index", st.norm(-1.0, 0.5)))
...         self.register_parameter(Parameter("norm", st.loguniform(0.1, 10.0)))
...     def evaluate(self, **values):
...         ctx = self.context(values)
...         return ModelResult({
...             name: Spectrum(ctx[name] * u.micron, ctx["norm"] * ctx[name] ** ctx["index"] * u.Jy)
...             for name in self._channels
...         })
>>> class Calibrate(Transformation):
...     ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
...     def __init__(self, **kwargs):
...         super().__init__(**kwargs)
...         self.register_parameter(Parameter("scale", st.lognorm(0.2)))
...     def apply(self, samples, values):
...         return samples.with_values(samples.values * self.context(values)["scale"])
>>> blue_grid, red_grid = np.array([1.0, 2.0, 4.0]), np.array([10.0, 20.0, 40.0])
>>> blue_data = Spectrum(
...     blue_grid * u.micron, [1.0, 0.5, 0.25] * u.Jy, uncertainty=[0.05] * 3 * u.Jy
... )
>>> red_data = Spectrum(
...     red_grid * u.micron, [0.1, 0.05, 0.025] * u.Jy, uncertainty=[0.005] * 3 * u.Jy
... )
>>> joint = FittingProblem(
...     Powerlaw(blue=blue_grid, red=red_grid),
...     DatasetCollection({
...         "blue": Dataset(blue_data, Instrument([Calibrate()], channel="blue")),
...         "red": Dataset(red_data, Instrument([Calibrate()], channel="red")),
...     }),
...     ties=[Tie(
...         "calibration",
...         ("blue.instrument.calibrate.scale", "red.instrument.calibrate.scale"),
...     )],
...     seed=20260902,
... )

```

## 2. The objects

| Object | Role |
|---|---|
| `emit` | Draws + one `Evaluation` per draw → the run, as a `DataTree` |
| `DrawRecorder` | The same, accumulated a draw at a time, for a driver that does not hold its chain as an array |
| `to_netcdf` / `from_netcdf` | The serialisation `DEVELOPMENT_PLAN.md` §4.6 names |
| `provenance_attrs` | The `ampere_*` attributes every run carries |
| `canonical_json`, `hash_of`, `hash_container`, `problem_fingerprint` | The hashing recipe (§9) |
| `describe_likelihood` | Family + noise + solver + kernel + censoring, which no other spec serialises (§12, Q8) |
| `container_to_dict` / `model_result_to_dict` and their inverses | `results_schema.md` §17.6's unclaimed serialisation (§11) |
| `add_posterior_predictive`, `add_residuals`, `gp_localisation`, `add_pointwise_log_likelihood`, `add_predictions` | Groups computed on demand, never stored by default (§7; the fourth is §6's, added W2.8; `add_predictions` added W8.19) |
| `write_training_set` / `append_training_set` / `read_training_set` | §11 layer 2's on-disk training set (added W2.8) |
| `plot_*` | The plotting surface (§8) |
| `ResultsError` | This contract's error; a `ContractError`, hence a `ValueError` |

### A note on `InferenceData`

`DEVELOPMENT_PLAN.md` §4.6 says "ArviZ `InferenceData` is the single results
format". ArviZ 1.0 retired the `InferenceData` *class* in favour of
`xarray.DataTree`. **The format is unchanged** — the same named groups, the same
netCDF layout, and `arviz.from_netcdf` still reads files written by ArviZ 0.x —
so the decision stands untouched and only the Python type moved. Everything here
returns and accepts a `DataTree`. §15's ruling request R3 asks Peter to ratify
the wording change rather than let two documents disagree quietly.

## 3. The simple path

An engine driver has a θ and wants the run recorded. That is two lines, and the
recorder evaluates the problem itself when it is not handed an `Evaluation`:

```pycon
>>> recorder = DrawRecorder(joint, chains=2)
>>> rng = np.random.default_rng(20260902)
>>> for chain in (0, 1):
...     for _ in range(4):
...         _ = recorder.record(joint.prior_transform(rng.random(joint.free_size)), chain=chain)
>>> run = recorder.emit(engine="emcee")
>>> sorted(run.children)
['constant_data', 'log_likelihood', 'observed_data', 'posterior', 'sample_stats']

```

A driver that already holds its chains as an array calls `emit` directly with
the array and the evaluations; `DrawRecorder` is a convenience over it, not a
second path.

**`evaluate`, not `log_prob`.** `inference.md` §10 shapes `Evaluation` to be
exactly a per-draw record — the split, the per-dataset terms, the failure — in
one pass. A driver that calls `log_prob` has thrown that away and cannot get it
back without re-evaluating, so this contract refuses the float rather than
silently storing less:

```pycon
>>> emit(joint, np.zeros((1, 3)), [joint.log_prob({"model.index": -1.0, "model.norm": 1.0, "calibration": 1.0})])
Traceback (most recent call last):
    ...
ampere.core.exceptions.ResultsError: every recorded draw must be a FittingProblem.evaluate()
result, got float. ...

```

## 4. The groups, and what is in each

| Group | Contents | Dims |
|---|---|---|
| `posterior` | one variable per **merged parameter name** | `(chain, draw)`, plus a named dimension for an array-valued parameter |
| `sample_stats` | `lp` (= `log_prob`), `log_prior`, `log_likelihood` (the scalar joint), `failed`, `failure_reason`, `failure_where`, and — *(Amended W5.0, engine-conditional)* — `proposal_log_density` | `(chain, draw)` |
| `log_likelihood` | one variable per **dataset label** — the per-dataset decomposition (§5) | `(chain, draw)` |
| `observed_data` | one variable per dataset: the observed values | the dataset's own coordinate axis |
| `constant_data` | per dataset: uncertainties, mask, extra coordinates, and any axes that are not dimensions | as above |
| `calibration` | *(added W3.6)* `diagnostics.md` §11's family D, when a run has been calibrated: `ranks`, `coverage`, `ks_pvalue`, and the route's own extras; *(added W8.17)* after a predictive check, the `predictive_*` variables (§7), which may also be the group's only contents | `(simulation, parameter)`, `(level, parameter)`, `(parameter,)`, `(predictive_draw, predictive_dataset)` |
| `marginals` | *(added W3.4)* a truncated-marginal SBI run's per-marginal ratio estimators, evaluated on a grid over the final truncation box: `grid`, `grid_constrained`, `log_ratio`, `log_density`, and at `marginals=2` the pairs' `pair_grid_row`/`pair_grid_column`/`pair_log_ratio`/`pair_log_density` | `(marginal_parameter, marginal_node)`; `(marginal_pair, marginal_row, marginal_column)` |

None of the groups above is the root attributes themselves — those are §9's,
and *(added W3.12)* they gain one more member there: `ampere_model_hash`,
written on every run (and, §11, every training set) beside the spec, problem
and data hashes.

**Derived parameters in `posterior`** *(added W7.0, ruled by Peter 2026-10-05,
D2; schema 10)*. A merged parameter name in the `posterior` group is a free one
*or a derived one* (`parameters.md` §9, "`Derived`"): each derived parameter is
one variable under its merged name, beside the free ones and not in a separate
group, on **every** engine — emcee, dynesty, zeus, NUTS, VI, SBI — because it
is computed from the stored draws at emission, the single source, and a
deterministic function of each stored draw does not care where the draw came
from. Each expression is evaluated **once, vectorised** over `(chain, draw,
*shape)`, in evaluation order so a derived input to another derived parameter
is formed first, with no per-draw loop. The broadcasting rule: an input of
per-draw shape `s` is padded to `(chain, draw, *(1,) * (k - len(s)), *s)`, `k`
the largest per-draw rank among the expression's inputs — which reproduces
numpy's own broadcasting of the per-draw values for a scalar beside a plate
member `(N,)`, a non-plate `(3,)` beside a scalar, and a plate member `(N, 3)` —
and the result is padded the same way to the declared shape. A shaped derived
variable takes the named dimension and index coordinate a free one of its shape
would. The root attribute `ampere_derived` (§9) names them, so a consumer that
must not treat a deterministic function of draws as a sampled dimension can
tell: R-hat and ESS on one are meaningful, `plot_trace` may show it, and the
SBC and TARP routes operate on the free vector and never see it. An `Optimum`
stays on the free vector (§10b of `inference.md`); a derived value at the
optimum is `complete()` of its constrained vector, left to the caller.

**The weighted/approximate-draw rule, stated once** *(added W5.0, ruled by
Peter 2026-09-10 on the inference-extensions memo §5, §7.1–7.2)*. dynesty's
own convention — nested sampling's dead points are *weighted*, and every
consumer of the `posterior` group from `arviz.summary` to a corner plot
assumes equal weight, so the emitted draws are `dynesty.utils.resample_equal`
of the dead points, the *original* count recorded on the engine's own
attribute (`ampere_dynesty_dead_points`) and the raw weighted output kept on
the driver (`DynestyEngine.sampler.results`) rather than discarded — is now
the contract's, for any future engine whose draws arrive weighted rather than
one-for-one.

The second half of the same rule is new at W5.0: **every engine whose stored
draws are not draws from the target records the proposal's own log-density
per draw**, in `sample_stats.proposal_log_density`, in the *same coordinates*
the stored `log_prior`/`log_likelihood` already are — the constrained
free-parameter vector, not an internal unconstrained one a fitted guide or a
trained density estimator may have worked in. That one requirement is what
makes

```
weight = exp(log_prior + log_likelihood - proposal_log_density)
```

a valid (self-normalising) importance weight computed from the stored groups
alone, on any engine, without knowing which one produced the run:
`VIEngine`'s fitted guide and `SBIEngine`'s trained density estimator both
write it — checked, not merely asserted, by a test that reweights a VI run's
stored draws with nothing but this formula and confirms the corrected mean
agrees with an independent emcee reference on the same toy problem
(`tests/inference/test_vi.py`). An exact sampler's draws *are* draws from the
target, so the column is simply absent — there is no proposal distinct from
the posterior to record a density for.

The posterior is keyed by the merged name, which is the third of the three
reasons `inference.md` §4.5 gives for the nested merge topology: a merged name
is "a `Tie` site, a `free_labels()` entry, an ArviZ coordinate, a corner-plot
axis label, and a string a user types". A tie is one dimension with one name, in
the results as everywhere else:

```pycon
>>> sorted(run["posterior"].data_vars)
['calibration', 'model.index', 'model.norm']
>>> run["posterior"]["calibration"].dims, run["posterior"]["calibration"].shape
(('chain', 'draw'), (2, 4))
>>> sorted(run["log_likelihood"].data_vars)
['blue', 'red']

```

Observed data keep their own coordinates, scoped by dataset label so that two
spectra of different length can live in one file, with units recorded as CF-style
attributes:

```pycon
>>> run["observed_data"]["blue"].dims
('blue_spectral_axis',)
>>> run["observed_data"].coords["blue_spectral_axis"].values.tolist()
[1.0, 2.0, 4.0]
>>> run["observed_data"]["blue"].attrs["units"]
'Jy'
>>> sorted(run["constant_data"].data_vars)
['blue_uncertainty', 'red_uncertainty']

```

The rule for dimensions, stated once. A **gridded** kind (`Image`, `Cube`) takes
one dimension per axis. A **point** kind with a single axis takes that axis, so a
spectrum plots against wavelength with nothing further asked of the caller. A
point kind with several axes — a `VisibilitySet`'s *u* and *v*, which index
samples jointly rather than separately — takes one sample dimension `<label>
_index`, and its axes become ordinary variables on it. Complex values are split
into `<label>_real` and `<label>_imag` because netCDF has no complex type, and
named so that nothing mistakes one part for the whole.

**A kind may declare a default plotted coordinate** *(Amended W5.3)*.
`FunctionSamples.PLOT_COORDINATE` is a `ClassVar` beside `AXES`/`LAYOUT`/
`ALLOW_COMPLEX` — `None` (nothing declared), an axis name, or a callable
taking the kind's own axes (`Mapping[str, Axis]`) and returning
`(coordinates, label)` — resolved once, against the *live* container, at the
point `ampere.results.derived` builds a group for it, and stored on the group
alongside the axes themselves. It is a kind attribute exactly as `AXES` is
(D1 of Phase 4: "a kind is class attributes"), not a change to this section's
shape: a single-axis kind needs nothing here, because it already has its one
coordinate. `VisibilitySet` declares baseline length (`hypot(u, v)`);
`ClosurePhases` declares the longest of its three baselines. §8 is where a
plot resolves it.

*(Amended W6.7, 2026-09-29.)* **A point estimate is not a run, and has its
own tree.** `ampere.results.Optimum` — what `ampere.inference.optimise` and
`warm_start_gp` return (`inference.md` §10b) — is a frozen dataclass whose
`to_datatree()` writes **one group, `optimum`**, and **no `posterior`**:
`unconstrained` and `constrained` along a `free_parameter` dimension whose
coordinate is the free labels, and, when the Hessian was positive definite,
`covariance` over `(free_parameter, free_parameter_2)` in the unconstrained
coordinates. The root attrs are the problem's provenance at the time plus
`ampere_optimum_*` (route, backend, identity hash, free names and shapes, the
density in both conventions, the covariance refusal, convergence, message,
evaluation count and per-start summaries as canonical JSON), so the tree
round-trips through `to_netcdf`/`from_netcdf` and `Optimum.from_datatree`.
Nothing that reads a run's `posterior` can mistake a mode for a draw, which
is the point: ArviZ would otherwise compute an R-hat over one value.
*(Amended W7.6, 2026-10-07.)* The record gains one frozen field,
`coordinates`: one entry per free label, `"constrained"` or
`"unconstrained"`, naming the coordinates the minimiser moved that entry in
(the `"scipy"` route moves a `Logit` box or a `Log` floor in its normalised
constrained value, kept inside the support by `bounds=` or by reflection;
every other route moves `u`), written as
`ampere_optimum_coordinates` in canonical JSON and read back as all
`"unconstrained"` when absent (an optimum stored by the beta); the
covariance stays in the unconstrained coordinates and the identity hash does
not see the field. *(Amended W7.12, 2026-10-07.)* An optimum the
ensemble engines compute for their own default start is the same record, and
reaches the run as `ampere_start` beside the new `ampere_start_kind =
"optimum"` (§9).

### Array-valued parameters are never 10⁵ names

`likelihoods.md` §16(a) is explicit: "the latent block cannot be labelled with
`free_labels()` at scale: 10⁵ scalar names is the wrong ArviZ representation,
and a named dimension with a coordinate is the right one." An array-valued
parameter is therefore **one variable with a named dimension**, whatever its
size, and `free_labels()` is not what names it:

```pycon
>>> from ampere.core import GaussianProcessNoise, Likelihood, Matern32, PoissonFamily
>>> counts = Spectrum([1.0, 2.0, 3.0] * u.um, np.array([4.0, 7.0, 2.0]))
>>> class Rate(Model):
...     def __init__(self, grid):
...         self.register_buffer("grid", grid, unit=u.um)
...         self.register_parameter(Parameter("rate", st.loguniform(0.5, 50.0)))
...     def evaluate(self, **values):
...         ctx = self.context(values)
...         return Spectrum(ctx["grid"] * u.um, np.full(ctx["grid"].shape, ctx["rate"]))
>>> latent = FittingProblem(
...     Rate(np.array([1.0, 2.0, 3.0])),
...     [Dataset(
...         counts,
...         likelihood=Likelihood(PoissonFamily(), GaussianProcessNoise(Matern32(0.3, 1.0))),
...         label="counts",
...     )],
... )
>>> draws = np.zeros((1, 2, latent.free_size))
>>> draws[..., 0] = 3.0
>>> latent_run = emit(latent, draws, [[latent.evaluate(draws[0, d]) for d in (0, 1)]])
>>> sorted(latent_run["posterior"].data_vars)
['counts.latent.z', 'model.rate']
>>> latent_run["posterior"]["counts.latent.z"].dims
('chain', 'draw', 'counts.latent.z_dim_0')

```

A **plate** member takes the plate's own name as its dimension, so every member
of one plate shares one dimension and one coordinate — which is what makes
`hierarchical_population.md` §10.5's "`objects.theta` should be one dimension
with the dataset labels as its coordinate" expressible at all. And when the
plate is routed element by element, the coordinate is **read off the mapping's
own `Binding.index` entries** rather than guessed from the dataset ordering:

```pycon
>>> from ampere.core import HierarchicalPrior, ParameterSet, Plate, PlateBinding
>>> from ampere.results.emission import _dimension_names, _index_coordinate
>>> plate = Plate(
...     "objects", size=2,
...     hyperparameters=[Parameter("mu", st.norm(0.0, 5.0))],
...     members=[Parameter("theta", HierarchicalPrior("norm", {"loc": "mu"}))],
... )
>>> mapping = ParameterSet.merge(
...     {
...         "population": ParameterSet([], plates=[plate]),
...         "ngc1": ParameterSet([Parameter("cal", st.lognorm(0.1))]),
...         "ngc2": ParameterSet([Parameter("cal", st.lognorm(0.1))]),
...     },
...     plate_bindings=[
...         PlateBinding("population.objects.theta", "ngc1", "theta", 0),
...         PlateBinding("population.objects.theta", "ngc2", "theta", 1),
...     ],
... )
>>> member = mapping.merged["population.objects.theta"]
>>> _dimension_names(member)
('objects',)
>>> _index_coordinate(mapping.bindings, member)
['ngc1', 'ngc2']

```

`hierarchical_population.md` §10.2 asks for exactly this — "that ordering then
becomes part of the run's provenance, because it defines which posterior element
belongs to which object — W1.8 must record the dataset labels as the plate's
coordinate, not an integer range". Reading the bindings rather than the
collection order is what keeps it true when the wiring is *not* in dataset order.
Where nothing routes the block element by element, the honest label is an integer
range, and `emit(..., coords=...)` is how a caller supplies a better one.

## 5. "Per-sample `log_likelihood`" — the ambiguity, resolved

`DEVELOPMENT_PLAN.md` §4.6 asks that "every run stores per-sample
`log_likelihood` and `log_prior`". `likelihoods.md` §16(b) points out that the
sentence has two legitimate readings and that they differ *for this project*:

- the **scalar joint** log-likelihood per posterior draw, which is what design
  horizon (b)'s population importance reweighting needs, and what
  `FittingProblem.log_likelihood` returns;
- ArviZ's own `log_likelihood` group, which is conventionally
  **per-observation**, because that is what LOO and WAIC consume — and which
  `diagnostics.md` §3.3 reads §4.6 as promising.

**Ampere stores the scalar joint in `sample_stats`, and the per-*dataset*
decomposition in the `log_likelihood` group.** Neither reading is discarded and
neither is silently substituted for the other.

The per-dataset decomposition is the one that is always well defined. A GP
likelihood does not factorise over observations — the samples are not
independent, so the joint value is not a sum of per-point terms — whereas
datasets *are* conditionally independent given θ by `inference.md` §7's single
modelling assumption, which is the whole reason a joint fit is a sum. So the
split adds up exactly, and it does so on a stored run as it does in memory:

```pycon
>>> joint_ll = run["sample_stats"]["log_likelihood"].values
>>> summed = run["log_likelihood"]["blue"].values + run["log_likelihood"]["red"].values
>>> bool(np.allclose(summed, joint_ll))
True

```

The group says which decomposition it is, in its own attributes, so no consumer
has to *assume* ArviZ's convention applies:

```pycon
>>> run["log_likelihood"].attrs["ampere_decomposition"]
'per_dataset'

```

Practical consequence, stated plainly: `arviz.loo` over this group computes
**leave-one-dataset-out**, which is a meaningful quantity for a joint fit and a
useless one for a single-dataset fit of 10⁵ points. That is a reason to label the
group, which this contract does, and not a reason to withhold it.

### A prior-rejected draw stores NaN, and it matters

`inference.md` §10 returns `-inf` for `log_prob` **without evaluating the
model**, `NaN` for `log_likelihood`, and records no failure. §18(c) asks this
contract not to flatten that on the way in, and it does not:

```pycon
>>> outside = {"model.index": -1.0, "model.norm": 1e9, "calibration": 1.0}
>>> rejected = emit(joint, np.array([joint.parameters.pack(outside)]), [joint.evaluate(outside)])
>>> stats = rejected["sample_stats"]
>>> float(stats["log_prior"].values[0, 0]), bool(np.isnan(stats["log_likelihood"].values[0, 0]))
(-inf, True)
>>> bool(stats["failed"].values[0, 0])
False

```

"Not evaluated" and "impossible" are different statements. An importance
reweighting consumer must be able to tell them apart, and coercing NaN to `-inf`
destroys the distinction irreversibly — the point would then be indistinguishable
from one the likelihood genuinely scored as impossible. The per-dataset group
records the same thing the same way: NaN, not zero, because a dataset that was
never scored contributed nothing rather than contributing nothing *to the sum*.

## 6. The per-observation decomposition: named, and deliberately not computed

`likelihoods.md` §16(b) says that if this contract wants ArviZ's per-observation
convention "it must choose a decomposition and name it — the leave-one-out
conditional terms are the standard choice and are computable from the same
Cholesky this contract already forms". The decision is to **name it and defer
computing it**, for three reasons that are worth separating.

1. **It is a `likelihoods.md` API addition, not a results one.** For an
   independent-noise likelihood the per-observation terms are the family's own
   `log_prob` evaluated pointwise; for a GP likelihood they are the leave-one-out
   conditional terms `log N(y_i | μ_i^{-i}, σ_i^{2,-i})`, obtainable in closed
   form from the same Cholesky (`μ_i^{-i} = y_i - [K̃⁻¹y]_i / [K̃⁻¹]_{ii}`,
   `σ_i^{2,-i} = 1/[K̃⁻¹]_{ii}`). Neither is reachable from outside
   `Likelihood`, so emitting them means adding a method to a merged contract.
   This item may not do that unilaterally (`AGENTS.md` ground rule 9); §15's R2
   asks for it.
2. **Two different decompositions must not share a name.** Writing
   independent-noise pointwise terms and GP conditional terms into one group
   called `log_likelihood`, alongside the per-dataset terms, would give
   `arviz.loo` three different meanings depending on the fit. Each needs its own
   group and its own declared decomposition.
3. **The cost is real and the demand is not yet.** Per-observation terms are
   `N_draws × N_obs` per dataset; the per-dataset decomposition is
   `N_draws × N_datasets`. Nothing in Phase 1 consumes the former.

**Reserved now**, as the constant
`ampere.results.POINTWISE_LOG_LIKELIHOOD_GROUP` rather than in prose: the group
name `pointwise_log_likelihood`, with a required `ampere_decomposition`
attribute taking one of `"factorised"` (independent noise; exact) or
`"conditional_loo"` (GP; the leave-one-out conditionals named above). Written
only by an explicit call, never by default. A run emitted today is
forward-compatible with one emitted after it lands, because the group it would
occupy is empty rather than misused.

*(Landed at the freeze — ruled 2026-09-03, §15 R2, with the decision-log
entry: `Likelihood.pointwise_log_prob` now computes both decompositions
under exactly these names — the family's pointwise terms for independent
noise, `GPSolver.conditional_loo` for a GP — see `likelihoods.md` §8. The
not-stored-by-default rule is unchanged: emitting the group remains an
explicit call, and the emission helper itself is Phase 2's, beside the
engine drivers that produce runs worth decomposing.)*

*(Landed W2.8.* `ampere.results.add_pointwise_log_likelihood(tree, problem)`
is that helper, and it is the only thing that writes the group. It stores one
term per retained observation on the container's own coordinate axis, masked
samples as NaN; it declares the decomposition per variable as well as on the
group, since a joint fit that mixes an independent-noise dataset with a GP one
has two of them and no single honest answer; and where the solver does not
implement `conditional_loo` it **refuses by name rather than falling back to a
dense solve**, because at the sizes `QuasisepGP` exists for that substitution
is a different program and not a slower answer.
`ampere.results.pointwise_as_log_likelihood(tree)` is the one-line bridge to
`arviz.loo`, which reads the group *named* `log_likelihood` — where ampere
deliberately keeps the per-dataset split (§15 R6), so the swap has to be
explicit rather than discovered by experiment.*)

*(Amended W5.9.* A third decomposition, `"joint"`, for a
`JointGaussianProcessNoise` group (`likelihoods.md` §7). A group's `T` channels
are **not** independent, so a leave-one-out conditional of one channel alone
would condition on its sibling's value at the same sample without saying so.
What is independent is the group's **rotated outputs** — the residuals in `B`'s
eigenbasis, which is what makes the joint solve `T` scalar solves — so those
are what the pointwise group stores: output `s` under the group's `s`-th member
label, on the grid every channel shares, with the per-variable
`ampere_decomposition` reading `"joint"`. Like `conditional_loo` the terms do
not sum to the joint value.

Storing output `s` under member `s` is a storage convention, not a claim that
the output "is" that channel: the eigenbasis rotates with θ. The convention is
the right one because there are exactly `T` of each and they share one grid, so
the group needs no coordinate axis of its own; and the rotation itself is
recovered per draw from `JointGaussianProcessNoise.eigen(values)`, which is
where a consumer that needs it should look. The per-dataset `log_likelihood`
group a run always carries is where the group's own single term lives, keyed by
the group's label — `inference.md` §4.9's `"joint"` entry. Family B and C
diagnostics read the pointwise group, so they run per rotated output too.)*

## 7. Groups a run does not store, and the rule for getting them

`diagnostics.md` §7 puts two questions to this contract.

**Are posterior-predictive replicates stored by default?** *No.* The cost is
`N_draws × N_obs` per dataset — for a 10⁵-point spectrum and 10⁴ draws, 8 GB of
float64 in a file whose whole point is being cheap enough to archive — and family
B needs them only when a check is actually asked for.
`ampere.results.add_posterior_predictive` computes them into the reserved group
`posterior_predictive`, drawing through `FittingProblem.simulate(observe=True)`
so the replicates come from the same `LikelihoodFamily.sample` the likelihood
scores with, never from a Gaussian assumption bolted on at the diagnostic layer
(`inference.md` §13). It takes its randomness from the named sub-stream
`"posterior_predictive"`, distinct from `"simulate"` on purpose: adding a
predictive check must not change an SBI budget's draws (`lowering.md` §9.2).

**Where do signed per-point residuals live?** In the reserved group `residuals`,
also on demand, computed by `add_residuals`. `diagnostics.md` §3.3 is precise
about why this is not free: §4.6's log-likelihood requirement makes the
posterior-predictive half cheap, but a Ljung-Box whiteness statistic needs the
**sign**, and for a Gaussian noise model `log_likelihood_i` recovers
`|residual_i|` and not its sign. The derivation is fixed here so no
implementation has to invent it:

> The standardised residual of dataset *d* at draw *k* is
> `r_dk = (observed_d − predicted_d(θ_k)) / σ_d`, with `predicted_d(θ_k)` the
> instrument chain's output — `Dataset.predict` on the model result at `θ_k` —
> and `σ_d` the observed container's own `masked_uncertainty()`. Masked samples
> are carried as NaN, never dropped, so the coordinate axis stays the
> container's own and the statistic decides for itself what to do with a gap.

Family C's input is not a group at all: `likelihoods.md` §16 fixes it as
`Likelihood.conditional`, which returns a signed mean and a variance **on the
full coordinate axis, masked samples included** — because "what would the GP have
said here?" is exactly the question asked about an excluded region.
`gp_localisation` evaluates it across posterior draws into the reserved group
`gp_localisation`.

All three are declared surfaces with no implementation. Phase 2 lands them behind
the backends that make them computable; W1.8's job is that their group names,
their inputs and their cost policy are settled first, so two backend tracks and
three diagnostic families write against one already-agreed answer.

*(**Amended W2.15**, 2026-09-08: all three landed, with the group names, the
inputs and the cost policy exactly as fixed here — `add_residuals` and
`gp_localisation` at W2.7, `add_posterior_predictive` at W2.8, all in
`ampere.results.derived`. One correction of expectation rather than of
contract: they landed **on the numpy path in `ampere.results`**, not behind a
backend. They consume a stored run and a problem through the contract
surfaces, which every backend already satisfies, so there was nothing for a
backend to supply.)*

*(**Amended W5.3**, lifting §13 item 14: all three of `add_posterior_predictive`,
`add_residuals` and `gp_localisation` gain `component=` — `"real"`, `"imag"`,
`"abs"` or `"phase"` — deriving `<label>_<component>` for a complex-valued
dataset instead of refusing outright (the refusal, naming the four choices,
stands when `component` is not given). And where the observed container is a
point kind with several axes, its own axes now become ordinary variables on
the group too — mirroring `observed_data`/`constant_data`'s own convention
(§4) — plus, where the kind declares one, its `PLOT_COORDINATE` default,
precomputed here against the live container and stored alongside them. §8 is
where a plot resolves `coordinate=`/`component=` against what is stored
here.)*

*(**Amended W8.33**, ruled by Peter 2026-12-25: `component=` is applied to the
complex datasets of a call, and the real ones are stored as they are, so one
call covers a joint fit of visibilities and a real dataset. This holds for
`add_posterior_predictive`, `add_residuals`, `add_predictions` and
`gp_localisation` (which names `<label>_<component>_mean` and `_variance` for
a complex dataset and `<label>_mean` and `_variance` for a real one). Refused:
a complex dataset with no `component=`; a `component=` when the call holds no
complex dataset; a call where a complex dataset's
`<label>_<component>` is the label of a real dataset in it, since one variable
would replace the other (two complex datasets whose names chain, `a` and
`a_abs`, are both kept, in either order); and a call where a dataset's stored
name is also another's axis or coordinate variable, such as `vis_index` beside
a visibility dataset `vis`. A group made by a call holding both kinds, with
`component=`, carries the attribute `ampere_uncomponented_datasets`, a JSON list
of the real labels it holds bare. A reader takes each of those names as its own
label, even one ending in `_real` or another view's suffix, and reads it without
`component=`; `ampere.results.derived.base_label` takes the list as `real=`.
`ampere.results.uncomponented_datasets(group)` returns the list.
`average_predictives` carries the attribute onto the group it returns, and
refuses runs whose groups differ in that list or in a variable's dimensions. A group
over one kind has no such attribute and is as before, so no existing
single-kind result changes. No schema bump.)*

*(**Added W3.6**, 2026-09-09: a fourth group joins the three, on the same
terms. `diagnostics.md` §11's family D — posterior calibration — writes
`calibration`, and it is not stored by default for the reason none of these
are: computing it costs either a fresh simulation batch (an amortised
posterior, re-conditioned for free) or a **full fit per simulation** (any other
engine), which is a cost no emission may impose on a caller who did not ask for
it. `ampere.results.attach_calibration` is the only writer; the group's shape
is in §4's table; and it declines the `AnomalyScore` convention exactly as
family B does, because a rank histogram is not a coordinate-indexed deficiency
map. The randomness comes from the named sub-stream `"calibration"`, distinct
from `"simulate"` and `"posterior_predictive"` for `lowering.md` §9.2's reason:
adding a calibration check must not change what an SBI budget simulated.)*

*(**Added W8.17**: the `calibration` group also holds the posterior predictive
check in observation space, `ampere.results.predictive_check(run, problem)`,
and no root attribute or new group. For each of up to 500 posterior draws it
compares `D = -2 log L` of the observation (from the stored `log_likelihood`
group, or `FittingProblem.evaluate_many` for an unscored run) with `D` of a
replicate drawn by `simulate_many` and scored from that simulation's own
prediction. Entries are the problem's contribution labels plus `total`.
Variables: `predictive_d_obs` and `predictive_d_rep` over
`(predictive_draw, predictive_dataset)`; `predictive_p_value`
(`P(D_rep >= D_obs)`), `predictive_median_difference`, `predictive_excess` and
`predictive_verdict` (`ok`, or `overdispersed` below 0.01; `inapplicable` with
fewer than 100 usable draws) over `predictive_dataset`;
`predictive_chain_index` and `predictive_draw_index` naming the draws used.
Attributes: `ampere_predictive_draws`, `_failures`, `_free_parameters`,
`_threshold` and `_d_obs_source`. The variable list was already open, so
`ampere_calibration_schema_version` stays 1. `attach_calibration` carries an
existing predictive check over when it replaces the group, and never takes one
from the dataset it is given: a run's check is its own. The randomness is the
sub-stream `"predictive_check"`. The p-value is conservative, as posterior
predictive p-values are in general. The verdict does not certify the width: a
posterior far too wide in one parameter usually passes (`diagnostics.md` §11).
`predictive_excess`, `mean(D_obs) - min(D_obs)` over the draws, is reported for
that case without a verdict, to be compared with
`ampere_predictive_free_parameters`.)*

*(**Added W8.25**: `predictive_excess_tail` over `predictive_dataset`, the
fraction of simulated exact Gaussian posteriors, with a flat prior and the same
numbers of free parameters and draws, whose excess is at least the observed one.
It is given for `total`, and for a dataset's entry when it is the only one; NaN
otherwise. Attributes: `ampere_predictive_excess_expected` (the mean of that
reference), `ampere_predictive_effective_draws` (what the draws used are worth
for a mean, from the whole run's stored discrepancies) and
`ampere_predictive_excess_note`, empty or up to three parts joined by `; `:
`inapplicable: ...` naming the latent Gaussian process, population or hierarchical
prior that makes the count of free parameters the wrong one, with the tail and the
expected value then NaN; `withheld: ...` for fewer than 100 usable draws or 20
effective ones, with the tail NaN; and `caution: ...` for free noise parameters, a
prior less than 10 times as wide as the posterior, or correlated draws, with the
tail given. Not a verdict, and
`predictive_verdict` does not depend on it: an informative prior, free
noise parameters or a non-Gaussian posterior can make the tail small as well (`diagnostics.md` §11 has the
measured rates). The reference is simulated from a fixed seed and touches none of
the problem's streams. No schema bump: the variable list is open.)*

*(**Added W3.4**, 2026-09-09: a fifth reserved group, `marginals`, and it is
the one that does **not** follow the rule above — a TMNRE run stores it by
default. The reason is that the three groups here, and `calibration`, are
things a run could be asked for *later*, from the stored run plus the problem;
`marginals` cannot be. It is the output of networks that exist only inside the
fit — one ratio estimator per 1-D marginal, and per pair at `marginals=2` —
and once `SBIEngine.run` returns, nothing in an archived file can reproduce
them. Marginal ratio estimation is also half of what the method **is**: a run
that trained one estimator per marginal and stored none of them would have
thrown away the answer and kept only the by-product. So the group is written
by `SBIEngine.run` itself, for `method="tmnre"` only, and it is a *summary* —
each estimator's log-ratio and its estimated marginal posterior on a grid over
the final box, in both parameterisations — never the networks, which are torch
modules with no netCDF representation and belong in W3.5's artefact store if
they are to be kept at all. The cost is bounded and small by construction:
`(free_size, 129)` for the 1-D marginals and `(pairs, 33, 33)` for the pairs,
independent of the draw count and of the data size.
The run's posterior is unaffected — a joint estimator trained on the last
round's truncated prior supplies ordinary i.i.d. joint draws, so §4's
`posterior`, `sample_stats` and `log_likelihood` groups mean exactly what they
mean for every other engine. The truncation history rides in the attrs
(`ampere_sbi_truncation`), not in a group: it is one small record per round,
which is provenance's shape and not an array's.)*

*(**Added W8.19**, 2026-12-24)* **What did the model predict, without the
data?** In the reserved group `predictions`, on demand, computed by
`add_predictions`, on the same terms as the two groups above: not stored by
default, the same problem-hash check, the same `thin` rule and `draw`
coordinate, and a NaN row for a draw the forward model cannot complete.

- One variable per dataset, named as `residuals` names its own, holding
  `predicted_d(θ_k)` — the quantity `add_residuals` forms and discards — at the
  observed coordinates and in the data's own units (the variable's `units`
  attribute). **Samples masked only on the observed side are carried with their
  predicted value, not NaN**: that mask says nobody measured them, not that the
  model has nothing there. A sample masked in the predicted container's own mask
  (by the model or an instrument step) is stored as NaN, as is a channel sample
  masked in the channel's own mask. For real-valued data, and for `component="real"` or `"imag"`,
  `observed − predictions` is the unstandardised residual wherever the latter is
  defined; for `"abs"` and `"phase"` the residual is that view of the complex
  difference, which the views of the observation and of the prediction do not
  reproduce. `component=` applies as for the other three, stored as
  `<label>_<component>` (`phase` in radians).
- With `channels=True`, one variable per model channel, `<model>.<channel>`
  (§11's naming), on the model's own grid and before any instrument step, with
  its coordinates beside it under the dimension names §11's training sets use.
  `component=` does not apply to these: a complex channel is stored as both
  `<model>.<channel>_real` and `<model>.<channel>_imag` (§4's split). A
  channel is stored in the first successful draw's unit, converting later draws
  where they can be and refusing where they cannot. A
  channel whose grid moves between draws is refused, and so is a request for
  channels when no draw could be evaluated.

ArviZ uses the group name `predictions` for out-of-sample predictions; an
ampere file's group is what is described here. No schema bump: a new group
that no run stores by default, and no root attribute (as for `calibration`
and `marginals`).

*(**Added W8.6**)* **Comparing runs.** `ampere.results.compare` reads several
runs at once, and stores nothing in any of them unless `attach_evidence` is
called. The rules a reader can rely on:

- `evidence_table(runs)` accepts any run carrying §9's evidence triple, and
  compares runs only if their `ampere_data_hash` agree; a disagreement is
  refused naming the runs and the datasets.
- A run whose likelihood was evaluated with an approximate GP solver has the
  approximation's evidence, and the table says so: an asterisk on the method in
  the printed table, one line below it naming the solvers, and
  `EvidenceTable.notes` by model name. It is read from `ampere_likelihoods` (§9),
  where each dataset's `solver` entry records the class's own declaration,
  `exact`, beside its name and settings; `ampere_solver_config` holds the settings
  alone. A `ResultsWarning` accompanies the mark unless every model used the same
  approximate solver with the same settings on the same datasets. Any evidence
  traceable to such a run is marked: the engine's, one written by
  `attach_evidence`, and an `Evidence` from `bridge_evidence` or
  `SavageDickey.evidence` (`Evidence.approximate_solvers` carries it), and those
  two functions warn when they compute on such a run; an `Evidence` constructed
  by hand is not. A joint noise group's solver is read the same way from
  `ampere_joint_noise` (§9), and is named under the group's label.
- `bridge_evidence(run, problem)` needs `posterior`, `sample_stats.log_prior` and
  `sample_stats.log_likelihood`, the problem (by `ampere_problem_hash`) and
  `ampere_approximation == "none"`. `savage_dickey(run, problem, narrow)` needs
  `posterior`, the same two conditions, and a narrower problem over the same data
  whose likelihood and prior match the wider one's at the fixed values.
- *(**Added W8.24**, 2026-12-29)* **A fixed value on the edge of its prior's
  support** (or within four representable numbers of it) is accepted by
  `savage_dickey` only under these further conditions, and each failure is refused
  by name:
  - the prior's density at the edge is finite and positive, and equals its limit
    from inside. A density that is zero, unbounded or different at the edge itself
    is refused;
  - the wider model's likelihood is continuous at the edge. This is tested at up to
    eight stored draws, one very small step inside (`1e-8` of the draws' width, or a
    few representable numbers if that is larger), and a jump of more than `1e-3`
    nats is refused; a jump further in is not seen;
  - no draw lies on the edge, and at least `MIN_DRAWS_NEAR_POINT` (40) effective
    draws lie within the kernel's reach of it;
  - it is the only value fixed. An edge together with any other fixed value, on an
    edge or not, is refused.

  The density at the edge is then a one-sided, corrected log-linear estimate. Its
  stated error combines the sampling error with the size of the correction, which
  estimates the smoothing bias and does not bound it. `docs/source/compare.rst` gives
  the measured limits: a prior steep at its edge, a likelihood small but not zero
  there, a sharp feature close to it, and the roughly 1000 effective draws that the
  warnings of a sharp feature need.
- `average_predictives(table, runs)` returns a tree of its own, not a run: one
  chain of `posterior_predictive` or `predictions` in that group's usual layout,
  with a `model` coordinate along `draw` naming each draw's model, beside
  `observed_data` and `constant_data`. It has no `posterior`, and its attributes
  are `ampere_data_hash`, `ampere_dataset_labels` and `ampere_model_average` (the
  model probabilities, as canonical JSON).

No schema bump: no group or attribute of an emitted run changes.

## 8. The plotting surface

Six functions, each taking the emitted run and nothing else. *(Amended W3.6: eight — `diagnostics.md` §11's family D landed with two more, and they take either the emitted run or the `calibration` group on its own, since a study computed and not yet attached is still a thing worth drawing.)*

| Function | Family | Notes |
|---|---|---|
| `plot_corner` | — | selects by merged parameter name; an array-valued block is one variable, and a corner plot of a 10⁵-element latent block must be paged, with a warning *(Amended W3.10; was "refused loudly rather than attempted")* |
| `plot_trace` | — | reads `sample_stats` too, so a prior-rejected draw shows as a gap (NaN), not as zero; pages above its own cap exactly as `plot_corner` does *(Amended W3.10)* |
| `plot_posterior_predictive` | B | consumes `posterior_predictive`; its precondition is `add_posterior_predictive`, and its refusal must say so rather than reporting a missing group; `coordinate=`/`component=` *(Amended W5.3)*; where the run also carries `predictions`, the model's noise-free band is drawn beside the replicates' *(Amended W8.19)* |
| `plot_residuals` | B | consumes `residuals`; warns when the run's likelihood provenance says a GP was fitted, because `diagnostics.md` §3.1 scopes family B to standard-likelihood fits; `coordinate=`/`component=` *(Amended W5.3)* |
| `plot_gp_localisation` | C | carries the degeneracy caveat by construction; `coordinate=`/`component=` *(Amended W5.3)* |
| `plot_anomaly_score` | A and C | one renderer, both provenances |
| `plot_sbc_ranks` | D | *(added W3.6)* consumes the `calibration` group, or a run carrying it |
| `plot_coverage` | D | *(added W3.6)* the same group read as a coverage curve, with TARP's joint curve beside it where there is one |
| `plot_predictive_check` | D | *(added W8.17)* `D_obs` against `D_rep` from the group's `predictive_*` variables, one panel per entry |

Three of these are contract rather than style.

**The GP-localisation caveat is mandatory and machine-readable.**
`diagnostics.md` §4.3 makes it "a plotting-function requirement for W1.8, not a
'please remember to mention this' note", and requires it to reach a user
extracting the score programmatically as well as one looking at the figure —
"a caption a user can silently crop out of a screenshot is not durable
protection against over-interpretation". So it is a module constant, it is in the
plotting function's own docstring, and it is reachable as a value:

```pycon
>>> gp_localisation_caveat().startswith("A large fitted GP amplitude localises")
True
>>> "does not say why" in gp_localisation_caveat()
True
>>> "it does not say why" in " ".join(plot_gp_localisation.__doc__.split())
True

```

**An anomaly score is never rendered without its provenance.**
`diagnostics.md` §5 resolves Tension 5 in favour of a shared visual grammar for
pre-fit RHMF flags and post-fit GP localisation, and polices the comparability
risk that creates with mandatory metadata rather than with visual distinctness —
"metadata travels with the data wherever it is consumed; visual distinctness only
protects the one plot function that respects it". `provenance` and
`interpretation_notes` are therefore required fields of the input, not optional
labels, and `show_provenance=False` may not suppress them when two scores of
different provenance are drawn together.

`diagnostics.md` §5 proposes the `AnomalyScore` container itself for
`ampere.core`, so that `ampere.diagnostics` (family A, which carries a JAX
dependency) and `ampere.results` can each produce one without either namespace
depending on the other. *(R4 granted and landed at the freeze, 2026-09-03:
`ampere.core.AnomalyScore` exists — `results_schema.md` §13 — and satisfies
the protocol.)* `plot_anomaly_score` stays typed against the *shape*
(`AnomalyScoreLike`, a runtime-checkable `Protocol`), so a caller may hand
it the real class or anything matching.

**A point kind with several axes gets a coordinate to plot against**
*(Amended W5.3, lifting §13 item 14)*. `plot_posterior_predictive`,
`plot_residuals` and `plot_gp_localisation` gain `coordinate=`: an axis name,
or a callable taking the kind's own axes (`Mapping[str, Axis]`) and
returning `(coordinates, label)` — the same shape §4's `PLOT_COORDINATE`
takes, so a caller's override and a kind's default are read the same way.
`ampere.results._plotting.coordinate_of` is the one place the rule lives:
the argument, if given; else the kind's own `PLOT_COORDINATE` default,
precomputed and stored on the group by `ampere.results.derived` at the point
it was built (the live container is what carries real axis units, and only
`derived` has it); else refused by name, listing the kind's own axes. A
single-axis kind resolves exactly as before this argument existed — the
`tests/results/test_plots.py` rows from before W5.3 are unchanged and
byte-identical. A complex-valued dataset takes `component=` too — `"real"`,
`"imag"`, `"abs"` or `"phase"` — which must match whatever
`add_posterior_predictive`/`add_residuals`/`gp_localisation` (§7) was called
with for that dataset, since that is where the named view is actually
derived, stored as `<label>_<component>`; `component=None` on a
complex-valued dataset keeps refusing, naming the four choices. *(Amended
W8.33)* A real dataset held beside complex ones in such a group is read by
`plot_posterior_predictive`, `plot_residuals`, `plot_gp_localisation`,
`residual_whiteness` and `gp_localisation_score` under the same `component=`,
which does not apply to it (§7). The plots draw such a group when the datasets
are named with `datasets=` (the readers take `dataset=`). A group over real
datasets alone, for instance `gp_localisation` of a joint fit in which only the
spectrum has a GP, is read without `component=`.
`plot_anomaly_score` needs neither argument itself — the `AnomalyScore`
family C hands it has already been reduced to one coordinate by
`gp_localisation_score` (§7), using the same rule.

**Above the cap, `plot_corner` and `plot_trace` page rather than refuse**
*(Amended W3.10, ruled by Peter 2026-09-08 on W2.8's confirmed caps)*.
`MAX_CORNER_VARIABLES`/`MAX_TRACE_VARIABLES` used to bound the whole figure,
refusing outright above them; they now bound one **page**, and a request
above the cap is split into a list of figures each within it, in merged-name
order, with an array-valued block kept whole on one page where it fits on
one at all — a block bigger than the cap on its own cannot fit any page
whole, so it alone is split across full pages of exactly the cap's width, in
element order, rather than mixed with an unrelated neighbour. Paging fires a
loud `ResultsWarning` naming the page count, the cap and the `var_names=`
route to a smaller figure instead of one that pages. `var_names=` and
`max_variables=` keep exactly their pre-W3.10 meanings — which columns and
how many per page — and `paginate=False` restores the pre-W3.10 refusal
unchanged, for a caller who needs one figure or a hard failure rather than a
list. Every page's `figure_metadata` records `"page"` as `"i of n"`.

The return type is precise about when it changes: a call whose columns fit
within the cap returns a single `Figure`, exactly as before W3.10, whether or
not `paginate` is set — pagination that never fires changes nothing about
the return. Only a call that actually pages returns a `list[Figure]`, in
page order. A caller that always wants a list regardless of page count is
not this contract's problem to solve; the item's is "keep the single-figure
return for every call that fits within the cap".

Every plotting function is a declared signature that raises `NotImplementedError`
naming Phase 2. That is deliberate: the surface is what two backend tracks and
three diagnostic families need agreed *before* they are written, and a
half-implemented plot would be a worse commitment than an honest refusal.
*(Amended W2.8: none of the six does any longer — W2.7 landed `plot_residuals`,
`plot_gp_localisation` and `plot_anomaly_score`, W2.8 `plot_corner`, `plot_trace`
and `plot_posterior_predictive`, and the surface above was not moved to make
either possible. What they raise now is `ResultsError`, on an input that is not
an emitted run.)*

## 9. Provenance: the recipe, stated once

Every run carries a flat set of `ampere_`-prefixed root attributes. Each value is
a netCDF-safe scalar — an `int`, a finite `float`, or a `str` holding canonical
JSON for anything structured.

**A boolean is not a netCDF type**, and it is worth saying so rather than
leaving it to be discovered: both engines refuse one (`netCDF4`: *illegal data
type for attribute*; `h5netcdf`: *boolean dtypes are not a supported NetCDF
feature*), and a bare `isinstance(value, int)` does not catch it because `bool`
*is* an `int` in Python. So `extra=` coerces booleans to `0`/`1` and numpy
scalars to their Python equivalents at the point of writing, not at the point of
serialising — an engine setting like `adapt=True` is exactly what `extra=` is
for, and it should not fail two steps later inside a backend.

```pycon
>>> attrs = provenance_attrs(joint, engine="emcee")
>>> attrs["ampere_seed"], attrs["ampere_seed_source"]
(20260902, 'explicit')
>>> json.loads(attrs["ampere_free_names"])
['model.index', 'model.norm', 'calibration']
>>> json.loads(attrs["ampere_sites"])["calibration"]
['blue.instrument.calibrate.scale', 'red.instrument.calibrate.scale']
>>> json.loads(attrs["ampere_dataset_labels"])
['blue', 'red']
>>> len(attrs["ampere_spec_hash"]), len(attrs["ampere_data_hash"])
(32, 32)

```

Three things about that list are decisions rather than defaults.

**The composed bindings, not `free_labels()`.** `inference.md` §4.6 says either
the composed bindings or `sites()` "is right for W1.8's provenance — they carry
the same information" since lossless nesting landed, and `sites()` is the
rendered form, so that is what is written. What is *not* written is
`free_labels()`: it is one string per flat-vector element, and a 10⁵-element
latent block's labels are exactly what `likelihoods.md` §16 tells this contract
not to materialise. `ampere_free_names` (one per parameter) and
`ampere_free_size` carry the same information in bounded space.

**The dataset ordering is provenance.** `ampere_dataset_labels` is written in the
collection's own order because that order defines which posterior element belongs
to which object (`hierarchical_population.md` §10.2).

**The joint spec hash and the per-component ones do not share a namespace.**
`spec_hashes` returns the joint entry under `"spec"` and the components under
`"components"`, because a component label is a user's choice and `spec` is an
ordinary word for a dataset. A flat mapping would let a dataset labelled `spec`
overwrite the joint entry silently, leaving `ampere_spec_hash` reporting one
component's declaration instead of the whole run's — which would quietly break
every property below and Phase 5's "may these two archived fits be reweighted
together?".

**The backend is derived, not declared** *(W2.12, decided by Fable 2026-09-07;
the decision-log row is in `DEVELOPMENT_PLAN.md` §2)*. `ampere_backend` used to
be whatever the engine driver was told to write down — `Engine(problem,
backend=...)` — which made it a claim rather than a record, and would have let
two lockstep backend tracks each invent their own spelling. The backend is now
`inference.md`'s **fourth capability flag**: models and transformations declare
`BACKEND` beside `DIFFERENTIABLE`/`BATCHABLE`/`DEVICE`, `declared_capabilities`
aggregates it by the device rule (all parts agree, or it raises), and
`provenance_attrs` reads it off `problem.capabilities`. `backend=` survives as
an optional **cross-check**: an explicit value that disagrees with the problem
raises rather than being recorded, because writing it down would be writing
down a falsehood and silently preferring either side would hide a real
configuration mistake. It is one name per backend everywhere — the same string
`lowering.md` §12.8's registry is keyed on, and the same string that ids that
backend's conformance fixture.

The same change put a `backend` key into `Capabilities.to_dict()`, so the
`ampere_capabilities` payload changed shape and **`PROVENANCE_SCHEMA_VERSION`
went to 4**, per the rule below. `capabilities` is not an input to
`problem_fingerprint` — but the schema constant is, so every
`ampere_problem_hash` moved at that bump exactly as at the previous ones.

**Three attributes joined at W2.13, and the constant is now 5** *(`inference.md`
§10a; the decision-log row "Realisation surface (W2.13)" in
`DEVELOPMENT_PLAN.md` §2, sub-decisions 10 and 11)*.

- **`ampere_realised`** — whether the draws were scored through the backend's
  **realisation**, its differentiable native form, rather than through the
  numpy contract path. Written on every run as `1`/`0` (netCDF has no boolean
  attribute type), including the gradient-free ones, because "this run's
  gradients were real" and "this run had no gradients" are the two answers a
  reader must be able to tell apart and silence distinguishes neither.
- **`ampere_registered_lowerings`** — the *user-registered* rows the run's
  lowering consulted, from `ampere.core.lowering.provenance_entries`. This is
  `lowering.md` §12.8's stamping, promoted from an `extra=` convention to a
  first-class key: W2.6 deferred that "until a real backend drives lowering end
  to end", and a realisation is exactly that. Empty for a run that used only
  ampere's own table, which is the signal — the question is "did this depend on
  something outside the conformance suite's guarantees?".
- **`ampere_solver_config`** — each dataset's `GPSolver.provenance_config()`
  (*amended W8.37:* `GPSolver.provenance_at(n_samples)`, the same mapping plus
  whatever depends on the dataset's size, which today is `EquispacedFourierGP`'s
  `assembly_used`), by dataset label, and by group label for a joint noise group's
  one solver (*W8.37*; it was not recorded before). **`assembly_used` describes the
  likelihood's evaluation only**: it is the path for the rows that evaluation sums over,
  which are the samples a dataset retains or, in a joint group, those each channel
  retains. A conditioning grid (`condition(at=)`) and a latent draw choose by their own
  sizes, and are not recorded. A joint group whose channels carry unequal uncertainties
  is scored from the solver's features by neither path, and has no `assembly_used`.
  **Recorded and never hashed.** A solver's `jitter` is a
  *declaration* (it changes the number a given θ scores) and belongs in the
  spec and the spec hash; its dtype, its device and a future deliberate float32
  opt-out are *configuration* — two backends legitimately differ on them, and
  folding them into the spec hash would break §14's cross-backend agreement,
  which is the cheapest detector of a lowering bug this contract has. This
  attribute is what makes `architecture.md` §5's "a reduced-precision run must
  be visible in provenance" satisfiable without that cost.

None of the three is an input to `problem_fingerprint`, but the schema constant
is, so `ampere_problem_hash` moved again at this bump as at every previous one.

**One attribute joined at W3.12, and the constant is now 6** (decision-log row
"Model identity hash promoted to provenance (W3.12)" in `DEVELOPMENT_PLAN.md`
§2). **`ampere_model_hash`** is `model_hash(problem)`'s digest — every model's
fingerprint with its `"parameters"` entry stripped out, every dataset's
fingerprint with its `"observed"` entry stripped out, plus the model bindings.
It closes a gap W3.5 found and named while building the trained-artefact
cache (§7 above): `ampere_spec_hash` alone is the *parameter* declaration, so
a likelihood family, noise model, solver or kernel swap that leaves every
parameter's name and prior unchanged moves no spec hash at all, and would
silently pass `append_training_set`'s (§11, W2.8) invalidation check. This
attribute is what `append_training_set` now compares alongside the spec hash,
refusing an append whose model hash disagrees — and refusing, by name, an
append onto a file written before this attribute existed at all, since such a
file has nothing to compare against. Not itself an input to
`problem_fingerprint`, but the schema constant is, so `ampere_problem_hash`
moved again at this bump as at every previous one.

**One attribute joined at W7.0, and the constant is now 10** (decision-log row
"The `Derived` parameter node (W7.0)" in `DEVELOPMENT_PLAN.md` §2).
**`ampere_derived`** is canonical JSON of the derived parameters' merged names,
in evaluation order — `"[]"` when there are none, so the attribute exists on
every run and every training set from schema 10 on and a reader never has to
ask whether its absence means "none" or "older file". It names the `posterior`
variables that are deterministic functions of the draws rather than sampled
dimensions (§4). A derived parameter's declaration enters the merged spec as
its `"derived"` entry, so it is hashed into `ampere_spec_hash` with everything
else; for a problem with no derived parameter nothing hashed changes except the
schema constant itself, which is in `problem_fingerprint`, so
`ampere_problem_hash` moved at this bump as at every previous one (and the
conformance suite pins that the rest of the fingerprint is byte-identical
across it). A training set's free-parameter columns are unchanged: a derived
parameter is no column, as a fixed one is none — the free vector is the
encoding.

**`SBIEngine`'s cache attributes, none of them schema-counted.** Written
through `extra=` exactly as `ampere_dynesty_logz` is (below), so a reader who
does not know `SBIEngine` sees nothing rather than an attribute meaning "not
applicable": all three are absent from a run given no `cache=` at all. A run
given `cache=` (§7 above) records **`ampere_sbi_cache_key`** — the digest
this run's own settings compute (`ArtefactKey.digest()`) — whether the run
trained or hit. **W5.23** adds the explicit route,
`SBIEngine(cache=..., serve_artefact=<digest>)`: the run restores the
artefact filed under *that* digest regardless of whether it matches, and
records two more — **`ampere_sbi_artefact_served`** (the digest actually
restored, i.e. `serve_artefact` echoed back) and
**`ampere_sbi_artefact_mismatch`** (canonical JSON of the
`ArtefactKey.ingredients()` fields that differ between this run's own
computed key and the served artefact's own recorded ingredients —
`ArtefactStore.diff_ingredients`'s field-wise comparison; an empty record
when they agree). None of the three is an input to `problem_fingerprint` —
each describes how a run was *served*, not what problem it was over — and
none moves the schema constant, being ordinary engine-specific `extra=`
attributes rather than part of the fixed set above.

**Failures travel.** `ampere_failure_counts` is the unbounded count per
`FailureReason`; `ampere_failures` is the bounded history, each entry
`Failure.to_dict()`. `inference.md` limitation 17.7 notes that the history is
per-process and that a multiprocessing driver must aggregate before emitting —
that aggregation is the driver's, and this contract's part is that there is
somewhere for the answer to go.

**Two attributes joined at W5.0, and the constant is now 7** *(Amended W5.0;
ruled by Peter 2026-09-10 on the inference-extensions memo §5, §7.1–7.2)*.

- **`ampere_approximation`** — written on **every** run, by the one shared
  call every driver (gradient-free and gradient-based alike) goes through
  (`ampere.inference.engine.Engine.finish`), so no driver can forget it:
  `"none"` for an exact sampler (emcee, zeus, dynesty, NUTS — nested
  sampling's *equal-weighted* draws count as exact here, per the rule above),
  or the approximating family for one that is not —
  `"mean_field"`/`"multivariate"`/`"laplace"`/`"normalising_flow"` for
  `VIEngine`'s four guide families (*Amended W5.14*: the last two), `"pathfinder"`
  for `BlackjaxEngine(method="pathfinder")` (*Amended W5.14*; its MCLMC method
  writes `"none"`, being a Markov chain whose discretisation bias is recorded
  under the engine's own names — `inference.md` §10), `"density_estimator"`
  for `SBIEngine`'s trained network, whichever of NPE, NLE, NRE or TMNRE
  produced it. Its **absence** is not a state: every run carries it. The
  evidence triple, by contrast, is absent on a run whose engine estimates no
  evidence (MCLMC, Pathfinder, VI, SBI), and that absence is the meaningful
  state the W5.14 battery asserts (*Amended W5.14*). This is the one key `plot_trace` and the new
  `ampere.results.summary` check before reporting an R-hat, an ESS or a
  trace shape that means nothing for a run that was never a Markov chain.
- **`ampere_log_evidence`**, **`ampere_log_evidence_err`** and
  **`ampere_evidence_method`** — conditional, written by whichever engine
  estimates a marginal likelihood (`DynestyEngine` today, from its
  `logz`/`logzerr`, `evidence_method = "nested_sampling"`). Engine-neutral by
  design, so a later evidence-producing engine needs no reader taught a new
  attribute name; the engine's own spelling stays too
  (`ampere_dynesty_logz`/`_logzerr`), unrenamed, for a reader who already
  knows to look for it.

  *(Amended W8.6.)* The vocabulary of `ampere_evidence_method` is closed and
  defined once, in `ampere.results.compare`: `EVIDENCE_METHODS` holds
  `"nested_sampling"`, `"bridge"`, `"savage_dickey"` and `"harmonic"` (the last
  reserved for the learnt harmonic mean, not implemented), and
  `PLANNED_EVIDENCE_METHODS` the words named for later producers,
  `"importance_sampling"` and `"enfr"`. A new producer adds its word there; the
  nested engines import theirs from it. The triple need no longer come from the
  engine: `attach_evidence(run, evidence)` writes an estimate made afterwards from
  the stored draws, refusing one for another problem or with a method outside the
  vocabulary, and refusing to replace an existing one unless told to. It then
  writes `ampere_evidence_source` too, naming itself (absent, the triple is the
  engine's own), and keeps the evidence it replaced in
  `ampere_evidence_previous_log_evidence`,
  `ampere_evidence_previous_log_evidence_err` and
  `ampere_evidence_previous_method`, the last one replaced only. A reader takes
  the three attributes together or not at all, and `evidence_table` warns about a
  method it does not know in an archived run rather than refusing it.

None of the four is an input to `problem_fingerprint` — each describes how a
run was produced, not what problem it was over — but the schema constant is,
so `ampere_problem_hash` moved again at this bump as at every previous one.
§4 above states the fifth piece of the same ruling,
`sample_stats.proposal_log_density`: not a root attribute, so not listed here,
but part of the same contract adaptation and riding the same schema bump.

**One attribute joined at W5.22, and the constant is now 8** (ruled by Peter
2026-09-16 on W5.13's proposals). **`ampere_free_priors`** is canonical JSON
of `{parameter name: PriorSpec.to_dict()}` for every free parameter in
`problem.parameters` (`free_priors(problem)`, `ampere.results.provenance`):
an ordinary declared prior is described neutrally by `describe_prior` and
recorded as `{"kind": "prior_spec", ...}`; a `HierarchicalPrior` member is
recorded as `{"kind": "hierarchical", ...}` instead, its own `to_dict()`,
since its distribution parameters are references to other parameters rather
than numbers a marginal prior can be built from directly — a reader tells
the two kinds apart by this key. This closes the gap §13 item 16 named at
W5.13: "a run's provenance records only each parameter's name and a hash of
its declaration, not the declaration itself... so `π₀(θ)` cannot be read
back off a run" — it now can, for any parameter whose prior is not itself
hierarchical, and `ampere.results.population.fit_population`'s
`interim_prior` becomes optional accordingly (see the amendment to item 16
below). Not an input to `problem_fingerprint` — the parameter *declaration*
is already hashed into `ampere_spec_hash`; this attribute exists so the
declaration can be read back, not so it can be compared — but the schema
constant is, so `ampere_problem_hash` moves again at this bump as at every
previous one.

**One attribute on every run, one on some, and the constant is now 9**
*(Amended W6.7, 2026-09-29; decision-log row "The optimisers module")*.
**`ampere_start_route`** says what the run started from — `"prior"` (every
engine's default prior-draw start), `"user"` (a caller's own array),
`"pathfinder"` (blackjax's Pathfinder start) or the route of the
`ampere.results.Optimum` it was seeded from — and is written on **every**
run, which is why this rides a bump rather than being conditional like
`ampere_foreign_parts`. **`ampere_start`** is written only on a run seeded
from an `Optimum`: canonical JSON of its `start_record()` — the route, the
optimum's identity hash (`hash_of` over its free labels, its unconstrained
vector and its route), `log_prob_constrained`, the evaluation count and
whether it converged — so a posterior's start is reproducible from its
archive, the optimum's own record (`Optimum.provenance`) holding the rest.
Neither is an input to `problem_fingerprint` — they describe how the run
began, not what problem it was over — but the schema constant is, so
`ampere_problem_hash` moves at this bump as at every previous one.

**One conditional attribute, and the constant does not move** *(Added W8.0,
2026-12-24; decision-log row "A host callable on the native path")*.
**`ampere_foreign_callables`** is written only when the problem holds a
`ForeignFunction` (`lowering.md` §8.1): canonical JSON, per model label and
attribute, of the callable's qualified name, source hash and `version=`, its
declared arguments, shape and dtype, and where its derivative comes from. The
same record joins that model's fingerprint, so an edited routine moves
`ampere_model_hash` and `ampere_problem_hash`. No run an earlier ampere could
make carries one, so nothing that exists changes, as with
`ampere_foreign_parts`.

*(Amended W8.20, 2026-12-27; decision-log row "A foreign function, wherever it is
held")* The record covers every `ForeignFunction` the problem holds and not only
the models': its first key is the top-level component (a model, a dataset or a
joint noise group) and its second the path within it, as
`{"sed": {"instrument.gain.helper.routine": {...}}}`. A dataset's enter
`dataset_fingerprint` under a `foreign` key and a joint group's enter
`problem_fingerprint` and `model_hash_fingerprint` under `joint_foreign`, each
present only where there is one, and `"fixed_arguments": true` appears in a
function's own record only where declared. `PROVENANCE_SCHEMA_VERSION` therefore
stays 12: the hashes of a problem with no foreign function, and of one whose
models hold theirs directly and nowhere else, are byte for byte what they were
(`tests/results/test_foreign_provenance.py` pins values computed before the
change, and W8.0's own recipe for the models). **Whatever W8.0 recorded is recorded
as W8.0 did**: an attribute of a model, and the items of a list, tuple or mapping
that is one, each named by `str` of its key, whatever the type of the key and
whoever wrote the mapping. The one exception had no hash to keep: a key whose text
held a memory address, or listed a set of text, was a new one in every process, and
is now named by its class or in a fixed order.

The hashes that move are those of a problem with a function that **W8.0 did not
record**, which is the correction, and no release has written any of them:

- one in a step, a likelihood, a joint noise group or a helper object;
- in a model, one in a `deque`, a set, a `UserList` or a list within a list; in a
  class attribute; in a method's closure; or one that a method names as a module
  global, where the model does not also hold that same function directly;
- in a model, the first of two whose names read the same, as in `{"1": f, 1: g}`, or
  `{"b": f}` as `held` beside an attribute called `held.b`: W8.0 kept the second only.
  Both are recorded now, and the second still has the plain name, so such a mapping
  written in the other order has another hash, as it had.

In those new holdings two keys that read the same are told apart by their type, and a
key with no lasting text (an object of the user's own class) is named by its class,
with a warning that the pairing of key and function is not recorded.
`lowering.md` §8.1 tabulates what is seen and what is not.

**A record with a function in it is not always portable between Python versions.**
The source hash is of whatever Python source the callable has, and that of a bare
`ctypes` handle is a class inside Python's own `ctypes` module, which 3.12 and 3.13
write differently: such a problem has one hash on 3.12 and another on 3.13 and
3.14, and an artefact cached under the one is not found under the other. This is so
since W8.0. A Python function round the handle, with a `version=`, does not have it.

*(Amended W8.22, 2026-12-29; decision-log row "A foreign function's calls over a
pool")* A function that had an `executor=` when the record was taken, which an engine does
as its run ends, has two more keys in this attribute **and in no fingerprint**:
`"executor"`, the executor's class as `module.qualname`, and `"executor_workers"`, the
`max_workers=` of one of ampere's own where it was given. The
fingerprints hash `ForeignFunction.describe()`, and these come from
`describe_executor()`, merged in where the attribute is written; so no hash depends on
the pool. As with `fixed_arguments`, they are absent where there is nothing to say: a function
called one row after another, a pickled copy included, is recorded as it was before,
and a reader takes absence to mean no executor or a run from before W8.22. The constant
stays 12. It says which pool the function had, not that a call reached it: a
single row is called directly.

**Another conditional attribute, and again no schema bump** *(Added W8.27,
2026-12-27; decision-log row "A joint noise group in provenance")*.
**`ampere_joint_noise`** is written only when the collection declares a joint
noise group: canonical JSON, by group label, of `members` (dataset labels in
channel order), `noise` (the class), `parameters`, `buffers`, and where the noise
model has them `kernel`, `coupling` (the class), `solver` (`name`, `class`,
`exact` and, for a dataclass solver, `config`, as in `ampere_likelihoods`) and
`solver_config` (the solver's `provenance_config()`). A user's own joint model
(`JOINT = True`) may keep something else under `kernel` or `solver`: it is
recorded by class with `"described": false`. A solver setting with no JSON form
is refused, as on a dataset's solver. It is beside `ampere_likelihoods` and
`ampere_solver_config` and not inside them, because a reader may take their keys
for dataset labels; being conditional, it moves no other run's attributes.

**It is recorded and not hashed, and that is a known fault to be repaired.** Inside a group,
these are in no hash today: the kernel family (a `Sum` against a `Product` of
the same kernels included), the coupling class, the solver and its settings,
which datasets the group spans, and their channel order.
`ampere_problem_hash`, `ampere_model_hash`, `ampere_spec_hash` and the artefact
key agree between two problems that differ only in these, although they can
score the same θ differently. Only the group's parameters reach the hashes,
through the merged spec (and, since W8.20, its foreign functions, through
`joint_foreign`). Ruled 2026-12-29 (Peter): the group's contents are to be
hashed, in a follow-up item landing before `1.0.0b3`; the problem hash, model
hash and artefact key of problems with a joint group will move then, and no
others. Until it lands, do not rely on a hash to tell two such problems apart;
in particular give each variant of a group its own artefact cache.

**What compares the record instead.** Everything that takes a run and a problem
(the `add_*` groups, `gp_localisation`, `predictive_check`, `bridge_evidence`,
`savage_dickey`) refuses a problem whose group differs from the recorded one,
`solver_config` apart, naming the group and what differs, and
`append_training_set` does the same for a training set. A run or training set
written before the record cannot be checked: the append warns, as do
`evidence_table`, `bridge_evidence` and `savage_dickey` for such a run, whose
solver they cannot mark. The trained-artefact cache goes by hashes alone and
compares nothing.

**The start's kind, and the constant is now 11** *(Amended W7.12,
2026-10-07; decision-log row "The ensembles' default start")*. Since W7.12
`EmceeEngine` and `ZeusEngine` start from the optimiser's mode by default
(`inference.md` §10b), so a default-started run writes `ampere_start_route
= "scipy"` and the optimum's `ampere_start`: both keep their schema-9
meaning exactly. **`ampere_start_kind`** is written by `Engine.finish` on
**every** engine's run: `"optimum"` (the engine ran the optimiser itself),
`"mixed"` (*Amended W7.17*: the ball at the optimum on the unsaturated
coordinates, each walker's own prior draw on the coordinates
`saturated_bounds` found on a bound), `"prior"` (prior draws — `initial="prior"`, a fallback, or an engine whose
start is the prior, Pathfinder's included) or `"supplied"` (a caller's
array or `Optimum`). **`ampere_start_fallback`** is conditional and has two meanings: the
reason in one sentence, on a run whose default start fell back to the
prior (no start the optimiser could score); and, on a `"mixed"` start
*(Amended W7.17)*, the labels that started from prior draws,
comma-separated in layout order and nothing else. A fourth value of an
existing key adds no key, so the constant stays 11. Neither enters `problem_fingerprint`. A key on every engine run
rides a bump, so the constant is 11 (W7.0 took 10). `ampere.results.
check_convergence(tree, *, rhat=1.1, ess=100)` (the R-hat default was 1.05
until W7.17: the ensemble convention) reads `ampere_start_kind`
and `ampere_start_fallback` for its remedy; it and the `ResultsWarning`
`emit` and `summary` issue on a failing chain-based run are guarded by
`ampere_approximation` exactly as `summary`'s approximation warning is,
and a nested sampler's resample is not judged either.

**The population declarations, and the constant is now 12** *(Amended W7.1,
2026-10-09; decision-log row "Per-dataset nuisance populations")*.
**`ampere_populations`** is canonical JSON of the problem's `Population`
declarations in merge order, one entry each — `{"name", "label", "layout",
"over", "members", "hyperpriors"}`, the `over` entries exactly as declared
(qualified paths included) and the members and hyperpriors by bare name only,
since their priors are already in the merged spec under the population's own
component. It is `"[]"` when there are none, so the attribute exists on every
run from schema 12 on, written by `provenance_attrs` beside `ampere_derived`.
The record is new because the declaration was recorded nowhere (W6.11's
finding): the merged spec moved with a population, but the population's own
component is in neither a dataset's nor a model's per-component hash, and
since W7.1 a population may be declared over a dataset's own path
(`"d0.likelihood"`), after which that dataset's own spec no longer declares
the leaf the population replaced. Recorded, not hashed: `problem_fingerprint`
already hashes the merged spec and `sites`, both of which move when `over`
does (the conformance suite pins that reordering `over` moves
`ampere_problem_hash`), and the schema constant itself is in it, so
`ampere_problem_hash` moved at this bump as at every previous one.

### The hashing recipe

Four steps, and each is a decision.

1. **Normalise to a JSON tree.** numpy scalars become Python scalars; arrays
   become a `{dtype, shape, digest}` fingerprint; units become `to_string()`;
   enums become their values; and a non-finite float becomes one of three
   sentinel strings (`"__inf__"`, `"__-inf__"`, `"__nan__"`). Anything with no
   defined normal form is **refused**, because a record that silently dropped a
   field it did not recognise would compare equal to a run that differed in
   exactly that field.
2. **Serialise canonically**: `sort_keys=True`, no whitespace, UTF-8,
   `allow_nan=False`. Mapping order is therefore irrelevant and **list order is
   significant**:

   ```pycon
   >>> canonical_json({"a": 1, "b": 2}) == canonical_json({"b": 2, "a": 1})
   True
   >>> canonical_json([1, 2]) == canonical_json([2, 1])
   False

   ```

3. **Digest with BLAKE2b**, 16-byte output (32 hex characters), personalisation
   `b"ampere-prov"`. `hashlib`, never `hash()` — Python's built-in hash is salted
   per process, so a label-derived digest would differ between two runs of the
   same script, which is precisely the trap `ampere.core.rng` documents for
   seeds.
4. **Array bytes are normalised to little-endian, C-contiguous** before hashing,
   and the dtype is recorded by `dtype.name`, so a digest does not depend on the
   machine's byte order. Object arrays cannot be hashed by their bytes at all —
   those bytes are pointers — so they go through the normal form of `tolist()`.

### Why list order is load-bearing, and not fastidiousness

`lowering.md` §9.2: numpyro's `seed` handler splits its key once per stochastic
site, **in trace order**, rather than folding the site name in. The draws a
lowered model produces therefore depend on the order ampere emits its parameters
in, which means the seed alone does not identify a run — "adding a parameter to a
model changes the draws of every parameter emitted after it, and ... a run's
provenance must record the parameter-set spec (not just the seed) for a result to
be reproducible."

`ParameterSet.to_spec()` is an *ordered* list, so hashing the **merged** set
captures exactly that order. This is why `ampere_spec_hash` is the hash of
`problem.parameters.to_spec()` and not of a sorted union of the components'
specs; `ampere_component_spec_hashes` carries the per-component digests as well,
purely so that when two runs disagree, the record says where.

A changed declaration is a changed run, at the same seed:

```pycon
>>> class Steeper(Powerlaw):
...     def __init__(self, **grids):
...         self._channels = tuple(grids)
...         for name, grid in grids.items():
...             self.register_buffer(name, np.asarray(grid, dtype=float), unit=u.micron)
...         self.register_parameter(Parameter("index", st.norm(-2.0, 0.5)))
...         self.register_parameter(Parameter("norm", st.loguniform(0.1, 10.0)))
>>> steeper = FittingProblem(
...     Steeper(blue=blue_grid, red=red_grid),
...     [Dataset(blue_data, Instrument([Calibrate()], channel="blue"), label="blue")],
...     seed=20260902,
... )
>>> provenance_attrs(steeper)["ampere_spec_hash"] == attrs["ampere_spec_hash"]
False

```

and so is a changed dataset, with the spec hash untouched — which is what makes
the two hashes worth keeping separately:

```pycon
>>> moved = Spectrum(
...     blue_grid * u.micron, [1.0, 0.5, 0.26] * u.Jy, uncertainty=[0.05] * 3 * u.Jy
... )
>>> shifted = FittingProblem(
...     Powerlaw(blue=blue_grid, red=red_grid),
...     DatasetCollection({
...         "blue": Dataset(moved, Instrument([Calibrate()], channel="blue")),
...         "red": Dataset(red_data, Instrument([Calibrate()], channel="red")),
...     }),
...     ties=[Tie(
...         "calibration",
...         ("blue.instrument.calibrate.scale", "red.instrument.calibrate.scale"),
...     )],
...     seed=20260902,
... )
>>> shifted_attrs = provenance_attrs(shifted)
>>> shifted_attrs["ampere_data_hash"] == attrs["ampere_data_hash"]
False
>>> shifted_attrs["ampere_spec_hash"] == attrs["ampere_spec_hash"]
True

```

Free-form `meta` on a container is deliberately excluded from the data hash: a
changed comment is not a different dataset.

### `ampere_problem_hash` — the cache key

`DEVELOPMENT_PLAN.md` §7's trap list: "cache keys must hash the model/prior/data
spec so stale artefacts are invalidated automatically — the recent SBI caching
bugs on master are the evidence this bites." `problem_fingerprint` is what that
key is taken over, and the whole difficulty is that **the parameter spec is not
enough**. Three things change a run's numbers without changing a single
parameter declaration, and all three are covered here deliberately.

**The likelihood's structure.** Family, noise model, kernel, censoring, and the
solver **together with its configuration** — not merely its name. Two
likelihoods differing only in Matérn-3/2 versus squared-exponential, or
`DenseGP` versus `QuasisepGP`, have identical `ParameterSet` specs; and two
`DenseGP`s differing only in `jitter` produce different log-likelihoods at the
same θ, because the jitter is added to the diagonal before the factorisation.
Recording the strategy's name alone would have missed the second. This is what
`likelihoods.md` §17 question 8 asks about, and §15's R7 recommends moving it
onto `Likelihood` itself.

**Buffers.** A buffer is by definition the thing nobody puts a prior on
(`architecture.md` §6), so it appears nowhere in `to_spec()` — and it is the
wavelength grid, the opacity table, the filter curve, the response matrix. A
model rebuilt on a different grid is a different forward model with the same
declaration, and an emulator trained against one response matrix must not be
served for a fit against another. Buffers are hashed by content, for the model
and for every step of every instrument chain.

**Model identity.** Two models of different classes can declare the same
parameters and compute entirely different things, so the class and its module
are part of the fingerprint too.

What the fingerprint reaches is therefore **parameters, buffers, declared class
identity, ampere's own configuration objects, and whatever the model declares
through `describe()`**. Hashing an arbitrary `__dict__` is not a safe general
answer (it would sweep in caches, file handles and unhashable state), so the
last of those is opt-in rather than automatic.

**Amended and landed W2.1** (ruled 2026-09-03 at the freeze's escalations;
decision-log entry in `DEVELOPMENT_PLAN.md` §2). `model_fingerprint` gained a
`describe` key carrying `Parameterised.describe()`'s return value — `None`
unless the model overrides it. A `Redden(law="ccm89")` whose behaviour is set by
a string that is neither a parameter nor a buffer therefore no longer shares a
cache key with `Redden(law="f99")`, which was limitation 13 of §13. The payload
must be normalisable by the recipe above; anything else is refused when the hash
is taken, rather than silently omitted. Because adding a key changes every
`ampere_problem_hash`, this rode a `PROVENANCE_SCHEMA_VERSION` bump to 3.
*(And then to 4 at W2.12, when `Capabilities.to_dict()` gained its `backend`
key — see §9. Adding a key to the recorded `capabilities` payload does not
change the fingerprint's inputs, but the schema constant is one of them, so the
hash values moved anyway.)*

Two smaller consequences, recorded rather than left implicit: `describe` is now
a class attribute of `Parameterised`, so it joins `parameters`, `buffers` and
`context` as a name a parameter or buffer may not shadow; and a `describe()`
payload must be **backend-neutral and deterministic**, because §14's neutral
identity and W1.10's cross-backend equivalence row both compare it across
implementations. A device string or a dtype does not belong in one.

**The derived neutral identity.** `neutral_model_identity(model)` is this
fingerprint minus its `class` and `module` keys, and `model_identity_hash` is
its digest, recorded as `ampere_model_identity_hashes`. §14 states what it
licenses — and, more importantly, what it does not.

**Not to be confused with `model_hash(problem)`** (W3.12, below): that
function is a *whole-problem* fingerprint, keeping `class` and `module` and
instead dropping each model's `"parameters"` entry and each dataset's
`"observed"` entry — the halves `ampere_spec_hash` and `ampere_data_hash`
already cover — plus the model bindings. The two answer different
questions: `model_identity_hash` asks "could a cross-backend emulator be
*offered* for this declaration?" (§14); `model_hash` asks "is this exactly
the same model and data wiring, whatever the parameter values or the
observations turn out to be?", which is what a trained artefact or a growing
training set needs.

```pycon
>>> description = describe_likelihood(joint.datasets["blue"].likelihood)
>>> description["family"], description["noise"], description["marginalisation"]
('gaussian', 'IndependentNoise', 'analytic')
>>> len(hash_of(problem_fingerprint(joint)))
32

```

Moving a buffer leaves the spec hash alone and moves the problem hash, which is
exactly the division of labour the two hashes are for — the spec hash answers
"was this the same declaration?", the problem hash answers "may I reuse what I
computed last time?":

```pycon
>>> def on_grid(grid):
...     observed = Spectrum(
...         grid * u.micron, [1.0, 0.5, 0.25] * u.Jy, uncertainty=[0.05] * 3 * u.Jy
...     )
...     return FittingProblem(
...         Powerlaw(blue=grid),
...         [Dataset(observed, Instrument([Calibrate()], channel="blue"), label="blue")],
...         seed=20260902,
...     )
>>> coarse, fine = on_grid(blue_grid), on_grid(np.array([1.0, 2.0, 4.000001]))
>>> provenance_attrs(coarse)["ampere_spec_hash"] == provenance_attrs(fine)["ampere_spec_hash"]
True
>>> hash_of(problem_fingerprint(coarse)) == hash_of(problem_fingerprint(fine))
False

```

## 10. netCDF, and the dependency decision

Serialisation is netCDF, per `DEVELOPMENT_PLAN.md` §4.6, and the round trip is
the acceptance criterion of this item:

```pycon
>>> with tempfile.TemporaryDirectory() as folder:
...     written = to_netcdf(run, pathlib.Path(folder) / "run.nc")
...     back = from_netcdf(written)
...     restored = (
...         sorted(back.children),
...         int(back.attrs["ampere_seed"]),
...         back.attrs["ampere_spec_hash"] == run.attrs["ampere_spec_hash"],
...         bool(np.allclose(
...             back["log_likelihood"]["blue"].values,
...             run["log_likelihood"]["blue"].values,
...             equal_nan=True,
...         )),
...     )
>>> restored
(['constant_data', 'log_likelihood', 'observed_data', 'posterior', 'sample_stats'], 20260902, True, True)

```

**arviz stays an optional dependency, imported lazily.** `architecture.md` §4
rule 2 names `ampere.results` explicitly among the namespaces that "must import
optional dependencies lazily, inside the function/method/`__init__` that needs
them", and rule 3 requires the failure to be `OptionalDependencyError`, raised on
use and never on package import. That is implemented literally, and the existing
minimal-install CI job (`pip install -e .`, then the import sweep) enforces it
without anybody having to remember: every module under `ampere/` is walked and
must import cleanly with no extras.

`architecture.md` §3's extras table anticipates arviz being "folded into the base
install when `ampere.results` lands". This item lands the namespace but not the
capability — nothing yet *emits* a run, because no engine driver exists until
Phase 2 — so promoting arviz now would enlarge the base install (arviz pulls
xarray and pandas) in exchange for nothing a user can currently do. §15's R1 asks
Peter to time the promotion with Phase 2's engine drivers instead, and to decide
it together with the second half of the problem, which the extras table does not
currently mention:

> **arviz does not require a netCDF engine.** `pip install "ampere[arviz]"`
> installs something that can build a run and cannot write one; the failure
> surfaces as a bare xarray `ValueError` listing engine names. Whichever way R1
> goes, the `arviz` extra should name an engine — `h5netcdf` plus `h5py`, or
> `netCDF4`. In the meantime `ampere.results` catches that `ValueError` and
> re-raises it as `OptionalDependencyError` naming the remedy, and the pixi
> `dev` environment installs both engines so this document's round trip runs.

*(**Amended W2.15**, 2026-09-08 — R1 was answered and executed at W2.2, so the
two paragraphs above are the historical case rather than the current state.
Peter ruled on 2026-09-03 that arviz joins the base install *with* Phase 2's
engine drivers and *together with* a netCDF engine, and W2.2 is that moment:
`arviz` and `h5netcdf` are in `[project.dependencies]`, h5netcdf rather than
netCDF4 because it is the lighter of the two and the one this namespace
already names in its missing-engine remedy. The `arviz` extra was **deleted**
rather than kept as an empty alias, so `pip install "ampere[arviz]"` now fails
loudly instead of teaching the wrong mental model. Everything else here
stands: the lazy import, `OptionalDependencyError` on use, the minimal-install
CI job, and the `dev` environment carrying both engines — the second one
through the pixi `netcdf` feature, which is what is left of W1.8's `arviz`
feature.)*

## 11. Serialising containers, results and training sets

`results_schema.md` §15.7 and §17.6 leave container serialisation unclaimed and
route the decision here, with design horizon (c)'s "serialisable training sets"
for emulators as the requirement to design against, "nailed down before Phase 2
rather than after". The answer is in two layers.

**Layer 1 — a plain-data form per container**, versioned, built only from lists,
strings, numbers, booleans and `None`, and round-tripping by value through the
**base** contract's validation — axis names and physical types, coordinate
ordering, shapes, complex support, non-negative uncertainties, a strictly
boolean mask — so a record tampered with in any of those ways fails at the
boundary rather than inside a likelihood. An invariant a *subclass* declares in
its own `__init__` is not re-checked, which today means exactly one thing and is
limitation 12 of §13:

```pycon
>>> encoded = container_to_dict(blue_data)
>>> encoded["kind"], encoded["unit"], encoded["coordinates"]["spectral_axis"]["unit"]
('Spectrum', 'Jy', 'micron')
>>> container_from_dict(encoded) == blue_data
True
>>> simulation = joint.simulate({"model.index": -1.0, "model.norm": 1.0, "calibration": 1.0})
>>> pair = training_pair_to_dict(simulation.parameters, simulation.results["model"])
>>> sorted(pair), sorted(pair["result"]["channels"])
(['failed', 'result', 'theta', 'version'], ['blue', 'red'])

```

The pair is exactly what `inference.md` §13 already produces —
`Simulation.results` "carries the raw `ModelResult` per model — the
`(θ, ModelResult)` pair design horizon (c) wants for emulator training sets" —
and `failed` travels with it so a rejected draw is recorded rather than lost,
which is the only way `simulate`'s "reject-and-record rather than train on
garbage" survives to the file.

A kind ampere does not know is refused by name, and an out-of-tree kind registers
itself once with `register_kind`, the same way it already registers with
`ampere.core`'s other extension points.

**Layer 2 — the on-disk training-set format: netCDF, the same as everything
else.** Specified here, and **implemented at W2.8** in `ampere.results.training`
(`write_training_set` / `append_training_set` / `read_training_set`); the two
rows marked below are that item's additions, which
`serialisation_review.md` §4 asked the writer for and which this table, written
before the review, does not otherwise have a home for:

| Group | Contents | Dims |
|---|---|---|
| root attrs | `ampere_spec_hash`, `ampere_problem_hash`, `ampere_data_hash`, `ampere_model_hash` *(added W3.12)*, versions, seed — the same recipe as §9 | — |
| `theta` | one variable per merged parameter name | `(sample,)`, plus the parameter's own dimensions |
| `<model>.<channel>` | one group per model channel: `values`, and `uncertainty`/`mask` where present | `(sample,)` + the channel's coordinate dimensions |
| `coordinates` | each channel's coordinate arrays, with units as attributes | the channel's dimensions |
| `sample_stats` | `failed`, and the whole `Failure` record — `failure_reason`, `failure_message`, `failure_where`, `failure_exception_type`, `failure_values` *(the last four amended W2.8)* | `(sample,)` |
| `observations` *(added W2.8)* | one subgroup per dataset label, holding the noisy draws `simulate(observe=True)` produced: `values`, and `uncertainty`/`mask` where present. Absent from a set whose budget drew none | `(sample,)` + the dataset's coordinate dimensions |
| `context` *(added W5.10)* | one variable, `record`: the observation context that draw was made under, as canonical JSON (empty for a draw made at the observation's own uncertainties). Absent from a set whose budget was drawn without a context prior | `(sample,)` |

Three properties, each of which is why the format is netCDF and not JSON or a
pickle. NaN is native, so a masked or crashed sample needs no sentinel. The
coordinate arrays are stored once for the whole set rather than per pair, which
is what makes a coordinate-conditioned (neural-operator style) emulator's
training set the same size as a fixed-grid one. And the spec hash — and, since
W3.12, the model hash — sit in the attributes, so `DEVELOPMENT_PLAN.md` §7's
"spec-hash invalidation of trained artefacts" is a comparison of strings rather
than a convention somebody has to remember.

*Amended W6.14*: an `extra_coords` entry keeps its own dtype. Each slot's
group gains the attribute `ampere_extra_coord_dtypes`, a JSON mapping from
coordinate name to dtype (`"float64"`, ..., or `"str"` for a label coordinate
such as `PhotometricPoints`' `filters`, stored as variable-length unicode and
filled with the empty string for a failed sample); `ampere_extra_coords` stays
the list of names. A file without the new attribute reads every coordinate as
`float64`, which is what every earlier file holds, so no earlier file stops
reading and `TRAINING_SET_SCHEMA_VERSION` does not change; the one regression
is an old reader meeting a new file with a string coordinate, which fails with
the error it already gave. This is an amendment rather than a §4 contract
change.

*Amended W3.12*: `append_training_set` now checks `ampere_model_hash` as well
as `ampere_spec_hash` before growing a file, because the spec hash alone is
only the parameter declaration — a likelihood family, noise model, solver or
kernel swap that leaves every parameter's name and prior unchanged used to
pass the old check unnoticed (§9's model-hash paragraph states the gap and
the fix in full). A file written before schema 6 carries no
`ampere_model_hash` at all and is refused by name — "this training set
predates the model hash" — rather than treated as an agreement it cannot
actually make.

*Amended W5.10*: a budget drawn under an observation-context prior
(`simulate_many(context=...)`, `inference.md` §13) carries the prior in the
root attribute `ampere_simulation_context` — canonical JSON of the prior's own
`describe()`, or `"none"` — and **one record per draw** in the optional
`context` group above, read back as `TrainingSet.contexts`. The σ arrays the
prior drew are deliberately *not* stored there: a drawn observation carries its
own uncertainties, so the `observations` group already holds them, and a second
copy would double a budget's size to say the same thing. What the group adds is
the one thing the arrays cannot say — which draw of the prior produced them.

Neither `TRAINING_SET_SCHEMA_VERSION` nor `PROVENANCE_SCHEMA_VERSION` moved for
it, and both non-moves are the same argument. The group is **optional**, in the
sense `observations` has been optional since W2.8: a reader of an older file
finds it absent exactly as it finds `observations` absent from a budget drawn
with `observe=False`, so no file's meaning changed. And
`ampere_simulation_context` is not a new schema-counted attribute but the
existing batch-provenance key, whose value moved from the constant `"none"` to
a description of the prior when there is one; the SBI run's own
`ampere_sbi_context` and `ampere_sbi_context_hash` are engine-specific extras
(§9's `extra=`), which is the same footing W5.23's artefact attributes sit on.

`append_training_set` refuses, by name and **in both directions**, a batch
whose context disagrees with the file's: a training set is one budget, and half
of it drawn under a context prior and half at the observation's own
uncertainties would leave a file over which a network is amortised to neither
distribution — §7's stale-artefact trap arriving by the context's door.

*Amended W3.1*: the two writers also take a
`ampere.core.simulate.SimulationBatch`, and the **iterator of chunks**
`FittingProblem.simulate_many(..., as_chunks=True)` yields. Nothing about the
format changes — a set written from chunks is sample-for-sample the set written
whole — but the peak memory does: the first chunk is written and the rest
appended, so a budget larger than memory reaches the file without ever being
held. That moves the cost onto limitation 13.9's `O(existing + new)` append,
which is quadratic in the *number* of chunks, so few large chunks beat many
small ones; the measurements are in W3.1's report.

The one thing this format deliberately does **not** do is store the model. An
emulator is trained on `(θ, ModelResult)` pairs and validated against the spec
hash; reconstructing the simulator that produced them is out of scope for a
training set and is what the composed problem is for.

## 12. Decisions and their reasoning

| Decision | Reasoning |
|---|---|
| The scalar joint log-likelihood in `sample_stats`, the per-dataset decomposition in `log_likelihood` | Both readings of §4.6 are legitimate and they differ; the per-dataset one is the only decomposition that is well defined for a GP likelihood (§5) |
| The `log_likelihood` group declares its own decomposition in an attribute | `arviz.loo` over it computes leave-one-dataset-out; a consumer must not have to infer that from the shape |
| Per-observation terms are named but not computed | They need a method on `Likelihood`, which is a merged contract; and two decompositions must not share a group name (§6) |
| `log_likelihood` is NaN, never `-inf`, for a prior-rejected draw | `inference.md` §18(c): "not evaluated" ≠ "impossible", and the coercion is irreversible |
| Posterior-predictive replicates and residuals are on demand | `N_draws × N_obs` per dataset per run, for something family B needs only when asked (§7) |
| An array-valued parameter is one variable with a named dimension | `likelihoods.md` §16(a): 10⁵ scalar names is the wrong representation |
| A plate's coordinate is read off `Binding.index`, not the dataset ordering | It is a fact the composition already recorded; reading it stays correct when the wiring is not in collection order (`hierarchical_population.md` §10.2) |
| The spec hash is over the **merged** set, in its own order | numpyro's seeding is trace-order dependent (`lowering.md` §9.2), so order is part of a run's identity |
| The problem hash covers the likelihood's structure, every buffer's contents, and the model class | Each changes a run's numbers without changing one parameter declaration; a parameters-only key never invalidates a stale artefact (§9) |
| `hashlib.blake2b`, never `hash()` | Salted per process; the same argument `ampere.core.rng` makes for seeds |
| Non-finite floats become sentinel strings, so `allow_nan=False` stays on | JSON has no `NaN`; the alternative is a non-portable token in a netCDF attribute |
| An unrecognised object is refused rather than dropped from a record | A record missing a field it did not understand compares equal to a run that lacked it |
| arviz is lazily imported and stays an extra for now | `architecture.md` §4 rule 2 names this namespace; and this item lands the namespace, not the capability (§10). *(Superseded W2.2, noted **W2.15**: arviz and h5netcdf are base dependencies and the extra is gone; the lazy import stands, for cost rather than optionality — §10.)* |
| Every plot is a declared signature raising `NotImplementedError` | The surface is what two backend tracks and three diagnostic families need agreed first; a half-drawn plot is a worse commitment than a refusal. *(Amended W2.8: all six are drawn now, against the surface fixed here and unchanged by the drawing — see §8)* |
| The GP-localisation caveat is a constant, a docstring and a function | `diagnostics.md` §4.3 requires it to reach a programmatic consumer, not only a viewer |
| Container serialisation is functions in `ampere.results`, not methods on the containers | A hot-loop object should not carry the one method no evaluation calls; and `results_schema.py` is a merged contract (§15 R5) |
| Training sets are netCDF | NaN is native, coordinates are stored once, and the spec hash sits in the attributes where invalidation can see it |
| `ResultsError` lives in `ampere/core/exceptions.py`, re-exported here | §15 R5 asked for the move and it was made the same day the ruling landed (2026-09-03): one class, two import paths, no call-site changes — pinned by a test at the freeze |
| A point estimate is an `Optimum` with an `optimum` group, never a one-draw `posterior` *(Added W6.7)* | A mode stored as a posterior would be diagnosed, plotted and reweighted as a sample; its own group keeps it out of every posterior reader while the one results format and the netCDF route still carry it, and `ampere_start` (schema 9) ties a seeded run back to it |
| An `Optimum` records the coordinates its minimiser moved in *(Added W7.6)* | The scipy route now moves bounded coordinates in their constrained value (a sigmoid-saturated line search in `u` ended W6.7's NGC6302 fit at a box corner); the same point can be reached either way, so the choice is provenance, not identity — a field beside the vector, absent-means-`"unconstrained"` so every beta-stored optimum reads unchanged, and no schema bump because nothing a run records moves |
| A mixed start is a fourth `ampere_start_kind`, and the verdict's R-hat default is 1.1 *(Amended W7.17)* | A new value of an existing key adds no key, so no bump (the rule of the schema-11 history comment); `ampere_start_fallback` names the prior-started labels. 1.05 flagged a well-run ensemble (Appendix A reaches 1.053), so the default is the ensemble convention; the remedy names the labels |
| The population declarations are recorded as `ampere_populations`, names only *(Added W7.1)* | The merged spec already carries the priors; what was recorded nowhere was the declaration itself — which components, in which order, by which path — and after a population over a dataset's path the dataset's own spec no longer tells the truth about the leaf it replaced. On every run (`"[]"` when none), so it rides a bump (12) |
| A run says which start it had, and a failing chain is told so *(Added W7.12)* | `ampere_start_route`/`ampere_start` already meant something (schema 9), so the ensembles' new default start rides a new key, `ampere_start_kind`, rather than redefining them; the verdict reuses `summary`'s `ampere_approximation` guard so a VI or SBI run is never warned about R-hat |

## 13. Deliberate limitations of v1.8

Each is a decision, not an oversight. Each has an extension point.

1. **No per-observation log-likelihood.** §6 names the decomposition and the
   group; what is missing is a method on `Likelihood`. Extension point: R2.
   *(Closed: R2 was granted at the freeze and `Likelihood.pointwise_log_prob`
   landed with it; **W2.8** added `ampere.results.add_pointwise_log_likelihood`,
   which writes the group on an explicit call and never by default. What stays
   deliberately unreached is a solver that does not implement
   `conditional_loo` — `ampere.core.QuasisepGP`, the numpy one — where the
   emission refuses by name rather than falling back to a dense solve. The
   torch and jax quasiseparable solvers supply the terms (W2.4 slice 2, W2.5
   slice 3), so the group is emittable under them.)*
2. **No engine drivers.** Nothing in ampere currently produces the draws `emit`
   consumes; `DrawRecorder` is the shape a driver will use, exercised here by the
   test suite rather than by a sampler. Phase 2's drivers are the consumers.
   *(Closed, noted **W2.15**: W2.2 landed `EmceeEngine`, `DynestyEngine` and `ZeusEngine`, and
   `NUTSEngine`/`VIEngine` followed at W2.4/W2.5/W2.13. `ampere.inference.engine`
   emits through this contract unchanged — there is no way to sample through a
   driver and not get a stored run.)*
3. **The plotting functions are signatures.** They raise; Phase 2 draws.
   *(Closed: W2.7 drew three and W2.8 the other three.)*
4. **`warmup_*` groups are not emitted.** ArviZ has a convention for them and
   ampere has no sampler to produce them yet. The group names are ArviZ's and
   cost nothing to adopt when a driver has warmup to store.
   *(**Amended W2.15**: the limitation stands, but its reason has expired.
   Samplers that produce discardable adaptation draws exist — `NUTSEngine`'s
   `warmup=`, the ensemble drivers' `burn_in=` — and none of them stores them.
   Not emitting the groups is now a driver's choice rather than the absence of
   a sampler.)*
5. **`prior` and `prior_predictive` groups are not emitted.**
   `FittingProblem.sample_prior` and `simulate` make them cheap, but they are a
   driver's choice of what to spend a budget on, not this contract's.
6. **One `emit` call is one rectangular run.** Chains of different length are
   refused rather than padded, because ArviZ's `(chain, draw)` layout is
   rectangular and padding would invent draws. A driver trims first.
7. **Multiprocessing failure counts are not aggregated here.**
   `inference.md` limitation 17.7 puts the aggregation on the driver; this
   contract provides the attribute it goes into.
8. **`meta` is refused rather than dropped when it will not serialise.** A
   container whose metadata holds a live object cannot be written; the remedy is
   to keep such things outside the container. Silent stripping is the failure
   mode this refuses.
9. **The training-set writer is specified, not implemented.** §11's layer 2 is a
   table and a rationale; the writer lands with Phase 2's SBI and emulator work,
   against the format fixed here. *(Closed at **W2.8**:
   `ampere.results.training` writes, appends to and reads the format, and
   `training_pair_from_dict` completes the in-memory round trip.
   `serialisation_review.md` §4's two named losses are closed with it — θ keeps
   its dtype (`CONTAINER_SCHEMA_VERSION` 2) and `Simulation.observations` and
   the `Failure` detail are carried. One limitation is created and recorded in
   its place: **append is read-concatenate-rewrite**, `O(existing + new)` per
   call, because an in-place unlimited-dimension resize is a second
   serialisation path through h5netcdf rather than xarray. That is the
   extension point when a budget outgrows memory.)* *(Amended **W3.1**: the
   writers now accept `simulate_many`'s chunk iterator, which is what makes a
   budget larger than memory writable at all — and which makes this append the
   thing that limits it, since it is paid once per chunk. Measured on tiny
   three-point simulations: 10⁴ draws in ten chunks cost 1.6 s of appends
   against a 0.1 s first write, and 10⁵ draws in ten chunks cost 9.4 s against
   0.6 s, the per-call time growing with the file as advertised. That is
   comfortable at these sizes and is not the reason to build the
   unlimited-dimension writer; the trigger is a budget whose *chunks* are many,
   since the cost is quadratic in their number — the same 10⁵ draws in fifty
   chunks cost 36 s of appends against 0.3 s of first write, and at that point
   the writer, not the simulator, is the budget.)*
10. **`AnomalyScore` is a `Protocol`, not a class.** *(Closed at the freeze:
    R4 was granted and `ampere.core.AnomalyScore` landed 2026-09-03. The
    renderer stays typed against the shape, which the class satisfies.)*
11. **Data-group variable names can collide, and a collision is refused rather
    than resolved.** A name is the dataset label joined to an axis or role name,
    so a dataset `a` with uncertainties and a dataset `a_uncertainty` both want
    `a_uncertainty` — the same flattening collision `inference.md` §4.4 names for
    design A, inherited here because a flat namespace is what netCDF gives. The
    remedy is to rename a dataset, and the reason it is a refusal is that the
    alternative is silently dropping one dataset's data from the stored run. The
    extension point, if it ever bites in practice, is a nested group per dataset
    rather than a flat namespace, which ArviZ's own conventions do not use.
12. **Reconstruction re-checks the base contract, not a subclass's own
    `__init__`.** `container_from_dict` cannot call the kind-specific
    constructors — their signatures differ per kind by design — so it builds the
    base and inherits the base's checks. Today that misses exactly one
    invariant: `PhotometricPoints`' rule that filter names are unique. It
    matters only for a hand-edited or corrupted record, since anything ampere
    wrote had the check applied when it was first built. The extension point is
    a `validate()` classmethod on `FunctionSamples`, which is W1.4's to add and
    which this function would then call (R5).
13. **The problem hash cannot see a plain Python attribute.** Parameters,
    buffers, class identity and ampere's own configuration objects are all
    hashed; a user's `Redden(law="ccm89")`, configured by a bare attribute that
    is neither a parameter nor a buffer, is not — and two such fits share a
    cache key while scoring differently. Hashing an arbitrary `__dict__` is not
    a safe general answer, so the extension point is an opt-in `describe()`
    hook on `Parameterised` that a model or transformation implements when its
    behaviour depends on something the contracts do not model. **Ruled by
    Peter, 2026-09-03** (at the freeze's escalations): the hook is adopted for
    **early Phase 2** — it lands with W2.1, folded into `model_fingerprint`,
    with the decision-log entry ground rule 9 requires, so the cache-key hole
    is closed before any emulator cache exists to poison.

    **Landed W2.1**, so this is no longer a limitation of the shipped
    contract: `Parameterised.describe()` returns `None` by default and a
    normalisable mapping when a model overrides it, and §9 folds it into the
    fingerprint. What stays deliberately unreached is a plain attribute on a
    model that does *not* opt in — the author's choice now, rather than the
    contract's blind spot.
14. **Four of the six plotting functions need exactly one ordered coordinate
    axis, and a point kind with several axes has none.** *(Added W4.8, from
    W4.4's finding; **lifted at W5.3**.)* §4's dimension rule above says how
    a multi-axis point kind is *stored* — one sample dimension, its axes
    ordinary variables on it — and storage was always fine. Reading it back
    for a plot was not: `ampere.results._plotting.coordinate_of` picks a
    single coordinate to plot a value against, which a `Spectrum` or a
    `TimeSeries` has and a `VisibilitySet` (u, v, spectral_axis jointly) or a
    `ClosurePhases` (five axes) does not. `plot_posterior_predictive`,
    `plot_residuals` and `plot_gp_localisation` used to refuse such a kind by
    name unconditionally; `plot_corner`, `plot_trace`, `plot_sbc_ranks` and
    `plot_coverage` were and remain unaffected, because none of them needs a
    data coordinate at all. This was not the complex-valued gap §8 might
    suggest — a real, single-component view of the same data still had no
    ordered axis to plot against, because the refusal was about the
    coordinate, not the value type — and W5.3 answers both, separately:
    `coordinate=` (an axis name, a kind's own `PLOT_COORDINATE` default, or a
    refusal naming the kind's axes) for the first, `component=` (one of
    `"real"|"imag"|"abs"|"phase"`, threaded through the three `add_*`
    functions too) for the second. `plot_anomaly_score` needed neither
    argument itself: the `AnomalyScore` it renders has already been reduced
    to one coordinate by `gp_localisation_score` before it gets there, using
    the same rule. `interferometry.rst`'s "The plots: a found limitation,
    lifted at W5.3" section is the worked account, including the transferable
    lesson for the next multi-axis modality: budget for a `PLOT_COORDINATE`
    default before promising "the six plots" work out of the box.
15. **Optimisation results are not implemented, and their shape is decided
    without them.** *(Added W5.0, ruled by Peter 2026-09-10 on the
    inference-extensions memo §7.1–7.2.)* Nothing in ampere runs an optimiser
    yet, but when one lands its result is a `DataTree` like any other run's —
    an `optimum` group rather than a separate return type — so that every
    reader built against "a run is a `DataTree`" (`plot_trace`,
    `ampere.results.summary`, `to_netcdf`/`from_netcdf`, an archive's own
    tooling) keeps working without a second code path for "the answer was a
    point estimate, not a distribution". This item implements nothing of it:
    the group's own contents (the optimum, its covariance or Hessian where
    the method has one, convergence diagnostics) are the optimiser item's to
    define against this ruling, not this one's to guess at ahead of a real
    method.
16. **Design horizon (b), population inference by reweighting archived
    fits, is built.** *(Added W5.13.)* §14's Phase 5 bullet below promised
    this was "buildable entirely on stored runs"; `ampere.results.population`
    is that build. `RunColumns` is a `typing.Protocol` — the named
    parameter's flattened draws, `log_prior`, `log_likelihood`,
    `proposal_log_density` (or `None`), and the run's `attrs` — so the
    "buildable entirely on stored files" claim does not silently narrow to
    "on an `xarray.DataTree`": `DataTreeRunColumns` reads a run already in
    memory and `NetCDFRunColumns`/`runs_from_netcdf_directory` read a
    directory of archived `.nc` files, and a third, bespoke columnar store
    that builds neither can satisfy the protocol and be reweighted
    unchanged (tested with a plain dataclass). `fit_population` turns a
    collection of runs sharing `ampere_spec_hash` (refused by name
    otherwise) into a population-hyperparameter posterior by
    self-normalised importance reweighting under a declared
    `PopulationModel` (Hogg, Myers & Bovy 2010): an exact sampler's stored
    draws are already posterior draws under its *joint* interim prior (over
    every free parameter the object's model declares) and carry uniform
    weight, an approximate engine's draws are reweighted through
    `exp(log_prior + log_likelihood − proposal_log_density)` (the run's
    joint `log_prior` — correct here, because this step turns proposal
    draws into posterior draws over the whole free vector) — W5.0's
    contract is exactly what makes this half legal — and a run whose
    `ampere_approximation` is not `"none"` and carries no
    `proposal_log_density` is refused by name rather than treated as if it
    were exact. **The reweighting ratio itself needs a second, different
    prior**: the named parameter's own *marginal* interim prior
    `π₀(θ)`, not the run's joint column — every other declared parameter's
    interim prior cancels exactly against the population model's own
    (unchanged) prior on it, leaving `π₀(θ)` alone in the denominator, and
    dividing by the joint instead leaves an uncancelled, per-draw factor
    that biases the population posterior whenever an object has more than
    one free parameter (invisible on a single-parameter toy, where the two
    priors coincide — found at review, W5.13, after the item's own
    single-parameter tests had already gone green).

    **Where `π₀(θ)` comes from, amended W5.22** (ruled by Peter 2026-09-16
    on this item's own proposals). At W5.13, a run's provenance recorded
    only each parameter's name and a hash of its declaration rather than
    the declaration itself, so `π₀(θ)` could not be read back off a run and
    `fit_population` took it as an explicit, required `interim_prior`
    argument (a `Prior` or a `PriorSpec`). **W5.22** promotes each free
    parameter's own neutrally-described prior into provenance (§9, schema
    8, `ampere_free_priors`), so `interim_prior` is now **optional**:
    omitted, the named parameter's prior — agreed across every input run,
    guaranteed by the shared `ampere_spec_hash` refusal above — is read
    back off the archive and used directly; supplied, it is checked against
    the stored one and a disagreement is refused by name, naming both
    specs, rather than silently preferring the caller's guess. A run whose
    provenance predates schema 8 has nothing to read back; if
    `interim_prior` is also omitted, that is refused by name too, on
    `append_training_set`'s (§11, W3.12) "refused rather than guessed"
    precedent for a file that predates the attribute it needs. A named
    parameter whose stored prior is a `HierarchicalPrior` is refused the
    same way when no `interim_prior` is supplied: this module needs only
    the parameter's own marginal prior, which a hierarchical declaration's
    references to other parameters do not fix by themselves.

    The per-object effective sample size at the fitted
    posterior mean is reported and a collapse below a stated floor
    (`DEFAULT_ESS_FLOOR = 20`, an argument) is a refusal by name naming
    the worst object, rather than a population posterior one
    under-sampled object secretly controls. `GaussianPopulationModel` is
    the one `PopulationModel` shipped; the hyperprior is read generically
    off its `hyperparameters`' own declared `Parameter.prior`, needing no
    bespoke method. **Not a `PROVENANCE_SCHEMA_VERSION` change at W5.13**
    (amended at W5.22, above): a population fit's own output is a new
    derived `DataTree` (root attrs
    `ampere_population_runs`/`ampere_population_model`/
    `ampere_population_ess`/`ampere_population_parameter`), not a change
    to what a single-object run stores, so no existing run's schema moved
    for *that* reason — `ampere_free_priors` is a separate, later change to
    what a single-object run itself stores, and that one does move the
    schema constant, as §9 above says.
    **What this item deliberately leaves out**, matching the module's own
    "what is not here": no per-object nuisance re-sampling (only the one
    named parameter is read back), no multi-level populations
    (`parameters.md` §12.2's nested plates remain deferred), no selection
    function (a population inferred this way is only ever a population of
    the objects that were fit), and no joint fit across objects sharing
    the population prior as a single sampler — that is design horizon
    (b)'s sibling route, **W5.12**, cross-checked against this one where
    both exist and never merged into one code path.

## 14. What this contract hands to the specs downstream

- **W1.10 (Conformance suite)** — candidate rows already implemented and testable
  here: the per-dataset contributions sum to the scalar joint `log_likelihood`;
  `lp == log_prior + log_likelihood` wherever finite; a prior-rejected draw
  stores `-inf`/NaN and no failure; a netCDF round trip preserves every group,
  every NaN and every provenance attribute; the spec hash changes when a prior
  changes and not when the data change, and the data hash vice versa; the digest
  is identical across processes with different `PYTHONHASHSEED`; a container of
  each kind round-trips by value; an array-valued parameter emits one variable
  with a named dimension. The **backend-spanning** rows this contract adds
  (claim corrected 2026-09-02, when W1.10 tested it): two backends emitting
  the same problem must produce the same `ampere_spec_hash` and
  `ampere_data_hash` — those two are functions of the declaration and the
  data, not of the arithmetic, so any disagreement is a lowering bug and the
  hash is the cheapest possible detector of it. `ampere_problem_hash` is
  **deliberately not backend-invariant**: it fingerprints the model's class
  and module (§9) precisely so that two differently implemented forward
  models never share a cache key, and a backend's lowered model is a
  different implementation. W1.10's row asserts that actual equivalence.
  Whether Phase 2 additionally wants a backend-neutral model identity — so
  an emulator trained on the reference backend can be *offered* (never
  silently served) to a torch fit of the same declaration — is a freeze
  question, and it belongs with §13.13's `describe()` hook. **Ruled by
  Peter, 2026-09-03**: yes, in early Phase 2, as one mechanism with that
  hook (W2.1): a *derived* neutral identity — the model fingerprint minus
  its class/module component — used only to **offer** a cross-backend
  emulator with its provenance shown, never to serve one silently; the
  neutral identity cannot pin the mathematics, which is why "offer, never
  serve" is the rule. `ampere_problem_hash` itself stays deliberately
  backend-variant.

  **Landed W2.1.** `provenance.neutral_model_identity(model)` is
  `model_fingerprint` minus `class` and `module` — so the parameter
  declaration, the buffers and the `describe()` configuration remain — and
  `model_identity_hash` is its digest, recorded per model as the
  `ampere_model_identity_hashes` attribute. Two conformance rows now hold
  the pair together: the pre-existing equivalence row (unchanged) asserts
  that `ampere_problem_hash` agrees exactly when the recorded model
  identity does, and a new row asserts that the *neutral* identity agrees
  across backends unconditionally. Both are real assertions on the in-repo
  pair, which compute the same closed forms by different routes in
  different classes and modules.

  Scope, stated because it is narrower than "a backend-neutral problem
  identity": this is the **model's** identity only. `_describe_instrument`
  records each chain step's class too, so a neutral identity for a whole
  `FittingProblem` would need that second site as well. This section words
  the ruling as "the model fingerprint minus its class/module component",
  and that is exactly what landed; the instrument case is unclaimed.
- **W1.12 (Diagnostics)** — the three answers it asked for: the reserved group
  names and the derivation for signed residuals (§7), the ruling that `y_rep` is
  computed on demand rather than stored (§7), and `plot_anomaly_score` as a
  first-class stub with the provenance/caveat requirement built in (§8).
- **W1.13 (Spec assembly & freeze)** — seven requests, all in §15, plus the
  wording correction in §2 (`InferenceData` is now `xarray.DataTree`) and the
  `architecture.md` §3 extras-table amendment in §10.
- **Phase 2 (backends)** — a backend supplies draws and `Evaluation`s and nothing
  else: the whole of this contract is reused unchanged, which is the same claim
  `inference.md` §18 makes for its own surface. The one obligation on a backend
  is that its flat vector is in `FittingProblem.parameters` order, which `emit`
  checks by width and cannot check by meaning.
- **Phase 3 (SBI)** — §11's training-set format is what a simulation budget
  writes, and `ampere_problem_hash` is the cache key that invalidates a stale
  posterior. The batched `simulate_many` that `inference.md` limitation 17.5
  defers is what will fill it efficiently. *(Amended W3.13, 2026-09-10)*:
  landed, and one clause needs correcting rather than only dating. The
  training-set writer takes `simulate_many`'s chunk iterator exactly as
  described (`inference.md` limitation 17.5 is closed at W3.1), but the key
  it and the trained-artefact store check against is not `ampere_problem_hash`:
  that fingerprint also folds in each dataset's *observed values*
  (`dataset_fingerprint`'s `"observed"` entry), which is right for matching a
  derived group to the exact run it came from (§14 above) but wrong here — a
  training set is simulated from the *prior* and does not depend on which
  particular observation triggered the budget, so gating on it would refuse
  a perfectly good append. `append_training_set` instead checks
  `ampere_spec_hash` (the merged parameter declaration) and, since W3.12,
  `ampere_model_hash` — `provenance.model_hash(problem)`, every model's and
  dataset's fingerprint with `"parameters"`/`"observed"` stripped out, plus
  the model bindings — because a likelihood family, noise model, solver or
  kernel swap that leaves every parameter's name and prior unchanged moves
  the spec hash not at all. `ArtefactKey`/`artefact_key` (W3.5) use the same
  two hashes **and a third, `data_hash`, of the observed containers** — a
  trained posterior is stored conditioned on the observation it was built
  for, unlike a training set — plus the run's own settings (method, estimator architecture,
  budget, rounds, encoding layout, `sbi`/torch versions, TMNRE's
  `marginals`/`truncation_epsilon`/`sample_with` (W3.12), and — ***W5.10*** —
  `context`, the digest of the observation-context prior the budget was
  drawn under. That last one is not a note about the run but part of what
  was trained: a budget drawn under a context prior trains a different
  network from one drawn at the observed uncertainties, and two priors
  covering different ranges train two more, so without it all three
  computed the same key and the store served whichever was trained first
  — §7's stale artefact arriving by the one door the key exists to shut.
  `None` for a budget drawn without one, and omitted from
  `ingredients()` rather than written as `null`, so every digest minted
  before W5.10 is unchanged (the rule W3.12's three fields already
  follow).
- **Phase 5 (population inference)** — design horizon (b) is buildable entirely
  on stored runs: `sample_stats` carries the scalar `log_prior` and
  `log_likelihood` per draw, the NaN convention distinguishes an unevaluated
  draw from an impossible one, and `ampere_spec_hash` says whether two archived
  fits used the same declaration and may be reweighted together.

  *(Amended W5.19, checked against the code: built, exactly on this
  footing.* `ampere.results.population.fit_population` (W5.13) reweights a
  set of archived per-object runs by self-normalised importance sampling
  read straight off `sample_stats`' `log_prior`/`log_likelihood` (uniform
  weights for an exact sampler, the engine's `proposal_log_density`
  correction for an approximate one, W5.0's column), refuses runs whose
  `ampere_spec_hash` disagrees, and — since W5.22 — verifies a supplied
  `interim_prior` against the one the archive's own provenance recorded
  (`ampere_free_priors`) rather than trusting the caller. §13 item 16
  carries the limitation notes; `Population`, the joint-fit half of the
  same design horizon, is W5.12's, below §9's own provenance amendments.)*

## 15. Open questions for review

**Ruled by Peter, 2026-09-03 — all seven, in the direction each request
recommends.** R1: arviz joins the base install with **Phase 2's engine
drivers**, promoted together with a netCDF engine, when a user can first
emit a run. R2: `Likelihood.pointwise_log_prob` is **granted at the
freeze but not stored by default** — W1.13 lands the §4.4 addition with
its decision-log entry. R3: the `InferenceData` → `xarray.DataTree`
wording is ratified — `DEVELOPMENT_PLAN.md` §4.6 and `architecture.md`
§3 corrected the same day, with the decision-log entry. R4:
`AnomalyScore` lands in `ampere.core` at W1.13. R5: `ResultsError`
**moved to `ampere/core/exceptions.py`** the same day (`ampere.results`
still re-exports it, so no import site changes); container serialisation
**stays functions** in `ampere.results`. R6: the per-dataset
`log_likelihood` group — the conventional name, keyed by dataset, with
the decomposition declared in the group's attributes — is confirmed. R7
rides with the consolidated cross-contract serialisation review at W1.13
(Peter's same-day `likelihoods.md` §17 Q8 ruling), where
`describe_likelihood`'s promotion to `Likelihood.to_spec()` is the
leading candidate rather than a separately ruled point. *(The review is
done — `docs/design/serialisation_review.md` — and confirmed the
promotion: `Likelihood.to_spec()` landed, `describe_likelihood` composes
it and keeps the content fingerprints, and the review found and fixed
one provenance hole: family- and noise-model-owned buffers were
invisible to `buffer_fingerprint(likelihood)`;
`PROVENANCE_SCHEMA_VERSION` is now 2.)* *(**Amended W2.15**: 2 is what that
bump made it, not what it is now — the constant went on to 3 (§8's `config`
payload), 4 at W2.12 and 5 at W2.13. §9 carries the sequence;
`ampere/results/provenance.py` is the authority.)* *(**Amended W3.12**: and
on to 6, for `ampere_model_hash` — see §9's model-hash paragraph.)* The
original requests are kept below for the record.

**R1 — when does arviz join the base install, and with which netCDF engine?**
`architecture.md` §3's extras table says arviz is "folded into the base install
when `ampere.results` lands". This item lands the namespace but not the
capability, so it has kept arviz an extra and imported it lazily, per §4 rule 2
(§10). The recommendation is to promote it with **Phase 2's engine drivers**,
when a user can actually emit a run, and to promote a netCDF engine at the same
time — `pip install "ampere[arviz]"` today installs something that can build a
run and cannot write one, which is a real gap whichever way the timing goes.
Confirm, or ask for the promotion now.

**R2 — should `Likelihood` gain `pointwise_log_prob`?** §6 names the
decomposition ArviZ's `log_likelihood` convention wants — pointwise terms for
independent noise, leave-one-out conditionals for a GP, both computable from the
Cholesky `DenseGP` already forms — but computing them needs a method on
`Likelihood`, which is a merged §4.4 contract. It is small and additive, it is
what makes `arviz.loo`/`waic` mean the usual thing, and `diagnostics.md` §3.3
reads `DEVELOPMENT_PLAN.md` §4.6 as already promising it. Against: it is
`N_draws × N_obs` of storage, nothing in Phase 1 consumes it, and the per-dataset
decomposition already answers "which dataset is driving this fit?". This document
recommends **granting it at the freeze but not storing it by default**, so the
group is available to a user who asks for LOO and absent from an archived run
that does not need it.

**R3 — ratify the `InferenceData` → `DataTree` wording.** ArviZ 1.0 retired the
`InferenceData` class in favour of `xarray.DataTree`. The *format* and the
decision are unchanged (§2), but `DEVELOPMENT_PLAN.md` §4.6 and
`architecture.md` §3 both name the class. A one-line correction in each, with a
decision-log entry, keeps the documents from disagreeing with the code. This item
has not made it, because §4.6 is the plan's own text.

**R4 — land `AnomalyScore` in `ampere.core`?** `diagnostics.md` §5 proposes it
and §7 flags it for W1.4, which had already landed. Until it exists,
`plot_anomaly_score` is typed against a `Protocol` here. The class is small
(coordinates, values, mask, `provenance`, `interpretation_notes`), plain numpy,
and belongs in core precisely so neither `ampere.diagnostics` nor
`ampere.results` depends on the other. Recommend landing it at W1.13 with the
freeze.

**R5 — two homes to ratify or move.** `ResultsError` is declared in
`ampere/results/exceptions.py` while every sibling contract error lives in
`ampere/core/exceptions.py`; it is there only because that file is merged and
widening it is a decision-log matter. Likewise, the container serialisation of
§11 is functions in `ampere.results` rather than `to_spec`/`from_spec` methods on
`FunctionSamples`/`ModelResult`, which is where `results_schema.md` §15.7 half
expects them. This document recommends **moving `ResultsError` to core** (it is
two lines and no call site changes) and **leaving the serialisation as
functions** — a hot-loop container should not carry the one method no evaluation
calls, and keeping it outside means a user-defined kind gets serialisation for
free rather than having to implement it.

**R6 — is the per-dataset `log_likelihood` group the right ArviZ citizenship?**
ArviZ's convention is that `log_likelihood` variable names match `observed_data`
variable names and share the observation dimension. Ampere's match by name but
have no observation dimension, because the terms are per dataset. The
alternatives were a differently named group (honest, but invisible to
`arviz.loo`) or no group at all until R2 lands (which would lose the
decomposition that *is* well defined). The chosen middle — the conventional group
name, keyed by dataset, with the decomposition declared in the group's attributes
— is the one this document recommends, but it is worth confirming, because
changing it after runs are archived is not cheap.

**R7 — should `Likelihood` gain `to_spec()`?** `likelihoods.md` §17 question 8
routes this here: "`ParameterSet.to_spec()` covers its parameters, and
`KernelSpec.to_dict()` its kernel, but there is no `Likelihood.to_spec()` for the
family name plus solver plus censoring. W1.8 owns provenance hashing and should
decide whether it wants one."

**It does, and the argument is a correctness one rather than a tidiness one.**
Two likelihoods differing only in Matérn-3/2 versus squared-exponential, or in
`DenseGP` versus `QuasisepGP`, have *identical* `ParameterSet` specs, so a
provenance record built from the parameters alone cannot tell them apart and a
cache key built on it never invalidates (§9). Something has to serialise the
triple, and the only question is where it lives.

`ampere.results.describe_likelihood` is that something today, assembled from the
public surface — `family.NAME`, `type(noise).__name__`, `solver.NAME`,
`kernel.spec().to_dict()`, `marginalisation`, the censoring counts, the
parameters and the buffers. That works, and it is deliberately written so that
promoting it is a move rather than a rewrite. The recommendation is to promote
it: `Likelihood.to_spec()`, returning the same mapping, at W1.13. Three reasons.
A likelihood knows things about itself that an outside reader has to
reverse-engineer (whether a solver's approximation parameters matter, what a
future family's extra state is), and each new family would otherwise need this
module amended in step. The conformance suite (W1.10) wants one definition to
compare two backends' likelihoods against, not two. And every sibling — the
kernel, the parameter set — already serialises itself, so this is the odd one
out rather than a new idea.

Against it: it is an addition to a merged §4.4 contract, needing a decision-log
entry; and if the answer is no, nothing breaks — this module keeps doing it, and
this document records that it is the definition.
