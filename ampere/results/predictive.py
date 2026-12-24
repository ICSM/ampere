"""The posterior predictive check in observation space (**W8.17**).

Simulation-based calibration and TARP (:mod:`ampere.results.calibration`) test a
posterior's coverage *across the prior*. Neither asks whether the posterior
returned for *this* observation reproduces it. This module asks that question,
for a run of any engine. Its answer to a posterior that contains the truth but
is far wider than the data allow is weaker than one might expect: see "What it
cannot see" in :func:`predictive_check`.

For each of a number of posterior draws ``theta`` two discrepancies are formed,

.. code-block:: text

    D_obs = -2 log L(y_obs | theta)
    D_rep = -2 log L(y_rep | theta),      y_rep ~ p(y | theta)

with ``y_rep`` drawn by the problem's own
:meth:`~ampere.core.dataset.FittingProblem.simulate_many`, so every noise
component (a Gaussian process included) and a stochastic simulator's own
scatter are in it. The posterior predictive p-value is
``P(D_rep >= D_obs)`` over the draws.

The same object is used for both halves of each pair, so constants and
parameter-dependent normalisations cancel within a draw.
"""

from __future__ import annotations

import dataclasses
import math
import types
import warnings
from collections.abc import Mapping
from typing import Any

import numpy as np

from ampere.core.dataset import Dataset, DatasetCollection, FittingProblem
from ampere.core.exceptions import ResultsError
from ampere.core.simulate import Executor

from .calibration import CALIBRATION_GROUP, CALIBRATION_SCHEMA_VERSION, PREDICTIVE_PREFIX
from .derived import _require_same_problem
from .emission import CHAIN_DIM, DRAW_DIM, LOG_LIKELIHOOD_GROUP, POSTERIOR_GROUP
from .plots import ResultsWarning
from .provenance import ATTR_PREFIX

__all__ = [
    "PREDICTIVE_FAILURE_FRACTION",
    "PREDICTIVE_MIN_DRAWS",
    "PREDICTIVE_P_THRESHOLD",
    "PREDICTIVE_STREAM",
    "TOTAL_LABEL",
    "PredictiveCheck",
    "predictive_check",
    "validate_predictive_inputs",
]

#: A p-value below this is reported as ``overdispersed``.
PREDICTIVE_P_THRESHOLD = 0.01

#: With fewer usable draws than this no verdict is given: p is a multiple of
#: ``1 / n_draws``, so below 100 draws only p = 0 would be under the threshold.
PREDICTIVE_MIN_DRAWS = 100

#: More than this fraction of the chosen draws left unscored is warned about.
PREDICTIVE_FAILURE_FRACTION = 0.05

#: The named random sub-stream (``lowering.md`` §9.2) used when no generator is
#: given, distinct from the fit's and the calibration study's own.
PREDICTIVE_STREAM = "predictive_check"

#: The label of the all-datasets entry beside the per-dataset ones.
TOTAL_LABEL = "total"

#: The ``description`` attribute of the stored ``predictive_excess`` variable.
EXCESS_DESCRIPTION = (
    "mean(D_obs) - min(D_obs) over the draws; about the number of free parameters "
    "(ampere_predictive_free_parameters) for a roughly Gaussian posterior as narrow as the "
    "data allow, far above it for a broader one; not a verdict"
)

#: Dimensions of the variables written into the ``calibration`` group.
PREDICTIVE_DRAW_DIM = f"{PREDICTIVE_PREFIX}draw"
PREDICTIVE_DATASET_DIM = f"{PREDICTIVE_PREFIX}dataset"


@dataclasses.dataclass(frozen=True)
class PredictiveCheck:
    """The result of :func:`predictive_check`.

    Every mapping is keyed by the problem's contribution labels (a dataset, or a
    joint noise group for the datasets it claims), with :data:`TOTAL_LABEL`
    for all of them together.

    Attributes
    ----------
    p_value
        ``P(D_rep >= D_obs)`` over the draws used.
    median_difference
        The median of ``D_obs - D_rep``.
    verdict
        ``"ok"`` or ``"overdispersed"`` (p below :data:`PREDICTIVE_P_THRESHOLD`);
        ``"inapplicable"`` when it is withheld for want of draws (fewer than
        :data:`PREDICTIVE_MIN_DRAWS` usable), as a
        :class:`~ampere.results.ConvergenceVerdict` is for too short a run.
    excess
        The mean of ``D_obs`` less its minimum over the draws: a number to
        compare with `n_free`, without a verdict (see "The excess" in
        :func:`predictive_check`).
    d_obs, d_rep
        The two discrepancies, one value per draw used.
    n_free
        The problem's number of free parameters.
    n_draws
        How many draws entered the check.
    n_failed
        Draws left out because the model or the replicate could not be evaluated,
        or because they lie outside the prior.
    """

    p_value: Mapping[str, float]
    median_difference: Mapping[str, float]
    verdict: Mapping[str, str]
    excess: Mapping[str, float]
    d_obs: Mapping[str, np.ndarray]
    d_rep: Mapping[str, np.ndarray]
    n_free: int
    n_draws: int
    n_failed: int

    def __repr__(self) -> str:
        parts = ", ".join(
            f"{label}: p={p:.3g} ({self.verdict[label]}), excess={self.excess[label]:.3g}"
            for label, p in self.p_value.items()
        )
        return (
            f"<PredictiveCheck {parts}; {self.n_free} free parameter(s), {self.n_draws} draw(s), "
            f"{self.n_failed} failed>"
        )


def validate_predictive_inputs(run: Any, problem: FittingProblem) -> list[str]:
    """Refuse a run or problem a predictive check cannot use, before any work.

    Shared by :func:`predictive_check` and
    :meth:`ampere.inference.SBIEngine.calibrate`, which calls it before it
    modifies the run. Returns the problem's contribution labels, and raises
    :class:`~ampere.core.exceptions.ResultsError` if the problem is not the
    run's, a label is the reserved :data:`TOTAL_LABEL`, or the run has no
    posterior.
    """
    _require_same_problem(run, problem)
    labels = list(problem.datasets.contribution_labels())
    if TOTAL_LABEL in labels:
        raise ResultsError(
            f"a dataset or noise group is labelled {TOTAL_LABEL!r}, which names the "
            f"all-datasets entry of a predictive check; relabel it."
        )
    if POSTERIOR_GROUP not in getattr(run, "children", {}):
        raise ResultsError("this run has no 'posterior' group, so there are no draws to check.")
    return labels


def predictive_check(
    run: Any,
    problem: FittingProblem,
    *,
    draws: int = 500,
    rng: np.random.Generator | None = None,
    executor: Executor | None = None,
    chunk_size: int | None = None,
) -> PredictiveCheck:
    """Check whether this posterior reproduces the observation it was fitted to.

    For each posterior draw the realised discrepancy
    ``D_obs = -2 log L(y_obs | theta)`` is compared with that of a replicated
    observation drawn at the same ``theta``; the module docstring gives the
    construction. The result is returned and also written into the run's
    ``calibration`` group (``results.md`` §4), beside any SBC and TARP
    variables there; an earlier predictive check in the group is replaced.
    :func:`~ampere.results.plot_predictive_check` draws it.

    How to read the verdict
    -----------------------
    ``overdispersed`` means the draws fit the observation worse than their own
    replicates (p below 0.01). There are three causes, and the engine says which
    is likely:

    * from an **amortised, variational or otherwise approximate** posterior, it
      most often means a posterior wider than the data allow -- an
      under-trained network that used little of the data, for instance;
    * from a **converged exact** sampler, the posterior is right for the model
      it was given, so a p near 0 is **misspecification**: the model or noise
      budget does not describe these data. The residual and GP-localisation
      families (``diagnostics.md`` families B and C) say where. The verdict
      ``underfit`` is reserved for those families to claim; this function
      never returns it;
    * from an approximate posterior again, one that is **displaced (biased,
      possibly over-confident)**: a posterior a tenth of the right width, ten
      standard deviations from where it should be, has p = 0 as well, for all
      that nothing about it is too wide.

    Nor does ``ok`` exclude a posterior that is too narrow: one centred on the
    right place fits the observation well, whatever its width. Coverage is what
    :func:`~ampere.results.sbc` tests.

    With fewer than 100 usable draws (:data:`PREDICTIVE_MIN_DRAWS`) the verdict
    is withheld, as ``inapplicable``, with a
    :class:`~ampere.results.ResultsWarning`; p is reported all the same. An
    exact posterior over one parameter has p below 0.01 in about 17 % of cases
    with 5 draws and 5 % with 20, against 1 % with 100.

    A p near 1 (the data fit better than replicates of them, usually overstated
    uncertainties) is reported in ``p_value`` but is not given its own verdict.

    What it cannot see
    ------------------
    The p-value is conservative, as posterior predictive p-values are in
    general, being computed at draws conditioned on the same data: under a
    correct model it gathers round 0.5 instead of being uniform. It is close to
    uniform only when the parameters are few beside the data points (1 against
    60 is; 6 against 60 already is not).

    **A posterior far too wide in one parameter usually passes.** If one
    direction is too wide by a factor ``r``, ``D_obs`` exceeds its minimum by
    about ``r**2 z**2`` with ``z`` standard normal, and the draws near
    ``z = 0`` fit well however large ``r`` is. So p falls only as
    ``1 / r``, about ``0.33 (2 n)**0.25 / r`` for ``n`` data points, not as a
    Gaussian tail. For a one-parameter linear Gaussian model, over 1000 data
    sets:

    ======  =====  ========  ==============
    n       r      median p  verdict ``ok``
    ======  =====  ========  ==============
    100     6      0.21      98 %
    100     23     0.058     90 %
    100     125    0.011     54 %
    1000    23     0.10      94 %
    1000    125    0.018     68 %
    ======  =====  ========  ==============

    The case that motivated the check, a posterior that covers the truth and is
    many times too wide, is therefore not met by the verdict alone. Power is
    better when several parameters are too wide at once, since few draws are
    then near the optimum in all of them. ``ok`` is not a certificate.

    The excess
    ----------
    ``excess`` is ``mean(D_obs) - min(D_obs)`` over the draws. For a roughly
    Gaussian posterior as narrow as the data allow it is about the number of
    free parameters, ``n_free``, whatever the number of data points. Far above
    that, the posterior is broader than the likelihood, which is the case p
    misses: one parameter 23 times too wide gives about 530 instead of 1. It
    does not respond to misspecification: a misspecified model with its exact
    posterior has p near 0 and an excess still near ``n_free``. It is reported
    as a number and enters no verdict. Read it with care:

    * it means little for a strongly non-Gaussian posterior, and for a problem
      with a latent Gaussian process or a population, where the effective number
      of parameters is not the count of free ones; a parameter the prior
      determines rather than the data adds less than one;
    * the minimum over the draws stands in for the minimum over the parameters
      and lies above it, so the excess reads low, the more so with few draws and
      many parameters. For an exact Gaussian posterior and 500 draws it averages
      4.8 for 5 parameters, 12 for 16 and 25 for 50. With 20 draws and 5
      parameters it averages 4.0 and scatters between 2.9 and 5.2 (5 to 95 %);
    * a posterior displaced from the best fit raises it too, its draws lying on
      a slope of the likelihood rather than round its peak;
    * ``n_free`` is the yardstick for the total. One dataset's entry is
      smaller when the others constrain some of the parameters, and may be
      larger when the datasets disagree;
    * it is infinite if some draw gives the observation zero likelihood, and NaN
      if all do.

    It also judges only the draws it could score. A draw at which the model
    fails, or which lies outside the prior, has no discrepancy and is left out,
    and those are often a broad posterior's worst. More than 5 % of them left
    out (:data:`PREDICTIVE_FAILURE_FRACTION`) is a
    :class:`~ampere.results.ResultsWarning`.

    Cost
    ----
    One simulation per draw, run through
    :meth:`~ampere.core.dataset.FittingProblem.simulate_many` on *executor*. The
    replicate is scored from that simulation's own prediction, so the model runs
    once per draw. A scored run's stored ``log_likelihood`` supplies ``D_obs``;
    an unscored one (``SBIEngine.run(score=False)``) pays one likelihood
    evaluation per draw besides, through
    :meth:`~ampere.core.dataset.FittingProblem.evaluate_many`.

    Parameters
    ----------
    run
        The run's ``DataTree``, as :func:`ampere.results.emit` produced it.
        Modified in place: the ``calibration`` group is added or extended.
    problem
        The problem the run was over (checked by ``problem_hash``).
    draws
        How many posterior draws to use, taken without replacement across all
        chains; a run holding fewer gives all it has. At least 100 for a
        verdict.
    rng
        Generator for the choice of draws and the replicates. By default the
        problem's own ``"predictive_check"`` sub-stream, which advances with
        use: two consecutive calls draw differently. Pass a seeded generator to
        repeat a check.
    executor, chunk_size
        Passed to ``simulate_many`` (and ``evaluate_many``).

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If the problem is not the run's, the run has no posterior, a dataset is
        labelled ``"total"``, or no draw could be evaluated (a problem with
        censored data cannot draw replicates, for instance).
    """
    if int(draws) < 1:
        raise ResultsError(f"a predictive check needs at least one draw, got {draws}.")
    labels = validate_predictive_inputs(run, problem)
    generator = problem.rng(PREDICTIVE_STREAM) if rng is None else rng

    group = run[POSTERIOR_GROUP].dataset
    names = [str(name) for name in group.data_vars]
    chains, per_chain = int(group.sizes[CHAIN_DIM]), int(group.sizes[DRAW_DIM])
    available = chains * per_chain
    chosen = np.sort(generator.choice(available, size=min(int(draws), available), replace=False))
    chain_index, draw_index = np.divmod(chosen, per_chain)
    arrays = {name: np.asarray(group[name].values) for name in names}
    thetas = np.stack(
        [
            problem.parameters.pack({name: arrays[name][c, d] for name in names})
            for c, d in zip(chain_index, draw_index, strict=True)
        ]
    )

    columns = [*labels, TOTAL_LABEL]
    d_rep = np.full((len(chosen), len(columns)), np.nan)
    position = 0
    for chunk in problem.simulate_many(
        len(chosen),
        values=thetas,
        observe=True,
        rng=generator,
        stream=PREDICTIVE_STREAM,
        executor=executor,
        chunk_size=chunk_size,
        as_chunks=True,
    ):
        for offset in range(len(chunk)):
            d_rep[position] = _replicate_discrepancy(problem, chunk[offset], labels)
            position += 1

    d_obs, source = _observed_discrepancy(
        run, problem, thetas, chain_index, draw_index, labels, executor, chunk_size
    )

    usable = ~(np.isnan(d_obs[:, -1]) | np.isnan(d_rep[:, -1]))
    if not np.any(usable):
        raise ResultsError(
            f"none of the {len(chosen)} draw(s) could be both simulated and scored, so there "
            f"is nothing to compare. problem.failure_summary() says why:\n"
            f"{problem.failure_summary()}"
        )
    n_failed = int(len(chosen) - usable.sum())
    if n_failed > PREDICTIVE_FAILURE_FRACTION * len(chosen):
        warnings.warn(
            f"{n_failed} of the {len(chosen)} posterior draws chosen for the predictive check "
            f"could not be scored (the model failed there, or they lie outside the prior) and "
            f"were left out, so the p-value and verdict describe only the others. The failures "
            f"are themselves evidence of a posterior reaching where the model cannot go: "
            f"compare the posterior's width with the range the model covers, see "
            f"problem.failure_summary() for the reasons, and train or sample for longer, or "
            f"restrict the prior to where the model works.",
            ResultsWarning,
            stacklevel=2,
        )
    d_obs, d_rep = d_obs[usable], d_rep[usable]
    with np.errstate(invalid="ignore"):
        p_values = np.mean(d_rep >= d_obs, axis=0)
        medians = np.median(d_obs - d_rep, axis=0)
        excesses = np.mean(d_obs, axis=0) - np.min(d_obs, axis=0)
    verdicts = ["overdispersed" if p < PREDICTIVE_P_THRESHOLD else "ok" for p in p_values]
    n_usable = int(usable.sum())
    if n_usable < PREDICTIVE_MIN_DRAWS:
        verdicts = ["inapplicable"] * len(columns)
        warnings.warn(
            f"the predictive check had {n_usable} usable draw(s), fewer than the "
            f"{PREDICTIVE_MIN_DRAWS} a verdict needs, so the verdict is withheld "
            f"('inapplicable'); the p-value is reported but is coarse. Pass draws= at least "
            f"{PREDICTIVE_MIN_DRAWS} on a run holding as many.",
            ResultsWarning,
            stacklevel=2,
        )

    check = PredictiveCheck(
        p_value=_frozen({c: float(p) for c, p in zip(columns, p_values, strict=True)}),
        median_difference=_frozen({c: float(m) for c, m in zip(columns, medians, strict=True)}),
        verdict=_frozen(dict(zip(columns, verdicts, strict=True))),
        excess=_frozen({c: float(e) for c, e in zip(columns, excesses, strict=True)}),
        d_obs=_frozen({c: d_obs[:, i].copy() for i, c in enumerate(columns)}),
        d_rep=_frozen({c: d_rep[:, i].copy() for i, c in enumerate(columns)}),
        n_free=int(problem.free_size),
        n_draws=n_usable,
        n_failed=n_failed,
    )
    _attach_check(
        run,
        check,
        columns,
        chain_index[usable],
        draw_index[usable],
        source=source,
    )
    return check


def _frozen(mapping: dict[str, Any]) -> Mapping[str, Any]:
    return types.MappingProxyType(mapping)


def _replicate_discrepancy(
    problem: FittingProblem, simulation: Any, labels: list[str]
) -> np.ndarray:
    """``-2 log L(y_rep | theta)`` per contribution label, then the total.

    Scored from the simulation's own prediction, so the model is not run a second
    time. The replicate takes the observation's place in copies of the datasets,
    which is the same substitution
    :func:`~ampere.results.calibration.replace_observations` makes without
    composing (and re-validating, which runs the model) a whole problem.
    """
    row = np.full(len(labels) + 1, np.nan)
    if simulation.failed or simulation.observations is None:
        return row
    rebuilt: dict[str, Dataset] = {}
    for label, dataset in problem.datasets.items():
        latent = dataset.latent
        extra = {} if latent is None else {"latent_name": latent.parameter.name}
        rebuilt[label] = Dataset(
            simulation.observations[label],
            dataset.instrument,
            dataset.likelihood,
            label=dataset.label,
            model=dataset.model,
            meta=dataset.meta,
            **extra,
        )
    routed = problem.mapping.distribute(simulation.parameters)
    grouped = {}
    for label, dataset in rebuilt.items():
        predicted = simulation.predicted[label]
        if problem.datasets.group_of(label) is not None:
            grouped[label] = predicted
            continue
        values = routed.get(label)
        split = None if values is None else dataset.route(values)
        row[labels.index(label)] = -2.0 * dataset.log_likelihood_of(predicted, routed=split)
    if problem.datasets.joint:
        collection = DatasetCollection(
            rebuilt,
            joint=dict(problem.datasets.joint),
            shared=problem.datasets.shared,
            shared_label=problem.datasets.shared_label,
        )
        for name in problem.datasets.joint:
            row[labels.index(name)] = -2.0 * collection.group_log_likelihood(name, grouped, routed)
    row[-1] = row[:-1].sum()
    return row


def _observed_discrepancy(
    run: Any,
    problem: FittingProblem,
    thetas: np.ndarray,
    chain_index: np.ndarray,
    draw_index: np.ndarray,
    labels: list[str],
    executor: Executor | None,
    chunk_size: int | None,
) -> tuple[np.ndarray, str]:
    """``D_obs`` per contribution label and in total, stored where the run has it."""
    table = np.full((len(thetas), len(labels) + 1), np.nan)
    children = getattr(run, "children", {})
    scored = int(run.attrs.get(f"{ATTR_PREFIX}sbi_scored", 1)) != 0
    if scored and LOG_LIKELIHOOD_GROUP in children:
        stored = run[LOG_LIKELIHOOD_GROUP].dataset
        if all(label in stored.data_vars for label in labels):
            for column, label in enumerate(labels):
                values = np.asarray(stored[label].values, dtype=float)
                table[:, column] = -2.0 * values[chain_index, draw_index]
            table[:, -1] = table[:, :-1].sum(axis=1)
            return table, "stored"
    evaluations = problem.evaluate_many(thetas, executor=executor, chunk_size=chunk_size)
    for row, evaluation in enumerate(evaluations):
        if math.isnan(evaluation.log_likelihood):
            continue
        for column, label in enumerate(labels):
            table[row, column] = -2.0 * evaluation.contributions.get(label, math.nan)
        table[row, -1] = -2.0 * evaluation.log_likelihood
    return table, "evaluated"


def _attach_check(
    run: Any,
    check: PredictiveCheck,
    columns: list[str],
    chain_index: np.ndarray,
    draw_index: np.ndarray,
    *,
    source: str,
) -> None:
    """Merge the check into the run's ``calibration`` group."""
    import xarray

    two = (PREDICTIVE_DRAW_DIM, PREDICTIVE_DATASET_DIM)
    one = (PREDICTIVE_DATASET_DIM,)
    fresh = {
        f"{PREDICTIVE_PREFIX}d_obs": (two, np.stack([check.d_obs[c] for c in columns], axis=1)),
        f"{PREDICTIVE_PREFIX}d_rep": (two, np.stack([check.d_rep[c] for c in columns], axis=1)),
        f"{PREDICTIVE_PREFIX}p_value": (one, np.asarray([check.p_value[c] for c in columns])),
        f"{PREDICTIVE_PREFIX}median_difference": (
            one,
            np.asarray([check.median_difference[c] for c in columns]),
        ),
        f"{PREDICTIVE_PREFIX}excess": (
            one,
            np.asarray([check.excess[c] for c in columns]),
            {"description": EXCESS_DESCRIPTION},
        ),
        f"{PREDICTIVE_PREFIX}verdict": (one, np.asarray([check.verdict[c] for c in columns])),
        f"{PREDICTIVE_PREFIX}chain_index": ((PREDICTIVE_DRAW_DIM,), chain_index.astype(np.int64)),
        f"{PREDICTIVE_PREFIX}draw_index": ((PREDICTIVE_DRAW_DIM,), draw_index.astype(np.int64)),
    }
    existing = None
    if CALIBRATION_GROUP in getattr(run, "children", {}):
        existing = run[CALIBRATION_GROUP].dataset
        existing = existing.drop_dims(
            [PREDICTIVE_DRAW_DIM, PREDICTIVE_DATASET_DIM], errors="ignore"
        )
    result = xarray.Dataset() if existing is None else existing.copy()
    result = result.assign_coords(
        {
            PREDICTIVE_DRAW_DIM: np.arange(check.n_draws, dtype=np.int64),
            PREDICTIVE_DATASET_DIM: np.asarray(columns),
        }
    )
    for name, value in fresh.items():
        result[name] = value
    result.attrs.setdefault(f"{ATTR_PREFIX}calibration_schema_version", CALIBRATION_SCHEMA_VERSION)
    result.attrs.update(
        {
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}draws": int(check.n_draws),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}failures": int(check.n_failed),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}free_parameters": int(check.n_free),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}threshold": float(PREDICTIVE_P_THRESHOLD),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}d_obs_source": source,
        }
    )
    run[CALIBRATION_GROUP] = xarray.DataTree(result)
