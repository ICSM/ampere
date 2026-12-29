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
import functools
import math
import operator
import types
import warnings
from collections.abc import Mapping
from typing import Any

import numpy as np

from ampere.core.dataset import (
    LIKELIHOOD_COMPONENT,
    Dataset,
    DatasetCollection,
    FittingProblem,
)
from ampere.core.exceptions import ResultsError
from ampere.core.parameter import HierarchicalPrior
from ampere.core.simulate import Executor

from .calibration import CALIBRATION_GROUP, CALIBRATION_SCHEMA_VERSION, PREDICTIVE_PREFIX
from .compare import _effective_size
from .derived import _require_same_problem
from .diagnostics import _NESTED_SAMPLERS
from .emission import CHAIN_DIM, DRAW_DIM, LOG_LIKELIHOOD_GROUP, POSTERIOR_GROUP
from .plots import ResultsWarning
from .provenance import ATTR_PREFIX

__all__ = [
    "EXCESS_MIN_EFFECTIVE_DRAWS",
    "EXCESS_PRIOR_RATIO",
    "EXCESS_REFERENCE_SIZE",
    "PREDICTIVE_FAILURE_FRACTION",
    "PREDICTIVE_MIN_DRAWS",
    "PREDICTIVE_P_THRESHOLD",
    "PREDICTIVE_STREAM",
    "TOTAL_LABEL",
    "PredictiveCheck",
    "excess_reference",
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

#: How many posteriors :func:`excess_reference` simulates. With 5000 values the
#: 1 % point is known well enough that the false-alarm rate it gives is 1 % to
#: within 0.14 % (one standard deviation); 1000 left it anywhere from 0.4 to 2.5 %.
EXCESS_REFERENCE_SIZE = 4999

#: ``excess_note`` cautions about a prior less than this many times as wide as the
#: posterior (standard deviations). With a Gaussian prior 10 times as wide as the
#: likelihood at most 2.5 % of exact posteriors have a tail of 0.01 or less; at 5.8
#: times it is up to 7 %, at 3.2 times up to 21 %.
EXCESS_PRIOR_RATIO = 10.0

#: Below this many effective draws there is no ``excess_tail``: one chain of four
#: stuck away from the others leaves 4 to 16, whatever the posterior's width.
EXCESS_MIN_EFFECTIVE_DRAWS = 20

#: The seed of the reference simulation, joined by the two counts. It is no
#: sub-stream of the problem's: the reference depends on the counts alone.
_EXCESS_REFERENCE_SEED = 825

#: **Off, pending the owner's ruling (W8.25).** Whether an excess in the reference's
#: upper tail turns the total's ``ok`` into :data:`_EXCESS_WORD`. The measurements
#: do not support switching it on as it stands: ``diagnostics.md`` §11.
#:
#: Known faults of the switched-off branch, for whoever switches it on:
#: the word is a placeholder, and the ``verdict`` docstrings do not list it; with one
#: dataset the total would say the word while its identical entry says ``ok``; the
#: level is not stored, as ``predictive_threshold`` is for p; no warning or advice
#: comes with the word; and it would fire on a tail from few effective draws (as few
#: as :data:`EXCESS_MIN_EFFECTIVE_DRAWS`) and whatever ``excess_note`` cautions about.
_EXCESS_VERDICT = False

#: The tail probability at or below which the verdict, were it on, would be given.
_EXCESS_LEVEL = 0.01

#: Stands in for the verdict's word, which has not been ruled.
_EXCESS_WORD = "excess"

#: The ``description`` attribute of the stored ``predictive_excess`` variable.
EXCESS_DESCRIPTION = (
    "mean(D_obs) - min(D_obs) over the draws; about the number of free parameters "
    "(ampere_predictive_free_parameters) for a roughly Gaussian posterior as narrow as the "
    "data allow, far above it for a broader one; not a verdict"
)

#: The ``description`` attribute of the stored ``predictive_excess_tail`` variable.
EXCESS_TAIL_DESCRIPTION = (
    "fraction of simulated exact Gaussian posteriors, with a flat prior and the same numbers of "
    "free parameters and draws, whose excess is at least predictive_excess; NaN where that is no "
    "yardstick (a dataset's own entry beside others; see ampere_predictive_excess_note); an "
    "informative prior, a non-Gaussian posterior, free noise parameters (a Gaussian process's "
    "included) or the correlated draws of a Markov chain can make it small too; not a verdict"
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
        compare with `excess_expected`, without a verdict (see "The excess" in
        :func:`predictive_check`).
    excess_tail
        The excess's position in :func:`excess_reference`: the fraction of exact
        Gaussian posteriors **under a flat prior** with as many free parameters
        and draws whose excess is at least as large. Small means larger than
        such a posterior gives, not necessarily broader than the data allow, and
        it is not a verdict: an exact posterior can have a small tail too when
        the prior is informative, when the noise model has free parameters (a
        Gaussian process's, a noise scale), when the posterior is not Gaussian
        for any other reason, and when the draws are a Markov chain's. Given for
        the total, and for a dataset's entry when it is the only one; NaN
        otherwise, and throughout when `excess_note` says it is withheld.
    excess_expected
        The mean of that reference at `n_free` and `n_draws` (the draws used, not
        `n_effective`: correlation widens the excess's distribution and hardly
        moves its mean); NaN when `excess_note` says ``inapplicable``.
    excess_note
        What is known to make the reference a poor description of this problem or
        run, or empty. Up to three parts, in this order, joined by ``"; "``:
        ``"inapplicable: ..."`` (a latent Gaussian process, a population or a
        hierarchical prior, for which `n_free` is not the effective number of
        parameters) and ``"withheld: ..."`` (too few draws, or too few effective
        ones) come with no tail; ``"caution: ..."`` (free noise parameters, a prior
        that is not wide beside the posterior, a Markov chain's draws) comes with
        one that can be small for an exact posterior. Empty does not mean the
        posterior is Gaussian: that is not checked.
    d_obs, d_rep
        The two discrepancies, one value per draw used.
    n_free
        The problem's number of free parameters.
    n_draws
        How many draws entered the check.
    n_effective
        How many independent draws they are worth for the mean of ``D_obs``,
        from the whole run's stored discrepancies; `n_draws` when none are stored.
    n_failed
        Draws left out because the model or the replicate could not be evaluated,
        or because they lie outside the prior.
    """

    p_value: Mapping[str, float]
    median_difference: Mapping[str, float]
    verdict: Mapping[str, str]
    excess: Mapping[str, float]
    excess_tail: Mapping[str, float]
    excess_expected: float
    excess_note: str
    d_obs: Mapping[str, np.ndarray]
    d_rep: Mapping[str, np.ndarray]
    n_free: int
    n_draws: int
    n_effective: float
    n_failed: int

    def __repr__(self) -> str:
        parts = ", ".join(
            f"{label}: p={p:.3g} ({self.verdict[label]}), excess={self.excess[label]:.3g}"
            + self._excess_context(label)
            for label, p in self.p_value.items()
        )
        return (
            f"<PredictiveCheck {parts}; {self.n_free} free parameter(s), {self.n_draws} draw(s), "
            f"{self.n_failed} failed>"
        )

    def _excess_context(self, label: str) -> str:
        """What the excess of *label* is to be read beside, in parentheses."""
        if label != TOTAL_LABEL and math.isnan(self.excess_tail[label]):
            return ""
        context = []
        if not math.isnan(self.excess_expected):
            context.append(f"expected {self.excess_expected:.3g}")
        if not math.isnan(self.excess_tail[label]):
            context.append(f"tail {self.excess_tail[label]:.2g}")
        if self.excess_note:
            context.append("see excess_note")
        return f" ({', '.join(context)})" if context else ""


def excess_reference(n_free: int, n_draws: int, size: int = EXCESS_REFERENCE_SIZE) -> np.ndarray:
    """The excess of *size* simulated exact posteriors, sorted ascending.

    For a posterior that is exactly Gaussian because the likelihood is Gaussian
    in the parameters and the prior flat, ``D_obs`` at a draw is a constant plus a
    chi-square variable on *n_free* degrees of freedom, independently between
    draws. The excess, a mean less a minimum, is free of the constant, so its
    distribution depends on *n_free* and *n_draws* alone: not on the data, the
    model or their number. That is what is simulated here.

    Deterministic: the seed is fixed by the two counts, and no stream of the
    problem's is touched. The cost is ``size * n_draws`` chi-square variates,
    whatever *n_free* is: 0.05 to 0.2 s for 500 draws, 0.2 to 0.7 s for 2000 and
    about 3 s for 20 000, depending on the machine and its load. The last few
    results are kept.

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If a count is not a positive integer.
    """
    counts = {"n_free": n_free, "n_draws": n_draws, "size": size}
    for name, value in counts.items():
        try:
            counts[name] = operator.index(value)
        except TypeError:
            counts[name] = 0
        if counts[name] < 1:
            raise ResultsError(
                f"excess_reference: {name} must be a positive integer, got {value!r}."
            )
    return _simulated_reference(**counts)


@functools.lru_cache(maxsize=16)
def _simulated_reference(n_free: int, n_draws: int, size: int) -> np.ndarray:
    """:func:`excess_reference` with its arguments checked."""
    rng = np.random.default_rng([_EXCESS_REFERENCE_SEED, n_free, n_draws])
    rows = max(1, 2_000_000 // n_draws)
    parts = []
    for start in range(0, size, rows):
        draws = rng.chisquare(n_free, size=(min(rows, size - start), n_draws))
        parts.append(draws.mean(axis=1) - draws.min(axis=1))
    reference = np.sort(np.concatenate(parts))
    reference.flags.writeable = False
    return reference


def _excess_tail(excess: float, n_free: int, n_draws: int, n_effective: float) -> float:
    """The upper-tail position of *excess*, the Monte Carlo way: never zero.

    Correlated draws are worth fewer for the mean, which widens the excess's
    distribution, but not so many fewer for the minimum, which places it. Neither
    count alone is safe (measured, W8.25), so the larger of the two tails is given.
    """
    if math.isnan(excess):
        return math.nan
    tails = []
    for count in {n_draws, max(1, min(n_draws, round(n_effective)))}:
        reference = excess_reference(n_free, count)
        above = len(reference) - int(np.searchsorted(reference, excess, side="left"))
        tails.append((1 + above) / (1 + len(reference)))
    return max(tails)


def _join(names: list[str], most: int = 3) -> str:
    """*names* as a list in prose, the first *most* of them."""
    if len(names) > most:
        return f"{', '.join(names[:most])} and {len(names) - most} more"
    return " and ".join(names) if len(names) < 3 else f"{', '.join(names[:-1])} and {names[-1]}"


def _inapplicable_reasons(problem: FittingProblem) -> list[str]:
    """Why ``n_free`` is not this problem's effective number of parameters."""
    reasons = [
        f"the latent Gaussian process of dataset {label!r}"
        for label, dataset in problem.datasets.items()
        if dataset.latent is not None
    ]
    reasons += [f"the population {population.name!r}" for population in problem.populations]
    if not problem.populations:
        reasons += [
            f"the hierarchical prior of {parameter.name!r}"
            for parameter in problem.parameters
            if isinstance(parameter.prior, HierarchicalPrior)
        ]
    return reasons


def _free_noise(problem: FittingProblem) -> list[str]:
    """The owners of noise and likelihood parameters that vary, with their names."""
    varying = {parameter.name for parameter in problem.parameters if not parameter.fixed}
    owners: dict[str, list[str]] = {}
    for binding in problem.mapping.bindings:
        if binding.global_name not in varying:
            continue
        if binding.component in problem.datasets.joint:
            owner = f"joint noise group {binding.component!r}"
        elif binding.component in problem.datasets and binding.local_name.startswith(
            f"{LIKELIHOOD_COMPONENT}."
        ):
            owner = f"dataset {binding.component!r}"
        else:
            continue
        names = owners.setdefault(owner, [])
        if binding.global_name not in names:
            names.append(binding.global_name)
    return [f"{owner} ({_join(names)})" for owner, names in owners.items()]


def _narrow_priors(problem: FittingProblem, thetas: np.ndarray) -> list[str]:
    """Free parameters whose prior is not wide beside the posterior's draws.

    Standard deviations are compared, element by element for an array. A prior
    without a finite one (a Cauchy) and a parameter the draws do not move are
    passed over, as is a hierarchical prior, which has a reason of its own.
    """
    found: list[tuple[float, str]] = []
    start = 0
    for parameter in problem.parameters:
        if not parameter.is_free:
            continue
        block = slice(start, start + parameter.size)
        start = block.stop
        std = getattr(parameter.prior, "std", None)
        if not callable(std):
            continue
        try:
            prior = np.broadcast_to(np.asarray(std(), dtype=float), parameter.shape).ravel()
        except (TypeError, ValueError, NotImplementedError):
            continue
        posterior = np.std(thetas[:, block], axis=0)
        usable = np.isfinite(prior) & (posterior > 0.0)
        if not np.any(usable):
            continue
        ratio = float(np.min(prior[usable] / posterior[usable]))
        if ratio < EXCESS_PRIOR_RATIO:
            found.append((ratio, f"{parameter.name} ({ratio:.2g} times)"))
    return [text for _, text in sorted(found)]


def _from_a_markov_chain(run: Any) -> bool:
    """Whether the run names an engine whose draws are a chain's (as ``check_convergence``)."""
    attrs = getattr(run, "attrs", {})
    engine = str(attrs.get(f"{ATTR_PREFIX}engine", "") or "")
    return bool(
        engine
        and attrs.get(f"{ATTR_PREFIX}approximation", "none") == "none"
        and engine not in _NESTED_SAMPLERS
        and attrs.get(f"{ATTR_PREFIX}evidence_method") != "nested_sampling"
    )


def _excess_note(
    problem: FittingProblem,
    run: Any,
    thetas: np.ndarray,
    n_effective: float,
    discrepancies: np.ndarray | None,
) -> tuple[str, bool, bool]:
    """The note, whether the reference is inapplicable, and whether the tail is withheld.

    *thetas* are the draws used, in the problem's free-parameter order, and
    *discrepancies* the whole run's, as :func:`_effective_draws` takes them.
    """
    parts = []
    inapplicable = _inapplicable_reasons(problem)
    if inapplicable:
        parts.append(
            f"inapplicable: the number of free parameters is not the effective number, because of "
            f"{', '.join(inapplicable)}"
        )
    few = ""
    if len(thetas) < PREDICTIVE_MIN_DRAWS:
        few = f"{len(thetas)} usable draw(s), fewer than {PREDICTIVE_MIN_DRAWS}"
    elif n_effective < EXCESS_MIN_EFFECTIVE_DRAWS:
        few = (
            f"the draws are worth only {n_effective:.2g} independent ones, fewer than "
            f"{EXCESS_MIN_EFFECTIVE_DRAWS}: a chain may be stuck (see check_convergence)"
        )
    if few:
        parts.append(f"withheld: {few}")

    cautions = []
    noise = _free_noise(problem)
    if noise:
        cautions.append(f"free noise parameters of {_join(noise)}")
    priors = _narrow_priors(problem, thetas)
    if priors:
        cautions.append(
            f"a prior less than {EXCESS_PRIOR_RATIO:.0f} times as wide as the posterior for "
            f"{_join(priors)}, so either the prior is informative or the posterior is broad"
        )
    if _from_a_markov_chain(run):
        cautions.append("the correlated draws of a Markov chain")
    elif discrepancies is not None and discrepancies.size >= 2 * PREDICTIVE_MIN_DRAWS:
        # The estimate is noisy: with 200 independent draws it falls below half in 1 %.
        worth = _effective_draws(discrepancies, discrepancies.size)
        if worth < 0.5 * discrepancies.size:
            cautions.append(
                f"a run whose {discrepancies.size} draws are correlated or repeated (worth "
                f"{worth:.3g} independent ones)"
            )
    if cautions:
        parts.append(
            f"caution: an exact posterior can have a small tail here, with {'; '.join(cautions)}"
        )
    return "; ".join(parts), bool(inapplicable), bool(inapplicable or few)


def _with_excess_verdict(verdict: str, tail: float) -> str:
    """The total's verdict with the excess taken into account (see :data:`_EXCESS_VERDICT`).

    The p-value's own verdicts stand; only an ``ok`` can change. A NaN tail (the
    excess is NaN or its reference inapplicable) changes nothing.
    """
    if _EXCESS_VERDICT and verdict == "ok" and tail <= _EXCESS_LEVEL:
        return _EXCESS_WORD
    return verdict


def _effective_draws(discrepancies: np.ndarray | None, used: int) -> float:
    """What *used* draws taken at random from a run are worth for the mean of ``D``.

    *discrepancies* is ``D_obs`` over the whole run, ``(chain, draw)``. A random
    subset of ``N`` from ``L`` draws worth ``E`` independent ones has a mean of
    variance ``1/E + 1/N - 1/L`` in units of the marginal variance.
    """
    if discrepancies is None:
        return float(used)
    finite = np.isfinite(discrepancies)
    if not np.any(finite):
        return float(used)
    series = np.where(finite, discrepancies, np.max(discrepancies[finite]))
    try:
        whole = _effective_size(series, series[..., None])
    except ResultsError:
        # Chains too short for an estimate: the least that can be claimed is one per chain.
        whole = float(len(series))
    whole = min(whole, float(series.size))
    return min(float(used), 1.0 / (1.0 / whole + 1.0 / used - 1.0 / series.size))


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
    free parameters, ``n_free``, less an amount that depends on the number of
    draws, whatever the number of data points: with 500 draws an exact posterior
    averages 4.8 for 5 parameters, 12 for 16 and 25 for 50.
    ``excess_expected`` is that average for this problem's own counts, simulated
    (:func:`excess_reference`). An excess many times larger belongs to a
    posterior broader than the likelihood, which is the case p misses: one
    parameter 23 times too wide gives about 530 instead of 1. It does not
    respond to misspecification: a misspecified model with its exact posterior
    has p near 0 and an excess still near ``excess_expected``.

    ``excess_tail`` places the excess in the simulated distribution. **Neither
    number is a verdict, and a small tail alone is not a finding**: compare the
    excess with ``excess_expected`` first. For the posterior the reference
    describes, the tail is below 0.01 for 1 % of data sets, and it is below 0.01
    for every data set tried with one direction 6 or 23 times too wide (1 to 50
    parameters, 100 to 2000 draws). But the reference is narrow, the narrower the
    more draws, so it also rejects exact posteriors a little unlike it. The
    fraction of *exact* posteriors with a tail below 0.01:

    ==========================================  =========  =========  ==========
    exact posterior                             100 draws  500 draws  2000 draws
    ==========================================  =========  =========  ==========
    linear, flat prior, 5 parameters            1.0 %      0.9 %      1.5 %
    the same, prior 10 times the data's width   0.8 %      1.5 %      2.5 %
    the same, prior 3 times the data's width    3.4 %      11 %       21 %
    the same, prior as narrow as the data's     19 %       30 %       37 %
    exponential decay, 2 parameters, S/N 30     1.0 %      0.8 %      1.3 %
    exponential decay, 2 parameters, S/N 3      17 %       64 %       85 %
    a mean and a free noise scale, 100 data     1.3 %      2.2 %      2.3 %
    a mean and a free noise scale, 10 data      11 %       49 %       98 %
    a slope and a Gaussian process, 20 data     41 %       69 %       78 %
    ==========================================  =========  =========  ==========

    (200 to 2000 data sets a cell.) The last row is an ordinary marginal fit, with
    the amplitude and length scale of a :class:`~ampere.core.Matern32` free under
    log-uniform priors: its median excess is 3.6 where 3.0 is expected. In the row
    above it is 2.2 against 2.0. The differences are real and of no consequence.

    ``excess_note`` says what is known to spoil the comparison: free noise
    parameters, a prior less than :data:`EXCESS_PRIOR_RATIO` times as wide as the
    posterior, a Markov chain's draws. An empty note is no guarantee; the decay
    curve above has one.

    Read both with care:

    * for a latent Gaussian process or a population the number of effective
      parameters is not the count of free ones: ``excess_note`` then says
      ``inapplicable`` and why, and there is no tail; nor is there with fewer than
      100 usable draws;
    * a posterior displaced from the best fit raises the excess too, its draws lying on
      a slope of the likelihood rather than round its peak. If the displacement
      is large, p is near 0, where a posterior too wide in one direction usually
      leaves it above 0.01; at three standard deviations the two numbers do not
      tell them apart;
    * the draws of a Markov chain are correlated. The tail is worked out for the
      number of draws and for the smaller number they are worth
      (``n_effective``), and the larger is given; it still falls below 0.01 for up
      to about 6 % of exact posteriors, five to six times nominal. A chain stuck away from
      the others brings the effective number down to a handful, and the tail then
      means nothing: below :data:`EXCESS_MIN_EFFECTIVE_DRAWS` it is withheld;
    * the counts are a yardstick for the total only. One dataset's entry is
      smaller when the others constrain some of the parameters, and may be
      larger when the datasets disagree, so beside other entries it has no tail;
    * the excess is infinite if some draw gives the observation zero likelihood,
      and NaN if all do.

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
    :meth:`~ampere.core.dataset.FittingProblem.evaluate_many`. The reference for
    the excess adds no model evaluation and 0.05 to 0.2 s for 500 draws, 0.2 to
    0.7 s for 2000 (about 3 s for 20 000), twice that for a Markov chain's.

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

    d_obs, source, whole_run = _observed_discrepancy(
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

    n_free = int(problem.free_size)
    n_effective = _effective_draws(whole_run, n_usable)
    note, inapplicable, withheld = _excess_note(
        problem, run, thetas[usable], n_effective, whole_run
    )
    tails = dict.fromkeys(columns, math.nan)
    if not withheld:
        tails[TOTAL_LABEL] = _excess_tail(float(excesses[-1]), n_free, n_usable, n_effective)
        if len(labels) == 1:
            tails[labels[0]] = tails[TOTAL_LABEL]
    verdicts[-1] = _with_excess_verdict(verdicts[-1], tails[TOTAL_LABEL])

    check = PredictiveCheck(
        p_value=_frozen({c: float(p) for c, p in zip(columns, p_values, strict=True)}),
        median_difference=_frozen({c: float(m) for c, m in zip(columns, medians, strict=True)}),
        verdict=_frozen(dict(zip(columns, verdicts, strict=True))),
        excess=_frozen({c: float(e) for c, e in zip(columns, excesses, strict=True)}),
        excess_tail=_frozen(tails),
        excess_expected=math.nan
        if inapplicable
        else float(excess_reference(n_free, n_usable).mean()),
        excess_note=note,
        d_obs=_frozen({c: d_obs[:, i].copy() for i, c in enumerate(columns)}),
        d_rep=_frozen({c: d_rep[:, i].copy() for i, c in enumerate(columns)}),
        n_free=n_free,
        n_draws=n_usable,
        n_effective=n_effective,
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
) -> tuple[np.ndarray, str, np.ndarray | None]:
    """``D_obs`` per contribution label and in total, stored where the run has it.

    Then where it came from, and the total over the whole run, ``(chain, draw)``,
    if stored.
    """
    table = np.full((len(thetas), len(labels) + 1), np.nan)
    children = getattr(run, "children", {})
    scored = int(run.attrs.get(f"{ATTR_PREFIX}sbi_scored", 1)) != 0
    if scored and LOG_LIKELIHOOD_GROUP in children:
        stored = run[LOG_LIKELIHOOD_GROUP].dataset
        if all(label in stored.data_vars for label in labels):
            whole = np.zeros(1)
            for column, label in enumerate(labels):
                values = np.asarray(stored[label].values, dtype=float)
                table[:, column] = -2.0 * values[chain_index, draw_index]
                whole = whole - 2.0 * values
            table[:, -1] = table[:, :-1].sum(axis=1)
            return table, "stored", whole
    evaluations = problem.evaluate_many(thetas, executor=executor, chunk_size=chunk_size)
    for row, evaluation in enumerate(evaluations):
        if math.isnan(evaluation.log_likelihood):
            continue
        for column, label in enumerate(labels):
            table[row, column] = -2.0 * evaluation.contributions.get(label, math.nan)
        table[row, -1] = -2.0 * evaluation.log_likelihood
    return table, "evaluated", None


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
        f"{PREDICTIVE_PREFIX}excess_tail": (
            one,
            np.asarray([check.excess_tail[c] for c in columns]),
            {"description": EXCESS_TAIL_DESCRIPTION},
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
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}effective_draws": float(check.n_effective),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}excess_expected": float(check.excess_expected),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}excess_note": check.excess_note,
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}threshold": float(PREDICTIVE_P_THRESHOLD),
            f"{ATTR_PREFIX}{PREDICTIVE_PREFIX}d_obs_source": source,
        }
    )
    run[CALIBRATION_GROUP] = xarray.DataTree(result)
