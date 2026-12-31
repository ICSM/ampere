"""Model comparison across runs of the same data (**W8.6**).

A model's evidence is ``Z = p(y | M)``, the likelihood averaged over the prior.
This module turns evidences, however they were estimated, into one table, and
estimates them for runs whose engine did not:

:func:`evidence_table`
    Log-evidences, log Bayes factors and model probabilities with propagated
    errors, for any set of runs over the same data.
:func:`bridge_evidence`
    Bridge sampling: the evidence of any exact sampler's run.
:func:`savage_dickey`
    Whether the data want a parameter free: the Bayes factor of a model that is
    another with parameters held fixed, from the wider model's draws. A
    cross-check on the two routes above, not a third way to an evidence.
:func:`attach_evidence`
    Writes an estimate into a run as the engine-neutral evidence attributes.
:func:`average_predictives`
    Posterior predictives averaged over the models, weighted by the table.

:data:`EVIDENCE_METHODS` is the vocabulary of ``ampere_evidence_method``
(``results.md`` §9). Nested sampling and the bridge are the recommended routes to
an evidence and a Bayes factor. The user guide's :doc:`/compare` page says when
each estimator can be trusted.
"""

from __future__ import annotations

import dataclasses
import json
import math
import types
import warnings
from collections.abc import Mapping, Sequence
from typing import Any, cast

import numpy as np

from ampere.core.dataset import FittingProblem
from ampere.core.exceptions import ResultsError
from ampere.core.rng import generator
from ampere.core.simulate import Executor

from ._plotting import require_group
from .derived import (
    COMPONENTS,
    POSTERIOR_PREDICTIVE_GROUP,
    PREDICTIONS_GROUP,
    UNCOMPONENTED_ATTR,
    _require_same_problem,
    _stored_thetas,
    component_variable,
    uncomponented_datasets,
)
from .diagnostics import _resolve_seed, require_scored
from .emission import (
    CHAIN_DIM,
    CONSTANT_DATA_GROUP,
    DRAW_DIM,
    OBSERVED_DATA_GROUP,
    SAMPLE_STATS_GROUP,
)
from .plots import ResultsWarning
from .provenance import (
    ATTR_PREFIX,
    canonical_json,
    hash_container,
    hash_of,
    problem_fingerprint,
)

__all__ = [
    "EVIDENCE_METHODS",
    "PLANNED_EVIDENCE_METHODS",
    "BayesFactor",
    "BridgeEvidence",
    "Evidence",
    "EvidenceTable",
    "ModelAverage",
    "SavageDickey",
    "attach_evidence",
    "average_predictives",
    "bridge_evidence",
    "evidence_table",
    "harmonic_evidence",
    "savage_dickey",
]

#: The named random sub-stream (``lowering.md`` §9.2) of the bridge's proposal.
BRIDGE_STREAM = "bridge_evidence"

#: The named random sub-stream of ``average_predictives``' choice of draws.
AVERAGE_STREAM = "average_predictives"

#: Proposal draws ``bridge_evidence`` makes at most, unless told how many: each
#: costs one evaluation of the model.
MAX_PROPOSAL_DRAWS = 5000

#: A bridge error above this is itself unreliable, and warns.
BRIDGE_ERROR_WARNING = 0.3

#: Effective posterior draws in the bridge below which ``bridge_evidence`` warns:
#: the floor ``check_convergence`` uses. Measured on a curved posterior with
#: random-walk chains of several lengths and thinnings, 60 runs each: every setting
#: whose error was clearly too small (root mean square pull 1.3 to 2.0) had a median
#: of 75 or fewer, but so had a few honest ones, and run by run the size does not say
#: which errors are too small. It flags slow mixing; it is no test of the error.
MIN_BRIDGE_DRAWS = 100.0

#: The share of proposal draws with no posterior density above which
#: ``bridge_evidence`` warns: a well-placed proposal has almost none.
MAX_OUTSIDE = 0.05

#: Effective draws within the kernel's reach of the fixed value that a density
#: estimate must rest on. When a value is far enough out that only some runs
#: pass, those are the runs with a chance excess of draws there, so their
#: estimates favour the narrower model. At a floor of 10 the runs that passed were
#: high by about one stated error on average; at 40 by about a third of one.
MIN_DRAWS_NEAR_POINT = 40.0

#: The largest share of a density estimate that may come from one side of the
#: fixed value before ``savage_dickey`` warns. It is a half where the posterior is
#: smooth on the scale of the kernel, and was at most 0.65 in nine tenths of the
#: runs measured on normal posteriors, against 0.73 or more beside a cliff.
MAX_ONE_SIDED = 0.7

#: The bandwidth of the estimate at a prior's edge, in units of the draws' width times
#: ``n_eff ** -0.2``. Wider than in the interior, because a one-sided kernel has half
#: the draws and a local fit of the slope to pay for. At 2 the error was 10 to 17 per
#: cent smaller on smooth marginals and still honest, but up to two fifths of the runs
#: on a rising one drew the smoothing warning for nothing, and a cliff near the edge
#: cost twice as many stated errors (6 against 3).
EDGE_BANDWIDTH = 1.5

#: How many of its own standard errors the estimate at a prior's edge may move by when
#: the bandwidth is halved before ``savage_dickey`` warns. On smooth marginals at most
#: one run in a hundred did; beside a cliff or a very narrow spike 59 to 100 did.
MAX_EDGE_SHIFT = 3.0

#: The change of a prior's log density over one kernel width, in nats, above which
#: ``savage_dickey`` warns at that prior's edge. The estimate follows an exponential
#: exactly, but not the 1/x of a log-uniform prior that starts near zero.
MAX_PRIOR_CHANGE = 1.0

#: Largest disagreement, in nats, allowed between the two problems' densities
#: when ``savage_dickey`` checks that one is nested in the other.
NESTING_TOLERANCE = 1e-3

#: The word the nested engines write into ``ampere_evidence_method``.
NESTED_SAMPLING = "nested_sampling"

#: The values of ``ampere_evidence_method`` and what each says about the number
#: beside it. This is the one place in the code the vocabulary is defined.
EVIDENCE_METHODS: Mapping[str, str] = types.MappingProxyType(
    {
        NESTED_SAMPLING: "the nested engines' own estimate",
        "bridge": "bridge sampling from stored posterior draws (bridge_evidence)",
        "savage_dickey": "a wider model's evidence times a Savage-Dickey density ratio",
        "harmonic": "the learnt harmonic mean (reserved: not implemented in this version)",
    }
)

#: Methods later work will write, named now so that nothing else takes the words.
PLANNED_EVIDENCE_METHODS: Mapping[str, str] = types.MappingProxyType(
    {
        "importance_sampling": "an amortised posterior as proposal against the likelihood",
        "enfr": "a learned evidence estimator, with its validation recorded",
    }
)


@dataclasses.dataclass(frozen=True)
class Evidence:
    """One model's log-evidence, with what is needed to compare it safely.

    Attributes
    ----------
    log_evidence, log_evidence_err
        The natural logarithm of the evidence and its one-sigma error.
    method
        How it was estimated: one of :data:`EVIDENCE_METHODS`.
    data_hash, data_hashes
        The run's ``ampere_data_hash``, and the hash of each dataset by label.
    problem_hash
        The run's ``ampere_problem_hash``, which identifies the model.
    approximate_solvers
        The approximate GP solvers that evaluated the likelihood behind the
        number, by dataset or joint noise group label: what the run's
        ``ampere_likelihoods`` or ``ampere_joint_noise`` records of each. Read
        by :meth:`from_run`, :func:`bridge_evidence` and
        :meth:`SavageDickey.evidence`, and what :func:`evidence_table` marks. An
        ``Evidence`` constructed by hand has no run to read, so it is empty and
        stays unmarked unless given.
    """

    log_evidence: float
    log_evidence_err: float
    method: str
    data_hash: str
    data_hashes: Mapping[str, str]
    problem_hash: str
    approximate_solvers: Mapping[str, Mapping[str, Any]] = dataclasses.field(
        default_factory=lambda: types.MappingProxyType({}), kw_only=True
    )

    @classmethod
    def from_run(cls, run: Any, *, name: str = "this run") -> Evidence:
        """Read the evidence attributes off a run, refusing one that has none.

        *name* is what the refusal calls the run.
        """
        attrs = getattr(run, "attrs", {})
        keys = [f"{ATTR_PREFIX}{key}" for key in _TRIPLE]
        missing = [key for key in keys if key not in attrs]
        if missing:
            raise ResultsError(
                f"{name} carries no evidence (missing {', '.join(missing)}). Fit it with a nested "
                f"engine (DynestyEngine, NautilusEngine, UltranestEngine), or estimate the "
                f"evidence from its draws with ampere.results.bridge_evidence(run, problem) and "
                f"pass that instead of the run."
            )
        value, error = float(attrs[keys[0]]), float(attrs[keys[1]])
        if not (math.isfinite(value) and math.isfinite(error) and error >= 0.0):
            raise ResultsError(
                f"{name} records a log-evidence of {value} +/- {error}, which cannot be compared."
            )
        return cls(
            value,
            error,
            str(attrs[keys[2]]),
            **_identity(run, name),
            approximate_solvers=_approximate_solvers(run),
        )


_TRIPLE = ("log_evidence", "log_evidence_err", "evidence_method")

#: Where ``attach_evidence`` keeps the triple it replaces.
_PREVIOUS = (
    "evidence_previous_log_evidence",
    "evidence_previous_log_evidence_err",
    "evidence_previous_method",
)

#: What :class:`~ampere.inference.BlackjaxEngine` records about MCLMC's draws: false
#: where no Metropolis step corrects the integrator's error.
_ADJUSTED = f"{ATTR_PREFIX}blackjax_adjusted"


def _identity(run: Any, name: str = "this run") -> dict[str, Any]:
    """The hashes of the data and the problem a run was over."""
    attrs = getattr(run, "attrs", {})
    keys = ("data_hash", "data_hashes", "problem_hash")
    missing = [ATTR_PREFIX + key for key in keys if ATTR_PREFIX + key not in attrs]
    if missing:
        raise ResultsError(
            f"{name} carries no ampere provenance (missing {', '.join(missing)}), so there is no "
            f"way to check which data it was fitted to."
        )
    return {
        "data_hash": str(attrs[f"{ATTR_PREFIX}data_hash"]),
        "data_hashes": types.MappingProxyType(json.loads(attrs[f"{ATTR_PREFIX}data_hashes"])),
        "problem_hash": str(attrs[f"{ATTR_PREFIX}problem_hash"]),
    }


def _data_difference(first: Mapping[str, str], second: Mapping[str, str]) -> str:
    """Which datasets two runs disagree about, in words."""
    labels = sorted(set(first) | set(second))
    changed = [label for label in labels if first.get(label) != second.get(label)]
    return "differing dataset(s): " + ", ".join(
        repr(label) if label in first and label in second else f"{label!r} (in only one of the two)"
        for label in changed
    )


def attach_evidence(run: Any, evidence: Evidence, *, overwrite: bool = False) -> Any:
    """Write *evidence* into *run*'s attributes, and return the run.

    The run then carries ``ampere_log_evidence``, ``ampere_log_evidence_err`` and
    ``ampere_evidence_method`` as a nested engine's does, and keeps them through
    :func:`~ampere.results.to_netcdf`. ``ampere_evidence_source`` says that this
    function wrote them; a run without it has its engine's own.

    With *overwrite*, the evidence being replaced is kept as
    ``ampere_evidence_previous_log_evidence``,
    ``ampere_evidence_previous_log_evidence_err`` and
    ``ampere_evidence_previous_method``. Only the last one is: replacing twice
    loses the first.

    Refused if the estimate is for another problem, if its method is not one of
    :data:`EVIDENCE_METHODS` or :data:`PLANNED_EVIDENCE_METHODS`, or if the run
    already has an evidence and *overwrite* is false.
    """
    known = [*EVIDENCE_METHODS, *PLANNED_EVIDENCE_METHODS]
    if evidence.method not in known:
        raise ResultsError(
            f"{evidence.method!r} is not an evidence method ampere knows, so it cannot be written "
            f"into a run; the methods are {', '.join(known)}."
        )
    if _identity(run)["problem_hash"] != evidence.problem_hash:
        raise ResultsError(
            "this evidence was estimated for a different problem from the run's "
            "(their problem hashes differ), so it cannot be attached to it."
        )
    if f"{ATTR_PREFIX}log_evidence" in run.attrs and not overwrite:
        raise ResultsError(
            f"this run already carries an evidence "
            f"({run.attrs.get(f'{ATTR_PREFIX}evidence_method')!r}); pass overwrite=True to "
            f"replace it."
        )
    for key, kept in zip(_TRIPLE, _PREVIOUS, strict=True):
        if f"{ATTR_PREFIX}{key}" in run.attrs:
            run.attrs[f"{ATTR_PREFIX}{kept}"] = run.attrs[f"{ATTR_PREFIX}{key}"]
    values = (float(evidence.log_evidence), float(evidence.log_evidence_err), evidence.method)
    run.attrs.update({f"{ATTR_PREFIX}{k}": v for k, v in zip(_TRIPLE, values, strict=True)})
    run.attrs[f"{ATTR_PREFIX}evidence_source"] = "ampere.results.attach_evidence"
    return run


@dataclasses.dataclass(frozen=True)
class BayesFactor:
    """``ln(Z_numerator / Z_denominator)`` and its one-sigma error."""

    numerator: str
    denominator: str
    log_bayes_factor: float
    log_bayes_factor_err: float


@dataclasses.dataclass(frozen=True)
class EvidenceTable:
    """Evidences of several models of the same data; see :func:`evidence_table`.

    ``print(table)`` gives a reStructuredText table, which can be pasted into a
    page as it stands. An asterisk on a method marks an evidence computed with an
    approximate GP solver, and a line below the table names the solver.

    Attributes
    ----------
    evidences
        Each model's :class:`Evidence`, by name.
    reference
        The model the printed Bayes factors are relative to.
    prior_probabilities
        The models' prior probabilities, summing to one.
    probabilities, probability_errors
        The posterior model probabilities, and their first-order errors from
        those of the evidences. The evidences' errors are taken as independent.
        That counts an error twice for a row derived from another one
        (:meth:`SavageDickey.evidence`), and leaves out what a bridge row and a
        Savage-Dickey row built from the same draws have in common.
    data_hash
        The data hash every run shares.
    approximate_solvers
        The approximate GP solvers that evaluated a model's likelihood, by model
        name. A model whose run records none is absent.
    """

    evidences: Mapping[str, Evidence]
    reference: str
    prior_probabilities: Mapping[str, float]
    probabilities: Mapping[str, float]
    probability_errors: Mapping[str, float]
    data_hash: str
    approximate_solvers: Mapping[str, tuple[str, ...]] = dataclasses.field(
        default_factory=lambda: types.MappingProxyType({})
    )

    @property
    def notes(self) -> Mapping[str, str]:
        """What to know about a model's evidence, by model name; empty if nothing.

        ``print(table)`` marks the method of each of these models with an
        asterisk, and explains it in one line below the table.
        """
        return types.MappingProxyType(
            {name: _approximate_note(names) for name, names in self.approximate_solvers.items()}
        )

    def bayes_factor(self, numerator: str, denominator: str | None = None) -> BayesFactor:
        """The log Bayes factor of one model over another (by default the reference).

        The two errors are added in quadrature. That overstates the error when
        one of the evidences was built from the other, as
        :meth:`SavageDickey.evidence` does; the :class:`SavageDickey` result has
        the direct one.
        """
        denominator = self.reference if denominator is None else denominator
        for name in (numerator, denominator):
            if name not in self.evidences:
                raise ResultsError(
                    f"this table has no model {name!r}; it has {list(self.evidences)}."
                )
        above, below = self.evidences[numerator], self.evidences[denominator]
        error = math.hypot(above.log_evidence_err, below.log_evidence_err)
        return BayesFactor(
            numerator,
            denominator,
            above.log_evidence - below.log_evidence,
            0.0 if numerator == denominator else error,
        )

    def __str__(self) -> str:
        header = ("model", "ln Z", "error", "method", "ln BF", "error", "probability")
        rows = [header]
        for name, evidence in self.evidences.items():
            factor = self.bayes_factor(name)
            rows.append(
                (
                    name,
                    f"{evidence.log_evidence:.3f}",
                    f"{evidence.log_evidence_err:.3f}",
                    evidence.method + ("*" if name in self.approximate_solvers else ""),
                    f"{factor.log_bayes_factor:+.3f}",
                    f"{factor.log_bayes_factor_err:.3f}",
                    f"{self.probabilities[name]:.3g} +/- {self.probability_errors[name]:.1g}",
                )
            )
        widths = [max(len(row[i]) for row in rows) for i in range(len(header))]
        rule = "  ".join("=" * width for width in widths)
        lines = ["  ".join(c.ljust(w) for c, w in zip(r, widths, strict=True)) for r in rows]
        text = [rule, lines[0], rule, *lines[1:], rule]
        if self.approximate_solvers:
            used = sorted({s for names in self.approximate_solvers.values() for s in names})
            # The blank line is what keeps the whole a valid reStructuredText table.
            text += ["", f"* {_approximate_note(used)}"]
        return "\n".join(line.rstrip() for line in text)


def _approximate_note(solvers: Sequence[str]) -> str:
    return (
        f"likelihood evaluated with an approximate GP solver ({', '.join(solvers)}): ln Z is the "
        f"approximation's."
    )


def _approximate_solvers(run: Any) -> Mapping[str, Mapping[str, Any]]:
    """The approximate solvers a run's likelihood was evaluated with, by dataset or group.

    Each solver class declares whether it is exact (``GPSolver.EXACT``), and
    ``ampere_likelihoods`` records that with the solver's name and settings, as
    ``ampere_joint_noise`` does for a joint noise group's.
    ``ampere_solver_config`` holds the datasets' settings alone.
    """
    attrs = getattr(run, "attrs", {})
    likelihoods = json.loads(attrs.get(f"{ATTR_PREFIX}likelihoods", "{}"))
    # A group's label is never a dataset's: the collection refuses that.
    likelihoods |= json.loads(attrs.get(f"{ATTR_PREFIX}joint_noise", "{}"))
    solvers = {label: described.get("solver") for label, described in likelihoods.items()}
    return types.MappingProxyType(
        {
            label: solver
            for label, solver in solvers.items()
            if solver is not None and not solver.get("exact", True)
        }
    )


def _unrecorded_groups(run: Any) -> tuple[str, ...]:
    """The joint noise groups of a run written before their solver was recorded.

    A group's term stands in the ``log_likelihood`` group under its own label,
    which is how such a run is told from one with no group.
    """
    attrs = getattr(run, "attrs", {})
    labels = attrs.get(f"{ATTR_PREFIX}dataset_labels")
    if labels is None or f"{ATTR_PREFIX}joint_noise" in attrs or "log_likelihood" not in run:
        return ()
    terms = {str(name) for name in run["log_likelihood"].data_vars}
    return tuple(sorted(terms - set(json.loads(labels))))


def _warn_unrecorded_solver(groups: Sequence[str], what: str) -> None:
    """Say that *what* cannot be marked, the solver of *groups* never having been recorded."""
    if not groups:
        return
    warnings.warn(
        f"ampere: the solver of joint noise group(s) {', '.join(map(repr, groups))} was not "
        f"recorded (the run was written before ampere recorded it), so whether it is exact is "
        f"unknown and {what} is not marked either way. Refit to record it, or check the solver "
        f"by hand: DenseGP and QuasisepGP are exact and need no mark.",
        ResultsWarning,
        stacklevel=3,
    )


def _solver_names(used: Mapping[str, Mapping[str, Any]]) -> tuple[str, ...]:
    return tuple(sorted({solver["name"] for solver in used.values()}))


def _warn_approximate_likelihood(used: Mapping[str, Mapping[str, Any]], what: str) -> None:
    """Say that *what* is being computed for an approximate likelihood.

    Not :func:`_require_exact`'s concern, which is whether the *draws* are from
    the posterior: a sampler can draw exactly from the posterior that an
    approximate GP solver defines.
    """
    if not used:
        return
    warnings.warn(
        f"ampere: this run's likelihood was evaluated with an approximate GP solver "
        f"({', '.join(_solver_names(used))}), so {what} is the approximation's, and comparing it "
        f"with a model fitted with an exact or a different solver compares the approximation. "
        f"Refit with an exact solver (DenseGP, QuasisepGP), or compare only models that use the "
        f"same approximation.",
        ResultsWarning,
        stacklevel=3,
    )


def evidence_table(
    runs: Mapping[str, Any],
    *,
    reference: str | None = None,
    prior_probabilities: Mapping[str, float] | None = None,
) -> EvidenceTable:
    """Compare models of the same data by their evidences.

    Parameters
    ----------
    runs
        Each model's name, and either a run carrying the evidence attributes or
        an :class:`Evidence` (what :func:`bridge_evidence` and
        :meth:`SavageDickey.evidence` return). The two can be mixed.
    reference
        The model Bayes factors are printed relative to; by default the one
        with the largest evidence.
    prior_probabilities
        A positive prior weight for every model (normalised here); equal by
        default.

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If a run carries no evidence, or the runs' data hashes differ: evidences
        of different data are not comparable. Any difference counts, including a
        mask, an uncertainty or a dataset's label.

    Warns
    -----
    ampere.results.ResultsWarning
        If a method is not in :data:`EVIDENCE_METHODS`, or if two entries are
        the same problem, whose shared model then counts twice in the
        probabilities (the Bayes factors are unaffected); or if a run's
        likelihood was evaluated with an approximate GP solver, whose evidence is
        the approximation's, unless every model used the same one with the same
        settings. Such a model is marked in the printed table and in
        :attr:`EvidenceTable.notes` either way. The solver is read from the run,
        whether its engine or :func:`attach_evidence` wrote the evidence, or
        from :attr:`Evidence.approximate_solvers`; an :class:`Evidence`
        constructed by hand does not say which solver it rests on, and is not
        marked.
    """
    if not runs:
        raise ResultsError("an evidence table needs at least one run.")
    evidences = {
        str(name): entry
        if isinstance(entry, Evidence)
        else Evidence.from_run(entry, name=f"run {str(name)!r}")
        for name, entry in runs.items()
    }
    _warn_unrecorded_solver(
        [
            f"{name}: {group}"
            for name, entry in runs.items()
            if not isinstance(entry, Evidence)
            for group in _unrecorded_groups(entry)
        ],
        "the table",
    )
    names = list(evidences)
    first = evidences[names[0]]
    known = {**EVIDENCE_METHODS, **PLANNED_EVIDENCE_METHODS}
    problems: dict[str, str] = {}
    for name, evidence in evidences.items():
        if evidence.data_hash != first.data_hash:
            raise ResultsError(
                f"runs {names[0]!r} and {name!r} were fitted to different data, so their "
                f"evidences cannot be compared; "
                f"{_data_difference(first.data_hashes, evidence.data_hashes)}. Fit every model to "
                f"the same datasets, with the same masks, uncertainties and labels."
            )
        if evidence.method not in known:
            warnings.warn(
                f"run {name!r} records an evidence method ampere does not know "
                f"({evidence.method!r}); its error is taken at face value.",
                ResultsWarning,
                stacklevel=2,
            )
        if evidence.problem_hash in problems:
            warnings.warn(
                f"runs {problems[evidence.problem_hash]!r} and {name!r} are over the same "
                f"problem, so the table's probabilities count that model twice. Keep one of them "
                f"if you mean to use the probabilities.",
                ResultsWarning,
                stacklevel=2,
            )
        problems.setdefault(evidence.problem_hash, name)
    solvers = {name: evidence.approximate_solvers for name, evidence in evidences.items()}
    approximate = {name: _solver_names(used) for name, used in solvers.items() if used}
    if approximate and any(used != solvers[names[0]] for used in solvers.values()):
        listed = ", ".join(f"{name!r} ({', '.join(used)})" for name, used in approximate.items())
        warnings.warn(
            f"ampere's evidence table: the likelihood of {listed} was evaluated with an "
            f"approximate GP solver, so ln Z is the approximation's and its Bayes factors mix the "
            f"models' difference with the solver's. Refit with an exact solver (DenseGP, "
            f"QuasisepGP), or compare only models that use the same approximation.",
            ResultsWarning,
            stacklevel=2,
        )
    if reference is None:
        reference = max(names, key=lambda name: evidences[name].log_evidence)
    elif reference not in evidences:
        raise ResultsError(f"reference {reference!r} is not one of the runs {names}.")

    prior = _normalised_prior(names, prior_probabilities)
    log_z = np.array([evidences[name].log_evidence for name in names])
    errors = np.array([evidences[name].log_evidence_err for name in names])
    log_weight = log_z + np.log(prior)
    weight = np.exp(log_weight - log_weight.max())
    weight = weight / weight.sum()
    # d p_i = p_i (d ln Z_i - sum_j p_j d ln Z_j)
    gradient = weight[:, None] * (np.eye(len(names)) - weight[None, :])
    spread = np.sqrt(np.square(gradient) @ np.square(errors))
    return EvidenceTable(
        evidences=types.MappingProxyType(evidences),
        reference=reference,
        prior_probabilities=_by_name(names, prior),
        probabilities=_by_name(names, weight),
        probability_errors=_by_name(names, spread),
        data_hash=first.data_hash,
        approximate_solvers=types.MappingProxyType(approximate),
    )


def _by_name(names: list[str], values: np.ndarray) -> Mapping[str, float]:
    return types.MappingProxyType(
        {name: float(value) for name, value in zip(names, values, strict=True)}
    )


def _normalised_prior(names: list[str], given: Mapping[str, float] | None) -> np.ndarray:
    if given is None:
        return np.full(len(names), 1.0 / len(names))
    if set(given) != set(names):
        raise ResultsError(
            f"prior_probabilities names {sorted(given)} and the runs are {sorted(names)}; give "
            f"one for each."
        )
    prior = np.array([float(given[name]) for name in names])
    if not (np.all(np.isfinite(prior)) and np.all(prior > 0.0)):
        raise ResultsError("prior_probabilities must all be positive and finite.")
    return prior / prior.sum()


# ---------------------------------------------------------------------------
# Bridge sampling
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class BridgeEvidence(Evidence):
    """An :class:`Evidence` from :func:`bridge_evidence`, and how it was reached.

    Attributes
    ----------
    n_posterior, n_effective
        Posterior draws in the bridge (the half not used to fit the proposal),
        and how many independent draws they are worth.
    n_proposal
        Draws from the proposal, each of which cost one model evaluation.
    n_outside
        How many of those had zero posterior density, a failed evaluation
        included.
    iterations
        Iterations to the fixed point.
    """

    n_posterior: int
    n_effective: float
    n_proposal: int
    n_outside: int
    iterations: int


def bridge_evidence(
    run: Any,
    problem: FittingProblem,
    *,
    proposal_draws: int | None = None,
    rng: np.random.Generator | None = None,
    executor: Executor | None = None,
    chunk_size: int | None = None,
) -> BridgeEvidence:
    r"""The evidence of an exact sampler's run, by bridge sampling.

    The estimator is the iterative optimal bridge of Meng and Wong (1996)
    between the posterior and a normal proposal, applied to one model at a time;
    two models are then compared through :func:`evidence_table`. A direct bridge
    between two models' posteriors would need them to share a parameter space
    and to overlap in it, which models worth comparing usually do not.

    Everything happens in the unconstrained coordinates, where the target is
    :math:`q(y) = p(\theta)\,L(\theta)\,|d\theta/dy|`. The first half of every
    chain fixes the mean and covariance of the normal proposal :math:`g`; the
    second half supplies the posterior draws. With :math:`l = q/g`,
    :math:`s_1 = n_\mathrm{eff}/(n_\mathrm{eff} + N_2)` and
    :math:`s_2 = 1 - s_1`, the evidence is the fixed point of

    .. math::

        Z \leftarrow \frac{\frac{1}{N_2}\sum_{g} l / (s_1 l + s_2 Z)}
                          {\frac{1}{N_1}\sum_{\mathrm{post}} 1 / (s_1 l + s_2 Z)}.

    The error is the relative root mean square error of Frühwirth-Schnatter
    (2004), the two averages' Monte Carlo variances added, with the posterior
    one divided by the effective number of draws. It cannot know about a mode
    the sampler never found, nor a tail that slowly mixing chains did not reach:
    on such chains it is too small. Fewer than :data:`MIN_BRIDGE_DRAWS`
    effective draws bring a warning, as a sign of slow mixing. No warning is not a
    certificate, because chains that missed a region look better mixed than they
    are. Check convergence first.

    Parameters
    ----------
    run
        A run holding draws from the posterior, with the stored ``log_prior`` and
        ``log_likelihood`` of each (``sample_stats``).
    problem
        The problem the run was over (checked by its hash). Its ``log_prob`` is
        evaluated at each proposal draw, and nowhere else.
    proposal_draws
        How many; by default as many as there are posterior draws in the bridge,
        and at most :data:`MAX_PROPOSAL_DRAWS`.
    rng
        Generator for the proposal; by default the problem's own
        ``"bridge_evidence"`` sub-stream.
    executor, chunk_size
        Passed to :meth:`~ampere.core.dataset.FittingProblem.evaluate_many`.

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If the problem is not the run's; if the run's draws are from an
        approximation (``ampere_approximation``) or were stored unscored; or if
        they are too few, or too degenerate, to fit the proposal to.

    Warns
    -----
    ampere.results.ResultsWarning
        If the run's likelihood was evaluated with an approximate GP solver
        (the draws may be exact samples of that posterior: this is about the
        likelihood, not ``ampere_approximation``), and the result carries the
        solver in :attr:`Evidence.approximate_solvers`; if the error
        exceeds :data:`BRIDGE_ERROR_WARNING`, where the
        first-order formula is no longer to be trusted; if the posterior draws in
        the bridge are worth fewer than :data:`MIN_BRIDGE_DRAWS` independent ones;
        if more than
        :data:`MAX_OUTSIDE` of the proposal draws have no posterior density; or if
        the run's draws are from an unadjusted sampler (MCLMC).
    """
    from scipy.special import logsumexp

    _require_same_problem(run, problem)
    _require_exact(run, "bridge sampling")
    approximate = _approximate_solvers(run)
    _warn_approximate_likelihood(approximate, "the bridge's ln Z")
    _warn_unrecorded_solver(_unrecorded_groups(run), "the bridge's ln Z")
    log_q = _stored_log_density(run, "bridge sampling")
    theta, _ = _stored_thetas(run, problem, 1)
    y, log_jacobian = _unconstrained(problem, theta)
    log_q = log_q + log_jacobian

    chains, draws, size = y.shape
    half = draws // 2
    fitted = y[:, :half].reshape(-1, size)
    y1, log_q1 = y[:, half:], log_q[:, half:]
    distinct = len(np.unique(fitted, axis=0))
    if distinct < 10 * size or draws - half < 4:
        raise ResultsError(
            f"bridge sampling fits a normal proposal to the first half of each chain, and "
            f"{distinct} distinct draw(s) are too few for {size} free parameter(s). Run the "
            f"sampler for longer."
        )
    mean = fitted.mean(axis=0)
    try:
        root = np.linalg.cholesky(np.atleast_2d(np.cov(fitted, rowvar=False)))
    except np.linalg.LinAlgError:
        raise ResultsError(
            "the covariance of this run's draws is singular, so there is no normal proposal to "
            "bridge from: two parameters are exactly degenerate, or one never moved."
        ) from None

    n1 = chains * (draws - half)
    n2 = min(n1, MAX_PROPOSAL_DRAWS) if proposal_draws is None else int(proposal_draws)
    if n2 < 2:
        raise ResultsError(f"bridge sampling needs at least two proposal draws, got {n2}.")
    stream = problem.rng(BRIDGE_STREAM) if rng is None else rng
    y2 = mean + stream.standard_normal((n2, size)) @ root.T
    log_q2 = _log_density_at(problem, y2, executor, chunk_size)
    if not np.any(np.isfinite(log_q2)):
        raise ResultsError(
            "no proposal draw has a finite posterior density, so the bridge has nothing to stand "
            "on. problem.failure_summary() says whether the model failed there."
        )

    l1 = log_q1 - _log_normal(y1, mean, root)
    l2 = log_q2 - _log_normal(y2, mean, root)
    n_effective = _effective_size(l1, y1)
    log_s1 = math.log(n_effective / (n_effective + n2))
    log_s2 = math.log(n2 / (n_effective + n2))

    def terms(log_z: float) -> tuple[np.ndarray, np.ndarray]:
        above = l2 - np.logaddexp(log_s1 + l2, log_s2 + log_z)
        below = -np.logaddexp(log_s1 + l1, log_s2 + log_z)
        return above, below

    log_z = float(np.median(l1))
    for iteration in range(1, 1001):
        above, below = terms(log_z)
        updated = float(logsumexp(above) - math.log(n2) - logsumexp(below) + math.log(n1))
        moved, log_z = abs(updated - log_z), updated
        if moved < 1e-9:
            break
    else:
        raise ResultsError(
            "the bridge's iteration did not converge: the proposal and the posterior hardly "
            "overlap. The posterior is far from normal in the unconstrained coordinates; use a "
            "nested engine for this problem."
        )

    above, below = terms(log_z)
    f1, f2 = np.exp(above - above.max()), np.exp(below - below.max())
    error = math.sqrt(
        float(np.var(f1) / np.mean(f1) ** 2) / n2
        + float(np.var(f2) / np.mean(f2) ** 2) / _effective_size(f2, y1)
    )
    n_outside = int(np.sum(~np.isfinite(log_q2)))
    if n_outside > MAX_OUTSIDE * n2:
        warnings.warn(
            f"ampere's bridge: {n_outside} of {n2} proposal draws have no posterior density. If "
            f"the model failed there, the evidence leaves that region out and is too low: "
            f"problem.failure_summary() says whether it did. Otherwise the posterior has a hard "
            f"edge the prior's bounds do not declare; check the result against a nested engine.",
            ResultsWarning,
            stacklevel=2,
        )
    if n_effective < MIN_BRIDGE_DRAWS:
        warnings.warn(
            f"ampere's bridge: its {n1} posterior draws are worth only {n_effective:.0f} "
            f"independent ones (fewer than {MIN_BRIDGE_DRAWS:.0f}), so the chains mix slowly, may "
            f"have missed part of the posterior, and the stated error may be too small. Run the "
            f"sampler for longer or thin less aggressively, and check convergence "
            f"(ampere.results.check_convergence).",
            ResultsWarning,
            stacklevel=2,
        )
    if error > BRIDGE_ERROR_WARNING:
        warnings.warn(
            f"the bridge's error is {error:.2f} in ln Z, too large for its own formula to be "
            f"trusted. Run the sampler for longer, raise proposal_draws, or use a nested engine.",
            ResultsWarning,
            stacklevel=2,
        )
    return BridgeEvidence(
        log_evidence=log_z,
        log_evidence_err=error,
        method="bridge",
        **_identity(run),
        approximate_solvers=approximate,
        n_posterior=n1,
        n_effective=n_effective,
        n_proposal=n2,
        n_outside=n_outside,
        iterations=iteration,
    )


def harmonic_evidence(run: Any, problem: FittingProblem) -> Evidence:
    """The learnt harmonic-mean estimator: named here, and not implemented.

    It is later work: a ``compare`` extra wrapping the ``harmonic`` package, which
    this version does not provide. Always raises
    :class:`~ampere.core.exceptions.ResultsError`; use :func:`bridge_evidence`.
    """
    raise ResultsError(
        "the learnt harmonic mean is later work, for a 'compare' extra that this version of "
        "ampere does not provide. ampere.results.bridge_evidence(run, problem) estimates the "
        "evidence from the same stored draws. To use a 'harmonic' package you have installed "
        "yourself, see 'The learnt harmonic mean' on the documentation's 'Comparing models' page."
    )


def _require_exact(run: Any, what: str) -> None:
    """Refuse a run whose draws are an approximation's; warn if they are unadjusted."""
    approximation = str(run.attrs.get(f"{ATTR_PREFIX}approximation", "none"))
    if approximation != "none":
        raise ResultsError(
            f"{what} needs draws from the posterior itself, and this run's are from an "
            f"approximation to it ({ATTR_PREFIX}approximation = {approximation!r}). Fit the "
            f"problem with an exact sampler (emcee, zeus, NUTS or a nested engine)."
        )
    if not run.attrs.get(_ADJUSTED, True):
        warnings.warn(
            f"ampere: {what} takes this run's draws as exact, and they are from an unadjusted "
            f"sampler ({_ADJUSTED} = 0, as MCLMC's are), whose small step-size bias the error does "
            f"not cover. Check the result against a run from NUTS, emcee or a nested engine.",
            ResultsWarning,
            stacklevel=3,
        )


def _stored_log_density(run: Any, what: str) -> np.ndarray:
    """``log_prior + log_likelihood`` of every stored draw, ``(chain, draw)``."""
    require_scored(run, what)
    children = getattr(run, "children", {})
    stats = run[SAMPLE_STATS_GROUP].dataset if SAMPLE_STATS_GROUP in children else {}
    missing = [name for name in ("log_prior", "log_likelihood") if name not in stats]
    if missing:
        raise ResultsError(
            f"{what} needs each stored draw's log-prior and log-likelihood, and this run's "
            f"{SAMPLE_STATS_GROUP!r} group lacks {', '.join(missing)}. Every engine stores both; "
            f"for draws made elsewhere, build the run with ampere.results.emit(problem, draws, "
            f"[problem.evaluate(theta) for theta in draws])."
        )
    total = sum(np.asarray(stats[k].values, dtype=float) for k in ("log_prior", "log_likelihood"))
    bad = int(np.sum(~np.isfinite(total)))
    if bad:
        raise ResultsError(
            f"{what}: {bad} stored draw(s) have no finite log-density, so they are not draws from "
            f"the posterior. They are normally walkers that never left their starting point; "
            f"discard more burn-in, or start from the optimiser."
        )
    return np.asarray(total)


def _unconstrained(problem: FittingProblem, theta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Free vectors (last axis) in the unconstrained coordinates, and ``ln |dtheta/dy|``."""
    y = np.empty_like(theta)
    for name in problem.parameters.free_names:
        where = problem.parameters.free_slice(name)
        bijection = problem.parameters[name].unconstraining_bijection()
        with np.errstate(divide="ignore", invalid="ignore"):
            y[..., where] = bijection.unconstrain(theta[..., where])
        if not np.all(np.isfinite(y[..., where])):
            raise ResultsError(
                f"some draws of {name!r} lie exactly on the edge of its prior's support, where "
                f"the unconstrained coordinate is infinite. The data push it against the bound; "
                f"widen the prior, or use a nested engine for the evidence."
            )
    return y, _log_jacobian(problem, y)


def _log_jacobian(problem: FittingProblem, y: np.ndarray) -> np.ndarray:
    """``ln |dtheta/dy|`` of the unconstraining map at *y* (last axis)."""
    total = np.zeros(y.shape[:-1])
    for name in problem.parameters.free_names:
        where = problem.parameters.free_slice(name)
        bijection = problem.parameters[name].unconstraining_bijection()
        total += np.sum(bijection.log_abs_det_jacobian(y[..., where]), axis=-1)
    return total


def _log_density_at(
    problem: FittingProblem, y: np.ndarray, executor: Executor | None, chunk_size: int | None
) -> np.ndarray:
    """The unconstrained posterior density at each row of *y*, ``-inf`` where it is zero."""
    theta = np.stack([problem.constrain(row) for row in y])
    evaluations = problem.evaluate_many(theta, executor=executor, chunk_size=chunk_size)
    total = np.array([evaluation.log_prob for evaluation in evaluations])
    total = total + _log_jacobian(problem, y)
    return np.where(np.isfinite(total), total, -np.inf)


def _log_normal(y: np.ndarray, mean: np.ndarray, root: np.ndarray) -> np.ndarray:
    """The log density of ``N(mean, root root^T)`` over the last axis of *y*."""
    from scipy.linalg import solve_triangular

    flat = (y - mean).reshape(-1, mean.size)
    z = cast("np.ndarray", solve_triangular(root, flat.T, lower=True))
    constant = 0.5 * mean.size * math.log(2.0 * math.pi) + float(np.log(np.diag(root)).sum())
    return (-0.5 * np.sum(z**2, axis=0) - constant).reshape(y.shape[:-1])


def _effective_size(series: np.ndarray, points: np.ndarray) -> float:
    """How many independent draws the mean of *series* ``(chain, draw)`` rests on.

    ArviZ's autocorrelation estimate, capped by the Kish size of the repeated
    *points*. The cap is what counts for a nested engine, whose equal-weight
    draws are a shuffled resampling of fewer weighted ones: they look
    independent to an autocorrelation and are not.
    """
    import arviz

    _, counts = np.unique(points.reshape(-1, points.shape[-1]), axis=0, return_counts=True)
    kish = series.size**2 / float(np.sum(np.square(counts, dtype=float)))
    if np.ptp(series) == 0.0:
        return kish
    autocorrelated = float(cast("float", arviz.ess(series, method="mean")))
    if not math.isfinite(autocorrelated):
        raise ResultsError(
            "these chains are too short for an effective sample size, so an error cannot be "
            "estimated. Run the sampler for longer."
        )
    return max(1.0, min(kish, autocorrelated, float(series.size)))


# ---------------------------------------------------------------------------
# Savage-Dickey
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class SavageDickey:
    """The result of :func:`savage_dickey`.

    Attributes
    ----------
    log_bayes_factor, log_bayes_factor_err
        ``ln(Z_narrow / Z_wide)`` and its error: positive favours holding the
        parameters fixed.
    fixed
        The parameters the narrower model fixes, and their values.
    log_posterior_density, log_prior_density
        The two log densities whose difference is the Bayes factor, at the
        fixed values and in the parameters' own coordinates.
    sampling_err, smoothing_err
        The two parts of the error, added in quadrature: Monte Carlo noise, and
        the size of the smoothing correction. The second estimates a bias and
        does not bound it.
    n_effective
        How many effective draws lie within the kernel's reach of the point.
    wide_problem_hash, narrow_problem_hash, data_hash, data_hashes
        What was compared.
    approximate_solvers
        The approximate GP solvers of the run the ratio was computed from, by
        dataset or group label, as in :attr:`Evidence.approximate_solvers`.
    """

    log_bayes_factor: float
    log_bayes_factor_err: float
    fixed: Mapping[str, Any]
    log_posterior_density: float
    log_prior_density: float
    sampling_err: float
    smoothing_err: float
    n_effective: float
    wide_problem_hash: str
    narrow_problem_hash: str
    data_hash: str
    data_hashes: Mapping[str, str]
    approximate_solvers: Mapping[str, Mapping[str, Any]] = dataclasses.field(
        default_factory=lambda: types.MappingProxyType({})
    )

    def evidence(self, wide: Any) -> Evidence:
        """The narrower model's evidence, given the wider one's.

        *wide* is the wider model's run, carrying an evidence, or an
        :class:`Evidence` of it. The result enters :func:`evidence_table`, as a
        cross-check: estimate the narrower model's evidence itself, by a nested
        engine or :func:`bridge_evidence`, for the number to quote.
        """
        known = wide if isinstance(wide, Evidence) else Evidence.from_run(wide, name="the wide run")
        if known.problem_hash != self.wide_problem_hash:
            raise ResultsError(
                "that evidence is not the wider model's: its problem hash differs from the one "
                "this Savage-Dickey ratio was computed over."
            )
        return Evidence(
            known.log_evidence + self.log_bayes_factor,
            math.hypot(known.log_evidence_err, self.log_bayes_factor_err),
            "savage_dickey",
            self.data_hash,
            self.data_hashes,
            self.narrow_problem_hash,
            approximate_solvers=types.MappingProxyType(
                {**known.approximate_solvers, **self.approximate_solvers}
            ),
        )


def savage_dickey(
    run: Any,
    problem: FittingProblem,
    narrow: FittingProblem,
    *,
    at: Mapping[str, Any] | None = None,
) -> SavageDickey:
    r"""The Bayes factor of a model nested in the one that was fitted.

    If the narrower model is the wider with parameters :math:`\phi` held at
    :math:`\phi_0`, and everything else the same, then

    .. math::

        \frac{Z_\mathrm{narrow}}{Z_\mathrm{wide}}
            = \frac{p(\phi_0 \mid y, \mathrm{wide})}{\pi(\phi_0 \mid \mathrm{wide})},

    the marginal posterior density of the wider model over its prior density at
    that point. Only the wider model has to be sampled.

    **This is not the recommended route to an evidence.** Use a nested engine or
    :func:`bridge_evidence` for both models, and this ratio as a cross-check on
    them, or to ask of a run you already have whether the data want a parameter
    free. The reason is its error, which is an estimate that can be several times
    too small near a sharp feature of the marginal (3.4 times in the example
    below), and results near the refusal floor
    (:data:`MIN_DRAWS_NEAR_POINT`) lean towards the fixed model.

    **At the edge of a prior** (an amplitude of zero under a half-normal) the draws
    lie on one side, and the density is that of a local log-linear fit with a
    one-sided Gaussian kernel of width
    :data:`EDGE_BANDWIDTH` :math:`\times\, s\, n_\mathrm{eff}^{-1/5}`, for draws of
    width :math:`s`, in the parameter's own coordinate. The error has the same two
    parts as below. It was honest (root mean square 0.8 to 1.1 stated errors over
    200 runs) where the marginal is flat at the edge, falls steeply from it, or
    rises from it. It is too small, and the ratio too favourable to the narrower
    model, where the likelihood nearly vanishes at the edge (a few counts over a
    small background), often without a warning; and the ratio is too favourable to the
    wider model under a prior steep at its edge (a log-uniform's lower end), which
    warns. The ratio exists there only if the prior's density at the edge is
    finite and not zero and the wider model's likelihood tends to the narrower's.
    Both are checked, the second one small step inside the edge, so that a jump
    further in is not seen. Only one value can be fixed. A value within four
    representable numbers of the edge is taken to be the edge.

    In the interior, the posterior density is a Gaussian kernel estimate with a normal start
    (Hjort and Glad 1995), made in the unconstrained coordinates after whitening
    the draws: the kernel smooths the ratio of the posterior to its fitted
    normal rather than the posterior itself, so a nearly normal posterior is
    estimated almost without smoothing bias. The bandwidth is Scott's,
    :math:`h = n_\mathrm{eff}^{-1/(d+4)}` for :math:`d` fixed values. The change
    in the log density when :math:`h^2` is doubled estimates the leading
    smoothing bias, and is subtracted (a Richardson extrapolation). The error
    adds in quadrature the Monte Carlo error of the corrected estimate, over its
    effective number of draws, and the size of that correction.

    **The smoothing term is an estimate of the leading bias, not a bound on it.**
    It is right where the ratio of the posterior to its fitted normal is smooth
    on the scale of :math:`h`. Near a sharp feature of the marginal, typically
    where another parameter's prior bound cuts the posterior, or far in a tail,
    the result can be off by several stated errors, always in the same direction,
    and more draws help only slowly. On a curved test posterior with an exact
    answer (4000 independent draws), the root mean square deviation was one to
    one and a half stated errors in the bulk; just inside a cliff left by a prior
    bound the logarithm was low by 0.45 with a stated error of 0.13, a root mean
    square of 3.4 stated errors. Two warnings mark such places. That the function
    warns there and does not refuse is deliberate: an error of that size does not
    overturn a decisive ratio, and the warning names the route to a number that
    can be quoted, which is to estimate both evidences.
    That the models are nested is checked and not assumed: the narrower
    problem's likelihood and prior are compared with the wider's at the fixed
    values, at up to eight of the stored draws.

    Parameters
    ----------
    run
        The wider model's run.
    problem
        The problem it was over (checked by its hash).
    narrow
        The narrower problem, over the same data. The parameters free in
        *problem* and fixed in *narrow* are the ones tested, at the values
        *narrow* fixes them to.
    at
        Values for parameters the narrower model does not declare at all (a
        component it lacks, say, whose amplitude would be zero).

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If the problem is not the run's; if the draws are from an approximation;
        if the two problems are over different data or are not nested; if a
        fixed parameter has a hierarchical prior, whose density at a point is
        not available; if the value lies outside the prior's support; if it lies on
        the edge of that support and the prior's density there is zero or unbounded,
        the wider model's likelihood jumps there, a draw lies exactly on it, or
        another value is fixed too; if more than three values are fixed at once; or
        if fewer than
        :data:`MIN_DRAWS_NEAR_POINT` effective draws lie near the value. The floor
        is that high because a run passes a low one partly by luck: the runs
        that pass are those with a chance excess of draws near the value, and
        their ratios favour the narrower model.

    Warns
    -----
    ampere.results.ResultsWarning
        If the run's likelihood was evaluated with an approximate GP solver,
        whose ratio this then is (a matter of the likelihood, not of
        ``ampere_approximation``, which is about the draws and is refused); if
        the draws are from an unadjusted sampler (MCLMC); or if the smoothing
        part of the error exceeds the sampling part, or more than
        :data:`MAX_ONE_SIDED` of the density estimate comes from one side of the
        value, where the error may be too small. At a prior's edge the last test is
        replaced: it warns if halving the kernel's width moves the estimate by more
        than :data:`MAX_EDGE_SHIFT` of the difference's standard errors. It also
        warns there if the prior's log density changes by more than
        :data:`MAX_PRIOR_CHANGE` within one kernel width.
    """
    from scipy.special import logsumexp

    from ampere.core.parameter import log_density

    _require_same_problem(run, problem)
    _require_exact(run, "a Savage-Dickey ratio")
    approximate = _approximate_solvers(run)
    _warn_approximate_likelihood(approximate, "the Savage-Dickey ratio")
    _warn_unrecorded_solver(_unrecorded_groups(run), "the Savage-Dickey ratio")
    identity = _identity(run)
    narrow_identity = _problem_identity(narrow)
    if narrow_identity["data_hash"] != identity["data_hash"]:
        raise ResultsError(
            f"the two problems are over different data; "
            f"{_data_difference(identity['data_hashes'], narrow_identity['data_hashes'])}."
        )
    fixed = _fixed_values(problem, narrow, at)

    parameters = problem.parameters
    edge = _fixed_at_an_edge(problem, fixed)
    if edge is not None:
        theta, _ = _stored_thetas(run, problem, 1)
        _require_nested(problem, narrow, theta.reshape(-1, theta.shape[-1]), fixed)
        return SavageDickey(
            **_edge_ratio(problem, theta, fixed, edge),
            fixed=types.MappingProxyType(fixed),
            wide_problem_hash=identity["problem_hash"],
            narrow_problem_hash=narrow_identity["problem_hash"],
            data_hash=identity["data_hash"],
            data_hashes=identity["data_hashes"],
            approximate_solvers=approximate,
        )
    log_prior = 0.0
    y0_parts, columns = [], []
    for name, value in fixed.items():
        parameter = parameters[name]
        if parameter.is_hierarchical:
            raise ResultsError(
                f"{name!r} has a hierarchical prior in the wider model, so its marginal prior "
                f"density at a point is not available. Estimate both evidences instead "
                f"(bridge_evidence, or a nested engine)."
            )
        flat = np.asarray(value, dtype=float).reshape(-1)
        density = float(np.sum(log_density(parameter.prior, flat)))
        if not math.isfinite(density):
            raise ResultsError(
                f"the wider model's prior has no finite density at {name!r} = {value}, so the "
                f"narrower model is not nested in it."
            )
        bijection = parameter.unconstraining_bijection()
        with np.errstate(divide="ignore", invalid="ignore"):
            y0 = np.asarray(bijection.unconstrain(flat), dtype=float).reshape(-1)
        if not np.all(np.isfinite(y0)):
            raise ResultsError(
                f"{name!r} = {value} has no finite unconstrained coordinate, though it is not on "
                f"the edge its prior declares, so its density cannot be estimated. Estimate both "
                f"evidences instead (bridge_evidence, or a nested engine)."
            )
        # ln |dphi/dy| takes the prior's density to the coordinate y, where the
        # posterior's is estimated; the ratio of the two is the same in either.
        log_prior += density + float(np.sum(bijection.log_abs_det_jacobian(y0)))
        y0_parts.append(y0)
        where = parameters.free_slice(name)
        columns.extend(range(where.start, where.stop))
    point = np.concatenate(y0_parts)
    size = point.size
    if size > 3:
        raise ResultsError(
            f"{size} values are fixed at once, and a kernel density in more than three dimensions "
            f"is not worth its error. Estimate both evidences instead (bridge_evidence, or a "
            f"nested engine)."
        )

    theta, _ = _stored_thetas(run, problem, 1)
    _require_nested(problem, narrow, theta.reshape(-1, theta.shape[-1]), fixed)
    y = _unconstrained(problem, theta)[0][..., columns]
    flat_y = y.reshape(-1, size)
    if len(flat_y) <= size + 1 or np.any(np.std(flat_y, axis=0) == 0.0):
        raise ResultsError("this run's draws do not vary, so they have no density.")
    mean = flat_y.mean(axis=0)
    root = np.linalg.cholesky(np.atleast_2d(np.cov(flat_y, rowvar=False)))
    z = np.linalg.solve(root, (flat_y - mean).T).T.reshape(y.shape)
    z0 = np.linalg.solve(root, point - mean)
    draws = min(_effective_size(y[..., i], y) for i in range(size))
    bandwidth = draws ** (-1.0 / (size + 4))

    def log_terms(h: float) -> np.ndarray:
        kernel = -0.5 * np.sum(((z - z0) / h) ** 2, axis=-1)
        start = 0.5 * np.sum(z**2, axis=-1) - 0.5 * float(np.sum(z0**2))
        constant = size * math.log(h * math.sqrt(2.0 * math.pi)) + np.log(np.diag(root)).sum()
        return kernel + start - constant

    terms = log_terms(bandwidth)
    log_y_density = float(logsumexp(terms)) - math.log(terms.size)
    weights = np.exp(terms - terms.max())
    near = float(weights.sum() ** 2 / np.sum(weights**2)) * draws / terms.size
    if near < MIN_DRAWS_NEAR_POINT:
        _refuse_beside_an_edge(problem, fixed, theta, draws, near)
        raise ResultsError(
            f"only {near:.1f} effective draw(s) of the wider model lie near {dict(fixed)}, too few "
            f"for a density there. The data either disfavour these values strongly or the run is "
            f"short. Estimate both evidences instead (bridge_evidence, or a nested engine)."
        )
    # The bias is c h^2 to leading order, so doubling h^2 adds another c h^2.
    wide_terms = log_terms(math.sqrt(2.0) * bandwidth)
    correction = log_y_density - (float(logsumexp(wide_terms)) - math.log(terms.size))
    log_y_density += correction
    smoothing = abs(correction)
    wide_weights = np.exp(wide_terms - wide_terms.max())
    influence = 2.0 * weights / weights.mean() - wide_weights / wide_weights.mean()
    sampling = math.sqrt(float(np.var(influence)) / _effective_size(influence, y))
    if smoothing > sampling:
        warnings.warn(
            f"ampere's Savage-Dickey ratio at {dict(fixed)}: the smoothing part of its error "
            f"({smoothing:.2g}) exceeds the sampling part ({sampling:.2g}), and it estimates a "
            f"bias rather than bounding it, so the ratio may be off by more than its error. Run "
            f"the sampler for longer, or estimate both evidences instead (bridge_evidence, or a "
            f"nested engine).",
            ResultsWarning,
            stacklevel=2,
        )
    sides = np.mean(weights[..., None] * np.sign(z - z0), axis=(0, 1)) / weights.mean()
    one_sided = 0.5 * (1.0 + float(np.abs(sides).max()))
    if one_sided > MAX_ONE_SIDED:
        warnings.warn(
            f"ampere's Savage-Dickey ratio at {dict(fixed)}: {one_sided:.0%} of the density "
            f"there comes from draws on one side of the value, so the posterior changes sharply "
            f"within the kernel's width and the ratio may be off by several times its error. More "
            f"draws help only slowly; estimate both evidences instead (bridge_evidence, or a "
            f"nested engine).",
            ResultsWarning,
            stacklevel=2,
        )

    declared = float(
        sum(np.sum(log_density(parameters[n].prior, np.asarray(v))) for n, v in fixed.items())
    )
    log_ratio = log_y_density - log_prior
    return SavageDickey(
        log_bayes_factor=log_ratio,
        log_bayes_factor_err=math.hypot(sampling, smoothing),
        fixed=types.MappingProxyType(fixed),
        log_posterior_density=log_ratio + declared,
        log_prior_density=declared,
        sampling_err=sampling,
        smoothing_err=smoothing,
        n_effective=near,
        wide_problem_hash=identity["problem_hash"],
        narrow_problem_hash=narrow_identity["problem_hash"],
        data_hash=identity["data_hash"],
        data_hashes=identity["data_hashes"],
        approximate_solvers=approximate,
    )


@dataclasses.dataclass(frozen=True)
class _Edge:
    """A fixed value on the edge of its prior's support."""

    name: str
    #: The value given, which may be a rounding error away from ``bound``.
    value: float
    #: +1 for the lower edge of the support, -1 for the upper one.
    side: int
    #: The parameter's column in a free vector.
    column: int
    log_prior: float
    #: The end of the prior's support itself.
    bound: float
    prior: Any


def _fixed_at_an_edge(problem: FittingProblem, fixed: Mapping[str, Any]) -> _Edge | None:
    """The fixed value that is on its prior's edge, if one is; refuses what has no ratio there."""
    from ampere.core.parameter import log_density

    for name, value in fixed.items():
        parameter = problem.parameters[name]
        support = getattr(parameter.prior, "support", None)
        if parameter.is_hierarchical or support is None:
            continue
        lower, upper = (float(bound) for bound in support())
        flat = np.asarray(value, dtype=float).reshape(-1)
        at_lower, at_upper = _is_edge(flat, lower), _is_edge(flat, upper)
        if not np.any(at_lower | at_upper):
            continue
        what = f"{name!r} = {value} is on the edge of its prior's support"
        instead = "Estimate both evidences instead (bridge_evidence, or a nested engine)."
        count = sum(np.size(other) for other in fixed.values())
        if count > 1:
            raise ResultsError(
                f"{what}, and {count} values are fixed at once: the estimate of a density at an "
                f"edge is for one value alone. {instead}"
            )
        value = float(flat[0])
        side, bound = (1, lower) if at_lower[0] else (-1, upper)
        # The density in the limit, from two points just inside: at a zero or a
        # pole it is still changing, whatever the prior says of the edge itself.
        step = side * 1e-6 * abs(float(parameter.prior.ppf(0.5)) - bound)
        with np.errstate(divide="ignore", invalid="ignore"):
            near, nearer = log_density(parameter.prior, bound + step * np.array([1.0, 1e-2]))
            density = float(log_density(parameter.prior, value))
        if density == math.inf or nearer - near > NESTING_TOLERANCE:
            raise ResultsError(
                f"{what}, where the prior's density is unbounded, so there is no Savage-Dickey "
                f"ratio. {instead}"
            )
        if nearer == -math.inf or near - nearer > NESTING_TOLERANCE:
            raise ResultsError(
                f"{what}, where the prior's density is zero, so there is no Savage-Dickey ratio: "
                f"the wider model gives the narrower one no weight. {instead}"
            )
        if not abs(density - nearer) <= NESTING_TOLERANCE:
            raise ResultsError(
                f"{what}, and the prior's log density there ({density:.4g}) is not its limit from "
                f"inside ({nearer:.4g}), so there is no Savage-Dickey ratio. {instead}"
            )
        column = problem.parameters.free_slice(name).start
        return _Edge(name, value, side, column, density, bound, parameter.prior)
    return None


def _is_edge(values: np.ndarray, bound: float) -> np.ndarray:
    """Which *values* are *bound*, but for rounding: 0.3 is the end of ``uniform(0.1, 0.2)``."""
    if not math.isfinite(bound):
        return np.zeros(values.shape, dtype=bool)
    return np.abs(values - bound) <= 4.0 * np.spacing(abs(bound))


def _refuse_beside_an_edge(
    problem: FittingProblem, fixed: Mapping[str, Any], theta: np.ndarray, draws: float, near: float
) -> None:
    """Refuse, naming the edge, a value too close to its prior's edge for the interior's kernel."""
    from ampere.core.parameter import log_density

    if len(fixed) != 1 or np.size(next(iter(fixed.values()))) != 1:
        return
    ((name, value),) = fixed.items()
    parameter = problem.parameters[name]
    support = getattr(parameter.prior, "support", None)
    if support is None:
        return
    where = float(np.asarray(value).reshape(-1)[0])
    bound = min((float(b) for b in support()), key=lambda b: abs(where - b))
    if not math.isfinite(bound):
        return
    drawn = theta[..., problem.parameters.free_slice(name).start]
    reach = EDGE_BANDWIDTH * _width(np.abs(drawn - bound)) * draws**-0.2
    with np.errstate(divide="ignore", invalid="ignore"):
        usable = math.isfinite(float(log_density(parameter.prior, bound)))
    if abs(where - bound) < reach and usable:
        raise ResultsError(
            f"{name!r} = {value} is only {abs(where - bound):.3g} from the edge of its prior's "
            f"support ({bound}), closer than the kernel can resolve: only {near:.1f} effective "
            f"draw(s) lie near it. Fix it at {bound}, where the density has a "
            f"one-sided estimate, or estimate both evidences instead (bridge_evidence, or a "
            f"nested engine)."
        )


def _edge_ratio(
    problem: FittingProblem, theta: np.ndarray, fixed: Mapping[str, Any], edge: _Edge
) -> dict[str, float]:
    """The numbers of a :class:`SavageDickey` whose value is on its prior's edge.

    *theta* holds the wider model's draws, ``(chain, draw, parameter)``.
    """
    distance = edge.side * (theta[..., edge.column] - edge.bound)
    if np.any(distance <= 0.0):
        raise ResultsError(
            f"{np.count_nonzero(distance <= 0.0)} draw(s) of {edge.name!r} lie exactly on the edge "
            f"of its prior's support, where a continuous posterior has none, so its density there "
            f"cannot be estimated. Estimate both evidences instead (bridge_evidence, or a nested "
            f"engine)."
        )
    width = _width(distance)
    if width == 0.0:
        raise ResultsError("this run's draws do not vary, so they have no density.")
    # At least a few representable numbers away, or a bound far from zero hides the step.
    step = max(1e-8 * width, 8.0 * float(np.spacing(abs(edge.bound))))
    _require_continuous(problem, theta.reshape(-1, theta.shape[-1]), edge, step)

    draws = _effective_size(distance, theta)
    bandwidth = EDGE_BANDWIDTH * width * draws**-0.2
    log_density, influence, near = _log_density_at_edge(distance, bandwidth)
    near *= draws
    if near < MIN_DRAWS_NEAR_POINT:
        raise ResultsError(
            f"only {near:.1f} effective draw(s) of the wider model lie near {dict(fixed)}, too few "
            f"for a density there. The data either disfavour this value strongly or the run is "
            f"short. Estimate both evidences instead (bridge_evidence, or a nested engine)."
        )
    # As in the interior, the bias is c h^2 to leading order: doubling h^2 adds another.
    wider, wide_influence, _ = _log_density_at_edge(distance, math.sqrt(2.0) * bandwidth)
    correction = log_density - wider
    influence = 2.0 * influence - wide_influence
    log_posterior = log_density + correction

    def standard_error(series: np.ndarray) -> float:
        return math.sqrt(float(np.var(series)) / _effective_size(series, theta))

    sampling = standard_error(influence)
    smoothing = abs(correction)
    steepness = _prior_change(edge, bandwidth)
    if steepness > MAX_PRIOR_CHANGE:
        warnings.warn(
            f"ampere's Savage-Dickey ratio at {dict(fixed)}: the prior's log density changes by "
            f"{steepness:.2g} within one kernel width of its edge, too steep for the estimate "
            f"there to follow, so the ratio may be off by many times its error. More draws help "
            f"little. Fit a parameter in which the prior is flat (the logarithm, for a log-uniform "
            f"prior), or estimate both evidences instead (bridge_evidence, or a nested engine).",
            ResultsWarning,
            stacklevel=3,
        )
    elif smoothing > sampling:
        warnings.warn(
            f"ampere's Savage-Dickey ratio at {dict(fixed)}: the smoothing part of its error "
            f"({smoothing:.2g}) exceeds the sampling part ({sampling:.2g}), and it estimates a "
            f"bias rather than bounding it, so the ratio may be off by more than its error. Run "
            f"the sampler for longer, or estimate both evidences instead (bridge_evidence, or a "
            f"nested engine).",
            ResultsWarning,
            stacklevel=3,
        )
    # All the draws are on one side here, so the interior's test for a cliff says nothing.
    # A feature narrower than the kernel shows as an estimate that moves with it.
    finer, fine_influence, _ = _log_density_at_edge(distance, 0.5 * bandwidth)
    shift = finer - log_posterior
    if abs(shift) > MAX_EDGE_SHIFT * standard_error(fine_influence - influence):
        warnings.warn(
            f"ampere's Savage-Dickey ratio at {dict(fixed)}: halving the kernel's width moves it "
            f"by {shift:+.2g}, more than its sampling error allows, so the posterior changes "
            f"sharply close to the edge of the prior and the ratio may be off by several times its "
            f"error. More draws help only slowly; estimate both evidences instead "
            f"(bridge_evidence, or a nested engine).",
            ResultsWarning,
            stacklevel=3,
        )
    return {
        "log_bayes_factor": log_posterior - edge.log_prior,
        "log_bayes_factor_err": math.hypot(sampling, smoothing),
        "log_posterior_density": log_posterior,
        "log_prior_density": edge.log_prior,
        "sampling_err": sampling,
        "smoothing_err": smoothing,
        "n_effective": near,
    }


def _width(distance: np.ndarray) -> float:
    """The smaller of two measures of width, so that a long tail does not widen the kernel."""
    quartiles = np.quantile(distance, [0.25, 0.75])
    return min(float(np.std(distance)), float(np.ptp(quartiles)) / 1.349)


def _prior_change(edge: _Edge, h: float) -> float:
    """The change of the prior's log density over *h* from its edge."""
    from ampere.core.parameter import log_density

    return abs(float(log_density(edge.prior, edge.bound + edge.side * h)) - edge.log_prior)


def _log_density_at_edge(distance: np.ndarray, h: float) -> tuple[float, np.ndarray, float]:
    r"""The log density of non-negative draws at zero, by a local log-linear fit.

    Near the edge the density is taken as :math:`e^{a + bx}`, with ``a`` and
    ``b`` maximising the kernel-weighted local likelihood (Loader 1996). With a
    Gaussian kernel :math:`K_h` the two equations are

    .. math::

        m_0 = \overline{K_h(x)} = e^{a + t^2/2}\,\Phi(t), \qquad
        r = \overline{x K_h(x)} / (h m_0) = t + \phi(t)/\Phi(t), \qquad t = bh,

    so the slope follows from the weighted mean distance and the density at the
    edge from the slope. The estimate is positive whatever the draws, exact for an
    exponential, and its leading bias is of order :math:`h^2`.

    Returns the log density, each draw's influence on it (the first-order change,
    with mean zero), and the share of the draws within the kernel's reach.
    """
    from scipy.optimize import brentq
    from scipy.special import erfcx, log_ndtr

    u = distance / h
    weight = np.exp(-0.5 * u**2)
    mean_weight = float(weight.mean())
    if mean_weight == 0.0:
        return -math.inf, np.zeros_like(u), 0.0
    weight /= mean_weight
    r = float(np.mean(weight * u))
    if r < 1e-3:
        raise ResultsError(
            "nearly all the draws near the prior's edge lie within a thousandth of the kernel's "
            "width of it, so the density there cannot be estimated. Estimate both evidences "
            "instead (bridge_evidence, or a nested engine)."
        )

    def hazard(t: float) -> float:
        return math.sqrt(2.0 / math.pi) / float(erfcx(-t / math.sqrt(2.0)))

    # The mean of a unit normal about t, cut at zero, lies above t, and below 1/|t| for
    # negative t: those bracket the root.
    t = float(cast("float", brentq(lambda t: t + hazard(t) - r, -2.0 / r - 2.0, r)))
    spread = 1.0 - hazard(t) * (t + hazard(t))
    log_density = (
        math.log(mean_weight / (h * math.sqrt(2.0 * math.pi))) - 0.5 * t**2 - float(log_ndtr(t))
    )
    influence = weight * (1.0 - r / spread * (u - r)) - 1.0
    return log_density, influence, float(1.0 / np.mean(weight**2))


def _require_continuous(
    problem: FittingProblem, theta: np.ndarray, edge: _Edge, step: float
) -> None:
    """Check that the likelihood at the edge is its limit from inside.

    The ratio is of densities in that limit, and the narrower model has the
    likelihood of the edge itself.
    """
    for index in np.unique(np.linspace(0, len(theta) - 1, 8).astype(int)):
        row = theta[index].copy()
        row[edge.column] = edge.value
        at = problem.evaluate(row).log_likelihood
        row[edge.column] = edge.value + edge.side * step
        inside = problem.evaluate(row).log_likelihood
        if math.isfinite(at) and abs(at - inside) > NESTING_TOLERANCE:
            raise ResultsError(
                f"the wider model's likelihood jumps by {abs(at - inside):.3g} nats between "
                f"{edge.name!r} = {edge.value} and the values just inside its prior's edge, so "
                f"the narrower model is not the limit of the wider one and there is no "
                f"Savage-Dickey ratio. Estimate both evidences instead (bridge_evidence, or a "
                f"nested engine)."
            )


def _problem_identity(problem: FittingProblem) -> dict[str, Any]:
    """:func:`_identity` of a problem that has not been run."""
    hashes = {label: hash_container(problem.datasets[label].observed) for label in problem.datasets}
    return {
        "data_hash": hash_of(hashes),
        "data_hashes": hashes,
        "problem_hash": hash_of(problem_fingerprint(problem)),
    }


def _fixed_values(
    wide: FittingProblem, narrow: FittingProblem, at: Mapping[str, Any] | None
) -> dict[str, Any]:
    """What the narrower problem holds fixed of the wider one's free parameters."""
    given = dict(at or {})
    extra = sorted(set(narrow.parameters.free_names) - set(wide.parameters.free_names))
    if extra:
        raise ResultsError(
            f"the narrower problem has free parameter(s) {extra} that the wider one does not, so "
            f"it is not nested in it."
        )
    names = [n for n in wide.parameters.free_names if n not in narrow.parameters.free_names]
    if not names:
        raise ResultsError(
            "the narrower problem fixes none of the wider one's free parameters, so there is "
            "nothing to test."
        )
    unused = sorted(set(given) - set(names))
    if unused:
        raise ResultsError(f"at= names {unused}; the parameters being fixed are {names}.")
    fixed: dict[str, Any] = {}
    for name in names:
        if name in narrow.parameters:
            if name in given:
                raise ResultsError(f"{name!r} is already given a value by the narrower problem.")
            if not narrow.parameters[name].is_fixed:
                raise ResultsError(f"{name!r} is neither free nor fixed in the narrower problem.")
            value = narrow.parameters[name].value
        elif name in given:
            value = given[name]
        else:
            raise ResultsError(
                f"the narrower problem does not declare {name!r}; say which value of it the "
                f"narrower model corresponds to, with at={{{name!r}: value}}."
            )
        fixed[name] = np.broadcast_to(
            np.asarray(value, dtype=float), wide.parameters[name].shape
        ).copy()
        if fixed[name].ndim == 0:
            fixed[name] = float(fixed[name])
    return fixed


def _require_nested(
    wide: FittingProblem, narrow: FittingProblem, theta: np.ndarray, fixed: Mapping[str, Any]
) -> None:
    """Check that the narrower problem is the wider one at the fixed values."""
    from ampere.core.parameter import log_density

    offset = sum(
        float(np.sum(log_density(wide.parameters[name].prior, np.asarray(value))))
        for name, value in fixed.items()
    )
    checked = 0
    for index in np.unique(np.linspace(0, len(theta) - 1, 8).astype(int)):
        stored = wide.parameters.unpack(theta[index])
        values = {name: stored[name] for name in wide.parameters.free_names} | dict(fixed)
        ours = wide.evaluate(wide.parameters.pack(values))
        theirs = narrow.evaluate(
            narrow.parameters.pack({n: values[n] for n in narrow.parameters.free_names})
        )
        if not (math.isfinite(ours.log_prob) and math.isfinite(theirs.log_prob)):
            continue
        checked += 1
        for what, a, b in (
            ("likelihoods", ours.log_likelihood, theirs.log_likelihood),
            ("priors", ours.log_prior - offset, theirs.log_prior),
        ):
            if abs(a - b) > NESTING_TOLERANCE:
                raise ResultsError(
                    f"these models are not nested: with {dict(fixed)} in the wider one, their "
                    f"{what} differ by {abs(a - b):.3g} nats at the same point. A Savage-Dickey "
                    f"ratio needs everything but the fixed parameters to be identical, the other "
                    f"parameters' priors included."
                )
    if not checked:
        raise ResultsError(
            "neither the wider nor the narrower problem could be evaluated at the fixed values "
            "and any of eight stored draws, so their nesting cannot be checked."
        )


# ---------------------------------------------------------------------------
# Model averaging
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class ModelAverage:
    """The result of :func:`average_predictives`.

    Attributes
    ----------
    tree
        A ``DataTree`` holding the averaged group, with one chain, beside the
        runs' shared ``observed_data`` and ``constant_data``. It is laid out as a
        run's own group is, so the predictive plot reads it, and the ``model``
        coordinate along ``draw`` names the model each draw came from. It has no
        ``posterior``: the models do not share one.
    group
        ``"posterior_predictive"`` or ``"predictions"``.
    probabilities
        The model probabilities used, from the table.
    counts
        How many draws each model contributed.
    """

    tree: Any
    group: str
    probabilities: Mapping[str, float]
    counts: Mapping[str, int]


def average_predictives(
    table: EvidenceTable,
    runs: Mapping[str, Any],
    *,
    group: str = POSTERIOR_PREDICTIVE_GROUP,
    draws: int | None = None,
    rng: np.random.Generator | None = None,
) -> ModelAverage:
    """Average the models' predictions of the data, weighted by the table.

    The model-averaged predictive distribution is the mixture
    ``sum_m P(M_m | y) p(y_rep | y, M_m)``, and this returns draws from it: each
    model gives a share of the draws equal to its probability (to within one
    draw), taken at random from those its run stored.

    The uncertainty of the probabilities themselves is not in the result;
    :attr:`EvidenceTable.probability_errors` says how large it is.

    Parameters
    ----------
    table
        The models' probabilities.
    runs
        The run of every model in the table, by the same names. Each must
        already hold the group, and be over the problem its evidence is for.
    group
        ``"posterior_predictive"`` (replicated data, noise included) or
        ``"predictions"`` (the noise-free model at the observed coordinates).
        Model channels stored by ``add_predictions(channels=True)`` are left out:
        they are on each model's own grid.
    draws
        How many draws to return. The default is the most that needs no stored
        draw twice; above that, a model's draws are reused.
    rng
        Generator for the choice of draws; by default a named sub-stream of the
        first run's seed.

    Raises
    ------
    ampere.core.exceptions.ResultsError
        If the runs are not the table's models, two entries are the same
        problem, a run lacks the group, or the runs' groups hold different
        variables.
    """
    import xarray

    if group not in (POSTERIOR_PREDICTIVE_GROUP, PREDICTIONS_GROUP):
        raise ResultsError(
            f"group must be {POSTERIOR_PREDICTIVE_GROUP!r} or {PREDICTIONS_GROUP!r}, got {group!r}."
        )
    names = list(table.evidences)
    if set(runs) != set(names):
        raise ResultsError(f"the runs are {sorted(runs)} and the table's models {sorted(names)}.")
    problems = [table.evidences[name].problem_hash for name in names]
    if len(set(problems)) != len(problems):
        raise ResultsError(
            "two of the table's entries are the same problem, so averaging would count that model "
            "twice. Build the table with one estimate per model."
        )
    pools: dict[str, tuple[Any, np.ndarray]] = {}
    variables: list[str] | None = None
    layout: tuple[Any, ...] | None = None
    for name in names:
        run = runs[name]
        if _identity(run, f"run {name!r}")["problem_hash"] != table.evidences[name].problem_hash:
            raise ResultsError(f"run {name!r} is not over the problem its evidence is for.")
        stored = require_group(
            run,
            group,
            remedy=f"call ampere.results.add_{group}(run, problem) on run {name!r} first.",
        )
        labels = json.loads(run.attrs[f"{ATTR_PREFIX}dataset_labels"])
        wanted = {component_variable(label, c) for label in labels for c in (None, *COMPONENTS)}
        held = sorted(str(v) for v in stored.data_vars if v in wanted)
        if variables is None:
            variables = held
        if held != variables or not held:
            raise ResultsError(
                f"the runs' {group!r} groups hold different variables ({variables} in run "
                f"{names[0]!r}, {held} in run {name!r}). Compute each with the same datasets= "
                f"and component=."
            )
        # A name alone does not say what it holds: ``vis_abs`` may be a view of
        # ``vis`` in one run and a real dataset in another.
        held_as = (uncomponented_datasets(stored), tuple(stored[v].dims for v in held))
        if layout is None:
            layout = held_as
        if held_as != layout:
            raise ResultsError(
                f"the runs' {group!r} groups hold {held} differently in run {names[0]!r} and "
                f"run {name!r} (other dimensions, or other datasets stored beside component "
                f"views). Compute each with the same datasets= and component=."
            )
        flat = stored.stack(_pool=(CHAIN_DIM, DRAW_DIM)).transpose("_pool", ...)
        usable = np.zeros(flat.sizes["_pool"], dtype=bool)
        for variable in held:
            values = np.asarray(flat[variable].values)
            usable |= np.isfinite(values.reshape(len(values), -1)).any(axis=1)
        if not usable.any():
            raise ResultsError(f"no draw of run {name!r}'s {group!r} group could be evaluated.")
        pools[name] = (stored, np.flatnonzero(usable))
    assert variables is not None

    weights = np.array([table.probabilities[name] for name in names])
    if draws is None:
        # The table's probabilities sum to one, so at least one is positive.
        limits = [len(pools[n][1]) / w for n, w in zip(names, weights, strict=True) if w > 0.0]
        total = max(1, int(min(limits)))
    else:
        total = int(draws)
        if total < 1:
            raise ResultsError(f"an average needs at least one draw, got {draws}.")
    if rng is None:
        rng = generator(_resolve_seed(runs[names[0]], None), AVERAGE_STREAM)
    # Systematic sampling: each count is within one draw of total * weight.
    edges = np.cumsum(weights) / np.sum(weights)
    which = np.searchsorted(edges, (rng.uniform() + np.arange(total)) / total, side="right")
    counts = np.bincount(np.minimum(which, len(names) - 1), minlength=len(names))

    picked: dict[str, list[np.ndarray]] = {variable: [] for variable in variables}
    for name, count in zip(names, counts, strict=True):
        stored, pool = pools[name]
        rows = rng.choice(pool, size=count, replace=bool(count > len(pool)))
        for variable in variables:
            values = stored[variable].transpose(CHAIN_DIM, DRAW_DIM, ...).values
            picked[variable].append(values.reshape(-1, *values.shape[2:])[rows])

    # Everything that is not a draw (coordinates, a multi-axis kind's axes) is the
    # observation's, and the runs share it.
    template = pools[names[0]][0]
    dropped = [v for v in template.data_vars if DRAW_DIM in template[v].dims]
    averaged = template.drop_vars(dropped).drop_dims([CHAIN_DIM, DRAW_DIM], errors="ignore")
    keep = {dim for v in variables for dim in template[v].dims}
    averaged = averaged.drop_dims([dim for dim in averaged.dims if dim not in keep])
    for variable in variables:
        dims = (
            CHAIN_DIM,
            DRAW_DIM,
            *template[variable].transpose(CHAIN_DIM, DRAW_DIM, ...).dims[2:],
        )
        averaged[variable] = (
            dims,
            np.concatenate(picked[variable])[np.newaxis],
            dict(template[variable].attrs),
        )
    averaged = averaged.assign_coords(
        {
            CHAIN_DIM: np.arange(1),
            DRAW_DIM: np.arange(total),
            "model": (DRAW_DIM, np.repeat(np.asarray(names), counts)),
        }
    )
    # The one attribute the readers need: which names are not component views.
    averaged.attrs = {
        key: value for key, value in template.attrs.items() if key == UNCOMPONENTED_ATTR
    }

    source = runs[names[0]]
    groups = {group: averaged}
    for shared in (OBSERVED_DATA_GROUP, CONSTANT_DATA_GROUP):
        if shared in source.children:
            groups[shared] = source[shared].to_dataset()
    tree = xarray.DataTree.from_dict(groups)
    tree.attrs = {
        f"{ATTR_PREFIX}data_hash": table.data_hash,
        f"{ATTR_PREFIX}dataset_labels": source.attrs[f"{ATTR_PREFIX}dataset_labels"],
        f"{ATTR_PREFIX}model_average": canonical_json(dict(table.probabilities)),
    }
    return ModelAverage(
        tree=tree,
        group=group,
        probabilities=table.probabilities,
        counts=types.MappingProxyType(
            {name: int(count) for name, count in zip(names, counts, strict=True)}
        ),
    )
