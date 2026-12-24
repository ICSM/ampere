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
    The Bayes factor of a model that is another with parameters held fixed,
    from the wider model's draws.
:func:`attach_evidence`
    Writes an estimate into a run as the engine-neutral evidence attributes.
:func:`average_predictives`
    Posterior predictives averaged over the models, weighted by the table.

:data:`EVIDENCE_METHODS` is the vocabulary of ``ampere_evidence_method``
(``results.md`` §9). The user guide's :doc:`/compare` page says when each
estimator can be trusted.
"""

from __future__ import annotations

import dataclasses
import json
import math
import types
import warnings
from collections.abc import Mapping
from typing import Any

import numpy as np

from ampere.core.exceptions import ResultsError

from .plots import ResultsWarning
from .provenance import ATTR_PREFIX

__all__ = [
    "EVIDENCE_METHODS",
    "PLANNED_EVIDENCE_METHODS",
    "BayesFactor",
    "Evidence",
    "EvidenceTable",
    "attach_evidence",
    "evidence_table",
]

#: The values of ``ampere_evidence_method`` and what each says about the number
#: beside it. This is the one place in the code the vocabulary is defined.
EVIDENCE_METHODS: Mapping[str, str] = types.MappingProxyType(
    {
        "nested_sampling": "the nested engines' own estimate",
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
    """

    log_evidence: float
    log_evidence_err: float
    method: str
    data_hash: str
    data_hashes: Mapping[str, str]
    problem_hash: str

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
        return cls(value, error, str(attrs[keys[2]]), **_identity(run, name))


_TRIPLE = ("log_evidence", "log_evidence_err", "evidence_method")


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
    :func:`~ampere.results.to_netcdf`. Refused if the estimate is for another
    problem, or if the run already has an evidence and *overwrite* is false.
    """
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
    values = (float(evidence.log_evidence), float(evidence.log_evidence_err), evidence.method)
    run.attrs.update({f"{ATTR_PREFIX}{k}": v for k, v in zip(_TRIPLE, values, strict=True)})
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
    page as it stands.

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
        those of the evidences.
    data_hash
        The data hash every run shares.
    """

    evidences: Mapping[str, Evidence]
    reference: str
    prior_probabilities: Mapping[str, float]
    probabilities: Mapping[str, float]
    probability_errors: Mapping[str, float]
    data_hash: str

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
                    evidence.method,
                    f"{factor.log_bayes_factor:+.3f}",
                    f"{factor.log_bayes_factor_err:.3f}",
                    f"{self.probabilities[name]:.3g} +/- {self.probability_errors[name]:.1g}",
                )
            )
        widths = [max(len(row[i]) for row in rows) for i in range(len(header))]
        rule = "  ".join("=" * width for width in widths)
        lines = ["  ".join(c.ljust(w) for c, w in zip(r, widths, strict=True)) for r in rows]
        return "\n".join(line.rstrip() for line in (rule, lines[0], rule, *lines[1:], rule))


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
        probabilities (the Bayes factors are unaffected).
    """
    if not runs:
        raise ResultsError("an evidence table needs at least one run.")
    evidences = {
        str(name): entry
        if isinstance(entry, Evidence)
        else Evidence.from_run(entry, name=f"run {str(name)!r}")
        for name, entry in runs.items()
    }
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
