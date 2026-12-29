"""Exceptions and warnings raised by the engine drivers.

Deliberately small, and deliberately *here* rather than in
``ampere/core/exceptions.py``: that module is a frozen §4 contract, and
widening it is a decision-log matter (ground rule 9). This mirrors what
``ampere/results/exceptions.py`` did for :class:`~ampere.core.exceptions.
ResultsError` before Peter's 2026-09-03 ruling on ``results.md`` §15 R5 moved
it down; if the same judgement applies here, the move is two lines and no
import site changes, because :class:`EngineError` is re-exported from
``ampere.inference``.
"""

from __future__ import annotations

from ampere.core.exceptions import ContractError

__all__ = [
    "ApproximateJacobianWarning",
    "BoundSaturationWarning",
    "DefaultStartWarning",
    "EngineError",
    "EnsembleSizeWarning",
    "HessianFallbackWarning",
    "SampleBudgetWarning",
    "SamplingFailureWarning",
]


class EngineError(ContractError):
    """An engine driver was asked for a run it cannot set up or emit.

    Raised for settings an engine genuinely cannot honour — fewer walkers than
    an ensemble move needs, a burn-in longer than the run, a problem with no
    free parameters to sample — and for a start point that could not be found
    inside the prior's support.

    Like every sibling contract error it is a :class:`ValueError`, and the
    contrast with :class:`~ampere.core.dataset.Failure` is the same one
    ``inference.md`` §11 draws: a *proposal* that cannot be scored is ``-inf``
    with a recorded reason and never an exception, whereas a *run* that cannot
    be set up should stop before it starts.
    """


class SamplingFailureWarning(UserWarning):
    """Some draws in a completed run could not be scored.

    Carries :meth:`~ampere.core.dataset.FittingProblem.failure_summary`'s
    aggregate — one line per failure class with the range of parameter values
    it happened over, never one warning per failed draw
    (``inference.md`` §11's "counting, not just recording").

    A distinct class so that a caller can silence it, promote it to an error
    (``warnings.simplefilter("error", SamplingFailureWarning)``, which is a
    reasonable thing to do in a pipeline), or assert on it in a test, without
    catching every other :class:`UserWarning` the stack emits.
    """


class BoundSaturationWarning(UserWarning):
    """An optimiser converged with a coordinate at a bound of its support.

    Raised once per :func:`~ampere.inference.optimise` call by the ``"scipy"``
    route, naming every coordinate :func:`~ampere.inference.saturated_bounds`
    finds: the line search ran to the bound, so the point may be a corner of
    the box rather than a mode. The :class:`~ampere.results.Optimum` is still
    returned — an absent component's abundance at its floor is a correct
    answer — but an ensemble started around it collapses onto the bound.

    A distinct class, as :class:`SamplingFailureWarning` is, so that a caller
    can silence it, promote it to an error, or assert on it in a test without
    catching every other :class:`UserWarning` the stack emits.
    """


class DefaultStartWarning(UserWarning):
    """An ensemble engine's default start fell back to prior draws (W7.12).

    The default start of :class:`~ampere.inference.EmceeEngine` and
    :class:`~ampere.inference.ZeusEngine` is a ball at the optimiser's mode.
    Two problems cannot have one, and the run starts from the prior instead,
    saying so once: the optimiser found no start it could score, or its mode
    sits on a bound of the prior's support (a ball there is degenerate). The
    message names the reason, the bound and the remedies; ``initial="prior"``
    asks for the prior start outright and silences it. The run records the
    reason in ``ampere_start_fallback``.
    """


class ApproximateJacobianWarning(UserWarning):
    """An engine with no accept step was given an approximate Jacobian (W8.21).

    Issued once per run by :class:`~ampere.inference.VIEngine`,
    :class:`~ampere.inference.BlackjaxEngine` and the gradient routes of
    :func:`~ampere.inference.optimise`, naming every foreign function declared
    ``approximate_jacobian=True``. They follow the slope wherever it leads, so
    its error is in the answer. NUTS corrects for it and does not warn.
    """


class HessianFallbackWarning(UserWarning):
    """The optimiser's covariance came from finite differences, not an exact Hessian (W8.21, W8.38).

    Issued once per ``optimise(method="map")`` where a piece of the density has a
    first derivative and no second. Two cases raise it. A foreign function, which
    has a first derivative at most (W8.21): the differences are of the density,
    and the message names the function. And a piece of ampere's own with a
    gradient rule and no second, as :class:`QuasisepGP` has on torch and, with
    its default provider, on jax (W8.38): the differences are central ones of the
    gradient, and the message names the piece, what was differenced and how well
    two estimates of the covariance from the same differences agree. The mode is
    not affected in either.
    """


class SampleBudgetWarning(UserWarning):
    """A nested sampler stopped at its sample budget, not at its criterion (W8.1).

    The live points had not yet reached the bulk of the posterior, so the
    evidence and the draws can be far wrong while the quoted evidence error
    stays small. The message names ``max_samples``, the budget to raise. A
    distinct class, as :class:`SamplingFailureWarning` is, so that a caller
    can promote it to an error or assert on it in a test.
    """


class EnsembleSizeWarning(UserWarning):
    """An ensemble engine was given a problem large enough to mix slowly (W7.12).

    Issued once per run at :data:`~ampere.inference.engine.ENSEMBLE_SIZE_WARNING`
    free coordinates or more, naming NUTS on a torch or jax problem as the
    tool for that size. A distinct class so that a caller who has chosen the
    ensemble deliberately can silence exactly this.
    """
