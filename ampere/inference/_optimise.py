"""Point estimates and warm starts: ``optimise`` and ``warm_start_gp`` (W6.7).

``inference.md`` §10b. Every engine starts from prior draws that merely score
finite (:meth:`~ampere.inference.engine.Engine.initial_positions`), and a user
with an expensive or badly conditioned problem had no cheap way to ask "where
should I be looking?". This module answers with a **function**, not an
:class:`~ampere.inference.engine.Engine`: an optimiser produces no posterior,
so it has no ``run()`` that emits a ``DataTree`` — it returns an
:class:`~ampere.results.Optimum`, which a sampler then takes as its start
(``Engine.initial_positions(count, around=optimum)``, ``run(initial=optimum)``).

The objective
-------------
**The constrained-space posterior density**, ``log p(θ) + log p(D | θ)`` at
``θ = constrain(u)``, optimised over the packed unconstrained vector ``u`` so
that every iterate stays inside the support. It is *not*
``problem.log_prob_unconstrained(u)``, which adds the change-of-variables term
``Σ log|dθ/du|``: that density is what NUTS samples, and its maximum moves with
the choice of bijection (a ``Log`` on a scale parameter pulls it towards larger
values by exactly ``log θ``), so a "MAP" of it is a property of the
parametrisation rather than of the posterior. Every route here maximises the
same function, and a conformance row holds the ``"scipy"`` and ``"map"``
modes to ``1e-3`` in every free parameter on each fixture both run on.

*Which coordinates a minimiser moves in* is a separate choice from the
function's value (W7.6). The ``"scipy"`` route moves a coordinate with a
``Logit`` box or a ``Log`` floor in its **constrained** value (normalised, and
kept inside the support by ``bounds=`` or by reflection, :class:`_Coordinates`),
and every other coordinate in ``u``: in ``u``, a box's sigmoid saturates and
a Powell line search runs out to where the objective goes flat, which ended
W6.7's eighteen-parameter NGC6302 fit at a corner of its box with nine
coordinates at a bound. No
Jacobian enters either way, because the objective never carried one.
:attr:`Optimum.coordinates <ampere.results.Optimum.coordinates>` records the
choice, and :func:`saturated_bounds` names a converged coordinate still at a
bound — the route warns with
:class:`~ampere.inference.BoundSaturationWarning` when there is one.

On the native path the realisation only offers ``log_prob_unconstrained``, so
the Jacobian term is **subtracted on the realised side**, and its own gradient
supplied by central differences on the numpy contract path
(:func:`~ampere.inference.engine.unconstrained_jacobian_correction`). The
alternative — rebuilding each bijection natively inside the backend's graph —
was rejected: ``ampere.inference`` imports no backend, and the bijection a
backend lowers is not always a registry lookup (torch's inferred default goes
through ``biject_to(support)``, ``lowering.md`` §4), so a native rebuild here
would restate each backend's lowering table and could drift from it. The
Jacobian term touches no model and no data, so its finite differences cost
microseconds beside one model evaluation, and they are exact to ~1e-9 because
the term is a smooth, elementwise function of ``u``.

The routes
----------
``"scipy"``
    Any backend, gradient-free: multi-start :func:`scipy.optimize.minimize`
    (Powell by default; ``minimiser="L-BFGS-B"`` selectable) on the numpy
    contract path — the harvested ``ScipyMinOpt`` shape
    (``docs/design/harvest/optim_only/``) re-expressed over
    :class:`~ampere.core.dataset.FittingProblem`, bounded coordinates moved
    in their normalised constrained value (above). The covariance is
    the inverse of a central-difference Hessian in ``u``.
``"map"``
    torch and jax: a gradient MAP through :func:`ampere.core.realise` —
    ``torch.optim.LBFGS`` (Adam as the fallback) or
    ``jax.scipy.optimize.minimize(method="BFGS")`` (``optax.adam`` as the
    fallback) — with an autodiff Hessian, or, where a piece has a first
    derivative and no second (``QuasisepGP`` on torch and, by default, on jax),
    central differences of the gradient and a
    :class:`~ampere.inference.HessianFallbackWarning` (W8.38).
``"vi"``
    torch and jax: :class:`~ampere.inference.VIEngine`'s fitted ``laplace``
    guide, its mean as the point and its covariance as the covariance.
``"auto"``
    ``"map"`` where the problem is native and differentiable, else
    ``"scipy"``.

Multi-start draws come from the same prior-draw helper the engines use
(:func:`~ampere.inference.engine.draw_prior_positions`), and the best start by
objective is kept, with every start summarised in the ``Optimum``.

Not here, by ruling (2026-09-24): Bayesian optimisation. Its linear surrogate
on a thin shell assumes a high-dimensional standard-normal latent and a locally
linear objective, which a posterior of ten to fifty curved, often multimodal
parameters does not supply; an expensive simulator is the SBI layer's case.
"""

from __future__ import annotations

import json
import math
import os
import warnings
from collections.abc import Callable, Mapping
from typing import Any, NamedTuple, cast

import numpy as np

from ampere.core.dataset import LIKELIHOOD_COMPONENT, FittingProblem
from ampere.core.exceptions import CapabilityError
from ampere.core.foreign import ForeignDerivativeError
from ampere.results import Optimum, StartSummary, hash_of, provenance_attrs

from .engine import (
    _has_gradient,
    _non_differentiable_parts,
    _warn_approximate_jacobian,
    draw_prior_positions,
    unconstrained_jacobian_correction,
)
from .exceptions import BoundSaturationWarning, EngineError, HessianFallbackWarning

__all__ = [
    "OPTIMISE_METHODS",
    "SATURATION_TOLERANCE",
    "WARM_START_GRID",
    "constrained_objective",
    "covariance_from_hessian",
    "finite_difference_hessian",
    "gradient_difference_hessian",
    "optimise",
    "saturated_bounds",
    "warm_start_gp",
]

#: The routes :func:`optimise` accepts, ``"auto"`` included.
OPTIMISE_METHODS = ("auto", "scipy", "map", "vi")

#: The scipy route's default local minimiser: derivative-free, robust to a
#: ``-inf`` wall at a support boundary the bijections did not remove (a model
#: that refuses a region), and the harvested ``ScipyMinOpt``'s own choice.
DEFAULT_MINIMISER = "Powell"

#: The scipy route's default ``tol``. scipy's own Powell default (``xtol`` and
#: ``ftol`` of ``1e-4``, the latter *relative* to a log-density in the
#: hundreds) stops a few hundredths of a nat short, which is a visible
#: fraction of a posterior width in ``u``; this is what holds the scipy and
#: native modes to the ``1e-3`` the conformance row asks, for a few hundred
#: more evaluations per start.
DEFAULT_TOLERANCE = 1e-8

#: The options each route understands; anything else is refused by name.
_SCIPY_OPTIONS = frozenset({"minimiser", "tol", "minimiser_options"})

#: The :func:`scipy.optimize.minimize` methods (by lower-cased name) whose
#: ``bounds=`` handling is *local* — a projection or an active set — and which
#: the scipy route therefore hands the box as ``bounds=``. Every other method,
#: Powell (the default) among them, moves in the same normalised coordinates
#: *reflected* into the box instead (:class:`_Coordinates`), with no
#: ``bounds=``: scipy's Powell, given bounds, replaces its local bracketing
#: line search with ``fminbound`` over the whole segment between the bounds,
#: which may return a point worse than the current one, and its ``ftol`` test
#: then reads the worsening iteration as convergence (W7.6 measured both
#: starts of an NGC6302 fit "converging" thousands of nats below the mode).
_PROJECTED_MINIMISERS = frozenset({"l-bfgs-b", "tnc", "slsqp", "trust-constr"})

#: How far inside a bound the box handed to the minimiser stops, as a
#: fraction of the coordinate's scale (:func:`_bounded_entries`). A bounded
#: minimiser may end exactly on a bound, where ``u`` is infinite; pulling the
#: box in by this much keeps the converged point, and a prior draw that landed
#: on a bound, strictly inside the support (``u`` within about ±23), and is far
#: below :data:`SATURATION_TOLERANCE`, so a point pinned at the pulled-in
#: bound is still reported as saturated.
_BOUND_MARGIN = 1e-10

#: :func:`saturated_bounds`' default: the fraction of a coordinate's range (a
#: box's position on ``[0, 1]``, :func:`_box_position`; a half-line's reference
#: distance from its floor) within which a converged coordinate counts as
#: sitting at its bound.
SATURATION_TOLERANCE = 1e-3

#: A positive box whose upper bound is at least this many times its lower one
#: (a ``loguniform`` flux scale, say) moves in its normalised logarithm rather
#: than its normalised value: a multiplicative parameter's degeneracy with the
#: rest of the model is a straight ridge in its logarithm and a curved one in
#: its value, and Powell's direction set stalls on the curve (W7.6, measured
#: on ``examples/sed_composition``).
_DECADE = 10.0

#: The two entries :attr:`~ampere.results.Optimum.coordinates` takes.
CONSTRAINED, UNCONSTRAINED = "constrained", "unconstrained"

#: Relative floor on the Hessian's eigenvalues: below it the curvature is
#: indistinguishable from zero at finite-difference precision, and a
#: covariance built from it would be a confident ball around a flat direction.
_EIGENVALUE_FLOOR = 1e-8

#: The steps of :func:`gradient_difference_hessian`, chosen by measurement and not
#: by theory (W8.38). A step is this times ``max(1, |u_i|)``. The textbook
#: ``eps^(1/3)`` assumes a gradient exact to the machine precision, which
#: ``QuasisepGP``'s is not at high signal-to-noise. Against ``DenseGP``'s Hessian,
#: from 50 to 3000 points and signal-to-noise 1 to 10^4, ``1e-4`` was best or close
#: to it except in the hardest cells, where ``1e-3`` was.
_GRADIENT_STEP = 1e-4

#: The scaled asymmetry of the rows above which they are taken once more, ten
#: times wider: a Hessian is symmetric, so what is left over is rounding.
_ASYMMETRY_REDONE = 1e-6

#: How wide that second step may be, as a fraction of ``max(1, |u_i|)`` and of the
#: coordinate's curvature scale ``1/sqrt(|H_ii|)``. The first matters where the
#: curvature is nearly nothing: at a mode against a bound the scale is hundreds
#: of units of ``u``, over which the density is anything but quadratic.
_WIDEST_STEP = (1e-3, 0.05)

#: The same for a gradient computed in float32, whose rounding asks for more.
_WIDEST_STEP_SINGLE = (1e-2, 0.3)

#: A step over the first fraction of the curvature scale is taken again at the
#: second, at most :data:`_STEP_ROUNDS` times.
_STEP_TOO_WIDE = 1e-2
_STEP_NARROWED = 1e-3
_STEP_ROUNDS = 4

#: The disagreement between the two halves of a differenced covariance above
#: which the warning calls it approximate.
_APPROXIMATE = 1e-3

#: Where ampere's own files are, for a warning to look past.
_PACKAGE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "")


# ---------------------------------------------------------------------------
# The objective
# ---------------------------------------------------------------------------


def constrained_objective(problem: FittingProblem) -> Callable[[np.ndarray], float]:
    """``u -> log p(constrain(u)) + log p(D | constrain(u))`` on the numpy path.

    The constrained-space posterior density as a function of the packed
    unconstrained vector — what every route here maximises (module
    docstring). ``-inf`` outside the support or where the model cannot score.
    """

    def objective(u: np.ndarray) -> float:
        theta = problem.constrain(np.asarray(u, dtype=float))
        value = float(problem.log_prob(theta))
        return value if math.isfinite(value) else -math.inf

    return objective


# ---------------------------------------------------------------------------
# The coordinates a bounded minimiser moves in, and the bound check (W7.6)
# ---------------------------------------------------------------------------


def _bounds_of(bijection: Any) -> tuple[float, float | None] | None:
    """``(lower, upper)`` of a ``Logit`` box or ``(lower, None)`` of a ``Log`` floor.

    ``None`` for the identity and for any bijection whose bounds are not known
    (a user's own, which the ``Bijection`` protocol gives no bounds accessor).
    """
    from ampere.core.parameter import Log, Logit

    if isinstance(bijection, Logit):
        lower, upper = float(bijection.lower), float(bijection.upper)
        if math.isfinite(lower) and math.isfinite(upper):
            return lower, upper
    elif isinstance(bijection, Log):
        lower = float(bijection.lower)
        if math.isfinite(lower):
            return lower, None
    return None


def _bounded_entries(
    problem: FittingProblem,
) -> list[tuple[slice, Any, float, bool, np.ndarray]]:
    """``(slice, bijection, lower, boxed, scale)`` for each free parameter with known bounds.

    *scale* (one entry per element of the slice) is what both the scipy
    route's coordinates and :func:`saturated_bounds` measure distances in (a
    box spanning a decade or more in its logarithm instead,
    :func:`_box_position`): a box's width ``upper - lower``, or, for a
    half-line, the reference value's distance from the floor
    (:attr:`FittingProblem.reference_values
    <ampere.core.dataset.FittingProblem.reference_values>`, the prior median
    unless the user set one) — a half-line has no width, and a fixed unit
    would call every small-valued parameter (a GP amplitude of ``1e-4`` Jy, a
    flux scale of ``1e-15``) saturated and leave a minimiser stepping in
    units it cannot resolve. ``max(1, |lower|)`` stands in where the reference
    is not above the floor.
    """
    parameters = problem.parameters
    reference: np.ndarray | None = None
    out: list[tuple[slice, Any, float, bool, np.ndarray]] = []
    for name in parameters.free_names:
        bijection = parameters[name].unconstraining_bijection()
        known = _bounds_of(bijection)
        if known is None:
            continue
        lower, upper = known
        where = parameters.free_slice(name)
        size = where.stop - where.start
        if upper is not None:
            out.append((where, bijection, lower, True, np.full(size, upper - lower)))
            continue
        if reference is None:
            reference = np.asarray(
                parameters.pack(dict(problem.reference_values)), dtype=float
            ).reshape(-1)
        distance = reference[where] - lower
        fallback = max(1.0, abs(lower))
        scale = np.where(np.isfinite(distance) & (distance > 0), distance, fallback)
        out.append((where, bijection, lower, False, np.asarray(scale, dtype=float)))
    return out


def _log_width(lower: float, width: np.ndarray) -> np.ndarray | None:
    """``log(upper / lower)`` for a box measured in its logarithm, else ``None``.

    The rule: a positive box whose upper bound is at least :data:`_DECADE`
    times its lower one, whatever the prior's family.
    """
    if lower <= 0 or float(np.min((lower + width) / lower)) < _DECADE:
        return None
    return np.log((lower + width) / lower)


def _box_position(theta: np.ndarray, lower: float, width: np.ndarray) -> np.ndarray:
    """A boxed coordinate's position in ``[0, 1]`` at the constrained value *theta*.

    The normalised logarithm ``log(theta / lower) / log(upper / lower)`` where
    :func:`_log_width`'s rule applies, the normalised value
    ``(theta - lower) / (upper - lower)`` otherwise. It is the one measure of
    both the scipy route's coordinates (:class:`_Coordinates`) and
    :func:`saturated_bounds`, so the check reads the minimiser's answer in the
    coordinate the minimiser moved in.
    """
    log_width = _log_width(lower, width)
    if log_width is None:
        return (theta - lower) / width
    return np.log(theta / lower) / log_width


class _Coordinates:
    """The scipy route's mixed coordinates ``w`` over a problem's free vector.

    A coordinate whose bijection is a ``Logit`` box or a ``Log`` floor moves
    in its **constrained** value, normalised by its scale
    (:func:`_bounded_entries`): ``w = (θ - lower) / scale``, so a box is
    ``[0, 1]`` and a half-line ``[0, ∞)``. The normalisation is affine, so
    it adds no curvature; it is there because scipy's line searches and
    Powell's initial directions work in absolute units, and a flux scale of
    ``1e-15`` moved in its raw value is never resolved. A positive box
    spanning :data:`_DECADE` or more moves in its normalised logarithm,
    ``log(θ / lower) / log(upper / lower)``, still on ``[0, 1]``
    (:func:`_box_position`). Every
    other coordinate moves in ``u``.

    The box is enforced one of two ways. With ``reflect=False`` (a minimiser
    in :data:`_PROJECTED_MINIMISERS`) :attr:`bounds` is handed to scipy as
    ``bounds=``. With ``reflect=True`` (Powell and every other method) no
    bounds are passed and :meth:`from_w` folds ``w`` back into the box — a
    triangle wave for a box, ``|w|`` for a half-line — so every iterate is
    inside the support and the minimiser keeps its own local line search.
    The fold is a mirror image, never a flat region, so nothing saturates.
    Either way the box is pulled in by :data:`_BOUND_MARGIN`, so ``u`` stays
    finite. The objective's value is the same function of the point whatever
    ``w`` is: the map only changes the coordinates the minimiser moves in.
    """

    def __init__(self, problem: FittingProblem, *, reflect: bool) -> None:
        size = int(problem.free_size)
        self.reflect = bool(reflect)
        self.kinds: list[str] = [UNCONSTRAINED] * size
        self.bounds: list[tuple[float | None, float | None]] = [(None, None)] * size
        self._pieces: list[
            tuple[slice, Any, float, np.ndarray, np.ndarray | None, bool, float, float]
        ] = []
        for where, bijection, lower, boxed, scale in _bounded_entries(problem):
            low, high = _BOUND_MARGIN, (1.0 - _BOUND_MARGIN) if boxed else math.inf
            log_width = _log_width(lower, scale) if boxed else None
            self._pieces.append((where, bijection, lower, scale, log_width, boxed, low, high))
            for i in range(where.start, where.stop):
                self.kinds[i] = CONSTRAINED
                self.bounds[i] = (low, high if boxed else None)

    @property
    def bounds_argument(self) -> list[tuple[float | None, float | None]] | None:
        """What to pass as ``scipy.optimize.minimize(bounds=)``."""
        return None if self.reflect or not self._pieces else self.bounds

    def to_w(self, u: np.ndarray) -> np.ndarray:
        """``u`` to ``w``, a bounded coordinate clipped strictly inside its box."""
        w = np.array(u, dtype=float).reshape(-1)
        for where, bijection, lower, scale, _, boxed, low, high in self._pieces:
            theta = np.asarray(bijection.constrain(w[where]), dtype=float).reshape(-1)
            position = _box_position(theta, lower, scale) if boxed else (theta - lower) / scale
            w[where] = np.clip(position, low, high)
        return w

    def from_w(self, w: np.ndarray) -> np.ndarray:
        """``w`` to ``u``; a bounded coordinate is folded and clipped inside first."""
        u = np.array(w, dtype=float).reshape(-1)
        for where, bijection, lower, scale, log_width, boxed, low, high in self._pieces:
            position = u[where]
            if self.reflect:
                if boxed:
                    position = np.mod(position, 2.0)
                    position = np.where(position > 1.0, 2.0 - position, position)
                else:
                    position = np.abs(position)
            position = np.clip(position, low, high)
            if log_width is None:
                theta = lower + position * scale
            else:
                theta = lower * np.exp(position * log_width)
            u[where] = np.asarray(bijection.unconstrain(theta), dtype=float).reshape(-1)
        return u


def saturated_bounds(
    problem: FittingProblem,
    unconstrained: Any,
    *,
    tolerance: float = SATURATION_TOLERANCE,
) -> tuple[str, ...]:
    """The free labels whose value at *unconstrained* sits at a bound of its support.

    A coordinate whose bijection is a ``Logit(lower, upper)`` box counts when
    its position in the box, on ``[0, 1]``, lies within ``tolerance`` of
    either end. The position is measured as the ``"scipy"`` route moves the
    coordinate: ``log(theta / lower) / log(upper / lower)`` for a positive box
    spanning a decade or more (``upper >= 10 * lower``, whatever the prior's
    family), and ``(theta - lower) / (upper - lower)`` for every other box.
    One whose bijection is a ``Log(lower)`` half-line counts when
    it lies within ``tolerance * (reference - lower)`` above the floor, the
    reference being :attr:`FittingProblem.reference_values
    <ampere.core.dataset.FittingProblem.reference_values>`' entry (the prior
    median unless the user set one; ``max(1, |lower|)`` stands in when it is
    not above the floor). The identity and any bijection without known
    bounds never count.

    An optimiser that ends here has run its line search into a bound: the
    point may be a corner of the box rather than a mode, with the posterior
    flat (or still rising) towards the edge in that direction. It is the check
    :func:`optimise`'s ``"scipy"`` route runs on its converged point before it
    warns with :class:`~ampere.inference.BoundSaturationWarning`, and the one a
    caller deciding whether to start a sampler from an
    :class:`~ampere.results.Optimum` should run (an ensemble ball drawn at a
    bound collapses onto it).

    Parameters
    ----------
    problem
        The composed problem.
    unconstrained
        A packed unconstrained vector — typically ``optimum.unconstrained``.
    tolerance
        The fraction of the box (in the measure above) or of the half-line's
        scale, in ``[0, 0.5)``.

    Returns
    -------
    tuple[str, ...]
        The saturated coordinates' :meth:`free labels
        <ampere.core.parameter.ParameterSet.free_labels>`, in layout order;
        empty when none is.
    """
    tolerance = float(tolerance)
    if not 0.0 <= tolerance < 0.5:
        raise EngineError(
            f"saturated_bounds: tolerance is a fraction of a bound's scale in [0, 0.5), got "
            f"{tolerance}."
        )
    u = np.asarray(unconstrained, dtype=float).reshape(-1)
    if u.size != problem.free_size:
        raise EngineError(
            f"saturated_bounds: the vector has {u.size} entries but the problem has "
            f"{problem.free_size} free coordinates."
        )
    labels = problem.parameters.free_labels()
    theta = problem.constrain(u)
    flagged = np.zeros(u.size, dtype=bool)
    for where, _, lower, boxed, scale in _bounded_entries(problem):
        if boxed:
            position = _box_position(theta[where], lower, scale)
            flagged[where] = (position <= tolerance) | (position >= 1.0 - tolerance)
        else:
            flagged[where] = (theta[where] - lower) / scale <= tolerance
    return tuple(label for label, hit in zip(labels, flagged, strict=True) if hit)


def _warn_if_saturated(problem: FittingProblem, unconstrained: np.ndarray, route: str) -> None:
    """Warn once, naming every coordinate :func:`saturated_bounds` finds."""
    saturated = saturated_bounds(problem, unconstrained)
    if not saturated:
        return
    warnings.warn(
        f"optimise({route!r}): the optimum sits at a bound of the support in "
        f"{len(saturated)} coordinate(s): {', '.join(saturated)}. The line search ran to the "
        f"bound, so the point may be a corner of the box rather than a mode: the posterior is "
        f"flat, or still rising, towards the edge in that direction. An absent component's "
        f"abundance at its floor is the harmless case; otherwise check those priors, and do not "
        f"start an ensemble around this point (its ball collapses onto the bound). "
        f"ampere.inference.saturated_bounds(problem, optimum.unconstrained, tolerance=...) "
        f"re-runs the check at another tolerance (default {SATURATION_TOLERANCE:g} of the "
        f"bound's scale).",
        BoundSaturationWarning,
        stacklevel=4,
    )


def finite_difference_hessian(
    function: Callable[[np.ndarray], float], point: np.ndarray
) -> np.ndarray:
    """The Hessian of a scalar *function* at *point*, by central differences.

    Two passes: the diagonal at a fixed step first, to learn each coordinate's
    curvature scale ``1/sqrt(|H_ii|)``, then the full matrix at a step of 5 %
    of that scale (clipped to ``[1e-6, 1e-1]``) — so a posterior a thousand
    times narrower than unit width in ``u`` is not differenced across its
    whole width, and a broad one is not differenced into rounding noise. No
    new dependency, which is the ruling (``inference.md`` §10b).
    """
    x = np.asarray(point, dtype=float).reshape(-1)
    n = x.size
    f0 = function(x)

    def diagonal(step: np.ndarray) -> np.ndarray:
        out = np.empty(n)
        for i in range(n):
            e = np.zeros(n)
            e[i] = step[i]
            out[i] = (function(x + e) - 2.0 * f0 + function(x - e)) / step[i] ** 2
        return out

    first = diagonal(np.full(n, 1e-3))
    with np.errstate(divide="ignore", invalid="ignore"):
        scale = np.where(
            np.isfinite(first) & (np.abs(first) > 0), 1.0 / np.sqrt(np.abs(first)), 1.0
        )
    step = np.clip(0.05 * scale, 1e-6, 1e-1)
    hessian = np.empty((n, n))
    hessian[np.diag_indices(n)] = diagonal(step)
    for i in range(n):
        for j in range(i + 1, n):
            ei = np.zeros(n)
            ej = np.zeros(n)
            ei[i] = step[i]
            ej[j] = step[j]
            value = (
                function(x + ei + ej)
                - function(x + ei - ej)
                - function(x - ei + ej)
                + function(x - ei - ej)
            ) / (4.0 * step[i] * step[j])
            hessian[i, j] = hessian[j, i] = value
    return hessian


class DifferencedHessian(NamedTuple):
    """What :func:`gradient_difference_hessian` returns."""

    #: The symmetrised Hessian.
    hessian: np.ndarray
    #: Two estimates that would be equal without rounding: the lower and the
    #: upper triangle, each mirrored (for one parameter, the two steps').
    halves: tuple[np.ndarray, np.ndarray]
    #: ``max |R_ij - R_ji| / sqrt(|H_ii H_jj|)`` over the rows ``R`` as differenced;
    #: infinite where a coordinate's scale was not found.
    asymmetry: float
    #: Calls of the gradient.
    calls: int


def _asymmetry(one: np.ndarray, other: np.ndarray) -> float:
    """The largest ``|one - other|``, scaled by the diagonal; infinite if not finite."""
    if not (np.all(np.isfinite(one)) and np.all(np.isfinite(other))):
        return math.inf
    scale = np.sqrt(np.abs(np.diag(one)))
    difference = np.abs(one - other)
    with np.errstate(divide="ignore", invalid="ignore"):
        scaled = np.where(difference > 0, difference / np.outer(scale, scale), 0.0)
    return float(np.max(scaled))


def gradient_difference_hessian(
    gradient: Callable[[np.ndarray], np.ndarray], point: np.ndarray
) -> DifferencedHessian:
    """The Hessian at *point*, by central differences of *gradient*.

    For a density with a gradient and no second derivative (W8.38). Each row is
    ``(g(u + h e_i) - g(u - h e_i)) / 2h`` with ``h = 1e-4 max(1, |u_i|)``:
    ``2 k`` calls for ``k`` parameters. Two things ask for more.

    * **A coordinate narrower than a hundred steps** (by its curvature scale
      ``1/sqrt(|H_ii|)``) is taken again at a thousandth of that scale, up to four
      times.
    * **Rows that disagree**, by a scaled asymmetry above ``1e-6``, are all taken
      once more ten times wider, within :data:`_WIDEST_STEP`, and the more
      symmetric set is kept. One parameter has no asymmetry, so it always takes
      both steps and compares them.

    So ``4 k`` calls are usual at high signal-to-noise and ``12 k`` the most. A step
    is never widened for being small beside the curvature scale, only to escape
    rounding. A gradient whose every value is a float32 is taken to have been
    computed in float32, and gets the wider limits.
    """
    x = np.asarray(point, dtype=float).reshape(-1)
    n = x.size
    size = np.maximum(1.0, np.abs(x))
    calls = 0
    single = True

    def difference(rows: np.ndarray, step: np.ndarray, wanted: np.ndarray) -> None:
        nonlocal calls, single
        for i in np.flatnonzero(wanted):
            up, down = x.copy(), x.copy()
            up[i] += step[i]
            down[i] -= step[i]
            above, below = (np.asarray(gradient(at), dtype=float) for at in (up, down))
            with np.errstate(over="ignore", invalid="ignore"):
                single = single and all(
                    np.array_equal(g, g.astype(np.float32)) for g in (above, below)
                )
            rows[i] = (above - below) / (up[i] - down[i])
            calls += 2

    def scale_of(rows: np.ndarray) -> np.ndarray:
        curvature = np.abs(np.diag(rows))
        usable = np.isfinite(curvature) & (curvature > 0)
        return np.where(usable, 1.0 / np.sqrt(np.where(usable, curvature, 1.0)), math.inf)

    step = _GRADIENT_STEP * size
    rows = np.empty((n, n))
    difference(rows, step, np.ones(n, dtype=bool))
    for _ in range(_STEP_ROUNDS):
        scale = scale_of(rows)
        # A step below the coordinate's own rounding would difference nothing.
        narrowed = np.maximum(_STEP_NARROWED * scale, 1e3 * np.spacing(np.abs(x)))
        wanted = (step > _STEP_TOO_WIDE * scale) & (narrowed < step)
        if not wanted.any():
            break
        step = np.where(wanted, narrowed, step)
        difference(rows, step, wanted)
    scale = scale_of(rows)
    settled = not np.any(step > _STEP_TOO_WIDE * scale)

    asymmetry = _asymmetry(rows, rows.T)
    halves = (np.tril(rows) + np.tril(rows, -1).T, np.triu(rows) + np.triu(rows, 1).T)
    if n == 1 or asymmetry > _ASYMMETRY_REDONE:
        of_size, of_scale = _WIDEST_STEP_SINGLE if single else _WIDEST_STEP
        factor = of_size / _GRADIENT_STEP
        wider = np.minimum(factor * step, np.minimum(of_size * size, of_scale * scale))
        wanted = wider > step
        if wanted.any():
            again = rows.copy()
            difference(again, np.where(wanted, wider, step), wanted)
            if n == 1:
                halves, asymmetry = (rows, again), _asymmetry(rows, again)
                rows = again if asymmetry > _ASYMMETRY_REDONE else rows
            elif _asymmetry(again, again.T) < asymmetry:
                rows, asymmetry = again, _asymmetry(again, again.T)
                halves = (np.tril(rows) + np.tril(rows, -1).T, np.triu(rows) + np.triu(rows, 1).T)
    return DifferencedHessian(
        0.5 * (rows + rows.T), halves, asymmetry if settled else math.inf, calls
    )


def _covariance_spread(halves: tuple[np.ndarray, np.ndarray], offset: np.ndarray) -> float:
    """How far apart the covariances of two estimates of a density's Hessian are.

    The larger of the greatest relative difference of their standard deviations
    and the greatest difference of their correlations, *offset* being the
    Jacobian term's Hessian. Infinite where either is not a covariance.
    """
    found: list[tuple[np.ndarray, np.ndarray]] = []
    for half in halves:
        covariance, _ = covariance_from_hessian(offset - half)
        if covariance is None:
            return math.inf
        widths = np.sqrt(np.diag(covariance))
        found.append((widths, covariance / np.outer(widths, widths)))
    (one, first), (other, second) = found
    return float(max(np.max(np.abs(one / other - 1.0)), np.max(np.abs(first - second))))


def covariance_from_hessian(hessian: Any) -> tuple[np.ndarray | None, str | None]:
    """``(inverse, None)`` for a positive-definite Hessian, else ``(None, reason)``.

    *hessian* is that of the **negated** objective (so a mode has a positive
    definite one). A non-finite entry, a non-positive eigenvalue, or one below
    :data:`_EIGENVALUE_FLOOR` times the largest is refused by name — the
    memo's "refusal by name" — rather than regularised, because a regularised
    inverse around a saddle or a ridge would hand a sampler a confident ball
    in a direction the posterior does not constrain.
    """
    matrix = np.asarray(hessian, dtype=float)
    if not np.all(np.isfinite(matrix)):
        return None, (
            "the Hessian of the negative log-posterior at the mode has non-finite entries (the "
            "mode sits against a region the model cannot score, or the density overflowed)"
        )
    matrix = 0.5 * (matrix + matrix.T)
    eigenvalues = np.linalg.eigvalsh(matrix)
    largest = float(np.max(np.abs(eigenvalues))) if eigenvalues.size else 0.0
    smallest = float(np.min(eigenvalues)) if eigenvalues.size else 0.0
    if largest == 0.0 or smallest <= _EIGENVALUE_FLOOR * largest:
        kind = "negative" if smallest < 0 else "zero (to finite precision)"
        return None, (
            f"the Hessian of the negative log-posterior at the mode is not positive definite: "
            f"its smallest eigenvalue is {smallest:.3g} ({kind}) against a largest of "
            f"{largest:.3g}, so the point is a saddle or lies on a ridge the posterior does not "
            f"constrain, and no covariance is reported rather than a regularised one"
        )
    return np.linalg.inv(matrix), None


# ---------------------------------------------------------------------------
# The entry point
# ---------------------------------------------------------------------------


def optimise(
    problem: FittingProblem,
    *,
    method: str = "auto",
    starts: int = 8,
    seed: int | None = None,
    **options: Any,
) -> Optimum:
    """A point estimate of *problem*'s constrained-space posterior mode.

    Parameters
    ----------
    problem
        The composed problem.
    method
        ``"scipy"``, ``"map"``, ``"vi"`` or ``"auto"`` (module docstring).
    starts
        Independent starts drawn from the joint prior; the best by objective
        is kept and every one summarised in :attr:`Optimum.starts`. The
        ``"vi"`` route fits one guide, from the best start after a short scipy
        polish.
    seed
        Seed for the start draws. ``None`` takes them from the problem's own
        seed, on the ``"optimise.initialisation"`` stream, so a seeded problem
        optimises reproducibly without one.
    **options
        Route-specific settings, refused by name when the route does not know
        them. ``"scipy"``: ``minimiser`` (default ``"Powell"``; any
        :func:`scipy.optimize.minimize` method, ``"L-BFGS-B"`` the usual
        alternative), ``tol``, ``minimiser_options`` (passed as ``options=``).
        ``"map"``: ``steps`` (the iteration budget, default 500),
        ``learning_rate`` (Adam's, default 0.05). ``"vi"``: ``steps``
        (default 2000), ``learning_rate`` (default 0.01), ``draws`` (default
        200).

    Returns
    -------
    Optimum
        The mode in both coordinate systems, the density at it in both
        conventions, the covariance or a named refusal, and provenance.
    """
    if method not in OPTIMISE_METHODS:
        raise EngineError(
            f"optimise does not know the method {method!r}. Available: "
            f"{', '.join(OPTIMISE_METHODS)}. 'scipy' runs on every backend without gradients; "
            f"'map' and 'vi' need a native differentiable (torch or jax) problem."
        )
    if int(starts) < 1:
        raise EngineError(f"optimise needs at least one start, got {starts}.")
    if problem.free_size == 0:
        raise EngineError(
            f"optimise has nothing to optimise: this problem declares no free parameters "
            f"(every one of {list(problem.parameters.names)} is fixed)."
        )
    route = _resolve(problem, method)
    rng = (
        problem.rng("optimise.initialisation") if seed is None else np.random.default_rng(int(seed))
    )
    positions = draw_prior_positions(
        problem, int(starts), rng, problem.log_prob, who=f"optimise({route!r})"
    )
    if route == "scipy":
        return _scipy_route(problem, positions, dict(options))
    if route == "map":
        return _map_route(problem, positions, dict(options))
    return _vi_route(problem, positions, dict(options))


def _resolve(problem: FittingProblem, method: str) -> str:
    """Which route *method* means for *problem*, refusing a native one by name."""
    from ampere.core.realisation import registered_realisations

    native = _has_gradient(problem) and problem.backend in registered_realisations()
    if method == "auto":
        return "map" if native else "scipy"
    if method in ("map", "vi") and not native:
        why = (
            f"its backend is {problem.backend!r}, which has no differentiable realisation"
            if problem.backend not in registered_realisations()
            else f"it is not differentiable ({_non_differentiable_parts(problem)})"
        )
        raise EngineError(
            f"optimise(method={method!r}) needs a gradient through ampere.core.realise, and this "
            f"problem cannot supply one: {why}. Use method='scipy', which optimises the same "
            f"constrained-space density without gradients on every backend, or build the problem "
            f"from ampere.backends.torch or ampere.backends.jax pieces."
        )
    return method


def _check_options(route: str, options: Mapping[str, Any], known: frozenset[str]) -> None:
    unknown = sorted(set(options) - known)
    if unknown:
        raise EngineError(
            f"optimise(method={route!r}) does not take the option(s) {unknown}. It takes: "
            f"{', '.join(sorted(known)) or '(none)'}."
        )


def start_hash(u: np.ndarray) -> str:
    """:func:`hash_of` of a start vector, as :class:`StartSummary` records it."""
    return hash_of([float(v) for v in np.asarray(u, dtype=float).reshape(-1)])


def build_optimum(
    problem: FittingProblem,
    *,
    route: str,
    unconstrained: np.ndarray,
    covariance: np.ndarray | None,
    refusal: str | None,
    converged: bool,
    message: str,
    evaluations: int,
    starts: tuple[StartSummary, ...],
    coordinates: tuple[str, ...] | None = None,
) -> Optimum:
    """Assemble an :class:`Optimum` at *unconstrained*, scoring both conventions.

    Both densities are recomputed here on the numpy contract path rather than
    taken from the optimiser, so every route reports them the same way and a
    native route's float32/float64 rounding cannot make two routes' numbers
    disagree about the same point.
    """
    u = np.asarray(unconstrained, dtype=float).reshape(-1)
    theta = problem.constrain(u)
    values = problem.parameters.unpack(theta)
    free = problem.parameters.free_names
    constrained = {
        name: (
            float(np.asarray(values[name]))
            if np.ndim(values[name]) == 0
            else np.asarray(values[name], dtype=float)
        )
        for name in free
    }
    return Optimum(
        route=route,
        backend=problem.backend,
        free_names=tuple(free),
        free_labels=tuple(problem.parameters.free_labels()),
        unconstrained=u,
        constrained=constrained,
        log_prob_constrained=float(problem.log_prob(theta)),
        log_prob_unconstrained=float(problem.log_prob_unconstrained(u)),
        covariance=covariance,
        covariance_refusal=refusal,
        converged=bool(converged),
        message=message,
        evaluations=int(evaluations),
        starts=starts,
        provenance=provenance_attrs(problem, engine=f"optimise.{route}"),
        coordinates=() if coordinates is None else coordinates,
    )


# ---------------------------------------------------------------------------
# Route 1: scipy on the numpy path
# ---------------------------------------------------------------------------


def _scipy_route(
    problem: FittingProblem, positions: np.ndarray, options: dict[str, Any]
) -> Optimum:
    from scipy.optimize import minimize

    _check_options("scipy", options, _SCIPY_OPTIONS)
    minimiser = str(options.get("minimiser", DEFAULT_MINIMISER))
    tol = float(options.get("tol", DEFAULT_TOLERANCE))
    minimiser_options = dict(options.get("minimiser_options") or {})
    objective = constrained_objective(problem)
    calls = 0

    def negative(u: np.ndarray) -> float:
        nonlocal calls
        calls += 1
        value = objective(u)
        # scipy's minimisers read +inf as "worse than anything", which is what
        # a point the model cannot score is; NaN would poison a line search.
        return -value if math.isfinite(value) else math.inf

    # Bounded coordinates move in their normalised constrained value (W7.6):
    # in u, a box's sigmoid saturates and a line search runs out to where the
    # objective goes flat, ending at a corner. The box is passed as bounds= to
    # a projected minimiser and folded in by reflection for every other one
    # (_PROJECTED_MINIMISERS says why). The objective's value is the same
    # function of the point in either coordinate system.
    coordinates = _Coordinates(problem, reflect=minimiser.lower() not in _PROJECTED_MINIMISERS)
    bounds = coordinates.bounds_argument

    def negative_w(w: np.ndarray) -> float:
        return negative(coordinates.from_w(w))

    summaries: list[StartSummary] = []
    best: Any = None
    best_u: np.ndarray | None = None
    for theta in positions:
        u0 = problem.unconstrain(theta)
        result = minimize(
            negative_w,
            coordinates.to_w(u0),
            method=minimiser,
            tol=tol,
            bounds=bounds,
            options=minimiser_options,
        )
        value = -float(result.fun)
        status = "converged" if bool(result.success) else f"not converged: {result.message}"
        if not math.isfinite(value):
            status = f"failed: the optimiser ended where the density is {value}"
        summaries.append(StartSummary(start_hash(u0), value, status))
        if math.isfinite(value) and (best is None or value > -float(best.fun)):
            best = result
            best_u = coordinates.from_w(np.asarray(result.x, dtype=float))
    if best is None:
        raise EngineError(
            f"optimise('scipy'): none of the {len(positions)} starts ended at a point the "
            f"problem can score. problem.failure_summary() says why:\n{problem.failure_summary()}"
        )
    assert best_u is not None
    mode = best_u
    before = calls
    # The covariance stays in u (results.md §4): at a bound-adjacent optimum
    # this Hessian is flat in the saturated direction and may be refused,
    # which is the degenerate case the warning below names.
    hessian = finite_difference_hessian(lambda u: -objective(u), mode)
    covariance, refusal = covariance_from_hessian(hessian)
    _warn_if_saturated(problem, mode, "scipy")
    return build_optimum(
        problem,
        route="scipy",
        unconstrained=mode,
        covariance=covariance,
        refusal=refusal,
        converged=bool(best.success),
        message=f"scipy.optimize.minimize({minimiser!r}): {best.message}",
        evaluations=before + _hessian_calls(mode.size),
        starts=tuple(summaries),
        coordinates=tuple(coordinates.kinds),
    )


# ---------------------------------------------------------------------------
# The Jacobian term, for the native routes
# ---------------------------------------------------------------------------


def jacobian_term(problem: FittingProblem, u: np.ndarray) -> float:
    """``Σ log|dθ/du|`` at *u* — what the realised density carries and a MAP must not.

    :func:`~ampere.inference.engine.unconstrained_jacobian_correction`, the one
    place that knows the formula, for one vector. ``0`` where the prior itself
    is not finite, so the term cannot turn the realised ``-inf`` into ``nan``.
    """
    value = float(unconstrained_jacobian_correction(problem, u)[0])
    return value if math.isfinite(value) else 0.0


def jacobian_gradient(problem: FittingProblem, u: np.ndarray) -> np.ndarray:
    """The gradient of :func:`jacobian_term` at *u*, by central differences.

    The term is a smooth elementwise function of ``u`` that touches no model
    and no data, so ``2 n`` evaluations cost microseconds and a step of
    ``1e-5 max(1, |u_i|)`` leaves an error near ``1e-10``.
    """
    x = np.asarray(u, dtype=float).reshape(-1)
    out = np.empty(x.size)
    for i in range(x.size):
        h = 1e-5 * max(1.0, abs(x[i]))
        up = x.copy()
        down = x.copy()
        up[i] += h
        down[i] -= h
        out[i] = (jacobian_term(problem, up) - jacobian_term(problem, down)) / (2.0 * h)
    return out


def _gradient_converged(gradient: np.ndarray, value: float) -> bool:
    """A native optimiser's convergence test: a finite point with a vanishing gradient."""
    return bool(
        math.isfinite(value)
        and np.all(np.isfinite(gradient))
        and float(np.max(np.abs(gradient))) < _GRADIENT_TOLERANCE
    )


#: A native optimiser has converged when every component of the objective's
#: gradient in ``u`` is below this — about a thousandth of a posterior
#: standard deviation's worth of log-density slope for a well-scaled problem.
_GRADIENT_TOLERANCE = 1e-3

#: The native routes' options and their defaults.
_MAP_DEFAULTS: dict[str, Any] = {"steps": 500, "learning_rate": 0.05}


# ---------------------------------------------------------------------------
# Route 2: the gradient MAP through realise
# ---------------------------------------------------------------------------


def _map_route(problem: FittingProblem, positions: np.ndarray, options: dict[str, Any]) -> Optimum:
    from ampere.core.realisation import realise

    _check_options("map", options, frozenset(_MAP_DEFAULTS))
    settings = {**_MAP_DEFAULTS, **options}
    steps = int(settings["steps"])
    learning_rate = float(settings["learning_rate"])
    if steps < 1 or learning_rate <= 0:
        raise EngineError(
            f"optimise('map') needs steps >= 1 and a positive learning_rate, got {steps} and "
            f"{learning_rate}."
        )
    _warn_approximate_jacobian("optimise('map')", problem)
    realised = realise(problem)
    if problem.backend == "torch":
        fit, hessian, gradient = _torch_fit, _torch_hessian, _torch_gradient
    elif problem.backend == "jax":
        fit, hessian, gradient = _jax_fit, _jax_hessian, _jax_gradient
    else:  # a third registered realisation: the scipy route is the honest answer
        raise EngineError(
            f"optimise('map') knows how to drive the torch and jax realisations; this problem's "
            f"backend is {problem.backend!r}. Use method='scipy'."
        )
    summaries: list[StartSummary] = []
    best: tuple[float, np.ndarray, bool, str] | None = None
    evaluations = 0
    for theta in positions:
        u0 = problem.unconstrain(theta)
        u, value, converged, message, calls = fit(problem, realised, u0, steps, learning_rate)
        evaluations += calls
        status = "converged" if converged else f"not converged: {message}"
        if not math.isfinite(value):
            status = f"failed: the optimiser ended where the density is {value}"
        summaries.append(StartSummary(start_hash(u0), value, status))
        if math.isfinite(value) and (best is None or value > best[0]):
            best = (value, u, converged, message)
    if best is None:
        raise EngineError(
            f"optimise('map'): none of the {len(positions)} starts ended at a point the "
            f"problem can score. problem.failure_summary() says why:\n{problem.failure_summary()}"
        )
    _, mode, converged, message = best
    # The negated objective's Hessian: -(H[log_prob_unconstrained] - H[J]),
    # the first by the backend's autodiff, the second by finite differences
    # of the numpy-path term (module docstring: the term is cheap and smooth).
    differenced: DifferencedHessian | None = None
    cause = ""
    try:
        density_curvature = hessian(realised, mode)
    except ForeignDerivativeError as error:
        # A foreign function's declared Jacobian is itself a host call, so the
        # density has a gradient and no autodiff Hessian (W8.0): the scipy
        # route's finite differences, on the same density.
        warnings.warn(
            f"ampere: optimise('map') has no exact Hessian for its covariance, and took finite "
            f"differences of the density instead: {error} The mode is not affected. If the "
            f"routine is noisy or computes in float32, those widths can be wrong: take them from "
            f"a sampler (NUTSEngine, EmceeEngine), or write the routine in the backend's own "
            f"arithmetic, which has a Hessian.",
            HessianFallbackWarning,
            stacklevel=3,  # optimise()'s caller
        )
        density_curvature = finite_difference_hessian(
            lambda u: float(problem.log_prob_unconstrained(u)), mode
        )
    except Exception as error:
        if not _lacks_second_derivative(error):
            raise
        differenced = gradient_difference_hessian(gradient(realised), mode)
        density_curvature = differenced.hessian
        evaluations += differenced.calls
        cause = _where_raised(error)
    jacobian_curvature = finite_difference_hessian(lambda u: jacobian_term(problem, u), mode)
    curvature = -(density_curvature - jacobian_curvature)
    covariance, refusal = covariance_from_hessian(curvature)
    if differenced is not None:
        spread = (
            None
            if covariance is None
            else _covariance_spread(differenced.halves, jacobian_curvature)
        )
        _warn_differenced(differenced, spread, cause)
        message = f"{message}; {_differenced_clause(differenced, spread)}"
    return build_optimum(
        problem,
        route="map",
        unconstrained=mode,
        covariance=covariance,
        refusal=refusal,
        converged=converged,
        message=message,
        evaluations=evaluations,
        starts=tuple(summaries),
    )


def _lacks_second_derivative(error: Exception) -> bool:
    """Whether *error* says that a density with a gradient has no autodiff Hessian.

    By what the backends raise, not by a list of solvers: ampere's own
    :class:`~ampere.core.exceptions.CapabilityError` and both backends' missing
    rules are ``NotImplementedError``, and jax refuses a ``custom_vjp`` under
    forward mode with a ``TypeError``. **What raises nothing is not found**: torch
    returns a wrong Hessian, silently, through a user's own function marked
    ``once_differentiable``, because it never visits that decorator's refusal.
    """
    return isinstance(error, NotImplementedError) or (
        isinstance(error, TypeError) and "custom_vjp" in str(error)
    )


def _where_raised(error: Exception) -> str:
    """*error* with its type and the function it came from, so that a bug shows as one."""
    origin = error.__cause__ or error
    trace = origin.__traceback__
    where = ""
    while trace is not None:
        frame = trace.tb_frame
        where = f", raised in {frame.f_globals.get('__name__', '?')}.{frame.f_code.co_name}"
        trace = trace.tb_next
    return f"{type(origin).__name__}{where}: {error}"


def _is_approximate(differenced: DifferencedHessian, spread: float) -> bool:
    """Whether a covariance of that *spread* is to be called approximate."""
    return spread > _APPROXIMATE or not math.isfinite(differenced.asymmetry)


def _differenced_clause(differenced: DifferencedHessian, spread: float | None) -> str:
    """What :attr:`Optimum.message` keeps of :func:`_warn_differenced`'s warning, same figures."""
    source = f"central differences of the gradient ({differenced.calls} gradient calls)"
    if spread is None:
        return f"covariance refused, from {source}, scaled asymmetry {differenced.asymmetry:.0e}"
    if _is_approximate(differenced, spread):
        return f"approximate covariance from {source}, two estimates disagree by up to {spread:.0e}"
    return f"covariance from {source}, two estimates agree to {spread:.0e}"


def _warn_differenced(differenced: DifferencedHessian, spread: float | None, cause: str) -> None:
    """Say, once a fit, that the covariance came from differences, and how good it is (W8.38).

    *spread* is :func:`_covariance_spread`'s, or ``None`` for a refused covariance.
    """
    if spread is None:
        accuracy = (
            f"The covariance is refused, for the reason in covariance_refusal; the scaled "
            f"asymmetry of the differences is {differenced.asymmetry:.0e}."
        )
    elif _is_approximate(differenced, spread):
        accuracy = (
            f"The covariance is approximate: two estimates of it from those differences disagree "
            f"by up to {spread:.0e} in the standard deviations (relative) and correlations, and "
            f"it is no better than that. Take the widths from a sampler if they matter."
        )
    else:
        accuracy = (
            f"Two estimates of the covariance from those differences agree to {spread:.0e} in the "
            f"standard deviations (relative) and correlations."
        )
    warnings.warn(
        f"ampere: optimise('map') has no exact Hessian for its covariance, and took central "
        f"differences of the gradient ({differenced.calls} gradient calls) instead. The mode is "
        f"not affected. {accuracy} The cause: {cause}",
        HessianFallbackWarning,
        # The user's own line. Python's default filter shows equal messages from
        # one line once, so a line of ampere's would silence later fits; equal
        # messages from fits on one line of the user's are still shown once.
        skip_file_prefixes=(_PACKAGE,),
    )


def _torch_fit(
    problem: FittingProblem, realised: Any, u0: np.ndarray, steps: int, learning_rate: float
) -> tuple[np.ndarray, float, bool, str, int]:
    """``torch.optim.LBFGS`` from *u0*, with Adam as the fallback.

    The Jacobian term enters each closure call **linearised at the current
    point** — ``J(u₀) + (u - u₀)·∇J(u₀)`` with ``u₀`` the detached iterate —
    so the closure's value is the objective exactly and its gradient is the
    objective's exactly, which is all L-BFGS's line search reads.

    The fallback is :func:`_quasi_newton_then_adam`'s: Adam from the best
    finite point L-BFGS reached (or the start), then L-BFGS again to polish.
    """
    import torch  # pyrefly: ignore[missing-import] -- optional extra

    calls = 0

    def negative(u: Any) -> Any:
        nonlocal calls
        calls += 1
        here = u.detach().cpu().numpy().astype(float)
        term = torch.as_tensor(jacobian_term(problem, here), dtype=u.dtype)
        slope = torch.as_tensor(jacobian_gradient(problem, here), dtype=u.dtype)
        density = realised.log_prob_unconstrained(u)
        return -(density - term - torch.dot(u - u.detach(), slope))

    def state(u: np.ndarray) -> tuple[float, np.ndarray]:
        v = torch.tensor(u, dtype=torch.float64, requires_grad=True)
        loss = negative(v)
        if not bool(torch.isfinite(loss)):
            return -math.inf, np.full(u.size, math.nan)
        (grad,) = torch.autograd.grad(loss, v)
        return -float(loss.detach()), grad.detach().cpu().numpy().astype(float)

    def quasi_newton(u: np.ndarray) -> tuple[np.ndarray, str]:
        v = torch.tensor(u, dtype=torch.float64, requires_grad=True)
        lbfgs = torch.optim.LBFGS(
            [v],
            lr=1.0,
            max_iter=steps,
            tolerance_grad=_GRADIENT_TOLERANCE * 1e-2,
            tolerance_change=1e-12,
            history_size=20,
            line_search_fn="strong_wolfe",
        )

        def closure() -> Any:
            lbfgs.zero_grad()
            loss = negative(v)
            loss.backward()
            return loss

        try:
            lbfgs.step(closure)
        except RuntimeError as error:  # a non-finite line search, typically
            return u, f"torch.optim.LBFGS raised {error}"
        return v.detach().cpu().numpy().astype(float), "torch.optim.LBFGS"

    def adam(u: np.ndarray) -> np.ndarray:
        v = torch.tensor(u, dtype=torch.float64, requires_grad=True)
        optimiser = torch.optim.Adam([v], lr=learning_rate)
        for _ in range(steps):
            optimiser.zero_grad()
            loss = negative(v)
            if not bool(torch.isfinite(loss)):
                break
            loss.backward()
            optimiser.step()
        return v.detach().cpu().numpy().astype(float)

    u, value, converged, message = _quasi_newton_then_adam(
        np.asarray(u0, dtype=float),
        state,
        quasi_newton,
        adam,
        "torch.optim.Adam",
        learning_rate,
        steps,
    )
    return u, value, converged, message, calls


def _quasi_newton_then_adam(
    u0: np.ndarray,
    state: Callable[[np.ndarray], tuple[float, np.ndarray]],
    quasi_newton: Callable[[np.ndarray], tuple[np.ndarray, str]],
    adam: Callable[[np.ndarray], np.ndarray],
    adam_name: str,
    learning_rate: float,
    steps: int,
) -> tuple[np.ndarray, float, bool, str]:
    """The native routes' one strategy: quasi-Newton, Adam if it fails, quasi-Newton again.

    A quasi-Newton method started from a prior draw takes its first step with
    an identity inverse Hessian, which on a posterior whose curvature is
    ``1e4`` in some direction is a step of thousands of units — straight into a
    saturated bijection where the density is ``-inf``, after which the line
    search gives up. Adam's step is bounded by its learning rate whatever the
    gradient, so it walks the same start into the bulk reliably; but it never
    *converges* by a gradient test there, because it oscillates at the scale
    of its learning rate. So the fallback is Adam to get close and the
    quasi-Newton method again to finish, and the message records every leg.
    """
    u, name = quasi_newton(u0)
    value, grad = state(u)
    if _gradient_converged(grad, value):
        return u, value, True, f"{name}: converged"
    restart = u if math.isfinite(value) and np.all(np.isfinite(u)) else u0
    walked = adam(restart)
    walked_value, _ = state(walked)
    if not math.isfinite(walked_value):
        walked = restart
    polished, polish_name = quasi_newton(walked)
    polished_value, polished_grad = state(polished)
    if not math.isfinite(polished_value):
        polished, (polished_value, polished_grad) = walked, state(walked)
    converged = _gradient_converged(polished_grad, polished_value)
    message = (
        f"{name} did not converge (max |gradient| above {_GRADIENT_TOLERANCE}); fallback: "
        f"{adam_name}, lr={learning_rate}, {steps} steps, then {polish_name} again: "
        f"{'converged' if converged else 'not converged'}"
    )
    return polished, polished_value, converged, message


def _torch_hessian(realised: Any, mode: np.ndarray) -> np.ndarray:
    import torch  # pyrefly: ignore[missing-import] -- optional extra

    point = torch.tensor(np.asarray(mode, dtype=float), dtype=torch.float64)
    hessian = torch.autograd.functional.hessian(realised.log_prob_unconstrained, point)
    return np.asarray(hessian.detach().cpu().numpy(), dtype=float)


def _torch_gradient(realised: Any) -> Callable[[np.ndarray], np.ndarray]:
    """The realised density's reverse-mode gradient, numpy in and out."""
    import torch  # pyrefly: ignore[missing-import] -- optional extra

    def gradient(u: np.ndarray) -> np.ndarray:
        point = torch.tensor(u, dtype=torch.float64, requires_grad=True)
        (slope,) = torch.autograd.grad(realised.log_prob_unconstrained(point), point)
        return np.asarray(slope.detach().cpu().numpy(), dtype=float)

    return gradient


def _jax_objective(problem: FittingProblem, realised: Any) -> Callable[[Any], Any]:
    """The negated objective as a jax function, the Jacobian term by callback.

    ``jax.scipy.optimize.minimize`` traces its function, so the numpy-path
    term goes in through :func:`jax.pure_callback` with a custom JVP whose
    tangent is ``∇J · t`` — linear in ``t``, so reverse mode can transpose it
    and ``jax.value_and_grad`` sees the exact gradient.
    """
    import jax  # pyrefly: ignore[missing-import] -- optional extra
    import jax.numpy as jnp  # pyrefly: ignore[missing-import] -- optional extra

    def value(u: Any) -> np.ndarray:
        return np.asarray(jacobian_term(problem, np.asarray(u, dtype=float)), dtype=np.float64)

    def slope(u: Any) -> np.ndarray:
        return np.asarray(jacobian_gradient(problem, np.asarray(u, dtype=float)), dtype=np.float64)

    @jax.custom_jvp
    def term(u: Any) -> Any:
        return jax.pure_callback(value, jax.ShapeDtypeStruct((), jnp.float64), u)

    @term.defjvp
    def _term_jvp(primals: Any, tangents: Any) -> Any:
        (u,) = primals
        (t,) = tangents
        gradient = jax.pure_callback(slope, jax.ShapeDtypeStruct(u.shape, jnp.float64), u)
        return term(u), jnp.dot(gradient, t)

    def negative(u: Any) -> Any:
        return -(realised.log_prob_unconstrained(u) - term(u))

    return negative


def _jax_fit(
    problem: FittingProblem, realised: Any, u0: np.ndarray, steps: int, learning_rate: float
) -> tuple[np.ndarray, float, bool, str, int]:
    """``jax.scipy.optimize.minimize(method="BFGS")`` from *u0*, ``optax.adam`` as the fallback.

    The strategy is :func:`_quasi_newton_then_adam`'s, as on torch.
    """
    import jax  # pyrefly: ignore[missing-import] -- optional extra
    import jax.numpy as jnp  # pyrefly: ignore[missing-import] -- optional extra
    import optax  # pyrefly: ignore[missing-import] -- optional extra
    from jax.scipy.optimize import minimize  # pyrefly: ignore[missing-import] -- optional extra

    negative = _jax_objective(problem, realised)
    value_and_grad = jax.jit(jax.value_and_grad(negative))
    calls = 0

    def state(u: np.ndarray) -> tuple[float, np.ndarray]:
        nonlocal calls
        calls += 1
        loss, grad = value_and_grad(jnp.asarray(u, dtype=jnp.float64))
        value = -float(loss)
        return (value if math.isfinite(value) else -math.inf), np.asarray(grad, dtype=float)

    def quasi_newton(u: np.ndarray) -> tuple[np.ndarray, str]:
        nonlocal calls
        result = minimize(
            negative, jnp.asarray(u, dtype=jnp.float64), method="BFGS", options={"maxiter": steps}
        )
        calls += int(result.nfev) + int(result.njev)
        name = f"jax.scipy.optimize.minimize('BFGS') (status {int(result.status)})"
        return np.asarray(result.x, dtype=float), name

    optimiser = optax.adam(learning_rate)

    @jax.jit
    def step(params: Any, opt_state: Any) -> Any:
        loss, grads = jax.value_and_grad(negative)(params)
        updates, opt_state = optimiser.update(grads, opt_state, params)
        return optax.apply_updates(params, updates), opt_state, loss

    def adam(u: np.ndarray) -> np.ndarray:
        nonlocal calls
        params = jnp.asarray(u, dtype=jnp.float64)
        opt_state = optimiser.init(params)
        for _ in range(steps):
            candidate, candidate_state, loss = step(params, opt_state)
            calls += 1
            if not bool(jnp.isfinite(loss)):
                break
            params, opt_state = candidate, candidate_state
        return np.asarray(params, dtype=float)

    u, value, converged, message = _quasi_newton_then_adam(
        np.asarray(u0, dtype=float), state, quasi_newton, adam, "optax.adam", learning_rate, steps
    )
    return u, value, converged, message, calls


def _jax_hessian(realised: Any, mode: np.ndarray) -> np.ndarray:
    import jax  # pyrefly: ignore[missing-import] -- optional extra
    import jax.numpy as jnp  # pyrefly: ignore[missing-import] -- optional extra

    point = jnp.asarray(np.asarray(mode, dtype=float), dtype=jnp.float64)
    try:
        return np.asarray(jax.hessian(realised.log_prob_unconstrained)(point), dtype=float)
    except NotImplementedError as error:
        if "celerite2" not in str(error):
            raise
        raise CapabilityError(
            f"QuasisepGP's celerite2 provider on jax (the default on a CPU) has a first derivative "
            f"and no second ({error}). QuasisepGP(provider='scan') has an exact Hessian."
        ) from error


def _jax_gradient(realised: Any) -> Callable[[np.ndarray], np.ndarray]:
    """The realised density's reverse-mode gradient, compiled once, numpy in and out."""
    import jax  # pyrefly: ignore[missing-import] -- optional extra
    import jax.numpy as jnp  # pyrefly: ignore[missing-import] -- optional extra

    slope = jax.jit(jax.grad(realised.log_prob_unconstrained))
    return lambda u: np.asarray(slope(jnp.asarray(u, dtype=jnp.float64)), dtype=float)


#: The ``"vi"`` route's options and their defaults (``VIEngine.run``'s own).
_VI_DEFAULTS: dict[str, Any] = {"steps": 2000, "learning_rate": 0.01, "draws": 200}

#: The ``"vi"`` route's scipy polish of its start: evaluations per free parameter.
_VI_POLISH_EVALUATIONS = 200


def _polish(
    problem: FittingProblem,
    objective: Callable[[np.ndarray], float],
    u0: np.ndarray,
    evaluations: int,
) -> np.ndarray | None:
    """A budgeted Powell run up *objective* from *u0*; ``None`` if it ends off the support.

    In the scipy route's mixed coordinates (:class:`_Coordinates`) — bounded
    coordinates in their constrained value with the box passed — for the same
    reason: a line search in ``u`` runs out along a saturating sigmoid. The
    polished point is returned in ``u``.
    """
    from scipy.optimize import minimize

    coordinates = _Coordinates(problem, reflect=True)

    def negative(w: np.ndarray) -> float:
        value = objective(coordinates.from_w(w))
        return -value if math.isfinite(value) else math.inf

    result = minimize(
        negative,
        coordinates.to_w(u0),
        method="Powell",
        bounds=coordinates.bounds_argument,
        options={"maxfev": int(evaluations)},
    )
    x = coordinates.from_w(np.asarray(result.x, dtype=float))
    return x if math.isfinite(float(result.fun)) and np.all(np.isfinite(x)) else None


def _vi_route(problem: FittingProblem, positions: np.ndarray, options: dict[str, Any]) -> Optimum:
    """:class:`~ampere.inference.VIEngine`'s fitted ``laplace`` guide as the point.

    The guide is fitted once, from the best of the starts by objective after a
    short budgeted scipy polish (the comment below says why). Its mean is the point and
    its covariance (``guide_scale_tril @ guide_scale_tril.T``) the covariance —
    both in the unconstrained coordinates, as every ``Optimum``'s are. Note
    what that mean is: the Laplace guide centres on the mode of the density
    NUTS samples, the one *with* the change of variables, so on a problem with
    non-identity bijections it sits slightly apart from the ``"scipy"`` and
    ``"map"`` routes' constrained-space mode. It is offered as the alternative
    start the item names, not as a third estimate of the same number, and
    ``converged`` means the fitted guide is finite — whether its ELBO had
    flattened is the fitted run's ``vi_elbo_trace`` attr to judge.
    """
    from ._vi import VIEngine

    _check_options("vi", options, frozenset(_VI_DEFAULTS))
    settings = {**_VI_DEFAULTS, **options}
    # The guide starts at the best of the prior draws by objective, polished by
    # a short gradient-free scipy run. VI's Adam walks a bounded distance per
    # step, and a laplace guide whose MAP stage ends short of the mode has no
    # positive-definite curvature to build on: pyro's Cholesky refuses it. A
    # higher learning rate or more steps only moves that failure to another
    # prior draw (the gated torch run met one the default 2000 steps at 0.01
    # did not bring home); starting beside the constrained-space mode leaves
    # Adam only the small step to the change-of-variables mode, whatever the
    # draw. The polish is budgeted (``_VI_POLISH_EVALUATIONS`` per free
    # parameter) so it stays a start, not a second optimisation, and is kept
    # only when it improved the objective.
    objective = constrained_objective(problem)
    scores = [objective(problem.unconstrain(theta)) for theta in positions]
    best = int(np.argmax(scores))
    chosen = positions[best]
    u0 = problem.unconstrain(chosen)
    polished = _polish(problem, objective, u0, _VI_POLISH_EVALUATIONS * problem.free_size)
    if polished is not None and objective(polished) > scores[best]:
        chosen = problem.constrain(polished)
    engine = VIEngine(problem)
    try:
        run = engine.run(
            int(settings["draws"]),
            steps=int(settings["steps"]),
            guide="laplace",
            learning_rate=float(settings["learning_rate"]),
            initial=chosen,
        )
    except Exception as error:  # the library's own linear-algebra refusal, by type name
        if "positive" not in str(error).lower():
            raise
        raise EngineError(
            f"optimise('vi'): the laplace guide's curvature at the end of its "
            f"{settings['steps']}-step MAP stage is not positive definite "
            f"({type(error).__name__}), so the guide has not reached a mode. Use more steps or a "
            f"larger learning_rate, more starts to begin nearer one, or method='map'."
        ) from error
    loc = engine.guide_loc
    tril = engine.guide_scale_tril
    if loc is None or not np.all(np.isfinite(loc)):
        raise EngineError(
            "optimise('vi'): the fitted laplace guide has no finite mean, so there is no point to "
            "report. Try more steps, a smaller learning_rate, or method='map'."
        )
    mode = np.asarray(loc, dtype=float).reshape(-1)
    covariance: np.ndarray | None = None
    refusal: str | None = None
    if tril is None:
        refusal = "the fitted laplace guide kept no scale_tril"
    else:
        matrix = np.asarray(tril, dtype=float)
        covariance, refusal = covariance_from_hessian(np.linalg.inv(matrix @ matrix.T))
    value = float(constrained_objective(problem)(mode))
    trace = json.loads(str(run.attrs.get("ampere_vi_elbo_trace", "[]")))
    elbo = f"{float(trace[-1]):.6g}" if trace else "not recorded"
    return build_optimum(
        problem,
        route="vi",
        unconstrained=mode,
        covariance=covariance,
        refusal=refusal,
        converged=True,
        message=(
            f"VIEngine(guide='laplace'), {settings['steps']} steps at learning_rate "
            f"{settings['learning_rate']}: the guide's mean (final ELBO: {elbo})"
        ),
        evaluations=int(settings["steps"]),
        starts=(StartSummary(start_hash(u0), value, "converged"),),
    )


# ---------------------------------------------------------------------------
# Route 3: the empirical-Bayes GP hyperparameter warm start
# ---------------------------------------------------------------------------

#: Length scales on :func:`warm_start_gp`'s default grid.
WARM_START_GRID = 12

#: The basis of the temporary reduced-rank solver a dense GP's search uses.
_TEMPORARY_BASIS = 32


class _Eigenbasis:
    """One length scale's whitened feature Gram matrix, decomposed once.

    ``A = Σ^{-1/2} Φ₁`` with ``Φ₁`` the solver's own ``(N, m)`` feature factor
    at unit amplitude (``K ≈ sigma_f^2 Φ₁ Φ₁ᵀ``) and ``Σ`` the observed variances;
    ``AᵀA = V diag(λ) Vᵀ``; the whitened residual ``r' = Σ^{-1/2} r`` projected
    on the ``p`` non-null eigendirections is ``z_k = (A v_k)·r' / √λ_k``, and
    ``R = |r'|² - |z|²`` is what lies outside the features' span. The module
    docstring's :func:`warm_start_gp` section has the likelihood these feed.
    """

    def __init__(self, features: np.ndarray, residual: np.ndarray, variance: np.ndarray) -> None:
        weights = 1.0 / np.sqrt(variance)
        whitened = features * weights[:, None]
        target = residual * weights
        eigenvalues, vectors = np.linalg.eigh(whitened.T @ whitened)
        keep = eigenvalues > 1e-12 * max(float(np.max(eigenvalues)), 1e-300)
        self.eigenvalues = eigenvalues[keep]
        self.projections = (whitened @ vectors[:, keep]).T @ target / np.sqrt(self.eigenvalues)
        self.outside = max(float(target @ target - self.projections @ self.projections), 0.0)
        self.size = residual.size
        self.rank = int(self.eigenvalues.size)
        self.constant = float(np.sum(np.log(variance))) + self.size * math.log(2.0 * math.pi)

    def log_likelihood(self, amplitude_squared: float, noise_squared: float) -> float:
        """``log N(r | 0, sigma_f^2 Φ₁Φ₁ᵀ + s² Σ)`` in the eigenbasis."""
        spread = amplitude_squared * self.eigenvalues + noise_squared
        quadratic = float(np.sum(self.projections**2 / spread)) + self.outside / noise_squared
        determinant = float(np.sum(np.log(spread))) + (self.size - self.rank) * math.log(
            noise_squared
        )
        return -0.5 * (quadratic + determinant + self.constant)

    def profile(self, ratio: float) -> tuple[float, float]:
        """``(log L, sigmâ_f²)`` at ``rho = s²/sigma_f^2`` with the amplitude profiled out."""
        spread = self.eigenvalues + ratio
        quadratic = float(np.sum(self.projections**2 / spread)) + self.outside / ratio
        amplitude_squared = quadratic / self.size
        return self.log_likelihood(amplitude_squared, ratio * amplitude_squared), amplitude_squared

    def profile_slope(self, log_ratio: float) -> float:
        """``d(-2 log L_profile)/d log rho`` — the function the root find zeroes."""
        ratio = math.exp(log_ratio)
        spread = self.eigenvalues + ratio
        quadratic = float(np.sum(self.projections**2 / spread)) + self.outside / ratio
        slope = -float(np.sum(self.projections**2 / spread**2)) - self.outside / ratio**2
        return ratio * (
            self.size * slope / quadratic
            + float(np.sum(1.0 / spread))
            + (self.size - self.rank) / ratio
        )

    def amplitude_slope(self, log_amplitude_squared: float, noise_squared: float) -> float:
        """``d(-2 log L)/d log sigma_f^2`` at fixed ``s²`` — for a likelihood without ``scale``."""
        amplitude_squared = math.exp(log_amplitude_squared)
        spread = amplitude_squared * self.eigenvalues + noise_squared
        return amplitude_squared * (
            float(np.sum(self.eigenvalues / spread))
            - float(np.sum(self.projections**2 * self.eigenvalues / spread**2))
        )


def _roots(function: Callable[[float], float], low: float, high: float) -> list[float]:
    """Every sign change of *function* from negative to positive on ``[low, high]``.

    A minimum of ``-2 log L`` is where its slope crosses zero upwards; the
    bracket is scanned on 200 points first so that two local optima are both
    found and the better kept, then each crossing is refined by
    :func:`scipy.optimize.brentq`.
    """
    from scipy.optimize import brentq

    grid = np.linspace(low, high, 200)
    values = np.array([function(x) for x in grid])
    found: list[float] = []
    for i in range(grid.size - 1):
        a, b = values[i], values[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a < 0.0 <= b:
            root = cast("float", brentq(function, grid[i], grid[i + 1], xtol=1e-12))
            found.append(float(root))
    return found


def warm_start_gp(
    problem: FittingProblem,
    *,
    length_scales: Any = None,
    residual_from: Optimum | None = None,
) -> dict[str, Optimum]:
    r"""Empirical-Bayes GP hyperparameters for every GP-noise dataset, in milliseconds.

    Route 3 of ``inference.md`` §10b. For each dataset whose likelihood is
    :class:`~ampere.core.GaussianProcessNoise` — on a reduced-rank solver
    (:class:`~ampere.core.HilbertSpaceGP`, :class:`~ampere.core.EquispacedFourierGP`),
    or on a dense one through a temporary ``HilbertSpaceGP(basis_size=32)``,
    which the result's ``message`` says — the kernel's ``amplitude``, its
    ``length_scale`` and the noise model's ``scale`` are fitted to the model's
    residual by maximising the marginal likelihood.

    **The closed form.** At a fixed length scale the reduced-rank covariance
    is linear in its features: :math:`C = \sigma_f^2 \Phi_1\Phi_1^{\mathsf T}
    + s^2 \Sigma`, with :math:`\Phi_1` the solver's ``(N, m)`` factor at unit
    amplitude and :math:`\Sigma` the observed variances. That is the marginal
    likelihood of a linear model with a diagonal Gaussian prior on its ``m``
    feature weights. Whitening by :math:`\Sigma^{-1/2}` and decomposing the
    ``m`` by ``m`` Gram matrix :math:`A^{\mathsf T}A = V\Lambda V^{\mathsf T}`
    (:math:`A = \Sigma^{-1/2}\Phi_1`) **once per length scale**, with
    :math:`z_k = (Av_k)^{\mathsf T}\Sigma^{-1/2}r/\sqrt{\lambda_k}` over the
    :math:`p` non-null directions and :math:`R` the whitened residual's
    squared norm outside them, the covariance is diagonal in that basis and,
    with :math:`\rho = s^2/\sigma_f^2`,

    .. math::
        -2\log L = N\log\sigma_f^2 + \sum_{k\le p}\log(\lambda_k+\rho)
            + (N-p)\log\rho + \frac{Q(\rho)}{\sigma_f^2} + \text{const},
        \qquad Q(\rho) = \sum_{k\le p}\frac{z_k^2}{\lambda_k+\rho} + \frac{R}{\rho}.

    The amplitude profiles out in closed form, :math:`\hat\sigma_f^2 =
    Q(\rho)/N`, leaving a function of :math:`\rho` alone whose derivative

    .. math::
        \frac{d(-2\log L)}{d\log\rho} = \rho\left[\frac{N Q'(\rho)}{Q(\rho)}
            + \sum_{k\le p}\frac{1}{\lambda_k+\rho} + \frac{N-p}{\rho}\right]

    is zeroed by a bracketed root find (:func:`scipy.optimize.brentq`) on
    :math:`\log\rho \in [\log 10^{-8}, \log 10^{8}]`, every upward crossing
    refined and the best kept; then :math:`s = \sqrt{\rho\,\hat\sigma_f^2}`.
    The best length scale on the grid wins. A likelihood without a free
    ``scale`` fixes :math:`s` at its value (``1`` if undeclared) and the same
    root find runs on :math:`\log\sigma_f^2` instead.

    Parameters
    ----------
    problem
        The composed problem.
    length_scales
        The grid. ``None`` takes :data:`WARM_START_GRID` points, log-spaced
        over the length-scale prior's central 99 %; a fixed length scale is a
        grid of one.
    residual_from
        Where the model's residual is taken: an :class:`~ampere.results.Optimum`
        from :func:`optimise` (its values override the prior medians for the
        parameters it covers), or ``None`` for the prior medians throughout
        (:attr:`~ampere.core.dataset.FittingProblem.reference_values`).

    Returns
    -------
    dict[str, Optimum]
        One ``route="empirical_bayes"`` optimum per GP dataset label, over the
        likelihood's own qualified parameter names, with the covariance from a
        finite-difference Hessian of the reduced-rank marginal likelihood in
        the unconstrained coordinates — ready for :meth:`Optimum.combine` with
        the model's optimum and ``initial_positions(around=)``.
    """
    from ampere.core.likelihood import DenseGP, GaussianProcessNoise, HilbertSpaceGP

    theta = _residual_point(problem, residual_from)
    simulation = problem.simulate(theta)
    if simulation.failed:
        raise EngineError(
            f"warm_start_gp: the model could not be evaluated at the residual point: "
            f"{simulation.failure}"
        )
    optima: dict[str, Optimum] = {}
    for label in problem.datasets:
        dataset = problem.datasets[label]
        noise = dataset.likelihood.noise
        if not isinstance(noise, GaussianProcessNoise):
            continue
        if noise.fixed_covariance is not None:
            raise EngineError(
                f"warm_start_gp: dataset {label!r}'s noise adds a FixedCovarianceNoise to its GP, "
                f"and the reduced-rank search has a diagonal beside the kernel and nothing else; "
                f"searching without the matrix would hand its correlations to the GP. Start this "
                f"fit from optimise() instead."
            )
        solver = noise.solver
        note = ""
        if isinstance(solver, DenseGP):
            solver = HilbertSpaceGP(basis_size=_TEMPORARY_BASIS)
            note = (
                f"; the dense solver's search ran on a temporary "
                f"HilbertSpaceGP(basis_size={_TEMPORARY_BASIS}) — the hyperparameters are the "
                f"reduced-rank approximation's, a start for the dense fit rather than its optimum"
            )
        elif not hasattr(solver, "latent_transform") or solver.EXACT:
            raise EngineError(
                f"warm_start_gp: dataset {label!r}'s GP solver {type(solver).__name__} is neither "
                f"reduced-rank (HilbertSpaceGP, EquispacedFourierGP) nor DenseGP, so there is no "
                f"feature matrix to write the marginal likelihood in. Build the dataset with one "
                f"of those solvers for the search."
            )
        optima[label] = _warm_start_one(
            problem, label, dataset, noise, solver, simulation, theta, length_scales, note
        )
    if not optima:
        raise EngineError(
            "warm_start_gp: no dataset in this problem has a GaussianProcessNoise likelihood, so "
            "there are no GP hyperparameters to warm-start. optimise() covers everything else."
        )
    return optima


def _residual_point(problem: FittingProblem, residual_from: Optimum | None) -> np.ndarray:
    """The packed θ the residual is taken at: prior medians, overridden by an optimum."""
    values = dict(problem.reference_values)
    if residual_from is not None:
        if not isinstance(residual_from, Optimum):
            raise EngineError(
                f"warm_start_gp's residual_from takes an Optimum (from optimise), got "
                f"{type(residual_from).__name__}."
            )
        unknown = sorted(set(residual_from.free_names) - set(problem.parameters.free_names))
        if unknown:
            raise EngineError(
                f"warm_start_gp: residual_from covers {unknown}, which are not free parameters of "
                f"this problem."
            )
        values.update(residual_from.constrained)
    return problem.parameters.pack(values)


def _warm_start_one(
    problem: FittingProblem,
    label: str,
    dataset: Any,
    noise: Any,
    solver: Any,
    simulation: Any,
    theta: np.ndarray,
    length_scales: Any,
    note: str,
) -> Optimum:
    from ampere.core.encoding import sample_coordinates

    free = set(problem.parameters.free_names)

    def merged(name: str) -> str:
        # The likelihood's own name, looked up through the problem's mapping
        # rather than assumed (W7.6): a Tie may have renamed it.
        leaf = f"{LIKELIHOOD_COMPONENT}.{name}"
        try:
            return problem.mapping.global_name_for(label, leaf)
        except KeyError:
            return f"{label}.{leaf}"

    qualified = {name: merged(name) for name in ("amplitude", "length_scale", "scale")}
    kernel_names = set(noise.kernel.parameters.names)
    if not {"amplitude", "length_scale"} <= kernel_names:
        raise EngineError(
            f"warm_start_gp: dataset {label!r}'s kernel declares {sorted(kernel_names)}; the warm "
            f"start needs one stationary kernel with an 'amplitude' and a 'length_scale' (a sum "
            f"or product of kernels has no single amplitude to profile out)."
        )
    if qualified["amplitude"] not in free:
        raise EngineError(
            f"warm_start_gp: {qualified['amplitude']!r} is not a free parameter, and the amplitude "
            f"is the one the closed form profiles out; there is nothing to warm-start."
        )
    values = problem.parameters.unpack(theta)
    observed = dataset.observed
    predicted = simulation.predicted[label]
    retain = (np.asarray(observed.weights()).ravel() * np.asarray(predicted.weights()).ravel()) > 0
    residual = (np.asarray(observed.values).ravel() - np.asarray(predicted.values).ravel())[retain]
    coordinates = np.ascontiguousarray(sample_coordinates(observed)[retain])
    local = {
        name: values[merged(name)] for name in noise.parameters.names if merged(name) in values
    }
    local["scale"] = 1.0
    sigma = noise.sigma(observed, retain, local)
    variance = np.asarray(sigma, dtype=float) ** 2
    scale_free = qualified["scale"] in free
    fixed_scale = float(values.get(qualified["scale"], 1.0)) if not scale_free else 1.0

    grid = _length_scale_grid(problem, qualified["length_scale"], length_scales, values)
    size = solver.latent_size(noise.kernel, residual.size)

    def basis(length_scale: float) -> _Eigenbasis:
        own = {k: v for k, v in local.items() if k in kernel_names}
        kernel_values = noise.kernel.resolve(
            {**own, "amplitude": 1.0, "length_scale": length_scale}
        )
        features = np.asarray(
            solver.latent_transform(noise.kernel, coordinates, np.eye(size), kernel_values),
            dtype=float,
        )
        return _Eigenbasis(features, residual, variance)

    best: tuple[float, float, float, float] | None = None  # (log L, ell, sigma_f^2, s²)
    for length_scale in grid:
        eigen = basis(length_scale)
        if scale_free:
            candidates = _roots(eigen.profile_slope, math.log(1e-8), math.log(1e8))
            candidates += [math.log(1e-8), math.log(1e8)]
            for log_ratio in candidates:
                value, amplitude_squared = eigen.profile(math.exp(log_ratio))
                noise_squared = math.exp(log_ratio) * amplitude_squared
                if best is None or value > best[0]:
                    best = (value, length_scale, amplitude_squared, noise_squared)
        else:
            s2 = fixed_scale**2
            candidates = _roots(
                lambda x, e=eigen, n=s2: e.amplitude_slope(x, n), math.log(1e-10), math.log(1e6)
            )
            candidates += [math.log(1e-10), math.log(1e6)]
            for log_a in candidates:
                value = eigen.log_likelihood(math.exp(log_a), s2)
                if best is None or value > best[0]:
                    best = (value, length_scale, math.exp(log_a), s2)
    assert best is not None
    log_marginal, length_scale, amplitude_squared, noise_squared = best
    found = {
        qualified["amplitude"]: math.sqrt(amplitude_squared),
        qualified["length_scale"]: float(length_scale),
    }
    if scale_free:
        found[qualified["scale"]] = math.sqrt(noise_squared)
    names = tuple(n for n in problem.parameters.free_names if n in found)
    bijections = {n: problem.parameters[n].unconstraining_bijection() for n in names}
    unconstrained = np.array(
        [float(np.asarray(bijections[n].unconstrain(np.array([found[n]])))[0]) for n in names]
    )

    def negative(u: np.ndarray) -> float:
        point = {
            n: float(np.asarray(bijections[n].constrain(np.array([u[i]])))[0])
            for i, n in enumerate(names)
        }
        eigen = (
            basis(point[qualified["length_scale"]])
            if qualified["length_scale"] in point
            else basis(length_scale)
        )
        a2 = point[qualified["amplitude"]] ** 2
        s2 = point[qualified["scale"]] ** 2 if scale_free else fixed_scale**2
        return -eigen.log_likelihood(a2, s2)

    covariance, refusal = covariance_from_hessian(
        finite_difference_hessian(negative, unconstrained)
    )
    full = dict(values)
    full.update(found)
    packed = problem.parameters.pack(full)
    return Optimum(
        route="empirical_bayes",
        backend=problem.backend,
        free_names=names,
        free_labels=names,
        unconstrained=unconstrained,
        constrained={n: found[n] for n in names},
        log_prob_constrained=float(problem.log_prob(packed)),
        log_prob_unconstrained=float(problem.log_prob_unconstrained(problem.unconstrain(packed))),
        covariance=covariance,
        covariance_refusal=refusal,
        converged=True,
        message=(
            f"empirical Bayes on dataset {label!r}: reduced-rank log marginal likelihood "
            f"{log_marginal:.6g} at the best of {len(grid)} length scale(s), the amplitude "
            f"profiled in closed form"
            + ("" if scale_free else f", scale fixed at {fixed_scale:g}")
            + note
        ),
        evaluations=len(grid),
        starts=(),
        provenance=provenance_attrs(problem, engine="optimise.empirical_bayes"),
    )


def _length_scale_grid(
    problem: FittingProblem, name: str, given: Any, values: Mapping[str, Any]
) -> np.ndarray:
    """The explicit grid, a fixed value, or the prior's central 99 % on a log grid."""
    if given is not None:
        grid = np.atleast_1d(np.asarray(given, dtype=float))
        if grid.size == 0 or not np.all(np.isfinite(grid)) or np.any(grid <= 0):
            raise EngineError(
                f"warm_start_gp's length_scales must be positive and finite, got {given!r}."
            )
        return grid
    if name not in problem.parameters.free_names:
        return np.array([float(values[name])])
    prior = problem.parameters[name].prior
    low, high = float(prior.ppf(0.005)), float(prior.ppf(0.995))
    if not (math.isfinite(low) and math.isfinite(high) and 0 < low < high):
        raise EngineError(
            f"warm_start_gp: the prior on {name!r} has central 99 % [{low}, {high}], which is not "
            f"a positive finite interval to put a log grid on. Pass length_scales= explicitly."
        )
    return np.geomspace(low, high, WARM_START_GRID)


def _hessian_calls(n: int) -> int:
    """Objective evaluations :func:`finite_difference_hessian` makes in *n* dimensions."""
    return 1 + 2 * n + 2 * n + 4 * (n * (n - 1) // 2)
