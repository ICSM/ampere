r"""A given covariance as a noise component (**W8.16**).

:class:`FixedCovarianceNoise` is the fourth noise component of
``likelihoods.md`` §5: a covariance matrix over the observed samples, stated
rather than fitted. The likelihood's covariance is the sum

.. math:: S = \Sigma + K(\theta) + \mathrm{diag}(\sigma^2)

with :math:`\Sigma` this component, :math:`K` a
:class:`~ampere.core.GaussianProcessNoise` added to it, and :math:`\sigma` the
observed container's own uncertainties — each term present only if declared.

When the matrix was *estimated* from a finite number of realisations a Gaussian
is over-confident, and ``family="student_t"`` is the marginal over the unknown
true covariance (Sellentin & Heavens 2016, MNRAS 456, L132). Whatever is added
to it -- independent errors, a Gaussian process or both -- enters exactly, by a
one-dimensional quadrature over the Student-t's scale (**W8.28**). See
:class:`FixedCovarianceSolver`, :class:`EstimatedCovarianceGP` and
:mod:`ampere.core.scale_mixture`.
"""

from __future__ import annotations

import dataclasses
import itertools
import logging
import math
import warnings
from collections.abc import Mapping, Sequence
from typing import Any, ClassVar, cast

import astropy.units as u
import numpy as np
import scipy.linalg

from .exceptions import LikelihoodError
from .kernels import DTYPE, Kernel, Matern32
from .likelihood import (
    GaussianProcessNoise,
    GPConditional,
    GPSolver,
    LikelihoodFamily,
    NoiseModel,
    NoiseParams,
    _as_points,
    _observed_sigma,
    attach_fixed_covariance,
)
from .results_schema import SORT_ORDER, FunctionSamples
from .scale_mixture import (
    NODES_MAX,
    TOLERANCE,
    MixtureNodes,
    MixtureRule,
    error_bound,
    evaluate,
    fewest_nodes,
    largest_step,
    mixture_rule,
    threshold,
)

__all__ = [
    "COVARIANCE_FAMILIES",
    "CovarianceTerm",
    "EstimatedCovariance",
    "EstimatedCovarianceGP",
    "FixedCovarianceNoise",
    "FixedCovarianceSolver",
]

#: What ``family=`` may be: the matrix is known, or it was estimated.
COVARIANCE_FAMILIES = ("gaussian", "student_t")

#: Largest relative asymmetry, and largest negative eigenvalue relative to the
#: largest, read as rounding rather than as a wrong matrix.
_ROUNDING = 1e-10

_LOG_2PI = math.log(2.0 * math.pi)

_LOGGER = logging.getLogger("ampere.core")

#: The largest proved bound on the relative error that a given ``quadrature_step``
#: may have, and the largest ``quadrature_tolerance`` in nats. The log-density then
#: moves by at most a millionth of a nat, far below what a posterior or an evidence
#: can show; past it the error grows by orders of magnitude for a few per cent of
#: the spacing, and nothing else would say so.
_COARSEST_BOUND = 1e-6

#: The kernel slot of a sum with no Gaussian process in it: zero covariance.
#: :class:`FixedCovarianceSolver` never evaluates it; it is there because a
#: correlated :class:`~ampere.core.NoiseParams` carries a kernel by contract.
_NO_KERNEL = Matern32(0.0, 1.0)


@dataclasses.dataclass(frozen=True)
class CovarianceTerm:
    """One independent block of the likelihood, reduced to constants.

    With ``z = whitener @ r[index]`` and ``q = |z|**2``:

    * a Gaussian, ``log p = log_normaliser - q / 2``;
    * a Student-t alone,
      ``log_normaliser - (degrees + n) / 2 * log1p(q / degrees)``;
    * a Student-t beside independent errors, ``log_normaliser`` plus the
      logarithm of :attr:`rule`'s quadrature over ``(eigenvalues, z)``, see
      :mod:`ampere.core.scale_mixture`.

    Nothing in it depends on a parameter, which is what lets a backend lower it
    as arrays.
    """

    #: Which retained samples the block covers.
    index: np.ndarray
    #: The inverse Cholesky factor of the block's covariance (or scale) matrix;
    #: for a quadrature, ``V^T R^-1`` of :mod:`ampere.core.scale_mixture`.
    whitener: np.ndarray
    log_normaliser: float
    #: Degrees of freedom, or ``None`` for a Gaussian.
    degrees: float | None
    #: The quadrature's ``e``, or ``None`` where the density is a closed form.
    eigenvalues: np.ndarray | None = None
    #: The quadrature's lattice, or ``None`` where the density is a closed form.
    rule: MixtureRule | None = None


def _log_gamma_ratio(large: float, step: float) -> float:
    """``log Gamma(large + step) - log Gamma(large)``, without their cancellation.

    With many degrees of freedom the two log-gammas differ in their last digits;
    the difference of their Stirling series does not cancel.
    """
    if large < 1e3:
        return math.lgamma(large + step) - math.lgamma(large)
    moved = large + step
    return (
        (moved - 0.5) * math.log1p(step / large)
        + step * (math.log(large) - 1.0)
        + (1.0 / moved - 1.0 / large) / 12.0
        - (1.0 / moved**3 - 1.0 / large**3) / 360.0
    )


def _factor(matrix: np.ndarray) -> np.ndarray:
    """``F`` with ``F F^T = matrix``: Cholesky, or an eigenfactor if it is singular.

    Raises ``LinAlgError`` for a matrix that is not positive semi-definite.
    """
    try:
        return np.linalg.cholesky(matrix)
    except np.linalg.LinAlgError:
        values, vectors = np.linalg.eigh(matrix)
        if values[0] < -_ROUNDING * max(float(values[-1]), 0.0) or values[-1] < 0.0:
            raise
        return vectors * np.sqrt(np.clip(values, 0.0, None))


def _decompose(
    lower: np.ndarray, scale: np.ndarray, rank: int, warned: list[str]
) -> tuple[np.ndarray, np.ndarray]:
    """``(e, V^T R^-1)`` of :mod:`ampere.core.scale_mixture`, from ``R = lower`` and ``T``.

    Says so, once per noise component, when a direction ``T`` has was lost.
    """
    inverse = scipy.linalg.solve_triangular(lower, np.eye(len(lower)), lower=True)
    half = cast("np.ndarray", scipy.linalg.solve_triangular(lower, scale, lower=True))
    reduced = cast("np.ndarray", scipy.linalg.solve_triangular(lower, half.T, lower=True))
    eigenvalues, vectors = np.linalg.eigh(0.5 * (reduced + reduced.T))
    kept = np.asarray(threshold(np, eigenvalues, rank))
    if np.count_nonzero(kept) < rank:
        _warn_of_loss(len(lower), warned)
    return kept, vectors.T @ inverse


def _rank(scale: np.ndarray) -> int:
    """How many directions a covariance has, each sample measured in its own standard deviation.

    As a correlation matrix, so that a sample whose variance is far below its
    neighbours' counts; one with a variance of zero does not.
    """
    deviation = np.sqrt(np.diag(scale))
    present = deviation > 0.0
    if not np.any(present):
        return 0
    deviation = deviation[present]
    values = np.linalg.eigvalsh((scale[np.ix_(present, present)] / deviation).T / deviation)
    return int(np.count_nonzero(values > values.size * np.finfo(DTYPE).eps * values[-1]))


def _rule(size: int, n_realisations: int, step: float | None, rank: int) -> MixtureRule:
    """The lattice of a block of *size* samples, with a refused spacing named."""
    degrees = _degrees(size, n_realisations)
    try:
        return mixture_rule(degrees, size, step, rank)
    except ValueError as error:
        problem = (
            f"FixedCovarianceNoise's quadrature cannot be made for a block of {size} samples and "
            f"{n_realisations} realisations: "
        )
        if step is None or step >= largest_step(0.5 * n_realisations):
            raise LikelihoodError(
                f"{problem}with degrees of freedom N - p = {degrees:.0f}, that many samples need "
                f"too many nodes even at the derived spacing. Estimate the covariance from more "
                f"realisations, or bin the data."
            ) from error
        raise LikelihoodError(
            f"{problem}{error}. Leave quadrature_tolerance and quadrature_step out and it is "
            f"derived."
        ) from error


def _check_setting(name: str, value: Any, meaning: str) -> float:
    """*value* of a quadrature keyword as a finite number above zero, or refused by name."""
    number, shown = math.nan, value
    if isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool):
        try:
            number = float(value)
        except OverflowError:
            shown = "an integer too large for float64"
    if not math.isfinite(number) or number <= 0.0:
        raise LikelihoodError(
            f"FixedCovarianceNoise's {name} is {meaning}, a finite number above zero, or None to "
            f"have it derived; got {shown!r}."
        )
    return number


def _is_derived(step: float, derived: float) -> bool:
    """Whether *step* is the derived spacing, but for the rounding of what computed it."""
    return math.isclose(step, derived, rel_tol=1e-12)


def _step_of_tolerance(tolerance: float, n_realisations: int, blocks: int) -> float:
    """The widest spacing that keeps the log-likelihood within *tolerance* nats of the integral.

    A relative error of the density of at most ``B`` moves its logarithm by at most
    ``-log(1 - B)``, and the blocks' errors add. It is rounded down to six digits:
    the last bits of a logarithm differ between machines, and the spacing is hashed.
    """
    if tolerance > _COARSEST_BOUND:
        raise LikelihoodError(
            f"FixedCovarianceNoise's quadrature_tolerance={tolerance:.3g} is too loose: the most "
            f"accepted is {_COARSEST_BOUND:.0e} nats. A looser one would widen the spacing, and "
            f"save time, only a little, with nothing but the answer to show the error."
        )
    share = tolerance / blocks
    if share == 0.0:
        raise LikelihoodError(
            f"FixedCovarianceNoise's quadrature_tolerance={tolerance:.3g} is too small a number "
            f"to share between {blocks} blocks. Leave it out: the default is already below "
            f"float64's rounding."
        )
    step = largest_step(0.5 * n_realisations, -math.expm1(-share))
    if _is_derived(step, largest_step(0.5 * n_realisations)):
        return step  # the caller puts the derived one in its place
    digits = 10 ** (5 - math.floor(math.log10(step)))
    return math.floor(step * digits) / digits


def _check_step(step: float, n_realisations: int) -> None:
    """Refuse a spacing with too poor a guarantee, and warn of one poorer than the default.

    ``(nu + p) / 2`` is half the realisations whatever a block's size or mask, so the
    bound is known at construction.
    """
    shape = 0.5 * n_realisations
    derived = largest_step(shape)
    if step <= derived or _is_derived(step, derived):
        return
    bound = error_bound(step, shape)
    advice = (
        f"The derived spacing for {n_realisations} realisations is {derived:.3g}, with a bound of "
        f"{TOLERANCE:.0e}; leave quadrature_step out to use it."
    )
    if bound > _COARSEST_BOUND:
        raise LikelihoodError(
            f"FixedCovarianceNoise's quadrature_step={step:.3g} is too coarse: it bounds the "
            f"relative error of the density by nothing better than {bound:.2g}, and the most "
            f"accepted is {_COARSEST_BOUND:.0e} ({largest_step(shape, _COARSEST_BOUND):.3g} "
            f"here). {advice}"
        )
    warnings.warn(
        f"ampere.FixedCovarianceNoise: quadrature_step={step:.3g} is coarser than the derived "
        f"spacing, and the density's relative error is now bounded by {bound:.2g} only. {advice}",
        UserWarning,
        stacklevel=3,
    )


def _degrees(size: int, n_realisations: int) -> float:
    """``nu = N - p``, refused when there is none."""
    if n_realisations <= size:
        raise LikelihoodError(
            f"FixedCovarianceNoise(family='student_t') has {n_realisations} "
            f"realisations for a block of {size} samples. The marginal over the true "
            f"covariance needs more realisations than samples; bin the data, or estimate "
            f"the covariance from more."
        )
    return float(n_realisations - size)


def _mixture_loo(nodes: MixtureNodes, whitener: np.ndarray) -> np.ndarray:
    """Each sample's density given the others: ``p(r) / p(r_-i)``, node by node.

    ``p(r_-i)`` is the average of ``N(r | lambda) / p(r_i | r_-i, lambda)`` over the
    same Gamma variable, whose degrees of freedom losing a sample does not change.
    """
    precision = nodes.precision @ whitener**2
    alpha = nodes.b @ whitener
    given = 0.5 * (np.log(precision) - _LOG_2PI) - 0.5 * alpha**2 / precision
    with np.errstate(divide="ignore"):
        terms = np.log(nodes.weights)[:, None] - given
    peak = np.max(terms, axis=0)
    return -(peak + np.log(np.sum(np.exp(terms - peak), axis=0)))


def _warn_of_cut(nodes: MixtureNodes, rule: MixtureRule, warned: list[str]) -> None:
    """Say so, once per noise component, when a lattice was cut short."""
    if not nodes.cut or "cut" in warned:
        return
    warned.append("cut")
    warnings.warn(
        f"ampere.FixedCovarianceNoise: the residual is so large, for a covariance estimated with "
        f"{rule.degrees:.3g} degrees of freedom, that the Student-t's quadrature would need more "
        f"than {NODES_MAX} nodes. It was cut there, and this log-density is too low, "
        f"possibly by a large factor. A starting point nearer the data avoids it; so does "
        f"family='gaussian', which that many realisations justify. Reported "
        f"once for this noise model.",
        UserWarning,
        stacklevel=4,
    )


def _warn_of_loss(size: int, warned: list[str]) -> None:
    """Say so, once per noise component, when float64 has lost part of an estimated covariance."""
    if "loss" in warned:
        return
    warned.append("loss")
    warnings.warn(
        f"ampere.FixedCovarianceNoise: relative to the other noise terms (the uncertainties, the "
        f"Gaussian process), the estimated covariance is more than "
        f"{1.0 / (size * np.finfo(DTYPE).eps):.0e} times smaller in one direction than in "
        f"another. float64 cannot resolve the smaller one, which is treated as zero: a residual "
        f"there meets a Gaussian's tail instead of a Student-t's, and an outlier there makes the "
        f"log-density too low, by up to hundreds of nats at 20 sigma. If some samples have a "
        f"covariance that is negligible beside their uncertainties, set their rows and columns "
        f"of the matrix to zero, which says so exactly; otherwise check their units, and that "
        f"the kernel's amplitude prior stops at the scale of the data. Reported once for this "
        f"noise model.",
        UserWarning,
        stacklevel=4,
    )


def single_precision_refused(what: str) -> LikelihoodError:
    """The refusal of a backend asked for the quadrature in less than float64 (**W8.28**)."""
    return LikelihoodError(
        f"{what} cannot score an estimated covariance, FixedCovarianceNoise(family='student_t'), "
        f"beside other noise terms: the quadrature needs float64. Its eigenvalues are resolved to "
        f"some 1e-7 of the largest in float32, so a direction in which the matrix is fainter than "
        f"that would be given a Student-t's tail of rounding's size, silently. Use float64."
    )


def _drawn(
    blocks: Sequence[tuple[np.ndarray, np.ndarray, np.ndarray]],
    n_realisations: int | None,
    size: int,
    whitened: np.ndarray,
) -> np.ndarray:
    """The matrix's own error, from *size* normals and, if estimated, each block's chi-square's."""
    drawn = np.empty((size, *whitened.shape[1:]), dtype=DTYPE)
    offset = size
    for index, _, factor in blocks:
        drawn[index] = factor @ whitened[index]
        if n_realisations is not None:
            degrees = n_realisations - index.size
            chi_square = float(np.sum(whitened[offset : offset + degrees] ** 2))
            drawn[index] *= math.sqrt((n_realisations - 1) / chi_square)
            offset += degrees
    return drawn


def _as_blocks(matrix: Any) -> tuple[tuple[np.ndarray, ...], u.UnitBase | None]:
    unit = getattr(matrix, "unit", None)
    if unit is None and isinstance(matrix, (list, tuple)):
        units = {getattr(block, "unit", None) for block in matrix}
        if len(units) > 1:
            raise LikelihoodError(
                f"FixedCovarianceNoise's blocks are in different units ({units}); give them all "
                f"in the observed values' unit squared."
            )
        unit = units.pop() if units else None
    if isinstance(matrix, (list, tuple)) and any(np.ndim(block) == 2 for block in matrix):
        candidates = [np.asarray(block) for block in matrix]
    else:
        array = np.asarray(matrix)
        candidates = list(array) if array.ndim == 3 else [array]
    blocks = []
    for position, candidate in enumerate(candidates):
        where = "matrix" if len(candidates) == 1 else f"block {position}"
        if candidate.ndim != 2 or candidate.shape[0] != candidate.shape[1] or not candidate.size:
            raise LikelihoodError(
                f"FixedCovarianceNoise needs a square covariance matrix, or one square block per "
                f"channel; its {where} has shape {candidate.shape}."
            )
        if candidate.dtype.kind not in "fiu":
            raise LikelihoodError(
                f"FixedCovarianceNoise's {where} holds {candidate.dtype} values; a covariance is "
                f"real. For complex data give the covariance of one component, which the real "
                f"and imaginary parts share."
            )
        block = np.array(candidate, dtype=DTYPE)
        if not np.all(np.isfinite(block)):
            raise LikelihoodError(f"FixedCovarianceNoise's {where} holds non-finite entries.")
        asymmetry = float(np.max(np.abs(block - block.T)))
        if asymmetry > _ROUNDING * float(np.max(np.abs(block))):
            raise LikelihoodError(
                f"FixedCovarianceNoise's {where} is not symmetric (largest |C - C^T| is "
                f"{asymmetry:.3g}), so it is not a covariance. If only one triangle was "
                f"published, fill the other."
            )
        blocks.append(0.5 * (block + block.T))
    if not blocks:
        raise LikelihoodError("FixedCovarianceNoise was given no covariance blocks.")
    return tuple(blocks), unit


class FixedCovarianceSolver(GPSolver):
    r"""The algebra of a covariance with no parameters: constants, computed once.

    Built by :meth:`FixedCovarianceNoise.solver_for`, never by hand. For each
    independent block of :math:`p` retained samples with residual :math:`r`:

    **Gaussian** — :math:`\log N(r; 0, \Sigma + \mathrm{diag}\,\sigma^2)`.

    **Student-t** — :math:`\Sigma` is an unbiased sample covariance (divisor
    :math:`N-1`) of :math:`N` realisations. Marginalising the true covariance
    under the Jeffreys prior gives Sellentin & Heavens' (2016) likelihood

    .. math::
        p(r) = \frac{\Gamma(N/2)}{[\pi (N-1)]^{p/2}\,\Gamma((N-p)/2)}
               |\Sigma|^{-1/2}
               \left[1 + \frac{r^T \Sigma^{-1} r}{N-1}\right]^{-N/2},

    a multivariate Student-t with :math:`\nu = N - p` degrees of freedom and
    scale matrix :math:`T = \Sigma (N-1)/\nu`. The realisations are taken to be
    Gaussian, with their mean estimated from them. If the container also carries
    uncertainties, :math:`G = \mathrm{diag}\,\sigma^2`, the sum of the two errors is
    not a Student-t; its density is

    .. math::
        p(r) = \int_0^\infty \mathrm{Gamma}(\lambda; \nu/2, \nu/2)\,
               N(r; 0, G + T/\lambda)\, d\lambda,

    exactly, and is computed by the quadrature of
    :mod:`ampere.core.scale_mixture`, whose relative error is at most 1e-12. One
    decomposition of :math:`G + T`, made here, serves every evaluation.

    Blocks are independent, so their log-densities add.

    A draw is a Student-t for the matrix plus a Gaussian for the uncertainties:
    the same sum.
    """

    NAME: ClassVar[str] = "FixedCovariance"
    EXACT: ClassVar[bool] = True
    IMPLEMENTED: ClassVar[bool] = True
    STACKED_RESIDUALS: ClassVar[bool] = True

    def __init__(
        self,
        blocks: Sequence[tuple[np.ndarray, np.ndarray, np.ndarray]],
        variance: np.ndarray,
        n_realisations: int | None,
        quadrature_step: float | None = None,
        warned: list[str] | None = None,
    ) -> None:
        #: ``(index, matrix, factor)`` per block, on the retained samples.
        self._blocks = tuple(blocks)
        self._variance = variance
        self._n_realisations = n_realisations
        self._quadrature_step = quadrature_step
        #: Shared with the noise component, so that a loss is reported once.
        self._warned = [] if warned is None else warned
        self.terms: tuple[CovarianceTerm, ...] = tuple(
            self._term(index, matrix, factor) for index, matrix, factor in self._blocks
        )

    def _term(self, index: np.ndarray, matrix: np.ndarray, factor: np.ndarray) -> CovarianceTerm:
        size = index.size
        diagonal = self._variance[index]
        independent = bool(np.any(diagonal))
        degrees: float | None = None
        scale = matrix
        if self._n_realisations is not None:
            degrees = _degrees(size, self._n_realisations)
            scale = matrix * ((self._n_realisations - 1) / degrees)
        try:
            # Σ's own factor, from construction, when nothing is added to it.
            lower = (
                factor
                if not independent and degrees is None and _is_lower(factor)
                else np.linalg.cholesky(scale + np.diag(diagonal))
            )
        except np.linalg.LinAlgError as error:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance is singular over the {size} retained samples "
                f"of a block, so it has no density on its own. Give the observed container "
                f"uncertainties for the independent part of the error, or add a "
                f"GaussianProcessNoise with a jitter."
            ) from error
        normaliser = -float(np.sum(np.log(np.diag(lower))))
        if degrees is not None and independent:
            assert self._n_realisations is not None  # degrees come from it
            rank = _rank(scale)
            eigenvalues, whitener = _decompose(lower, scale, rank, self._warned)
            return CovarianceTerm(
                index,
                whitener,
                normaliser - 0.5 * size * _LOG_2PI,
                degrees,
                eigenvalues,
                _rule(size, self._n_realisations, self._quadrature_step, rank),
            )
        if degrees is None:
            normaliser -= 0.5 * size * _LOG_2PI
        else:
            normaliser += _log_gamma_ratio(0.5 * degrees, 0.5 * size) - 0.5 * size * math.log(
                degrees * math.pi
            )
        whitener = cast(
            "np.ndarray", scipy.linalg.solve_triangular(lower, np.eye(size), lower=True)
        )
        return CovarianceTerm(index, whitener, normaliser, degrees)

    def _nodes(self, position: int, block: np.ndarray) -> MixtureNodes:
        """The quadrature of one block."""
        term = self.terms[position]
        assert term.rule is not None and term.eigenvalues is not None  # the caller has checked
        z = term.whitener @ block
        nodes = evaluate(term.rule, term.eigenvalues, z)
        _warn_of_cut(nodes, term.rule, self._warned)
        return nodes

    def _check_variance(self, variance: np.ndarray) -> None:
        if not np.array_equal(np.asarray(variance), self._variance):
            raise LikelihoodError(
                "a FixedCovarianceSolver was built for one set of uncertainties and asked to "
                "score another. Build it with FixedCovarianceNoise.solver_for(observed, retain)."
            )

    def log_marginal_likelihood(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
    ) -> float:
        """The log-density of the class docstring, summed over blocks (and columns)."""
        del kernel, coordinates, values
        self._check_variance(variance)
        total = 0.0
        for position, term in enumerate(self.terms):
            block = residual[term.index]
            if term.rule is not None:
                total += term.log_normaliser + self._nodes(position, block).log_density
                continue
            quadratic = float(np.sum((term.whitener @ block) ** 2))
            if term.degrees is None:
                columns = block.size // term.index.size
                total += columns * term.log_normaliser - 0.5 * quadratic
            else:
                total += term.log_normaliser - 0.5 * (term.degrees + term.index.size) * math.log1p(
                    quadratic / term.degrees
                )
        return total

    def conditional_loo(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
    ) -> np.ndarray:
        """Each sample's density given the others, from the same precision matrix.

        For the Student-t, the conditional of a multivariate t: ``nu + p - 1``
        degrees of freedom, the Gaussian conditional's location, and its scale
        inflated by the other samples' own ``(nu + q_-i) / (nu + p - 1)``. With
        uncertainties beside it, the ratio of the two densities, node by node.
        """
        del kernel, coordinates, values
        self._check_variance(variance)
        terms = np.empty(residual.shape[0], dtype=DTYPE)
        for position, term in enumerate(self.terms):
            size = term.index.size
            if term.rule is not None:
                nodes = self._nodes(position, residual[term.index])
                terms[term.index] = _mixture_loo(nodes, term.whitener)
                continue
            block = residual[term.index].reshape(size, -1)
            alpha = term.whitener.T @ (term.whitener @ block)
            precision = np.sum(term.whitener**2, axis=0)
            quadratic = np.sum(alpha**2, axis=1) / precision
            if term.degrees is None:
                terms[term.index] = (
                    0.5 * block.shape[1] * (np.log(precision) - _LOG_2PI) - 0.5 * quadratic
                )
                continue
            others = np.sum(block * alpha) - quadratic
            nu = term.degrees + size - 1.0
            inflation = (term.degrees + others) / nu
            terms[term.index] = (
                _log_gamma_ratio(0.5 * nu, 0.5)
                - 0.5 * np.log(nu * math.pi * inflation / precision)
                - 0.5 * (nu + 1.0) * np.log1p(quadratic / (nu * inflation))
            )
        return terms

    def latent_size(self, kernel: Kernel, n_samples: int) -> int:
        """One normal per sample and, for a Student-t, ``N - p`` more per block.

        The extra ones are squared and summed into the block's chi-square, so
        that a draw stays a deterministic function of standard normals.
        """
        del kernel
        if self._n_realisations is None:
            return int(n_samples)
        return int(n_samples) + sum(
            self._n_realisations - index.size for index, _, _ in self._blocks
        )

    def latent_transform(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        whitened: np.ndarray,
        values: Mapping[str, Any],
        *,
        jitter: float = 1e-10,
    ) -> np.ndarray:
        """A draw of the matrix's own error, without the container's uncertainties."""
        del kernel, coordinates, values, jitter
        return _drawn(self._blocks, self._n_realisations, self._variance.size, whitened)

    def condition(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
        at: np.ndarray | None = None,
    ) -> GPConditional:
        """Refused: a covariance table says nothing between its own samples."""
        raise LikelihoodError(
            "a FixedCovarianceNoise is measurement noise given at the observed samples, so there "
            "is no process to condition elsewhere. Add a GaussianProcessNoise to localise a "
            "misfit."
        )


@dataclasses.dataclass(frozen=True)
class EstimatedCovariance:
    """An estimated covariance over the retained samples, as a GP's solver takes it (**W8.28**).

    Built by :meth:`FixedCovarianceNoise.estimate_for`. Constants, like
    :class:`CovarianceTerm`'s; the decomposition is not among them, because beside a
    Gaussian process it depends on the hyperparameters.
    """

    #: The Student-t's scale matrix ``T = S (N - 1) / nu``.
    scale: np.ndarray
    #: ``F`` with ``F F^T = S``, for the draws.
    factor: np.ndarray
    n_realisations: int
    rule: MixtureRule
    #: What the noise component has already warned about; shared with it.
    warned: list[str]


class EstimatedCovarianceGP(GPSolver):
    r"""A dense GP beside an estimated covariance: the exact marginal (**W8.28**).

    What :meth:`DenseGP.with_estimated_covariance <ampere.core.DenseGP>` returns,
    never built by hand. With :math:`A = K(\theta) + \mathrm{diag}(\sigma^2)` and
    the Student-t's scale matrix :math:`T`,

    .. math::
        p(r \mid \theta) = \int_0^\infty \mathrm{Gamma}(\lambda; \nu/2, \nu/2)\,
                           N(r; 0, A + T/\lambda)\, d\lambda,

    by the quadrature of :mod:`ampere.core.scale_mixture`: one Cholesky and one
    symmetric eigendecomposition per evaluation, both :math:`O(N^3)`, and
    :math:`O(N)` per node. It assumes that the process and the uncertainties are
    independent of the true covariance, and that the realisations contained
    neither; :math:`\lambda` scales the estimated covariance alone.
    """

    NAME: ClassVar[str] = "DenseGP with an estimated covariance"
    EXACT: ClassVar[bool] = True
    IMPLEMENTED: ClassVar[bool] = True

    def __init__(self, dense: Any, estimate: Any) -> None:
        self._dense = dense
        self._estimate: EstimatedCovariance = estimate
        #: The dense solver whose covariance is ``A + T``.
        self._summed = None if estimate is None else attach_fixed_covariance(dense, estimate.scale)

    @property
    def jitter(self) -> float:
        """The dense solver's own, which is part of ``A``."""
        return float(self._dense.jitter)

    def provenance_config(self) -> Mapping[str, Any]:
        """The dense solver's."""
        return self._dense.provenance_config()

    # -- what a backend's twin computes with its own dense solver ---------------

    def _lower(
        self, kernel: Kernel, coordinates: Any, variance: Any, values: Mapping[str, Any]
    ) -> np.ndarray:
        """The Cholesky factor of ``A + T``, or the dense solver's refusals."""
        assert self._summed is not None  # only a composition check builds one without
        return np.tril(self._summed._factor(kernel, coordinates, variance, values)[0])

    @staticmethod
    def _array(value: Any) -> np.ndarray:
        """A kernel's own array type, as numpy."""
        return np.asarray(value, dtype=DTYPE)

    # -- the contract path --------------------------------------------------------

    def _evaluated(
        self,
        kernel: Kernel,
        coordinates: Any,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
    ) -> tuple[MixtureNodes, np.ndarray, float]:
        """``(nodes, V^T R^-1, -log|R| - (N/2) log 2 pi)`` at one parameter vector."""
        estimate = self._estimate
        lower = self._lower(kernel, coordinates, variance, values)
        eigenvalues, whitener = _decompose(
            lower, estimate.scale, estimate.rule.rank, estimate.warned
        )
        z = whitener @ np.asarray(residual, dtype=DTYPE)
        nodes = evaluate(estimate.rule, eigenvalues, z)
        _warn_of_cut(nodes, estimate.rule, estimate.warned)
        normaliser = -float(np.sum(np.log(np.diag(lower)))) - 0.5 * z.size * _LOG_2PI
        return nodes, whitener, normaliser

    def log_marginal_likelihood(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
    ) -> float:
        """The log-density of the class docstring."""
        nodes, _, normaliser = self._evaluated(kernel, coordinates, residual, variance, values)
        return normaliser + nodes.log_density

    def conditional_loo(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
    ) -> np.ndarray:
        """Each sample's density given the others: the ratio of the two marginals."""
        nodes, whitener, _ = self._evaluated(kernel, coordinates, residual, variance, values)
        return _mixture_loo(nodes, whitener)

    def condition(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        residual: np.ndarray,
        variance: np.ndarray,
        values: Mapping[str, Any],
        at: np.ndarray | None = None,
    ) -> GPConditional:
        """The process given the data: the mean and variance of a mixture of normals.

        One normal per node, weighted by the scale's posterior. The mixture is not
        itself normal; these are its first two moments, the spread of the nodes'
        means included.
        """
        nodes, whitener, _ = self._evaluated(kernel, coordinates, residual, variance, values)
        points = _as_points(coordinates, "data coordinates")
        target = (
            points
            if at is None
            else _as_points(at, "conditioning grid", dimensions=points.shape[1])
        )
        cross = self._array(kernel.matrix(target, points, values)) @ whitener.T
        means = nodes.b @ cross.T
        mean = nodes.weights @ means
        prior = self._array(kernel.diagonal(target, values))
        explained = cross**2 @ (nodes.weights @ nodes.precision)
        between = nodes.weights @ (means - mean) ** 2
        return GPConditional(mean=mean, variance=prior - explained + between)

    def latent_size(self, kernel: Kernel, n_samples: int) -> int:
        """The process's normals, then the matrix's, then its chi-square's ``nu``."""
        estimate = self._estimate
        return int(self._dense.latent_size(kernel, n_samples)) + estimate.n_realisations

    def latent_transform(
        self,
        kernel: Kernel,
        coordinates: np.ndarray,
        whitened: np.ndarray,
        values: Mapping[str, Any],
        *,
        jitter: float = 1e-10,
    ) -> np.ndarray:
        """A draw of the process plus the matrix's own Student-t error."""
        estimate = self._estimate
        size = len(estimate.scale)
        own = self._dense.latent_size(kernel, size)
        process = self._dense.latent_transform(
            kernel, coordinates, whitened[:own], values, jitter=jitter
        )
        block = (np.arange(size), estimate.scale, estimate.factor)
        return process + _drawn([block], estimate.n_realisations, size, whitened[own:])


def _is_lower(factor: np.ndarray) -> bool:
    return bool(np.all(np.diag(factor) > 0.0)) and not np.any(np.triu(factor, 1))


class FixedCovarianceNoise(NoiseModel):
    """Correlated measurement noise whose covariance is given (**W8.16**).

    The matrix is over the observed container's samples, in its (flattened)
    order, and has no parameters. It covers what a table or a reduction states:
    an azimuthally averaged profile, a catalogue solution with a published
    covariance, a spectrum rebinned with its resampling covariance.

    **What it is added to.** The container's own uncertainties, if it has any,
    are an *independent* error on top: the covariance is
    ``matrix + diag(uncertainty**2)``. When the matrix already holds the whole
    error — its diagonal is the square of the error bars — build the container
    without uncertainties; ampere warns if the two coincide. To let a Gaussian
    process absorb model error beside it, add one::

        FixedCovarianceNoise(matrix) + GaussianProcessNoise(Matern32(...))

    which needs a dense solver: the table has no structure a fast one could use.

    Parameters
    ----------
    matrix
        An ``(n, n)`` covariance, or a sequence of square blocks (or an
        ``(channels, m, m)`` array) for a covariance that is block-diagonal, the
        blocks following one another in sample order. Best given as a
        ``Quantity``, whose unit is checked; plain numbers are taken to be in
        the observed values' unit squared (see "Units" below). For
        complex data it is the covariance of one component, shared by the real
        and imaginary parts, as the uncertainty of such data is.
    family
        ``"gaussian"`` for a known covariance. ``"student_t"`` for an unbiased
        sample covariance of *n_realisations* realisations, whose own sampling
        error widens the likelihood; see :class:`FixedCovarianceSolver` for the
        density. Each block is then an independent estimate with its own degrees
        of freedom (see "Blocks" below).
    n_realisations
        How many realisations the matrix was estimated from. Required by, and
        only meaningful for, ``"student_t"``.
    quadrature_tolerance
        Only for ``"student_t"`` with something added to it, whose density is a
        one-dimensional integral. The most that computing the integral may move
        the log-likelihood, in nats: a proved upper bound, at most 1e-6. The spacing
        of the integral's nodes is the widest that meets it. Left at ``None``, the
        relative error is held to 1e-12 for each block, which is as good as float64
        gives; see "The quadrature" below.
    quadrature_step
        The alternative to *quadrature_tolerance*, which sets the same thing: the
        spacing itself, in the logarithm of the Student-t's scale. Passing both is
        refused.
    order
        The permutation already applied to the matrix, for a container that
        sorted its samples; see "Row order" below.

    Notes
    -----
    **Units.** A matrix of plain numbers is in the square of the container's
    unit *as the container stands when it is scored*, and nothing can check that.
    Converting the container afterwards with
    :meth:`~ampere.core.FunctionSamples.to_unit` leaves such a matrix wrong by
    the conversion factor squared: from Jy to mJy, by a million. So a matrix of
    plain numbers on a container that has a unit raises a ``UserWarning``, once
    per unit met: again if the same object later meets another unit. A
    ``Quantity`` is checked, and refused by name if the unit is wrong or the
    container has none, so give both the matrix and the values a unit.

    **Row order.** A container built by ``from_unsorted`` sorted its samples, and
    the matrix cannot have followed. Such a container keeps the permutation in
    ``meta["sort_order"]`` and is refused until the matrix has been given the same
    one and *order* says so::

        order = observed.meta["sort_order"]
        FixedCovarianceNoise(matrix[np.ix_(order, order)], order=order)

    *order* is only compared with the container's; it never moves the matrix.
    Samples sorted by hand before the container was built leave no record.

    **Blocks.** For a Gaussian, one block-diagonal matrix and the list of its
    blocks are the same likelihood. For ``"student_t"`` they are not: the one
    matrix has ``n_realisations - n`` degrees of freedom over all ``n`` samples,
    a block of ``m`` samples has ``n_realisations - m`` of its own. When the
    samples of different blocks are truly uncorrelated, give the list, even if
    the same realisations estimated every block: the diagonal blocks of a Wishart
    matrix whose scale is block-diagonal are independent. One matrix says that the
    correlations between blocks were estimated too, and came out zero.

    A masked sample must not appear in the matrix: a row that still describes
    an excluded sample is refused by name, and the message says how to strike it.

    ``family`` here is the matrix's, not the likelihood's: compose either with
    :class:`~ampere.core.GaussianFamily`, which is the distribution of the data
    given the true covariance.

    **An estimated matrix beside a Gaussian process** is exact, like one beside
    uncertainties, and costs an eigendecomposition per evaluation
    (:class:`EstimatedCovarianceGP`). It takes *one* matrix: with several blocks
    the integral has one dimension per block, and the sum is refused by name.

    **The quadrature.** The number of nodes is the width of the scale's
    distribution, which the degrees of freedom and the residual set, over the
    spacing. Half the derived spacing is twice the nodes and the same number to
    rounding, so nothing is gained by a tolerance below the default; the loosest one
    accepted saves about a third of the nodes. What was resolved is in
    :attr:`quadrature_spacing`, :attr:`quadrature_nodes` and
    :attr:`quadrature_bound`, in the ``repr``, and in one INFO record of the
    ``"ampere.core"`` logger at construction. With several blocks the bound is their
    sum, and a tolerance is shared between them.

    A given *quadrature_step* coarser than the derived one warns, once, with its
    bound, and one whose bound for any block is above 1e-6 is refused. So is a
    setting so fine that more than 4096 nodes would cover the prior of the scale
    alone. Because the spacing can change the log-density, it is part of the
    likelihood's spec and so of the run's hash when it is not the derived one; which
    keyword set it does not matter.

    Examples
    --------
    >>> import astropy.units as u
    >>> from ampere.core import GaussianFamily, Likelihood, Spectrum
    >>> data = Spectrum([1.0, 2.0] * u.um, [1.0, 2.0] * u.Jy)
    >>> noise = FixedCovarianceNoise([[0.04, 0.03], [0.03, 0.04]] * u.Jy**2)
    >>> likelihood = Likelihood(GaussianFamily(), noise)
    >>> round(likelihood.log_prob(data.with_values([1.1, 2.1]), data), 6)
    1.651481
    >>> likelihood.marginalisation
    <Marginalisation.ANALYTIC: 'analytic'>
    """

    CORRELATED: ClassVar[bool] = True

    #: The solver a backend's twin scores with.
    SOLVER: ClassVar[type[FixedCovarianceSolver]] = FixedCovarianceSolver

    def __init__(
        self,
        matrix: Any,
        *,
        family: str = "gaussian",
        n_realisations: int | None = None,
        quadrature_tolerance: float | None = None,
        quadrature_step: float | None = None,
        order: Sequence[int] | np.ndarray | None = None,
    ) -> None:
        if family not in COVARIANCE_FAMILIES:
            raise LikelihoodError(
                f"FixedCovarianceNoise's family is one of {COVARIANCE_FAMILIES}, got {family!r}."
            )
        if (family == "student_t") != (n_realisations is not None):
            raise LikelihoodError(
                "FixedCovarianceNoise takes n_realisations with family='student_t' and only with "
                "it: a covariance estimated from a finite sample needs the size of the sample, "
                "and a known covariance has none."
            )
        if n_realisations is not None and (
            isinstance(n_realisations, bool)
            or not isinstance(n_realisations, (int, np.integer))
            or n_realisations < 2
        ):
            raise LikelihoodError(
                f"n_realisations is a count of at least 2, got {n_realisations!r}."
            )
        given = {
            name: value
            for name, value in (
                ("quadrature_tolerance", quadrature_tolerance),
                ("quadrature_step", quadrature_step),
            )
            if value is not None
        }
        if given and family != "student_t":
            raise LikelihoodError(
                f"FixedCovarianceNoise takes {' and '.join(given)} only with family='student_t': a "
                f"known covariance has a closed form and no quadrature."
            )
        if len(given) > 1:
            raise LikelihoodError(
                "FixedCovarianceNoise was given both quadrature_tolerance and quadrature_step. "
                "They set the same thing, the spacing of the quadrature's nodes: the first by the "
                "error it may leave, the second directly. Pass one."
            )
        if quadrature_tolerance is not None:
            quadrature_tolerance = _check_setting(
                "quadrature_tolerance",
                quadrature_tolerance,
                "the most the quadrature may move the log-likelihood, in nats",
            )
        if quadrature_step is not None:
            quadrature_step = _check_setting(
                "quadrature_step", quadrature_step, "a spacing in log(scale)"
            )
            assert n_realisations is not None  # family='student_t' has one
            _check_step(quadrature_step, int(n_realisations))
        blocks, unit = _as_blocks(matrix)
        factors = []
        for position, block in enumerate(blocks):
            try:
                factors.append(_factor(block))
            except np.linalg.LinAlgError as error:
                lowest = float(np.linalg.eigvalsh(block)[0])
                where = "matrix" if len(blocks) == 1 else f"block {position}"
                raise LikelihoodError(
                    f"FixedCovarianceNoise's {where} is not positive semi-definite (its lowest "
                    f"eigenvalue is {lowest:.3g}), so no noise has it as a covariance. A table "
                    f"rounded for print can fail this; use the unrounded one."
                ) from error
        self._family = family
        self._n_realisations = None if n_realisations is None else int(n_realisations)
        self._quadrature_tolerance = quadrature_tolerance
        self._quadrature_step = quadrature_step
        self._quadrature = self._resolve_quadrature([len(block) for block in blocks])
        #: Losses already warned about; shared by copies and by the solvers built here.
        self._warned_losses: list[str] = []
        self._matrices = tuple(
            self.register_buffer("covariance" if len(blocks) == 1 else f"covariance_{i}", block)
            for i, block in enumerate(blocks)
        )
        self._unit = unit
        #: The units a plain matrix has been warned about. A list compared by
        #: astropy equality; shallow copies of this object share it.
        self._warned_units: list[u.UnitBase] = []
        self._factors = tuple(factors)
        edges = np.cumsum([0, *(block.shape[0] for block in blocks)])
        self._slices = tuple(slice(int(a), int(b)) for a, b in itertools.pairwise(edges))
        self._size = int(edges[-1])
        self._order = None if order is None else self._permutation(order)
        self._named = np.concatenate([np.any(block != 0.0, axis=1) for block in blocks])
        #: The last solver and dense matrix built, keyed by the mask and the
        #: uncertainties they were built for: a fit asks for the same ones each time.
        self._cached_solver: tuple[tuple[bytes, bytes], FixedCovarianceSolver] | None = None
        self._cached_matrix: tuple[bytes, np.ndarray] | None = None
        self._cached_estimate: tuple[bytes, EstimatedCovariance] | None = None

    def _resolve_quadrature(self, sizes: Sequence[int]) -> tuple[float, int | None, float] | None:
        """``(spacing, nodes, bound)``, logged; ``None`` for a known covariance."""
        count = self._n_realisations
        if count is None:
            return None
        derived = largest_step(0.5 * count)
        if self._quadrature_step is not None:
            spacing, origin = self._quadrature_step, "as given by quadrature_step"
        elif self._quadrature_tolerance is not None:
            spacing = _step_of_tolerance(self._quadrature_tolerance, count, len(sizes))
            origin = f"from quadrature_tolerance={self._quadrature_tolerance:.3g}"
        else:
            spacing, origin = derived, "derived"
        if _is_derived(spacing, derived):
            spacing = derived
        bound = -len(sizes) * math.log1p(-error_bound(spacing, 0.5 * count))
        try:
            nodes = sum(fewest_nodes(_rule(size, count, spacing, size)) for size in sizes)
        except LikelihoodError:
            # Refused where it is used, if it is: a matrix with nothing beside it has a
            # closed form, and a mask leaves more degrees of freedom.
            nodes = None
        _LOGGER.info(
            "ampere.FixedCovarianceNoise: quadrature spacing %.6g (%s), nodes %s, moving the "
            "log-likelihood by at most %.2g nats. Used where uncertainties or a Gaussian process "
            "stand beside the matrix.",
            spacing,
            origin,
            "not counted" if nodes is None else f"{nodes} or more",
            bound,
        )
        return spacing, nodes, bound

    def _permutation(self, order: Sequence[int] | np.ndarray) -> list[int]:
        given = np.asarray(order)
        if given.ndim != 1 or not np.array_equal(np.sort(given), np.arange(self._size)):
            raise LikelihoodError(
                f"FixedCovarianceNoise's order is the permutation its matrix has been given: the "
                f"integers 0 to {self._size - 1}, each once."
            )
        return [int(index) for index in given]

    # -- declaration ---------------------------------------------------------

    @property
    def fixed_covariance(self) -> FixedCovarianceNoise:
        """This component itself."""
        return self

    @property
    def family(self) -> str:
        """``"gaussian"`` for a known matrix, ``"student_t"`` for an estimated one."""
        return self._family

    @property
    def n_realisations(self) -> int | None:
        """How many realisations an estimated matrix came from."""
        return self._n_realisations

    @property
    def quadrature_tolerance(self) -> float | None:
        """The error allowed to the Student-t's quadrature, in nats, or ``None`` if not given."""
        return self._quadrature_tolerance

    @property
    def quadrature_step(self) -> float | None:
        """The spacing given for the Student-t's quadrature, or ``None`` if not given."""
        return self._quadrature_step

    @property
    def quadrature_spacing(self) -> float | None:
        """The spacing in use, whichever way it was set; ``None`` for a known covariance."""
        return None if self._quadrature is None else self._quadrature[0]

    @property
    def quadrature_nodes(self) -> int | None:
        """How many nodes an evaluation uses, over all blocks, for a residual of zero.

        An outlier adds some. It is for no sample masked: with few more realisations
        than samples, masking a few can take away most of the nodes. ``None`` for a
        known covariance, and where the quadrature would be refused with no sample
        masked: for no more realisations than samples, or for too many nodes.
        """
        return None if self._quadrature is None else self._quadrature[1]

    @property
    def quadrature_bound(self) -> float | None:
        """The most the quadrature can move the log-likelihood, in nats, over all blocks.

        A proved bound on the error of the spacing, which that error approaches where
        the matrix dominates the other noise. The ends of the lattice leave out some
        1e-17 of each block's density more, and float64 rounds by more than either.
        ``None`` for a known covariance.
        """
        return None if self._quadrature is None else self._quadrature[2]

    @property
    def n_samples(self) -> int:
        """How many observed samples the matrix covers."""
        return self._size

    def matrix(self) -> np.ndarray:
        """The full ``(n, n)`` covariance, blocks assembled."""
        return scipy.linalg.block_diag(*self._matrices)

    def describe_covariance(self) -> dict[str, Any]:
        """The declaration :meth:`~ampere.core.Likelihood.to_spec` records.

        Shape and family only; the entries are content, which provenance
        fingerprints through this object's buffers. The quadrature's spacing is
        recorded when it is not the derived one, which follows from the rest. It is
        recorded as a spacing whichever keyword set it, so that a tolerance and the
        spacing it resolves to are one problem.
        """
        described: dict[str, Any] = {
            "blocks": [int(matrix.shape[0]) for matrix in self._matrices],
            "family": self._family,
            "n_realisations": self._n_realisations,
        }
        spacing = self.quadrature_spacing
        if self._n_realisations is not None and spacing != largest_step(0.5 * self._n_realisations):
            described["quadrature_step"] = spacing
        return described

    def __repr__(self) -> str:
        sizes = [matrix.shape[0] for matrix in self._matrices]
        shape = f"{sizes[0]}x{sizes[0]}" if len(sizes) == 1 else f"blocks of {sizes}"
        estimated = ""
        if self._quadrature is not None:
            spacing, nodes, bound = self._quadrature
            estimated = (
                f", student_t from {self._n_realisations}, quadrature_spacing={spacing:.6g}, "
                f"quadrature_nodes={nodes}, quadrature_bound={bound:.2g} nats"
            )
        return f"{type(self).__name__}({shape}{estimated})"

    # -- the sum of components -------------------------------------------------

    def __add__(self, other: object) -> GaussianProcessNoise:
        if isinstance(other, FixedCovarianceNoise):
            raise LikelihoodError(
                "two known covariances over the same samples are one: add the matrices and "
                "declare a single FixedCovarianceNoise."
            )
        if not isinstance(other, GaussianProcessNoise):
            raise LikelihoodError(
                f"a FixedCovarianceNoise is summed with a GaussianProcessNoise, got "
                f"{type(other).__name__}. The observed container's own uncertainties are already "
                f"in the sum; a scale or a jitter on them is an argument of the "
                f"GaussianProcessNoise."
            )
        if self._family == "student_t" and len(self._matrices) > 1:
            raise LikelihoodError(
                f"FixedCovarianceNoise(family='student_t') with {len(self._matrices)} blocks "
                f"cannot be summed with a GaussianProcessNoise: each block was estimated "
                f"separately and has a scale of its own to integrate over, and a process that "
                f"couples the blocks leaves one integral of {len(self._matrices)} dimensions, "
                f"which ampere does not compute. Give one matrix if the covariance between the "
                f"blocks was estimated too (a different likelihood, with fewer degrees of "
                f"freedom), or leave out the Gaussian process, beside which several blocks are "
                f"exact."
            )
        if other.BACKEND != self.BACKEND:
            raise LikelihoodError(
                f"a {self.BACKEND!r} FixedCovarianceNoise was added to a {other.BACKEND!r} "
                f"{type(other).__name__}. Take both from one backend's namespace."
            )
        return other.with_fixed_covariance(self)

    __radd__ = __add__

    # -- composition-time checks -----------------------------------------------

    def check_covers(self, family: LikelihoodFamily, observed: FunctionSamples) -> None:
        """Refuse a matrix that does not describe *observed*'s samples."""
        if not family.ANALYTIC_WITH_GP:
            raise LikelihoodError(
                f"a FixedCovarianceNoise is the covariance of a Gaussian measurement error, and "
                f"the {family.NAME} family's error is not Gaussian. Use the gaussian or "
                f"complex_gaussian family."
            )
        if observed.n_samples != self._size:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance covers {self._size} samples but the observed "
                f"{type(observed).__name__} has {observed.n_samples}. It needs one row per "
                f"observed sample, in the container's flattened order."
            )
        unit = observed.unit
        if self._unit is not None and unit is None:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance is in "
                f"{self._unit.to_string() or 'dimensionless'} but the observed "
                f"{type(observed).__name__} has no unit, so the two cannot be compared. Give "
                f"the {type(observed).__name__}'s values their unit (and the model's), or pass "
                f"the matrix as plain numbers in the square of the values' unit, for example "
                f"matrix.value."
            )
        if self._unit is not None and unit is not None and self._unit != unit**2:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance is in {self._unit} but the observed "
                f"{type(observed).__name__} is in {unit}, whose covariance is in "
                f"{unit**2}. Convert it with .to(...)."
            )
        if self._family == "student_t" and family.ALLOWS_COMPLEX:
            raise LikelihoodError(
                "FixedCovarianceNoise(family='student_t') is for real data: a complex sample is "
                "two draws from the shared covariance, whose estimate's sample size and marginal "
                "are not the real formula's. Use family='gaussian'."
            )
        self._check_order(observed)
        self._warn_unitless(observed)
        self._refuse_masked(np.asarray(observed.valid).ravel())
        if observed.uncertainty is None:
            return
        retain = np.asarray(observed.valid).ravel()
        variance = _observed_sigma(observed, retain, type(self).__name__) ** 2
        diagonal = np.concatenate([np.diag(matrix) for matrix in self._matrices])[retain]
        if variance.size and np.allclose(variance, diagonal, rtol=1e-6, atol=0.0):
            warnings.warn(
                "ampere.FixedCovarianceNoise: the observed container's uncertainties squared are "
                "the covariance's own diagonal, and the likelihood adds the two, so the "
                "measurement error is counted twice. Build the container without uncertainties "
                "if the matrix is the whole error.",
                UserWarning,
                stacklevel=2,
            )

    def _warn_unitless(self, observed: FunctionSamples) -> None:
        """Warn, once per unit met, that a matrix without a unit is read in the container's."""
        unit = observed.unit
        if (
            self._unit is not None
            or unit is None
            or unit.physical_type == "dimensionless"
            or any(unit == seen for seen in self._warned_units)
        ):
            return
        earlier = (
            f" This matrix was earlier read as being in ({self._warned_units[-1]})**2, and the "
            f"two readings differ by the conversion factor squared."
            if self._warned_units
            else ""
        )
        self._warned_units.append(unit)
        warnings.warn(
            f"ampere.FixedCovarianceNoise: the covariance matrix has no unit and is being read "
            f"as ({unit})**2, the square of the observed {type(observed).__name__}'s unit. "
            f"Converting the container to another unit afterwards would leave the matrix wrong "
            f"by the conversion factor squared. Give the matrix as an astropy Quantity, for "
            f"example matrix * u.Jy**2, so that its unit is checked.{earlier}",
            UserWarning,
            stacklevel=3,
        )

    def _check_order(self, observed: FunctionSamples) -> None:
        """Refuse a container that sorted its samples, unless the matrix was sorted with it."""
        identity = list(range(self._size))
        recorded = observed.meta.get(SORT_ORDER)
        moved = identity if recorded is None else [int(index) for index in recorded]
        if moved == (identity if self._order is None else self._order):
            return
        kind = type(observed).__name__
        if recorded is None:
            raise LikelihoodError(
                f"FixedCovarianceNoise was given an order, but the observed {kind} records no "
                f"reordering of its samples. Leave out order=, and give the matrix in the "
                f"container's own order."
            )
        problem = (
            "and nothing says that the covariance matrix was reordered with them"
            if self._order is None
            else "by a permutation that is not the order this FixedCovarianceNoise was given"
        )
        raise LikelihoodError(
            f"the observed {kind} sorted its samples when it was built, {problem}, so the matrix "
            f"may describe other rows than the residuals. With the matrix in the original order: "
            f"order = observed.meta[{SORT_ORDER!r}]; "
            f"FixedCovarianceNoise(matrix[np.ix_(order, order)], order=order)."
        )

    def _refuse_masked(self, retain: np.ndarray) -> None:
        named = np.flatnonzero(self._named & ~retain)
        if named.size:
            shown = ", ".join(str(index) for index in named[:5]) + (", ..." * (named.size > 5))
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance still names {named.size} masked sample(s) "
                f"(index {shown}). Strike them, so that the matrix and the mask agree on what was "
                f"measured: set their rows and columns to zero, or drop the samples from both "
                f"the container and the matrix."
            )

    def check_compatible(self, family: LikelihoodFamily, observed: FunctionSamples) -> None:
        """The checks of :meth:`check_covers`, and that the sum has a density."""
        self.check_covers(family, observed)
        retain = np.asarray(observed.valid).ravel()
        if np.any(retain):
            self.solver_for(observed, retain)

    # -- evaluation --------------------------------------------------------------

    def retained_matrix(self, observed: FunctionSamples, retain: np.ndarray) -> np.ndarray:
        """The dense covariance of the retained samples."""
        self._warn_unitless(observed)
        self._refuse_masked(retain)
        key = retain.tobytes()
        if self._cached_matrix is None or self._cached_matrix[0] != key:
            matrix = self.matrix()
            self._cached_matrix = (key, matrix[np.ix_(retain, retain)])
        return self._cached_matrix[1]

    def solver_for(self, observed: FunctionSamples, retain: np.ndarray) -> FixedCovarianceSolver:
        """The solver for *observed*'s uncertainties on the retained samples."""
        self._warn_unitless(observed)
        sigma = self.sigma(observed, retain, {})
        key = (retain.tobytes(), sigma.tobytes())
        if self._cached_solver is None or self._cached_solver[0] != key:
            self._refuse_masked(retain)
            blocks = []
            start = 0
            for where, matrix, factor in zip(
                self._slices, self._matrices, self._factors, strict=True
            ):
                kept = retain[where]
                count = int(np.count_nonzero(kept))
                if not count:
                    continue
                if count < kept.size:
                    matrix = matrix[np.ix_(kept, kept)]
                    factor = _factor(matrix)
                blocks.append((np.arange(start, start + count), matrix, factor))
                start += count
            self._cached_solver = (
                key,
                self.SOLVER(
                    blocks,
                    sigma**2,
                    self._n_realisations,
                    self.quadrature_spacing,
                    self._warned_losses,
                ),
            )
        return self._cached_solver[1]

    def estimate_for(self, observed: FunctionSamples, retain: np.ndarray) -> EstimatedCovariance:
        """The estimated covariance of the retained samples, for a GP's solver (**W8.28**)."""
        matrix = self.retained_matrix(observed, retain)
        key = retain.tobytes()
        if self._cached_estimate is None or self._cached_estimate[0] != key:
            assert self._n_realisations is not None  # the family is student_t
            size = len(matrix)
            degrees = _degrees(size, self._n_realisations)
            self._cached_estimate = (
                key,
                EstimatedCovariance(
                    scale=matrix * ((self._n_realisations - 1) / degrees),
                    factor=_factor(matrix),
                    n_realisations=self._n_realisations,
                    rule=_rule(size, self._n_realisations, self.quadrature_spacing, _rank(matrix)),
                    warned=self._warned_losses,
                ),
            )
        return self._cached_estimate[1]

    def kernel_for(self, observed: FunctionSamples) -> Kernel:
        """A kernel of zero amplitude: this component has no process of its own."""
        del observed
        return _NO_KERNEL

    def sigma(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: np.ndarray | None = None,
    ) -> np.ndarray:
        """The independent part: the container's uncertainties, or zeros without any."""
        if observed.uncertainty is None:
            return np.zeros(int(np.count_nonzero(retain)), dtype=DTYPE)
        return _observed_sigma(observed, retain, type(self).__name__)

    def noise_params(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: np.ndarray | None = None,
        coordinates: np.ndarray | None = None,
        latent: np.ndarray | None = None,
        limits: np.ndarray | None = None,
    ) -> NoiseParams:
        """The record a family scores and draws from, with this component's solver."""
        return NoiseParams(
            sigma=self.sigma(observed, retain, values, predicted=predicted),
            values=values,
            coordinates=coordinates,
            kernel=self.kernel_for(observed),
            solver=self.solver_for(observed, retain),
            latent=latent,
            limits=limits,
            retain=retain,
        )
