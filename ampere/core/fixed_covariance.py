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
true covariance (Sellentin & Heavens 2016, MNRAS 456, L132), with
independent Gaussian errors folded in by moment matching (Heavens, Whiteway &
Sellentin 2026, arXiv:2604.19463). See :class:`FixedCovarianceSolver`.
"""

from __future__ import annotations

import dataclasses
import itertools
import math
import warnings
from collections.abc import Mapping, Sequence
from typing import Any, ClassVar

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
    _observed_sigma,
)
from .results_schema import SORT_ORDER, FunctionSamples

__all__ = [
    "COVARIANCE_FAMILIES",
    "CovarianceTerm",
    "FixedCovarianceNoise",
    "FixedCovarianceSolver",
]

#: What ``family=`` may be: the matrix is known, or it was estimated.
COVARIANCE_FAMILIES = ("gaussian", "student_t")

#: Largest relative asymmetry, and largest negative eigenvalue relative to the
#: largest, read as rounding rather than as a wrong matrix.
_ROUNDING = 1e-10

_LOG_2PI = math.log(2.0 * math.pi)

#: The kernel slot of a sum with no Gaussian process in it: zero covariance.
#: :class:`FixedCovarianceSolver` never evaluates it; it is there because a
#: correlated :class:`~ampere.core.NoiseParams` carries a kernel by contract.
_NO_KERNEL = Matern32(0.0, 1.0)


@dataclasses.dataclass(frozen=True)
class CovarianceTerm:
    """One independent block of the likelihood, reduced to constants.

    ``log p = log_normaliser - q / 2`` for a Gaussian and
    ``log_normaliser - (degrees + n) / 2 * log1p(q / degrees)`` for a Student-t,
    with ``q = |whitener @ r[index]|**2``. Nothing in it depends on a parameter,
    which is what lets a backend lower it as arrays.
    """

    #: Which retained samples the block covers.
    index: np.ndarray
    #: The inverse Cholesky factor of the block's covariance (or scale) matrix.
    whitener: np.ndarray
    log_normaliser: float
    #: Degrees of freedom, or ``None`` for a Gaussian.
    degrees: float | None


def _log_gamma_ratio(large: float, step: float) -> float:
    """``log Gamma(large + step) - log Gamma(large)``, without their cancellation.

    A matched Student-t whose Gaussian part dominates has 1e10 degrees of
    freedom and more, where the two log-gammas differ in their last digits; the
    difference of their Stirling series does not cancel.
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
    scale matrix :math:`T = \Sigma (N-1)/\nu`. If the container also carries
    uncertainties, :math:`G = \mathrm{diag}\,\sigma^2`, the sum of the two errors is
    not a Student-t; Heavens, Whiteway & Sellentin (2026) approximate it by the
    one with the same covariance and the same Mardia kurtosis:

    .. math::
        V = G + \tfrac{\nu}{\nu-2} T, \quad M = V^{-1} T, \quad
        \kappa = \frac{2\nu^2}{(\nu-2)^2(\nu-4)}
                 \left[(\mathrm{tr} M)^2 + 2\,\mathrm{tr} M^2\right],

    .. math::
        \nu_* = 4 + 2p(p+2)/\kappa, \qquad T_* = \tfrac{\nu_*-2}{\nu_*} V,

    which needs :math:`\nu > 4` and reduces to the exact form at
    :math:`G = 0`. Being an approximation it is good where the data are, not in
    the tail: for three samples and 24 realisations with comparable errors it was
    measured within about 0.06 of the exact log-density out to a Mahalanobis
    distance of 3 in every direction (0.03 in most), and up to about 2 either
    way at 6. With few degrees of freedom the level is worse than the shape.
    Three samples and 8 realisations (:math:`\nu = 5`) can give a log-density of
    0.017 where the exact sum's is 0.203, and errors of either sign up to about
    0.35 were measured within a distance of 3, while the density's 68 and 95 per
    cent regions still hold 0.66 to 0.69 and 0.95 to 0.96 of the exact sum's
    draws for :math:`\nu` from 5 to 50. So it is safe for inferring parameters,
    but at small :math:`\nu` do not use the level of this log-likelihood in an
    evidence or a model comparison.

    Blocks are independent, so their log-densities add.

    A draw is made from the error process itself — a Student-t for the matrix
    plus a Gaussian for the uncertainties — so with uncertainties present it
    is the exact sum that the moment-matched density approximates.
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
    ) -> None:
        #: ``(index, matrix, factor)`` per block, on the retained samples.
        self._blocks = tuple(blocks)
        self._variance = variance
        self._n_realisations = n_realisations
        self.terms: tuple[CovarianceTerm, ...] = tuple(
            self._term(index, matrix, factor) for index, matrix, factor in self._blocks
        )

    def _term(self, index: np.ndarray, matrix: np.ndarray, factor: np.ndarray) -> CovarianceTerm:
        size = index.size
        diagonal = self._variance[index]
        independent = bool(np.any(diagonal))
        degrees: float | None = None
        if self._n_realisations is None:
            total = matrix + np.diag(diagonal)
        else:
            nu = float(self._n_realisations - size)
            if nu <= 0.0:
                raise LikelihoodError(
                    f"FixedCovarianceNoise(family='student_t') has {self._n_realisations} "
                    f"realisations for a block of {size} samples. The marginal over the true "
                    f"covariance needs more realisations than samples; bin the data, or estimate "
                    f"the covariance from more."
                )
            degrees = nu
            total = matrix * ((self._n_realisations - 1) / nu)
            if independent:
                if nu <= 4.0:
                    raise LikelihoodError(
                        f"FixedCovarianceNoise(family='student_t') with uncertainties on the "
                        f"container matches the kurtosis of the summed errors, which is finite "
                        f"only for more than samples + 4 realisations; this block has {size} "
                        f"samples and {self._n_realisations} realisations. Estimate the "
                        f"covariance from more, or put the uncertainties in the matrix."
                    )
                covariance = np.diag(diagonal) + total * (nu / (nu - 2.0))
                ratio = np.linalg.solve(covariance, total)
                excess = (
                    2.0
                    * nu**2
                    / ((nu - 2.0) ** 2 * (nu - 4.0))
                    * (float(np.trace(ratio)) ** 2 + 2.0 * float(np.sum(ratio * ratio.T)))
                )
                # An all-zero block has no excess: the sum is then Gaussian.
                degrees = 4.0 + 2.0 * size * (size + 2) / excess if excess else None
                total = covariance * (1.0 if degrees is None else (degrees - 2.0) / degrees)
        try:
            # Σ's own factor, from construction, when nothing is added to it.
            lower = (
                factor
                if not independent and self._n_realisations is None and _is_lower(factor)
                else np.linalg.cholesky(total)
            )
        except np.linalg.LinAlgError as error:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance is singular over the {size} retained samples "
                f"of a block, so it has no density on its own. Give the observed container "
                f"uncertainties for the independent part of the error, or add a "
                f"GaussianProcessNoise with a jitter."
            ) from error
        normaliser = -float(np.sum(np.log(np.diag(lower))))
        if degrees is None:
            normaliser -= 0.5 * size * _LOG_2PI
        else:
            normaliser += _log_gamma_ratio(0.5 * degrees, 0.5 * size) - 0.5 * size * math.log(
                degrees * math.pi
            )
        whitener = scipy.linalg.solve_triangular(lower, np.eye(size), lower=True)
        return CovarianceTerm(index, whitener, normaliser, degrees)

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
        for term in self.terms:
            block = residual[term.index]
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
        inflated by the other samples' own ``(nu + q_-i) / (nu + p - 1)``.
        """
        del kernel, coordinates, values
        self._check_variance(variance)
        terms = np.empty(residual.shape[0], dtype=DTYPE)
        for term in self.terms:
            size = term.index.size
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
        size = self._variance.size
        drawn = np.empty((size, *whitened.shape[1:]), dtype=DTYPE)
        offset = size
        for index, _, factor in self._blocks:
            drawn[index] = factor @ whitened[index]
            if self._n_realisations is not None:
                degrees = self._n_realisations - index.size
                chi_square = float(np.sum(whitened[offset : offset + degrees] ** 2))
                drawn[index] *= math.sqrt((self._n_realisations - 1) / chi_square)
                offset += degrees
        return drawn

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
    ``Quantity`` is checked, and refused by name if the unit is wrong, so give
    the matrix as one.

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
    given the true covariance. The Student-t is refused with a Gaussian process
    beside it — the moment matching it rests on is for a fixed Gaussian term.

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
    def n_samples(self) -> int:
        """How many observed samples the matrix covers."""
        return self._size

    def matrix(self) -> np.ndarray:
        """The full ``(n, n)`` covariance, blocks assembled."""
        return scipy.linalg.block_diag(*self._matrices)

    def describe_covariance(self) -> dict[str, Any]:
        """The declaration :meth:`~ampere.core.Likelihood.to_spec` records.

        Shape and family only; the entries are content, which provenance
        fingerprints through this object's buffers.
        """
        return {
            "blocks": [int(matrix.shape[0]) for matrix in self._matrices],
            "family": self._family,
            "n_realisations": self._n_realisations,
        }

    def __repr__(self) -> str:
        sizes = [matrix.shape[0] for matrix in self._matrices]
        shape = f"{sizes[0]}x{sizes[0]}" if len(sizes) == 1 else f"blocks of {sizes}"
        estimated = (
            "" if self._n_realisations is None else f", student_t from {self._n_realisations}"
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
        if self._family == "student_t":
            raise LikelihoodError(
                "FixedCovarianceNoise(family='student_t') cannot be summed with a "
                "GaussianProcessNoise: a Student-t plus a Gaussian process is not a Student-t, "
                "and the moment-matched one ampere uses for fixed uncertainties would change its "
                "degrees of freedom and its approximation error with the kernel's "
                "hyperparameters. Use family='gaussian' beside a GP."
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
        if self._unit is not None and self._unit != observed.unit**2:
            raise LikelihoodError(
                f"FixedCovarianceNoise's covariance is in {self._unit} but the observed "
                f"{type(observed).__name__} is in {observed.unit}, whose covariance is in "
                f"{observed.unit**2}. Convert it with .to(...)."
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
        if self._family == "student_t" and family.ALLOWS_COMPLEX:
            raise LikelihoodError(
                "FixedCovarianceNoise(family='student_t') is for real data: a complex sample is "
                "two draws from the shared covariance, whose estimate's sample size and marginal "
                "are not the real formula's. Use family='gaussian'."
            )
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
            self._cached_solver = (key, self.SOLVER(blocks, sigma**2, self._n_realisations))
        return self._cached_solver[1]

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
