r"""The quadrature behind an estimated covariance's Student-t (**W8.28**).

An error whose covariance was estimated from a finite number of realisations is
a multivariate Student-t, and a Student-t is a normal averaged over its scale,

.. math:: r_C \mid \lambda \sim N(0, T / \lambda), \qquad
          \lambda \sim \mathrm{Gamma}(\nu/2, \nu/2).

Added to an independent Gaussian of covariance :math:`A` -- a Gaussian process,
the container's own uncertainties, or both -- its density is therefore exactly

.. math:: p(r) = \int_0^\infty \mathrm{Gamma}(\lambda; \nu/2, \nu/2)\,
                 N(r; 0, A + T/\lambda)\, d\lambda.

**One decomposition serves every node.** With :math:`R R^T = A + T` and
:math:`R^{-1} T R^{-T} = V \mathrm{diag}(e) V^T`,

.. math:: A + T/\lambda = R V \mathrm{diag}(m) V^T R^T, \quad
          m_i = 1 - e_i + e_i / \lambda, \quad z = V^T R^{-1} r,

so a node costs :math:`O(N)`. Only :math:`A + T` has to be positive definite.

**The rule** is the trapezoid in :math:`u = \log \lambda` on the lattice
:math:`u_j = j h`, not a Gauss rule centred on the mode: the integrand can have
two modes. Writing :math:`f` for it, for every :math:`A`, :math:`T` and
:math:`r`

.. math:: |f(x + i y)| \le \cos(y)^{-a} f(x + \log\cos y), \qquad
          a = (\nu + N)/2, \quad |y| < \pi/2,

which bounds the infinite lattice's *relative* error (Trefethen and Weideman
2014, theorem 5.1) by

.. math:: B(h) = \min_{0 < y < \pi/2} \frac{2 \cos(y)^{-a}}{e^{2\pi y/h} - 1}.

The spacing is the largest with :math:`B(h) \le 10^{-12}`. It follows from
:math:`\nu` and :math:`N` alone, so the nodes do not move with a parameter and
the gradient is that of the number computed. The lattice's *extent* follows the
residual as well (:func:`first_node`).

The functions taking *xp* are written once and evaluated in numpy, torch or
jax.numpy.
"""

from __future__ import annotations

import dataclasses
import math
from typing import Any, cast

import numpy as np
import scipy.optimize

__all__ = [
    "NODES_MAX",
    "TOLERANCE",
    "MixtureNodes",
    "MixtureRule",
    "error_bound",
    "evaluate",
    "excess",
    "fewest_nodes",
    "first_node",
    "largest_step",
    "mixture_rule",
    "node_block",
    "threshold",
]

#: The bound on the relative quadrature error the derived spacing meets.
TOLERANCE = 1e-12

#: ``-log`` of the prior or posterior mass left outside either end of the lattice.
_TRUNCATION = 17.0 * math.log(10.0)

#: The most nodes one evaluation uses. Up to a million degrees of freedom any
#: residual fits; at 1e8 one beyond some 1e4 sigma does not, and the lattice is
#: then cut at its lower end, where such a residual's mass is: the log-density
#: comes out too low, by as much as its own size.
NODES_MAX = 2**14

#: The most nodes a spacing given by the user may put across the prior alone.
_NODES_ACROSS_THE_PRIOR = 2**12

_EPS = float(np.finfo(np.float64).eps)


def _strip(shape: float) -> tuple[np.ndarray, np.ndarray]:
    """``y`` and ``log(2 cos(y)**-shape)`` over the strip, dense where the best one is."""
    wide = min(0.5 * math.pi, 4.0 * math.sqrt(2.0 * math.log(2.0 / TOLERANCE) / shape))
    y = np.linspace(0.0, wide, 4002)[1:-1]
    # log cos y = log1p(-2 sin^2(y/2)), which keeps its digits at small y.
    return y, math.log(2.0) - shape * np.log1p(-2.0 * np.sin(0.5 * y) ** 2)


def error_bound(step: float, shape: float) -> float:
    """``B(h)`` of the module docstring, with ``a = shape``. Every ``y`` gives a valid bound."""
    y, log_numerator = _strip(shape)
    exponent = 2.0 * math.pi * y / step
    with np.errstate(over="ignore"):
        denominator = exponent + np.log(-np.expm1(-exponent))
    return math.exp(min(float(np.min(log_numerator - denominator)), 700.0))


def largest_step(shape: float, tolerance: float = TOLERANCE) -> float:
    """The largest spacing whose :func:`error_bound` is *tolerance*."""
    y, log_numerator = _strip(shape)
    return float(np.max(2.0 * math.pi * y / np.logaddexp(0.0, log_numerator - math.log(tolerance))))


def excess(xp: Any, u: Any) -> Any:
    """``exp(u) - 1 - u``, without the cancellation at small ``u``.

    It is multiplied by half the degrees of freedom, so at 1e7 of them the plain
    expression would cost seven digits of the log-density.
    """
    series = xp.zeros_like(u)
    for order in range(12, 1, -1):
        series = series * u + 1.0 / math.factorial(order)
    return xp.where(xp.abs(u) < 0.1, series * u * u, xp.expm1(u) - u)


@dataclasses.dataclass(frozen=True)
class MixtureRule:
    """The lattice for one Student-t block: constants, from its size and degrees of freedom."""

    #: ``nu``.
    degrees: float
    #: The number of samples ``N`` it was built for.
    size: int
    #: How many directions ``T`` has; the rest of its eigenvalues are zero.
    rank: int
    #: The spacing ``h`` in ``log(lambda)``.
    step: float
    #: The index of the uppermost node.
    last: int
    #: The prior's own lower edge, before the residual moves it.
    lower_tail: float
    #: ``log h`` plus the constant of the density of ``log(lambda)``.
    log_constant: float
    #: The bound on the relative quadrature error at this spacing.
    error_bound: float


def mixture_rule(
    degrees: float, size: int, step: float | None = None, rank: int | None = None
) -> MixtureRule:
    """The rule for *size* samples and *degrees* of freedom.

    With *step* ``None`` the spacing is derived. A given one is used as it is, and
    ``ValueError`` says that it asks for more nodes than any evaluation should have;
    how coarse a one to accept is the caller's to decide, by :attr:`~MixtureRule.error_bound`.
    *rank* is that of ``T``, full unless said otherwise.
    """
    nu = float(degrees)
    shape = 0.5 * (nu + size)
    derived = largest_step(shape)
    if step is None:
        step = derived
    # Chernoff: P(log lambda < u) and P(log lambda > u) are each at most
    # exp(-shape (e^u - 1 - u)) for a Gamma(shape, shape) on that side of zero.
    lower_tail = -_tail(2.0 * _TRUNCATION / nu, -1.0)
    # The posterior of lambda is stochastically below Gamma((nu + N)/2, nu/2).
    upper = _tail(_TRUNCATION / shape, 1.0) + math.log1p(size / nu)
    bound = error_bound(step, shape)
    if (upper - lower_tail) / step > _NODES_ACROSS_THE_PRIOR:
        raise ValueError(
            f"a spacing of {step:.3g} needs {(upper - lower_tail) / step:.3g} nodes for the "
            f"smallest residual, where the limit "
            f"is {_NODES_ACROSS_THE_PRIOR}; the derived spacing of {derived:.3g} needs "
            f"{(upper - lower_tail) / derived:.0f}, and its error is already below rounding"
        )
    half = 0.5 * nu
    if half < 20.0:
        constant = half * math.log(half) - half - math.lgamma(half)
    else:  # The Stirling series: the terms above are nu log(nu) large and cancel.
        inverse = 1.0 / half**2
        series = 1.0 / 12.0 - inverse * (1.0 / 360.0 - inverse * (1.0 / 1260.0 - inverse / 1680.0))
        constant = 0.5 * math.log(half / (2.0 * math.pi)) - series / half
    return MixtureRule(
        degrees=nu,
        size=int(size),
        rank=int(size if rank is None else rank),
        step=float(step),
        last=math.ceil(upper / step),
        lower_tail=lower_tail,
        log_constant=constant + math.log(step),
        error_bound=bound,
    )


def _tail(level: float, sign: float) -> float:
    """The ``x > 0`` with ``exp(sign x) - 1 - sign x = level``."""
    top = math.sqrt(2.0 * level) + level
    if sign > 0.0:
        top = min(top, math.log1p(level) + math.sqrt(2.0 * level) + 1.0)
    root = scipy.optimize.brentq(
        lambda x: float(excess(np, np.float64(sign * x))) - level, 0.0, top, xtol=1e-14 * top
    )
    return float(cast("float", root))  # full_output is off, so the root alone


def first_node(xp: Any, rule: MixtureRule, scaled: Any, whitened: Any) -> Any:
    r"""The index of the lowest node a residual needs, as a float.

    Two bounds on where the mass can be, both proved, and the higher wins.
    *scaled* is :math:`q = r^T T^{-1} r` over the directions ``T`` has: the
    posterior of :math:`\lambda` is stochastically above
    :math:`\mathrm{Gamma}(\nu/2, (\nu + q)/2)`. *whitened* is
    :math:`|z|^2 = r^T (A + T)^{-1} r`: the likelihood factor is at most 1 below
    :math:`\lambda = 1` and, by Jensen's inequality, at least
    :math:`\exp(-|z|^2/2 - N/\nu)` on average. The first is the sharper for an
    outlier, the second for many degrees of freedom.
    """
    nu = rule.degrees
    by_scale = rule.lower_tail - xp.log1p(scaled / nu)
    level = (2.0 / nu) * (_TRUNCATION + 0.5 * whitened + rule.size / nu)
    depth = xp.sqrt(2.0 * level) + level
    for _ in range(3):  # Newton on a convex function, from above: it stays above.
        depth = depth - (excess(xp, -depth) - level) / -xp.expm1(-depth)
    lower = xp.maximum(by_scale, -depth)
    lower = xp.where(xp.isfinite(lower), lower, rule.lower_tail * xp.ones_like(lower))
    index = xp.floor(lower / rule.step)
    return xp.maximum(index, (rule.last - NODES_MAX + 1) * xp.ones_like(index))


def fewest_nodes(rule: MixtureRule) -> int:
    """How many nodes :func:`evaluate` uses for a residual of zero; an outlier takes more."""
    return rule.last + 1 - int(first_node(np, rule, np.float64(0.0), np.float64(0.0)))


def threshold(xp: Any, eigenvalues: Any, rank: int) -> Any:
    """Ascending *eigenvalues* of ``R^-1 T R^-T`` in ``[0, 1]``, rounding set to zero.

    A direction ``T`` does not have must keep its Gaussian tail; what rounding leaves
    there would give it a Student-t's. All but the *rank* largest are such, however
    large the rounding of an ill-conditioned ``A + T`` makes them. One ``T`` does have
    is known to ``N`` machine epsilons **of the largest**, and is lost below that.
    """
    count = eigenvalues.shape[-1]
    position = xp.cumsum(xp.ones_like(eigenvalues), -1)
    kept = (position > count - rank) & (eigenvalues > count * _EPS * eigenvalues[..., -1:])
    return xp.where(kept, xp.clip(eigenvalues, 0.0, 1.0), 0.0 * eigenvalues)


def node_block(
    xp: Any, rule: MixtureRule, nodes: Any, eigenvalues: Any, z: Any
) -> tuple[Any, Any, Any, Any]:
    """``(terms, s, 1/m, z/m)`` at the lattice points *nodes* (``u``, one axis).

    *terms* are the logarithms whose ``logsumexp`` is the log-density without its
    ``-log|R| - (N/2) log(2 pi)``. Leading axes of *eigenvalues* and *z* are a batch;
    the node axis comes before the sample axis.
    """
    inverse_scale = xp.exp(-nodes)
    e = eigenvalues[..., None, :]
    m = (1.0 - e) + inverse_scale[:, None] * e
    precision = 1.0 / m
    b = z[..., None, :] * precision
    prior = rule.log_constant - 0.5 * rule.degrees * excess(xp, nodes)
    terms = prior - 0.5 * xp.sum(xp.log(m) + z[..., None, :] * b, axis=-1)
    return terms, inverse_scale, precision, b


@dataclasses.dataclass(frozen=True)
class MixtureNodes:
    """Every node of one evaluation, in numpy."""

    #: The log-density, without ``-log|R| - (N/2) log(2 pi)``.
    log_density: float
    #: The posterior weight of each node; they sum to one.
    weights: np.ndarray
    #: ``s = 1/lambda`` at each node.
    inverse_scale: np.ndarray
    #: ``1/m``, ``(nodes, N)``.
    precision: np.ndarray
    #: ``z/m``, ``(nodes, N)``.
    b: np.ndarray
    #: Whether :data:`NODES_MAX` cut the lattice short, so that this is too low.
    cut: bool


def evaluate(rule: MixtureRule, eigenvalues: np.ndarray, z: np.ndarray) -> MixtureNodes:
    """The quadrature in numpy, for one residual. It holds several nodes x N arrays."""
    present = eigenvalues > 0.0
    with np.errstate(over="ignore", invalid="ignore"):
        scaled = np.sum(z[present] ** 2 / eigenvalues[present])
        first = int(first_node(np, rule, np.float64(scaled), np.float64(np.sum(z**2))))
        nodes = rule.step * np.arange(first, rule.last + 1, dtype=np.float64)
        terms, inverse_scale, precision, b = node_block(np, rule, nodes, eigenvalues, z)
    cut = nodes.size >= NODES_MAX
    peak = float(np.max(terms))
    if not math.isfinite(peak):
        weights = np.full(terms.shape, np.nan)
        return MixtureNodes(-math.inf, weights, inverse_scale, precision, b, cut)
    relative = np.exp(terms - peak)
    total = float(np.sum(relative))
    return MixtureNodes(peak + math.log(total), relative / total, inverse_scale, precision, b, cut)
