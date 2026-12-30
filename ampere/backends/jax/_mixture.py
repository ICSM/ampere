"""The scale mixture of :mod:`ampere.core.scale_mixture`, traced and differentiated in jax.

Two log-densities: :func:`log_density` from the full covariance, for an estimated
covariance beside a Gaussian process, and :func:`diagonal_log_density` from a
decomposition made once, for one beside fixed uncertainties.

**The derivatives are written out, not traced.** Differentiating ``eigh`` divides
by differences of eigenvalues, and a process with no uncertainties beside it has
repeated ones by construction: the result is NaN, or finite and wrong by some per
cent. The density depends on the decomposition only through symmetric functions
of it, whose derivatives contain no such difference:

* first, ``d log p / dA = (1/2) sum_k w_k (a_k a_k^T - S_k^-1)`` and
  ``d log p / dr = -sum_k w_k a_k``, with ``S_k = A + s_k T``,
  ``a_k = S_k^-1 r`` and ``w_k`` the nodes' posterior weights;
* second, the derivative of those two expressions, :func:`_curve`.

A third derivative is refused by name.

**The lattice's length depends on the residual**, so it is a ``while_loop`` over
blocks of nodes, with running sums rescaled as the largest term is found.
"""

from __future__ import annotations

import functools
from collections.abc import Callable
from typing import Any

import jax
import jax.numpy as jnp
import jax.scipy.linalg as jsl
from jax import lax

from ampere.core.exceptions import CapabilityError
from ampere.core.scale_mixture import MixtureRule, first_node, node_block, threshold

__all__ = ["diagonal_log_density", "log_density"]

_BLOCK = 64


def _over_nodes(
    rule: MixtureRule, e: jax.Array, z: jax.Array, gather: Callable[..., Any]
) -> tuple[jax.Array, Any]:
    """The log-density, and the posterior mean over the nodes of what *gather* sums.

    *gather* is given ``(w, precision, b)`` for one block of nodes and returns a
    tree of sums over it, each linear in ``w``.
    """
    present = e > 0.0
    scaled = jnp.sum(jnp.where(present, z**2 / jnp.where(present, e, 1.0), 0.0))
    first = first_node(jnp, rule, scaled, jnp.sum(z**2)).astype(jnp.int64)
    offsets = jnp.arange(_BLOCK)

    def block(index: jax.Array, top: jax.Array | None) -> tuple[jax.Array, Any]:
        position = index + offsets
        terms, _, precision, b = node_block(jnp, rule, rule.step * position, e, z)
        terms = jnp.where(position <= rule.last, terms, -jnp.inf)
        largest = jnp.max(terms) if top is None else jnp.maximum(top, jnp.max(terms))
        weights = jnp.exp(terms - largest)
        return largest, (jnp.sum(weights), gather(weights, precision, b))

    def step(state: tuple[Any, ...]) -> tuple[Any, ...]:
        index, peak, sums = state
        largest, added = block(index, peak)
        shrink = jnp.exp(peak - largest)
        return (
            index + _BLOCK,
            largest,
            jax.tree_util.tree_map(lambda old, new: shrink * old + new, sums, added),
        )

    peak, sums = block(first, None)
    _, peak, (total, gathered) = lax.while_loop(
        lambda state: state[0] <= rule.last, step, (first + _BLOCK, peak, sums)
    )
    return peak + jnp.log(total), jax.tree_util.tree_map(lambda item: item / total, gathered)


def _slope(rule: MixtureRule, e: jax.Array, z: jax.Array, matrix: bool) -> tuple[Any, ...]:
    """``(log p, sum w b, sum w (b b^T - diag 1/m))`` in the eigenbasis."""

    def gather(w: jax.Array, precision: jax.Array, b: jax.Array) -> Any:
        if not matrix:
            return (w @ b,)
        return w @ b, w @ precision, (b * w[:, None]).T @ b

    value, sums = _over_nodes(rule, e, z, gather)
    if not matrix:
        return value, sums[0], None
    return value, sums[0], sums[2] - jnp.diag(sums[1])


def _curve(
    rule: MixtureRule, e: jax.Array, z: jax.Array, moved: jax.Array | None, rho: jax.Array
) -> tuple[jax.Array, jax.Array | None]:
    """How :func:`_slope`'s two sums change, in the eigenbasis.

    *moved* is the covariance's change and *rho* the residual's, both in the
    basis of ``V^T R^-1``. With ``g_k`` the change of a node's log term and
    ``c_k`` that of ``b_k``, everything is a product of node averages.
    """

    def gather(w: jax.Array, precision: jax.Array, b: jax.Array) -> Any:
        if moved is None:
            g = -(b @ rho)
            c = precision * rho
            return w @ g, w @ b, (w * g) @ b, w @ c
        pushed = b @ moved
        g = 0.5 * (jnp.sum(pushed * b, axis=1) - precision @ jnp.diag(moved)) - b @ rho
        c = precision * (rho - pushed)
        wg = w * g
        return (
            w @ g,
            w @ b,
            wg @ b,
            w @ c,
            w @ precision,
            wg @ precision,
            (b * w[:, None]).T @ b,
            (b * wg[:, None]).T @ b,
            (c * w[:, None]).T @ b,
            (precision * w[:, None]).T @ precision,
        )

    _, sums = _over_nodes(rule, e, z, gather)
    mean, first, tilted, turned = sums[:4]
    change = tilted - mean * first + turned
    if moved is None:
        return change, None
    diagonal, tilted_diagonal, outer, tilted_outer, cross, squares = sums[4:]
    return change, (
        tilted_outer
        - mean * outer
        - jnp.diag(tilted_diagonal - mean * diagonal)
        + cross
        + cross.T
        + moved * squares
    )


@jax.custom_jvp
def _differentiated_twice(arrays: Any) -> Any:
    """The identity, refusing a tangent: what stands between a Hessian and a third derivative."""
    return arrays


@_differentiated_twice.defjvp
def _differentiated_twice_jvp(primals: Any, tangents: Any) -> Any:
    del primals, tangents
    raise CapabilityError(
        "an estimated covariance's Student-t beside other noise terms has first and second "
        "derivatives on jax and no third: they are written out, because differentiating the "
        "eigendecomposition is unsafe where eigenvalues repeat."
    )


def _symmetric(apply: Callable[[Any], Any], tangent: Any) -> Any:
    """*apply*, a Hessian, as a linear map jax can transpose: it is its own transpose.

    Written as the "solve" of a trivial system because that is the primitive that
    takes a transpose rule from its caller; a ``while_loop`` has none.
    """
    return lax.custom_linear_solve(
        lambda item: item, tangent, solve=lambda _, item: apply(item), symmetric=True
    )


# -- from a decomposition made once -------------------------------------------


@functools.partial(jax.custom_jvp, nondiff_argnums=(0,))
def diagonal_log_density(rule: MixtureRule, e: jax.Array, z: jax.Array) -> jax.Array:
    """``log`` of the quadrature over constants *e*, differentiable in *z*."""
    return _slope(rule, e, z, matrix=False)[0]


@diagonal_log_density.defjvp
def _diagonal_jvp(rule: MixtureRule, primals: Any, tangents: Any) -> Any:
    value, slope = _diagonal_state(rule, *primals)
    return value, slope @ tangents[1]


@functools.partial(jax.custom_jvp, nondiff_argnums=(0,))
def _diagonal_state(rule: MixtureRule, e: jax.Array, z: jax.Array) -> Any:
    value, mean, _ = _slope(rule, e, z, matrix=False)
    return value, -mean


@_diagonal_state.defjvp
def _diagonal_state_jvp(rule: MixtureRule, primals: Any, tangents: Any) -> Any:
    e, z = primals
    value, slope = _diagonal_state(rule, e, z)
    e, z = _differentiated_twice((e, z))
    change = _symmetric(lambda dz: -_curve(rule, e, z, None, dz)[0], tangents[1])
    return (value, slope), (slope @ tangents[1], change)


# -- from the full covariance -------------------------------------------------


def _decomposed(
    rank: int, scale: jax.Array, total: jax.Array, residual: jax.Array
) -> tuple[Any, ...]:
    """``(works, log|R|, e, z, R^-T V)``; the identity stands in for a failed factorisation."""
    identity = jnp.eye(total.shape[-1], dtype=total.dtype)
    lower = jnp.linalg.cholesky(jnp.where(jnp.all(jnp.isfinite(total)), total, identity))
    works = jnp.logical_and(jnp.all(jnp.isfinite(total)), jnp.all(jnp.isfinite(lower)))
    lower = jnp.where(works, lower, identity)
    half = jsl.solve_triangular(lower, scale, lower=True)
    reduced = jsl.solve_triangular(lower, half.T, lower=True)
    e, vectors = jnp.linalg.eigh(0.5 * (reduced + reduced.T), symmetrize_input=False)
    basis = jsl.solve_triangular(lower, vectors, lower=True, trans=1)
    return (
        works,
        jnp.sum(jnp.log(jnp.diag(lower))),
        threshold(jnp, e, rank),
        residual @ basis,
        basis,
    )


@functools.partial(jax.custom_jvp, nondiff_argnums=(0,))
def log_density(
    rule: MixtureRule, scale: jax.Array, total: jax.Array, residual: jax.Array
) -> jax.Array:
    """``log int Gamma(l) N(residual; 0, total + (1/l - 1) scale) dl + (N/2) log 2 pi``.

    *total* is ``A + T`` and *scale* the constant ``T``: differentiable in *total* and
    *residual*, whose derivatives are those in ``A`` and ``r``. The value and both
    gradients are NaN where *total* has no Cholesky factor.
    """
    works, log_root, e, z, _ = _decomposed(rule.rank, scale, total, residual)
    return jnp.where(works, _slope(rule, e, z, matrix=False)[0] - log_root, jnp.nan)


@log_density.defjvp
def _log_density_jvp(rule: MixtureRule, primals: Any, tangents: Any) -> Any:
    value, by_total, by_residual = _state(rule, *primals)
    return value, jnp.sum(by_total * tangents[1]) + by_residual @ tangents[2]


@functools.partial(jax.custom_jvp, nondiff_argnums=(0,))
def _state(rule: MixtureRule, scale: jax.Array, total: jax.Array, residual: jax.Array) -> Any:
    """The log-density with its gradients in *total* and in *residual*."""
    works, log_root, e, z, basis = _decomposed(rule.rank, scale, total, residual)
    value, mean, inner = _slope(rule, e, z, matrix=True)
    return (
        jnp.where(works, value - log_root, jnp.nan),
        # Not the stand-in's: a slope of zero there would read as a stationary point.
        jnp.where(works, 0.5 * basis @ inner @ basis.T, jnp.nan),
        jnp.where(works, -basis @ mean, jnp.nan),
    )


@_state.defjvp
def _state_jvp(rule: MixtureRule, primals: Any, tangents: Any) -> Any:
    value, by_total, by_residual = _state(rule, *primals)
    _, total_dot, residual_dot = tangents
    _, _, e, z, basis = _decomposed(rule.rank, *_differentiated_twice(primals))

    def hessian(tangent: tuple[jax.Array, jax.Array]) -> tuple[jax.Array, jax.Array]:
        moved = 0.5 * (tangent[0] + tangent[0].T)
        mean, inner = _curve(rule, e, z, basis.T @ moved @ basis, tangent[1] @ basis)
        return 0.5 * basis @ inner @ basis.T, -basis @ mean

    changes = _symmetric(hessian, (total_dot, residual_dot))
    first = jnp.sum(by_total * total_dot) + by_residual @ residual_dot
    return (value, by_total, by_residual), (first, *changes)
