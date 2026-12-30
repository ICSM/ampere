"""The scale mixture of :mod:`ampere.core.scale_mixture`, differentiable in torch.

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

The number of nodes depends on the residual, which ``torch.vmap`` cannot trace, so
each function carries its own ``vmap`` rule: everything here takes leading batch
axes, and a batch shares the longest lattice any member needs.
"""

from __future__ import annotations

from typing import Any

import torch

from ampere.core.exceptions import CapabilityError
from ampere.core.scale_mixture import MixtureRule, first_node, node_block, threshold

__all__ = ["diagonal_log_density", "log_density"]

#: A node with less than this share of the mass in every member of a batch is
#: left out of the sums over nodes.
_NEGLIGIBLE = 1e-20


def _nodes(rule: MixtureRule, e: torch.Tensor, z: torch.Tensor) -> tuple[torch.Tensor, ...]:
    """``(log p, w, 1/m, z/m)``: the value, and the nodes that carry any of it."""
    present = e > 0.0
    ratio = z**2 / torch.where(present, e, torch.ones_like(e))
    scaled = torch.where(present, ratio, torch.zeros_like(ratio)).sum(-1)
    first = int(first_node(torch, rule, scaled, (z**2).sum(-1)).min())
    nodes = rule.step * torch.arange(first, rule.last + 1, dtype=z.dtype, device=z.device)
    terms, _, precision, b = node_block(torch, rule, nodes, e, z)
    peak = terms.amax(-1, keepdim=True)
    relative = torch.exp(terms - peak)
    total = relative.sum(-1, keepdim=True)
    weights = relative / total
    value = (peak + torch.log(total)).squeeze(-1)
    keep = (weights > _NEGLIGIBLE).reshape(-1, nodes.shape[0]).any(0)
    return value, weights[..., keep], precision[..., keep, :], b[..., keep, :]


def _average(weights: torch.Tensor, items: torch.Tensor) -> torch.Tensor:
    return (weights[..., None] * items).sum(-2)


def _slope(weights: torch.Tensor, precision: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    """``sum w (b b^T - diag 1/m)`` in the eigenbasis."""
    outer = (b * weights[..., None]).mT @ b
    return outer - torch.diag_embed(_average(weights, precision))


def _curve(
    weights: torch.Tensor,
    precision: torch.Tensor,
    b: torch.Tensor,
    moved: torch.Tensor | None,
    rho: torch.Tensor,
) -> tuple[torch.Tensor, torch.Tensor | None]:
    """How ``sum w b`` and :func:`_slope` change, in the eigenbasis.

    *moved* is the covariance's change and *rho* the residual's, both in the
    basis of ``V^T R^-1``.
    """
    log_change = -(b @ rho[..., None]).squeeze(-1)
    turned = precision * rho[..., None, :]
    if moved is not None:
        pushed = b @ moved
        diagonal = torch.diagonal(moved, dim1=-2, dim2=-1)
        log_change = log_change + 0.5 * (
            (pushed * b).sum(-1) - (precision @ diagonal[..., None]).squeeze(-1)
        )
        turned = turned - precision * pushed
    tilted = weights * (log_change - (weights * log_change).sum(-1, keepdim=True))
    change = _average(tilted, b) + _average(weights, turned)
    if moved is None:
        return change, None
    cross = (turned * weights[..., None]).mT @ b
    squares = (precision * weights[..., None]).mT @ precision
    return change, _slope(tilted, precision, b) + cross + cross.mT + moved * squares


def _decomposed(
    rank: int, scale: torch.Tensor, total: torch.Tensor, residual: torch.Tensor
) -> tuple[torch.Tensor, ...]:
    """``(works, log|R|, e, z, R^-T V)``; the identity stands in for a failed factorisation."""
    identity = torch.eye(total.shape[-1], dtype=total.dtype, device=total.device)
    finite = torch.isfinite(total).all(-1).all(-1)
    lower, info = torch.linalg.cholesky_ex(torch.where(finite[..., None, None], total, identity))
    works = torch.logical_and(finite, info == 0)
    lower = torch.where(works[..., None, None], lower, identity)
    half = torch.linalg.solve_triangular(lower, scale.expand_as(lower), upper=False)
    reduced = torch.linalg.solve_triangular(lower, half.mT, upper=False)
    e, vectors = torch.linalg.eigh(0.5 * (reduced + reduced.mT))
    basis = torch.linalg.solve_triangular(lower.mT, vectors, upper=True)
    z = (basis.mT @ residual[..., None]).squeeze(-1)
    log_root = torch.log(torch.diagonal(lower, dim1=-2, dim2=-1)).sum(-1)
    return works, log_root, threshold(torch, e, rank), z, basis


def _batched(size: int, in_dims: Any, tensors: Any) -> list[torch.Tensor]:
    """*tensors* with the mapped axis first on every one."""
    return [
        tensor.unsqueeze(0).expand(size, *tensor.shape) if axis is None else tensor.movedim(axis, 0)
        for axis, tensor in zip(in_dims, tensors, strict=True)
    ]


def _refuse_a_third() -> CapabilityError:
    return CapabilityError(
        "an estimated covariance's Student-t beside other noise terms has first and second "
        "derivatives on torch and no third: they are written out, because differentiating the "
        "eigendecomposition is unsafe where eigenvalues repeat."
    )


class _Density(torch.autograd.Function):
    """``(rule, scale, total, residual) -> (log p, d/d total, d/d residual)``.

    The two gradients are outputs so that a second derivative reaches them
    through this same node, and an ordinary backward pass has them already.
    """

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        rule: MixtureRule, scale: torch.Tensor, total: torch.Tensor, residual: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        works, log_root, e, z, basis = _decomposed(rule.rank, scale, total, residual)
        value, weights, precision, b = _nodes(rule, e, z)
        value = torch.where(works, value - log_root, torch.full_like(value, torch.nan))
        by_total = 0.5 * basis @ _slope(weights, precision, b) @ basis.mT
        by_residual = -(basis @ _average(weights, b)[..., None]).squeeze(-1)
        # Not the stand-in's: a slope of zero there would read as a stationary point.
        by_total = torch.where(works[..., None, None], by_total, torch.nan)
        by_residual = torch.where(works[..., None], by_residual, torch.nan)
        return value, by_total, by_residual

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        ctx.rule = inputs[0]
        ctx.save_for_backward(*inputs[1:], *output[1:])
        ctx.set_materialize_grads(False)

    @staticmethod
    def backward(ctx: Any, *cotangents: Any) -> Any:  # pyrefly: ignore[bad-override]
        scale, total, residual, by_total, by_residual = ctx.saved_tensors
        of_value, of_total, of_residual = cotangents
        moved = torch.zeros_like(total)
        shifted = torch.zeros_like(residual)
        if of_value is not None:
            moved = moved + of_value[..., None, None] * by_total
            shifted = shifted + of_value[..., None] * by_residual
        if of_total is not None or of_residual is not None:
            # A Hessian is its own transpose, so the reverse rule is the forward one.
            along_total = torch.zeros_like(total) if of_total is None else of_total
            along_residual = torch.zeros_like(residual) if of_residual is None else of_residual
            changes = _Curvature.apply(
                ctx.rule, scale, total, residual, along_total, along_residual
            )
            moved, shifted = moved + changes[0], shifted + changes[1]
        return None, None, moved, shifted

    @staticmethod
    def vmap(info: Any, in_dims: Any, rule: MixtureRule, *tensors: Any) -> Any:  # pyrefly: ignore[bad-override]
        return _Density.apply(rule, *_batched(info.batch_size, in_dims[1:], tensors)), (0, 0, 0)


class _Curvature(torch.autograd.Function):
    """The density's Hessian in ``(total, residual)``, applied to a direction."""

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        rule: MixtureRule,
        scale: torch.Tensor,
        total: torch.Tensor,
        residual: torch.Tensor,
        along_total: torch.Tensor,
        along_residual: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        _, _, e, z, basis = _decomposed(rule.rank, scale, total, residual)
        _, *nodes = _nodes(rule, e, z)
        moved = 0.5 * (along_total + along_total.mT)
        rho = (basis.mT @ along_residual[..., None]).squeeze(-1)
        change, inner = _curve(nodes[0], nodes[1], nodes[2], basis.mT @ moved @ basis, rho)
        assert inner is not None  # the covariance moved
        return 0.5 * basis @ inner @ basis.mT, -(basis @ change[..., None]).squeeze(-1)

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        del ctx, inputs, output

    @staticmethod
    def backward(ctx: Any, *cotangents: Any) -> Any:  # pyrefly: ignore[bad-override]
        raise _refuse_a_third()

    @staticmethod
    def vmap(info: Any, in_dims: Any, rule: MixtureRule, *tensors: Any) -> Any:  # pyrefly: ignore[bad-override]
        return _Curvature.apply(rule, *_batched(info.batch_size, in_dims[1:], tensors)), (0, 0)


class _DiagonalDensity(torch.autograd.Function):
    """``(rule, e, z) -> (log p, d/dz)``, with *e* a constant."""

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        rule: MixtureRule, e: torch.Tensor, z: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        value, weights, _, b = _nodes(rule, e, z)
        return value, -_average(weights, b)

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        ctx.rule = inputs[0]
        ctx.save_for_backward(*inputs[1:], output[1])
        ctx.set_materialize_grads(False)

    @staticmethod
    def backward(ctx: Any, *cotangents: Any) -> Any:  # pyrefly: ignore[bad-override]
        e, z, slope = ctx.saved_tensors
        of_value, of_slope = cotangents
        moved = torch.zeros_like(z)
        if of_value is not None:
            moved = moved + of_value[..., None] * slope
        if of_slope is not None:
            moved = moved + _DiagonalCurvature.apply(ctx.rule, e, z, of_slope)
        return None, None, moved

    @staticmethod
    def vmap(info: Any, in_dims: Any, rule: MixtureRule, *tensors: Any) -> Any:  # pyrefly: ignore[bad-override]
        return _DiagonalDensity.apply(rule, *_batched(info.batch_size, in_dims[1:], tensors)), (
            0,
            0,
        )


class _DiagonalCurvature(torch.autograd.Function):
    """That density's Hessian in *z*, applied to a direction."""

    @staticmethod
    def forward(  # pyrefly: ignore[bad-override]
        rule: MixtureRule, e: torch.Tensor, z: torch.Tensor, along: torch.Tensor
    ) -> torch.Tensor:
        _, *nodes = _nodes(rule, e, z)
        return -_curve(nodes[0], nodes[1], nodes[2], None, along)[0]

    @staticmethod
    def setup_context(ctx: Any, inputs: Any, output: Any) -> None:
        del ctx, inputs, output

    @staticmethod
    def backward(ctx: Any, *cotangents: Any) -> Any:  # pyrefly: ignore[bad-override]
        raise _refuse_a_third()

    @staticmethod
    def vmap(info: Any, in_dims: Any, rule: MixtureRule, *tensors: Any) -> Any:  # pyrefly: ignore[bad-override]
        return _DiagonalCurvature.apply(rule, *_batched(info.batch_size, in_dims[1:], tensors)), 0


def diagonal_log_density(rule: MixtureRule, e: torch.Tensor, z: torch.Tensor) -> torch.Tensor:
    """``log`` of the quadrature over constants *e*, differentiable in *z*."""
    return _DiagonalDensity.apply(rule, e, z)[0]


def log_density(
    rule: MixtureRule, scale: torch.Tensor, total: torch.Tensor, residual: torch.Tensor
) -> torch.Tensor:
    """``log int Gamma(l) N(residual; 0, total + (1/l - 1) scale) dl + (N/2) log 2 pi``.

    *total* is ``A + T`` and *scale* the constant ``T``: differentiable in *total* and
    *residual*, whose derivatives are those in ``A`` and ``r``. The value and both
    gradients are NaN where *total* has no Cholesky factor.
    """
    return _Density.apply(rule, scale, total, residual)[0]
