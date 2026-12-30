r"""A positive-definite system's two scalars, with derivatives that keep their digits.

**W8.37.** jax differentiates ``|L^-1 b|^2``, with ``A = L L^T``, one step at a time:
the factor's rule forms ``dL = L phi(L^-1 dA L^-T)``, and the triangular solve's rule
then applies ``L^-1`` to it. The ``L`` and the ``L^-1`` cancel on paper. In floating
point the rounding of the product is multiplied by the factor's condition number:
for an equispaced-Fourier likelihood at a signal-to-noise ratio of 1e4 no digit of
the length scale's gradient was left, in forward or reverse mode, though the value
was good to 1e-4 and nothing was raised.

The rules here are the implicit ones, which never form ``dL``:

.. math::
    \mathrm d (b^{\mathsf T} A^{-1} b) = 2 x^{\mathsf T}\mathrm db
        - x^{\mathsf T}\,\mathrm dA\, x, \quad x = A^{-1} b ,
    \qquad
    \mathrm d \log|A| = \operatorname{tr}(A^{-1}\,\mathrm dA) .

The second derivative of the logarithm needs :math:`A^{-1}\,\mathrm dA\,A^{-1}`, which is
computed whitened, :math:`L^{-\mathsf T}(L^{-1}\,\mathrm dA\,L^{-\mathsf T})L^{-1}`:
the product ``dA A^-1`` is not balanced, and lost the Hessian's digits when it was
formed. Both solves are :func:`jax.lax.custom_linear_solve`, so what they are the
solution of is known to jax, and derivatives of every order are right.

**What a caller must give:** a *matrix* that is real, positive-definite, and full and
symmetric as a function of its inputs, so that its tangents are symmetric too. None of
it is checked. With a tangent that is not symmetric the second derivatives are wrong;
one triangle of a matrix is silently symmetrised; a complex Hermitian matrix gives a
wrong quadratic form.

*lower* is the factor of *matrix*, from :func:`factor`. It carries no derivative of
its own; the derivative is taken through *matrix*.
"""

from __future__ import annotations

import jax
import jax.numpy as jnp
import jax.scipy.linalg as jsl

__all__ = ["factor", "log_determinant", "quadratic_form"]

type _Triple = tuple[jax.Array, jax.Array, jax.Array]
type _Pair = tuple[jax.Array, jax.Array]


def factor(matrix: jax.Array) -> jax.Array:
    """The lower Cholesky factor, as a constant. **NaN** where *matrix* is not definite.

    *matrix* is real, full and symmetric, as the module docstring says.
    """
    return jnp.linalg.cholesky(jax.lax.stop_gradient(matrix))


def _solve(matrix: jax.Array, lower: jax.Array, right: jax.Array) -> jax.Array:
    """``A^-1 B``."""
    return jax.lax.custom_linear_solve(
        lambda x: matrix @ x,
        right,
        solve=lambda _, b: jsl.cho_solve((lower, True), b),
        symmetric=True,
    )


def _sandwich(matrix: jax.Array, lower: jax.Array, middle: jax.Array) -> jax.Array:
    """``A^-1 B A^-1`` for a square *middle*, through ``L^-1 B L^-T``."""

    def solve(_: object, block: jax.Array) -> jax.Array:
        for transposed in (False, True):
            for _side in range(2):  # one side of the block, then the other
                block = jsl.solve_triangular(lower, block, lower=True, trans=int(transposed)).T
        return block

    return jax.lax.custom_linear_solve(
        lambda x: matrix @ x @ matrix, middle, solve=solve, symmetric=True
    )


@jax.custom_jvp
def _inverse(matrix: jax.Array, lower: jax.Array) -> jax.Array:
    del matrix
    return jsl.cho_solve((lower, True), jnp.eye(lower.shape[0], dtype=lower.dtype))


@_inverse.defjvp
def _inverse_jvp(primals: _Pair, tangents: _Pair) -> _Pair:
    return _inverse(*primals), -_sandwich(*primals, tangents[0])


@jax.custom_jvp
def quadratic_form(matrix: jax.Array, lower: jax.Array, right: jax.Array) -> jax.Array:
    """``tr(B^T A^-1 B)`` for an ``(m, k)`` block; *matrix* and its tangents symmetric."""
    del matrix
    whitened = jsl.solve_triangular(lower, right, lower=True)
    return jnp.sum(whitened * whitened)


@quadratic_form.defjvp
def _quadratic_form_jvp(primals: _Triple, tangents: _Triple) -> _Pair:
    solution = _solve(*primals)
    change = 2.0 * tangents[2] - tangents[0] @ solution
    return quadratic_form(*primals), jnp.sum(solution * change)


@jax.custom_jvp
def log_determinant(matrix: jax.Array, lower: jax.Array) -> jax.Array:
    """``log|A|``; *matrix* and its tangents symmetric."""
    del matrix
    return 2.0 * jnp.sum(jnp.log(jnp.diag(lower)))


@log_determinant.defjvp
def _log_determinant_jvp(primals: _Pair, tangents: _Pair) -> _Pair:
    return log_determinant(*primals), jnp.sum(_inverse(*primals) * tangents[0])
