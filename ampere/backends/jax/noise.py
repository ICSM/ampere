"""Prediction-aware noise on the jax path: ``FractionalModelNoise`` and its GP composition.

``likelihoods.md`` §5 fixes the name and the semantics —
``sigma_eff**2 = (s * sigma_data)**2 + (f * predicted)**2`` — and X-1's ruling
(2026-09-03) makes this a *standard library* noise model rather than part of
the backend-neutral vocabulary. So each backend ships one, and this is the jax
one: the same two classes, the same declaration, ``f`` an ordinary fitted
parameter, and the quadrature done in ``jax.numpy``.

Both subclass their ``ampere.backends.reference`` counterparts for the same
reason the instrument steps do (see :mod:`ampere.backends.jax.instrument`): the
declaration — what ``f`` is, how it is resolved out of the likelihood-wide
values, which composition each class is — is not arithmetic and must not be
written twice, or the two backends would eventually declare different things
and the conformance suite would call the difference numerical.

``sigma`` returns numpy
-----------------------
``NoiseModel.sigma``'s callers (``Likelihood.log_prob``,
``Likelihood.conditional``, ``Dataset.draw_observation``) are the core's, and
they work in numpy — so the contract surface converts at its boundary, exactly
as the models' ``evaluate`` does. :meth:`FractionalModelNoise.sigma_jax` is the
traced surface that :mod:`ampere.backends.jax.problem` composes, and it is
where the gradient with respect to ``f`` actually flows.

The capability flags, and the gap they closed
--------------------------------------------
Every class here declares ``BACKEND = "jax"`` beside the other three flags.
W2.5 declared them against a set of ``Dataset.capability_parts`` that did not
yet include noise models, and recorded the gap: a problem could report
``backend="jax"`` while its noise model and GP solver ran in numpy. **W2.13
closed it** (ruled 2026-09-07, ``inference.md`` §10a, fold-in 7) — a
``NoiseModel`` and a ``GPSolver`` carry the four flags now, and
``Likelihood.capability_parts`` puts them on the composed problem.

That is why :class:`IndependentNoise` and :class:`GaussianProcessNoise` are
here at all. They add no arithmetic to ``ampere.core``'s: a plain noise model
declares ``scale`` and ``jitter`` and the native path transcribes the
quadrature (:mod:`ampere.backends.jax.problem`), and a GP noise model
delegates entirely to its kernel and solver. What they add is the
**declaration** — this is jax's — without which composing the core class into
a jax problem is now a backend disagreement. They keep the core classes' own
names deliberately: ``Likelihood.to_spec`` records
``type(noise).__name__`` and the conformance suite compares that string
across backends, so the same declaration must present the same name
everywhere.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, ClassVar

import jax
import jax.numpy as jnp
import numpy as np

from ampere.backends.reference.noise import (
    FractionalModelGPNoise as _ReferenceFractionalModelGPNoise,
)
from ampere.backends.reference.noise import (
    FractionalModelNoise as _ReferenceFractionalModelNoise,
)
from ampere.core import FixedCovarianceNoise as _CoreFixedCovarianceNoise
from ampere.core import GaussianProcessNoise as _CoreGaussianProcessNoise
from ampere.core import JointGaussianProcessNoise as _CoreJointGaussianProcessNoise
from ampere.core import IndependentNoise as _CoreIndependentNoise
from ampere.core import FunctionSamples, GPSolver, Kernel, LikelihoodError, NoiseModel
from ampere.core.fixed_covariance import FixedCovarianceSolver as _CoreFixedCovarianceSolver

from ._config import BACKEND, require_x64
from ._device import DEVICE, device_flag, resolve_device
from . import _mixture
from .gp import DenseGP

__all__ = [
    "FixedCovarianceNoise",
    "FractionalModelGPNoise",
    "FractionalModelNoise",
    "GaussianProcessNoise",
    "IndependentNoise",
    # W5.9 -- joint noise over a tuple of channels.
    "JointGaussianProcessNoise",
]


def _fraction(noise: NoiseModel, values: Mapping[str, Any]) -> Any:
    """Resolve ``f`` from the likelihood-wide *values*, unconverted.

    The mapping is filtered to this noise model's own names before ``context``:
    ``Likelihood.log_prob`` passes the flat, likelihood-wide resolved values,
    family parameters included, and completing a declaration against names it
    does not own is what the established ``IndependentNoise`` idiom avoids.

    The value is returned as it arrived — a float on the contract path, a jax
    array or tracer on the native one — because :func:`_inflate` is written to
    take either and the point of this backend is that the second case works.
    """
    own = {key: value for key, value in values.items() if key in noise.parameters}
    return noise.context(own)["f"]


def _check_fraction(fraction: Any, owner: str) -> float:
    """The contract path's validation of ``f``. Concrete values only.

    Deliberately absent from the traced path: a Python ``if`` on a tracer is an
    error rather than a branch, and the declaration is what keeps the condition
    from arising there — ``f`` is declared with a prior supported on the
    non-negative half-line, so no sampler proposes a value outside it. The
    check is still worth having here, where the value is concrete, because a
    *fixed* ``f`` is set by hand and a hand-set negative one is a typo.
    """
    value = float(fraction)
    if not np.isfinite(value) or value < 0.0:
        raise LikelihoodError(
            f"{owner}: the model-uncertainty fraction f must be finite and non-negative, got "
            f"{value!r}. It multiplies the prediction, so a negative value is not merely "
            f"meaningless — it is indistinguishable from its positive twin and would make the "
            f"posterior bimodal for no reason."
        )
    return value


def _inflate(base: Any, fraction: Any, predicted: Any, owner: str) -> jax.Array:
    """``sqrt(base**2 + (fraction * |predicted|)**2)``, in jax, float64.

    ``jnp.abs`` rather than the raw array: a complex family's prediction is
    complex128, and ``likelihoods.md`` §5 leaves projecting it to an amplitude
    to the noise model rather than doing it on the model's behalf.
    """
    if predicted is None:
        raise LikelihoodError(
            f"{owner} needs the model prediction to compute sigma_eff, but was passed none. "
            f"Every ampere call site supplies it — Likelihood.log_prob, Likelihood.conditional "
            f"and Dataset.draw_observation all pass predicted= (likelihoods.md §5, X-1) — so a "
            f"caller invoking sigma() by hand must pass it too."
        )
    scaled = jnp.asarray(fraction, dtype=jnp.float64) * jnp.abs(
        jnp.asarray(predicted, dtype=jnp.float64)
    )
    if base is None:
        # No per-sample uncertainties to combine with: the model error is the
        # whole of the noise. Well defined, and a family that cannot live
        # without observed uncertainties has already refused at composition
        # time via NoiseModel.check_compatible.
        return scaled
    return jnp.sqrt(jnp.asarray(base, dtype=jnp.float64) ** 2 + scaled**2)


class FractionalModelNoise(_ReferenceFractionalModelNoise):
    """``sigma_eff**2 = (s * sigma_data)**2 + (f * predicted)**2``, in jax.

    ``f`` is the fractional uncertainty on the *model*: the honest way to say
    "I do not believe this forward model to better than 10 %" without inventing
    a family or inflating the data's own error bars, which would say something
    different. A ``GaussianFamily`` with one of these stays
    :attr:`~ampere.core.Marginalisation.ANALYTIC` — a prediction-dependent
    sigma is still diagonal.

    Parameters
    ----------
    f
        The model-uncertainty fraction. A frozen ``scipy.stats`` distribution
        to fit it, or a number to hold it fixed.
    scale
        Optional multiplier on the *data's* uncertainties, inside the
        quadrature.
    jitter
        Optional noise floor added in quadrature to ``sigma_data``.
    device
        Platform name (``"cpu"``, the default) or an explicit ``jax.Device``.
        Never auto-detected; it sets the ``DEVICE`` capability flag and nothing
        else here — see the flag's own note.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    #: **True since slice 2** (W2.5). The flag means one thing on this
    #: backend: ``jax.vmap`` over the realised density
    #: (:meth:`~ampere.backends.jax.problem.LoweredProblem.log_prob_unconstrained_batched`)
    #: evaluates a stack of parameter vectors in one call, and it is measured
    #: rather than asserted -- ``tests/backends/test_jax.py`` compares a vmapped
    #: density against the same density in a loop. It is true here because every
    #: operation in this class is whole-array ``jax.numpy``: nothing branches on
    #: a value, nothing indexes by one, so vmap maps it as it maps any pure
    #: function. ``QuasisepGP`` is the one part of this backend that still says
    #: False, and says why.
    BATCHABLE: ClassVar[bool] = True
    #: Where this noise model declares itself to compute. **Per instance since
    #: slice 3** (W2.5): ``device=`` shadows the class default so that a
    #: composition mixing devices is refused at composition time. A noise model
    #: owns no arrays of its own -- every number it reports comes from the
    #: data container, the kernel and the solver -- so the keyword sets the
    #: capability flag and performs no ``device_put``; the pieces that do own
    #: arrays are the ones that move. Never auto-detected
    #: (``architecture.md`` §5); see :mod:`ampere.backends.jax._device`.
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND

    def __init__(
        self, f: Any, *, scale: Any = None, jitter: Any = None, device: Any = DEVICE
    ) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(f, scale=scale, jitter=jitter)
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))

    def sigma_jax(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: Any = None,
        base: Any = None,
    ) -> jax.Array:
        """The native surface: ``sigma_eff`` as a jax array, gradient intact.

        *base* (**W5.29**) is the quadrature of ``scale`` and ``jitter``
        against one draw's observation-context sigma, computed by the lowering
        because a traced context cannot be placed in a container for the
        contract surface to read; ``None`` reads the observed container's own,
        as before.
        """
        if base is None:
            base = super(_ReferenceFractionalModelNoise, self).sigma(
                observed, retain, values, predicted=None
            )
        return _inflate(base, _fraction(self, values), predicted, type(self).__name__)

    def sigma(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: np.ndarray | None = None,
    ) -> np.ndarray:
        base = super(_ReferenceFractionalModelNoise, self).sigma(
            observed, retain, values, predicted=predicted
        )
        fraction = _check_fraction(_fraction(self, values), type(self).__name__)
        return np.asarray(_inflate(base, fraction, predicted, type(self).__name__))


class FractionalModelGPNoise(_ReferenceFractionalModelGPNoise):
    """A misspecification GP *and* a fractional model uncertainty, in jax.

    ``likelihoods.md`` §5's composition: a subclass overriding only ``sigma``,
    so the marginal likelihood is
    ``N(0, K + diag(sigma_data**2 + (f*mu)**2))`` with no new mathematics. The
    two terms say different things and are not redundant — the GP models
    *correlated* structure the forward model gets wrong, ``f`` an uncorrelated,
    amplitude-proportional error — and fitting both lets the data decide how
    much of the misfit is smooth.

    Parameters
    ----------
    kernel
        The covariance kernel; its hyperparameters become this noise model's.
    solver
        GP solve strategy. Defaults to this backend's :class:`~ampere.backends.jax.DenseGP`
        rather than ``ampere.core``'s, so a jax noise model does not silently
        put a numpy Cholesky in the middle of a jax problem.
    f
        The model-uncertainty fraction, keyword-only so it can never be
        confused with the solver.
    scale, jitter
        Applied to the data's uncertainties inside the quadrature.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    #: **True since slice 2** (W2.5). The flag means one thing on this
    #: backend: ``jax.vmap`` over the realised density
    #: (:meth:`~ampere.backends.jax.problem.LoweredProblem.log_prob_unconstrained_batched`)
    #: evaluates a stack of parameter vectors in one call, and it is measured
    #: rather than asserted -- ``tests/backends/test_jax.py`` compares a vmapped
    #: density against the same density in a loop. It is true here because every
    #: operation in this class is whole-array ``jax.numpy``: nothing branches on
    #: a value, nothing indexes by one, so vmap maps it as it maps any pure
    #: function. ``QuasisepGP`` is the one part of this backend that still says
    #: False, and says why.
    BATCHABLE: ClassVar[bool] = True
    #: Where this noise model declares itself to compute. **Per instance since
    #: slice 3** (W2.5): ``device=`` shadows the class default so that a
    #: composition mixing devices is refused at composition time. A noise model
    #: owns no arrays of its own -- every number it reports comes from the
    #: data container, the kernel and the solver -- so the keyword sets the
    #: capability flag and performs no ``device_put``; the pieces that do own
    #: arrays are the ones that move. Never auto-detected
    #: (``architecture.md`` §5); see :mod:`ampere.backends.jax._device`.
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND

    def __init__(
        self,
        kernel: Kernel,
        solver: GPSolver | None = None,
        *,
        f: Any,
        scale: Any = None,
        jitter: Any = None,
        device: Any = DEVICE,
    ) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(
            kernel, DenseGP() if solver is None else solver, f=f, scale=scale, jitter=jitter
        )
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))

    def sigma_jax(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: Any = None,
        base: Any = None,
    ) -> jax.Array:
        """The native surface: ``sigma_eff`` as a jax array, gradient intact.

        *base* as :meth:`FractionalModelNoise.sigma_jax` takes it (**W5.29**).
        """
        if base is None:
            base = super(_ReferenceFractionalModelGPNoise, self).sigma(
                observed, retain, values, predicted=None
            )
        return _inflate(base, _fraction(self, values), predicted, type(self).__name__)

    def sigma(
        self,
        observed: FunctionSamples,
        retain: np.ndarray,
        values: Mapping[str, Any],
        *,
        predicted: np.ndarray | None = None,
    ) -> np.ndarray:
        base = super(_ReferenceFractionalModelGPNoise, self).sigma(
            observed, retain, values, predicted=predicted
        )
        fraction = _check_fraction(_fraction(self, values), type(self).__name__)
        return np.asarray(_inflate(base, fraction, predicted, type(self).__name__))


class IndependentNoise(_CoreIndependentNoise):
    """Uncorrelated noise, declared as this backend's.

    Identical to ``ampere.core.IndependentNoise`` in every respect but the
    capability flags: the declaration (``scale``, ``jitter``, their priors and
    bijections) is backend-neutral, and the quadrature
    ``sigma_eff² = (s·sigma_data)² + jitter²`` is transcribed into jax by
    :mod:`ampere.backends.jax.problem` rather than computed here, because the
    core's own :meth:`~ampere.core.NoiseModel.sigma` coerces with ``float()``.

    It exists because W2.13 made a noise model a capability part
    (``inference.md`` §10a, fold-in 7): a jax problem carrying
    ``ampere.core.IndependentNoise`` declares two backends and is refused at
    composition. Pass this one.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    #: **True since slice 2** (W2.5). The flag means one thing on this
    #: backend: ``jax.vmap`` over the realised density
    #: (:meth:`~ampere.backends.jax.problem.LoweredProblem.log_prob_unconstrained_batched`)
    #: evaluates a stack of parameter vectors in one call, and it is measured
    #: rather than asserted -- ``tests/backends/test_jax.py`` compares a vmapped
    #: density against the same density in a loop. It is true here because every
    #: operation in this class is whole-array ``jax.numpy``: nothing branches on
    #: a value, nothing indexes by one, so vmap maps it as it maps any pure
    #: function. ``QuasisepGP`` is the one part of this backend that still says
    #: False, and says why.
    BATCHABLE: ClassVar[bool] = True
    #: Where this noise model declares itself to compute. **Per instance since
    #: slice 3** (W2.5): ``device=`` shadows the class default so that a
    #: composition mixing devices is refused at composition time. A noise model
    #: owns no arrays of its own -- every number it reports comes from the
    #: data container, the kernel and the solver -- so the keyword sets the
    #: capability flag and performs no ``device_put``; the pieces that do own
    #: arrays are the ones that move. Never auto-detected
    #: (``architecture.md`` §5); see :mod:`ampere.backends.jax._device`.
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND

    def __init__(self, *, scale: Any = None, jitter: Any = None, device: Any = DEVICE) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(scale=scale, jitter=jitter)
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))


class GaussianProcessNoise(_CoreGaussianProcessNoise):
    """The misspecification GP, declared as this backend's.

    The declaration is the core's — a kernel and a solve strategy — and all
    the arithmetic belongs to those two, so there is nothing to reimplement
    here. What this class adds is the flags, and one default that matters:
    *solver* falls back to **this backend's** :class:`~ampere.backends.jax.DenseGP`
    rather than ``ampere.core``'s, so the obvious two-argument call cannot
    quietly put a scipy Cholesky in the middle of a jax problem. Passing the
    core solver explicitly is still refused, by
    :func:`~ampere.core.declared_capabilities`, as a backend disagreement.

    Parameters
    ----------
    kernel
        The covariance kernel; its hyperparameters become this noise model's.
        Use one of this backend's (:class:`~ampere.backends.jax.Matern32`,
        :class:`~ampere.backends.jax.SquaredExponential`) so the covariance is
        built in jax and the hyperparameters are trainable.
    solver
        GP solve strategy. Defaults to this backend's ``DenseGP()``.
    scale, jitter
        As :class:`~ampere.backends.jax.IndependentNoise`, and applied to the
        **diagonal** term before the kernel is added:
        ``sigma_eff² = (scale · sigma_data)² + jitter²``. Added at W3.1 slice 2
        for parity with the torch class, which has taken them since W2.4 — the
        declaration was always the core's and the native path already
        transcribes the quadrature in :meth:`_sigma`, so what was missing was
        only the constructor keyword that registers the parameters. A ``jitter``
        is also what lets a GP-marginal dataset with no observed uncertainties
        compose at all (:meth:`_check_gp_uncertainty`).
    device
        Platform name (``"cpu"``, the default) or an explicit ``jax.Device``.
        Never auto-detected; it sets the ``DEVICE`` capability flag and nothing
        else here — the kernel and the solver own the arrays that move.

    Examples
    --------
    >>> import scipy.stats as st
    >>> from ampere.backends.jax import Matern32, configure_x64
    >>> configure_x64()
    >>> noise = GaussianProcessNoise(Matern32(0.3, 1.0), jitter=st.halfnorm(0.0, 0.1))
    >>> noise.parameters.free_names
    ('jitter',)
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    #: **True since slice 2** (W2.5). The flag means one thing on this
    #: backend: ``jax.vmap`` over the realised density
    #: (:meth:`~ampere.backends.jax.problem.LoweredProblem.log_prob_unconstrained_batched`)
    #: evaluates a stack of parameter vectors in one call, and it is measured
    #: rather than asserted -- ``tests/backends/test_jax.py`` compares a vmapped
    #: density against the same density in a loop. It is true here because every
    #: operation in this class is whole-array ``jax.numpy``: nothing branches on
    #: a value, nothing indexes by one, so vmap maps it as it maps any pure
    #: function. ``QuasisepGP`` is the one part of this backend that still says
    #: False, and says why.
    BATCHABLE: ClassVar[bool] = True
    #: Where this noise model declares itself to compute. **Per instance since
    #: slice 3** (W2.5): ``device=`` shadows the class default so that a
    #: composition mixing devices is refused at composition time. A noise model
    #: owns no arrays of its own -- every number it reports comes from the
    #: data container, the kernel and the solver -- so the keyword sets the
    #: capability flag and performs no ``device_put``; the pieces that do own
    #: arrays are the ones that move. Never auto-detected
    #: (``architecture.md`` §5); see :mod:`ampere.backends.jax._device`.
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND

    def __init__(
        self,
        kernel: Kernel,
        solver: GPSolver | None = None,
        *,
        scale: Any = None,
        jitter: Any = None,
        device: Any = DEVICE,
    ) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(
            kernel, DenseGP() if solver is None else solver, scale=scale, jitter=jitter
        )
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))


# ---------------------------------------------------------------------------
# W8.16 -- a covariance given rather than fitted
# ---------------------------------------------------------------------------


class FixedCovarianceSolver(_CoreFixedCovarianceSolver):
    """The core solver's constants, scored in jax.

    Everything that needs a factorisation happened in numpy when the solver was
    built, because none of it depends on a parameter; what is left is a matrix
    product per block, and beside uncertainties a quadrature (**W8.28**),
    traceable and differentiable in the residual.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    BATCHABLE: ClassVar[bool] = True
    BACKEND: ClassVar[str] = BACKEND

    def log_marginal_likelihood_jax(
        self,
        kernel: Kernel,
        coordinates: Any,
        residual: jax.Array,
        variance: Any,
        values: Mapping[str, Any],
    ) -> jax.Array:
        """The same density as a traceable jax scalar.

        *variance* is the one the solver was built for: the diagonal of a
        :class:`FixedCovarianceNoise` is the container's own and has no
        parameters, so the lowering passes nothing else.
        """
        del kernel, coordinates, variance, values
        total = jnp.zeros((), dtype=jnp.float64)
        for term in self.terms:
            size = term.index.size
            block = residual[term.index]
            if term.rule is not None:
                z = jnp.asarray(term.whitener) @ block
                total = total + term.log_normaliser
                total = total + _mixture.diagonal_log_density(
                    term.rule, jnp.asarray(term.eigenvalues), z
                )
                continue
            quadratic = jnp.sum((jnp.asarray(term.whitener) @ block) ** 2)
            if term.degrees is None:
                columns = 1 if block.ndim == 1 else block.shape[1]
                total = total + columns * term.log_normaliser - 0.5 * quadratic
            else:
                total = (
                    total
                    + term.log_normaliser
                    - 0.5 * (term.degrees + size) * jnp.log1p(quadratic / term.degrees)
                )
        return total

    def latent_transform_jax(
        self,
        kernel: Kernel,
        coordinates: Any,
        whitened: jax.Array,
        values: Mapping[str, Any],
        *,
        jitter: float = 1e-10,
    ) -> jax.Array:
        """A Gaussian draw of the matrix's error. A Student-t draws on the numpy path."""
        del kernel, coordinates, values, jitter
        return jnp.concatenate(
            [jnp.asarray(factor) @ whitened[index] for index, _, factor in self._blocks]
        )


class FixedCovarianceNoise(_CoreFixedCovarianceNoise):
    """A given covariance over the observed samples, declared as this backend's (**W8.16**).

    As :class:`ampere.core.FixedCovarianceNoise`, whose declaration, checks and
    factorisations it inherits. Add this backend's :class:`GaussianProcessNoise`
    to it for the sum with a fitted process.

    Parameters
    ----------
    matrix, family, n_realisations, quadrature_tolerance, quadrature_step, order
        As :class:`ampere.core.FixedCovarianceNoise`.
    device
        As :class:`IndependentNoise`.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    BATCHABLE: ClassVar[bool] = True
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND
    SOLVER: ClassVar[type[_CoreFixedCovarianceSolver]] = FixedCovarianceSolver

    def __init__(
        self,
        matrix: Any,
        *,
        family: str = "gaussian",
        n_realisations: int | None = None,
        quadrature_tolerance: float | None = None,
        quadrature_step: float | None = None,
        order: Any = None,
        device: Any = DEVICE,
    ) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(
            matrix,
            family=family,
            n_realisations=n_realisations,
            quadrature_tolerance=quadrature_tolerance,
            quadrature_step=quadrature_step,
            order=order,
        )
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))


# ---------------------------------------------------------------------------
# W5.9 -- joint noise over a tuple of channels
# ---------------------------------------------------------------------------


class JointGaussianProcessNoise(_CoreJointGaussianProcessNoise):
    """The shared-grid intrinsic coregionalisation model, declared as this backend's.

    The declaration is the core's — a kernel, a coupling ``B``, a solve
    strategy and the tuple of datasets the process spans — and all the
    arithmetic belongs to the kernel, the coupling and the solver, so there is
    nothing to reimplement. What this class adds is the flags and one default
    that matters: *solver* falls back to **this backend's**
    :class:`~ampere.backends.jax.DenseGP` rather than ``ampere.core``'s, so the
    obvious call cannot quietly put a scipy Cholesky in the middle of a jax
    problem.

    The ``T`` rotated scalar solves are composed natively by
    :mod:`ampere.backends.jax.problem`, which reads the coupling's
    eigendecomposition through :meth:`~ampere.core.ChannelCoupling.eigen` with
    ``xp=jax.numpy`` — one implementation of each parameterisation, traced
    here rather than transcribed, so ``B``'s parameters get a gradient and NUTS
    can sample the channel coupling alongside the kernel's hyperparameters.

    **W5.24**: channels with unequal per-sample uncertainties take the dense
    route under :class:`~ampere.backends.jax.DenseGP` (one Cholesky of the
    ``TN x TN`` matrix) or the reduced-rank route under
    :class:`~ampere.backends.jax.HilbertSpaceGP` (Woodbury against the
    per-channel diagonal, a ``T*m`` whitened block), both composed natively by
    :mod:`ampere.backends.jax.problem`; equal channels keep the rotated
    path unchanged. The route is the core's rule — see
    :meth:`ampere.core.JointGaussianProcessNoise.route`.

    Parameters
    ----------
    kernel, solver, datasets, coupling, scale, jitter
        As :class:`ampere.core.JointGaussianProcessNoise`. Use this backend's
        kernel and solver so the covariance is built in jax.
    device
        Platform name (``"cpu"``, the default) or an explicit ``jax.Device``.
        Never auto-detected; it sets the ``DEVICE`` capability flag and nothing
        else here — the kernel and the solver own the arrays that move.
    """

    DIFFERENTIABLE: ClassVar[bool] = True
    BATCHABLE: ClassVar[bool] = True
    DEVICE: ClassVar[str] = DEVICE
    BACKEND: ClassVar[str] = BACKEND

    def __init__(
        self,
        kernel: Kernel,
        solver: GPSolver | None = None,
        *,
        datasets: Any,
        coupling: Any,
        scale: Any = None,
        jitter: Any = None,
        device: Any = DEVICE,
    ) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(
            kernel,
            DenseGP() if solver is None else solver,
            datasets=datasets,
            coupling=coupling,
            scale=scale,
            jitter=jitter,
        )
        resolved = resolve_device(device, f"a jax {type(self).__name__}")
        object.__setattr__(self, "_device", resolved)
        object.__setattr__(self, "DEVICE", device_flag(device, resolved))
