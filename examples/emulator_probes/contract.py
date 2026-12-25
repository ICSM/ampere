"""A sketch of the proposed ``EmulatedModel`` surface -- W8.3's probe, not package code.

``docs/design/emulator_memo.md`` proposes a contract from a training set to a
model. This module is that proposal written down just far enough to run it
against the PHOENIX prototype (:mod:`examples.phoenix_star`): W8.4 builds the
package class, and nothing here is imported by the package.

Four pieces, in the order the memo's section 2 introduces them:

* :class:`EmulatorArtefact` -- what training leaves behind, as plain arrays and
  one provenance record: the inputs and the box they were trained on, each
  channel's native grid, the output transform, the basis, the head.
  :meth:`EmulatorArtefact.from_phoenix` reads the committed
  ``phoenix_emulator.npz`` into it, which is half of what "the contract fits
  the prototype" means.
* :class:`EmulatorStage` -- the arithmetic, written once against
  :class:`ampere.core.ArrayOps`: the head's predictive mean of every basis
  weight, optionally displaced by the head's predictive standard deviation
  times a vector of coefficients (the error model the memo calls the shared
  coefficients), then ``mean + weights @ basis``.
* :class:`EmulatedModel` -- the stage as a whole :class:`~ampere.core.Model`:
  one parameter per input, the trained arrays as **buffers** (so they are in
  the model hash), one channel per trained channel on its native grid or, after
  ``compile_for``, on the negotiated one by interpolation, refusing a request
  outside the native range or finer than the declared native resolving power.
* :class:`EmulatedPhoenixStar` -- the stage *inside* a hand-written model, which
  is how the prototype actually uses its emulator: the luminosity, the distance
  and the extinction are analytic and are not emulated.

:func:`train_emulator` is the other end: one or several
:class:`~ampere.results.TrainingSet` objects in, an :class:`EmulatorArtefact`
out, with the training set's spec hash in its provenance.
"""

from __future__ import annotations

import hashlib
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, ClassVar

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import (
    DTYPE,
    ArrayOps,
    ChannelRequirements,
    Model,
    ModelResult,
    NumpyOps,
    Parameter,
    Spectrum,
)
from ampere.core.exceptions import CompositionError
from examples.phoenix_star import train_emulator as trainer
from examples.phoenix_star.emulator import EmulatorArrays, as_parameter, star_log_flux
from examples.phoenix_star.phoenix_star import PhoenixStar

__all__ = [
    "ARRAY_NAMES",
    "ChannelSpec",
    "EmulatedModel",
    "EmulatedPhoenixStar",
    "EmulatorArtefact",
    "EmulatorDomainWarning",
    "EmulatorStage",
    "coefficient_names",
    "head_factors",
    "native_twin",
    "train_emulator",
    "training_arrays",
]

NUMPY_OPS: ArrayOps = NumpyOps()

#: The arrays an artefact holds, in the order they are hashed and registered.
ARRAY_NAMES = ("mean", "basis", "nodes", "centre", "spread", "alpha", "hyper")


class EmulatorDomainWarning(UserWarning):
    """A prior reaches outside the box the emulator was trained on."""


@dataclass(frozen=True)
class ChannelSpec:
    """One emulated channel: its native grid and its slice of the output vector."""

    name: str
    grid: np.ndarray
    segment: slice
    value_unit: Any
    grid_unit: Any = u.um
    axis: str = "spectral_axis"

    @property
    def native_resolving_power(self) -> float:
        """The smallest ``lambda / (2 delta lambda)`` on the native grid (two pixels an element)."""
        step = np.diff(self.grid)
        return float(np.min(0.5 * (self.grid[1:] + self.grid[:-1]) / step) / 2.0)


@dataclass(frozen=True)
class EmulatorArtefact:
    """What training leaves behind: a PCA basis, a GP head, and where they hold.

    ``transform`` names the map applied to the simulator's output before the
    basis was fitted (``"log10"`` here: the stage returns ``log10`` of the
    output). ``hyper`` is ``(K, n_inputs + 2)``: the ARD length scales, the
    amplitude, the jitter relative to the amplitude squared.
    """

    inputs: tuple[str, ...]
    box: np.ndarray
    channels: tuple[ChannelSpec, ...]
    mean: np.ndarray
    basis: np.ndarray
    nodes: np.ndarray
    centre: np.ndarray
    spread: np.ndarray
    alpha: np.ndarray
    hyper: np.ndarray
    transform: str = "log10"
    architecture: Mapping[str, str] = field(
        default_factory=lambda: {"basis": "pca", "head": "gp-se-ard"}
    )
    provenance: Mapping[str, Any] = field(default_factory=dict)

    @property
    def components(self) -> int:
        return int(self.basis.shape[0])

    def arrays(self) -> dict[str, np.ndarray]:
        """The trained arrays by name -- what a model registers as buffers."""
        return {name: np.asarray(getattr(self, name), dtype=DTYPE) for name in ARRAY_NAMES}

    def fingerprint(self) -> str:
        """A sha256 over the trained arrays and the channel grids."""
        digest = hashlib.sha256()
        for name, array in self.arrays().items():
            digest.update(name.encode())
            digest.update(np.ascontiguousarray(array).tobytes())
        for channel in self.channels:
            digest.update(channel.name.encode())
            digest.update(np.ascontiguousarray(channel.grid, dtype=DTYPE).tobytes())
        return digest.hexdigest()

    def channel(self, name: str) -> ChannelSpec:
        for channel in self.channels:
            if channel.name == name:
                return channel
        raise KeyError(f"the emulator has channels {[c.name for c in self.channels]}, not {name!r}")

    @classmethod
    def from_phoenix(cls, data: EmulatorArrays) -> EmulatorArtefact:
        """The committed (or a retrained) ``phoenix_emulator.npz`` as an artefact."""
        n_a = data.segment_a.size
        grid = np.asarray(data.grid_parameters, dtype=float)
        return cls(
            inputs=("teff", "logg", "feh"),
            box=np.stack([grid.min(axis=0), grid.max(axis=0)], axis=1),
            channels=(
                ChannelSpec("sed", np.asarray(data.segment_a), slice(0, n_a), u.AA**-1),
                ChannelSpec(
                    "rvs",
                    np.asarray(data.segment_b),
                    slice(n_a, n_a + data.segment_b.size),
                    u.AA**-1,
                ),
            ),
            mean=data.mean,
            basis=data.basis,
            nodes=data.nodes,
            centre=data.input_centre,
            spread=data.input_spread,
            alpha=data.alpha,
            hyper=data.hyper,
            provenance=dict(data.provenance),
        )


def head_factors(artefact: EmulatorArtefact) -> np.ndarray:
    """``(K, m, m)``: the inverse Cholesky factor of every weight's GP covariance.

    The committed file stores ``alpha = (K + jitter)^-1 y`` only, which is all
    the predictive *mean* needs. The predictive variance needs the factor, and
    it is recomputed here from the stored nodes and hyperparameters -- nothing
    is refitted.
    """
    nodes = np.asarray(artefact.nodes, dtype=float)
    m = nodes.shape[0]
    factors = np.empty((artefact.components, m, m))
    for k, row in enumerate(np.asarray(artefact.hyper, dtype=float)):
        lengths, amplitude, jitter = row[:-2], row[-2], row[-1]
        d = (nodes[:, None, :] - nodes[None, :, :]) / lengths
        cov = amplitude**2 * (np.exp(-0.5 * np.sum(d**2, axis=-1)) + jitter * np.eye(m))
        factors[k] = np.linalg.inv(np.linalg.cholesky(cov))
    return factors


def coefficient_names(components: int) -> tuple[str, ...]:
    """The error coefficients' parameter names, ``e00`` upwards."""
    return tuple(f"e{k:02d}" for k in range(components))


class EmulatorStage:
    """The emulator's arithmetic on one array namespace.

    ``transformed(inputs)`` is the head's predictive mean of every weight,
    pushed through the basis: the transformed output on every channel's native
    grid, concatenated. With ``coefficients`` (one per component) each weight is
    displaced by its predictive standard deviation at these inputs times its
    coefficient, so a ``norm(0, 1)`` prior on the coefficients is the head's
    predictive distribution over the weights.
    """

    def __init__(
        self, artefact: EmulatorArtefact, ops: ArrayOps, *, variance: bool = False
    ) -> None:
        self.artefact = artefact
        self.ops = ops
        raw = artefact.arrays()
        n_inputs = len(artefact.inputs)
        self.arrays = {
            "mean": ops.asarray(raw["mean"]),
            "basis": ops.asarray(raw["basis"]),
            "nodes": ops.asarray(raw["nodes"]),
            "centre": ops.asarray(raw["centre"]),
            "spread": ops.asarray(raw["spread"]),
            "alpha_t": ops.asarray(raw["alpha"].T),
            "lengths": ops.asarray(raw["hyper"][:, :n_inputs]),
            "amplitude": ops.asarray(raw["hyper"][:, n_inputs]),
            "nugget": ops.asarray(raw["hyper"][:, n_inputs + 1]),
        }
        if variance:
            self.arrays["factor"] = ops.asarray(head_factors(artefact))

    def _kernel(self, inputs: Sequence[Any]) -> Any:
        ops, arrays = self.ops, self.arrays
        x = (ops.stack([ops.asarray(v) for v in inputs], axis=0) - arrays["centre"]) / arrays[
            "spread"
        ]
        # (K, m, n_inputs): every component's scaled distance to every node.
        d = (x - arrays["nodes"])[None, :, :] / arrays["lengths"][:, None, :]
        return arrays["amplitude"][:, None] ** 2 * ops.exp(-0.5 * ops.sum(d**2, -1))

    def weights(self, inputs: Sequence[Any]) -> Any:
        """The predictive mean of the ``K`` weights at *inputs*."""
        return self.ops.sum(self._kernel(inputs) * self.arrays["alpha_t"], -1)

    def weight_deviation(self, inputs: Sequence[Any]) -> Any:
        """The predictive standard deviation of the ``K`` weights at *inputs*.

        ``amplitude**2 (1 + jitter) - k (K + jitter)^-1 k``: the variance of a
        weight *as the training set observed it*, nugget included, since a
        true spectrum's projection scatters about the smooth function by it.
        """
        arrays = self.arrays
        k = self._kernel(inputs)
        solved = (arrays["factor"] @ k[:, :, None])[:, :, 0]
        variance = arrays["amplitude"] ** 2 * (1.0 + arrays["nugget"]) - self.ops.sum(solved**2, -1)
        # Positive up to rounding; the even power stands in for an abs.
        return (variance**2) ** 0.25

    def transformed(self, inputs: Sequence[Any], coefficients: Any = None) -> Any:
        """The transformed output on the concatenated native grids."""
        weights = self.weights(inputs)
        if coefficients is not None:
            weights = weights + self.weight_deviation(inputs) * coefficients
        return self.arrays["mean"] + weights @ self.arrays["basis"]


def _interpolation(source: np.ndarray, target: np.ndarray) -> dict[str, np.ndarray]:
    """Gathers and weights for linear interpolation in the logarithm of the coordinate."""
    log_source, log_target = np.log10(source), np.log10(target)
    i0 = np.clip(np.searchsorted(log_source, log_target, side="right") - 1, 0, source.size - 2)
    w1 = (log_target - log_source[i0]) / (log_source[i0 + 1] - log_source[i0])
    return {"i0": i0, "i1": i0 + 1, "w0": 1.0 - w1, "w1": w1}


def _check_domain(name: str, prior: Any, low: float, high: float) -> None:
    support = getattr(prior, "support", None)
    if support is None:
        if isinstance(prior, (int, float)) and not (low <= float(prior) <= high):
            warnings.warn(
                f"emulator input {name!r} is held at {float(prior):g}, outside the trained box "
                f"[{low:g}, {high:g}]: the emulator extrapolates there.",
                EmulatorDomainWarning,
                stacklevel=3,
            )
        return
    lower, upper = (float(v) for v in support())
    slack = 1e-9 * (high - low)
    if lower < low - slack or upper > high + slack:
        warnings.warn(
            f"the prior on emulator input {name!r} spans [{lower:g}, {upper:g}], beyond the "
            f"trained box [{low:g}, {high:g}]: the emulator extrapolates there. Narrow the "
            f"prior or retrain on a wider proposal.",
            EmulatorDomainWarning,
            stacklevel=3,
        )


class EmulatedModel(Model):
    """An :class:`EmulatorArtefact` as a :class:`~ampere.core.Model` -- the sketch.

    Parameters
    ----------
    artefact
        The trained emulator.
    priors
        A prior (or a number, to hold it fixed) per input; an input left out
        takes the uniform prior over the trained box. A prior reaching outside
        the box draws an :class:`EmulatorDomainWarning`.
    error
        ``None`` (the predictive mean alone) or ``"coefficients"``: one
        ``norm(0, 1)`` parameter per basis component, scaled by the head's
        predictive standard deviation.
    """

    OPS: ClassVar[ArrayOps] = NUMPY_OPS

    def __init__(
        self,
        artefact: EmulatorArtefact,
        *,
        priors: Mapping[str, Any] | None = None,
        error: str | None = None,
    ) -> None:
        if error not in (None, "coefficients"):
            raise ValueError(f"error must be None or 'coefficients', not {error!r}")
        self.artefact = artefact
        given = dict(priors or {})
        for (low, high), name in zip(artefact.box, artefact.inputs, strict=True):
            prior = given.pop(name, st.uniform(low, high - low))
            _check_domain(name, prior, float(low), float(high))
            self.register_parameter(as_parameter(name, prior))
        if given:
            raise ValueError(f"the emulator has inputs {artefact.inputs}, not {sorted(given)}")
        self.error_names: tuple[str, ...] = ()
        if error == "coefficients":
            self.error_names = coefficient_names(artefact.components)
            for name in self.error_names:
                self.register_parameter(Parameter(name, st.norm(0.0, 1.0)))
        for name, array in artefact.arrays().items():
            self.register_buffer(f"emulator_{name}", array)
        self.stage = EmulatorStage(artefact, self.OPS, variance=bool(self.error_names))
        self.grids: dict[str, Any] = {}
        self.templates: dict[str, Spectrum] = {}
        self.gathers: dict[str, dict[str, Any] | None] = {}
        for channel in artefact.channels:
            self._adopt(channel, None)

    def _adopt(self, channel: ChannelSpec, grid: np.ndarray | None) -> None:
        target = channel.grid if grid is None else np.asarray(grid, dtype=DTYPE)
        self.grids[channel.name] = self.OPS.asarray(target)
        self.templates[channel.name] = Spectrum(
            target * channel.grid_unit, np.zeros(target.size, dtype=DTYPE), unit=channel.value_unit
        )
        if grid is None:
            self.gathers[channel.name] = None
            return
        plan = _interpolation(channel.grid, target)
        self.gathers[channel.name] = {
            "i0": self.OPS.asindex(plan["i0"]),
            "i1": self.OPS.asindex(plan["i1"]),
            "w0": self.OPS.asarray(plan["w0"]),
            "w1": self.OPS.asarray(plan["w1"]),
        }

    def compile_for(self, requirements: Mapping[str, ChannelRequirements]) -> Model:
        """Adopt each negotiated grid by interpolation, or refuse by name.

        Refused: a grid reaching outside the channel's native range, and a
        requirement asking for a resolving power above the channel's declared
        native one -- the emulator cannot honour it, and
        :meth:`~ampere.core.Model.compile_for`'s rule is that a model engaging
        with a requirement it cannot honour raises.
        """
        for channel in self.artefact.channels:
            asked = requirements.get(channel.name)
            if asked is None or channel.axis not in asked:
                continue
            axis = asked[channel.axis]
            grid = np.asarray(axis.coordinates(), dtype=DTYPE)
            low, high = channel.grid[0], channel.grid[-1]
            if grid.min() < low * (1 - 1e-12) or grid.max() > high * (1 + 1e-12):
                raise CompositionError(
                    f"channel {channel.name!r}: asked for {grid.min():.6g} to {grid.max():.6g}, "
                    f"but the emulator was trained on {low:.6g} to {high:.6g}."
                )
            native = channel.native_resolving_power
            for _, _, _, power in axis.segments():
                if power is not None and power > native:
                    raise CompositionError(
                        f"channel {channel.name!r}: a resolving power of {power:.6g} was asked "
                        f"for, above the emulator's native {native:.6g}; retrain on a finer grid."
                    )
            self._adopt(channel, grid)
        return self

    # -- the native surface (found by hasattr on torch and jax) ------------

    def grid(self, channel: str) -> Any:
        """*channel*'s grid as a backend array."""
        return self.grids[channel]

    def flux(self, channel: str, values: Mapping[str, Any] | None = None) -> Any:
        """*channel*'s output as a backend array."""
        ctx = self.context(values)
        coefficients = None
        if self.error_names:
            coefficients = self.OPS.stack(
                [self.OPS.asarray(ctx[name]) for name in self.error_names], axis=0
            )
        full = self.stage.transformed([ctx[name] for name in self.artefact.inputs], coefficients)
        native = full[self.artefact.channel(channel).segment]
        plan = self.gathers[channel]
        if plan is not None:
            native = plan["w0"] * native[plan["i0"]] + plan["w1"] * native[plan["i1"]]
        return 10.0**native

    def evaluate(self, **values: Any) -> ModelResult:
        emitted = {}
        for channel in self.artefact.channels:
            flux = np.asarray(self.OPS.to_numpy(self.flux(channel.name, values)), dtype=DTYPE)
            emitted[channel.name] = self.templates[channel.name].with_values(flux)
        return ModelResult(emitted)


class EmulatedPhoenixStar(PhoenixStar):
    """:class:`examples.phoenix_star.phoenix_star.PhoenixStar` over the sketched contract.

    The same parameters, buffers, channels, grids and star arithmetic; what
    changes is where the shape comes from (an :class:`EmulatorStage` built from
    an :class:`EmulatorArtefact`, not the example's own ``log_shape``) and that
    the trained arrays are **buffers**, so a retrained file changes the model
    hash. With ``error="coefficients"`` the star gains one ``norm(0, 1)``
    parameter per basis component, shared by both channels by construction;
    ``error="coefficients-scaled"`` adds one more, ``error_scale`` with a
    ``lognorm(0.75)`` prior about one, multiplying every predictive standard
    deviation -- the fitted amplitude for a head whose variance is not trusted.
    """

    def __init__(self, *args: Any, error: str | None = None, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        if error not in (None, "coefficients", "coefficients-scaled"):
            raise ValueError(
                f"error must be None, 'coefficients' or 'coefficients-scaled', not {error!r}"
            )
        self.artefact = EmulatorArtefact.from_phoenix(self.data)
        self.error_names: tuple[str, ...] = ()
        self.error_scaled = error == "coefficients-scaled"
        if error is not None:
            self.error_names = coefficient_names(self.artefact.components)
            for name in self.error_names:
                self.register_parameter(Parameter(name, st.norm(0.0, 1.0)))
        if self.error_scaled:
            self.register_parameter(Parameter("error_scale", st.lognorm(0.75, scale=1.0)))
        for name, array in self.artefact.arrays().items():
            self.register_buffer(f"emulator_{name}", array)
        self.stage = EmulatorStage(self.artefact, self.OPS, variance=bool(self.error_names))

    def _log_flux(self, channel: str, ctx: Mapping[str, Any]) -> Any:
        coefficients = None
        if self.error_names:
            coefficients = self.OPS.stack(
                [self.OPS.asarray(ctx[name]) for name in self.error_names], axis=0
            )
            if self.error_scaled:
                coefficients = coefficients * self.OPS.asarray(ctx["error_scale"])
        shape = self.stage.transformed([ctx["teff"], ctx["logg"], ctx["feh"]], coefficients)
        return star_log_flux(
            self.OPS,
            self.plans[channel],
            self.plan_arrays[channel],
            shape,
            ctx["log_luminosity"],
            ctx["distance"],
            ctx["a_v"],
            ctx["r_v"],
        )

    def evaluate(self, **values: Any) -> ModelResult:
        ctx = self.context(values)
        emitted = {}
        for channel in self.CHANNELS:
            flux = self.OPS.to_numpy(10.0 ** self._log_flux(channel, ctx))
            emitted[channel] = self.templates[channel].with_values(np.asarray(flux, dtype=DTYPE))
        return ModelResult(emitted)


def native_twin(cls: type[Model], backend: str) -> type[Model]:
    """*cls* on *backend*: the same class with another ``OPS`` and the capability flags.

    The pattern of :mod:`examples.phoenix_star.emulator_torch`: nothing is
    re-declared, and the arithmetic is the same function on another namespace.
    """
    if backend == "reference":
        return cls
    if backend == "torch":
        from ampere.backends.torch import BACKEND, DEFAULT_DEVICE, DEFAULT_DTYPE, TorchOps

        ops: ArrayOps = TorchOps(DEFAULT_DTYPE, DEFAULT_DEVICE)
    elif backend == "jax":
        from ampere.backends.jax import BACKEND, JaxOps, configure_x64

        configure_x64()
        ops = JaxOps()
    else:
        raise ValueError(f"unknown backend {backend!r}")
    flags = {
        "OPS": ops,
        "DIFFERENTIABLE": True,
        "BATCHABLE": False,
        "DEVICE": "cpu",
        "BACKEND": BACKEND,
    }
    return type(f"{cls.__name__}{backend.capitalize()}", (cls,), flags)


# -- the other end: a training set in, an artefact out -------------------------


def training_arrays(
    sets: Sequence[Any], *, model: str = "model"
) -> tuple[tuple[str, ...], np.ndarray, dict[str, np.ndarray], dict[str, Any], str]:
    """What a trainer consumes, from one or several read-back training sets.

    Returns ``(inputs, theta (n, n_inputs), values by channel (n, n_pixels),
    one template container per channel, the spec hash)``. Only *model*'s own
    parameters are inputs: a shared bank also carries the instruments' and the
    noise models' parameters in ``theta``, and the emulator of the model takes
    none of them. Failed samples are dropped; a sample with a NaN in a channel
    is dropped too (a mask-aware basis is W8.4's, not this sketch's). Several
    sets must agree on the spec hash and on every channel's grid.
    """
    if not sets:
        raise ValueError("train_emulator needs at least one training set")
    hashes = {ts.spec_hash for ts in sets}
    if len(hashes) != 1:
        raise ValueError(f"the training sets carry different spec hashes: {sorted(hashes)}")
    prefix = f"{model}."
    inputs = tuple(sorted(name[len(prefix) :] for name in sets[0].theta if name.startswith(prefix)))
    channels = tuple(path for path in sets[0].channels if path.startswith(prefix))
    theta_rows: list[list[float]] = []
    values: dict[str, list[np.ndarray]] = {path[len(prefix) :]: [] for path in channels}
    templates: dict[str, Any] = {}
    for ts in sets:
        if tuple(path for path in ts.channels if path.startswith(prefix)) != channels:
            raise ValueError("the training sets do not hold the same channels")
        for index in np.flatnonzero(~ts.failed):
            result = ts.result(int(index))
            row = {name: np.asarray(result[name].values, dtype=float) for name in values}
            if any(not np.all(np.isfinite(v)) for v in row.values()):
                continue
            for name in values:
                container = result[name]
                known = templates.setdefault(name, container)
                if not np.array_equal(known.spectral_axis.values, container.spectral_axis.values):
                    raise ValueError(
                        f"channel {name!r} is on different grids in different sets; "
                        f"interpolate onto one grid before training this architecture."
                    )
                values[name].append(row[name])
            theta_rows.append([float(ts.theta[prefix + name][index]) for name in inputs])
    stacked = {name: np.array(rows) for name, rows in values.items()}
    return inputs, np.array(theta_rows), stacked, templates, hashes.pop()


def train_emulator(
    sets: Sequence[Any],
    *,
    model: str = "model",
    architecture: Mapping[str, str] | None = None,
    targets: tuple[float, float] = (trainer.TARGET_A, trainer.TARGET_B),
) -> EmulatorArtefact:
    """A PCA basis and a GP head from training sets -- the sketch of the package function.

    The fitting is :mod:`examples.phoenix_star.train_emulator`'s own
    (:func:`~examples.phoenix_star.train_emulator.choose_components` and
    :func:`~examples.phoenix_star.train_emulator.fit_gp`), whose GP is written
    for three inputs; a sketch needs no more.
    """
    architecture = dict(architecture or {"basis": "pca", "head": "gp-se-ard"})
    if architecture != {"basis": "pca", "head": "gp-se-ard"}:
        raise ValueError(f"this sketch trains a PCA basis with a GP head, not {architecture}")
    inputs, theta, values, templates, spec_hash = training_arrays(sets, model=model)
    if len(inputs) != 3:
        raise ValueError("the prototype's GP fit is written for three inputs")
    names = tuple(values)
    log_values = np.log10(np.concatenate([values[name] for name in names], axis=1))
    n_first = values[names[0]].shape[1]
    components, mean, basis, weights, pca_errors = trainer.choose_components(
        log_values, n_first, target_a=targets[0], target_b=targets[1]
    )
    centre, spread = theta.mean(axis=0), theta.std(axis=0)
    nodes = (theta - centre) / spread
    hyper, alpha = trainer.fit_all(nodes, weights)
    specs, start = [], 0
    for name in names:
        template = templates[name]
        grid = np.asarray(template.spectral_axis.values, dtype=float)
        specs.append(
            ChannelSpec(
                name,
                grid,
                slice(start, start + grid.size),
                template.unit,
                grid_unit=template.spectral_axis.unit,
            )
        )
        start += grid.size
    return EmulatorArtefact(
        inputs=inputs,
        box=np.stack([theta.min(axis=0), theta.max(axis=0)], axis=1),
        channels=tuple(specs),
        mean=mean,
        basis=basis,
        nodes=nodes,
        centre=centre,
        spread=spread,
        alpha=alpha,
        hyper=hyper,
        architecture=architecture,
        provenance={
            "training_spec_hash": spec_hash,
            "training_model_hashes": sorted(
                {str(ts.attrs.get("ampere_model_hash", "")) for ts in sets}
            ),
            "training_samples": int(theta.shape[0]),
            "training_sets": len(sets),
            "architecture": architecture,
            "components": int(components),
            "pca_reconstruction": pca_errors,
        },
    )
