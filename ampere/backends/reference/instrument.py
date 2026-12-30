"""The standard instrument steps on the numpy path.

``DEVELOPMENT_PLAN.md`` §5's Phase 2 list — "resampling, LSF, synthetic
photometry, calibration factor" — with the shapes ``transformations.md`` §10's
table fixes. ``ampere.core`` deliberately ships no concrete transformation:
core is the vocabulary, and this is the library.

Two rules from the contracts govern everything here.

**Coordinates come from the container, never from arithmetic.**
``transformations.md`` §10 (W1.11 gap I-2): a step reproducing the observed
coordinates takes them *from* the observed container, because
``check_alignment`` compares axes with ``np.array_equal`` and a recomputed grid
differs in its last bits — failing a check whose message is about axes rather
than about arithmetic.

**A step whose buffer is tabulated on particular coordinates publishes
``points=`` and looks them up.** ``spectrum_photometry.md`` Gap 1: once a
second instrument binds the same channel, negotiation's union hands the step a
larger, possibly reordered grid, and reading ``samples.values`` positionally
against a response matrix is then silently wrong. :class:`SyntheticPhotometry`
and :class:`LineIntegration` (W7.9) are this backend's instances of that shape, and
:meth:`~ampere.core.Axis.locate` — landed with this item — is how it stays
correct.
"""

from __future__ import annotations

import itertools
from collections.abc import Sequence
from typing import Any, ClassVar, cast

import astropy.constants as const
import astropy.units as u
import numpy as np

from ampere.core import (
    DTYPE,
    AxisRequirement,
    LineFluxes,
    PhotometricPoints,
    Spectrum,
    Transformation,
    TransformationError,
    propagate_mask,
)

from ._declare import as_parameter

__all__ = [
    "CONTINUA",
    "DETECTORS",
    "WINDOW_UNITS",
    "CalibrationScale",
    "LSFConvolution",
    "LineIntegration",
    "Resample",
    "SyntheticPhotometry",
    "bin_edges",
    "bundled_filter_library",
]

COORDINATE_UNIT = u.micron

#: The two synthetic-photometry conventions, mapped to the power of lambda
#: dividing the weight (ruled by Peter 2026-09-05; see
#: :class:`SyntheticPhotometry`).
#:
#: For an ``f_nu`` container on a wavelength axis, both outputs are normalised
#: weighted means of ``f_nu``, differing only in the weight:
#:
#: ``"photon"`` — a detector that counts *photons* (a CCD, a photodiode; most
#:     optical and near-IR filters). Weight ``R dlambda / lambda``.
#:
#:     pyphot's photon convention is the lambda-weighted mean of ``f_lambda``,
#:     ``<f_lambda> = INT lambda R f_lambda dlambda / INT lambda R dlambda``,
#:     the extra ``lambda`` being the photon energy ``hc/lambda`` divided out.
#:     Converting that to ``f_nu`` at the pivot wavelength, whose definition is
#:     ``lambda_p**2 = INT R lambda dlambda / INT R dlambda / lambda``, collapses
#:     exactly to ``INT R f_nu dlambda/lambda / INT R dlambda/lambda``. So this
#:     form is pyphot-consistent by construction rather than by coincidence.
#:
#: ``"energy"`` — a detector that measures *energy* (a bolometer; AKARI's
#:     far-IR bands, IRAS). Weight ``R dlambda / lambda**2``, which is the plain
#:     ``INT R f_nu dnu / INT R dnu`` written on a wavelength grid, since
#:     ``dnu = c dlambda / lambda**2``.
#:
#: There is deliberately no third option. An earlier draft of this class used a
#: plain ``R dlambda`` weighting, which is neither convention; it was replaced
#: before release rather than kept.
DETECTORS: dict[str, float] = {"photon": 1.0, "energy": 2.0}

#: How far beyond the output range an LSF needs coverage, in kernel sigmas.
#: Truncating a Gaussian at 5 sigma loses about 6e-7 of its mass, which is well
#: below anything a spectral fit can see.
_LSF_PADDING_SIGMAS = 5.0
#: How much finer than the kernel the input grid must be, so the convolution is
#: not itself limited by sampling.
_LSF_OVERSAMPLING = 3.0


def bin_edges(centres: np.ndarray) -> np.ndarray:
    """Bin edges bracketing *centres*: midpoints, with the outer two reflected.

    The usual convention for a spectrum given as sample centres. A single
    sample has no midpoints to work with, so it is given a unit-width bin —
    the width then cancels out of every normalised weight that uses it.
    """
    grid = np.asarray(centres, dtype=DTYPE)
    if grid.size == 1:
        return np.array([grid[0] - 0.5, grid[0] + 0.5], dtype=DTYPE)
    middle = 0.5 * (grid[1:] + grid[:-1])
    first = grid[0] - (middle[0] - grid[0])
    last = grid[-1] + (grid[-1] - middle[-1])
    return np.concatenate([[first], middle, [last]])


class _Step(Transformation):
    """Shared plumbing: read a declared buffer as a plain array.

    Buffers are the declared surface for constant data (``parameters.md`` §10),
    and a buffer's name may not shadow a class attribute — so a step whose
    buffer is called ``target`` cannot also expose a ``target`` property. This
    is the readable spelling of ``self.buffers[name].value`` that the steps use
    instead.
    """

    def _data(self, name: str) -> np.ndarray:
        return np.asarray(self.buffers[name].value, dtype=DTYPE)

    def __getstate__(self) -> dict[str, Any]:
        """Drop planning caches: a round-tripped step replans on first use (**W5.32 (l)**).

        ``_influence_plan`` (:class:`Resample`) and its siblings elsewhere in
        this backend (``_transform_plan``, ``_template_source_unit`` on
        ``interferometry.py``'s own ``_Step``) are pure performance caches --
        rebuilt from the buffers and parameters pickling already carries, at
        the cost of one call, never a correctness difference. Carrying them
        in the pickle only bloats it, and the cache key (grid bytes, expanded
        coverage) is derived data that is cheaper to recompute than to trust
        across a process boundary. Any attribute matching ``_*_plan`` is
        dropped by name pattern rather than an enumerated list, so a future
        cache of the same shape needs no second edit here.
        """
        return {
            key: value
            for key, value in self.__dict__.items()
            if not (key.startswith("_") and key.endswith("_plan"))
        }


class CalibrationScale(_Step):
    """A multiplicative calibration factor: ``flux -> scale * flux``.

    The commonest instrumental nuisance there is — an uncertain absolute
    calibration, or the relative normalisation between two instruments
    observing the same source. Kind-preserving, and it publishes no
    requirements: scaling does not care what grid it is on.

    Parameters
    ----------
    scale
        A prior to fit the factor, or a number to hold it fixed. The natural
        prior is log-normal about 1, since a calibration factor is positive and
        multiplicative.
    label
        Component label for this step's parameters within a chain.
    """

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
    #: The fourth capability flag (W2.12), declared rather than inherited:
    #: this class is part of the reference backend, and every piece of the
    #: backend says so for itself.
    BACKEND: ClassVar[str] = "reference"

    def __init__(self, scale: Any = 1.0, *, label: str | None = None) -> None:
        super().__init__(label=label)
        self.register_parameter(as_parameter("scale", scale))

    def apply(self, samples: Any, values: Any) -> Any:
        factor = float(self.context(values)["scale"])
        # with_values inherits the axes, the unit and the mask, so the
        # calibration costs one multiply and no revalidation.
        return samples.with_values(samples.values * factor)


class Resample(_Step):
    """Resample a spectrum onto a coarser grid, conserving mean flux density.

    Each output sample is the overlap-weighted mean of the input samples whose
    bins intersect its own — the standard binning integral, written as an
    explicit ``(n_out, n_in)`` matrix so that the same weights drive both the
    values and the mask. A mean rather than a sum because the containers carry
    a flux *density* (Jy): summing would make the result depend on the input
    sampling.

    The target grid is given at construction and is expected to be the observed
    container's own coordinates — ``transformations.md`` §10 requires a step
    reproducing observed coordinates to take them from the observed container
    rather than recompute them, so build one of these with
    ``observed.spectral_axis.values``.

    Parameters
    ----------
    target
        The output coordinates, micron. Strictly increasing.
    label
        Component label for this step.
    """

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
    #: The fourth capability flag (W2.12), declared rather than inherited.
    BACKEND: ClassVar[str] = "reference"

    def __init__(self, target: Any, *, label: str | None = None) -> None:
        super().__init__(label=label)
        grid = _to_micron(target)
        if grid.ndim != 1 or grid.size == 0:
            raise TransformationError(
                f"Resample needs a one-dimensional, non-empty target grid, got shape {grid.shape}."
            )
        if grid.size > 1 and not bool(np.all(np.diff(grid) > 0.0)):
            raise TransformationError(
                "Resample's target grid must be strictly increasing; a Spectrum's spectral axis "
                "is strictly increasing, so an unsorted target could not be used to build one."
            )
        self.register_buffer("target", grid, unit=COORDINATE_UNIT)

    def requirements(self) -> tuple[AxisRequirement, ...]:
        """Cover the target range, sampled finer than its finest output bin.

        A density requirement rather than ``points=``: the weights are built
        from whatever grid arrives, so this step has no positional buffer to
        keep aligned and does not need the exact coordinates back.
        """
        grid = self._data("target")
        step = float(np.diff(grid).min()) / 2.0 if grid.size > 1 else None
        return (
            AxisRequirement(
                "spectral_axis",
                unit=COORDINATE_UNIT,
                intervals=(float(grid[0]), float(grid[-1])),
                max_step=step,
            ),
        )

    def influence(self, source: Any) -> np.ndarray:
        """The ``(n_out, n_in)`` weight matrix taking *source* onto the target."""
        incoming = np.asarray(source, dtype=DTYPE)
        source_edges = bin_edges(incoming)
        target_edges = bin_edges(self._data("target"))
        lower = np.maximum(target_edges[:-1, None], source_edges[None, :-1])
        upper = np.minimum(target_edges[1:, None], source_edges[None, 1:])
        overlap = np.clip(upper - lower, 0.0, None)
        total = overlap.sum(axis=1, keepdims=True)
        # A target bin that overlaps nothing (a gap in the input, or a target
        # point outside its range) falls back to the single nearest input
        # sample, so no output row is empty and no output value is silently
        # zero -- which would read as a real flux of zero downstream.
        empty = (total <= 0.0).ravel()
        if bool(np.any(empty)):
            target = self._data("target")
            nearest = np.argmin(np.abs(target[empty, None] - incoming[None, :]), axis=1)
            overlap[np.flatnonzero(empty), nearest] = 1.0
            total = overlap.sum(axis=1, keepdims=True)
        return overlap / total

    def _planned_influence(self, source: Any) -> np.ndarray:
        """:meth:`influence`, planned once per input grid (**W5.17**, issue #12).

        The weight matrix is a pure function of the two grids, and after
        negotiation the input grid is the compiled model's, fixed for a run —
        yet building it is the expensive half of resampling
        (``docs/design/performance_memo.md`` §3.5: 47 % of the step at
        2 000 -> 200 points, 92 % at 20 000 -> 2 000). The key is the exact
        bytes of both grids, as the jax twin's is: a changed grid rebuilds, a
        repeated one does not, and there is no tolerance, so a lookup can never
        return the matrix of a nearby grid. The matrix is the one
        :meth:`influence` returns, so the result is bit-for-bit unchanged.
        :meth:`influence` itself still builds a fresh matrix on every call.
        """
        incoming = np.asarray(source, dtype=DTYPE)
        key = (incoming.shape, incoming.tobytes(), self._data("target").tobytes())
        cached = getattr(self, "_influence_plan", None)
        if cached is not None and cached[0] == key:
            return cached[1]
        weights = self.influence(incoming)
        self._influence_plan = (key, weights)
        return weights

    def apply(self, samples: Any, values: Any) -> Spectrum:
        weights = self._planned_influence(samples.spectral_axis.values)
        return Spectrum(
            self._data("target") * COORDINATE_UNIT,
            weights @ np.asarray(samples.values, dtype=DTYPE),
            unit=samples.unit,
            mask=propagate_mask(samples, weights),
        )


class LSFConvolution(_Step):
    """Convolve with a Gaussian line-spread function.

    Either a constant ``resolving_power`` (``R = lambda / FWHM``, the usual
    description of a grating spectrograph, so the kernel widens with
    wavelength) or a constant ``fwhm`` in micron. Exactly one of the two.

    The kernel is built as an explicit matrix against the input grid rather
    than as an FFT, because the input grid is whatever negotiation produced and
    need not be evenly spaced. ``Axis.regular``/``log_regular`` advertise when
    a faster path would be valid; the reference backend deliberately does not
    take it (``architecture.md`` §2: correctness is its only goal).

    **One number for the whole spectrum.** It is either a constant ``R`` or a
    constant FWHM (so ``R`` proportional to wavelength); an arbitrary
    ``R(lambda)`` cannot be described. JWST MIRI LRS runs from about 40 to about
    160 across its band, so either choice approximates it; a wavelength-dependent
    ``R(lambda)`` is a later extension of this step.

    The width is a **buffer**, not a parameter: an LSF known from the
    instrument's own calibration is constant data. Promoting it to a fitted
    parameter later is a configuration change (``parameters.md`` §10), not a
    rewrite — call ``promote_buffer``.

    Parameters
    ----------
    resolving_power
        ``lambda / FWHM``, dimensionless. Mutually exclusive with *fwhm*.
    fwhm
        Constant full width at half maximum, micron. Mutually exclusive with
        *resolving_power*.
    label
        Component label for this step.
    """

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
    #: The fourth capability flag (W2.12), declared rather than inherited.
    BACKEND: ClassVar[str] = "reference"

    #: FWHM of a Gaussian in units of its standard deviation.
    FWHM_PER_SIGMA: ClassVar[float] = 2.0 * np.sqrt(2.0 * np.log(2.0))

    def __init__(
        self,
        *,
        resolving_power: float | None = None,
        fwhm: float | None = None,
        label: str | None = None,
    ) -> None:
        super().__init__(label=label)
        if (resolving_power is None) == (fwhm is None):
            raise TransformationError(
                "LSFConvolution takes exactly one of resolving_power (constant lambda/FWHM) or "
                "fwhm (constant width in micron); it was given "
                + ("both" if fwhm is not None else "neither")
                + "."
            )
        if resolving_power is not None:
            value = float(resolving_power)
            if not np.isfinite(value) or value <= 0.0:
                raise TransformationError(
                    f"resolving_power must be finite and positive, got {resolving_power!r}."
                )
            self.register_buffer("resolving_power", value)
        else:
            value = float(_to_micron(fwhm))
            if not np.isfinite(value) or value <= 0.0:
                raise TransformationError(f"fwhm must be finite and positive, got {fwhm!r}.")
            self.register_buffer("fwhm", value, unit=COORDINATE_UNIT)
        self._span: tuple[float, float] | None = None
        # The (n, n) operator cache (W4.0 (7)): configuration, not declaration
        # -- it changes nothing this step reports about itself and is safe to
        # pickle unset, so it carries no spec-hash consequence. See influence().
        self._influence_source: Any = None
        self._influence_grid: np.ndarray | None = None
        self._influence_operator: np.ndarray | None = None

    def power(self) -> float | None:
        """``lambda / FWHM``, or ``None`` for a constant-width kernel.

        A method rather than a property because ``resolving_power`` is a
        *buffer* name, and a parameter or buffer may not shadow a class
        attribute (``parameters.md`` §10). The declared surface is
        ``self.buffers``; these are the readable spellings of it.
        """
        if "resolving_power" not in self.buffers:
            return None
        return float(self.buffers["resolving_power"].value)

    def width(self) -> float | None:
        """Constant FWHM in micron, or ``None`` for a constant-R kernel."""
        if "fwhm" not in self.buffers:
            return None
        return float(self.buffers["fwhm"].value)

    def _fixed_width(self) -> float:
        """:meth:`width` where :meth:`power` is ``None``: exactly one of the two is declared."""
        return float(cast("float", self.width()))

    def sigma(self, wavelength: Any) -> np.ndarray:
        """Kernel standard deviation, micron, at each of *wavelength*."""
        grid = np.asarray(wavelength, dtype=DTYPE)
        power = self.power()
        width = grid / power if power is not None else np.full(grid.shape, self._fixed_width())
        return width / self.FWHM_PER_SIGMA

    def configure_from(self, downstream: Sequence[Transformation]) -> None:
        """Learn the output range from the steps after this one.

        A convolution needs its input to extend *beyond* the range anyone
        actually wants, by several kernel widths, or the outermost output
        samples are convolved against an edge instead of against data. But an
        LSF has no idea what that range is: it is set by the resampler or the
        photometry step downstream.

        This is what ``configure_from`` is for (``transformations.md`` §5, gap
        I-3's mechanism): ``Instrument.__init__`` calls it once with this
        step's successors, before the hot loop, and the padded requirement is
        published from what they ask for. Nothing is inferred backwards through
        the chain — the successors' own published requirements are read, and if
        none of them constrains the spectral axis this step stays silent.
        """
        low: float | None = None
        high: float | None = None
        for step in downstream:
            for requirement in step.requirements():
                if requirement.axis != "spectral_axis":
                    continue
                if not requirement.intervals and requirement.points is None:
                    continue
                coordinates = np.asarray(
                    requirement.convert_to(COORDINATE_UNIT).coordinates().to_value(COORDINATE_UNIT),
                    dtype=DTYPE,
                )
                if coordinates.size == 0:
                    continue
                low = coordinates.min() if low is None else min(low, float(coordinates.min()))
                high = coordinates.max() if high is None else max(high, float(coordinates.max()))
        self._span = None if low is None or high is None else (float(low), float(high))

    def requirements(self) -> tuple[AxisRequirement, ...]:
        """Cover the downstream range padded by several kernel widths, sampled finely.

        Empty until :meth:`configure_from` has found a downstream range — a
        bare LSF on its own genuinely does not know what to ask for, and
        publishing a guess would over-constrain negotiation.
        """
        if self._span is None:
            return ()
        low, high = self._span
        pad_low = _LSF_PADDING_SIGMAS * float(self.sigma(np.array([low]))[0])
        pad_high = _LSF_PADDING_SIGMAS * float(self.sigma(np.array([high]))[0])
        power = self.power()
        if power is not None:
            return (
                AxisRequirement(
                    "spectral_axis",
                    unit=COORDINATE_UNIT,
                    intervals=(max(low - pad_low, 0.0), high + pad_high),
                    min_resolving_power=_LSF_OVERSAMPLING * power * self.FWHM_PER_SIGMA,
                ),
            )
        return (
            AxisRequirement(
                "spectral_axis",
                unit=COORDINATE_UNIT,
                intervals=(max(low - pad_low, 0.0), high + pad_high),
                max_step=self._fixed_width() / _LSF_OVERSAMPLING,
            ),
        )

    def influence(self, source: Any) -> np.ndarray:
        """The normalised ``(n, n)`` convolution matrix on the grid *source*, cached.

        Built once per grid and reused (W4.0 (7); ``phase4_placement_memo.md``
        §7.1 measured 2.2 s per evaluation rebuilding it on a 5,647-point
        union grid). A compiled model's template grid is the *same array
        object* every draw — ``transformations.md`` §14's compile-once
        contract refills only the values, never the axis — so identity
        against *source* is the fast path the hot loop actually takes, and
        it is checked first. ``np.array_equal`` against the converted grid is
        the fallback, for a grid that is numerically the same but arrives as
        a different object (an uncompiled evaluation, or a caller of
        :meth:`influence` directly); it is what stops a genuinely different
        grid from ever being scored against a stale operator.

        The cache is **configuration, not declaration**: unset, it changes
        nothing this step reports about itself, so a fresh or unpickled
        instance simply rebuilds on first use.
        """
        if self._influence_operator is not None and source is self._influence_source:
            return self._influence_operator
        grid = np.asarray(source, dtype=DTYPE)
        if self._influence_operator is not None and np.array_equal(
            grid, cast("np.ndarray", self._influence_grid)
        ):
            self._influence_source = source  # next call on *this* object is now the fast path
            return self._influence_operator
        sigma = self.sigma(grid)
        separation = grid[:, None] - grid[None, :]
        kernel = np.exp(-0.5 * (separation / sigma[:, None]) ** 2)
        # Integrate against the input's own bin widths, so an unevenly sampled
        # grid does not weight its dense regions more heavily.
        widths = np.diff(bin_edges(grid))
        weighted = kernel * widths[None, :]
        total = weighted.sum(axis=1, keepdims=True)
        operator = weighted / total
        self._influence_source = source
        self._influence_grid = grid
        self._influence_operator = operator
        return operator

    def apply(self, samples: Any, values: Any) -> Spectrum:
        weights = self.influence(samples.spectral_axis.values)
        return samples.with_values(
            weights @ np.asarray(samples.values, dtype=DTYPE),
            mask=propagate_mask(samples, weights),
        )


class SyntheticPhotometry(_Step):
    """Integrate a spectrum through filter response curves.

    ``Spectrum -> PhotometricPoints``: the kind-changing step. Each output is a
    normalised response-weighted mean of the spectrum over one filter's
    support.

    Which mean depends on **what the detector counts**, and the two answers are
    different numbers, not different spellings — see :data:`DETECTORS` and the
    ``detector`` argument. There is no default: ruled by Peter 2026-09-05, a
    silently chosen convention is exactly the failure this argument exists to
    prevent, and the reference backend is the conformance oracle, so whatever
    it computes is what torch and jax must reproduce.

    The response curves are **buffers** tabulated on a particular wavelength
    grid, so this class is ``spectrum_photometry.md`` Gap 1's shape exactly: it
    publishes ``points=`` naming that tabulation, and reads the compiled
    container through :meth:`~ampere.core.Axis.locate` rather than
    positionally. Without that, binding a second instrument to the same channel
    silently changes which flux each response column multiplies.

    Build one from a :class:`~ampere.photometry.FilterLibrary` with
    :meth:`from_library`, which resolves filters by name and reads each one's
    convention from the library; the constructor takes plain arrays, so a
    response measured in the lab needs no filter library at all.

    Parameters
    ----------
    filters
        Filter names, one per output point. Must be unique.
    wavelength
        The tabulation grid the responses are given on, micron.
    response
        ``(n_filters, n_wavelength)`` transmission. Need not be normalised.
    detector
        **Required.** ``"photon"`` or ``"energy"``, applied to every filter; or
        one such string per filter, since a real filter set mixes types (2MASS
        counts photons, AKARI and IRAS measure energy).
    pivots
        Pivot wavelengths, micron, one per filter. When omitted, computed from
        the responses with each filter's own ``detector`` convention
        (:func:`~ampere.photometry.pivot_wavelength`). They label the points
        and enter no flux.
    label
        Component label for this step.
    """

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
    PRODUCES: ClassVar[type] = PhotometricPoints
    #: The fourth capability flag (W2.12), declared rather than inherited.
    BACKEND: ClassVar[str] = "reference"

    def __init__(
        self,
        filters: Sequence[str],
        wavelength: Any,
        response: Any,
        *,
        detector: str | Sequence[str],
        pivots: Any = None,
        label: str | None = None,
    ) -> None:
        super().__init__(label=label)
        names = tuple(str(name) for name in filters)
        if len(set(names)) != len(names):
            raise TransformationError(
                f"SyntheticPhotometry was given repeated filter names {sorted(names)}; a filter "
                f"name is the identity of a photometric point, so they must be unique."
            )
        kinds = _detector_kinds(detector, names)
        grid = _to_micron(wavelength)
        curves = np.asarray(response, dtype=DTYPE)
        if curves.ndim != 2 or curves.shape != (len(names), grid.size):
            raise TransformationError(
                f"SyntheticPhotometry needs a ({len(names)}, {grid.size}) response array for "
                f"{len(names)} filter(s) on a {grid.size}-point grid, got shape {curves.shape}."
            )
        if not bool(np.all(np.isfinite(curves))) or bool(np.any(curves < 0.0)):
            raise TransformationError(
                "SyntheticPhotometry's response curves must be finite and non-negative."
            )
        if not bool(np.all(grid > 0.0)):
            raise TransformationError(
                "SyntheticPhotometry needs strictly positive wavelengths: both detector "
                "conventions divide by the wavelength."
            )
        widths = np.diff(bin_edges(grid))
        # The whole of the convention, in one exponent: 1 for a photon
        # counter's R dlambda / lambda, 2 for an energy detector's
        # R dlambda / lambda**2. See DETECTORS for the derivation.
        exponent = np.array([DETECTORS[kind] for kind in kinds], dtype=DTYPE)
        raw = curves * widths[None, :] / grid[None, :] ** exponent[:, None]
        norms = raw.sum(axis=1)
        if not bool(np.all(norms > 0.0)):
            empty = [names[i] for i in np.flatnonzero(norms <= 0.0)]
            raise TransformationError(
                f"filter(s) {empty} have a response that integrates to zero over the grid they "
                f"were tabulated on, so no flux could ever be measured through them."
            )
        self._names = names
        self._detectors = kinds
        self.register_buffer("wavelength", grid, unit=COORDINATE_UNIT)
        self.register_buffer("response", curves)
        # The weights are registered as constant data in their own right, not
        # merely derived: two steps with identical responses and *different*
        # conventions compute different numbers, and `response` alone would
        # make them indistinguishable to provenance (results.md §13.13).
        self.register_buffer("weights", raw / norms[:, None])
        self.register_buffer(
            "pivot",
            _to_micron(pivots) if pivots is not None else _pivots(grid, curves, kinds),
            unit=COORDINATE_UNIT,
        )

    def describe(self) -> dict[str, list[str]]:
        """The detector convention per filter — configuration, not data.

        ``results.md`` §13.13's hook, for exactly the case it was landed for: a
        plain Python attribute that changes what this step computes and is
        neither a parameter nor an array. The ``weights`` buffer already makes
        the choice visible to a hash; this makes it *legible* in provenance.
        """
        return {"detector": list(self._detectors)}

    @property
    def detectors(self) -> tuple[str, ...]:
        """The detector convention used for each filter, in output order."""
        return self._detectors

    @property
    def filters(self) -> tuple[str, ...]:
        """The filter names, in output order."""
        return self._names

    def tabulation(self) -> np.ndarray:
        """The grid the responses are tabulated on, micron.

        A method rather than a property: ``wavelength`` is a *buffer* name, and
        a buffer may not shadow a class attribute (``parameters.md`` §10).
        """
        return self._data("wavelength")

    def pivots(self) -> np.ndarray:
        """Pivot wavelengths, micron — the output container's coordinates."""
        return self._data("pivot")

    def requirements(self) -> tuple[AxisRequirement, ...]:
        """``points=`` at the exact tabulation the response buffer was built on.

        A density requirement would only guarantee *coverage*, and the union is
        free to satisfy that with any grid dense enough — which need not have
        this buffer's length or spacing (``spectrum_photometry.md`` §3).
        """
        return (
            AxisRequirement(
                "spectral_axis",
                unit=COORDINATE_UNIT,
                points=self.tabulation(),
            ),
        )

    def influence(self, axis: Any) -> np.ndarray:
        """The ``(n_filters, n_samples)`` matrix against the whole of *axis*.

        *axis* is an :class:`~ampere.core.Axis`, not a bare array, because the
        lookup is its job: the columns are placed at the indices ``locate``
        reports, and every other column is zero. That makes the same matrix
        correct for the values and for the mask, however much larger than this
        step's own tabulation the negotiated grid turned out to be.
        """
        index = axis.locate(self.tabulation())
        full = np.zeros((len(self._names), int(axis.size)), dtype=DTYPE)
        full[:, index] = self._data("weights")
        return full

    def apply(self, samples: Any, values: Any) -> PhotometricPoints:
        weights = self.influence(samples.spectral_axis)
        return PhotometricPoints(
            self._names,
            self.pivots() * COORDINATE_UNIT,
            weights @ np.asarray(samples.values, dtype=DTYPE),
            unit=samples.unit,
            mask=propagate_mask(samples, weights),
        )

    @classmethod
    def from_library(
        cls,
        filters: Sequence[str],
        wavelength: Any,
        *,
        detector: str | Sequence[str] | None = None,
        library: Any = None,
        label: str | None = None,
    ) -> SyntheticPhotometry:
        """Build a step from a filter library, interpolated onto *wavelength*.

        The names resolve in one :class:`~ampere.photometry.FilterLibrary`,
        whatever each filter's source: a curve fetched from the SVO by its
        identifier (``"2MASS/2MASS.J"``), one of your own, a band defined by its
        edges (``"ALMA/ALMA.B6"``), or a pyphot library's.

        Unlike the constructor, ``detector`` is optional here: a library
        filter records its own convention, and real sets genuinely mix them.
        Leave it out to use the library's answer per filter. A filter that
        declares none is refused rather than guessed at.

        Parameters
        ----------
        filters
            Names as the library knows them.
        wavelength
            The grid to tabulate the responses on, micron. This becomes the
            step's ``points=`` requirement, so choose it to resolve the
            narrowest filter in the set.
        detector
            Override the library's own detector types — one string for all
            filters, or one per filter. Takes precedence when given.
        library
            A :class:`~ampere.photometry.FilterLibrary`; the path of one saved
            with :meth:`~ampere.photometry.FilterLibrary.save` or of a pyphot
            HDF5 library; or an open pyphot library. By default a fresh
            ``FilterLibrary``, which fetches SVO identifiers through its
            cache; a name in the older style (``"2MASS_J"``) then falls back
            to the ``ampere_allfilters.hd5`` bundled with ampere, with a
            warning, because that file leaves the package at 1.0.0 or its
            first release candidate.
        label
            Component label for this step.

        Raises
        ------
        ampere.photometry.UnknownFilterError
            For a name nothing resolves, listing its near matches.
        """
        # Imported here: the front door imports this module.
        from ampere.photometry.library import resolve_filters

        grid = _to_micron(wavelength)
        names = list(filters)
        curves = resolve_filters(names, library)
        if detector is None:
            detector = [
                _library_detector(name, curve) for name, curve in zip(names, curves, strict=True)
            ]
        response = np.vstack([curve.response(grid) for curve in curves])
        return cls(names, grid, response, detector=detector, label=label)


#: The window units :class:`LineIntegration` accepts, mapped to astropy units:
#: a velocity half-width (the spectroscopist's unit, and the default) or a
#: wavelength one.
WINDOW_UNITS: dict[str, u.UnitBase] = {"km/s": u.km / u.s, "um": u.micron}

#: The two continuum declarations :class:`LineIntegration` accepts. ``"none"``
#: integrates the model as it is; ``"linear"`` subtracts, per draw, the straight
#: line through the model's own values at the window's two edges.
CONTINUA: tuple[str, ...] = ("none", "linear")

#: The unit a :class:`LineIntegration` integrates *from* (a flux density per unit
#: frequency) and the unit it integrates *to* (an energy flux).
LINE_INPUT_UNIT = u.Jy
LINE_FLUX_UNIT = u.W / u.m**2

_C = const.c  # pyrefly: ignore[missing-attribute] -- astropy.constants is filled at import

#: ``c`` in micron per second, times the jansky in W m⁻² Hz⁻¹: the factor that
#: turns a Jy sample times a micron quadrature weight divided by a squared micron
#: wavelength into W m⁻² (``dnu = c dlambda / lambda**2``).
_JY_HZ_PER_MICRON = float((1.0 * u.Jy * _C / u.micron).to_value(LINE_FLUX_UNIT))


class LineIntegration(_Step):
    """Integrate a spectrum over one window per emission line (*W7.9*).

    ``Spectrum -> LineFluxes``: the kind-changing step a table of integrated
    line fluxes is compared through. Each output is

    .. math::

        F_k = \\int_{\\mathrm{window}_k} \\left(F_\\nu - C_\\nu\\right)\\,d\\nu
        \\quad [\\mathrm{W\\,m^{-2}}],

    the model's flux density in **Jy**, on a **micron** grid, integrated over
    frequency across the window around transition *k*'s rest wavelength, with
    ``dnu = c dlambda / lambda**2``. ``∫F_λ dλ`` is the same number and is not
    offered twice. :math:`C_\\nu` is the declared continuum:

    ``continuum="none"``
        Zero — the integral of the model as it is. Right when the model emits
        the lines alone (a line ladder on no continuum), or when the
        continuum is part of what the measurement is meant to include.
    ``continuum="linear"``
        The straight line (in wavelength) through the model's own values at
        the window's two edges, subtracted **per draw**. A line table is
        continuum-subtracted by the observer, so a model that carries a
        continuum must be continuum-subtracted the same way before the two
        are compared.

    Both are linear in the model's samples, so the **whole step is one fixed
    ``(n_lines, n_samples)`` influence matrix**, built once at construction:
    ``SyntheticPhotometry``'s shape exactly. Each window is tabulated on
    ``samples_per_window`` evenly spaced wavelengths from edge to edge, the
    union of those grids is published as ``points=`` (the ``wavelength``
    buffer, read with :meth:`tabulation`), and the columns are placed on the
    negotiated axis through :meth:`~ampere.core.Axis.locate`
    (``spectrum_photometry.md`` Gap 1), never positionally. The quadrature is
    the trapezoid rule on each window's own grid — :func:`bin_edges`' midpoint
    bins clipped at the window's edges, so no window borrows a sample's bin
    from the gap beside it — with an error of order ``(h/λ)²`` for a spacing
    ``h``. Overlapping windows are refused by name: a sample inside two
    windows would have two owners.

    The supported route is :meth:`from_observed`, which takes the transitions
    and their rest wavelengths from the observed container (gap I-2).

    Parameters
    ----------
    transitions
        Transition labels, one per output line. Must be unique.
    rest_wavelength
        The transitions' rest wavelengths: micron, or a Quantity in any
        spectral unit.
    window
        The window's **half**-width in ``window_unit``: one number for every
        line, or one per line. A Quantity is converted to ``window_unit``.
    window_unit
        ``"km/s"`` (the default; the half-width is ``rest * v / c``) or
        ``"um"``.
    continuum
        ``"none"`` (the default) or ``"linear"``; see above.
    samples_per_window
        Tabulation points per window, edges included. At least 3.
    label
        Component label for this step.
    """

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)
    PRODUCES: ClassVar[type] = LineFluxes
    BACKEND: ClassVar[str] = "reference"

    def __init__(
        self,
        transitions: Sequence[str],
        rest_wavelength: Any,
        *,
        window: Any,
        window_unit: str = "km/s",
        continuum: str = "none",
        samples_per_window: int = 64,
        label: str | None = None,
    ) -> None:
        super().__init__(label=label)
        names = tuple(str(name) for name in transitions)
        if len(set(names)) != len(names):
            raise TransformationError(
                f"LineIntegration was given repeated transition labels {sorted(names)}; a "
                f"transition label is the identity of a line flux, so they must be unique."
            )
        rest = np.atleast_1d(_to_micron_spectral(rest_wavelength))
        if rest.ndim != 1 or rest.size != len(names):
            raise TransformationError(
                f"LineIntegration needs one rest wavelength per transition: {len(names)} "
                f"label(s) and {rest.size} wavelength(s)."
            )
        if not bool(np.all(np.isfinite(rest))) or not bool(np.all(rest > 0.0)):
            raise TransformationError(
                "LineIntegration needs finite, strictly positive rest wavelengths."
            )
        if window_unit not in WINDOW_UNITS:
            raise TransformationError(
                f"LineIntegration's window_unit must be one of {sorted(WINDOW_UNITS)}, got "
                f"{window_unit!r}."
            )
        if continuum not in CONTINUA:
            raise TransformationError(
                f"LineIntegration's continuum must be one of {list(CONTINUA)}, got "
                f"{continuum!r}: 'none' integrates the model as it is, 'linear' subtracts the "
                f"straight line through its values at each window's edges."
            )
        if int(samples_per_window) != samples_per_window or samples_per_window < 3:
            raise TransformationError(
                f"LineIntegration needs at least 3 samples per window (two edges and an "
                f"interior point), got {samples_per_window!r}."
            )
        windows = _window_half_widths(window, window_unit, len(names))
        if window_unit == "km/s":
            half = rest * windows / float(_C.to_value(u.km / u.s))
        else:
            half = windows.copy()
        if not bool(np.all(half < rest)):
            raise TransformationError(
                "LineIntegration's windows must not reach zero wavelength: a half-width is "
                "larger than its rest wavelength."
            )
        lower, upper = rest - half, rest + half
        order = np.argsort(rest, kind="stable")
        for left, right in itertools.pairwise(order):
            if lower[right] <= upper[left]:
                raise TransformationError(
                    f"the windows of {names[left]!r} ({lower[left]:.6g} to {upper[left]:.6g} um) "
                    f"and {names[right]!r} ({lower[right]:.6g} to {upper[right]:.6g} um) overlap: "
                    f"a sample inside both would have two owners. Narrow the windows, or "
                    f"measure the blend as one line."
                )
        count = int(samples_per_window)
        # Tabulated in rest-wavelength order, so the union is strictly
        # increasing; each line's columns are a contiguous block of it.
        grids = [np.linspace(lower[k], upper[k], count, dtype=DTYPE) for k in order]
        tabulation = np.concatenate(grids)
        weights = np.zeros((len(names), tabulation.size), dtype=DTYPE)
        for block, line in enumerate(order):
            grid = grids[block]
            # The trapezoid rule as bin_edges' midpoint bins clipped at the
            # window's own edges, then dnu = c dlambda / lambda**2 and Jy -> W m^-2.
            edges = np.clip(bin_edges(grid), lower[line], upper[line])
            row = np.diff(edges) * _JY_HZ_PER_MICRON / grid**2
            if continuum == "linear":
                # The continuum C(lambda_j) = F_lo (1 - t_j) + F_hi t_j is linear
                # in the two edge samples, so subtracting its integral moves
                # weight onto the first and last columns of this block.
                t = (grid - lower[line]) / (upper[line] - lower[line])
                left_share = float(np.sum(row * (1.0 - t)))
                right_share = float(np.sum(row * t))
                row = row.copy()
                row[0] -= left_share
                row[-1] -= right_share
            weights[line, block * count : (block + 1) * count] = row
        self._names = names
        self._window_unit = window_unit
        self._continuum = continuum
        self._windows = windows
        self._samples_per_window = count
        self.register_buffer("wavelength", tabulation, unit=COORDINATE_UNIT)
        self.register_buffer("weights", weights)
        self.register_buffer("rest_wavelength", rest, unit=COORDINATE_UNIT)

    @classmethod
    def from_observed(
        cls,
        container: LineFluxes,
        *,
        window: Any = None,
        window_unit: str = "km/s",
        continuum: str = "none",
        samples_per_window: int = 64,
        label: str | None = None,
    ) -> LineIntegration:
        """The step for *container*'s lines: **the supported route** (gap I-2).

        The transitions and their rest wavelengths are taken from the observed
        container itself, never retyped, so the step's labels are exactly the
        ones alignment will key on. The windows come from *window*, or — when
        it is omitted — from the container's own ``extra_coords["window"]``
        (per-line half-widths in ``window_unit``), the column a line table
        that records its integration windows naturally has.
        """
        if not isinstance(container, LineFluxes):
            raise TransformationError(
                f"LineIntegration.from_observed reads the transitions from a LineFluxes "
                f"container, got {type(container).__name__}."
            )
        if window is None:
            if "window" not in container.extra_coords:
                raise TransformationError(
                    "LineIntegration.from_observed needs the window half-widths: pass "
                    "window= (one number, or one per line, in window_unit), or carry them "
                    "in the observed container's extra_coords['window']."
                )
            window = np.asarray(container.extra_coords["window"], dtype=DTYPE)
        return cls(
            [str(name) for name in container.transitions],
            container.rest_wavelength.quantity(),
            window=window,
            window_unit=window_unit,
            continuum=continuum,
            samples_per_window=samples_per_window,
            label=label,
        )

    def describe(self) -> dict[str, Any]:
        """The window unit and the continuum declaration — configuration, not data.

        ``results.md`` §13.13's hook: two plain attributes that change what
        this step computes. The ``weights`` buffer already makes both visible
        to a hash; this makes them legible in provenance.
        """
        return {"window_unit": self._window_unit, "continuum": self._continuum}

    @property
    def transitions(self) -> tuple[str, ...]:
        """The transition labels, in output order."""
        return self._names

    @property
    def window_unit(self) -> str:
        """``"km/s"`` or ``"um"``."""
        return self._window_unit

    @property
    def continuum(self) -> str:
        """``"none"`` or ``"linear"``."""
        return self._continuum

    @property
    def samples_per_window(self) -> int:
        """Tabulation points per window, edges included."""
        return self._samples_per_window

    def windows(self) -> np.ndarray:
        """The half-width per line, in :attr:`window_unit`, in output order."""
        return self._windows.copy()

    def tabulation(self) -> np.ndarray:
        """The union of the window grids, micron, strictly increasing.

        A method rather than a property: ``wavelength`` is a *buffer* name, and
        a buffer may not shadow a class attribute (``parameters.md`` §10).
        """
        return self._data("wavelength")

    def rest_wavelengths(self) -> np.ndarray:
        """The rest wavelengths, micron, in output order — the output's axis."""
        return self._data("rest_wavelength")

    def requirements(self) -> tuple[AxisRequirement, ...]:
        """``points=`` at the exact tabulation the weights were built on."""
        return (
            AxisRequirement(
                "spectral_axis",
                unit=COORDINATE_UNIT,
                points=self.tabulation(),
            ),
        )

    def influence(self, axis: Any) -> np.ndarray:
        """The ``(n_lines, n_samples)`` matrix against the whole of *axis*.

        Columns go where :meth:`~ampere.core.Axis.locate` reports and every
        other column is zero, so the same matrix is right for the values and
        for the mask however much larger than this step's tabulation the
        negotiated grid turned out to be (``spectrum_photometry.md`` Gap 1).
        """
        index = axis.locate(self.tabulation())
        full = np.zeros((len(self._names), int(axis.size)), dtype=DTYPE)
        full[:, index] = self._data("weights")
        return full

    def check_input_unit(self, samples: Any) -> None:
        """Refuse a channel that is not a flux density in Jy, by name.

        The weights carry the jansky's conversion to W m⁻² Hz⁻¹, and the
        native twins' ``apply_flux`` sees bare numbers with no unit to check,
        so the contract path — which every composition runs once, at
        ``check_alignment`` — is where a model in any other unit is stopped,
        rather than integrated silently on one path and not the other.
        """
        if samples.unit != LINE_INPUT_UNIT:
            raise TransformationError(
                f"LineIntegration integrates a flux density in Jy, and the channel it was "
                f"given is in {samples.unit}. Emit the model's flux in Jy (a model in mJy, "
                f"or in W m^-2 Hz^-1, converts its output once), so the step's W m^-2 are "
                f"the same number on every backend."
            )

    def apply(self, samples: Any, values: Any) -> LineFluxes:
        self.check_input_unit(samples)
        weights = self.influence(samples.spectral_axis)
        return LineFluxes(
            self._names,
            self.rest_wavelengths() * COORDINATE_UNIT,
            weights @ np.asarray(samples.values, dtype=DTYPE),
            unit=LINE_FLUX_UNIT,
            mask=propagate_mask(samples, weights),
        )


def _window_half_widths(window: Any, unit: str, count: int) -> np.ndarray:
    """One positive, finite half-width per line, in *unit*."""
    if isinstance(window, u.Quantity):
        window = window.to_value(WINDOW_UNITS[unit])
    widths = np.asarray(window, dtype=DTYPE)
    if widths.ndim == 0:
        widths = np.full(count, float(widths), dtype=DTYPE)
    if widths.shape != (count,):
        raise TransformationError(
            f"LineIntegration needs one window half-width, or one per line ({count}), got "
            f"shape {widths.shape}."
        )
    if not bool(np.all(np.isfinite(widths))) or not bool(np.all(widths > 0.0)):
        raise TransformationError(
            "LineIntegration's window half-widths must be finite and strictly positive."
        )
    return widths


def _to_micron_spectral(coordinates: Any) -> np.ndarray:
    """Like :func:`_to_micron`, but a frequency or energy converts too."""
    if isinstance(coordinates, u.Quantity):
        return np.asarray(
            coordinates.to_value(COORDINATE_UNIT, equivalencies=u.spectral()), dtype=DTYPE
        )
    return np.asarray(coordinates, dtype=DTYPE)


def _library_detector(name: str, curve: Any) -> str:
    """The convention a library filter declares, or a loud refusal."""
    declared = getattr(curve, "detector", None) or getattr(curve, "dtype", None)
    if declared not in DETECTORS:
        raise TransformationError(
            f"filter {name!r} does not declare a usable detector type (it says "
            f"{declared!r}, expected one of {sorted(DETECTORS)}). The photon and energy "
            f"conventions give different fluxes, so this is refused rather than guessed; "
            f"pass detector= explicitly to say which one this filter uses."
        )
    return str(declared)


def _detector_kinds(detector: str | Sequence[str], names: Sequence[str]) -> tuple[str, ...]:
    """Normalise *detector* into one convention per filter, refusing anything else."""
    if isinstance(detector, str):
        kinds = (detector,) * len(names)
    else:
        kinds = tuple(str(kind) for kind in detector)
        if len(kinds) != len(names):
            raise TransformationError(
                f"SyntheticPhotometry was given {len(kinds)} detector type(s) for "
                f"{len(names)} filter(s). Pass one string to use the same convention for "
                f"all of them, or exactly one per filter."
            )
    unknown = {kind for kind in kinds if kind not in DETECTORS}
    if unknown:
        raise TransformationError(
            f"unknown detector type(s) {sorted(unknown)}. A detector either counts photons "
            f"('photon': weight R dlambda/lambda) or measures energy ('energy': weight "
            f"R dlambda/lambda**2), and the two give different numbers, so there is no "
            f"default and no third option."
        )
    return kinds


def bundled_filter_library() -> Any:
    """Path to ``ampere_allfilters.hd5``, the filter set ampere ships.

    Located through :mod:`importlib.resources` rather than by string surgery on
    ``ampere.__file__``, which is the idiom the legacy code uses and which
    breaks on any installation layout that is not a plain directory.
    """
    from importlib import resources

    return resources.files("ampere") / "ampere_allfilters.hd5"


def _pivots(grid: np.ndarray, response: np.ndarray, kinds: Sequence[str]) -> np.ndarray:
    """Pivot wavelength of each row of *response*, micron, under its own convention.

    The filter library's formula, so that a step labels a band the same way
    whether it was built from arrays or by name.
    """
    # Imported here: the front door imports this module.
    from ampere.photometry.library import pivot_wavelength

    return np.array(
        [pivot_wavelength(grid, row, kind) for row, kind in zip(response, kinds, strict=True)],
        dtype=DTYPE,
    )


def _to_micron(coordinates: Any) -> np.ndarray:
    """Coordinates as bare micron, whether or not they arrive as a Quantity."""
    if isinstance(coordinates, u.Quantity):
        return np.asarray(coordinates.to_value(COORDINATE_UNIT), dtype=DTYPE)
    return np.asarray(coordinates, dtype=DTYPE)
