"""The specutils adapter: a specutils spectrum into a ``Spectrum`` (W8.11).

`specutils <https://specutils.readthedocs.io>`_ reads most one-dimensional
spectrum formats in use (SDSS, the ESO Science Data Products, HST STIS and COS,
generic FITS tables, ASCII) into one object, ``Spectrum1D``, renamed
``Spectrum`` in specutils 2.0. :func:`from_specutils` turns that object into
ampere's :class:`~ampere.core.Spectrum`, so that ampere does not need a reader
of its own for each format. specutils is an optional dependency (the
``specutils`` extra), imported only when the function is called.
"""

from __future__ import annotations

import warnings
from typing import Any

import astropy.units as u
import numpy as np

from ampere.core import OptionalDependencyError, Spectrum
from ampere.core.results_schema import record_sort_order

__all__ = ["SpecutilsError", "from_specutils"]

#: The unit of the returned spectral axis, the one the other readers return.
_SPECTRAL_UNIT = u.micron


class SpecutilsError(ValueError):
    """A spectrum the adapter cannot turn into a ``Spectrum``, named with the reason."""


def from_specutils(spectrum: Any, *, require_uncertainty: bool = False) -> Spectrum:
    """Turn a specutils spectrum into a :class:`~ampere.core.Spectrum`.

    Read the file with specutils, then convert::

        from specutils import Spectrum          # Spectrum1D before specutils 2
        from ampere.spectroscopy import from_specutils

        spectrum = from_specutils(Spectrum.read("spec-0266-51602-0001.fits"))

    **The spectral axis** is taken as given and converted to micron from whatever it is in: a
    wavelength, a frequency, a wavenumber or a photon energy. A velocity axis
    is converted with the spectrum's own ``rest_value`` and
    ``velocity_convention``, and refused without both. Nothing is shifted for a
    redshift or radial velocity the spectrum carries (a non-zero one is recorded
    in ``meta``), and vacuum and air wavelengths are not converted. A spectrum
    already shifted to rest, with specutils' ``shift_spectrum_to(redshift=0)``
    say, then carries zero and cannot be told from an observed one.

    **The flux** keeps its unit; none is assumed or converted. A logarithmic
    unit (a magnitude, dex or decibel) and a complex flux are refused. ampere's models
    emit Jy, and a problem whose data are in another unit is refused when it is
    composed, so convert first where needed. For a flux per unit wavelength (an
    SDSS spectrum) that is specutils' own
    ``spectrum.with_flux_unit(u.Jy)``, which converts the uncertainty with it.

    **The uncertainty** may be a ``StdDevUncertainty``, a
    ``VarianceUncertainty`` or an ``InverseVariance``; each becomes a standard
    deviation in the flux's unit. Any other type is refused. A spectrum with
    none gives a ``Spectrum`` with none, unless ``require_uncertainty=True``.

    **The mask.** ``True`` (or non-zero) in the specutils mask excludes a sample.
    A sample is also masked when its value or uncertainty is not finite, or its
    uncertainty, variance or inverse variance is not positive (so an SDSS
    ``ivar = 0`` pixel is masked, not given an infinite error), or the standard
    deviation that comes of it is not finite and positive (an infinite inverse
    variance, say). A spectrum with no unmasked sample is refused. A masked sample's
    value and uncertainty are replaced by the placeholders ``0`` and ``1``.

    **The axis order.** A ``Spectrum``'s axis is strictly increasing. A
    descending axis is reversed. A sample with a non-finite wavelength is
    dropped. Of samples sharing a wavelength one is kept (an unmasked one before
    a masked one, then the first given), with a warning when an unmasked sample
    is dropped, as :func:`~ampere.spectroscopy.read_jwst` does; nothing is
    averaged.

    ``meta`` records ``spectral_axis_unit`` (as given), ``uncertainty_type``,
    ``reordered`` (``None``, ``"reversed"`` or ``"sorted"``), for a velocity axis
    ``rest_value`` and ``velocity_convention``, a non-zero ``redshift`` and
    ``radial_velocity`` of the input, and the counts ``n_rows``,
    ``n_nonfinite_wavelength``, ``n_duplicate``, and over the samples returned
    ``n_flagged`` (by the input mask), ``n_nonfinite``,
    ``n_nonpositive_error`` and ``n_masked``. The input's own ``meta`` (a FITS
    header, say) is not copied.

    Parameters
    ----------
    spectrum
        A specutils ``Spectrum`` (``Spectrum1D`` before specutils 2) holding one
        spectrum.
    require_uncertainty
        Refuse a spectrum that carries no uncertainty.

    Returns
    -------
    Spectrum

    Raises
    ------
    OptionalDependencyError
        When specutils is not installed.
    SpecutilsError
        When the argument is not a specutils spectrum, holds more than one
        spectrum, has a velocity axis without a rest value and convention or an
        axis that is not spectral or not positive, has an uncertainty of an
        unknown type, shape or unit, has a logarithmic or complex flux, has no
        uncertainty under ``require_uncertainty=True``, or has no sample with a
        finite wavelength or none left unmasked.
    """
    try:
        import specutils  # pyrefly: ignore[missing-import] -- optional extra
    except ImportError as error:
        raise OptionalDependencyError(
            "specutils",
            extra="specutils",
            context="converting a specutils spectrum (ampere.spectroscopy.from_specutils)",
        ) from error
    # ``Spectrum1D`` was renamed ``Spectrum`` in specutils 2.0.
    kind = getattr(specutils, "Spectrum", None) or specutils.Spectrum1D
    if not isinstance(spectrum, kind):
        raise SpecutilsError(
            f"from_specutils: a specutils {kind.__name__} is wanted, not a "
            f"{type(spectrum).__name__}. From a SpectrumList or SpectrumCollection, pass one "
            f"of its spectra at a time."
        )
    # Asked of ``spectrum.unit``: ``spectrum.flux`` itself fails on a logarithmic one.
    unit: Any = spectrum.unit
    if isinstance(unit, u.FunctionUnitBase) or any(
        base in (u.mag, u.dex, u.dB) for base in unit.bases
    ):
        raise SpecutilsError(
            f"from_specutils: the flux is in {str(unit)!r}, a logarithmic unit; a Spectrum "
            f"holds linear fluxes. Convert it to a linear unit first."
        )
    if spectrum.flux.ndim != 1:
        raise SpecutilsError(
            f"from_specutils: the flux has shape {spectrum.flux.shape}, so it holds more than "
            f"one spectrum (or a cube), and a Spectrum holds one. Index the specutils object "
            f"and pass one spectrum at a time."
        )

    if np.iscomplexobj(spectrum.flux.value):
        raise SpecutilsError("from_specutils: the flux is complex; a Spectrum's is real.")
    wavelength, axis_meta = _wavelength(spectrum)
    values = np.array(spectrum.flux.value, dtype=np.float64)
    errors, nonpositive, uncertainty_type = _uncertainty(spectrum, unit, require_uncertainty)
    flagged = np.zeros(values.shape, dtype=bool)
    if spectrum.mask is not None:
        flagged |= np.broadcast_to(np.asarray(spectrum.mask) != 0, values.shape)
    nonfinite = ~np.isfinite(values)
    if errors is not None:
        nonfinite |= ~np.isfinite(errors) & ~nonpositive
    mask = flagged | nonfinite | nonpositive

    rows, n_nonfinite_wavelength, n_duplicate = _keep(wavelength, mask)
    if rows.size == 0:
        raise SpecutilsError(
            "from_specutils: the spectrum holds no sample with a finite wavelength."
        )
    if mask[rows].all():
        raise SpecutilsError(
            "from_specutils: every sample is masked (by the input mask, or a value or "
            "uncertainty that is not usable), so the spectrum holds no data."
        )
    order = np.argsort(wavelength[rows], kind="stable")
    if np.all(order == np.arange(rows.size)):
        reordered = None
    elif np.all(order == np.arange(rows.size)[::-1]):
        reordered = "reversed"
    else:
        reordered = "sorted"
    rows = rows[order]
    mask = mask[rows]

    meta: dict[str, Any] = dict(
        axis_meta,
        **_shift(spectrum),
        uncertainty_type=uncertainty_type,
        reordered=reordered,
        n_rows=int(values.size),
        n_nonfinite_wavelength=n_nonfinite_wavelength,
        n_duplicate=n_duplicate,
        n_flagged=int(flagged[rows].sum()),
        n_nonfinite=int(nonfinite[rows].sum()),
        n_nonpositive_error=int(nonpositive[rows].sum()),
        n_masked=int(mask.sum()),
    )
    return Spectrum(
        wavelength[rows] * _SPECTRAL_UNIT,
        np.where(mask, 0.0, values[rows]) * unit,
        uncertainty=None if errors is None else np.where(mask, 1.0, errors[rows]) * unit,
        mask=mask,
        meta=record_sort_order(meta, order),
    )


def _wavelength(spectrum: Any) -> tuple[np.ndarray, dict[str, Any]]:
    """The spectral axis in micron, and what ``meta`` records about it."""
    axis = spectrum.spectral_axis
    meta: dict[str, Any] = {"spectral_axis_unit": str(axis.unit)}
    if axis.unit.physical_type == "speed":
        rest, convention = axis.doppler_rest, axis.doppler_convention
        if rest is None or convention is None:
            raise SpecutilsError(
                f"from_specutils: the spectral axis is a velocity ({axis.unit}) and the "
                f"spectrum gives {'no rest value' if rest is None else 'no velocity convention'}, "
                f"so it has no wavelength. Construct it with rest_value= and "
                f"velocity_convention= ('optical', 'radio' or 'relativistic')."
            )
        if not (np.isfinite(rest.value) and rest.value > 0.0):
            raise SpecutilsError(
                f"from_specutils: the rest value of the velocity axis is {rest}; it must be "
                f"positive and finite."
            )
        meta.update(rest_value=str(rest), velocity_convention=str(convention))
    try:
        with np.errstate(divide="ignore", invalid="ignore"):
            wavelength = np.array(axis.to(_SPECTRAL_UNIT).value, dtype=np.float64)
    except u.UnitConversionError as error:
        raise SpecutilsError(
            f"from_specutils: the spectral axis is in {str(axis.unit)!r}, which is not a "
            f"wavelength, frequency, wavenumber, energy or velocity, and cannot be converted "
            f"to micron. ({error})"
        ) from error
    if np.any(wavelength[np.isfinite(wavelength)] <= 0.0):
        raise SpecutilsError(
            "from_specutils: the spectral axis holds coordinates that are zero or negative as "
            "wavelengths."
        )
    return wavelength, meta


def _shift(spectrum: Any) -> dict[str, Any]:
    """The input's non-zero redshift and radial velocity, for ``meta``."""
    meta: dict[str, Any] = {}
    redshift = getattr(spectrum, "redshift", None)
    if redshift is not None and np.any(u.Quantity(redshift).value != 0.0):
        meta["redshift"] = float(u.Quantity(redshift).value)
    velocity = getattr(spectrum, "radial_velocity", None)
    if velocity is not None and np.any(u.Quantity(velocity).value != 0.0):
        meta["radial_velocity"] = str(velocity)
    return meta


def _uncertainty(
    spectrum: Any, unit: u.UnitBase, required: bool
) -> tuple[np.ndarray | None, np.ndarray, str | None]:
    """The standard deviation in *unit*, where it is not positive, and the input's type."""
    # Here and not at module level: astropy.nddata imports astropy.table, which
    # imports asdf when it is installed, and the front door should not.
    from astropy.nddata import InverseVariance, StdDevUncertainty, VarianceUncertainty

    given = spectrum.uncertainty
    nonpositive = np.zeros(spectrum.flux.shape, dtype=bool)
    if given is None or given.array is None:
        if required:
            raise SpecutilsError(
                "from_specutils: the spectrum carries no uncertainty and require_uncertainty=True."
            )
        return None, nonpositive, None
    # InverseVariance subclasses VarianceUncertainty, so it is asked about first.
    for cls, power in ((InverseVariance, -2), (VarianceUncertainty, 2), (StdDevUncertainty, 1)):
        if isinstance(given, cls):
            break
    else:
        raise SpecutilsError(
            f"from_specutils: the uncertainty is a {type(given).__name__}; only "
            f"StdDevUncertainty, VarianceUncertainty and InverseVariance can be converted to a "
            f"standard deviation."
        )
    array = np.array(given.array, dtype=np.float64)
    if array.shape != spectrum.flux.shape:
        raise SpecutilsError(
            f"from_specutils: the uncertainty has shape {array.shape} and the flux "
            f"{spectrum.flux.shape}."
        )
    declared = unit**power if given.unit is None else given.unit
    # sigma = array ** (1 / power), in the unit declared ** (1 / power). astropy
    # refuses a unit that does not match the flux's when it is attached, but not
    # one changed afterwards.
    try:
        factor = (declared ** (1.0 / power)).to(unit)
    except u.UnitConversionError as error:
        raise SpecutilsError(
            f"from_specutils: the {type(given).__name__} is in {str(declared)!r}, which does "
            f"not match a flux in {str(unit)!r}. ({error})"
        ) from error
    with np.errstate(divide="ignore", invalid="ignore"):
        errors = factor * array ** (1.0 / power)
    # Judged on the result too: an infinite inverse variance gives sigma = 0.
    nonpositive = (np.isfinite(array) & (array <= 0.0)) | (errors <= 0.0)
    return errors, nonpositive, type(given).__name__


def _keep(wavelength: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, int, int]:
    """Indices of the samples that go on the axis; the counts of the two kinds dropped."""
    finite = np.flatnonzero(np.isfinite(wavelength))
    kept: dict[float, int] = {}
    for row in finite:
        value = float(wavelength[row])
        if value not in kept or (mask[kept[value]] and not mask[row]):
            kept[value] = int(row)
    rows = np.array(sorted(kept.values()), dtype=np.intp)
    unmasked = int(np.sum(~mask[np.setdiff1d(finite, rows)]))
    if unmasked:
        warnings.warn(
            f"ampere.spectroscopy.from_specutils: {unmasked} unmasked sample(s) share a "
            f"wavelength with an earlier unmasked sample and were dropped, since a Spectrum's "
            f"axis cannot repeat a coordinate; the first was kept. Combine them before "
            f"converting to treat them otherwise.",
            UserWarning,
            stacklevel=3,
        )
    return rows, int(wavelength.size - finite.size), int(finite.size - rows.size)
