"""The Spitzer IRS reader: one CASSIS low-resolution spectrum into a ``Spectrum`` (W8.10).

CASSIS, the Cornell Atlas of *Spitzer*/IRS Sources, serves each low-resolution
observation as one FITS file, ``cassis_yaaar_spcfw_<aorkey><t|b>.fits``. The
file has a single HDU, the primary one, holding a two-dimensional array with
one row per sample and one column per quantity; the header's ``COLnnDEF`` cards
name the columns, ``BUNIT`` gives the unit of the fluxes and the wavelength is in
micron (no card says so). The columns read are ``wavelength``, ``flux``,
``error (RMS+SYS)``, ``module``, ``order``, ``status``, ``flag1``, ``flag2`` and
``flag3``, found by name and never by position.

The reader is :func:`read_cassis`; it uses :mod:`astropy.io.fits` and no other
dependency. Its docstring states which module and order is which, how the
orders are stitched and what is masked.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.io import fits

from ampere.core import Spectrum

__all__ = ["FLAG_COLUMNS", "MODULES", "CASSISError", "read_cassis"]

#: The quality columns a low-resolution CASSIS file carries; a sample with a
#: non-zero value in any of those named by ``mask_flags`` is masked.
FLAG_COLUMNS = ("status", "flag1", "flag2", "flag3")

#: The selectable names, each as the ``(module numbers, order)`` it stands for;
#: ``order=None`` takes every order. In the two files looked at the module
#: column is 0 for SL1, 1 for SL2 and SL3, 2 for LL1 and 3 for LL2 and LL3, so
#: 0 and 1 are Short-Low and 2 and 3 Long-Low (the split legacy ampere made).
#: Orders 1 and 2 are the nominal ones; 3 is the short "bonus" order, which
#: overlaps order 2 (7.455 micron; 19.9-20.4 micron) as well as order 1.
MODULES: dict[str, tuple[tuple[int, ...], int | None]] = {
    "SL": ((0, 1), None),
    "SL1": ((0, 1), 1),
    "SL2": ((0, 1), 2),
    "SL3": ((0, 1), 3),
    "LL": ((2, 3), None),
    "LL1": ((2, 3), 1),
    "LL2": ((2, 3), 2),
    "LL3": ((2, 3), 3),
}

#: The bonus order, which gives way to a nominal order at a shared wavelength.
_BONUS_ORDER = 3

_VALUE_COLUMN = "flux"
_ERROR_COLUMN = "error (RMS+SYS)"
_REQUIRED_COLUMNS = ("wavelength", _VALUE_COLUMN, _ERROR_COLUMN, "module", "order", *FLAG_COLUMNS)

#: The unit of the spectral axis, which the file states nowhere (CASSIS's
#: documented convention, and the one legacy ampere applied).
_SPECTRAL_UNIT = u.micron

#: Header cards copied into ``meta``, under the names given.
_HEADER_META = (
    ("telescope", "TELESCOP"),
    ("instrument", "INSTRUME"),
    ("target", "OBJECT"),
    ("aorkey", "AORKEY"),
    ("aor_label", "AORLABEL"),
    ("program", "PROGID"),
    ("aot", "AOT_TYPE"),
    ("mjd_obs", "MJD_OBS"),
    ("pipeline_version", "CREATOR"),
    ("calibration_set", "CAL_SET"),
    ("cassis_version", "CASVE"),
    ("cassis_combination", "CASCI1"),
    ("ra_deg", "RA_AVG"),
    ("dec_deg", "DEC_AVG"),
    ("detection_level", "DETLVL"),
    ("extent_arcsec", "EXTENT"),
)


class CASSISError(ValueError):
    """A file this reader cannot turn into a ``Spectrum``, named with the reason."""


def read_cassis(
    path: str | os.PathLike[str],
    *,
    module: str | None = None,
    mask_flags: Sequence[str] = ("status", "flag2", "flag3"),
) -> Spectrum:
    """Read a CASSIS low-resolution IRS file into a :class:`~ampere.core.Spectrum`.

    **Selection and stitching.** By default every order of the file is stitched
    into one spectrum in order of wavelength. ``module=`` reads part of it:
    ``"SL"`` or ``"LL"`` (the Short-Low or Long-Low orders together), or one
    order, ``"SL1"``, ``"SL2"``, ``"SL3"``, ``"LL1"``, ``"LL2"`` or ``"LL3"``
    (``3`` is the short bonus order; see :data:`MODULES`). The name is not
    case-sensitive.

    The bonus orders repeat wavelengths of the nominal ones (a few have no
    nominal partner, such as SL3's 7.5156 micron, and are kept like any other),
    and a ``Spectrum``'s axis is strictly increasing, so one sample is kept at
    each wavelength: an unmasked one before a masked one, then a nominal order
    before the bonus order, then the file's order. The samples dropped are
    counted in ``meta["n_duplicate"]``, and those returned that came from a
    bonus order in ``meta["n_bonus_order"]``. No averaging is done; read the
    orders one at a time to keep both.

    **Columns and units.** The values are ``flux`` in the unit of ``BUNIT``
    (refused when absent, unparseable or not a spectral flux density), the
    uncertainties ``error (RMS+SYS)``, which CASSIS gives as the linear sum of
    its ``error (RMS)`` and ``error (SYS)`` columns, not their quadrature sum
    (true to float32 rounding in both files looked at), and the spectral
    axis ``wavelength`` in micron. The flux offset uncertainty of the
    calibration (``offset uncertainty (CAL)``) and the sky columns are not
    read: a calibration error is common to a whole module, which a
    :class:`~ampere.backends.reference.CalibrationScale` describes and a
    per-sample error bar does not.

    **Masks.** ``True`` excludes a sample. A sample is masked when any of the
    columns named in ``mask_flags`` is non-zero (by default ``status``,
    ``flag2`` and ``flag3``, **not** ``flag1``), or its value or uncertainty is
    not finite, or its uncertainty is not positive. A masked sample's value and
    uncertainty are replaced by the placeholders ``0`` and ``1``.
    ``mask_flags=()`` masks on no flag. The raw flags are kept per sample in
    ``extra_coords`` whatever is masked.

    **What the flags mean.** The files do not say, and no column documentation
    was found; the meanings here are read from the CASSIS pipeline's source
    (``CASSIS_v7`` in <https://gitlab.com/cassisjuice/pipeline>).

    * ``flag1``, a caution on a sample the pipeline has kept and corrected. In
      ``cassis_combine_spectra_wavsamp.pro`` the two nod spectra are compared;
      where their difference is an outlier, the flux is re-weighted towards the
      nod closer to its own smoothed spectrum, and ``flag1`` records which:
      ``1`` for the first nod (the second is suspect), ``2`` for the second.
      The nod difference enters the systematic uncertainty, so these samples
      carry larger error bars. Lebouteiller et al. (2011, ApJS 196, 8) describe
      the correction: "Pixels are corrected accordingly to their relative
      discrepancy". ``cassis_combine_spectra.pro`` also sets ``flag1 = 1`` on a
      whole module when only one nod is used (the other contaminated, much
      worse or missing).
    * ``flag2``: ``cassis_combine_spectra_fullsampling.pro`` sets it to 1 where
      it discards one nod's outlying pixel (the interleaved, "fully sampled"
      product); it is zero in the two files looked at.
    * ``flag3``: no defining source was found; it is zero in the two files.
    * ``status``: the Spitzer IRS Instrument Handbook (6.5.5) defines a
      spectrum's status flag as the bitwise OR of the contributing pixels' mask
      bits, some of them fatal; it is zero in the two files.

    In HD 105's file ``flag1`` is 1 or 2 on 91 of 387 rows (about a quarter).
    ``mask_flags=("status", "flag1", "flag2", "flag3")`` masks them too.

    **``mask_flags`` changes values, not only the mask.** It also decides which
    sample is kept where two orders share a wavelength, because an unmasked one
    wins. With ``flag1`` included, four wavelengths of HD 105's file carry the
    bonus order's value and uncertainty where the default gives the nominal
    order's.

    **What is kept.** ``extra_coords`` carry ``module``, ``order``, ``status``,
    ``flag1``, ``flag2`` and ``flag3``. ``meta`` carries ``aorkey`` (the AOR key,
    as text), ``aor_label``, ``target``, ``telescope``, ``instrument``, ``program``,
    ``aot``, ``mjd_obs``, ``pipeline_version``, ``calibration_set``,
    ``cassis_version``, ``cassis_combination``, ``ra_deg``, ``dec_deg``,
    ``detection_level``, ``extent_arcsec`` (``None`` where the card is absent),
    ``file``, ``module`` (the selection, or ``"all"``), ``mask_flags``, and the
    counts ``n_rows`` (in the file), ``n_selected``, ``n_nonfinite_wavelength``
    (rows dropped), ``n_duplicate`` and, over the samples returned, ``n_bonus_order``,
    ``n_flagged``, ``n_nonfinite``, ``n_nonpositive_error`` and ``n_masked``.

    Parameters
    ----------
    path
        The ``cassis_yaaar_*.fits`` file.
    module
        The module or order to read; ``None`` stitches all of them.
    mask_flags
        The quality columns whose non-zero values mask a sample, from
        :data:`FLAG_COLUMNS`.

    Returns
    -------
    Spectrum

    Raises
    ------
    FileNotFoundError
        When *path* does not exist.
    CASSISError
        When the file cannot be read as FITS, is not a low-resolution CASSIS
        product (no named columns, a column missing, an unknown module number,
        such as in a high-resolution product), has no flux-density unit, repeats
        a wavelength within one module and order (separate nods or repeated
        rows, which are not combined), holds no sample of the module asked for,
        or *module* or *mask_flags* names something unknown.
    """
    wanted = None if module is None else module.strip().upper()
    if wanted is not None and wanted not in MODULES:
        raise CASSISError(
            f"read_cassis: module={module!r} is not one of {list(MODULES)} (or None for all "
            f"orders stitched)."
        )
    flags = (mask_flags,) if isinstance(mask_flags, str) else tuple(mask_flags)
    unknown = [name for name in flags if name not in FLAG_COLUMNS]
    if unknown:
        raise CASSISError(
            f"read_cassis: mask_flags names {unknown}, which are not flag columns; choose from "
            f"{list(FLAG_COLUMNS)}."
        )
    file = Path(os.fspath(path))
    if not file.is_file():
        raise FileNotFoundError(
            f"read_cassis: no CASSIS file at {str(file)!r} (resolved to {str(file.resolve())!r})."
        )
    header, columns = _read_table(file)
    unit = _flux_unit(file, header)

    finite = np.isfinite(columns["wavelength"])
    selected = finite & _selection(file, columns, wanted)
    rows = np.flatnonzero(selected)
    if rows.size == 0:
        raise CASSISError(
            f"read_cassis: {file.name} holds no sample of module={module!r}."
            if wanted is not None
            else f"read_cassis: {file.name} holds no sample with a finite wavelength."
        )
    _refuse_repeats(file, columns, rows)
    values = columns[_VALUE_COLUMN]
    errors = columns[_ERROR_COLUMN]
    flagged = np.zeros(values.size, dtype=bool)
    for name in flags:
        flagged |= columns[name] != 0
    nonfinite = ~(np.isfinite(values) & np.isfinite(errors))
    nonpositive = np.isfinite(errors) & (errors <= 0.0)
    mask = flagged | nonfinite | nonpositive

    # One sample per wavelength: unmasked before masked, nominal before bonus,
    # then file order (lexsort's last key is the first to sort by).
    wavelength = columns["wavelength"]
    bonus = columns["order"] == _BONUS_ORDER
    ranked = rows[np.lexsort((rows, bonus[rows], mask[rows], wavelength[rows]))]
    _, first = np.unique(wavelength[ranked], return_index=True)
    kept = ranked[first]

    mask = mask[kept]
    meta: dict[str, Any] = {key: _card(header, card) for key, card in _HEADER_META}
    meta.update(
        file=file.name,
        module=wanted or "all",
        mask_flags=list(flags),
        n_rows=int(values.size),
        n_selected=int(rows.size),
        n_nonfinite_wavelength=int((~finite).sum()),
        n_duplicate=int(rows.size - kept.size),
        n_bonus_order=int(bonus[kept].sum()),
        n_flagged=int(flagged[kept].sum()),
        n_nonfinite=int(nonfinite[kept].sum()),
        n_nonpositive_error=int(nonpositive[kept].sum()),
        n_masked=int(mask.sum()),
    )
    extra = {name: columns[name][kept].astype(np.int64) for name in ("module", "order")}
    extra.update({name: columns[name][kept] for name in FLAG_COLUMNS})
    return Spectrum(
        wavelength[kept] * _SPECTRAL_UNIT,
        np.where(mask, 0.0, values[kept]) * unit,
        uncertainty=np.where(mask, 1.0, errors[kept]) * unit,
        mask=mask,
        extra_coords=extra,
        meta=meta,
    )


def _card(header: fits.Header, card: str) -> Any:
    """A header card's value, text stripped; ``None`` when absent or blank."""
    value = header.get(card)
    if isinstance(value, str):
        value = value.strip() or None
    return value


def _read_table(file: Path) -> tuple[fits.Header, dict[str, np.ndarray]]:
    """The primary header and the required columns; refuses a file astropy cannot read."""
    try:
        with fits.open(file, memmap=False) as hdus:
            primary: Any = hdus[0]
            header = primary.header
            return header, _columns(file, header, primary.data)
    except (CASSISError, PermissionError):
        raise
    except (OSError, TypeError, ValueError) as exc:
        raise CASSISError(
            f"read_cassis: {file.name} cannot be read as a FITS file: it is another format, "
            f"truncated or damaged. ({exc})"
        ) from exc


def _refuse_repeats(file: Path, columns: dict[str, np.ndarray], rows: np.ndarray) -> None:
    """Refuse a wavelength that repeats within one (module, order), as separate nods would."""
    keys = np.column_stack([columns[name][rows] for name in ("module", "order", "wavelength")])
    unique, counts = np.unique(keys, axis=0, return_counts=True)
    repeated = unique[counts > 1]
    if repeated.size:
        module, order, wavelength = repeated[0]
        raise CASSISError(
            f"read_cassis: {file.name} repeats {len(repeated)} wavelength(s) within one "
            f"(module, order), first {wavelength:.4f} micron in module {module:g}, order "
            f"{order:g}: the file appears to carry separate nods or repeated rows, and the "
            f"reader does not combine them."
        )


def _columns(file: Path, header: fits.Header, data: Any) -> dict[str, np.ndarray]:
    """The required columns, named by the ``COLnnDEF`` cards, as float64 vectors."""
    names: list[str] = []
    while (name := _card(header, f"COL{len(names) + 1:02d}DEF")) is not None:
        names.append(str(name))
    if not names or data is None or np.ndim(data) != 2 or np.shape(data)[1] < len(names):
        raise CASSISError(
            f"read_cassis: {file.name} is not a CASSIS spectrum table: its primary HDU wants a "
            f"two-dimensional array with a COLnnDEF card naming each column."
        )
    missing = [name for name in _REQUIRED_COLUMNS if name not in names]
    if missing:
        raise CASSISError(
            f"read_cassis: {file.name} lacks the column(s) {missing}; it has {names}. Only the "
            f"low-resolution (yaaar) products are read, not the high-resolution ones."
        )
    array = np.asarray(data, dtype=np.float64)
    return {name: array[:, names.index(name)] for name in _REQUIRED_COLUMNS}


def _flux_unit(file: Path, header: fits.Header) -> u.UnitBase:
    """``BUNIT`` as a flux-density unit, refused when absent, unparseable or another quantity."""
    text = _card(header, "BUNIT")
    if text is None:
        raise CASSISError(
            f"read_cassis: {file.name} declares no flux unit (BUNIT); the reader reads it from "
            f"the file and does not assume one."
        )
    try:
        unit = u.Unit(str(text))
    except ValueError as exc:
        raise CASSISError(
            f"read_cassis: {file.name} declares the unit {text!r} (BUNIT), which astropy cannot "
            f"parse. ({exc})"
        ) from exc
    # Per unit frequency (Jy) or per unit wavelength.
    if not (unit.is_equivalent(u.Jy) or unit.is_equivalent(u.W / u.m**3)):
        raise CASSISError(
            f"read_cassis: {file.name} declares the unit {text!r} (BUNIT), which is not a "
            f"spectral flux density such as Jy."
        )
    return unit


def _selection(file: Path, columns: dict[str, np.ndarray], wanted: str | None) -> np.ndarray:
    """The rows of the module or order *wanted*; refuses module numbers it does not know."""
    number = columns["module"]
    known = np.isin(number, (0, 1, 2, 3))
    if not known.all():
        raise CASSISError(
            f"read_cassis: {file.name} holds module number(s) "
            f"{sorted({float(x) for x in number[~known]})}; a low-resolution product numbers its "
            f"modules 0 to 3 (0 and 1 Short-Low, 2 and 3 Long-Low)."
        )
    if wanted is None:
        return np.ones(number.size, dtype=bool)
    modules, order = MODULES[wanted]
    chosen = np.isin(number, modules)
    return chosen if order is None else chosen & (columns["order"] == order)
