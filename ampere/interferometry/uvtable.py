"""The uv-table reader: radio and millimetre visibilities into a ``VisibilitySet`` (W8.12).

Two families of file are read by :func:`read_uvtable`:

* the **uv table** that the radio tools ``frank`` and ``galario`` consume: a
  ``.npz`` archive, or a text table (optionally gzipped) of ``u``, ``v``, the
  real and imaginary parts of the visibility and a weight;
* **UVFITS** (the AIPS random-groups form, AIPS Memo 117), through
  :mod:`astropy.io.fits`.

CASA measurement sets are not read: that would cost a heavy dependency for one
line of CASA, which writes a UVFITS this reader takes::

    exportuvfits(vis="source.ms", fitsfile="source.uvfits", datacolumn="data")

Such a file is read natively: its header says that CASA wrote it, and it is
conjugated into the container's sign with no keyword. Its weights are right only if
the measurement set has a ``WEIGHT_SPECTRUM`` column (see :func:`read_uvtable`).

The conventions are those of the container (``ampere/core/results_schema.py``)
and of the reference ``FourierSample``: ``u`` and ``v`` in wavelengths, the
``exp(-2 pi i (u x + v y))`` sign (``frank``, ``galario`` and CASA use the opposite
one; see *convention*), and one real uncertainty per complex sample,
applying to the real and imaginary parts independently.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import os
import re
import warnings
import zipfile
import zlib
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, NamedTuple, cast

import astropy.units as u
import numpy as np
from astropy.io import fits
from astropy.utils.exceptions import AstropyUserWarning

from ampere.core import VisibilitySet

__all__ = ["UVTableError", "read_uvtable"]

#: The unit of the returned container's spectral axis, as :func:`~.read_oifits`'s.
SPECTRAL_UNIT = u.micron

#: The unit of the returned container's visibilities.
FLUX_UNIT = u.Jy

#: The column order of a five-column text table that names no columns: the order
#: both ``frank`` and ``galario`` document.
DEFAULT_COLUMNS = ("u", "v", "re", "im", "weight")

_C = 299792458.0  # m/s

#: Column names a header or the ``columns`` argument may use, to canonical names.
_COLUMN_NAMES = {
    "u": "u",
    "v": "v",
    "re": "re",
    "re(v)": "re",
    "real": "re",
    "vreal": "re",
    "im": "im",
    "im(v)": "im",
    "imag": "im",
    "vimag": "im",
    "weight": "weight",
    "weights": "weight",
    "wt": "weight",
    "wgt": "weight",
    "w": "w",
    "sigma": "sigma",
    "uncertainty": "sigma",
    "vre": "re",
    "v_re": "re",
    "vim": "im",
    "v_im": "im",
    "freq": "frequency",
    "freqs": "frequency",
    "frequency": "frequency",
    "nu": "frequency",
    "wavelength": "wavelength",
    "wle": "wavelength",
    "spw": "skip",
    "spwid": "skip",
    "spw_id": "skip",
    "chan": "skip",
    "scan": "skip",
    "time": "skip",
    "skip": "skip",
}

#: Spellings of "the baseline is already in wavelengths", to the multiplier.
#: Case matters for the prefix (``Mlambda`` is mega, never milli).
_WAVELENGTH_UNITS = {
    "lambda": 1.0,
    "wavelength": 1.0,
    "wavelengths": 1.0,
    "λ": 1.0,
    "klambda": 1e3,
    "kλ": 1e3,
    "Mlambda": 1e6,
    "Mλ": 1e6,
}

#: The phase conventions ``convention=`` names, to whether their values are conjugated
#: on reading: ``casa`` is exp(+2 pi i (u x + v y)), ``ampere`` exp(-2 pi i (u x + v y)).
_CONVENTIONS = {"casa": True, "ampere": False}

#: AIPS Stokes codes on the UVFITS ``STOKES`` axis.
_STOKES = {
    1: "I",
    2: "Q",
    3: "U",
    4: "V",
    -1: "RR",
    -2: "LL",
    -3: "RL",
    -4: "LR",
    -5: "XX",
    -6: "YY",
    -7: "XY",
    -8: "YX",
}


class UVTableError(ValueError):
    """A uv table or UVFITS file this reader cannot turn into a container, with the reason."""


def read_uvtable(
    path: str | os.PathLike[str],
    *,
    uv_unit: str | u.UnitBase | None = None,
    wavelength: u.Quantity | None = None,
    columns: Sequence[str] | None = None,
    stokes: str | None = None,
    convention: str | None = None,
    conjugate: bool | None = None,
    padding_copy: str = "refuse",
) -> VisibilitySet:
    """Read a uv table or a UVFITS file into an ampere ``VisibilitySet``.

    The format is taken from the file: FITS (by its ``SIMPLE`` card) is UVFITS,
    a name ending ``.npz`` is the archive form, anything else is text.

    **Units of (u, v).** ``frank`` writes wavelengths and ``galario``'s tables are
    often in metres, a factor of about a thousand apart at millimetre
    wavelengths, so a table's units are **never guessed**: they come from the
    header (``u[m]``, ``u [lambda]``, ``u[klambda]``) or from *uv_unit*, and the
    file is refused when neither says, or when the two disagree. Metres are
    divided by the wavelength of each sample; UVFITS stores light travel time in
    seconds and is multiplied by each channel's frequency. The container holds
    ``u``, ``v`` in wavelengths, dimensionless.

    **The spectral axis** is the wavelength of each sample in micron. A table
    takes it from a header line such as ``# wavelength[m] = 0.00089`` or
    ``# frequency = 230 GHz`` (a unit is required), from *wavelength*, or from a
    ``wavelength`` or ``freq`` column (``.npz``: a ``wavelength`` key in metres or a
    ``frequency`` key in hertz, scalar or per row; a wavelength outside 100 nm to
    100 m, or a frequency outside 3 MHz to 3000 THz, is refused; one over 0.1 m that
    *wavelength* does not confirm is warned about, in case it is in millimetres). One
    source is required, and two that disagree are refused. A header statement with no
    unit, or one that is
    not a single number (a list, a range, ``230,538``), is refused unless *wavelength*
    is given, when it is ignored with a warning. Only the observing wavelength or
    frequency counts: after a word other than observing, observed, mean, average or
    central (``rest frequency``, ``max frequency``) a statement is passed over, and
    *wavelength* is needed. A continuum table is therefore one channel;
    a per-row column or a UVFITS file with several channels or IFs gives several.
    A text column takes its unit from the column line (``freq[GHz]``,
    ``wavelength[mm]``), whether or not *columns* names the columns. Without one it is
    read in hertz or metres, and refused when a frequency is outside 3 MHz to 3000
    THz or a wavelength outside 100 nm to 0.1 m.

    **Text tables.** Lines starting with ``#`` or ``!`` are comments; values are
    separated by spaces, tabs or commas. A comment line naming every column,
    such as ``# u[m] v[m] Re(V)[Jy] Im(V)[Jy] weight freq[Hz] spwid``, sets the
    order; with exactly five columns and no such line the order is ``u v Re Im
    weight``. A comment line that starts with ``u`` and ``v`` must be understood
    in full, names and units, or the file is refused. A ``sigma`` column (the
    uncertainty of each part) may replace the weights; amplitude and phase are
    not read. A ``w`` is the weights when it follows ``Re`` and ``Im`` and no other column
    gives the uncertainties; beside a weight or sigma column it is the third
    baseline coordinate and is skipped; anywhere else, as in ``u v w Re Im``, the
    file is refused. *columns* overrides the names and may use ``"skip"``. ``Re``,
    ``Im`` are in jansky unless the column line gives another flux unit. Units on a
    line of their own (``# m m Jy Jy``, ``# units: ...``) are not read, with a warning when
    they differ from the units applied.

    **``.npz``** archives hold ``u``, ``v``, either a complex ``V`` or ``Re`` and ``Im``
    (jansky), and one of ``weights`` (``weight``, ``wgt``, ``wt``) or ``sigma``
    (``uncertainty``), in any case; an archive with more than one of these is refused. A
    ``w`` beside one of them is the third baseline coordinate and is not used; on
    its own it is read as the weights with a warning, and refused if any of it is
    negative. Every array but ``V`` must be real. ``Re``/``Im`` beside a ``V`` that they
    do not agree with are not used, with a warning, and neither is a ``flag``, ``flags``
    or ``mask`` array, with a warning when it marks samples that have weight. Other keys
    are not loaded and nothing is unpickled: ``frank``'s ``units`` dict is therefore
    not read, and its archives need *uv_unit*.

    **Before trusting a new file**, check the units of ``u`` and ``v``, the sign,
    the weights against the scatter of the data (CASA's are inverse variances
    only up to a constant factor unless ``statwt`` or an equivalent was run, and
    ``exportuvfits`` divides ``WEIGHT`` by the number of channels when the measurement
    set has no ``WEIGHT_SPECTRUM``: run ``initweights(..., dowtsp=True)`` first) and
    the counts of masked samples in ``meta``. Frequencies are taken as written,
    with no correction of the velocity frame, and the whole file is read into
    memory as float64 (about nine times the size of a UVFITS).

    **Weights to uncertainties.** A weight is the inverse variance of *each* of
    the real and imaginary parts, so ``uncertainty = 1 / sqrt(weight)``, the
    container's one real sigma of a circular complex Gaussian. A weight that is
    zero or negative (how these formats flag), or not a number, masks the
    sample, as does a non-finite visibility or an infinite weight; masked
    samples store the placeholders ``0`` and ``1``. ``meta`` counts ``n_flagged``
    (weight zero or negative), ``n_nonfinite`` and ``n_nonpositive_error``
    (infinite weight). With ``stokes="I"`` a sample is masked when neither hand can be
    used, and is ``n_flagged`` only if both were flagged.

    **Sign convention.** The container's is ``V = integral of I exp(-2 pi i (u x
    + v y))``, with ``x`` east and ``y`` north. CASA's is the opposite, ``exp(+2 pi
    i (u x + v y))``, and its values are conjugated on reading; read as they
    stand, an off-centre source appears at its mirror position through the phase
    centre. A UVFITS whose ``ORIGIN`` card says that CASA wrote it is read in
    CASA's convention with no keyword. Nothing in any other file says which it has,
    so state it with *convention*: ``"casa"``, which is also the sign of tables made
    for ``frank`` and ``galario``, or ``"ampere"``. Left unstated, the values are read
    as they stand with a warning. A keyword wins over the header, with a warning
    when it contradicts one written by CASA. ``meta`` records ``conjugated``,
    ``conjugate_stated`` (whether the caller stated the sign, by either keyword),
    ``convention`` (``None`` when no convention was named or found) and
    ``convention_source``: ``"header"``, ``"convention"`` or ``"conjugate"`` for the
    keyword that settled it, or ``"unstated"``.

    **UVFITS.** One sample per random group, IF and channel. Frequencies are in
    hertz unless a ``CUNIT`` card, or the unit of an ``AIPS FQ`` column, says kHz,
    MHz, GHz or THz; any other unit is refused, and so is a channel outside 3 MHz to
    3000 THz. Several IFs all at one frequency are refused, whatever the telescope:
    their own frequencies may have been lost on export. Each IF's channels
    are spaced by its own ``CH WIDTH`` from the ``AIPS FQ`` table, signed; a table
    whose width and ``SIDEBAND`` leave the direction unclear is refused, as are
    ``UU-L``/``VV-L`` parameters (wavelengths, not seconds). Autocorrelations
    (both antennas of ``BASELINE`` the same) are masked and counted in
    ``n_autocorrelation``. A file with several
    polarisation products is refused until *stokes* says which: a product's
    name (``"XX"``), or ``"I"``, which takes a Stokes I product if there is one
    and otherwise averages ``XX``/``YY`` or ``RR``/``LL`` with their weights,
    summing the weights (a flagged hand contributes nothing; this assumes an
    unpolarised source). A file holding several sources or frequency setups is
    refused (export one with ``field=``, and windows as IFs with ``combinespw=True`` or
    one per file). In a file read as CASA's, a row that ``padwithflags=True`` wrote twice is
    found, and its first writing, at another row's ``(u, v)``, is masked with a
    warning; *padding_copy* says what to do where that cannot be judged. A ``BUNIT`` of
    ``UNCALIB``, which CASA writes for any
    column without a unit, is read as jansky with a warning when the header or
    *convention* says the file is CASA's, and refused otherwise. ``extra_coords``
    carry ``channel`` and, when the file has them, ``mjd`` and ``baseline``
    (``"DA41-DA42"``; CASA's ``writestation=False`` gives antenna names, its default
    the stations').

    Parameters
    ----------
    path
        The file.
    uv_unit
        Tables only: the unit of ``u`` and ``v`` — ``"lambda"``, ``"klambda"``,
        ``"Mlambda"``, or a length such as ``"m"`` (or an astropy unit).
    wavelength
        Tables only: the observing wavelength, or frequency, as a scalar
        :class:`~astropy.units.Quantity`.
    columns
        Text tables only: the column names in file order.
    stokes
        UVFITS only: the polarisation product to read.
    convention
        The phase convention of the file, in any format: ``"casa"`` for ``exp(+2 pi
        i (u x + v y))`` (conjugated on reading), ``"ampere"`` for ``exp(-2 pi i (u x
        + v y))`` (taken as they stand). On a UVFITS, ``"casa"`` reads it exactly as
        one whose header names CASA. ``None`` takes it from such a header, or else
        takes the values as they stand with a warning.
    conjugate
        The low-level switch under *convention*: ``True`` to conjugate the
        visibilities, ``False`` to take them as they stand, ``None`` to leave it to
        *convention* and the header. The two must not contradict each other.
    padding_copy
        UVFITS read as CASA's: what to do with a row that has the place and the values
        of ``padwithflags``' second writing but may be data, because the same values
        occur elsewhere, are all zero, or the two rows share a ``(u, v)`` (as in any
        noiseless or constant-valued file). ``"refuse"`` (the default) refuses the
        file, ``"keep"`` reads the row as data, ``"mask"`` masks it. A row that can
        be judged is masked whatever this says. ``meta["n_padding_copy"]``, present
        only when something is masked so, counts the samples of the masked blocks
        (samples already flagged in the product read among them), which are also in
        ``n_flagged``.

    Returns
    -------
    VisibilitySet
        Complex, in jansky.

    Raises
    ------
    FileNotFoundError
        When *path* does not exist.
    UVTableError
        When the file does not say (and no argument supplies) the units or the
        wavelength, lacks a column or axis the data need, holds no samples, is
        damaged or cut short, is ambiguous without a keyword, or is not a form this
        reader takes; or when *convention* is unknown or contradicts *conjugate*,
        or *padding_copy* is unknown.
    """
    _check_sign_arguments(convention, conjugate)
    if not isinstance(padding_copy, str) or padding_copy not in _PADDING_COPY:
        raise UVTableError(
            f"read_uvtable: padding_copy={padding_copy!r} is not known; it is one of "
            f"{', '.join(map(repr, _PADDING_COPY))}."
        )
    source = Path(os.fspath(path))
    measurement_set = source.suffix.lower() == ".ms" and source.exists()
    if measurement_set or (source / "table.dat").is_file():
        raise UVTableError(
            f"read_uvtable: {source.name} looks like a CASA measurement set, which is not read. "
            f"Export it with CASA's exportuvfits and read the UVFITS file."
        )
    if not source.is_file():
        raise FileNotFoundError(
            f"read_uvtable: no uv table at {str(source)!r} (resolved to {str(source.resolve())!r})."
        )
    with source.open("rb") as handle:
        head = handle.read(9)
    if head[:2] == b"\x1f\x8b":
        head = _gunzip(source)[:9]
    if head.startswith(b"SIMPLE  ="):
        refused = {"uv_unit": uv_unit, "wavelength": wavelength, "columns": columns}
        given = [name for name, value in refused.items() if value is not None]
        if given:
            raise UVTableError(
                f"read_uvtable: {source.name} is a FITS file, which declares its own units, "
                f"frequencies and layout; do not pass {', '.join(given)}."
            )
        container = _read_uvfits(
            source,
            stokes=stokes,
            convention=convention,
            conjugate=conjugate,
            padding_copy=padding_copy,
        )
        if container.meta["convention_source"] == "unstated":
            _warn_sign(source, uvfits=True)
        return container
    if stokes is not None:
        raise UVTableError(
            f"read_uvtable: {source.name} is a uv table with no polarisation axis; stokes= "
            f"applies to UVFITS."
        )
    if padding_copy != "refuse":
        raise UVTableError(
            f"read_uvtable: {source.name} is a uv table, which CASA does not pad; "
            f"padding_copy= applies to UVFITS."
        )
    if source.suffix.lower() == ".npz":
        if columns is not None:
            raise UVTableError(
                f"read_uvtable: {source.name} is an .npz archive, whose arrays are named; "
                f"columns= applies to text tables."
            )
        table = _read_npz(source)
    else:
        table = _read_text(source, columns)
    sign = _resolve_sign(convention, conjugate, casa_header=False)
    container = _from_table(source, table, uv_unit=uv_unit, wavelength=wavelength, sign=sign)
    if sign.source == "unstated":
        _warn_sign(source, uvfits=False)
    return container


#: What ``padding_copy=`` may be: what to do with a row that may be CASA's second writing.
_PADDING_COPY = ("refuse", "keep", "mask")


def _gunzip(file: Path) -> bytes:
    """The whole decompressed content, which checks the file's length and checksum."""
    try:
        return gzip.decompress(file.read_bytes())
    except (EOFError, OSError, zlib.error) as exc:
        raise UVTableError(
            f"read_uvtable: {file.name} is a damaged or incomplete gzip file ({exc}). Copy or "
            f"compress it again."
        ) from exc


class _Sign(NamedTuple):
    """Whether the values are conjugated, and what settled it."""

    conjugated: bool
    #: The named convention, when one was given or found.
    convention: str | None
    #: ``"convention"`` or ``"conjugate"`` (the keyword), ``"header"`` or ``"unstated"``.
    source: str


def _check_sign_arguments(convention: str | None, conjugate: bool | None) -> None:
    """Refuse an unknown *convention*, or one that *conjugate* contradicts."""
    if convention is None:
        return
    if not isinstance(convention, str) or convention not in _CONVENTIONS:
        raise UVTableError(
            f"read_uvtable: convention={convention!r} is not known; it is one of "
            f"{', '.join(repr(name) for name in _CONVENTIONS)}, or None."
        )
    if conjugate is not None and bool(conjugate) != _CONVENTIONS[convention]:
        raise UVTableError(
            f"read_uvtable: convention={convention!r} and conjugate={conjugate!r} contradict each "
            f"other: {convention!r} means conjugate={_CONVENTIONS[convention]}. Pass one of them."
        )


def _resolve_sign(convention: str | None, conjugate: bool | None, *, casa_header: bool) -> _Sign:
    """The sign from the keywords, which win, or else from a header that names CASA."""
    if convention is not None:
        return _Sign(_CONVENTIONS[convention], convention, "convention")
    if conjugate is not None:
        return _Sign(bool(conjugate), None, "conjugate")
    if casa_header:
        return _Sign(_CONVENTIONS["casa"], "casa", "header")
    return _Sign(False, None, "unstated")


def _written_by_casa(header: fits.Header) -> bool:
    """Whether the ``ORIGIN`` card names CASA (``exportuvfits`` writes ``casacore...``)."""
    return str(header.get("ORIGIN", "")).strip().lower().startswith("casa")


def _warn_sign(file: Path, *, uvfits: bool) -> None:
    """Warn that the caller did not say which sign the file's phases have."""
    message = (
        f"ampere.interferometry.read_uvtable: {file.name}: the phase sign was not stated, and "
        f"the visibilities are read as they stand. Pass convention= to say which it is: 'casa' "
        f"for exp(+2 pi i (u x + v y)), which is CASA's sign and the one frank and galario model "
        f"the tables they fit with, or 'ampere' for exp(-2 pi i (u x + v y)), that of ampere's "
        f"forward model, with x east. Read in the wrong one, an asymmetric or off-centre source "
        f"is fitted at its mirror position. To check: the peak of the dirty image, "
        f"sum w Re[V exp(2 pi i (u x + v y))], of a source of known offset (x east, y north) "
        f"must be at (x, y), not at (-x, -y)."
    )
    if uvfits:
        message += (
            " The file's ORIGIN card does not name CASA; if CASA's exportuvfits wrote it all the "
            "same, it needs convention='casa'."
        )
    warnings.warn(message, UserWarning, stacklevel=3)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


class _Table:
    """The columns of a uv table and what the file says about them."""

    def __init__(self) -> None:
        self.columns: dict[str, np.ndarray] = {}
        self.uv_unit: str | None = None
        self.flux_unit: u.UnitBase = FLUX_UNIT
        #: Wavelengths in metres stated once for the whole file.
        self.header_wavelength: float | None = None
        #: Why header statements of the wavelength could not be read.
        self.unread: list[str] = []
        #: Header statements of some other wavelength or frequency, such as the rest one.
        self.other: list[str] = []
        #: Lines of bare units, each with its units (W8.35).
        self.units_lines: list[tuple[str, list[str]]] = []
        #: An ``.npz`` wavelength longer than a text column may be, in metres.
        self.long_wavelength: float | None = None


#: The keys of an ``.npz`` archive that are read; the others are never loaded, so
#: ``frank``'s pickled ``units`` dict is left alone. The weights and sigmas are read
#: under any spelling ``_COLUMN_NAMES`` knows (:func:`_gives_uncertainty`).
_NPZ_KEYS = frozenset(
    {"u", "v", "V", "vis", "Re", "re", "Im", "im", "w"}
    | {"wavelength", "wle", "frequency", "freq", "freqs"}
)


#: The plausible range and unit of the spectral arrays of an ``.npz`` archive:
#: 100 nm to 100 m, which catches a frequency in GHz or MHz and a wavelength
#: in microns beyond 100.
_NPZ_BOUNDS = {
    "wavelength": (1e-7, 1e2, "metres"),
    "frequency": (3e6, 3e15, "hertz"),
}

#: The same for a text column that states no unit. A text header can state one, so the
#: wavelength stops at 0.1 m, which also catches 1.3 meaning millimetres.
_TEXT_BOUNDS = {
    "wavelength": (1e-7, 0.1, "metres"),
    "frequency": _NPZ_BOUNDS["frequency"],
}


#: The flag arrays of an ``.npz`` archive, which are looked at only to warn (W8.35).
_NPZ_FLAGS = ("flag", "flags", "mask")

#: What a header line of bare units may hold, in lower case: for (u, v), whether it
#: is a length and the factor to metres or wavelengths.
_UNITS_UV: dict[str, tuple[bool, float]] = {
    **dict.fromkeys(("m", "metre", "metres", "meter", "meters"), (True, 1.0)),
    "cm": (True, 1e-2),
    "mm": (True, 1e-3),
    **dict.fromkeys(("um", "µm", "μm"), (True, 1e-6)),
    "km": (True, 1e3),
    **{name.lower(): (False, factor) for name, factor in _WAVELENGTH_UNITS.items()},
    "kilolambda": (False, 1e3),
}
#: The same for a flux: the factor to jansky, or None for one that is no flux density.
_UNITS_FLUX: dict[str, float | None] = {
    "jy": 1.0,
    "jansky": 1.0,
    "mjy": 1e-3,
    **dict.fromkeys(("ujy", "µjy", "μjy"), 1e-6),
    "jy/beam": None,
}
#: Units of other columns, which say nothing about how the file is read here.
_UNITS_OTHER = frozenset(
    (
        *("jy^-2", "jy-2", "jy**-2", "1/jy^2", "1/jy2", "1/jy**2"),
        *("hz", "khz", "mhz", "ghz", "s", "-", "1", "none", "dimensionless"),
    )
)


def _units_line(comment: str) -> list[str] | None:
    """The units a comment line states without naming their columns, or None."""
    labelled = re.match(r"units?\s*[:=]", comment, re.IGNORECASE)
    body = comment[labelled.end() :] if labelled else comment
    body = re.sub(r"^units?\b", "", body, flags=re.IGNORECASE)
    tokens = re.sub(r"[\[\]()]", " ", body).replace(",", " ").replace(";", " ").lower().split()
    known = [t for t in tokens if t in _UNITS_UV or t in _UNITS_FLUX or t in _UNITS_OTHER]
    if not labelled and (len(tokens) < 2 or len(known) != len(tokens)):
        return None
    telling = any(t in _UNITS_UV or t in _UNITS_FLUX or t.endswith("hz") for t in known)
    return known if telling else None


def _warn_units(file: Path, table: _Table, scale: tuple[bool, float] | None) -> None:
    """Warn, once, of lines of bare units that differ from what is applied."""
    flux = table.flux_unit.to(FLUX_UNIT)

    def differs(token: str) -> bool:
        if token in _UNITS_UV:
            in_metres, factor = _UNITS_UV[token]
            return scale is None or in_metres != scale[0] or not np.isclose(factor, scale[1])
        if token in _UNITS_FLUX:
            stated = _UNITS_FLUX[token]
            return stated is None or not np.isclose(stated, flux)
        return False

    lines = [line for line, tokens in table.units_lines if any(map(differs, tokens))]
    if lines:
        more = f" (and {len(lines) - 1} more)" if len(lines) > 1 else ""
        warnings.warn(
            f"ampere.interferometry.read_uvtable: {file.name}'s header line {lines[0]!r}{more} "
            f"states units on its own, and is not read. State each unit beside its column's "
            f"name, as in '# u[m] v[m] Re[Jy] Im[Jy] weight', or pass uv_unit=.",
            UserWarning,
            stacklevel=4,
        )


def _gives_uncertainty(name: str) -> bool:
    """Whether an array of this name is the weights or the sigmas (``w`` may be neither)."""
    return _COLUMN_NAMES.get(name.lower()) in ("weight", "sigma")


def _real(file: Path, name: str, values: np.ndarray) -> np.ndarray:
    """An array of an ``.npz`` archive as float64, or a refusal if it is not real numbers."""
    if values.dtype.kind not in "biuf":
        raise UVTableError(
            f"read_uvtable: {file.name}'s {name} array is {values.dtype}, not real numbers. Save "
            f"it as real values."
        )
    return np.asarray(values, dtype=np.float64)


def _read_npz(file: Path) -> _Table:
    table = _Table()
    try:
        loaded = np.load(file, allow_pickle=False)
        if not isinstance(loaded, np.lib.npyio.NpzFile):
            raise UVTableError(
                f"read_uvtable: {file.name} holds one bare array (.npy), not an .npz archive. Save "
                f"u, v, V and weights together with numpy.savez."
            )
        with loaded as archive:
            present = list(archive.files)
            arrays = {
                name: np.asarray(archive[name])
                for name in present
                if name in _NPZ_KEYS or _gives_uncertainty(name)
            }
            flags: dict[str, np.ndarray | None] = {}
            for name in present:
                if name.lower() not in _NPZ_FLAGS:
                    continue
                try:
                    flags[name] = np.asarray(archive[name])
                except (ValueError, OSError, EOFError, zlib.error, zipfile.BadZipFile):
                    flags[name] = None  # not applied either way: warned about below
    except UVTableError:
        raise
    except (ValueError, OSError, EOFError, zlib.error, zipfile.BadZipFile) as exc:
        raise UVTableError(f"read_uvtable: {file.name} is not a readable .npz ({exc}).") from exc

    def pick(*names: str) -> np.ndarray | None:
        for name in names:
            if name in arrays:
                return arrays[name]
        return None

    # As in a text table, ``w`` is the weight only when nothing else gives the uncertainties.
    stated = [name for name in arrays if _gives_uncertainty(name)]
    if len(stated) > 1:
        raise UVTableError(
            f"read_uvtable: {file.name} gives the uncertainties more than once "
            f"({', '.join(stated)}). Save it with one of them."
        )
    uncertainty = _COLUMN_NAMES[stated[0].lower()] if stated else "weight"
    wanted = {"u": pick("u"), "v": pick("v"), uncertainty: pick(*stated) if stated else pick("w")}
    vis = pick("V", "vis")
    if vis is not None:
        if not np.iscomplexobj(vis):
            raise UVTableError(
                f"read_uvtable: {file.name}'s V is real ({vis.dtype}); it must be complex, or "
                f"give Re and Im."
            )
        wanted["re"], wanted["im"] = vis.real, vis.imag
        _check_parts(file, vis, pick("Re", "re"), pick("Im", "im"))
    else:
        wanted["re"], wanted["im"] = pick("Re", "re"), pick("Im", "im")
    missing = [name for name, value in wanted.items() if value is None]
    if missing:
        raise UVTableError(
            f"read_uvtable: {file.name} has no array for {', '.join(missing)} (it has "
            f"{sorted(present)}). The form is u, v, V (or Re and Im) and weights."
        )
    n = np.atleast_1d(cast("np.ndarray", wanted["u"])).size
    if n == 0:
        raise UVTableError(f"read_uvtable: {file.name} holds no data rows (its u is empty).")
    for name, value in wanted.items():
        assert value is not None
        column = _real(file, name, value)
        if column.shape != (n,):
            raise UVTableError(
                f"read_uvtable: {file.name}'s {name} has shape {column.shape}, not ({n},)."
            )
        table.columns[name] = column
    if not stated:
        _check_lone_w(file, table.columns["weight"], present)
    given = {
        name: pick(*keys)
        for name, keys in (
            ("wavelength", ("wavelength", "wle")),
            ("frequency", ("frequency", "freq", "freqs")),
        )
    }
    found = {name: value for name, value in given.items() if value is not None}
    if len(found) > 1:
        raise UVTableError(
            f"read_uvtable: {file.name} holds both a wavelength and a frequency array; keep one."
        )
    for name, value in found.items():
        column = _real(file, name, value)
        if column.size != 1 and column.shape != (n,):
            raise UVTableError(
                f"read_uvtable: {file.name}'s {name} has shape {column.shape}; give one value "
                f"or one per row ({n})."
            )
        _check_plausible(f"{file.name}'s {name} array", column, _NPZ_BOUNDS[name])
        usable = column[np.isfinite(column)]
        if name == "wavelength" and (usable > _TEXT_BOUNDS["wavelength"][1]).any():
            table.long_wavelength = float(usable.max())
        table.columns[name] = np.broadcast_to(column.reshape(-1), (n,)).copy()
    if flags:
        _warn_flags(file, flags, table.columns[uncertainty])
    return table


def _check_parts(
    file: Path, vis: np.ndarray, re_: np.ndarray | None, im: np.ndarray | None
) -> None:
    """Warn that ``Re``/``Im`` beside ``V`` say something else, and are not used."""
    scale = np.abs(vis)
    tolerance = np.where(np.isfinite(scale), 1e-6 * scale, 0.0)

    def agrees(given: np.ndarray, part: np.ndarray) -> bool:
        if given.shape != part.shape or given.dtype.kind not in "biuf":
            return False
        with np.errstate(invalid="ignore"):
            close = np.abs(given - part) <= tolerance
        return bool((close | (given == part) | (np.isnan(given) & np.isnan(part))).all())

    differing = [
        name
        for name, given, part in (("Re", re_, vis.real), ("Im", im, vis.imag))
        if given is not None and not agrees(given, part)
    ]
    if differing:
        warnings.warn(
            f"ampere.interferometry.read_uvtable: {file.name} holds V and "
            f"{' and '.join(differing)} that do not agree with it. V is used. Save the archive "
            f"with the one you mean: V, or Re and Im.",
            UserWarning,
            stacklevel=4,
        )


def _warn_long_wavelength(file: Path, longest: float, *, in_metres: bool) -> None:
    """Warn of a wavelength that is more likely millimetres than the metres it is read as."""
    wrong = (
        "every u and v, given in metres and divided by it, is wrong"
        if in_metres
        else "the spectral axis is wrong (u and v, given in wavelengths, are not affected)"
    )
    warnings.warn(
        f"ampere.interferometry.read_uvtable: {file.name}'s wavelength array reaches "
        f"{longest:g} and is read in metres. If it is in millimetres or another unit, {wrong}. "
        f"Pass wavelength= (a Quantity) to confirm a single wavelength; otherwise save it in "
        f"metres, or as a frequency array in hertz.",
        UserWarning,
        stacklevel=4,
    )


def _warn_flags(
    file: Path, flags: Mapping[str, np.ndarray | None], uncertainty: np.ndarray
) -> None:
    """Warn that a flag array is not applied, when it flags a sample that is read as data."""
    for name, flag in flags.items():
        numeric = flag is not None and flag.dtype.kind in "biuf"
        if numeric and not np.any(flag != 0):
            continue  # nothing is marked
        if flag is None or not numeric or flag.shape != uncertainty.shape:
            what = "cannot be matched to the samples"
        else:
            # A weight or sigma of zero or less already masks its sample.
            count = int(((flag != 0) & (uncertainty > 0)).sum())
            if not count:
                continue
            what = f"flags {count} sample(s) that have positive weights or sigmas"
        warnings.warn(
            f"ampere.interferometry.read_uvtable: {file.name}'s {name} array is not read, and "
            f"{what}; they are used as data. Set the weights of the flagged samples to zero, or "
            f"leave them out of the arrays.",
            UserWarning,
            stacklevel=4,
        )


def _check_plausible(
    what: str, values: np.ndarray, bounds: tuple[float, float, str], advice: str = ""
) -> None:
    """Refuse wavelengths or frequencies that cannot be in the unit they are read in."""
    low, high, unit = bounds
    usable = values[np.isfinite(values) & (values > 0)]
    if ((usable < low) | (usable > high)).any():
        raise UVTableError(
            f"read_uvtable: {what} holds values from {usable.min():g} to {usable.max():g}; it is "
            f"read in {unit}, so it must lie between {low:g} and {high:g}.{advice}"
        )


def _check_lone_w(file: Path, w: np.ndarray, present: Sequence[str]) -> None:
    """Refuse a ``w`` that may be a coordinate; warn that any other is taken as the weights."""
    if (w < 0).any():
        raise UVTableError(
            f"read_uvtable: {file.name}'s only candidate for the weights is w, which has negative "
            f"values: it may be the third baseline coordinate. Save the weights as 'weights', or "
            f"the uncertainties as 'sigma'."
        )
    warnings.warn(
        f"ampere.interferometry.read_uvtable: {file.name} has no weights or sigma array, and its "
        f"w is read as the weights (it has {sorted(present)}). If w is the third baseline "
        f"coordinate, every uncertainty is wrong: save the weights as 'weights'.",
        UserWarning,
        stacklevel=4,
    )


_HEADER_SPECTRAL = re.compile(
    r"\b(wavelength|wle|frequency|freq)\b\s*(?:[\[(]\s*([^\])]+?)\s*[\])])?\s*[=:]\s*"
    r"(?=[-+]?\.?[0-9])",
    re.IGNORECASE,
)
#: What must follow: one number, perhaps a unit, and then the end of the line or, after a
#: separator, another ``name = value`` statement. A list or a range does not match.
_HEADER_VALUE = re.compile(
    r"([-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?)\s*([A-Za-zµμ]+)?\s*\.?\s*"
    r"(?:$|[,;|]\s*(?:$|[A-Za-z][^=:0-9]*[=:]))"
)
#: The words that may stand before the name and leave it the observing wavelength or
#: frequency. After any other (rest, reference, max) it is some other quantity.
_HEADER_QUALIFIER = re.compile(
    r"\s*(?:(?:and|the|observing|observed|observation|obs|mean|average|central|centre|center)"
    r"\b\.?[\s-]*)*",
    re.IGNORECASE,
)
_HEADER_TOKEN = re.compile(
    r"([A-Za-z_]+(?:\s*\(\s*[Vv]\s*\))?)\s*(?:\[\s*([^\]]*?)\s*\]|\(\s*([^)]*?)\s*\))?"
)
#: The start of a line that is meant to name columns: ``u`` and ``v``, in either order.
_UNIT_SUFFIX = r"\s*(?:\[[^\]]*\]|\([^)]*\))?[\s,;]+"
_HEADER_UV = re.compile(
    rf"(?:u(?![A-Za-z_]){_UNIT_SUFFIX}v|v(?![A-Za-z_]){_UNIT_SUFFIX}u)(?![A-Za-z_])",
    re.IGNORECASE,
)


class _ColumnLine:
    """A comment line that names the columns."""

    def __init__(self, entries: list[tuple[str | None, str | None]], unknown: list[str]) -> None:
        #: ``(column, unit)`` per name in the line; the column is None when not understood.
        self.entries = entries
        #: What in the line was not understood.
        self.unknown = unknown


def _column_line(line: str) -> _ColumnLine | None:
    """A comment line as the columns it names, or None if it is prose.

    A line starting with ``u`` and ``v`` is taken to name columns whatever else
    it holds, so that what is not understood is reported rather than dropped.
    """
    body = re.sub(r"^\s*columns?\b\s*:?", "", line, flags=re.IGNORECASE).strip()
    named: list[tuple[str | None, str | None]] = []
    unknown: list[str] = []
    for match in _HEADER_TOKEN.finditer(body):
        token, bracketed, parenthesised = match.groups()
        name = _COLUMN_NAMES.get("".join(token.split()).lower())
        named.append((name, bracketed if bracketed is not None else parenthesised))
        if name is None:
            unknown.append(token)
    unknown += _HEADER_TOKEN.sub(" ", body).replace(",", " ").replace(";", " ").split()
    entries = _resolve_w(named)
    names = [name for name, _ in entries]
    if _HEADER_UV.match(body):
        return _ColumnLine(entries, unknown)
    if unknown or "u" not in names or "v" not in names:
        return None
    return _ColumnLine(entries, unknown)


def _resolve_w(
    entries: list[tuple[str | None, str | None]],
) -> list[tuple[str | None, str | None]]:
    """What each ``w`` is: the weight, or the third baseline coordinate.

    It is the coordinate, and skipped, when another column gives the uncertainties.
    Otherwise it is the weight if it follows ``Re`` and ``Im``, as in the tables
    ``galario`` documents. Anywhere else (``u v w Re Im``) it stays ``w``, undecided.
    """
    names = [name for name, _ in entries]
    given = "weight" in names or "sigma" in names
    after = max(names.index("re"), names.index("im")) if {"re", "im"} <= set(names) else len(names)

    def meaning(position: int) -> str:
        if given:
            return "skip"
        return "weight" if position > after else "w"

    return [
        (meaning(position) if name == "w" else name, unit)
        for position, (name, unit) in enumerate(entries)
    ]


def _header_units(
    file: Path, line: _ColumnLine, columns: Sequence[str] | None, names: Sequence[str]
) -> dict[str, str | None]:
    """The unit the column line states for each column, by canonical name.

    With *columns* given, the unit of a name the line spells in a way this reader
    does not understand, or of an undecided ``w``, belongs to the column in the same
    position.
    """
    if line.unknown and columns is None:
        raise UVTableError(
            f"read_uvtable: {file.name}'s column line has {', '.join(map(repr, line.unknown))}, "
            f"which this reader does not understand (amplitude and phase are not read). Name "
            f"the columns with columns=, using {sorted(_COLUMN_NAMES)}."
        )
    units = {name: unit for name, unit in line.entries if name is not None}
    for position, (name, unit) in enumerate(line.entries):
        if name in (None, "w") and unit:
            if len(line.entries) != len(names):
                raise UVTableError(
                    f"read_uvtable: {file.name}'s column line states the unit {unit!r} for a "
                    f"column this reader cannot identify; correct the header line."
                )
            units[names[position]] = unit
    return units


def _header_quantity(file: Path, kind: str, bracketed: str | None, rest: str) -> float:
    """A header's wavelength or frequency statement as a wavelength in metres.

    *rest* is the line from the number on.
    """
    value = _HEADER_VALUE.match(rest)
    number, trailing = value.groups() if value is not None else ("", None)
    if value is None or (bracketed and trailing and trailing != bracketed):
        raise UVTableError(
            f"read_uvtable: {file.name}'s header gives a {kind} of {rest.strip()!r}"
            f"{f' in {bracketed!r}' if bracketed else ''}, which is not one number with one "
            f"unit. Write it as, say, 'frequency = 230 GHz' with nothing after it (a line that "
            f"means something else can be deleted), or pass wavelength=."
        )
    unit = bracketed or trailing
    if unit is None:
        raise UVTableError(
            f"read_uvtable: {file.name}'s header gives a {kind} of {number} with no unit. "
            f"Write it as, say, 'wavelength[m] = ...', or pass wavelength=."
        )
    try:
        quantity = float(number) * u.Unit(unit)
        return float(quantity.to_value(u.m, equivalencies=u.spectral()))
    except (ValueError, u.UnitConversionError) as exc:
        raise UVTableError(
            f"read_uvtable: {file.name}'s header {kind} unit {unit!r} is not a length or a "
            f"frequency. ({exc})"
        ) from exc


def _read_text(file: Path, columns: Sequence[str] | None) -> _Table:
    raw = file.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = _gunzip(file)
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise UVTableError(
            f"read_uvtable: {file.name} is not text, .npz or UVFITS. ({exc})"
        ) from exc

    table = _Table()
    named: _ColumnLine | None = None
    stated: list[float] = []
    rows: list[str] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped[0] not in "#!":
            rows.append(stripped.replace(",", " "))
            continue
        comment = stripped.lstrip("#! \t")
        units_stated = _units_line(comment)
        if units_stated is not None:
            table.units_lines.append((stripped, units_stated))
        for match in _HEADER_SPECTRAL.finditer(comment):
            before = re.split(r"[,;|]", comment[: match.start()])[-1]
            if _HEADER_QUALIFIER.fullmatch(before) is None:
                table.other.append(comment[match.start() - len(before) :].strip())
                continue
            kind, bracketed = match.groups()
            try:
                stated.append(_header_quantity(file, kind, bracketed, comment[match.end() :]))
            except UVTableError as exc:
                table.unread.append(str(exc))
        found = _column_line(comment)
        if found is not None:
            named = found
    if not rows:
        raise UVTableError(f"read_uvtable: {file.name} holds no data rows.")
    if stated:
        if not np.allclose(stated, stated[0], rtol=1e-6, atol=0.0):
            raise UVTableError(
                f"read_uvtable: {file.name}'s header states more than one wavelength "
                f"({stated} m); give a per-row wavelength or freq column instead."
            )
        table.header_wavelength = stated[0]
    try:
        values = np.loadtxt(rows, dtype=np.float64, ndmin=2, comments="#")
    except ValueError as exc:
        raise UVTableError(
            f"read_uvtable: {file.name}'s data rows are not a numeric table ({exc}). Header "
            f"lines must start with '#'."
        ) from exc
    n_columns = values.shape[1]

    if columns is not None:
        unknown = [name for name in columns if name.lower() not in _COLUMN_NAMES]
        if unknown:
            raise UVTableError(
                f"read_uvtable: columns= names {unknown}; the names are {sorted(_COLUMN_NAMES)}."
            )
        names = [
            str(name) for name, _ in _resolve_w([(_COLUMN_NAMES[c.lower()], None) for c in columns])
        ]
        if len(names) != n_columns:
            raise UVTableError(
                f"read_uvtable: columns= names {len(names)} columns but {file.name} has "
                f"{n_columns}."
            )
    elif named is not None and named.unknown:
        _header_units(file, named, columns, [])  # refuses, naming what it could not read
        raise AssertionError("unreachable")
    elif named is not None and len(named.entries) == n_columns:
        names = [str(name) for name, _ in named.entries]
    elif named is None and n_columns == len(DEFAULT_COLUMNS):
        names = list(DEFAULT_COLUMNS)
    else:
        described = (
            f"its header names {len(named.entries)} columns"
            if named
            else "no comment line names them"
        )
        raise UVTableError(
            f"read_uvtable: {file.name} has {n_columns} columns and {described}. Pass columns=, "
            f"or head the file with a line such as '# u[m] v[m] Re Im weight freq[Hz]'."
        )

    if "w" in names:
        raise UVTableError(
            f"read_uvtable: {file.name} has a column w that does not follow Re and Im, where it "
            f"is usually the third baseline coordinate, and no other column gives the "
            f"uncertainties. If w is the weights, call it 'weight' in columns=; if it is the "
            f"coordinate, add a weight or sigma column."
        )
    real = [name for name in names if name != "skip"]
    repeated = sorted({name for name in real if real.count(name) > 1})
    missing = [name for name in ("u", "v", "re", "im") if name not in real]
    both = "weight" in real and "sigma" in real
    neither = "weight" not in real and "sigma" not in real
    if repeated or missing or both or neither or ("wavelength" in real and "frequency" in real):
        raise UVTableError(
            f"read_uvtable: {file.name}'s columns {names} need each of u, v, re and im once, "
            f"one of weight or sigma, and at most one of wavelength or frequency."
        )
    table.columns = {name: values[:, i] for i, name in enumerate(names) if name != "skip"}
    units = {} if named is None else _header_units(file, named, columns, names)
    if named is not None:
        _column_units(file, table, units)
    for name, bounds in _TEXT_BOUNDS.items():
        if name in table.columns and not units.get(name):
            example = "freq[GHz]" if name == "frequency" else "wavelength[mm]"
            _check_plausible(
                f"{file.name}'s {name} column, which states no unit,",
                table.columns[name],
                bounds,
                f" State the unit in a comment line that names every column, such as "
                f"'# u[m] v[m] Re Im weight {example}'; columns= may be given beside it.",
            )
    return table


def _column_units(file: Path, table: _Table, units: Mapping[str, str | None]) -> None:
    """Apply the units a column line declares to *table*."""
    uv = {units.get(name) for name in ("u", "v")}
    if len(uv) > 1:
        raise UVTableError(
            f"read_uvtable: {file.name}'s header gives u and v different units "
            f"({units.get('u')!r}, {units.get('v')!r})."
        )
    table.uv_unit = uv.pop() or None

    def parse(label: str) -> u.UnitBase:
        try:
            return u.Unit(label)
        except ValueError as exc:
            raise UVTableError(
                f"read_uvtable: {file.name}'s header unit {label!r} is not understood."
            ) from exc

    flux = {units.get(name) for name in ("re", "im")}
    if len(flux) > 1:
        raise UVTableError(f"read_uvtable: {file.name}'s header gives Re and Im different units.")
    label = flux.pop()
    if label:
        table.flux_unit = parse(label)
        if not table.flux_unit.is_equivalent(FLUX_UNIT):
            raise UVTableError(
                f"read_uvtable: {file.name}'s visibilities are in {label!r}, not a flux density."
            )
    for name, column_unit, expected in (
        ("sigma", units.get("sigma"), table.flux_unit),
        ("weight", units.get("weight"), table.flux_unit**-2),
        ("frequency", units.get("frequency"), u.Hz),
        ("wavelength", units.get("wavelength"), u.m),
    ):
        if not column_unit or name not in table.columns:
            continue
        declared = parse(column_unit)
        try:
            if name == "weight":
                # sigma = 1/sqrt(w) is in the visibility's unit, so w is its inverse square.
                table.columns[name] = table.columns[name] * declared.to(expected)
            else:
                table.columns[name] = (table.columns[name] * declared).to_value(expected)
        except u.UnitConversionError as exc:
            raise UVTableError(
                f"read_uvtable: {file.name}'s {name} column is in {column_unit!r}, which is not "
                f"convertible to {expected}."
            ) from exc


def _uv_scale(file: Path, label: str | u.UnitBase) -> tuple[bool, float]:
    """``(in_metres, factor)``: what multiplies ``u`` to give wavelengths, or metres."""
    text = str(label).strip()
    for spelling in (text, text.lower()):
        if spelling in _WAVELENGTH_UNITS:
            return False, _WAVELENGTH_UNITS[spelling]
    try:
        return True, float(u.Unit(label).to(u.m))
    except (ValueError, u.UnitConversionError) as exc:
        raise UVTableError(
            f"read_uvtable: {file.name}: {text!r} is not a unit of u and v this reader knows. "
            f"Use 'lambda', 'klambda', 'Mlambda' or a length such as 'm'."
        ) from exc


def _wavelengths(file: Path, table: _Table, wavelength: u.Quantity | None) -> np.ndarray:
    """One wavelength in metres per row, from the column, the header or the argument."""
    n = table.columns["u"].size
    per_row: np.ndarray | None = None
    if "wavelength" in table.columns:
        per_row = table.columns["wavelength"]
    elif "frequency" in table.columns:
        with np.errstate(divide="ignore", invalid="ignore"):
            per_row = _C / table.columns["frequency"]

    single = table.header_wavelength
    if table.unread:
        if wavelength is None:
            raise UVTableError(table.unread[0])
        warnings.warn(
            f"ampere.interferometry.read_uvtable: ignoring a header statement in favour of "
            f"wavelength={wavelength}. {table.unread[0]}",
            UserWarning,
            stacklevel=4,
        )
    if wavelength is not None:
        try:
            value = np.asarray(wavelength.to_value(u.m, equivalencies=u.spectral()), dtype=float)
        except (AttributeError, u.UnitConversionError) as exc:
            raise UVTableError(
                f"read_uvtable: wavelength= must be a Quantity of length or frequency, got "
                f"{wavelength!r}."
            ) from exc
        if value.ndim != 0:
            raise UVTableError("read_uvtable: wavelength= is one value for the whole table.")
        if single is not None and not np.isclose(single, value, rtol=1e-6, atol=0.0):
            raise UVTableError(
                f"read_uvtable: wavelength= is {float(value)} m but {file.name}'s header says "
                f"{single} m."
            )
        single = float(value)
    if per_row is not None:
        if single is not None and not np.allclose(per_row, single, rtol=1e-6, atol=0.0):
            raise UVTableError(
                f"read_uvtable: {file.name} has a per-row spectral column that disagrees with "
                f"the single wavelength given ({single} m)."
            )
        return per_row
    if single is None:
        other = f" ({table.other[0]!r} is not taken for it)" if table.other else ""
        raise UVTableError(
            f"read_uvtable: {file.name} states no observing wavelength{other}. Pass wavelength= "
            f"(a Quantity of length or frequency) or head the file with 'wavelength[m] = ...'."
        )
    return np.full(n, single)


def _from_table(
    file: Path,
    table: _Table,
    *,
    uv_unit: str | u.UnitBase | None,
    wavelength: u.Quantity | None,
    sign: _Sign,
) -> VisibilitySet:
    stated = None if table.uv_unit is None else _uv_scale(file, table.uv_unit)
    asked = None if uv_unit is None else _uv_scale(file, uv_unit)
    if stated is not None and asked is not None and stated != asked:
        raise UVTableError(
            f"read_uvtable: uv_unit={str(uv_unit)!r} contradicts {file.name}'s header, which "
            f"says {table.uv_unit!r}."
        )
    scale = asked or stated
    _warn_units(file, table, scale)
    if scale is None:
        raise UVTableError(
            f"read_uvtable: {file.name} does not say what units u and v are in, and frank "
            f"(wavelengths) and galario (often metres) differ. Pass uv_unit='lambda' or "
            f"uv_unit='m'."
        )
    waves = _wavelengths(file, table, wavelength)
    in_metres, factor = scale
    if table.long_wavelength is not None and wavelength is None:
        _warn_long_wavelength(file, table.long_wavelength, in_metres=in_metres)
    ucoord = table.columns["u"] * factor
    vcoord = table.columns["v"] * factor
    if in_metres:
        with np.errstate(divide="ignore", invalid="ignore"):
            ucoord, vcoord = ucoord / waves, vcoord / waves
    to_jansky = table.flux_unit.to(FLUX_UNIT)
    vis = (table.columns["re"] + 1j * table.columns["im"]) * to_jansky
    if "sigma" in table.columns:
        sigma = table.columns["sigma"] * to_jansky
        with np.errstate(divide="ignore", over="ignore"):
            # A sigma of zero or less flags, as a weight of zero or less does.
            weight = np.where(sigma <= 0, -1.0, 1.0 / np.square(sigma))
    else:
        weight = table.columns["weight"] / to_jansky**2
    _, channel = np.unique(waves, return_inverse=True)
    return _container(
        file,
        ucoord,
        vcoord,
        waves,
        vis,
        weight,
        sign=sign,
        extra={"channel": channel},
        meta={"format": "npz" if file.suffix.lower() == ".npz" else "text"},
    )


def _container(
    file: Path,
    ucoord: np.ndarray,
    vcoord: np.ndarray,
    waves: np.ndarray,
    vis: np.ndarray,
    weight: np.ndarray,
    *,
    sign: _Sign,
    extra: Mapping[str, np.ndarray],
    meta: Mapping[str, Any],
    auto: np.ndarray | None = None,
) -> VisibilitySet:
    """Mask what is not data, turn weights into sigmas and build the container."""
    if not (np.isfinite(waves).all() and (waves > 0).all()):
        raise UVTableError(
            f"read_uvtable: {file.name} has a wavelength or frequency that is not finite and "
            f"positive."
        )
    # An autocorrelation is a total power, not a visibility; each sample is counted once.
    auto = np.zeros(weight.shape, dtype=bool) if auto is None else auto
    flagged = ~auto & (weight <= 0)
    nonfinite = ~auto & ~flagged & ~(np.isfinite(vis) & ~np.isnan(weight))
    infinite = ~auto & ~flagged & ~nonfinite & np.isinf(weight)
    mask = auto | flagged | nonfinite | infinite
    unplaced = ~(np.isfinite(ucoord) & np.isfinite(vcoord))
    if (unplaced & ~mask).any():
        raise UVTableError(f"read_uvtable: {file.name} has a u or v that is not finite.")
    ucoord, vcoord = np.where(unplaced, 0.0, ucoord), np.where(unplaced, 0.0, vcoord)
    sigma = np.ones_like(weight)
    sigma[~mask] = 1.0 / np.sqrt(weight[~mask])
    values = np.where(mask, 0.0, vis)
    if sign.conjugated:
        values = np.conj(values)
    return VisibilitySet(
        ucoord,
        vcoord,
        (waves * u.m).to(SPECTRAL_UNIT),
        values,
        unit=FLUX_UNIT,
        uncertainty=sigma,
        mask=mask,
        extra_coords=dict(extra),
        meta={
            "file": file.name,
            **meta,
            "observable": "complex_visibility",
            "conjugated": sign.conjugated,
            "conjugate_stated": sign.source in ("convention", "conjugate"),
            "convention": sign.convention,
            "convention_source": sign.source,
            "n_flagged": int(flagged.sum()),
            "n_nonfinite": int(nonfinite.sum()),
            "n_nonpositive_error": int(infinite.sum()),
            "n_autocorrelation": int(auto.sum()),
        },
    )


# ---------------------------------------------------------------------------
# UVFITS
# ---------------------------------------------------------------------------


def _number(header: fits.Header, card: str, default: float) -> float:
    """*card* as a float; a checker cannot see that a header's ``get`` honours its default."""
    return float(cast("float", header.get(card, default)))


def _axis_values(header: fits.Header, number: int) -> np.ndarray:
    """The world coordinates of FITS axis *number*."""
    pixels = np.arange(header[f"NAXIS{number}"]) + 1.0
    crval = _number(header, f"CRVAL{number}", 0.0)
    crpix = _number(header, f"CRPIX{number}", 1.0)
    cdelt = _number(header, f"CDELT{number}", 1.0)
    return crval + (pixels - crpix) * cdelt


def _parameter(data: Any, prefix: str) -> np.ndarray | None:
    """The random parameter whose name starts with *prefix* (``UU``, ``UU---SIN``), if any."""
    for name in data.parnames:
        if name.upper() == prefix or name.upper().startswith(prefix + "-"):
            return np.asarray(data.par(name), dtype=np.float64)
    return None


#: The units of a UVFITS frequency, in any case (``HZ``; ``mHz`` can only mean mega).
_HERTZ = {"": 1.0, "hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9, "thz": 1e12}


def _to_hertz(file: Path, what: str, unit: Any) -> float:
    """What multiplies frequencies in *unit* to give hertz, which a blank unit means."""
    label = "" if unit is None else str(unit).strip()
    if label.lower() not in _HERTZ:
        raise UVTableError(
            f"read_uvtable: {file.name}'s {what} is in {label!r}, which is not a frequency unit "
            f"this reader knows (Hz, kHz, MHz, GHz or THz). Correct the card, or export the file "
            f"again with frequencies in hertz."
        )
    return _HERTZ[label.lower()]


def _fq_hertz(file: Path, rows: Any, name: str) -> np.ndarray:
    """A frequency column of the ``AIPS FQ`` table, in hertz."""
    scale = _to_hertz(file, f"AIPS FQ column {name}", rows.columns[name].unit)
    return np.asarray(rows[name], dtype=np.float64).reshape(-1) * scale


def _open_uvfits(file: Path) -> fits.HDUList:
    """*file* with every table loaded, or a refusal when it is damaged or cut short.

    Astropy only warns of a file that ends inside a table, and reads what is left.
    """
    with file.open("rb") as handle:
        zipped = handle.read(2) == b"\x1f\x8b"
    content = _gunzip(file) if zipped else None
    length = file.stat().st_size if content is None else len(content)
    hdus: fits.HDUList | None = None
    damage = (OSError, EOFError, ValueError, TypeError, LookupError, fits.VerifyError)
    try:
        with warnings.catch_warnings():
            # Raised when what follows a table is not a header: astropy would drop the rest.
            warnings.filterwarnings("error", "Error validating header", AstropyUserWarning)
            hdus = fits.open(file if content is None else io.BytesIO(content), memmap=False)
            # Reading the headers in turn finds the end of the last one; padding may be missing.
            end = max(hdu.fileinfo()["datLoc"] + hdu.size for hdu in list(hdus))
            if end > length:
                raise OSError(f"it is {length} bytes long and its headers describe {end}")
            for hdu in hdus:
                _ = hdu.data
    except (*damage, AstropyUserWarning) as exc:
        # Only astropy runs above, so these are all its ways of failing on a bad file.
        if hdus is not None:
            hdus.close()
        raise UVTableError(
            f"read_uvtable: {file.name} is a damaged or incomplete FITS file "
            f"({' '.join(str(exc).split())}). Copy or export it again."
        ) from exc
    return hdus


def _read_uvfits(
    file: Path,
    *,
    stokes: str | None,
    convention: str | None,
    conjugate: bool | None,
    padding_copy: str,
) -> VisibilitySet:
    with _open_uvfits(file) as hdus:
        primary = hdus[0]
        if not isinstance(primary, fits.GroupsHDU) or _number(primary.header, "GCOUNT", 0) < 1:
            raise UVTableError(
                f"read_uvtable: {file.name} is a FITS file but not a random-groups UVFITS file. "
                f"FITS-IDI and image files are not read; OIFITS is read_oifits'."
            )
        header = primary.header
        data: Any = primary.data

        cube = np.asarray(data.data, dtype=np.float64)
        n_axes = int(header["NAXIS"])
        # FITS axis k (2..NAXIS) is numpy dimension 1 + NAXIS - k of the group array.
        dims: dict[str, tuple[int, int]] = {}
        for number in range(2, n_axes + 1):
            kind = str(header.get(f"CTYPE{number}", "")).strip().upper()
            dims[kind] = (number, 1 + n_axes - number)
        missing = [kind for kind in ("COMPLEX", "STOKES", "FREQ") if kind not in dims]
        if missing:
            raise UVTableError(f"read_uvtable: {file.name} has no {', '.join(missing)} axis.")
        wanted = [kind for kind in ("IF", "FREQ", "STOKES", "COMPLEX") if kind in dims]
        extra = [k for k, (_, dim) in dims.items() if k not in wanted and cube.shape[dim] != 1]
        if extra:
            raise UVTableError(
                f"read_uvtable: {file.name} has more than one value along {extra}; one pointing "
                f"per file is read."
            )
        order = [0, *(dims[k][1] for k in wanted)]
        rest = [d for d in range(cube.ndim) if d not in order]
        cube = cube.transpose(order + rest).reshape([cube.shape[d] for d in order])
        if "IF" not in dims:
            cube = cube[:, np.newaxis]
        n_groups, n_if, n_freq, _, n_complex = cube.shape
        if n_complex != 3:
            raise UVTableError(
                f"read_uvtable: {file.name}'s COMPLEX axis has {n_complex} elements, not the "
                f"real, imaginary and weight this reader needs."
            )

        in_wavelengths = [n for n in data.parnames if n.upper().startswith(("UU-L", "VV-L"))]
        if in_wavelengths:
            raise UVTableError(
                f"read_uvtable: {file.name} gives u and v as {', '.join(in_wavelengths)}, which "
                f"are wavelengths at the reference frequency and are not read; re-export with "
                f"CASA's exportuvfits, which writes seconds."
            )
        ucoord, vcoord = _parameter(data, "UU"), _parameter(data, "VV")
        if ucoord is None or vcoord is None:
            raise UVTableError(
                f"read_uvtable: {file.name} has no UU and VV parameters (it has "
                f"{list(data.parnames)})."
            )
        sources = _parameter(data, "SOURCE")
        if sources is not None and np.unique(sources).size > 1:
            raise UVTableError(
                f"read_uvtable: {file.name} holds {np.unique(sources).size} sources; split it "
                f"in CASA and export one per file."
            )
        axis = dims["FREQ"][0]
        pixels = np.arange(n_freq) + 1.0 - _number(header, f"CRPIX{axis}", 1.0)
        to_hertz = _to_hertz(file, f"frequency axis (CUNIT{axis})", header.get(f"CUNIT{axis}"))
        cdelt = _number(header, f"CDELT{axis}", 1.0) * to_hertz
        offsets, widths = _if_setup(
            file,
            hdus,
            data,
            n_if,
            cdelt,
            one_channel=not pixels.any(),
            axis_in_hertz=to_hertz == 1.0,
            telescope=str(header.get("TELESCOP", "")).strip(),
        )
        channel_freqs = (
            _number(header, f"CRVAL{axis}", 0.0) * to_hertz
            + offsets[:, np.newaxis]
            + pixels[np.newaxis, :] * widths[:, np.newaxis]
        ).reshape(-1)
        if not (channel_freqs > 0).all():
            raise UVTableError(f"read_uvtable: {file.name} has a non-positive channel frequency.")
        _check_plausible(
            f"{file.name}'s frequency axis",
            channel_freqs,
            _NPZ_BOUNDS["frequency"],
            f" If its CRVAL{axis} is in another unit, say so in a CUNIT{axis} card ('GHz').",
        )

        products = [
            _STOKES.get(round(float(code)), f"code {code:g}")
            for code in _axis_values(header, dims["STOKES"][0])
        ]
        baselines = _parameter(data, "BASELINE")
        # CASA writes these two instead when an antenna number is over 255.
        antenna1, antenna2 = _parameter(data, "ANTENNA1"), _parameter(data, "ANTENNA2")
        pair = None
        if baselines is not None:
            pair = _antenna_numbers(baselines)
        elif antenna1 is not None and antenna2 is not None:
            pair = antenna1.astype(np.int64), antenna2.astype(np.int64)
        own = np.zeros(n_groups, dtype=bool) if pair is None else pair[0] == pair[1]
        sure, ambiguous = _find_padding_copies(cube, ucoord, vcoord, own)
        copies = 0
        if _written_by_casa(header) or convention == "casa":
            copies = _mask_padding_copies(file, cube, sure, ambiguous, padding_copy)
        elif sure:
            warnings.warn(
                f"ampere.interferometry.read_uvtable: {file.name} looks like a CASA export made "
                f"with padwithflags=True, holding {len(sure)} row(s) written twice, but its "
                f"header does not say CASA wrote it and they are read as data. If CASA wrote "
                f"it, pass convention='casa'.",
                UserWarning,
                stacklevel=3,
            )
        by_product = cube.reshape(n_groups, n_if * n_freq, len(products), 3)
        vis, weight, product = _select_stokes(file, by_product, products, stokes)

        n_channels = channel_freqs.size
        coords = {"channel": np.tile(np.arange(n_channels), n_groups)}
        jd = _parameter(data, "DATE")
        if jd is not None:
            fraction = _parameter(data, "_DATE")  # the other spelling of the second half
            if fraction is not None:
                jd = jd + fraction
            coords["mjd"] = np.repeat(jd - 2400000.5, n_channels)
        auto = None
        if pair is not None:
            first, second = pair
            coords["baseline"] = np.repeat(_baseline_labels(hdus, first, second), n_channels)
            auto = np.repeat(first == second, n_channels)

        unit = str(header.get("BUNIT", "JY")).strip()
        casa_header = _written_by_casa(header)
        if unit.upper() == "UNCALIB" and (casa_header or convention == "casa"):
            # What exportuvfits writes when the column it exports names no unit, which is
            # nearly every measurement set, calibrated or not.
            warnings.warn(
                f"ampere.interferometry.read_uvtable: {file.name} has BUNIT = 'UNCALIB', which "
                f"CASA writes for any column that states no unit, calibrated or not. The "
                f"visibilities are read as jansky: make sure that the exported column "
                f"(datacolumn=) was the calibrated one.",
                UserWarning,
                stacklevel=3,
            )
        elif unit.upper() not in ("JY", ""):
            raise UVTableError(
                f"read_uvtable: {file.name} has BUNIT = {unit!r}; calibrated visibilities in Jy "
                f"are read."
                + (
                    " If CASA wrote the file, pass convention='casa'."
                    if unit.upper() == "UNCALIB"
                    else ""
                )
            )
        sign = _resolve_sign(convention, conjugate, casa_header=casa_header)
        if casa_header and not sign.conjugated:
            given = f"{sign.source}={(convention if convention is not None else conjugate)!r}"
            warnings.warn(
                f"ampere: read_uvtable: {given} contradicts the header of {file.name}, whose "
                f"ORIGIN card says that CASA wrote it. The keyword is followed and the "
                f"visibilities are read as they stand, but CASA's sign is the opposite of "
                f"ampere's: unless the file was conjugated after CASA wrote it, an off-centre "
                f"source is fitted at its mirror position. Leave out the keyword, or pass "
                f"convention='casa', to read it in CASA's convention.",
                UserWarning,
                stacklevel=3,
            )
        meta = {
            "format": "uvfits",
            "target": _target(hdus, header, sources),
            "stokes": product,
        }
        if copies:
            meta["n_padding_copy"] = copies * n_freq

    freq_grid = np.tile(channel_freqs, n_groups)
    return _container(
        file,
        np.repeat(ucoord, n_channels) * freq_grid,
        np.repeat(vcoord, n_channels) * freq_grid,
        _C / freq_grid,
        vis.reshape(-1),
        weight.reshape(-1),
        sign=sign,
        extra=coords,
        meta=meta,
        auto=auto,
    )


def _target(hdus: fits.HDUList, header: fits.Header, sources: np.ndarray | None) -> str | None:
    """The source's name: ``OBJECT``, or the ``AIPS SU`` table's in a multi-source file."""
    name = str(header.get("OBJECT", "")).strip()
    if name.upper() in ("", "MULTI") and sources is not None and sources.size:
        for table in (h for h in hdus[1:] if h.name == "AIPS SU"):
            if not {"ID. NO.", "SOURCE"} <= set(table.columns.names):
                continue
            for number, source in zip(table.data["ID. NO."], table.data["SOURCE"], strict=True):
                if int(number) == int(sources[0]):
                    return str(source).partition("\0")[0].strip() or None
    return name or None


def _if_setup(
    file: Path,
    hdus: fits.HDUList,
    data: Any,
    n_if: int,
    cdelt: float,
    *,
    one_channel: bool,
    axis_in_hertz: bool,
    telescope: str,
) -> tuple[np.ndarray, np.ndarray]:
    """The frequency offset and channel width of each IF, from the ``AIPS FQ`` table."""
    selections = _parameter(data, "FREQSEL")
    if selections is not None and np.unique(selections).size > 1:
        raise UVTableError(
            f"read_uvtable: {file.name} holds several frequency setups (FREQSEL). Export one "
            f"spectral window per file (exportuvfits' spw=) or, if they were observed together, "
            f"all of them as IFs (combinespw=True)."
        )
    tables = [h for h in hdus[1:] if h.name == "AIPS FQ"]
    if not tables:
        if n_if > 1:
            raise UVTableError(
                f"read_uvtable: {file.name} has {n_if} IFs and no AIPS FQ table giving their "
                f"frequencies."
            )
        return np.zeros(1), np.full(1, cdelt)
    rows = tables[0].data
    if selections is not None and "FRQSEL" in rows.names:
        rows = rows[np.asarray(rows["FRQSEL"]) == int(selections[0])]
    if len(rows) != 1:
        raise UVTableError(
            f"read_uvtable: {file.name}'s AIPS FQ table has {len(rows)} rows for this data; "
            f"one frequency setup per file is read."
        )
    offsets = _fq_hertz(file, rows, "IF FREQ")
    if not axis_in_hertz:
        for name in ("IF FREQ", "CH WIDTH", "TOTAL BANDWIDTH"):
            if name in rows.names and not rows.columns[name].unit and np.any(rows[name]):
                raise UVTableError(
                    f"read_uvtable: {file.name}'s frequency axis has a CUNIT that is not hertz, "
                    f"and its AIPS FQ column {name} states no unit, so which one it is in cannot "
                    f"be told. Give that column a unit (TUNIT)."
                )
    if offsets.size != n_if:
        raise UVTableError(
            f"read_uvtable: {file.name}'s AIPS FQ table gives {offsets.size} IF frequencies for "
            f"{n_if} IFs."
        )
    if n_if > 1 and (offsets == offsets[0]).all():
        # Windows truly tuned alike look the same as ones whose frequencies were lost.
        raise UVTableError(
            f"read_uvtable: {file.name} (telescope {telescope or 'not stated'}) gives all {n_if} "
            f"IFs the same frequency. CASA's exportuvfits writes that for the IRAM PdBI whatever "
            f"the frequencies were, so they cannot be trusted. Export one spectral window per "
            f"file (spw=)."
        )
    if one_channel:
        # No direction to tell; CASA's SIDEBAND is arbitrary for one channel (ALMA).
        return offsets, np.full(n_if, cdelt)
    return offsets, _if_widths(file, rows, n_if, cdelt)


def _if_widths(file: Path, rows: Any, n_if: int, cdelt: float) -> np.ndarray:
    """The signed channel width of each IF in hertz, or a refusal when its sign is unclear.

    ``CH WIDTH`` is taken with its own sign. That sign must agree with ``SIDEBAND``,
    except that a width equal to the header's ``CDELT`` may be negative with an
    upper sideband (a file whose channels run downwards).
    """
    if "CH WIDTH" not in rows.names:
        return np.full(n_if, cdelt)
    widths = _fq_hertz(file, rows, "CH WIDTH")
    sidebands = (
        np.asarray(rows["SIDEBAND"], dtype=np.float64).reshape(-1)
        if "SIDEBAND" in rows.names
        else np.sign(widths)
    )
    if widths.size != n_if or sidebands.size != n_if:
        raise UVTableError(
            f"read_uvtable: {file.name}'s AIPS FQ table does not give one CH WIDTH and SIDEBAND "
            f"for each of the {n_if} IFs."
        )
    # CH WIDTH is single precision, CDELT double: keep CDELT where they agree.
    same = np.isclose(widths, cdelt, rtol=1e-6, atol=0.0)
    widths = np.where(same, cdelt, widths)
    if "TOTAL BANDWIDTH" in rows.names:
        # CASA gives every IF of a telescope other than ALMA the first one's CH WIDTH.
        total = _fq_hertz(file, rows, "TOTAL BANDWIDTH")
        sidebands = np.where((total < 0) & (widths > 0), -1.0, sidebands)
    lower_but_rising = (sidebands < 0) & (widths > 0)
    unconfirmed = (sidebands > 0) & (widths < 0) & ~same
    if (widths == 0).any() or lower_but_rising.any() or unconfirmed.any():
        raise UVTableError(
            f"read_uvtable: {file.name}'s AIPS FQ table gives CH WIDTH {widths.tolist()} Hz with "
            f"SIDEBAND {sidebands.astype(int).tolist()} (CDELT {cdelt} Hz), from which the "
            f"direction of the channels cannot be told. Re-export with CASA's exportuvfits, one "
            f"spectral window per file."
        )
    return widths


def _select_stokes(
    file: Path, cube: np.ndarray, products: Sequence[str], stokes: str | None
) -> tuple[np.ndarray, np.ndarray, str]:
    """``(visibility, weight, product)`` of *cube* ``(group, channel, product, 3)``."""
    vis = cube[..., 0] + 1j * cube[..., 1]
    weight = cube[..., 2]
    if stokes is None:
        if len(products) > 1:
            raise UVTableError(
                f"read_uvtable: {file.name} holds the polarisation products {list(products)} "
                f"and a container holds one. Pass stokes= one of them, or stokes='I'."
            )
        return vis[..., 0], weight[..., 0], products[0]
    wanted = stokes.upper()
    if wanted in products:
        i = list(products).index(wanted)
        return vis[..., i], weight[..., i], wanted
    if wanted == "I":
        for pair in (("XX", "YY"), ("RR", "LL")):
            if not all(p in products for p in pair):
                continue
            index = [list(products).index(p) for p in pair]
            hands, weights = vis[..., index], weight[..., index]
            good = np.isfinite(hands) & np.isfinite(weights) & (weights > 0)
            kept = np.where(good, weights, 0.0)
            total = kept.sum(axis=-1)
            summed = (np.where(good, hands, 0.0) * kept).sum(axis=-1)
            combined = np.divide(summed, total, out=np.zeros_like(summed), where=total > 0)
            # A sample with no good hand is counted for why its unflagged hands were bad.
            unflagged = ~(weights <= 0)
            broken = unflagged & (~np.isfinite(hands) | np.isnan(weights))
            total = np.where((total == 0) & unflagged.any(axis=-1), np.inf, total)
            total = np.where(~good.any(axis=-1) & broken.any(axis=-1), np.nan, total)
            return combined, total, f"I ({pair[0]}+{pair[1]})"
    raise UVTableError(
        f"read_uvtable: {file.name} holds {list(products)}, from which stokes={stokes!r} cannot "
        f"be had."
    )


def _find_padding_copies(
    cube: np.ndarray, ucoord: np.ndarray, vcoord: np.ndarray, auto: np.ndarray
) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """The ``(group, IF)`` that may hold a row ``padwithflags=True`` writes twice (W8.35).

    *cube* is ``(group, IF, channel, product, 3)``; *auto* marks autocorrelation
    groups. casacore's ``MSFitsOutput`` fills the IFs of a group (a time and
    baseline) from successive measurement-set rows, and checks only that a row's
    window is the IF being filled, not its time or baseline. So when a group lacks
    IF ``k`` and the next group's first row is in window ``k``, that row is written
    into both: the copy takes IF ``k >= 1`` of the earlier group, at its (u, v), and
    is the last IF of that group that is not zero in every value (padding is, weight
    included, and so may the group's own row be). Autocorrelation groups are masked
    anyway and are passed over.

    A block in that place, identical to the next group's, is returned in the first
    list when it can be nothing but a copy, and in the second when it may be data:
    its visibilities are all zero, the two groups share a (u, v) (the fault writes
    the copy at a wrong one), or the same block occurs elsewhere, in any window.

    The last group of a file is not examined: casacore reads past the end of its
    row order there, and what it then writes is undefined and has not been seen.
    """
    n_groups, n_if = cube.shape[:2]
    sure: list[tuple[int, int]] = []
    ambiguous: list[tuple[int, int]] = []
    if n_if < 2:
        return sure, ambiguous
    present = (cube != 0).any(axis=(2, 3, 4))
    counts: Counter[bytes] | None = None

    def key(block: np.ndarray) -> bytes:
        # Adding zero turns -0.0 into 0.0, and every NaN is made the same one.
        values = np.where(np.isnan(block), np.nan, block + 0.0)
        return hashlib.sha1(values.tobytes()).digest()

    for group in range(n_groups - 1):
        windows = np.flatnonzero(present[group])
        if auto[group] or not windows.size or windows[-1] < 1:
            continue
        k = int(windows[-1])
        following = np.flatnonzero(present[group + 1])
        if not following.size or following[0] != k:
            continue
        block = cube[group, k]
        if not (block[..., 2] > 0).any():
            continue  # flagged: masked whichever row it came from
        if not np.array_equal(block, cube[group + 1, k], equal_nan=True):
            continue
        if counts is None:
            counts = Counter(key(b) for b in cube[~auto].reshape(-1, *block.shape))
        expected = 1 if auto[group + 1] else 2
        same_place = ucoord[group] == ucoord[group + 1] and vcoord[group] == vcoord[group + 1]
        doubtful = same_place or counts[key(block)] != expected or not block[..., :2].any()
        (ambiguous if doubtful else sure).append((group, k))
    return sure, ambiguous


def _mask_padding_copies(
    file: Path,
    cube: np.ndarray,
    sure: list[tuple[int, int]],
    ambiguous: list[tuple[int, int]],
    padding_copy: str,
) -> int:
    """Turn the copies (see :func:`_find_padding_copies`) into padding; how many."""
    if ambiguous and padding_copy == "refuse":
        group, k = ambiguous[0]
        raise UVTableError(
            f"read_uvtable: {file.name} has {len(ambiguous)} row(s) (first: group {group}, IF "
            f"{k + 1}) in the place where CASA's exportuvfits(padwithflags=True) writes a row "
            f"twice, whose values cannot show whether they are that copy or data. Export one "
            f"spectral window per file (exportuvfits' spw=) and read them separately, or "
            f"decide here: padding_copy='keep' reads them as data, padding_copy='mask' masks "
            f"them."
        )
    chosen = ambiguous if padding_copy == "mask" else []
    for group, k in (*sure, *chosen):
        cube[group, k] = 0.0
    if sure:
        warnings.warn(
            f"ampere.interferometry.read_uvtable: {file.name}: {len(sure)} row(s) are identical "
            f"to the next group's where CASA's exportuvfits(padwithflags=True) writes a row "
            f"twice; the first writing, at another row's (u, v), is masked. Export one spectral "
            f"window per file (spw=) to avoid them.",
            UserWarning,
            stacklevel=4,
        )
    if chosen:
        warnings.warn(
            f"ampere.interferometry.read_uvtable: {file.name}: padding_copy='mask' masks "
            f"{len(chosen)} row(s) that may be copies made by padwithflags=True or may be data.",
            UserWarning,
            stacklevel=4,
        )
    return len(sure) + len(chosen)


def _antenna_numbers(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The two antenna numbers of each AIPS ``BASELINE`` code."""
    # 256*a1 + a2 (+ subarray/100), or 2048*a1 + a2 + 65536 beyond 255 antennas.
    whole = codes.astype(np.int64)
    extended = whole > 65536
    first, second = np.divmod(np.where(extended, whole - 65536, whole), 256)
    wide_first, wide_second = np.divmod(whole - 65536, 2048)
    return np.where(extended, wide_first, first), np.where(extended, wide_second, second)


def _baseline_labels(hdus: fits.HDUList, first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """``"A-B"`` per group from the antenna numbers and the ``AIPS AN`` names.

    CASA writes one table per row of a measurement set's ``OBSERVATION``, all
    alike. An antenna whose name is blank, shared with another, or not the same in
    every table keeps its number.
    """
    named: dict[int, set[str]] = {}
    for table in (h for h in hdus[1:] if h.name == "AIPS AN"):
        for number, name in zip(table.data["NOSTA"], table.data["ANNAME"], strict=True):
            # A NUL ends a FITS string; older CASA versions leave rubbish after it.
            named.setdefault(int(number), set()).add(str(name).partition("\0")[0].strip())
    single = {number: next(iter(found)) for number, found in named.items() if len(found) == 1}
    uses = Counter(single.values())
    names = {number: name for number, name in single.items() if name and uses[name] == 1}
    return np.array(
        [
            f"{names.get(a, a)}-{names.get(b, b)}"
            for a, b in zip(first.tolist(), second.tolist(), strict=True)
        ]
    )
