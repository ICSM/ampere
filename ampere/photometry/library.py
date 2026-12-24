"""Filters and the library that holds them (W8.5).

Synthetic photometry needs a transmission curve and a detector convention for
each filter. This module supplies both, from four sources, through one object,
the :class:`FilterLibrary`, in which they all resolve by name:

* the **SVO Filter Profile Service** (Rodrigo et al. 2012, 2020, 2024), by the
  service's own identifier (``"2MASS/2MASS.J"``), fetched on first use and kept
  in a local cache as the VOTable the service returned;
* **filters defined by their edges**, :class:`TopHat` and :func:`from_windows`:
  a (sub)millimetre receiver band or a set of spectral windows, with a built-in
  table of the ALMA bands (:data:`ALMA_BANDS`; ALMA is not on the SVO);
* **a curve of your own**, :meth:`FilterLibrary.add`;
* **an existing pyphot HDF5 library**, :meth:`FilterLibrary.from_pyphot`, which is
  how a ``.hd5`` built for the legacy API, or ampere's own bundled one, is read.

A curve is stored **as tabulated**, in the unit it came in, and interpolated
only when a step is built from it. The detector convention is never guessed: a
source that does not declare one is refused until the caller does.

No dependency is added: the service is reached with the standard library, its
VOTables are read by astropy, and the HDF5 files by h5py.
"""

from __future__ import annotations

import csv
import difflib
import http.client
import json
import os
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import warnings
from collections.abc import Iterable, Iterator, Mapping, Sequence
from io import BytesIO
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.io import votable
from astropy.table import Table

from ampere.backends.reference import DETECTORS, bundled_filter_library

__all__ = [
    "ALMA_BANDS",
    "Filter",
    "FilterError",
    "FilterLibrary",
    "TabulatedFilter",
    "TopHat",
    "UnknownFilterError",
    "WindowFilter",
    "default_cache",
    "from_windows",
    "pivot_wavelength",
]

MICRON = u.micron

#: The SVO Filter Profile Service's query address (VOTable out).
SVO_URL = "https://svo2.cab.inta-csic.es/theory/fps/fps.php"

#: ALMA's receiver bands, GHz: the frequency ranges of Table 4.1 of the ALMA
#: Cycle 13 Technical Handbook (Doc 13.3, version 1.0, 2026-03-01), the maximum
#: available at the extremes of the IF passband. A continuum observation covers
#: only its own spectral windows: describe those with :func:`from_windows`.
ALMA_BANDS: dict[str, tuple[float, float]] = {
    "ALMA/ALMA.B1": (35.0, 50.0),
    "ALMA/ALMA.B2": (67.0, 116.0),
    "ALMA/ALMA.B3": (84.0, 116.0),
    "ALMA/ALMA.B4": (125.0, 163.0),
    "ALMA/ALMA.B5": (158.0, 211.0),
    "ALMA/ALMA.B6": (211.0, 275.0),
    "ALMA/ALMA.B7": (275.0, 373.0),
    "ALMA/ALMA.B8": (385.0, 500.0),
    "ALMA/ALMA.B9": (602.0, 720.0),
    "ALMA/ALMA.B10": (787.0, 950.0),
}

#: The other built-in top-hats, GHz: ATCA's 9 mm band as HD 105's catalogue used
#: it, and LABOCA as 345 GHz with a 60 GHz width (Siringo et al. 2009, A&A 497,
#: 945). LABOCA's *measured* curve is the SVO's ``APEX/LABOCA.345GHz``.
OTHER_BANDS: dict[str, tuple[float, float]] = {
    "ATCA/ATCA.9mm": (30.0, 38.0),
    "APEX/LABOCA.870": (315.0, 375.0),
}

#: The words a title row of :meth:`FilterLibrary.from_csv` may be made of, ignoring
#: case, with ``_`` and ``-`` read as spaces.
_TITLES = frozenset(
    {
        "name",
        "your name",
        "filter",
        "filter name",
        "filter id",
        "filterid",
        "band",
        "id",
        "identifier",
        "source",
        "svo",
        "svo name",
        "svo id",
        "svo identifier",
    }
)

#: The fraction of a filter's integrated response (INT R d lambda) that may lie outside
#: the wavelength grid before :meth:`Filter.response` warns. Measured curves carry
#: faint wings that a sensible grid may leave out.
CUT_OFF = 0.01

#: Where ampere's own files are, so that a warning points at the caller's line.
_PACKAGE = (str(Path(__file__).resolve().parents[1]) + os.sep,)

_FORMAT = "ampere-filter-library"
_FORMAT_VERSION = 1


class FilterError(ValueError):
    """A filter, or a filter library, that cannot be used, named with the reason."""


class UnknownFilterError(FilterError, KeyError):
    """A filter name no available source knows, with the names it is close to.

    Also a ``KeyError``, which is what an unknown name raised before 1.0.0b3.
    """

    # KeyError's own __str__ shows the repr of the message.
    __str__ = Exception.__str__


# ---------------------------------------------------------------------------
# Filters
# ---------------------------------------------------------------------------


def pivot_wavelength(wavelength: Any, response: Any, detector: str) -> float:
    """The pivot wavelength of a tabulated curve, in *wavelength*'s unit.

    For a photon counter ``sqrt(INT R lambda / INT R / lambda)``; for an energy
    detector ``sqrt(INT R / INT R / lambda**2)``. In each case it is the
    wavelength at which the band's mean ``f_nu`` and mean ``f_lambda``, under that
    detector's weighting, describe the same flux. The SVO and pyphot compute
    theirs the same way (trapezoid rule).
    """
    grid = np.asarray(wavelength, dtype=float)
    curve = np.asarray(response, dtype=float)
    power = 1.0 if _detector(detector, "pivot_wavelength") == "photon" else 0.0
    above = np.trapezoid(curve * grid**power, grid)
    below = np.trapezoid(curve * grid ** (power - 2.0), grid)
    with np.errstate(invalid="ignore", divide="ignore"):
        return float(np.sqrt(above / below))


def _detector(kind: Any, name: str) -> str:
    text = str(kind).strip().lower()
    if text not in DETECTORS:
        raise FilterError(
            f"filter {name!r}: the detector convention must be 'photon' (it counts photons) or "
            f"'energy' (it measures energy), got {kind!r}. The two give different fluxes, so "
            f"there is no default."
        )
    return text


def _spectral_unit(unit: Any, name: str) -> u.UnitBase:
    try:
        parsed = u.Unit(unit)
        (1.0 * parsed).to(MICRON, u.spectral())
    except (ValueError, TypeError) as exc:
        raise FilterError(
            f"filter {name!r}: {unit!r} is not a unit of wavelength (or of frequency or energy). "
            f"({exc})"
        ) from exc
    return parsed


class Filter:
    """One filter: a name, a detector convention and a response.

    Not built directly: use :class:`TabulatedFilter` (or
    :meth:`FilterLibrary.add`), :class:`TopHat` or :func:`from_windows`.

    Attributes
    ----------
    name
        The name the filter resolves by.
    detector
        ``"photon"`` or ``"energy"``; ``None`` only when a file that should have
        said did not, in which case a step built from it must be told.
    meta
        Where the filter came from: ``source``, and for an SVO curve the
        identifier, description, references and published numbers.
    """

    def __init__(
        self, name: str, *, detector: str | None, meta: Mapping[str, Any] | None = None
    ) -> None:
        self.name = str(name).strip()
        if not self.name:
            raise FilterError("a filter needs a name.")
        self.detector = None if detector is None else _detector(detector, self.name)
        self.meta: dict[str, Any] = dict(meta or {})

    def response(self, wavelength: Any) -> np.ndarray:
        """The response sampled on *wavelength* (micron, or a Quantity).

        What lies outside the range of *wavelength* is lost. When that is more
        than one per cent of the integrated response (:data:`CUT_OFF`), a
        warning names the filter and the fraction covered.
        """
        raise NotImplementedError

    def _check_cover(self, grid: np.ndarray, windows: np.ndarray, area: Any) -> None:
        """Warn when *grid* misses too much; *area* integrates the response between limits.

        *windows* are the ``(blue, red)`` ranges the filter is defined on, micron.
        """
        if grid.size < 2:  # a value being looked up, not a grid
            return
        low, high = float(np.min(grid)), float(np.max(grid))
        total = sum(area(blue, red) for blue, red in windows)
        inside = sum(
            area(max(blue, low), min(red, high))
            for blue, red in windows
            if min(red, high) > max(blue, low)
        )
        if inside < (1.0 - CUT_OFF) * total:
            warnings.warn(
                f"ampere.photometry: the wavelength grid ({low:.6g} to {high:.6g} um) covers only "
                f"{100.0 * inside / total:.3g} per cent of the response of filter {self.name!r} "
                f"({windows[0][0]:.6g} to {windows[-1][1]:.6g} um), and its flux is computed from "
                f"that part alone. Extend the model's grid to cover the filter.",
                UserWarning,
                skip_file_prefixes=_PACKAGE,
            )

    @property
    def pivot(self) -> float:
        """The pivot wavelength, micron, from the filter's own definition."""
        raise NotImplementedError

    @property
    def zero_point(self) -> float | None:
        """The zero point the SVO publishes, Jy, in ``meta["mag_sys"]``; else ``None``."""
        value = self.meta.get("zero_point_jy")
        return None if value is None else float(value)

    def _require_detector(self) -> str:
        if self.detector is None:
            raise FilterError(
                f"filter {self.name!r} does not declare its detector convention, and the answer "
                f"depends on it; add it again with detector='photon' or 'energy'."
            )
        return self.detector

    def renamed(self, name: str) -> Filter:
        """The same filter under another *name*."""
        copy = object.__new__(type(self))
        copy.__dict__.update(self.__dict__)
        copy.name = str(name).strip()
        copy.meta = dict(self.meta)
        return copy

    def to_dict(self) -> dict[str, Any]:
        """The filter as JSON-ready values, exactly."""
        return {"name": self.name, "detector": self.detector, "meta": self.meta}

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Filter) and self.to_dict() == other.to_dict()

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return f"<{type(self).__name__} {self.name!r} detector={self.detector!r}>"


class TabulatedFilter(Filter):
    """A filter given as a table of transmission against wavelength.

    The table is kept as given (values, order and unit); it is converted,
    interpolated linearly and taken as zero outside its range when sampled.
    Small negative transmissions, which measured curves carry, are kept in the
    table and count as zero when sampled.

    Parameters
    ----------
    name
        The filter's name.
    wavelength, transmission
        The curve; at least two points, in increasing or decreasing order. The
        transmission need not be normalised.
    unit
        The wavelength's unit (frequency is accepted). Required unless
        *wavelength* is a Quantity.
    detector
        ``"photon"`` or ``"energy"``.
    meta
        Free-form provenance.
    """

    def __init__(
        self,
        name: str,
        wavelength: Any,
        transmission: Any,
        *,
        unit: Any = None,
        detector: str | None,
        meta: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(name, detector=detector, meta=meta)
        if isinstance(wavelength, u.Quantity):
            if unit is not None and u.Unit(unit) != wavelength.unit:
                raise FilterError(
                    f"filter {self.name!r}: the wavelengths are in {wavelength.unit} but "
                    f"unit={str(unit)!r} was given; drop one."
                )
            unit, wavelength = wavelength.unit, wavelength.value
        if unit is None:
            raise FilterError(
                f"filter {self.name!r}: the wavelengths have no unit. Pass unit= (for example "
                f"'um', 'nm' or 'Angstrom'), or a Quantity."
            )
        self.unit = _spectral_unit(unit, self.name)
        self.wavelength = np.array(wavelength, dtype=float)
        self.transmission = np.array(
            transmission.to_value(u.dimensionless_unscaled)
            if isinstance(transmission, u.Quantity)
            else transmission,
            dtype=float,
        )
        if self.wavelength.ndim != 1 or self.wavelength.shape != self.transmission.shape:
            raise FilterError(
                f"filter {self.name!r}: the wavelength and transmission must be two vectors of "
                f"one length, got shapes {self.wavelength.shape} and {self.transmission.shape}."
            )
        if self.wavelength.size < 2:
            raise FilterError(f"filter {self.name!r}: a curve needs at least two points.")
        if not (np.isfinite(self.wavelength).all() and np.isfinite(self.transmission).all()):
            raise FilterError(f"filter {self.name!r}: the curve has non-finite values.")
        if not (self.wavelength > 0.0).all():
            raise FilterError(f"filter {self.name!r}: wavelengths must be positive.")
        steps = np.diff(self.wavelength)
        if not ((steps >= 0.0).all() or (steps <= 0.0).all()):
            raise FilterError(
                f"filter {self.name!r}: the wavelengths are neither increasing nor decreasing; "
                f"sort the table (and check it holds one curve)."
            )
        if not (self.transmission > 0.0).any():
            raise FilterError(f"filter {self.name!r}: the transmission is nowhere positive.")
        self.wavelength.setflags(write=False)
        self.transmission.setflags(write=False)

    def _curve(self) -> tuple[np.ndarray, np.ndarray]:
        """The curve on increasing micron, negatives clipped."""
        grid = (self.wavelength * self.unit).to_value(MICRON, u.spectral())
        curve = np.clip(self.transmission, 0.0, None)
        return (grid, curve) if grid[-1] >= grid[0] else (grid[::-1], curve[::-1])

    def response(self, wavelength: Any) -> np.ndarray:
        grid, curve = self._curve()
        wanted = _micron(wavelength)

        def area(blue: float, red: float) -> float:
            within = (grid > blue) & (grid < red)
            x = np.concatenate([[blue], grid[within], [red]])
            return float(np.trapezoid(np.interp(x, grid, curve), x))

        self._check_cover(wanted, np.array([[grid[0], grid[-1]]]), area)
        return np.interp(wanted, grid, curve, left=0.0, right=0.0)

    @property
    def pivot(self) -> float:
        return pivot_wavelength(*self._curve(), self._require_detector())

    def to_dict(self) -> dict[str, Any]:
        return {
            **super().to_dict(),
            "unit": self.unit.to_string(),
            "wavelength": self.wavelength.tolist(),
            "transmission": self.transmission.tolist(),
        }


class WindowFilter(Filter):
    """A filter that is one inside a set of spectral windows and zero outside.

    Built by :func:`from_windows` and :class:`TopHat`. It is defined by its edges,
    not by a table, so it is sampled exactly on whatever grid a step uses (a
    grid point on an edge is inside).
    """

    def __init__(
        self,
        name: str,
        windows: Any,
        *,
        unit: Any = None,
        detector: str = "energy",
        meta: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(name, detector=detector, meta={"source": "edges", **(meta or {})})
        if isinstance(windows, u.Quantity):
            if unit is not None and u.Unit(unit) != windows.unit:
                raise FilterError(
                    f"filter {self.name!r}: the windows are in {windows.unit} but "
                    f"unit={str(unit)!r} was given; drop one."
                )
            unit, windows = windows.unit, windows.value
        if unit is None:
            raise FilterError(
                f"filter {self.name!r}: the edges have no unit. Pass unit= ('GHz', 'um', ...), "
                f"or Quantities."
            )
        self.unit = _spectral_unit(unit, self.name)
        edges = np.array(windows, dtype=float)
        if edges.ndim != 2 or edges.shape[0] < 1 or edges.shape[1] != 2:
            raise FilterError(
                f"filter {self.name!r}: windows are a list of (start, end) pairs, got an array "
                f"of shape {edges.shape}."
            )
        if not np.isfinite(edges).all() or not (edges > 0.0).all():
            raise FilterError(f"filter {self.name!r}: the edges must be finite and positive.")
        if (edges[:, 0] == edges[:, 1]).any():
            raise FilterError(f"filter {self.name!r}: a window has zero width.")
        self.windows = edges
        self.windows.setflags(write=False)

    def edges(self) -> np.ndarray:
        """The windows as ``(blue, red)`` pairs, micron, sorted, overlaps merged."""
        micron = np.sort((self.windows * self.unit).to_value(MICRON, u.spectral()), axis=1)
        merged: list[list[float]] = []
        for blue, red in micron[np.argsort(micron[:, 0])]:
            if merged and blue <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], float(red))
            else:
                merged.append([float(blue), float(red)])
        return np.array(merged)

    def response(self, wavelength: Any) -> np.ndarray:
        grid = _micron(wavelength)
        inside = np.zeros(grid.shape, dtype=bool)
        for blue, red in self.edges():
            window = (grid >= blue) & (grid <= red)
            if not window.any():
                raise FilterError(
                    f"filter {self.name!r}: no point of the wavelength grid falls in its window "
                    f"{blue:.6g} to {red:.6g} um, so the window would be lost without a word. "
                    f"Refine the grid there, or extend it."
                )
            inside |= window
        self._check_cover(grid, self.edges(), lambda blue, red: red - blue)
        return inside.astype(float)

    @property
    def pivot(self) -> float:
        blue, red = self.edges().T
        if self._require_detector() == "photon":
            ratio = np.sum(red**2 - blue**2) / 2.0 / np.sum(np.log(red / blue))
        else:
            ratio = np.sum(red - blue) / np.sum(1.0 / blue - 1.0 / red)
        return float(np.sqrt(ratio))

    def to_dict(self) -> dict[str, Any]:
        return {
            **super().to_dict(),
            "unit": self.unit.to_string(),
            "windows": self.windows.tolist(),
        }


class TopHat(WindowFilter):
    """A top-hat between two edges.

    ``TopHat("MY.BAND6", 211 * u.GHz, 275 * u.GHz)``: the edges may be given in
    either order, as Quantities of wavelength or frequency, or as numbers with
    *unit* (micron by default).

    Parameters
    ----------
    name
        The filter's name.
    blue, red
        The two edges.
    unit
        The unit of bare numbers.
    detector
        ``"energy"`` (the default: a radiometer or a bolometer) or ``"photon"``.
    """

    def __init__(
        self,
        name: str,
        blue: Any,
        red: Any,
        *,
        unit: Any = "um",
        detector: str = "energy",
        meta: Mapping[str, Any] | None = None,
    ) -> None:
        if isinstance(blue, u.Quantity) != isinstance(red, u.Quantity):
            raise FilterError(
                f"filter {name!r}: give both edges as Quantities, or both as numbers in unit=."
            )
        if isinstance(blue, u.Quantity):
            unit = blue.unit
            red = red.to_value(unit, u.spectral())
            blue = blue.value
        super().__init__(name, [[blue, red]], unit=unit, detector=detector, meta=meta)


def from_windows(
    name: str, windows: Any, *, unit: Any = "GHz", detector: str = "energy"
) -> WindowFilter:
    """A filter covering a set of spectral windows.

    What the legacy ``gen_alma_effective_filter_curve.py`` wrote to a file: one
    inside each ``(start, end)`` window, zero between and outside them, the
    atmosphere ignored. For a continuum flux measured in four basebands::

        from_windows("MY_B6", [[213, 215], [215, 217], [228, 230], [230, 232]])

    Parameters
    ----------
    name
        The filter's name.
    windows
        ``(start, end)`` pairs, in either order; overlaps are merged.
    unit
        The windows' unit, GHz by default; ignored for a Quantity.
    detector
        ``"energy"`` (the default) or ``"photon"``.
    """
    return WindowFilter(
        name,
        windows,
        unit=None if isinstance(windows, u.Quantity) else unit,
        detector=detector,
    )


def _micron(wavelength: Any) -> np.ndarray:
    if isinstance(wavelength, u.Quantity):
        return np.asarray(wavelength.to_value(MICRON, u.spectral()), dtype=float)
    return np.asarray(wavelength, dtype=float)


def _builtins() -> list[Filter]:
    alma = {"source": "ALMA Cycle 13 Technical Handbook, Table 4.1"}
    filters: list[Filter] = [
        TopHat(name, low * u.GHz, high * u.GHz, meta=alma)
        for name, (low, high) in ALMA_BANDS.items()
    ]
    filters += [
        TopHat(name, low * u.GHz, high * u.GHz) for name, (low, high) in OTHER_BANDS.items()
    ]
    return filters


# ---------------------------------------------------------------------------
# Reading curves
# ---------------------------------------------------------------------------


def _parse_votable(content: bytes) -> tuple[Table, dict[str, Any]] | None:
    """The first table of a VOTable and its PARAMs; ``None`` when it holds no table."""
    with warnings.catch_warnings():
        # The service's VOTables declare no datatype for some PARAMs and
        # astropy says so for each; none of it affects the curve.
        warnings.simplefilter("ignore")
        document = votable.parse(BytesIO(content))
        tables = list(document.iter_tables())
        if not tables:
            return None
        params = {param.name: param.value for param in tables[0].params}
        return tables[0].to_table(use_names_over_ids=True), params


def _svo_filter(
    name: str, content: bytes, *, detector: str | None = None, unit: Any = None
) -> Filter | None:
    """A VOTable, the SVO's or a user's, as a filter; ``None`` when it holds no table.

    *detector* overrides the file's. *unit* is for a user's table that declares
    none; only a reply of the service, known by its metadata, is in angstrom.
    """
    parsed = _parse_votable(content)
    if parsed is None:
        return None
    table, params = parsed
    if detector is None:
        code = str(params.get("DetectorType", "")).strip()
        detector = {"0": "energy", "1": "photon"}.get(code)
    service = "filterID" in params or "WavelengthUnit" in params
    meta: dict[str, Any] = {"source": "SVO Filter Profile Service" if service else "user"}
    for key, param in (
        ("svo_id", "filterID"),
        ("description", "Description"),
        ("mag_sys", "MagSys"),
        ("profile_reference", "ProfileReference"),
        ("calibration_reference", "CalibrationReference"),
    ):
        if param in params:
            meta[key] = str(params[param])
    if "ZeroPoint" in params and str(params.get("ZeroPointUnit", "Jy")) == "Jy":
        meta["zero_point_jy"] = float(params["ZeroPoint"])
    if "WavelengthPivot" in params and str(params.get("WavelengthUnit")) == "Angstrom":
        meta["svo_pivot_um"] = float(params["WavelengthPivot"]) * 1e-4
    wavelength, transmission, declared = _curve_columns(name, table)
    if declared is None and service:
        declared = str(params.get("WavelengthUnit", "")).strip() or "Angstrom"
    return TabulatedFilter(
        name,
        wavelength,
        transmission,
        unit=unit if declared is None else declared,
        detector=detector,
        meta=meta,
    )


def _curve_columns(name: str, table: Table) -> tuple[np.ndarray, np.ndarray, Any]:
    """The wavelength and transmission of a table: by name, else its only two columns."""
    lowered = {str(column).strip().lower(): column for column in table.colnames}
    if "wavelength" in lowered and "transmission" in lowered:
        first, second = lowered["wavelength"], lowered["transmission"]
    elif len(table.colnames) == 2:
        first, second = table.colnames
    else:
        raise FilterError(
            f"filter {name!r}: the table has columns {table.colnames}; it needs 'Wavelength' and "
            f"'Transmission' columns, or exactly two."
        )
    return (
        np.ma.filled(np.ma.asarray(table[first], dtype=float), np.nan),
        np.ma.filled(np.ma.asarray(table[second], dtype=float), np.nan),
        table[first].unit,
    )


def _text_curve(name: str, path: Path) -> tuple[np.ndarray, np.ndarray, str | None, str | None]:
    """A two-column text file, with ``makeFilterSet.py``'s two header lines if present."""
    rows: list[list[str]] = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            rows.append(
                [cell.strip() for cell in (line.split(",") if "," in line else line.split())]
            )

    def numeric(row: list[str]) -> bool:
        try:
            [float(cell) for cell in row]
        except ValueError:
            return False
        return True

    header = 0
    while header < len(rows) and not numeric(rows[header]):
        header += 1
    if header > 2 or any(len(row) != 2 for row in rows) or len(rows) - header < 2:
        raise FilterError(
            f"filter {name!r}: {path} is not a two-column curve. Expected at most two header "
            f"lines (the column names, then the wavelength unit and the detector convention) "
            f"and then a wavelength and a transmission on every line."
        )
    unit, detector = rows[1] if header == 2 else (None, None)
    try:
        values = np.array([[float(cell) for cell in row] for row in rows[header:]])
    except ValueError as exc:
        raise FilterError(
            f"filter {name!r}: {path} has a line that is not numbers ({exc})."
        ) from exc
    return values[:, 0], values[:, 1], unit, detector


def _read_hdf(path: Path, wanted: Sequence[str] | None) -> tuple[list[Filter], list[str]]:
    """The *wanted* filters a pyphot HDF5 library holds (all if ``None``), and all its names."""
    import h5py

    def text(value: Any) -> str:
        return value.decode() if isinstance(value, bytes) else str(value)

    with h5py.File(path, "r") as handle:
        group: Any = handle.get("filters")
        if group is None:
            raise FilterError(
                f"{path} is an HDF5 file but has no 'filters' group, so it is not a pyphot library."
            )
        held = [str(name) for name in group]
        filters: list[Filter] = []
        unusable: list[str] = []
        for name in held if wanted is None else [n for n in wanted if n in group]:
            node = group[name]
            rows = node[()]
            # pyphot's own ordering of a table that is not sorted.
            order = np.argsort(rows["WAVELENGTH"])
            declared = node.attrs.get("DETECTOR")
            unit = node.attrs.get("WAVELENGTH_UNIT")
            try:
                item = TabulatedFilter(
                    name,
                    rows["WAVELENGTH"][order],
                    rows["THROUGHPUT"][order],
                    unit=None if unit is None else text(unit),
                    detector=None if declared is None else text(declared),
                    meta={"source": f"pyphot library {path.name}"},
                )
            except FilterError as exc:
                # One bad table in a library of hundreds: name it, keep the rest.
                if wanted is not None:
                    raise
                unusable.append(str(exc))
                continue
            filters.append(item)
    if unusable:
        warnings.warn(
            f"ampere.photometry: {len(unusable)} filter(s) of {path.name} cannot be used and were "
            f"left out: {' '.join(unusable)}",
            UserWarning,
            stacklevel=4,
        )
    return filters, held


# ---------------------------------------------------------------------------
# The network and the cache
# ---------------------------------------------------------------------------


#: What a failed download raises: ``IncompleteRead`` and its kind are not ``OSError``.
_UNREACHABLE = (OSError, http.client.HTTPException)


def default_cache() -> Path:
    """Where fetched curves are kept: ``$XDG_CACHE_HOME/ampere/filters``, or ``~/.cache/...``."""
    root = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(root) / "ampere" / "filters"


def _download(url: str, *, timeout: float = 60.0) -> bytes:
    """The body at *url*. Sends the standard library's own generic client string."""
    with urllib.request.urlopen(url, timeout=timeout) as reply:
        return reply.read()


def _keep(path: Path, content: bytes) -> None:
    """Write a cache file whole or not at all, however many are writing it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    # A directory of its own, not mkstemp's file: that is readable by its owner
    # only, and a cache may be shared.
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".part-") as scratch:
        partial = Path(scratch) / path.name
        partial.write_bytes(content)
        partial.replace(path)


def _svo_parts(name: str) -> tuple[str, str] | None:
    """``(facility, rest)`` of an SVO identifier, or ``None`` when *name* is not one."""
    parts = name.split("/")
    if len(parts) != 2 or any(
        not part or part.startswith(".") or "\\" in part or part != part.strip() for part in parts
    ):
        return None
    return parts[0], parts[1]


def _svo_facility(facility: str) -> list[str]:
    """The identifiers the SVO holds for *facility*; empty when it cannot say."""
    try:
        content = _download(f"{SVO_URL}?{urllib.parse.urlencode({'Facility': facility})}")
        parsed = _parse_votable(content)
        return [] if parsed is None else [str(value) for value in parsed[0]["filterID"]]
    except (*_UNREACHABLE, ValueError, KeyError):
        return []


def _near(name: str, candidates: Iterable[str]) -> list[str]:
    """Up to five *candidates* like *name*, ignoring case; an exact match but for case first."""
    folded: dict[str, list[str]] = {}
    for candidate in candidates:
        folded.setdefault(candidate.casefold(), []).append(candidate)
    close = difflib.get_close_matches(name.casefold(), list(folded), n=5, cutoff=0.6)
    return [original for key in close for original in folded[key]][:5]


# ---------------------------------------------------------------------------
# The library
# ---------------------------------------------------------------------------


class FilterLibrary:
    """A set of filters that resolve by name, whatever their source.

    ::

        library = FilterLibrary()
        library.fetch("2MASS/2MASS.J", "Euclid/NISP.Y")        # from the SVO
        library.add("MY_FILTER", wavelength, transmission,     # your own curve
                    unit="nm", detector="photon")
        library.add(from_windows("MY_B6", [[213, 217], [228, 232]]))
        step = SyntheticPhotometry.from_library(
            ["2MASS/2MASS.J", "MY_FILTER", "MY_B6", "ALMA/ALMA.B7"], grid, library=library)
        library.save("filters.json")                           # reuse and share

    A new library holds the edge-defined bands of :data:`ALMA_BANDS`, ATCA's 9 mm
    band and a LABOCA top-hat. Asking for an SVO identifier it does not hold
    (anything of the form ``Facility/Instrument.Band``) fetches it, through the
    cache; asking for any other name it does not hold is refused, with the
    near matches.

    Parameters
    ----------
    filters
        Filters to start with.
    cache
        The directory fetched curves are kept in (:func:`default_cache` when
        omitted), one VOTable per filter exactly as the SVO returned it. A file
        there that cannot be read is fetched again; a directory that cannot be
        written costs a warning, not the curve.
    offline
        ``True`` never touches the network: only the cache is read.
    """

    def __init__(
        self,
        filters: Iterable[Filter] = (),
        *,
        cache: str | os.PathLike[str] | None = None,
        offline: bool = False,
    ) -> None:
        self.cache = default_cache() if cache is None else Path(cache)
        self.offline = bool(offline)
        self._filters: dict[str, Filter] = {item.name: item for item in _builtins()}
        for item in filters:
            self.add(item)

    # -- the mapping ----------------------------------------------------------

    @property
    def names(self) -> tuple[str, ...]:
        """The names held, in the order they were added."""
        return tuple(self._filters)

    def __contains__(self, name: object) -> bool:
        return name in self._filters

    def __iter__(self) -> Iterator[str]:
        return iter(self._filters)

    def __len__(self) -> int:
        return len(self._filters)

    def __getitem__(self, name: str) -> Filter:
        return self.resolve([name])[0]

    def __eq__(self, other: object) -> bool:
        return isinstance(other, FilterLibrary) and self._filters == other._filters

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return f"<FilterLibrary of {len(self)} filters, cache={str(self.cache)!r}>"

    # -- filling it -----------------------------------------------------------

    def add(
        self,
        name: str | Filter,
        wavelength: Any = None,
        transmission: Any = None,
        *,
        unit: Any = None,
        detector: str | None = None,
        replace: bool = False,
    ) -> Filter:
        """Add one filter, and return it.

        *name* is a :class:`Filter` on its own, or a name followed by a curve in
        one of these forms:

        * two arrays, *wavelength* and *transmission* (*wavelength* may be a
          Quantity);
        * an astropy ``Table`` as *wavelength*, with ``Wavelength`` and
          ``Transmission`` columns or exactly two columns;
        * a path to a VOTable (``.vot``, ``.xml``). The SVO's declare their own
          unit and detector; one of yours may need *unit* and *detector*;
        * a path to a two-column text file, comma- or space-separated. The
          legacy ``makeFilterSet.py`` layout is recognised: a line of column
          names, then a line with the wavelength unit and the detector
          (``um, energy``).

        The curve is stored as tabulated. **The unit and the detector
        convention are required** wherever the source does not state them, and
        are never guessed. A *unit* that contradicts the source's is refused; a
        *detector* given here is used instead of the source's.

        A name already held is refused unless *replace* is true.
        """
        if isinstance(name, Filter):
            if wavelength is not None or transmission is not None or unit or detector:
                raise FilterError("add() takes a Filter alone, or a name and a curve, not both.")
            item = name
        else:
            item = self._from_source(name, wavelength, transmission, unit, detector)
        if item.name in self._filters and not replace:
            raise FilterError(
                f"the library already holds a filter named {item.name!r}; choose another name, "
                f"or pass replace=True to overwrite it."
            )
        self._filters[item.name] = item
        return item

    @staticmethod
    def _from_source(
        name: str, wavelength: Any, transmission: Any, unit: Any, detector: str | None
    ) -> Filter:
        meta: dict[str, Any] = {"source": "user"}
        if wavelength is None:
            raise FilterError(f"filter {name!r}: no curve was given.")
        if isinstance(wavelength, (str, os.PathLike)):
            if transmission is not None:
                raise FilterError(f"filter {name!r}: a file holds both columns; give it alone.")
            path = Path(wavelength)
            if not path.is_file():
                raise FileNotFoundError(f"filter {name!r}: no file at {str(path)!r}.")
            meta["file"] = path.name
            if path.suffix.lower() in {".vot", ".xml", ".votable"}:
                item = _svo_filter(name, path.read_bytes(), detector=detector, unit=unit)
                if not isinstance(item, TabulatedFilter):
                    raise FilterError(f"filter {name!r}: {path} holds no table.")
                item.meta["file"] = path.name
                declared: Any = item.unit
                wavelength, transmission = item.wavelength, item.transmission
                detector, meta = item.detector, item.meta
            else:
                wavelength, transmission, declared, stated = _text_curve(name, path)
                detector = detector if detector is not None else stated
        elif isinstance(wavelength, Table):
            if transmission is not None:
                raise FilterError(f"filter {name!r}: a table holds both columns; give it alone.")
            wavelength, transmission, declared = _curve_columns(name, wavelength)
        else:
            if transmission is None:
                raise FilterError(f"filter {name!r}: the curve has no transmission.")
            declared = None
        if declared is not None:
            if unit is not None and u.Unit(unit) != _spectral_unit(declared, name):
                raise FilterError(
                    f"filter {name!r}: the source gives its wavelengths in {declared} but "
                    f"unit={str(unit)!r} was given; drop one."
                )
            unit = declared
        if detector is None:
            raise FilterError(
                f"filter {name!r}: say what its detector measures, detector='photon' (a CCD, most "
                f"optical and near-infrared filters) or detector='energy' (a bolometer or a "
                f"radiometer). The two give different fluxes, so it is not guessed."
            )
        return TabulatedFilter(
            name, wavelength, transmission, unit=unit, detector=detector, meta=meta
        )

    def fetch(self, *names: str) -> FilterLibrary:
        """Make sure the library holds these SVO filters, fetching what the cache lacks.

        Returns the library, so that ``FilterLibrary().fetch(...)`` reads as one
        expression.
        """
        self.resolve(names)
        return self

    def resolve(self, names: Sequence[str], *, known: Iterable[str] = ()) -> list[Filter]:
        """The filters called *names*, in order; every failure is reported at once.

        A name held is returned; an SVO identifier not held is fetched and
        then held. *known* adds names to look for near matches among.

        Raises
        ------
        UnknownFilterError
            Naming each filter that could not be resolved, why, and the names
            close to it, ignoring case.
        """
        found: dict[str, Filter] = {}
        problems: list[str] = []
        for name in dict.fromkeys(names):
            if name in self._filters:
                found[name] = self._filters[name]
                continue
            item, reason, listed = self._from_svo(name)
            if item is not None:
                found[name] = self._filters[name] = item
                continue
            candidates = dict.fromkeys([*self._filters, *known, *listed])
            candidates.pop(name, None)  # a damaged cache file bears the name itself
            near = _near(name, candidates)
            hint = f"; did you mean {', '.join(repr(n) for n in near)}?" if near else ""
            problems.append(f"{name!r} ({reason}){hint}")
        if problems:
            raise UnknownFilterError(
                "unknown filter(s): "
                + "; ".join(problems)
                + ". Names are case-sensitive. An SVO filter is asked for by its identifier "
                "('2MASS/2MASS.J', from https://svo2.cab.inta-csic.es/theory/fps/); any other "
                "filter must first be added to the library with FilterLibrary.add."
            )
        return [found[name] for name in names]

    def _cached(self) -> list[str]:
        return [
            f"{path.parent.name}/{path.name.removesuffix('.vot')}"
            for path in sorted(self.cache.glob("*/*.vot"))
        ]

    def _from_svo(self, name: str) -> tuple[Filter | None, str, list[str]]:
        """The SVO's *name*, or why not and which names are available."""
        parts = _svo_parts(name)
        if parts is None:
            return None, "not in the library", self._cached()
        path = self.cache / parts[0] / f"{parts[1]}.vot"
        missing = "not in the cache"
        if path.is_file():
            try:
                item = _svo_filter(name, path.read_bytes())
                if item is None:
                    raise FilterError("it holds no curve")
            except Exception as exc:  # empty, half-written, a proxy's HTML: a cache miss
                missing = f"its cache file {str(path)!r} cannot be read: {exc}"
            else:
                # A case-insensitive file system would hand 'STROMGREN.b' to
                # 'STROMGREN.B'; the file says which filter it is.
                if item.meta.get("svo_id") == name:
                    return item, "", []
        if self.offline:
            return None, f"{missing}, and the library is offline", self._cached()
        url = f"{SVO_URL}?{urllib.parse.urlencode({'ID': name}, safe='/')}"
        try:
            content = _download(url)
        except _UNREACHABLE as exc:
            return None, f"{missing}, and the SVO could not be reached: {exc}", self._cached()
        try:
            item = _svo_filter(name, content)
        except FilterError:
            raise
        except Exception as exc:
            return None, f"the SVO's reply could not be read: {exc}", self._cached()
        if item is None or item.meta.get("svo_id") != name:
            return None, "not on the SVO", _svo_facility(parts[0]) or self._cached()
        try:
            _keep(path, content)
        except OSError as exc:
            warnings.warn(
                f"ampere.photometry: the filter cache {str(self.cache)!r} cannot be written "
                f"({exc.strerror or exc}), so fetched curves are used but not kept, and will be "
                f"fetched again next time. Pass FilterLibrary(cache=...) a directory you can "
                f"write, or keep them with FilterLibrary.save.",
                UserWarning,
                skip_file_prefixes=_PACKAGE,
            )
        return item, "", []

    # -- whole libraries ------------------------------------------------------

    @classmethod
    def from_csv(
        cls,
        path: str | os.PathLike[str],
        *,
        cache: str | os.PathLike[str] | None = None,
        offline: bool = False,
        missing: str = "refuse",
    ) -> FilterLibrary:
        """Build a library from a two-column list: your name, the source's name.

        The legacy ``makeFilterSet.py`` input: each line is the name the filter
        is to have in the library and where to find it, for example
        ``IRAC45, Spitzer/IRAC.I2``. The second column is, in this order, a curve
        file beside the list (``<name>.csv`` in the two-header-line layout of
        :meth:`add`, or a file name), a built-in band (``ALMA/ALMA.B6``), or an
        SVO identifier. Blank lines and lines starting with ``#`` are skipped. So
        is a first line of column titles, but only when both entries are among
        ``name``, ``your name``, ``filter``, ``filter name``, ``filter id``, ``filterID``,
        ``band``, ``id``, ``identifier``, ``source``, ``svo``, ``svo name``, ``svo id`` and
        ``svo identifier`` (ignoring case; ``_`` and ``-`` count as spaces). Any other
        first line is a filter like the rest; start your own titles with ``#``.

        Parameters
        ----------
        path
            The list.
        cache, offline
            As for the constructor.
        missing
            ``"refuse"`` (the default) raises when any row cannot be resolved,
            naming them all; ``"warn"`` leaves those out with a warning.
        """
        if missing not in ("refuse", "warn"):
            raise FilterError(f"from_csv's missing must be 'refuse' or 'warn', got {missing!r}.")
        file = Path(path)
        with file.open(encoding="utf-8-sig", newline="") as handle:
            rows = [
                [cell.strip() for cell in row]
                for row in csv.reader(handle)
                if any(cell.strip() for cell in row) and not row[0].lstrip().startswith("#")
            ]
        if any(len(row) != 2 or not all(row) for row in rows):
            bad = next(row for row in rows if len(row) != 2 or not all(row))
            raise FilterError(f"{file}: every line needs two entries (name, source); got {bad}.")

        def curve_file(source: str) -> Path | None:
            for candidate in (file.parent / f"{source}.csv", file.parent / source):
                if candidate.is_file():
                    return candidate
            return None

        def title(cell: str) -> bool:
            return " ".join(cell.casefold().replace("_", " ").replace("-", " ").split()) in _TITLES

        if rows and all(map(title, rows[0])) and curve_file(rows[0][1]) is None:
            rows = rows[1:]
        names = [row[0] for row in rows]
        repeated = sorted({name for name in names if names.count(name) > 1})
        if repeated:
            raise FilterError(f"{file}: the names {repeated} are given more than once.")
        library = cls(cache=cache, offline=offline)
        source_library = cls(cache=cache, offline=offline)
        problems: list[str] = []
        for name, source in rows:
            local = curve_file(source)
            try:
                if local is not None:
                    item = cls._from_source(name, local, None, None, None)
                else:
                    item = source_library[source].renamed(name)
            except UnknownFilterError as exc:
                reason = str(exc).removeprefix("unknown filter(s): ").split(". Names are")[0]
                problems.append(f"{name}: {reason}")
                continue
            library.add(item, replace=True)
        if problems:
            text = f"{file}: {len(problems)} of {len(rows)} filters not found. " + " | ".join(
                problems
            )
            if missing == "refuse":
                raise UnknownFilterError(
                    f"{text}. Correct the list, or pass missing='warn' to leave them out."
                )
            warnings.warn(
                f"ampere.photometry.FilterLibrary.from_csv: {text}. They were left out.",
                UserWarning,
                stacklevel=2,
            )
        return library

    @classmethod
    def from_pyphot(
        cls,
        source: Any = None,
        names: Sequence[str] | None = None,
        *,
        cache: str | os.PathLike[str] | None = None,
        offline: bool = False,
    ) -> FilterLibrary:
        """Import a pyphot HDF5 library, whole or by name.

        Parameters
        ----------
        source
            The ``.hd5`` file (one built with the legacy ``makeFilterSet.py``, say),
            or a library already opened with pyphot. By default the
            898-filter ``ampere_allfilters.hd5`` that ampere bundles for now.
            Reading a file does not need pyphot.
        names
            The filters to import; all of them when omitted.
        cache, offline
            As for the constructor.
        """
        library = cls(cache=cache, offline=offline)
        filters, held = _import_pyphot(_bundle() if source is None else source, names)
        for item in filters:
            library.add(item, replace=True)
        if names is not None and (absent := [name for name in names if name not in held]):
            problems = []
            for name in absent:
                near = _near(name, held)
                problems.append(
                    f"{name!r}" + (f" (did you mean {', '.join(map(repr, near))}?)" if near else "")
                )
            raise UnknownFilterError(f"the pyphot library has no filter(s) {'; '.join(problems)}.")
        return library

    # -- saving ---------------------------------------------------------------

    def save(self, path: str | os.PathLike[str]) -> Path:
        """Write every filter held to one JSON file, exactly; :meth:`load` reads it back."""
        file = Path(path)
        document = {
            "format": _FORMAT,
            "version": _FORMAT_VERSION,
            "filters": [item.to_dict() for item in self._filters.values()],
        }
        file.write_text(json.dumps(document, ensure_ascii=False) + "\n", encoding="utf-8")
        return file

    @classmethod
    def load(
        cls,
        path: str | os.PathLike[str],
        *,
        cache: str | os.PathLike[str] | None = None,
        offline: bool = False,
    ) -> FilterLibrary:
        """The library :meth:`save` wrote: the same filters, and only those."""
        file = Path(path)
        try:
            document = json.loads(file.read_text(encoding="utf-8"))
        except ValueError as exc:
            raise FilterError(f"{file} is not a filter library saved by ampere ({exc}).") from exc
        if not isinstance(document, dict) or document.get("format") != _FORMAT:
            raise FilterError(f"{file} is not a filter library saved by ampere.")
        if document.get("version") != _FORMAT_VERSION:
            raise FilterError(
                f"{file} is a filter library of version {document.get('version')!r}; this ampere "
                f"reads version {_FORMAT_VERSION}."
            )
        library = cls(cache=cache, offline=offline)
        library._filters = {}
        for entry in document["filters"]:
            library.add(_from_dict(entry))
        return library


def _from_dict(entry: Mapping[str, Any]) -> Filter:
    if "windows" in entry:
        item: Filter = WindowFilter(
            entry["name"], entry["windows"], unit=entry["unit"], detector=entry["detector"]
        )
    else:
        item = TabulatedFilter(
            entry["name"],
            entry["wavelength"],
            entry["transmission"],
            unit=entry["unit"],
            detector=entry["detector"],
        )
    item.meta = dict(entry["meta"])
    return item


def _bundle() -> Path:
    path = Path(str(bundled_filter_library()))
    if not path.is_file():
        raise FilterError(
            "this installation of ampere does not carry ampere_allfilters.hd5; pass the path of "
            "a copy, or ask for SVO filters by identifier ('2MASS/2MASS.J')."
        )
    return path


def _import_pyphot(source: Any, names: Sequence[str] | None) -> tuple[list[Filter], list[str]]:
    """The *names* present in a pyphot library (a path or an open one), and all its names."""
    if isinstance(source, (str, os.PathLike)):
        path = Path(source)
        if not path.is_file():
            raise FileNotFoundError(f"no pyphot filter library at {str(path)!r}.")
        import h5py

        if not h5py.is_hdf5(path):
            raise FilterError(f"{path} is not an HDF5 file, so it is not a pyphot library.")
        return _read_hdf(path, names)
    if not hasattr(source, "load_filters") or not hasattr(source, "get_library_content"):
        raise FilterError(
            f"expected a pyphot library or the path of one, got {type(source).__name__}."
        )
    from ampere.backends.reference._pyphot_compat import get_unit

    held = [str(name) for name in source.get_library_content()]
    wanted = held if names is None else [name for name in names if name in held]
    filters: list[Filter] = [
        TabulatedFilter(
            name,
            np.asarray(curve.wavelength.to(get_unit("micron")).value, dtype=float),
            curve.transmit,
            unit="um",
            detector=getattr(curve, "dtype", None),
            meta={"source": "pyphot library"},
        )
        for name, curve in zip(wanted, source.load_filters(wanted, interp=False), strict=True)
    ]
    return filters, held


# ---------------------------------------------------------------------------
# What the steps and the reader call
# ---------------------------------------------------------------------------


def open_library(library: Any) -> Any:
    """*library*, or the :class:`FilterLibrary` it names when it is the path of a saved one."""
    if isinstance(library, (str, os.PathLike)) and Path(library).is_file():
        import h5py

        if not h5py.is_hdf5(library):
            return FilterLibrary.load(library)
    return library


def resolve_filters(
    names: Sequence[str], library: Any = None, *, stacklevel: int = 2
) -> list[Filter]:
    """The filters a step or a reader needs, from whatever *library* is.

    A :class:`FilterLibrary` resolves its own names. A path is a library saved by
    ampere or a pyphot HDF5 file, and an open pyphot library is accepted. With
    none, a fresh :class:`FilterLibrary` is used, and a name it cannot know that
    ampere's bundled ``ampere_allfilters.hd5`` holds is taken from there **with a
    warning**, since that file leaves the package at 1.0.0 or its first release
    candidate (D11).
    """
    library = open_library(library)
    if isinstance(library, FilterLibrary):
        return library.resolve(names)
    if library is not None:
        filters, held = _import_pyphot(library, names)
        opened = FilterLibrary()
        for item in filters:
            opened.add(item, replace=True)
        return opened.resolve(names, known=held)
    fresh = FilterLibrary()
    wanted = [name for name in names if name not in fresh and _svo_parts(name) is None]
    held = []
    bundle = Path(str(bundled_filter_library()))
    if wanted and bundle.is_file():
        filters, held = _read_hdf(bundle, wanted)
        for item in filters:
            fresh.add(item)
        if filters:
            listed = sorted(item.name for item in filters)
            warnings.warn(
                f"ampere.photometry: {listed} came from ampere_allfilters.hd5, the filter library "
                f"bundled with ampere, which leaves the package at 1.0.0 or its first release "
                f"candidate. To keep these curves, save them once with "
                f"FilterLibrary.from_pyphot(names=[...]).save('filters.json') and pass "
                f"library='filters.json'; or use the SVO's identifiers ('2MASS/2MASS.J'), which "
                f"are fetched and cached (the curves may differ slightly).",
                UserWarning,
                stacklevel=stacklevel + 1,
            )
    return fresh.resolve(names, known=held)


def tabulate(
    filters: Sequence[Filter], grid: np.ndarray, detectors: Sequence[str]
) -> tuple[np.ndarray, np.ndarray]:
    """``(response, pivots)`` of *filters* on *grid* (micron), for a photometry step.

    The pivots are those of the curves **as sampled**, so that a step's
    coordinates belong to the numbers it computes with; each uses the filter's
    own convention, or the one in *detectors* for a filter that declares none.
    """
    response = np.vstack([item.response(grid) for item in filters])
    pivots = np.array(
        [
            pivot_wavelength(grid, row, item.detector or kind)
            for item, row, kind in zip(filters, response, detectors, strict=True)
        ]
    )
    return response, pivots
