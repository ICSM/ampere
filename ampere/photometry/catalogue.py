"""The photometry reader: a table of fluxes into ``PhotometricPoints`` (W8.5).

:func:`read_photometry` takes a user's own table (an astropy ``Table``, a CSV file,
a VOTable) or the VOTable of VizieR's photometry service, which
:func:`query_vizier_sed` downloads. Its docstring states the conventions.
"""

from __future__ import annotations

import os
import urllib.parse
import warnings
from collections.abc import Callable, Mapping, Sequence
from io import BytesIO
from pathlib import Path
from typing import Any, NamedTuple

import astropy.units as u
import numpy as np
from astropy.table import Table
from astropy.units.function import FunctionUnitBase

from ampere.core import Censoring, PhotometricPoints

from . import library as _library

__all__ = [
    "VIZIER_FILTERS",
    "CataloguePhotometry",
    "PhotometryError",
    "query_vizier_sed",
    "read_photometry",
]

#: The unit the container's fluxes are given in: the reference models' own.
FLUX_UNIT = u.Jy

#: The column names looked for when the caller names none.
_COLUMNS: dict[str, tuple[str, ...]] = {
    "filters": ("sed_filter", "filter", "filters", "band"),
    "flux": ("sed_flux", "flux"),
    "uncertainty": ("sed_eflux", "uncertainty", "flux_error", "eflux", "error"),
    "upper_limit": ("upper_limit",),
}


#: Column names, in lower case without punctuation, that look like a flag of upper
#: limits. Such a column is not read, since it may hold anything; it is warned about.
_LIMIT_LIKE = frozenset(
    {
        "upperlimit",
        "upperlimits",
        "isupperlimit",
        "upperlim",
        "uplim",
        "ulim",
        "ul",
        "limit",
        "limits",
        "islimit",
        "limitflag",
        "censored",
        "nondetection",
    }
)


def _vizier_filters() -> dict[str, str]:
    table = {f"2MASS:{band}": f"2MASS/2MASS.{band}" for band in ("J", "H", "Ks")}
    table |= {f"WISE:W{n}": f"WISE/WISE.W{n}" for n in range(1, 5)}
    table |= {f"AKARI:{band}": f"AKARI/IRC.{band}" for band in ("S9W", "L18W")}
    table |= {f"IRAS:{band}": f"IRAS/IRAS.{band}mu" for band in (12, 25, 60, 100)}
    table |= {
        f"Spitzer/IRAC:{band}": f"Spitzer/IRAC.I{n}"
        for n, band in enumerate(("3.6", "4.5", "5.8", "8.0"), start=1)
    }
    table |= {f"Spitzer/MIPS:{band}": f"Spitzer/MIPS.{band}mu" for band in (24, 70, 160)}
    table |= {
        "Herschel/PACS:70": "Herschel/Pacs.blue",
        "Herschel/PACS:100": "Herschel/Pacs.green",
        "Herschel/PACS:160": "Herschel/Pacs.red",
        "Herschel/SPIRE:250": "Herschel/SPIRE.PSW",
        "Herschel/SPIRE:350": "Herschel/SPIRE.PMW",
        "Herschel/SPIRE:500": "Herschel/SPIRE.PLW",
        "HIP:BT": "TYCHO/TYCHO.B_MvB",
        "HIP:VT": "TYCHO/TYCHO.V_MvB",
        "TESS/TESS:Red": "TESS/TESS.Red",
        "Cousins:R": "Generic/Cousins.R",
        "Cousins:I": "Generic/Cousins.I",
        "VISTA:J": "Paranal/VISTA.J",
        "VISTA:Ks": "Paranal/VISTA.Ks",
    }
    table |= {f"Johnson:{band}": f"Generic/Johnson.{band}" for band in "UBV"}
    table |= {f"SDSS:{band}": f"SLOAN/SDSS.{band}" for band in "ugriz"}
    table |= {f"GALEX:{band}": f"GALEX/GALEX.{band}" for band in ("FUV", "NUV")}
    table |= {f"MSX:{band}": f"MSX/MSX.{band}" for band in ("A", "B1", "B2", "C", "D", "E")}
    for prefix, bands in (
        ("GAIA/GAIA2", ("G", "Gbp", "Grp")),
        ("GAIA/GAIA3", ("G", "Gbp", "Grp")),
        ("PAN-STARRS/PS1", "grizy"),
        ("SkyMapper/SkyMapper", "uvgriz"),
        ("CTIO/DECam", "grizY"),
    ):
        table |= {f"{prefix}:{band}": f"{prefix}.{band}" for band in bands}
    return table


#: VizieR's filter names and the SVO identifiers they stand for. Only names whose
#: meaning is unambiguous are here (checked, where HD 105's table has the filter,
#: against the frequency VizieR gives it: all within 7 per cent of the SVO's
#: pivot). ``Johnson:J``, ``Gaia:G``, ``HIP:Hp`` or ``:=100um`` are not: say what they are
#: with ``read_photometry(names=...)``.
VIZIER_FILTERS: dict[str, str] = _vizier_filters()


class PhotometryError(ValueError):
    """A table this reader cannot turn into ``PhotometricPoints``, named with the reason."""


class CataloguePhotometry(NamedTuple):
    """What :func:`read_photometry` returns; it unpacks as ``points, censoring``."""

    #: The fluxes, in Jy, one per filter.
    points: PhotometricPoints
    #: The upper limits' declaration, for ``Likelihood(censoring=...)``; ``None`` when
    #: the table flags none.
    censoring: Censoring | None


def read_photometry(
    source: Any,
    *,
    filters: str | None = None,
    flux: str | None = None,
    uncertainty: str | None = None,
    upper_limit: str | None = None,
    unit: Any = None,
    names: Mapping[str, str] | None = None,
    catalogues: Sequence[str] | None = None,
    library: Any = None,
    format: str | None = None,  # noqa: A002 -- astropy's own name for it
) -> CataloguePhotometry:
    """Read a table of broadband fluxes into a :class:`~ampere.core.PhotometricPoints`.

    ::

        points, censoring = read_photometry("HD105_SED.vot")
        step = SyntheticPhotometry.from_library(list(points.filters), grid)
        likelihood = Likelihood(GaussianFamily(), IndependentNoise(), censoring=censoring)
        dataset = Dataset(points, Instrument([step], channel="sed"), likelihood)

    **Columns.** Three are needed: the filter's name, the flux and its
    uncertainty. They are found by name (``sed_filter``, ``sed_flux`` and
    ``sed_eflux`` as VizieR writes them, or ``filter``/``band``, ``flux`` and
    ``uncertainty``/``flux_error``/``eflux``/``error``), and the keywords say which to
    use otherwise. A choice between several is refused, not made.

    **Units.** Taken from the table; *unit* supplies the unit of columns that
    declare none. A column with no unit from either, or whose own unit
    disagrees with *unit*, is refused by name. Fluxes must be flux densities
    per unit frequency, which is what the photometry step averages, and come
    out in **Jy**: magnitudes and ``F_lambda`` are refused, because converting
    them needs a zero point or a wavelength that is yours to choose. So is
    every other logarithmic unit (``mag(AB)``, ``dex(Jy)``).

    **Filters.** Each name is resolved against *library*, as
    :meth:`SyntheticPhotometry.from_library
    <ampere.backends.reference.SyntheticPhotometry.from_library>` resolves it, and
    the points sit at the filters' pivot wavelengths. *names* translates the
    table's names first; a VizieR name (``2MASS:J``) that the library does not hold
    is then translated by :data:`VIZIER_FILTERS`. A name that resolves nowhere is
    refused, with its near matches, and never dropped. Two rows for one filter
    are refused, since a filter is a point's identity.

    **VizieR's table** usually has many rows per filter, the same measurement
    repeated by one catalogue after another. *catalogues* chooses, by the
    ``_tabname`` column: only the catalogues listed are read, and a filter that
    several have is taken from the first listed that has a usable flux and
    uncertainty for it. When that is not the first listed that has the filter, a
    warning names both.

    **Upper limits.** A column of flags (true, or 1, is a limit) named by
    *upper_limit*, or called ``upper_limit``, becomes the returned ``censoring``. The
    flux of a flagged row is the limit as recorded, and its uncertainty is
    still the noise the limit is judged against. The declaration is aligned
    with the points index by index, so build the step in ``points.filters`` order.
    Without such a column, one whose name looks like it (``limit``, ``uplim``,
    ``ulim``, ``ul``, ``censored`` and close variants) is not read but draws a warning.

    **Masks.** A row whose flux or uncertainty is missing, or whose uncertainty
    is not positive, is kept but masked, and a warning names it. This holds for
    a limit too: one recorded without an uncertainty cannot be scored.

    Parameters
    ----------
    source
        An astropy ``Table``, or the path of a CSV file, a VOTable, or anything
        ``Table.read`` reads.
    filters, flux, uncertainty, upper_limit
        The columns to read.
    unit
        The unit of the flux and uncertainty columns, where they declare none.
    names
        ``{name in the table: name in the library}``.
    catalogues
        VizieR catalogue tables, in order of preference (``"II/328/allwise"``).
    library
        As for ``SyntheticPhotometry.from_library``.
    format
        The file's format, passed to ``Table.read``.

    Returns
    -------
    CataloguePhotometry
        ``(points, censoring)``. ``points.meta`` records the file, the names as the
        table had them and the number of masked points.

    Raises
    ------
    FileNotFoundError
        When there is no such file.
    PhotometryError
        When a column, a unit or a flag is missing, ambiguous or unusable, or a
        filter is repeated.
    ampere.photometry.UnknownFilterError
        When a filter name cannot be resolved.
    """
    table, origin = _open(source, format)
    library = _library.open_library(library)
    limit_column = _column(table, origin, "upper_limit", upper_limit, required=False)
    name_column = _column(table, origin, "filters", filters)
    flux_column = _column(table, origin, "flux", flux)
    error_column = _column(table, origin, "uncertainty", uncertainty)
    if limit_column is None and (
        alike := [
            name
            for name in table.colnames
            if "".join(filter(str.isalnum, name.lower())) in _LIMIT_LIKE
        ]
    ):
        warnings.warn(
            f"ampere.photometry.read_photometry: {origin} has column(s) {alike} that look like "
            f"flags of upper limits, but only a column called 'upper_limit' is read as one, so "
            f"every row is taken as a detection. Pass upper_limit={alike[0]!r} if it flags "
            f"limits, or drop the column.",
            UserWarning,
            stacklevel=2,
        )
    n_rows = len(table)
    chosen: list[str] | None = None
    raw = [_text(value) for value in table[name_column]]
    blank = [index for index, name in enumerate(raw) if not name]
    translated = [_translate(name, names, library) for name in raw]
    if catalogues is not None:
        rows = _select(
            table,
            origin,
            catalogues,
            translated,
            lambda part: _usable(
                _fluxes(part, origin, flux_column, unit), _fluxes(part, origin, error_column, unit)
            ),
        )
        table = table[rows]
        raw = [raw[index] for index in rows]
        translated = [translated[index] for index in rows]
        chosen = [_text(value) for value in table["_tabname"]]
        blank = [index for index, name in enumerate(raw) if not name]
    if not raw:
        raise PhotometryError(f"read_photometry: {origin} has no rows to read.")
    if blank:
        raise PhotometryError(f"read_photometry: {origin} has no filter name in row(s) {blank}.")
    repeated = sorted({name for name in translated if translated.count(name) > 1})
    if repeated:
        hint = (
            " Pass catalogues=[...] to choose among the catalogues, in order of preference."
            if catalogues is None and "_tabname" in table.colnames
            else ""
        )
        raise PhotometryError(
            f"read_photometry: {origin} has several rows for the filter(s) {repeated}, and one "
            f"flux per filter is what a PhotometricPoints holds; combine or drop them.{hint}"
        )

    values = _fluxes(table, origin, flux_column, unit)
    errors = _fluxes(table, origin, error_column, unit)
    flags = None if limit_column is None else _flags(table, origin, limit_column)
    curves = _library.resolve_filters(translated, library, stacklevel=2)
    mask = ~_usable(values, errors)
    if mask.any():
        listed = [name for name, hidden in zip(translated, mask, strict=True) if hidden]
        warnings.warn(
            f"ampere.photometry.read_photometry: {origin} has no usable flux or no positive "
            f"uncertainty for {listed}; the point(s) are masked and will not be fitted. Give "
            f"them an uncertainty in the table to use them.",
            UserWarning,
            stacklevel=2,
        )
    meta: dict[str, Any] = {
        "source": origin,
        "names_in_table": raw,
        "n_rows": n_rows,
        "n_masked": int(mask.sum()),
        "n_upper_limits": 0 if flags is None else int(flags.sum()),
    }
    if chosen is not None:
        meta["catalogues"] = chosen
    points = PhotometricPoints(
        translated,
        np.array([_pivot(curve) for curve in curves]) * u.micron,
        np.where(mask, 0.0, values) * FLUX_UNIT,
        uncertainty=np.where(mask, 1.0, errors) * FLUX_UNIT,
        mask=mask if mask.any() else None,
        meta=meta,
    )
    censoring = None if flags is None or not flags.any() else Censoring.upper_limits(flags)
    return CataloguePhotometry(points, censoring)


def query_vizier_sed(
    target: str,
    *,
    radius: Any = 2.0,
    server: str = "vizier.cds.unistra.fr",
    timeout: float = 180.0,
) -> Table:
    """Download the photometry VizieR's catalogues hold around *target*.

    The service behind VizieR's photometry viewer: every flux in every
    catalogue it indexes within *radius*. Pass the table to
    :func:`read_photometry` with ``catalogues=``, after looking at which there are::

        table = query_vizier_sed("HD 105")
        points, censoring = read_photometry(table, catalogues=["II/328/allwise"])

    The service is slow (a minute or more), so keep the table:
    ``table.write("hd105.vot", format="votable")``.

    Parameters
    ----------
    target
        A name or a position, as VizieR takes them.
    radius
        Search radius: arcseconds, or an angular Quantity.
    server
        The VizieR host. The mirrors take the same query, for example
        ``"vizier.cfa.harvard.edu"``.
    timeout
        Seconds to wait.
    """
    arcsec = float(u.Quantity(radius, u.arcsec).value)
    query = urllib.parse.urlencode({"-c": target, "-c.rs": f"{arcsec:g}"})
    try:
        content = _library._download(f"https://{server}/viz-bin/sed?{query}", timeout=timeout)
    except _library._UNREACHABLE as exc:
        raise PhotometryError(
            f"query_vizier_sed: {server} did not answer ({exc}). Try a mirror, for example "
            f"server='vizier.cfa.harvard.edu'."
        ) from exc
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            table = Table.read(BytesIO(content), format="votable")
    except Exception as exc:
        raise PhotometryError(
            f"query_vizier_sed: {server} returned no photometry table for {target!r} ({exc})."
        ) from exc
    return table


# ---------------------------------------------------------------------------
# The pieces
# ---------------------------------------------------------------------------


def _text(value: Any) -> str:
    if value is None or value is np.ma.masked:
        return ""
    return (value.decode() if isinstance(value, bytes) else str(value)).strip()


def _open(source: Any, format: str | None) -> tuple[Table, str]:  # noqa: A002
    if isinstance(source, Table):
        return source, "the table"
    if not isinstance(source, (str, os.PathLike)):
        raise PhotometryError(
            f"read_photometry: expected an astropy Table or a path, got {type(source).__name__}."
        )
    path = Path(source)
    if not path.is_file():
        raise FileNotFoundError(f"read_photometry: no file at {str(path)!r}.")
    if format is None:
        format = {".csv": "ascii.csv", ".vot": "votable", ".xml": "votable"}.get(  # noqa: A001
            path.suffix.lower()
        )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=u.UnitsWarning)
        return Table.read(path, format=format), path.name


def _column(
    table: Table, origin: str, role: str, name: str | None, *, required: bool = True
) -> str | None:
    if name is not None:
        if name not in table.colnames:
            raise PhotometryError(
                f"read_photometry: {origin} has no column {name!r} ({role}=); it has "
                f"{table.colnames}."
            )
        return name
    lowered: dict[str, list[str]] = {}
    for column in table.colnames:
        lowered.setdefault(column.lower(), []).append(column)
    found = [column for known in _COLUMNS[role] for column in lowered.get(known, [])]
    if len(found) > 1:
        raise PhotometryError(
            f"read_photometry: {origin} has several columns that could be the {role}, {found}; "
            f"say which with {role}=."
        )
    if not found and required:
        raise PhotometryError(
            f"read_photometry: {origin} has no {role} column that the reader recognises; it has "
            f"{table.colnames}. Name it with {role}=."
        )
    return found[0] if found else None


def _translate(name: str, names: Mapping[str, str] | None, library: Any) -> str:
    if names is not None and name in names:
        return str(names[name])
    if isinstance(library, _library.FilterLibrary) and name in library:
        return name
    return VIZIER_FILTERS.get(name, name)


def _usable(values: np.ndarray, errors: np.ndarray) -> np.ndarray:
    """Which rows can be fitted: a finite flux and a finite, positive uncertainty."""
    return np.isfinite(values) & np.isfinite(errors) & (np.nan_to_num(errors, nan=0.0) > 0.0)


def _select(
    table: Table,
    origin: str,
    catalogues: Sequence[str],
    translated: Sequence[str],
    usable: Callable[[Table], np.ndarray],
) -> list[int]:
    """The rows of the chosen catalogues; for each filter, the first with a *usable* row.

    Where no listed catalogue has a usable row, the first that has the filter.
    """
    if isinstance(catalogues, str):
        catalogues = [catalogues]
    if "_tabname" not in table.colnames:
        raise PhotometryError(
            f"read_photometry: catalogues= chooses by VizieR's '_tabname' column, and {origin} "
            f"has none; it has {table.colnames}."
        )
    tables = [_text(value) for value in table["_tabname"]]
    absent = [name for name in catalogues if name not in tables]
    if absent:
        raise PhotometryError(
            f"read_photometry: {origin} has no rows from {absent}; it has rows from "
            f"{sorted(set(tables))}."
        )
    order = list(dict.fromkeys(catalogues))
    listed = [index for index, name in enumerate(tables) if name in order]
    good = {
        (tables[i], translated[i])
        for i, ok in zip(listed, usable(table[listed]), strict=True)
        if ok
    }
    held = {(tables[index], translated[index]) for index in listed}
    source: dict[str, str] = {}
    replaced: list[str] = []
    for name in dict.fromkeys(translated[index] for index in listed):
        having = [catalogue for catalogue in order if (catalogue, name) in held]
        source[name] = next((c for c in having if (c, name) in good), having[0])
        if source[name] != having[0]:
            replaced.append(f"{name!r} from {source[name]!r} instead of {having[0]!r}")
    if replaced:
        warnings.warn(
            f"ampere.photometry.read_photometry: {origin} has no usable flux or no positive "
            f"uncertainty for some filters in the first catalogue listed that has them, so a later "
            f"one is used: {'; '.join(replaced)}. Reorder catalogues=, or leave one out, to choose "
            f"otherwise.",
            UserWarning,
            stacklevel=3,
        )
    return [
        index
        for catalogue in order
        for index in listed
        if tables[index] == catalogue and source[translated[index]] == catalogue
    ]


def _fluxes(table: Table, origin: str, column: str | None, unit: Any) -> np.ndarray:
    """A column in Jy, missing entries as NaN."""
    assert column is not None
    declared = table[column].unit
    given = None if unit is None else u.Unit(unit)
    if declared is None and given is None:
        raise PhotometryError(
            f"read_photometry: {origin}'s column {column!r} declares no unit, and the reader does "
            f"not assume one; pass unit= (for example unit='Jy')."
        )
    if declared is not None and given is not None and declared != given:
        raise PhotometryError(
            f"read_photometry: {origin}'s column {column!r} is in {declared} but "
            f"unit={str(unit)!r} was given; unit= is only for columns that declare none."
        )
    chosen = given if declared is None else declared
    assert chosen is not None  # the first refusal above
    # astropy converts mag(AB) or dex(Jy) to Jy, but not by a factor: refuse them first.
    if isinstance(chosen, FunctionUnitBase) or not chosen.is_equivalent(FLUX_UNIT):
        raise PhotometryError(
            f"read_photometry: {origin}'s column {column!r} is in {chosen}, which is not a flux "
            f"density per unit frequency (Jy, mJy, erg/s/cm2/Hz, ...). Convert magnitudes and "
            f"F_lambda before reading: that needs a zero point or a wavelength of your choosing."
        )
    factor = (1.0 * chosen).to_value(FLUX_UNIT)
    try:
        values = np.ma.filled(np.ma.asarray(table[column]).astype(float), np.nan)
    except (TypeError, ValueError) as exc:
        raise PhotometryError(
            f"read_photometry: {origin}'s column {column!r} holds entries that are not numbers "
            f"({exc}). Flag an upper limit in a column of its own, not in the flux."
        ) from exc
    return np.asarray(values, dtype=float) * factor


def _flags(table: Table, origin: str, column: str) -> np.ndarray:
    meanings = {"true": True, "1": True, "1.0": True, "false": False, "0": False, "0.0": False}
    flags = [meanings.get(_text(value).lower()) for value in table[column]]
    if None in flags:
        bad = sorted(
            {_text(v) for v, flag in zip(table[column], flags, strict=True) if flag is None}
        )
        raise PhotometryError(
            f"read_photometry: {origin}'s column {column!r} flags upper limits with {bad}; the "
            f"reader takes true/false or 1/0 on every row."
        )
    return np.array(flags, dtype=bool)


def _pivot(curve: _library.Filter) -> float:
    """The point's coordinate; where the convention is undeclared, the photon counter's.

    Only a plotting position: the step refuses such a filter until it is told
    its detector, and its own pivots replace these when the problem is composed.
    """
    if curve.detector is None and isinstance(curve, _library.TabulatedFilter):
        return _library.pivot_wavelength(*curve._curve(), "photon")
    return curve.pivot
