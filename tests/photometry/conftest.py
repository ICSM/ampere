"""The photometry suite never touches the network or the user's cache.

Nothing here runs at import. A test marked ``svo_live`` may reach the SVO, and
only when ``AMPERE_NETWORK_TESTS=1``; it is skipped otherwise. Every other test
fails if it opens a URL.

Most tests read small invented filters and an invented VizieR table, written
here in the services' own layouts, so they run everywhere. The few that check
the services' real replies ask for the ``service`` or ``vizier_reply`` fixture, which
skips unless a developer has fetched the files (``tests/data/README.md`` says how).
"""

from __future__ import annotations

import csv
import os
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
import pytest
from astropy.table import Table

from ampere.photometry import FilterLibrary, library

DATA = Path(__file__).resolve().parents[1] / "data"
FETCHED = DATA / "svo"
VIZIER = DATA / "hd105_vizier_sed.vot"

#: Centres, micron, of the synthetic filters the tests rely on; the rest are arbitrary.
CENTRES = {
    "2MASS/2MASS.J": 1.24,
    "2MASS/2MASS.H": 1.65,
    "2MASS/2MASS.Ks": 2.16,
    "WISE/WISE.W1": 3.4,
    "WISE/WISE.W2": 4.6,
    "WISE/WISE.W3": 12.0,
    "WISE/WISE.W4": 22.0,
    "AKARI/IRC.S9W": 9.0,
    "IRAS/IRAS.60mu": 60.0,
}
ENERGY = ("WISE", "AKARI", "IRAS", "APEX", "JCMT")


def real_names() -> list[str]:
    """The SVO filters the tests use: the list's (corrected), 2MASS and WISE."""
    with (DATA / "filters.csv").open(newline="") as handle:
        listed = [row[1] for row in csv.reader(handle) if not row[1].startswith("ALMA/")]
    listed = [name.replace("WFI.FPrism", "WFI.Prism") for name in listed]
    listed = [name.replace("WFI.FGrism", "WFI.Grism") for name in listed]
    listed += [f"2MASS/2MASS.{band}" for band in ("J", "H", "Ks")]
    return listed + [f"WISE/WISE.W{n}" for n in range(1, 5)]


def svo_votable(
    identifier: str | None,
    wavelength: Any,
    transmission: Any,
    *,
    unit: str | None = "Angstrom",
    detector: str | None = "photon",
    params: dict[str, str] | None = None,
) -> bytes:
    """An invented curve, in the layout of the SVO's replies.

    With ``identifier=None`` it carries none of the service's own metadata, as a
    user's VOTable would not; with ``unit=None`` no unit is declared anywhere.
    """
    stated: dict[str, str] = {}
    if identifier is not None:
        stated |= {"filterID": identifier, "Description": f"synthetic {identifier}"}
        if unit is not None:
            stated["WavelengthUnit"] = unit
    if detector is not None:
        stated["DetectorType"] = {"energy": "0", "photon": "1"}[detector]
    stated |= params or {}
    lines = [
        f'    <PARAM name="{key}" value="{value}" datatype="char" arraysize="*"/>'
        for key, value in stated.items()
    ]
    declared = "" if unit is None else f' unit="{unit}"'
    rows = [
        f"          <TR><TD>{x!r}</TD><TD>{y!r}</TD></TR>"
        for x, y in zip(map(float, wavelength), map(float, transmission), strict=True)
    ]
    return "\n".join(
        [
            '<?xml version="1.0"?>',
            '<VOTABLE version="1.1" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">',
            '  <INFO name="QUERY_STATUS" value="OK"/>',
            '  <RESOURCE type="results">',
            '    <TABLE utype="photdm:PhotometryFilter.transmissionCurve.spectrum">',
            *lines,
            f'      <FIELD name="Wavelength" ucd="em.wl"{declared} datatype="double"/>',
            '      <FIELD name="Transmission" ucd="phys.transmission" unit="" datatype="double"/>',
            "      <DATA>",
            "        <TABLEDATA>",
            *rows,
            "        </TABLEDATA>",
            "      </DATA>",
            "    </TABLE>",
            "  </RESOURCE>",
            "</VOTABLE>",
            "",
        ]
    ).encode()


def triangle(name: str, centre: float) -> bytes:
    """A symmetric triangle about *centre* (micron), 10 per cent either side, as a reply.

    Tabulated finely, so that resampling it moves neither pivot; both lie within
    0.3 per cent of the centre.
    """
    detector = "energy" if name.startswith(ENERGY) else "photon"
    offset = np.linspace(-0.1, 0.1, 201)
    return svo_votable(
        name, centre * 1e4 * (1.0 + offset), 1.0 - np.abs(offset) / 0.1, detector=detector
    )


class Reply(NamedTuple):
    """A VizieR table, and what the tests expect to read from it."""

    path: Path
    n_rows: int
    #: The first listed catalogue's W2, and AKARI's S9W, Jy.
    w2: float
    s9w: float


#: ``(_tabname, frequency GHz, flux Jy, uncertainty Jy or "", filter)``; invented fluxes.
VIZIER_ROWS = [
    ("I/239/hip_main", 541430.0, 3.5, "", "Johnson:V"),
    ("II/246/out", 239830.0, 4.0, 0.1, "Johnson:J"),
    ("II/246/out", 183920.0, 3.0, 0.1, "Johnson:H"),
    ("II/246/out", 136890.0, 2.0, 0.05, "Johnson:K"),
    ("II/328/allwise", 241960.0, 4.0, 0.1, "2MASS:J"),
    ("II/328/allwise", 180750.0, 3.0, 0.1, "2MASS:H"),
    ("II/328/allwise", 138550.0, 2.0, 0.05, "2MASS:Ks"),
    ("II/328/allwise", 89490.0, 0.9, 0.02, "WISE:W1"),
    ("II/328/allwise", 65172.0, 0.5, 0.01, "WISE:W2"),
    ("II/328/allwise", 25934.0, 0.1, 0.002, "WISE:W3"),
    ("II/328/allwise", 13571.0, 0.04, 0.001, "WISE:W4"),
    ("II/311/wise", 89490.0, 0.91, 0.02, "WISE:W1"),
    ("II/311/wise", 65172.0, 0.51, 0.01, "WISE:W2"),
    ("II/297/irc", 33310.0, 0.2, 0.01, "AKARI:S9W"),
]


def vizier_votable() -> bytes:
    """An invented reply of VizieR's photometry service, in its column layout."""
    rows = [
        "<TR>" + "".join(f"<TD>{cell}</TD>" for cell in ("1.5", "-41.8", *row)) + "</TR>"
        for row in VIZIER_ROWS
    ]
    return "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>',
            '<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
            '<RESOURCE ID="VizieR_1" name="VizieR">',
            '<TABLE ID="VizieR_0" name="allVizieR">',
            '<FIELD name="_RAJ2000" ucd="pos.eq.ra" datatype="double" unit="deg"/>',
            '<FIELD name="_DEJ2000" ucd="pos.eq.dec" datatype="double" unit="deg"/>',
            '<FIELD name="_tabname" ucd="meta.table" datatype="char" arraysize="32*"/>',
            '<FIELD ID="sed_freq" name="_sed_freq" ucd="em.freq" unit="GHz" datatype="double"/>',
            (
                '<FIELD ID="sed_flux" name="_sed_flux" ucd="phot.flux.density" unit="Jy" '
                'datatype="float"/>'
            ),
            (
                '<FIELD ID="sed_eflux" name="_sed_eflux" ucd="stat.error;phot.flux.density" '
                'unit="Jy" datatype="float"/>'
            ),
            (
                '<FIELD ID="sed_filter" name="_sed_filter" ucd="meta.id;instr.filter" unit="" '
                'datatype="char" arraysize="32*"/>'
            ),
            "<DATA><TABLEDATA>",
            *rows,
            "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>",
            "",
        ]
    ).encode()


@pytest.fixture(scope="session")
def synthetic_cache(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A library cache of invented triangles under the SVO's names. Read only."""
    root = tmp_path_factory.mktemp("synthetic-svo")
    for index, name in enumerate(real_names()):
        path = root / f"{name}.vot"
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(triangle(name, CENTRES.get(name, 0.6 * 1.2**index)))
    return root


@pytest.fixture
def synthetic(synthetic_cache: Path) -> FilterLibrary:
    return FilterLibrary(cache=synthetic_cache, offline=True)


@pytest.fixture
def service_cache() -> Path:
    absent = [name for name in real_names() if not (FETCHED / f"{name}.vot").is_file()]
    if absent:
        pytest.skip(f"needs the SVO's real curves; tests/data/svo lacks {len(absent)} of them")
    return FETCHED


@pytest.fixture
def service(service_cache: Path) -> FilterLibrary:
    return FilterLibrary(cache=service_cache, offline=True)


@pytest.fixture(params=["synthetic", "service"])
def any_cache(request: pytest.FixtureRequest) -> Path:
    """The invented cache, then the SVO's own replies where they are present."""
    return request.getfixturevalue(f"{request.param}_cache")


@pytest.fixture
def any_library(any_cache: Path) -> FilterLibrary:
    return FilterLibrary(cache=any_cache, offline=True)


@pytest.fixture(params=["synthetic", "service"])
def vizier_reply(request: pytest.FixtureRequest, tmp_path: Path) -> Reply:
    """An invented VizieR table, then the service's own for HD 105 where it is present."""
    if request.param == "synthetic":
        path = tmp_path / "vizier.vot"
        path.write_bytes(vizier_votable())
        return Reply(path, len(VIZIER_ROWS), 0.5, 0.2)
    if not VIZIER.is_file():
        pytest.skip(f"needs VizieR's real reply, and tests/data/{VIZIER.name} is absent")
    return Reply(VIZIER, len(Table.read(VIZIER, format="votable")), 0.694, 0.223)


@pytest.fixture(autouse=True)
def isolated(
    request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    if request.node.get_closest_marker("svo_live"):
        if os.environ.get("AMPERE_NETWORK_TESTS") != "1":
            pytest.skip("asks the SVO over the network; set AMPERE_NETWORK_TESTS=1")
        return

    def refuse(url: object, *args: object, **kwargs: object) -> bytes:
        raise AssertionError(f"a test reached for the network: {url}")

    monkeypatch.setattr(library.urllib.request, "urlopen", refuse)
