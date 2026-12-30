"""Write real CASA UVFITS files, and what CASA says is in them, for ``test_uvtable_casa.py``.

This script runs in an environment that has ``casatasks`` and ``casatools`` (not
one of the repository's own, which have neither)::

    python tests/interferometry/casa/generate.py OUTPUT_DIR [CASE ...]

and needs nothing else of the repository. Each case simulates a small
measurement set, exports it with ``exportuvfits``, and stores the truth beside it
as ``.npz``: the main table's own columns read back with the table tool, and the
sky that was simulated. ``manifest.json`` lists the exports, including those CASA
refused. Nothing it writes belongs in git, with one exception: the case ``fixture`` is
the pair of files vendored as ``tests/data/casa_simulated.*``.

``--real NAME=PATH`` exports an existing measurement set the same way.

Setting up CASA (December 2026: 6.7.6 on Python 3.12)::

    python3.12 -m venv casa && casa/bin/pip install casatools casatasks casadata six

``casadata`` is only needed where CASA cannot download its own data; point
``measurespath`` at the package's ``__data__`` in ``~/.casa/config.py``. If importing
``casatools`` fails on ``OPENSSL_3.0.1``, install its ``manylinux_2_28`` wheel.
"""

from __future__ import annotations

import argparse
import json
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
from casatasks import casalog, clearcal, exportuvfits, initweights, statwt, tclean
from casatools import (
    componentlist,
    ctsys,
    image,
    measures,
    quanta,
    simulator,
    table,
    version_string,
)

ARCSEC = np.pi / 180.0 / 3600.0
RA0, DEC0 = np.deg2rad(150.0), np.deg2rad(-30.0)
EPOCH = "2020/06/01/00:00:00"

#: Antenna offsets in metres (east, north, up): no symmetry, so no two baselines agree.
ANTENNAS = np.array(
    [
        [0.0, 0.0, 0.0],
        [61.0, 17.0, 0.5],
        [-43.0, 88.0, -0.3],
        [125.0, -74.0, 1.1],
        [-151.0, -39.0, 0.2],
        [32.0, 197.0, -0.8],
        [208.0, 113.0, 0.9],
    ]
)

#: Sources: flux [I, Q, U, V] in Jy at 230 GHz, offset (east, north) in arcsec, shape
#: (major, minor in arcsec, position angle in degrees east of north) and spectral index.
CENTRE = {"flux": [1.5, 0, 0, 0], "offset": (0.0, 0.0)}
EAST = {"flux": [1.0, 0, 0, 0], "offset": (1.3, 0.0)}
NORTH = {"flux": [1.0, 0, 0, 0], "offset": (0.0, 0.9)}
BOTH = {"flux": [1.0, 0, 0, 0], "offset": (1.3, -0.5)}
GAUSSIAN = {"flux": [2.0, 0, 0, 0], "offset": (0.0, 0.0), "shape": (1.2, 0.5, 25.0)}
SLOPED = {"flux": [1.0, 0, 0, 0], "offset": (1.3, -0.5), "index": 3.0}
POLARISED = {"flux": [1.0, 0.2, 0.1, 0.05], "offset": (1.3, -0.5)}

RISING = {"freq": 230.0, "width": 0.5, "nchan": 4}


def direction(offset: tuple[float, float]) -> tuple[float, float]:
    """The J2000 direction whose tangent-plane offset from the field centre is *offset*."""
    x, y = (o * ARCSEC for o in offset)
    z = np.sqrt(1.0 - x * x - y * y)
    dec = np.arcsin(y * np.cos(DEC0) + z * np.sin(DEC0))
    ra = RA0 + np.arctan2(x, z * np.cos(DEC0) - y * np.sin(DEC0))
    return float(ra), float(dec)


def component_file(path: Path, source: dict[str, Any], reference: float) -> str:
    shutil.rmtree(path, ignore_errors=True)
    cl, me, qa = componentlist(), measures(), quanta()
    ra, dec = direction(source["offset"])
    where = me.direction("J2000", qa.quantity(ra, "rad"), qa.quantity(dec, "rad"))
    shape: dict[str, Any] = {"shape": "point"}
    if "shape" in source:
        major, minor, angle = source["shape"]
        shape = {
            "shape": "Gaussian",
            "majoraxis": f"{major}arcsec",
            "minoraxis": f"{minor}arcsec",
            "positionangle": f"{angle}deg",
        }
    spectrum: dict[str, Any] = {"spectrumtype": "constant"}
    if "index" in source:
        spectrum = {"spectrumtype": "spectral index", "index": source["index"]}
    cl.addcomponent(
        flux=source["flux"],
        fluxunit="Jy",
        polarization="Stokes",
        dir=where,
        freq=["LSRK" if reference < 0 else "TOPO", f"{abs(reference)}GHz"],
        **shape,
        **spectrum,
    )
    cl.rename(str(path))
    cl.close()
    cl.done()
    return str(path)


def simulate(
    path: Path,
    source: dict[str, Any],
    *,
    windows: list[dict[str, float]] | None = None,
    stokes: str = "XX YY",
    antennas: np.ndarray = ANTENNAS,
    names: list[str] | None = None,
    telescope: str = "ALMA",
    scans: list[tuple[float, float]] | None = None,
    staggered: bool = False,
    fields: int = 1,
    auto: bool = False,
    weighted: bool = True,
) -> Path:
    """A noiseless measurement set of *source*, with a different weight on every row and hand."""
    shutil.rmtree(path, ignore_errors=True)
    windows = windows or [RISING]
    scans = scans or [(-3600.0, 3600.0)]
    sm, me, qa = simulator(), measures(), quanta()
    n = len(antennas)
    names = names or [f"DA{41 + i}" for i in range(n)]
    sm.open(str(path))
    sm.setconfig(
        telescopename=telescope,
        x=antennas[:, 0].tolist(),
        y=antennas[:, 1].tolist(),
        z=antennas[:, 2].tolist(),
        dishdiameter=[12.0] * n,
        mount=["ALT-AZ"] * n,
        antname=names,
        padname=[f"A{i + 1:03d}" for i in range(n)],
        coordsystem="local",
        referencelocation=me.observatory("VLA" if "VLA" in telescope else "ALMA"),
    )
    for i, window in enumerate(windows):
        sm.setspwindow(
            spwname=f"w{i}",
            freq=f"{window['freq']}GHz",
            deltafreq=f"{window['width']}GHz",
            freqresolution=f"{abs(window['width'])}GHz",
            nchannels=int(window["nchan"]),
            stokes=stokes,
        )
    sm.setfeed("perfect R L" if "R" in stokes else "perfect X Y")
    for f in range(fields):
        sm.setfield(
            sourcename=f"field{f}",
            sourcedirection=me.direction(
                "J2000", qa.quantity(RA0, "rad"), qa.quantity(DEC0 + f * 60 * ARCSEC, "rad")
            ),
        )
    sm.setlimits(shadowlimit=0.001, elevationlimit="5deg")
    sm.setauto(autocorrwt=1.0 if auto else 0.0)
    sm.settimes(integrationtime="600s", usehourangle=True, referencetime=me.epoch("UTC", EPOCH))
    for s, (start, stop) in enumerate(scans):
        for i in range(len(windows)):
            if staggered and i != s % len(windows):
                continue
            sm.observe(f"field{s % fields}", f"w{i}", starttime=f"{start}s", stoptime=f"{stop}s")
    sm.setdata(spwid=list(range(len(windows))), fieldid=list(range(fields)))
    parts = component_file(path.with_suffix(".cl"), source, 230.0)
    sm.predict(complist=parts)
    sm.close()
    sm.done()
    shutil.rmtree(parts, ignore_errors=True)
    if weighted:
        rng = np.random.default_rng(812)
        change(path, "WEIGHT", lambda w: rng.uniform(1.0, 50.0, w.shape))
    return path


def change(path: Path, column: str, function: Callable[[np.ndarray], Any], query: str = "") -> None:
    """Replace *column* (or the rows *query* selects) by *function* of it."""
    tb = table()
    tb.open(str(path), nomodify=False)
    part = tb.query(query) if query else tb
    part.putcol(column, function(part.getcol(column)))
    if query:
        part.close()
    tb.close()


def dirty_peak(vis: Path, imagename: Path, cell: str) -> list[float]:
    """Where ``tclean``'s dirty image peaks: arcsec east and north of the phase centre."""
    for product in imagename.parent.glob(imagename.name + ".*"):
        shutil.rmtree(product)
    tclean(
        vis=str(vis),
        imagename=str(imagename),
        datacolumn="data",
        imsize=256,
        cell=cell,
        niter=0,
        specmode="mfs",
        weighting="natural",
        stokes="I",
    )
    tb = table()
    tb.open(str(vis / "FIELD"))
    ra0, dec0 = tb.getcell("PHASE_DIR", 0)[:, 0]
    tb.close()
    ia = image()
    ia.open(str(imagename) + ".image")
    ra, dec = ia.toworld(ia.statistics()["maxpos"], "n")["numeric"][:2]
    ia.close()
    x = np.cos(dec) * np.sin(ra - ra0)
    y = np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)
    return [float(x / ARCSEC), float(y / ARCSEC)]


def truth(path: Path, column_name: str = "DATA") -> dict[str, np.ndarray]:
    """The main table as CASA's table tool returns it, one block per data description."""
    tb = table()
    out: dict[str, np.ndarray] = {}

    def column(sub: str, name: str) -> np.ndarray:
        tb.open(str(path / sub))
        values = tb.getcol(name)
        tb.close()
        return np.asarray(values)

    out["antenna"] = column("ANTENNA", "NAME")
    out["station"] = column("ANTENNA", "STATION")
    out["field_name"] = column("FIELD", "NAME")
    out["telescope"] = column("OBSERVATION", "TELESCOPE_NAME")
    windows = column("DATA_DESCRIPTION", "SPECTRAL_WINDOW_ID")
    polarisations = column("DATA_DESCRIPTION", "POLARIZATION_ID")
    tb.open(str(path / "SPECTRAL_WINDOW"))
    freqs = [tb.getcell("CHAN_FREQ", int(w)) for w in windows]
    tb.close()
    tb.open(str(path / "POLARIZATION"))
    codes = [tb.getcell("CORR_TYPE", int(p)) for p in polarisations]
    tb.close()
    tb.open(str(path))
    present = tb.colnames()
    out["unit"] = np.asarray(str(tb.getcolkeywords(column_name).get("QuantumUnit", "")))
    for d in range(len(windows)):
        part = tb.query(f"DATA_DESC_ID=={d}")
        out[f"freq{d}"], out[f"corr{d}"] = freqs[d], codes[d]
        if part.nrows() == 0:
            part.close()
            continue
        for key, name in (
            ("time", "TIME_CENTROID"),
            ("a1", "ANTENNA1"),
            ("a2", "ANTENNA2"),
            ("uvw", "UVW"),
            ("field", "FIELD_ID"),
            ("flag_row", "FLAG_ROW"),
            ("weight", "WEIGHT"),
            ("data", column_name),
            ("flag", "FLAG"),
        ):
            out[f"{key}{d}"] = np.asarray(part.getcol(name)).T
        if "WEIGHT_SPECTRUM" in present and part.iscelldefined("WEIGHT_SPECTRUM", 0):
            spectrum = part.getcol("WEIGHT_SPECTRUM")
            if spectrum.shape == part.getcol("FLAG").shape:
                out[f"wtsp{d}"] = np.asarray(spectrum).T
        part.close()
    tb.close()
    return out


class Exporter:
    """Exports measurement sets and keeps the manifest."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.manifest: dict[str, Any] = {}

    def __call__(
        self, name: str, ms: Path, *, source: dict[str, Any] | None = None, **options: Any
    ) -> None:
        fits = self.root / f"{name}.uvfits"
        options = {"datacolumn": "data", **options}
        column = {"data": "DATA", "corrected": "CORRECTED_DATA"}[options["datacolumn"]]
        np.savez_compressed(self.root / f"{name}.npz", **truth(ms, column))
        error = None
        try:
            exportuvfits(vis=str(ms), fitsfile=str(fits), overwrite=True, **options)
        except Exception as exc:  # the refusal itself is what is recorded
            error = f"{type(exc).__name__}: {exc}"
        self.manifest[name] = {
            "options": options,
            "source": source,
            "error": error,
            "bytes": fits.stat().st_size if fits.exists() else None,
            "casa": version_string(),
        }
        print(f"{name:28s} {self.manifest[name]['bytes']} {error or 'written'}", flush=True)


# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------


def sky(export: Exporter, work: Path) -> None:
    """Cases 2, 3 and 5: known skies, one window of four channels."""
    for name, source in (
        ("centre", CENTRE),
        ("east", EAST),
        ("north", NORTH),
        ("both", BOTH),
        ("gaussian", GAUSSIAN),
        ("sloped", SLOPED),
    ):
        export(name, simulate(work / f"{name}.ms", source), source=source)
    export.manifest["both"]["tclean_peak"] = dirty_peak(
        work / "both.ms", work / "both_dirty", "0.1arcsec"
    )


def windows(export: Exporter, work: Path) -> None:
    """Cases 4 and 5: several windows, their order, shape and direction."""
    four = [{"freq": f, "width": 0.5, "nchan": 4} for f in (230.0, 244.0, 218.0, 232.0)]
    ms = simulate(work / "four.ms", BOTH, windows=four)
    export("four", ms, source=BOTH)
    export("four_separate", ms, source=BOTH, combinespw=False)
    export("four_padded", ms, source=BOTH, padwithflags=True)
    export("four_one", ms, source=BOTH, spw="2")
    export("four_subset", ms, source=BOTH, spw="1,3")
    export("four_channels", ms, source=BOTH, spw="*:1~2")
    ms = simulate(work / "vla_four.ms", BOTH, windows=four, telescope="VLA", stokes="RR LL")
    export("vla_four", ms, source=BOTH)

    ones = [{"freq": f, "width": 2.0, "nchan": 1} for f in (230.0, 244.0, 218.0)]
    export("continuum", simulate(work / "continuum.ms", BOTH, windows=ones), source=BOTH)
    export("continuum_one", simulate(work / "c1.ms", BOTH, windows=ones[:1]), source=BOTH)
    ms = simulate(work / "vla_c.ms", BOTH, windows=ones, telescope="VLA", stokes="RR LL")
    export("vla_continuum", ms, source=BOTH)

    shape = [RISING, {"freq": 240.0, "width": 0.5, "nchan": 6}]
    ms = simulate(work / "unequal_nchan.ms", BOTH, windows=shape)
    export("unequal_nchan", ms, source=BOTH)
    export("unequal_nchan_separate", ms, source=BOTH, combinespw=False)
    export("unequal_nchan_one", ms, source=BOTH, spw="1")
    width = [RISING, {"freq": 240.0, "width": 0.25, "nchan": 4}]
    ms = simulate(work / "unequal_width.ms", BOTH, windows=width)
    export("unequal_width", ms, source=BOTH)
    export("unequal_width_separate", ms, source=BOTH, combinespw=False)

    falling = {"freq": 230.0, "width": -0.5, "nchan": 4}
    export("falling", simulate(work / "falling.ms", SLOPED, windows=[falling]), source=SLOPED)
    mixed = [RISING, {"freq": 244.0, "width": -0.5, "nchan": 4}]
    export("mixed", simulate(work / "mixed.ms", BOTH, windows=mixed), source=BOTH)
    ms = simulate(work / "vla_f.ms", BOTH, windows=[falling], telescope="VLA", stokes="RR LL")
    export("vla_falling", ms, source=BOTH)
    ms = simulate(work / "vla_m.ms", BOTH, windows=mixed, telescope="VLA", stokes="RR LL")
    export("vla_mixed", ms, source=BOTH)

    two = four[:2]
    apart = [(-3600.0, -1200.0), (1200.0, 3600.0)]
    ms = simulate(work / "staggered.ms", BOTH, windows=two, scans=apart, staggered=True)
    export("staggered", ms, source=BOTH)
    export("staggered_padded", ms, source=BOTH, padwithflags=True)
    export("staggered_separate", ms, source=BOTH, combinespw=False)
    # The unpadded export of the same data: one window per file (W8.35).
    export("staggered_first", ms, source=BOTH, spw="0")
    export("staggered_second", ms, source=BOTH, spw="1")
    turns = [(-3600.0, -2400.0), (-1800.0, -600.0), (600.0, 1800.0), (2400.0, 3600.0)]
    ms = simulate(work / "alternating.ms", BOTH, windows=two, scans=turns, staggered=True)
    export("alternating_padded", ms, source=BOTH, padwithflags=True)
    export("alternating_first", ms, source=BOTH, spw="0")
    export("alternating_second", ms, source=BOTH, spw="1")
    ms = simulate(work / "gaps.ms", BOTH, windows=two)
    drop_rows(ms)
    export("gaps_padded", ms, source=BOTH, padwithflags=True)
    export("gaps_first", ms, source=BOTH, spw="0")
    export("gaps_second", ms, source=BOTH, spw="1")
    ms = simulate(work / "triple.ms", BOTH, windows=four[:3], scans=turns[:3], staggered=True)
    export("triple_padded", ms, source=BOTH, padwithflags=True)
    for d, name in enumerate(("triple_first", "triple_second", "triple_third")):
        export(name, ms, source=BOTH, spw=str(d))
    ms = simulate(work / "pdb.ms", BOTH, windows=two)
    change(ms / "OBSERVATION", "TELESCOPE_NAME", lambda t: np.asarray(["IRAM_PDB"] * len(t)))
    export("iram_pdb", ms, source=BOTH)
    export("iram_pdb_one", ms, source=BOTH, spw="1")


def drop_rows(ms: Path) -> None:
    """Remove rows so that some (time, baseline) lacks a window and the next lacks the other."""
    tb = table()
    tb.open(str(ms))
    spw = tb.getcol("DATA_DESC_ID")
    keys = np.stack([tb.getcol(c) for c in ("TIME_CENTROID", "ANTENNA1", "ANTENNA2")])
    _, group = np.unique(keys, axis=1, return_inverse=True)
    lacking = {2: 1, 3: 0, 7: 1, 8: 0, 12: 1, 20: 0}  # group number to the window removed
    gone = [r for r in range(spw.size) if lacking.get(int(group[r])) == spw[r]]
    kept = ms.with_suffix(".kept")
    part = tb.query(f"ROWNUMBER() NOT IN {gone}")
    part.copy(str(kept), deep=True).close()
    part.close()
    tb.close()
    shutil.rmtree(ms)
    kept.rename(ms)


def polarisation(export: Exporter, work: Path) -> None:
    """Case 6: feeds, and case 7's flags on one hand, one channel and one row."""
    for name, stokes, telescope in (
        ("linear2", "XX YY", "ALMA"),
        ("linear4", "XX XY YX YY", "ALMA"),
        ("circular2", "RR LL", "VLA"),
        ("circular4", "RR RL LR LL", "VLA"),
        ("single", "YY", "ALMA"),
    ):
        ms = simulate(work / f"{name}.ms", POLARISED, stokes=stokes, telescope=telescope)
        export(name, ms, source=POLARISED)

    ms = simulate(work / "flags.ms", POLARISED)

    def flag(flags: np.ndarray) -> np.ndarray:
        flags = flags.copy()
        flags[0, :, 3] = True  # XX of one row
        flags[1, :, 4] = True  # YY of another
        flags[:, 2, 5] = True  # one channel
        flags[0, 1, 6] = True  # one hand of one channel
        flags[:, :, 7] = True  # a whole row, by FLAG
        return flags

    def rows(flagged: np.ndarray) -> np.ndarray:
        flagged = flagged.copy()
        flagged[8] = True  # by FLAG_ROW alone
        return flagged

    def spoil(data: np.ndarray) -> np.ndarray:
        flags = flag(np.zeros(data.shape, dtype=bool))
        return np.where(flags, 1e3 + 1e3j, data)

    change(ms, "FLAG", flag)
    change(ms, "FLAG_ROW", rows)
    change(ms, "DATA", spoil)
    export("flags", ms, source=POLARISED)
    change(ms, "WEIGHT", lambda w: np.where(np.arange(w.shape[1]) == 9, 0.0, w))
    export("zero_weight", ms, source=POLARISED)


SIGMA = 0.05  # Jy, of each of the real and imaginary parts, on the best baseline


def noisy(path: Path, source: dict[str, Any]) -> Path:
    """Sixteen channels of *source* with noise that differs by antenna, and true weights."""
    window = [{"freq": 230.0, "width": 0.05, "nchan": 16}]
    simulate(path, source, windows=window, weighted=False)
    rng = np.random.default_rng(8127)
    tb = table()
    tb.open(str(path), nomodify=False)
    data = tb.getcol("DATA")
    sigma = SIGMA * (1.0 + 0.2 * tb.getcol("ANTENNA2"))
    noise = rng.standard_normal((2, *data.shape)) * sigma
    tb.putcol("DATA", data + noise[0] + 1j * noise[1])
    tb.putcol("SIGMA", np.broadcast_to(sigma, (data.shape[0], sigma.size)))
    tb.putcol("WEIGHT", np.broadcast_to(1.0 / sigma**2, (data.shape[0], sigma.size)))
    tb.close()
    return path


def weights(export: Exporter, work: Path) -> None:
    """Case 7: noise of known size, and the ways CASA states a weight."""
    ms = noisy(work / "noise.ms", BOTH)
    export("noise_weight", ms, source=BOTH)
    spectrum = work / "noise_spectrum.ms"
    shutil.rmtree(spectrum, ignore_errors=True)
    shutil.copytree(ms, spectrum)
    initweights(vis=str(spectrum), wtmode="weight", dowtsp=True)
    export("noise_spectrum", spectrum, source=BOTH)

    # A source at the phase centre: statwt takes any change of the signal within its time
    # bin for noise.
    steady = noisy(work / "noise_steady.ms", CENTRE)

    def copy(name: str) -> Path:
        path = work / f"{name}.ms"
        shutil.rmtree(path, ignore_errors=True)
        shutil.copytree(steady, path)
        for column in ("SIGMA", "WEIGHT"):  # what statwt has to find out
            change(path, column, np.ones_like)
        return path

    # On DATA, statwt sets SIGMA and leaves WEIGHT, which is what is exported.
    path = copy("noise_statwt_data")
    statwt(vis=str(path), datacolumn="data", timebin="7200s")
    export("noise_statwt_data", path, source=CENTRE)
    initweights(vis=str(path), wtmode="sigma", dowtsp=True)
    export("noise_statwt_data_spectrum", path, source=CENTRE)
    # On CORRECTED_DATA it sets WEIGHT.
    path = copy("noise_statwt_corrected")
    clearcal(vis=str(path))
    statwt(vis=str(path), datacolumn="corrected", timebin="7200s")
    export("noise_statwt_corrected", path, source=CENTRE, datacolumn="corrected")
    initweights(vis=str(path), wtmode="weight", dowtsp=True)
    export("noise_statwt_corrected_spectrum", path, source=CENTRE, datacolumn="corrected")


def layout(export: Exporter, work: Path) -> None:
    """Case 8: sources, stations, autocorrelations, scans and large arrays."""
    ms = work / "both.ms"
    if not ms.exists():
        simulate(ms, BOTH)
    export("single_source", ms, source=BOTH, multisource=False)
    export("antenna_names", ms, source=BOTH, writestation=False)
    two = [(-3600.0, -1200.0), (1200.0, 3600.0)]
    export("scans", simulate(work / "scans.ms", BOTH, scans=two), source=BOTH)
    ms = simulate(work / "fields.ms", BOTH, scans=two, fields=2)
    export("fields", ms, source=BOTH)
    export("fields_single_source", ms, source=BOTH, multisource=False)
    export("fields_first", ms, source=BOTH, field="0")
    export("fields_second", ms, field="1")
    export("auto", simulate(work / "auto.ms", BOTH, auto=True), source=BOTH)

    rng = np.random.default_rng(81260)
    for count in (60, 255, 260):
        where = np.column_stack([rng.uniform(-900, 900, (count, 2)), rng.uniform(-2, 2, count)])
        names = [f"T{i:03d}" for i in range(count)]
        many = {
            "windows": [{"freq": 230.0, "width": 0.5, "nchan": 2}],
            "stokes": "XX",
            "antennas": where,
            "names": names,
            "scans": [(-300.0, 300.0)],
            "auto": count == 260,
        }
        ms = simulate(work / f"many{count}.ms", BOTH, **many)
        export(f"many{count}", ms, source=BOTH, writestation=False)

    numbered = {"telescope": "VLA", "stokes": "RR LL"}
    ms = simulate(
        work / "vla_names.ms",
        BOTH,
        names=[f"ea{i:02d}" for i in (3, 28, 1, 9, 14, 7, 22)],
        **numbered,
    )
    export("vla_names", ms, source=BOTH, writestation=False)
    # Two rows in OBSERVATION, as concatenated executions have: one AIPS AN table each.
    ms = simulate(work / "executions.ms", BOTH)
    tb = table()
    tb.open(str(ms / "OBSERVATION"), nomodify=False)
    tb.copyrows(str(ms / "OBSERVATION"), nrow=1)
    tb.close()
    export("executions", ms, source=BOTH)
    # A column that states no unit, as DATA from a correlator does not.
    ms = simulate(work / "unitless.ms", BOTH)
    tb.open(str(ms), nomodify=False)
    if "QuantumUnit" in tb.getcolkeywords("DATA"):
        tb.removecolkeyword("DATA", "QuantumUnit")
    tb.close()
    export("unitless", ms, source=BOTH)


def fixture(export: Exporter, work: Path) -> None:
    """The small file vendored in ``tests/data``: a rising and a falling window, 12 rows."""
    windows = [
        {"freq": 230.0, "width": 0.5, "nchan": 2},
        {"freq": 244.0, "width": -0.5, "nchan": 2},
    ]
    ms = simulate(
        work / "casa_simulated.ms",
        POLARISED,
        windows=windows,
        antennas=ANTENNAS[:4],
        scans=[(-600.0, 600.0)],
    )
    export("casa_simulated", ms, source=POLARISED)


CASES = {
    "sky": sky,
    "windows": windows,
    "polarisation": polarisation,
    "weights": weights,
    "layout": layout,
    "fixture": fixture,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", nargs="*", default=[])
    parser.add_argument(
        "--real",
        action="append",
        default=[],
        metavar="NAME=PATH[;OPTION=VALUE...]",
        help="also export an existing measurement set; options are exportuvfits', and cell= "
        "makes a dirty image with that pixel size to compare with",
    )
    arguments = parser.parse_args()
    casalog.filter("SEVERE")
    root = arguments.output.resolve()
    work = root / "ms"
    work.mkdir(parents=True, exist_ok=True)
    export = Exporter(root)
    path = root / "manifest.json"
    if path.exists():
        export.manifest = json.loads(path.read_text())
    if not Path(ctsys.resolve("geodetic")).is_dir():
        raise SystemExit("CASA has no measures data; see this script's docstring.")
    chosen = arguments.cases or ([] if arguments.real else list(CASES))
    for name in chosen:
        CASES[name](export, work)
    for item in arguments.real:
        first, *rest = item.split(";")
        name, where = first.split("=", 1)
        options: dict[str, Any] = dict(option.split("=", 1) for option in rest)
        options = {k: v == "True" if v in ("True", "False") else v for k, v in options.items()}
        cell = options.pop("cell", None)
        export(f"real_{name}", Path(where), **options)
        if cell:
            peak = dirty_peak(Path(where), work / f"real_{name}_dirty", cell)
            export.manifest[f"real_{name}"]["tclean_peak"] = peak
    path.write_text(json.dumps(export.manifest, indent=1))


if __name__ == "__main__":
    main()
