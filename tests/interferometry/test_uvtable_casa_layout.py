"""``read_uvtable`` on synthetic files in the layout CASA's ``exportuvfits`` writes (W8.12).

These run everywhere. The writer below reproduces, card for card, what CASA 6.4.4
and 6.7.6 were seen to write (``test_uvtable_casa.py`` holds it to the real
files where they are available): the reference channel in the middle of the band,
two ``DATE`` parameters, ``BUNIT = 'UNCALIB'``, ``OBJECT = 'MULTI'``, one ``AIPS AN``
table per observation and an ``AIPS FQ`` table whose ``SIDEBAND`` and ``CH WIDTH``
depend on the telescope. The sky has CASA's sign, ``exp(+2 pi i (u x + v y))``.

`TestVendoredFile` reads a file that CASA itself wrote, with the measurement
set's own columns beside it (``tests/data/README.md``).
"""

from __future__ import annotations

import gzip
import hashlib
import warnings
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pytest
from astropy.io import fits

from ampere.interferometry import BinaryVisibilities, UVTableError, VisibilitySet, read_uvtable

pytestmark = pytest.mark.filterwarnings("ignore:.*BUNIT")

C = 299792458.0
ARCSEC = np.pi / 180.0 / 3600.0
OFFSET = (1.3, -0.5)  # arcsec, east and north
#: AIPS code to the flux of a source of Stokes (1, 0.2, 0.1, 0.05) Jy in each product.
PRODUCTS = {
    **{-1: 1.05, -2: 0.95, -3: 0.2 + 0.1j, -4: 0.2 - 0.1j},
    **{-5: 1.2, -6: 0.8, -7: 0.1 + 0.05j, -8: 0.1 - 0.05j},
}
ALMA_BAND = ((230.0e9, 230.5e9, 231.0e9, 231.5e9),)


def write_casa(
    path: Path,
    windows: tuple[tuple[float, ...], ...] = ALMA_BAND,
    *,
    codes: tuple[int, ...] = (-5, -6),
    telescope: str = "ALMA",
    multisource: bool = True,
    names: tuple[bytes, ...] = (b"A001", b"A002", b"A003", b"A004"),
    pairs: tuple[tuple[int, int], ...] = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)),
    observations: int = 1,
    origin: str = "casacore",
    freqsel: tuple[int, ...] = (1,),
    weights: np.ndarray | None = None,
    tables: bool = True,
    absent: np.ndarray | None = None,
    copies: tuple[tuple[int, int], ...] = (),
    keep: np.ndarray | None = None,
    repeat_uv: tuple[int, ...] = (),
) -> tuple[Path, np.ndarray, np.ndarray]:
    """Write the file; return its path and ``(u, v)`` in metres of each group.

    *absent* ``(group, IF)`` is what ``padwithflags`` fills with zeros, *copies* the
    ``(group, IF)`` that receive the next group's row (CASA's fault), and *keep*
    the groups written, as for the export of one window. Each group in *repeat_uv*
    has the (u, v) of the group after it.
    """
    bands = np.array(windows)
    n_if, n_chan = bands.shape
    rng = np.random.default_rng(8124)
    times = 5
    n = times * len(pairs)
    first, second = np.tile(np.array(pairs), (times, 1)).T
    um, vm = rng.uniform(-250.0, 250.0, (2, n))
    um, vm = np.where(first == second, 0.0, um), np.where(first == second, 0.0, vm)
    for group in repeat_uv:
        um[group], vm[group] = um[group + 1], vm[group + 1]
    x, y = (o * ARCSEC for o in OFFSET)
    cube = np.zeros((n, 1, 1, n_if, n_chan, len(codes), 3), dtype=np.float32)
    turns = (um * x + vm * y)[:, None, None] * bands[None] / C
    for s, code in enumerate(codes):
        vis = PRODUCTS[code] * np.exp(2j * np.pi * turns)
        cube[:, 0, 0, :, :, s, 0], cube[:, 0, 0, :, :, s, 1] = vis.real, vis.imag
    cube[..., 2] = 25.0 if weights is None else weights
    if absent is not None:
        cube.transpose(0, 3, 1, 2, 4, 5, 6)[absent] = 0.0
    for group, window in copies:
        cube[group, :, :, window] = cube[group + 1, :, :, window]

    parameters: list[tuple[str, Any]] = [
        ("UU", um / C),
        ("VV", vm / C),
        ("WW", np.zeros(n)),
        ("DATE", np.full(n, 2459000.5)),
        ("DATE", np.repeat(np.arange(times) / 128.0, len(pairs))),
    ]
    if max(max(pair) for pair in pairs) < 256:
        parameters += [("BASELINE", 256.0 * first + second)]
    else:
        parameters += [("SUBARRAY", np.ones(n)), ("ANTENNA1", first), ("ANTENNA2", second)]
    parameters += [("FREQSEL", np.resize(freqsel, n))]
    if multisource:
        parameters += [("SOURCE", np.ones(n)), ("INTTIM", np.full(n, 600.0))]
    if keep is not None:
        parameters = [(name, np.asarray(values)[keep]) for name, values in parameters]
        cube, um, vm = cube[keep], um[keep], vm[keep]
    primary = fits.GroupsHDU(
        fits.GroupData(
            cube,
            bitpix=-32,
            parnames=[name for name, _ in parameters],
            pardata=[np.asarray(values, dtype=np.float32) for _, values in parameters],
        )
    )
    width = bands[0, 1] - bands[0, 0] if n_chan > 1 else 2.0e9
    middle = n_chan // 2
    # The field's position, but only in a file of one source.
    ra, dec = (0.0, 0.0) if multisource else (150.0, -30.0)
    axes = [
        ("COMPLEX", 1.0, 1.0, 1.0),
        ("STOKES", float(codes[0]), -1.0 if len(codes) > 1 else 1.0, 1.0),
        ("FREQ", bands[0, middle], width, middle + 1.0),
        ("IF", 1.0, 1.0, 1.0),
        ("RA", ra, 1.0, 1.0),
        ("DEC", dec, 1.0, 1.0),
    ]
    for number, (kind, value, step, pixel) in enumerate(axes, start=2):
        primary.header[f"CTYPE{number}"] = kind
        primary.header[f"CRVAL{number}"] = value
        primary.header[f"CDELT{number}"] = step
        primary.header[f"CRPIX{number}"] = pixel
        primary.header[f"CROTA{number}"] = 0.0
    for number in range(1, len(parameters) + 1):
        primary.header[f"PSCAL{number}"], primary.header[f"PZERO{number}"] = 1.0, 0.0
    primary.header["BUNIT"] = "UNCALIB"
    primary.header["OBJECT"] = "MULTI" if multisource else "field0"
    primary.header["TELESCOP"] = primary.header["INSTRUME"] = telescope
    primary.header["SPECSYS"] = "TOPOCENT"
    primary.header["ORIGIN"] = origin
    hdus = fits.HDUList([primary])
    if tables:
        hdus.append(_frequencies(bands, width, telescope, len(freqsel)))
        hdus += [_antennas(names) for _ in range(observations)]
        if multisource:
            sources = [
                fits.Column("ID. NO.", "1J", array=[1]),
                fits.Column("SOURCE", "20A", array=np.array([b"field0".ljust(20)])),
            ]
            hdus.append(fits.BinTableHDU.from_columns(sources, name="AIPS SU"))
    hdus.writeto(path)
    return path, um, vm


def _frequencies(bands: np.ndarray, width: float, telescope: str, setups: int) -> fits.BinTableHDU:
    n_if, n_chan = bands.shape
    middle = n_chan // 2
    offsets = bands[:, middle] - bands[0, middle]
    if telescope == "IRAM_PDB":
        offsets = np.zeros(n_if)
    if n_chan == 1:
        # exportuvfits compares with a second channel that does not exist.
        widths, falling = np.full(n_if, width), np.ones(n_if, dtype=bool)
    else:
        falling = bands[:, 1] < bands[:, 0]
        widths = np.where(falling, -abs(width), abs(width))
    sideband = np.where(falling, -1, 1)
    total = np.where(falling & (n_chan > 1), -1.0, 1.0) * abs(width) * n_chan
    if telescope != "ALMA":  # the first window's width, and the table's own sideband
        widths, sideband = np.full(n_if, width), np.ones(n_if, dtype=int)
    columns = [
        fits.Column("FRQSEL", "1J", array=np.arange(setups) + 1),
        fits.Column("IF FREQ", f"{n_if}D", unit="HZ", array=np.tile(offsets, (setups, 1))),
        fits.Column("CH WIDTH", f"{n_if}E", unit="HZ", array=np.tile(widths, (setups, 1))),
        fits.Column("TOTAL BANDWIDTH", f"{n_if}E", unit="HZ", array=np.tile(total, (setups, 1))),
        fits.Column("SIDEBAND", f"{n_if}J", array=np.tile(sideband, (setups, 1))),
    ]
    table = fits.BinTableHDU.from_columns(columns, name="AIPS FQ")
    table.header["NO_IF"] = n_if
    return table


def _antennas(names: tuple[bytes, ...]) -> fits.BinTableHDU:
    count = len(names)
    columns = [
        fits.Column("ANNAME", "8A", array=np.array(names, dtype="S8")),
        fits.Column("STABXYZ", "3D", unit="METERS", array=np.zeros((count, 3))),
        fits.Column("NOSTA", "1J", array=np.arange(count) + 1),
        fits.Column("MNTSTA", "1J", array=np.zeros(count, dtype=int)),
    ]
    return fits.BinTableHDU.from_columns(columns, name="AIPS AN")


def model(data: VisibilitySet, flux: complex) -> np.ndarray:
    """The package's closed form of a point at ``OFFSET`` (the bright one of a pair)."""
    x, y = OFFSET
    pair = BinaryVisibilities.from_observed(
        data,
        separation=float(np.hypot(x, y)) * 1e3,
        position_angle=float(np.arctan2(x, y)),
        flux_ratio=1e12,
        flux=1.0,
        component_fwhm=1e-6,
    )
    return flux * pair.evaluate()["vis"].visibility


class TestFlux:
    def test_uncalib_from_casa_is_read_with_a_warning(self, tmp_path: Path) -> None:
        path, um, vm = write_casa(tmp_path / "v.uvfits")
        with pytest.warns(UserWarning, match="UNCALIB.*datacolumn"):
            data = read_uvtable(path, stokes="XX")
        assert data.unit == u.Jy
        frequency = np.tile(ALMA_BAND[0], um.size)
        np.testing.assert_allclose(C / data.spectral_axis.values * 1e6, frequency, rtol=1e-12)
        np.testing.assert_allclose(data.u.values, np.repeat(um, 4) * frequency / C, rtol=2e-7)
        np.testing.assert_allclose(data.v.values, np.repeat(vm, 4) * frequency / C, rtol=2e-7)
        np.testing.assert_allclose(data.uncertainty, 0.2)

    def test_uncalib_from_elsewhere_is_refused(self, tmp_path: Path) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits", origin="AIPSelsewhere")
        with pytest.raises(UVTableError, match="UNCALIB"):
            read_uvtable(path, stokes="XX", conjugate=True)


class TestSky:
    @pytest.mark.parametrize("codes", [(-5, -6), (-5, -6, -7, -8), (-1, -2), (-1, -2, -3, -4)])
    def test_the_source_is_at_its_offset(self, tmp_path: Path, codes: tuple[int, ...]) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits", codes=codes)
        names = {-1: "RR", -2: "LL", -3: "RL", -4: "LR", -5: "XX", -6: "YY", -7: "XY", -8: "YX"}
        for code in codes:
            data = read_uvtable(path, stokes=names[code])
            # Conjugating the visibilities conjugates a cross-hand's flux too.
            want = model(data, np.conj(PRODUCTS[code]))
            np.testing.assert_allclose(data.visibility, want, atol=1e-5)
        both = read_uvtable(path, stokes="I")
        np.testing.assert_allclose(both.visibility, model(both, 1.0), atol=1e-5)
        np.testing.assert_allclose(both.uncertainty, 1.0 / np.sqrt(50.0))
        with pytest.warns(UserWarning, match="contradicts the header"):
            mirrored = read_uvtable(path, stokes="I", conjugate=False)
        assert np.abs(mirrored.visibility - model(mirrored, 1.0)).max() > 1.0


def messages(caught: list[warnings.WarningMessage]) -> list[str]:
    """The warnings about the sign: every file here also draws the one about BUNIT."""
    return [text for text in (str(w.message) for w in caught) if "BUNIT" not in text]


def same(one: VisibilitySet, other: VisibilitySet) -> None:
    np.testing.assert_array_equal(one.visibility, other.visibility)
    np.testing.assert_array_equal(one.u.values, other.u.values)
    np.testing.assert_array_equal(one.v.values, other.v.values)
    np.testing.assert_array_equal(one.uncertainty, other.uncertainty)
    np.testing.assert_array_equal(one.mask, other.mask)
    np.testing.assert_array_equal(one.spectral_axis.values, other.spectral_axis.values)
    assert one.unit == other.unit


class TestConvention:
    def test_the_header_is_enough(self, tmp_path: Path) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data = read_uvtable(path, stokes="I")
        assert messages(caught) == []
        np.testing.assert_allclose(data.visibility, model(data, 1.0), atol=1e-5)
        assert data.meta["convention"] == "casa"
        assert data.meta["convention_source"] == "header"
        assert data.meta["conjugated"] is True
        assert data.meta["conjugate_stated"] is False

    def test_the_keyword_does_what_the_header_does(self, tmp_path: Path) -> None:
        """Including the unit: UNCALIB from an unnamed program is refused without it."""
        casas, *_ = write_casa(tmp_path / "casa.uvfits")
        other, *_ = write_casa(tmp_path / "other.uvfits", origin="elsewhere")
        with pytest.raises(UVTableError, match=r"UNCALIB.*convention='casa'"):
            read_uvtable(other, stokes="I")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            stated = read_uvtable(other, stokes="I", convention="casa")
        assert messages(caught) == []
        assert ["BUNIT" in str(w.message) for w in caught] == [True]
        same(stated, read_uvtable(casas, stokes="I"))
        assert stated.meta["convention"] == "casa"
        assert stated.meta["convention_source"] == "convention"
        assert stated.meta["conjugated"] is True
        assert stated.meta["conjugate_stated"] is True

    @pytest.mark.parametrize(
        "keywords",
        [{"convention": "casa"}, {"conjugate": True}, {"convention": "casa", "conjugate": True}],
    )
    def test_a_keyword_that_agrees_with_the_header_is_quiet(
        self, tmp_path: Path, keywords: dict[str, Any]
    ) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data = read_uvtable(path, stokes="I", **keywords)
        assert messages(caught) == []
        same(data, read_uvtable(path, stokes="I"))
        assert data.meta["convention_source"] == next(iter(keywords))

    @pytest.mark.parametrize(
        ("keywords", "named"),
        [
            ({"convention": "ampere"}, "convention='ampere'"),
            ({"conjugate": False}, "conjugate=False"),
            ({"convention": "ampere", "conjugate": False}, "convention='ampere'"),
        ],
    )
    def test_a_keyword_wins_over_the_header_loudly(
        self, tmp_path: Path, keywords: dict[str, Any], named: str
    ) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data = read_uvtable(path, stokes="I", **keywords)
        (message,) = messages(caught)
        assert message.startswith("ampere:")
        assert named in message
        assert "contradicts the header of v.uvfits" in message
        assert all(w.filename == __file__ for w in caught)
        np.testing.assert_array_equal(
            data.visibility, np.conj(read_uvtable(path, stokes="I").visibility)
        )
        assert data.meta["conjugated"] is False
        assert data.meta["conjugate_stated"] is True
        assert data.meta["convention"] == keywords.get("convention")
        assert data.meta["convention_source"] == next(iter(keywords))


VENDORED = Path(__file__).parents[1] / "data" / "casa_simulated.uvfits"
SHA256 = {
    ".uvfits": "7dec35cdd55417232b711b8fa8cbad914540596ef1682f714ab3d1392aa18df8",
    ".npz": "55ce69a5c0dc2d8f65dc10c4a8eff19a0751692a0555bbdb732d22f48a1fd276",
}


@pytest.mark.skipif(not VENDORED.is_file(), reason=f"{VENDORED.name} is not vendored")
class TestVendoredFile:
    """A file CASA 6.7.6 wrote from a simulated measurement set, and that set's columns."""

    @staticmethod
    def read(stokes: str) -> VisibilitySet:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            data = read_uvtable(VENDORED, stokes=stokes)
        assert messages(caught) == []
        assert data.meta["convention"] == "casa"
        assert data.meta["convention_source"] == "header"
        return data

    @pytest.mark.parametrize("suffix", [".uvfits", ".npz"])
    def test_the_checksums(self, suffix: str) -> None:
        content = VENDORED.with_suffix(suffix).read_bytes()
        assert hashlib.sha256(content).hexdigest() == SHA256[suffix]

    @pytest.mark.parametrize("stokes", ["XX", "YY", "I"])
    def test_it_holds_the_measurement_sets_columns(self, stokes: str) -> None:
        data = self.read(stokes)
        truth = np.load(VENDORED.with_suffix(".npz"))
        rows, windows, channels = truth["time0"].size, 2, 2
        shape = (rows, windows, channels)
        assert data.n_samples == rows * windows * channels
        assert not data.mask.any()
        for w in range(windows):
            # Its rows are in the file's order.
            for key in ("time", "a1", "a2"):
                np.testing.assert_array_equal(truth[f"{key}{w}"], truth[f"{key}0"])
            frequency = truth[f"freq{w}"]
            got = C / data.spectral_axis.values.reshape(shape)[:, w] * 1e6
            np.testing.assert_allclose(got, np.tile(frequency, (rows, 1)), rtol=1e-12)
            for i, values in enumerate((data.u.values, data.v.values)):
                want = truth[f"uvw{w}"][:, i, None] * frequency / C
                longest = np.abs(truth[f"uvw{w}"]).max() * frequency.max() / C
                np.testing.assert_allclose(values.reshape(shape)[:, w], want, atol=2e-7 * longest)
            # (row, channel, hand); CASA spreads WEIGHT over the channels of the window.
            vis, weight = truth[f"data{w}"], truth[f"weight{w}"][:, None, :] / channels
            if stokes == "I":
                total = weight.sum(axis=-1)
                want = (vis * weight).sum(axis=-1) / total
            else:
                hand = ["XX", "YY"].index(stokes)
                want, total = vis[..., hand], weight[..., hand]
            np.testing.assert_allclose(
                data.visibility.reshape(shape)[:, w], np.conj(want), atol=1e-6
            )
            sigma = np.broadcast_to(total**-0.5, (rows, channels))
            np.testing.assert_allclose(data.uncertainty.reshape(shape)[:, w], sigma, rtol=3e-7)
        first, second = truth["a10"] + 1, truth["a20"] + 1
        labels = [f"A{a:03d}-A{b:03d}" for a, b in zip(first, second, strict=True)]
        assert data.extra_coords["baseline"][::4].tolist() == labels

    @pytest.mark.parametrize(("stokes", "code"), [("XX", -5), ("YY", -6)])
    def test_the_source_is_where_it_was_simulated(self, stokes: str, code: int) -> None:
        data = self.read(stokes)
        np.testing.assert_allclose(data.visibility, model(data, PRODUCTS[code]), atol=1e-4)
        mirrored = np.conj(data.visibility) - model(data, PRODUCTS[code])
        assert np.abs(mirrored).max() > 1.0


class TestDamage:
    """A file cut short is refused by name, wherever it was cut."""

    @pytest.mark.filterwarnings("ignore:.*(may have been truncated|validating header)")
    @pytest.mark.parametrize("length", [2880, 7000, 8640, 10080, 14400, 18720, 23040, 31680])
    def test_a_truncated_uvfits(self, tmp_path: Path, length: int) -> None:
        path = tmp_path / "cut.uvfits"
        path.write_bytes(VENDORED.read_bytes()[:length])
        with pytest.raises(UVTableError, match=r"cut\.uvfits is a damaged or incomplete FITS"):
            read_uvtable(path, stokes="XX")

    @pytest.mark.parametrize("length", [11, 1000, 3000, -4])
    def test_a_truncated_gzip(self, tmp_path: Path, length: int) -> None:
        path = tmp_path / "cut.uvfits.gz"
        content = gzip.compress(VENDORED.read_bytes())
        path.write_bytes(content)
        whole = read_uvtable(path, stokes="XX")
        same(whole, read_uvtable(VENDORED, stokes="XX"))
        path.write_bytes(content[:length])
        with pytest.raises(UVTableError, match=r"cut\.uvfits\.gz is a damaged or incomplete gzip"):
            read_uvtable(path, stokes="XX")

    def test_padding_at_the_end_is_not_damage(self, tmp_path: Path) -> None:
        path = tmp_path / "padded.uvfits"
        path.write_bytes(VENDORED.read_bytes() + bytes(2880))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            same(read_uvtable(path, stokes="XX"), read_uvtable(VENDORED, stokes="XX"))


class TestWindows:
    def test_one_channel_has_no_direction(self, tmp_path: Path) -> None:
        """CASA writes SIDEBAND = -1 with a positive CH WIDTH for averaged ALMA windows."""
        windows = ((230.0e9,), (244.0e9,), (218.0e9,))
        path, *_ = write_casa(tmp_path / "v.uvfits", windows)
        with fits.open(path) as hdus:
            assert (hdus["AIPS FQ"].data["SIDEBAND"] == -1).all()
        data = read_uvtable(path, stokes="I")
        frequency = C / data.spectral_axis.values[:3] * 1e6
        np.testing.assert_allclose(frequency, np.ravel(windows), rtol=1e-12)
        np.testing.assert_allclose(data.visibility, model(data, 1.0), atol=1e-5)

    def test_rising_and_falling_windows(self, tmp_path: Path) -> None:
        falling = (245.5e9, 245.0e9, 244.5e9, 244.0e9)
        for number, windows in enumerate(((*ALMA_BAND, falling), (falling, *ALMA_BAND))):
            path, *_ = write_casa(tmp_path / f"{number}.uvfits", windows)
            data = read_uvtable(path, stokes="I")
            frequency = C / data.spectral_axis.values[:8] * 1e6
            np.testing.assert_allclose(frequency, np.ravel(windows), rtol=1e-12)
            np.testing.assert_allclose(data.visibility, model(data, 1.0), atol=1e-5)

    def test_padding_and_flags_are_masked(self, tmp_path: Path) -> None:
        weights = np.full((30, 1, 1, 2, 4, 2), 25.0)
        weights[::2, 0, 0, 1] = 0.0  # a window that was not observed then: padwithflags
        weights[1, 0, 0, 0, 2] = -25.0  # a flagged channel
        weights[3, 0, 0, 0, 1, 1] = -25.0  # one flagged hand
        windows = (*ALMA_BAND, (244.0e9, 244.5e9, 245.0e9, 245.5e9))
        path, *_ = write_casa(tmp_path / "v.uvfits", windows, weights=weights)
        data = read_uvtable(path, stokes="I")
        assert data.meta["n_flagged"] == 15 * 4 + 1
        good = ~data.mask
        flux = np.ones(good.size)
        flux[3 * 8 + 1] = PRODUCTS[-5].real  # XX alone
        np.testing.assert_allclose(
            data.visibility[good], (flux * model(data, 1.0))[good], atol=1e-5
        )
        assert data.uncertainty[3 * 8 + 1] == pytest.approx(0.2)

    def test_a_width_another_window_lent_is_refused(self, tmp_path: Path) -> None:
        """Not ALMA: CH WIDTH is the first window's; TOTAL BANDWIDTH shows the second falls."""
        windows = (*ALMA_BAND, (245.5e9, 245.0e9, 244.5e9, 244.0e9))
        path, *_ = write_casa(tmp_path / "v.uvfits", windows, codes=(-1, -2), telescope="VLA")
        with pytest.raises(UVTableError, match="direction of the channels"):
            read_uvtable(path, stokes="I")

    def test_frequencies_casa_leaves_out_are_refused(self, tmp_path: Path) -> None:
        windows = (*ALMA_BAND, (244.0e9, 244.5e9, 245.0e9, 245.5e9))
        path, *_ = write_casa(tmp_path / "two.uvfits", windows, telescope="IRAM_PDB")
        with pytest.raises(UVTableError, match=r"IRAM_PDB.*one spectral window"):
            read_uvtable(path, stokes="I")
        path, *_ = write_casa(tmp_path / "one.uvfits", telescope="IRAM_PDB")
        data = read_uvtable(path, stokes="I")
        np.testing.assert_allclose(data.visibility, model(data, 1.0), atol=1e-5)

    @pytest.mark.parametrize("telescope", ["NOEMA", "ALMA", ""])
    def test_windows_all_at_one_frequency_are_refused_for_any_telescope(
        self, tmp_path: Path, telescope: str
    ) -> None:
        windows = (*ALMA_BAND, (244.0e9, 244.5e9, 245.0e9, 245.5e9))
        path, *_ = write_casa(tmp_path / "two.uvfits", windows)
        with fits.open(path) as hdus:
            hdus[0].header["TELESCOP"] = telescope
            hdus["AIPS FQ"].data["IF FREQ"][:] = 0.0
            hdus.writeto(tmp_path / "lost.uvfits")
        with pytest.raises(UVTableError, match=r"same frequency.*one spectral window per file"):
            read_uvtable(tmp_path / "lost.uvfits", stokes="I")

    def test_uncombined_windows_and_partial_files_are_refused(self, tmp_path: Path) -> None:
        path, *_ = write_casa(tmp_path / "separate.uvfits", freqsel=(1, 2))
        with pytest.raises(UVTableError, match="combinespw=True"):
            read_uvtable(path, stokes="I")
        windows = (*ALMA_BAND, (244.0e9, 244.5e9, 245.0e9, 245.5e9))
        path, *_ = write_casa(tmp_path / "partial.uvfits", windows, tables=False)
        with pytest.raises(UVTableError, match="no AIPS FQ table"):
            read_uvtable(path, stokes="I")


class TestPaddingCopy:
    """W8.35: ``padwithflags`` writes a row twice; the copy is masked.

    The layout is what ``exportuvfits`` 6.4.4 and 6.7.6 were seen to write, and what
    casacore's ``MSFitsOutput`` does: the group before a row whose window it lacks
    takes that row too.
    """

    TWO = (*ALMA_BAND, (244.0e9, 244.5e9, 245.0e9, 245.5e9))
    #: 30 groups: the first window in the first 15, then the second.
    TURNS = np.stack([np.arange(30) >= 15, np.arange(30) < 15], axis=1)
    COPY = ((14, 1),)
    #: Simultaneous windows lacking a row each, in groups that follow one another.
    GAPS = np.zeros((30, 2), dtype=bool)
    GAPS[[3, 4], [1, 0]] = True

    @staticmethod
    def samples(data: VisibilitySet) -> np.ndarray:
        good = ~data.mask
        table = np.stack(
            [
                data.u.values,
                data.v.values,
                data.spectral_axis.values,
                data.visibility.real,
                data.visibility.imag,
                data.uncertainty,
            ],
            axis=1,
        )[good]
        return table[np.lexsort(table.T[::-1])]

    def unpadded(self, tmp_path: Path, absent: np.ndarray) -> np.ndarray:
        """The samples of one file per window, holding only the rows that exist."""
        parts = []
        for window, band in enumerate(self.TWO):
            path, *_ = write_casa(tmp_path / f"w{window}.uvfits", (band,), keep=~absent[:, window])
            parts.append(self.samples(read_uvtable(path, stokes="I")))
        table = np.concatenate(parts)
        return table[np.lexsort(table.T[::-1])]

    @pytest.mark.parametrize(("absent", "copy"), [(TURNS, COPY), (GAPS, ((3, 1),))])
    def test_the_padded_file_reads_as_the_unpadded(
        self, tmp_path: Path, absent: np.ndarray, copy: tuple[tuple[int, int], ...]
    ) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits", self.TWO, absent=absent, copies=copy)
        with pytest.warns(UserWarning, match=r"ampere\.interferometry.*padwithflags.*spw="):
            data = read_uvtable(path, stokes="I")
        assert data.meta["n_padding_copy"] == 4
        assert data.meta["n_flagged"] == (int(absent.sum()) * 4)
        np.testing.assert_allclose(
            self.samples(data), self.unpadded(tmp_path, absent), rtol=1e-6, atol=1e-7
        )

    def test_the_convention_keyword_says_casa_wrote_it(self, tmp_path: Path) -> None:
        path, *_ = write_casa(
            tmp_path / "v.uvfits", self.TWO, absent=self.TURNS, copies=self.COPY, origin="other"
        )
        with fits.open(path, mode="update") as hdus:
            hdus[0].header["BUNIT"] = "JY"
        with pytest.warns(UserWarning, match="padwithflags"):
            read_uvtable(path, stokes="I", convention="casa")
        with pytest.warns(UserWarning, match="looks like a CASA export.*convention='casa'"):
            data = read_uvtable(path, stokes="I", convention="ampere")
        assert "n_padding_copy" not in data.meta
        assert (~data.mask).sum() == 31 * 4

    def test_a_flagged_copy_needs_no_warning(self, tmp_path: Path) -> None:
        weights = np.full((30, 1, 1, 2, 4, 2), 25.0)
        weights[15, 0, 0, 1] = -25.0  # the row that is copied is flagged
        path, *_ = write_casa(
            tmp_path / "v.uvfits", self.TWO, weights=weights, absent=self.TURNS, copies=self.COPY
        )
        data = read_uvtable(path, stokes="I")
        assert "n_padding_copy" not in data.meta

    def test_equal_neighbours_that_were_both_observed_are_data(self, tmp_path: Path) -> None:
        """The same values without the padding that makes the pattern are left alone."""
        path, *_ = write_casa(tmp_path / "v.uvfits", self.TWO, copies=((3, 1),))
        data = read_uvtable(path, stokes="I")
        assert not data.mask.any()
        assert "n_padding_copy" not in data.meta

    @pytest.mark.parametrize("third", [True, False])
    def test_values_that_cannot_show_the_copy_are_refused(
        self, tmp_path: Path, third: bool
    ) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits", self.TWO, absent=self.TURNS, copies=self.COPY)
        with fits.open(path, mode="update") as hdus:
            cube = hdus[0].data.data
            if third:  # the same block in a third group
                cube[20, :, :, 1] = cube[15, :, :, 1]
            else:  # visibilities that are all zero
                for group in (14, 15):
                    cube[group, :, :, 1, :, :, :2] = 0.0
        with pytest.raises(UVTableError, match=r"padwithflags.*one spectral window per file"):
            read_uvtable(path, stokes="I")


def edited(path: Path, change: Any) -> Path:
    """*path* with *change* made to its cube, ``(group, 1, 1, IF, channel, product, 3)``."""
    with fits.open(path, mode="update") as hdus:
        change(hdus[0].data.data)
    return path


class TestPaddingJudgement:
    """W8.35: nothing is removed on a guess."""

    TWO = TestPaddingCopy.TWO
    TURNS = TestPaddingCopy.TURNS
    COPY = TestPaddingCopy.COPY

    def turned(self, tmp_path: Path, **options: Any) -> Path:
        options = {"absent": self.TURNS, "copies": self.COPY, **options}
        path, *_ = write_casa(tmp_path / "v.uvfits", self.TWO, **options)
        return path

    @staticmethod
    def untouched(path: Path) -> VisibilitySet:
        """The read, which must warn of nothing and mask no copy."""
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.filterwarnings("ignore", ".*BUNIT")
            data = read_uvtable(path, stokes="I")
        assert "n_padding_copy" not in data.meta
        return data

    def test_different_data_in_the_pattern_are_kept(self, tmp_path: Path) -> None:
        """A complete group, then one lacking the first window: CASA copies nothing."""
        absent = np.zeros((30, 2), dtype=bool)
        absent[15, 0] = True
        data = self.untouched(self.turned(tmp_path, absent=absent, copies=()))
        assert (~data.mask).sum() == 59 * 4

    @pytest.mark.parametrize(
        "place",
        [(0, 0, 2), (3, 1, 0), (2, 1, 1), (1, 0, 2)],
        ids=["weight", "real", "imaginary", "other-weight"],
    )
    def test_the_whole_block_is_compared(self, tmp_path: Path, place: tuple[int, ...]) -> None:
        def change(cube: np.ndarray) -> None:
            cube[(14, 0, 0, 1, *place)] += 0.5

        data = self.untouched(edited(self.turned(tmp_path), change))
        assert (~data.mask).sum() == 31 * 4

    def test_equal_values_with_another_weight_do_not_recur(self, tmp_path: Path) -> None:
        def change(cube: np.ndarray) -> None:
            cube[20, :, :, 1] = cube[15, :, :, 1]
            cube[20, :, :, 1, :, :, 2] = 7.0

        with pytest.warns(UserWarning, match="padwithflags"):
            read_uvtable(edited(self.turned(tmp_path), change), stokes="I")

    def test_one_window_in_each_group_is_data(self, tmp_path: Path) -> None:
        """Equal blocks of the first window: no group can have received a row there."""
        absent = np.zeros((30, 2), dtype=bool)
        absent[:, 1] = True
        data = self.untouched(self.turned(tmp_path, absent=absent, copies=((3, 0),)))
        assert (~data.mask).sum() == 30 * 4

    @pytest.mark.parametrize("group", [14, 28])
    def test_every_copy_is_found(self, tmp_path: Path, group: int) -> None:
        """Two copies, one of them in the last group but one."""
        absent = np.zeros((30, 2), dtype=bool)
        absent[[3, 4, group, group + 1], [1, 0, 1, 0]] = True
        path = self.turned(tmp_path, absent=absent, copies=((3, 1), (group, 1)))
        with pytest.warns(UserWarning, match="2 row"):
            data = read_uvtable(path, stokes="I")
        assert data.meta["n_padding_copy"] == 8
        assert (~data.mask).sum() == 56 * 4

    def test_the_receiving_groups_own_row_may_be_zero(self, tmp_path: Path) -> None:
        absent = self.TURNS.copy()
        absent[14, 0] = True
        with pytest.warns(UserWarning, match="padwithflags"):
            data = read_uvtable(self.turned(tmp_path, absent=absent), stokes="I")
        assert data.meta["n_padding_copy"] == 4
        assert (~data.mask).sum() == 29 * 4

    def test_an_autocorrelation_group_is_passed_over(self, tmp_path: Path) -> None:
        pairs = ((1, 2), (1, 3), (2, 2), (2, 3), (2, 4), (3, 4))  # group 14 is (2, 2)

        def change(cube: np.ndarray) -> None:
            cube[[14, 15], :, :, 1, :, :, :2] = 1.0

        self.untouched(edited(self.turned(tmp_path, pairs=pairs), change))

    def ambiguous(self, tmp_path: Path, kind: str) -> tuple[Path, int]:
        """A file that cannot be judged, and the samples it holds if nothing is masked."""
        if kind == "one (u, v)":
            return self.turned(tmp_path, repeat_uv=(14,)), 31 * 4
        if kind == "constant, no copy":
            # One baseline's worth of values: a complete group, then one lacking a window.
            absent = np.zeros((30, 2), dtype=bool)
            absent[15, 0] = True
            path = self.turned(tmp_path, absent=absent, copies=())

            def constant(cube: np.ndarray) -> None:
                there = cube[..., 2] != 0
                cube[..., 0][there], cube[..., 1][there] = 1.0, 0.0

            return edited(path, constant), 59 * 4

        def change(cube: np.ndarray) -> None:
            if kind == "recurs":
                cube[20, :, :, 1] = cube[15, :, :, 1]
            elif kind == "recurs in the other window":
                cube[5, :, :, 0] = cube[15, :, :, 1]
            elif kind == "recurs, with a NaN":
                cube[[14, 15], :, :, 1, 0, 0, 0] = np.nan
                cube[20, :, :, 1] = cube[15, :, :, 1]
            else:  # visibilities that are all zero
                cube[[14, 15], :, :, 1, :, :, :2] = 0.0

        samples = 31 * 4 - (2 if kind == "recurs, with a NaN" else 0) * 4
        return edited(self.turned(tmp_path), change), samples

    @pytest.mark.parametrize(
        "kind",
        [
            "one (u, v)",
            "constant, no copy",
            "recurs",
            "recurs in the other window",
            "all zero",
        ],
    )
    def test_what_cannot_be_judged_is_the_users_to_decide(self, tmp_path: Path, kind: str) -> None:
        path, samples = self.ambiguous(tmp_path, kind)
        for options in ({}, {"padding_copy": "refuse"}):
            with pytest.raises(UVTableError, match=r"padding_copy='keep'.*padding_copy='mask'"):
                read_uvtable(path, stokes="I", **options)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.filterwarnings("ignore", ".*BUNIT")
            kept = read_uvtable(path, stokes="I", padding_copy="keep")
        assert (~kept.mask).sum() == samples
        assert "n_padding_copy" not in kept.meta
        with pytest.warns(UserWarning, match="padding_copy='mask' masks 1 row"):
            masked = read_uvtable(path, stokes="I", padding_copy="mask")
        assert (~masked.mask).sum() == samples - 4
        assert masked.meta["n_padding_copy"] == 4

    def test_a_nan_does_not_hide_a_recurrence(self, tmp_path: Path) -> None:
        path, _ = self.ambiguous(tmp_path, "recurs, with a NaN")
        with pytest.raises(UVTableError, match="padding_copy"):
            read_uvtable(path, stokes="I")

    def test_an_unknown_choice_and_a_table_are_refused(self, tmp_path: Path) -> None:
        with pytest.raises(UVTableError, match="padding_copy='drop' is not known"):
            read_uvtable(self.turned(tmp_path), stokes="I", padding_copy="drop")
        table = tmp_path / "v.txt"
        table.write_text("1 2 3 4 5\n")
        with pytest.raises(UVTableError, match="padding_copy= applies to UVFITS"):
            read_uvtable(table, uv_unit="m", padding_copy="keep")


class TestAntennas:
    def test_more_than_255_antennas(self, tmp_path: Path) -> None:
        """ANTENNA1 and ANTENNA2 take the place of BASELINE."""
        names = tuple(f"T{i:03d}".encode() for i in range(260))
        path, *_ = write_casa(
            tmp_path / "v.uvfits", names=names, pairs=((1, 1), (1, 2), (3, 260), (258, 260))
        )
        data = read_uvtable(path, stokes="XX")
        labels = data.extra_coords["baseline"][:16:4]
        assert list(labels) == ["T000-T000", "T000-T001", "T002-T259", "T257-T259"]
        assert data.meta["n_autocorrelation"] == 5 * 4
        np.testing.assert_array_equal(data.mask[:16], [True] * 4 + [False] * 12)

    def test_a_table_per_observation(self, tmp_path: Path) -> None:
        path, *_ = write_casa(tmp_path / "v.uvfits", observations=2)
        data = read_uvtable(path, stokes="I")
        assert data.extra_coords["baseline"][0] == "A001-A002"

    def test_names_that_do_not_name_one_antenna(self, tmp_path: Path) -> None:
        names = (b"W09\0!", b"", b"E02", b"E02")
        path, *_ = write_casa(tmp_path / "v.uvfits", names=names)
        data = read_uvtable(path, stokes="I")
        labels = data.extra_coords["baseline"][: 6 * 4 : 4]
        assert list(labels) == ["W09-2", "W09-3", "W09-4", "2-3", "2-4", "3-4"]


@pytest.mark.parametrize("multisource", [True, False])
def test_the_target_is_the_source(tmp_path: Path, multisource: bool) -> None:
    path, *_ = write_casa(tmp_path / "v.uvfits", multisource=multisource)
    assert read_uvtable(path, stokes="I").meta["target"] == "field0"
