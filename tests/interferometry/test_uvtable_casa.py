"""``read_uvtable`` against files CASA's ``exportuvfits`` wrote (W8.12). Optional.

Skipped unless one of these holds:

* ``AMPERE_CASA_UVFITS`` names a directory that ``casa/generate.py`` has filled
  (CASA normally lives in an environment of its own, so this is the usual way);
* ``casatasks`` is importable here, when the files are made in a temporary
  directory.

The truth is never the reader's: it is the measurement set's own columns, read
back by CASA's table tool, or the closed-form visibility of the simulated sky.
``test_uvtable.py`` holds the always-on counterparts, on synthetic files in the
layout pinned here.
"""

from __future__ import annotations

import importlib.util
import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pytest
from astropy.io import fits

from ampere.core import Image
from ampere.interferometry import BinaryVisibilities, FourierSample, VisibilitySet, read_uvtable
from ampere.interferometry.uvtable import UVTableError

from .test_uvtable_casa_layout import ALMA_BAND, write_casa

GENERATOR = Path(__file__).parent / "casa" / "generate.py"
VARIABLE = "AMPERE_CASA_UVFITS"

pytestmark = [
    pytest.mark.skipif(
        VARIABLE not in os.environ and importlib.util.find_spec("casatasks") is None,
        reason=f"needs casatasks, or {VARIABLE} naming a directory made by {GENERATOR.name}",
    ),
    # CASA states no unit in most files; TestLayout checks the warning itself.
    pytest.mark.filterwarnings("ignore:.*BUNIT"),
    # The comparison with CASA's columns reads them as they stand.
    pytest.mark.filterwarnings("ignore:.*conjugate=False contradicts the header"),
]

C = 299792458.0
ARCSEC = np.pi / 180.0 / 3600.0
#: CASA correlation codes, to names.
CORRELATIONS = {5: "RR", 6: "RL", 7: "LR", 8: "LL", 9: "XX", 10: "XY", 11: "YX", 12: "YY"}


@pytest.fixture(scope="module")
def files(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if VARIABLE in os.environ:
        return Path(os.environ[VARIABLE])
    root = tmp_path_factory.mktemp("casa")
    subprocess.run([sys.executable, str(GENERATOR), str(root)], check=True, cwd=root)
    return root


def entry(files: Path, name: str) -> dict[str, Any]:
    return json.loads((files / "manifest.json").read_text())[name]


def read(
    files: Path, name: str, stokes: str | None = None, conjugate: bool | None = None
) -> VisibilitySet:
    """The file as a user reads it, with no keyword, unless *conjugate* is given."""
    return read_uvtable(files / f"{name}.uvfits", stokes=stokes, conjugate=conjugate)


def selected(options: dict[str, Any], truth: Any) -> tuple[list[int], slice]:
    """The spectral windows and channels an export's ``spw`` option took."""
    count = sum(1 for key in truth.files if key.startswith("freq"))
    chosen, _, channels = str(options.get("spw", "*")).partition(":")
    windows = list(range(count)) if chosen in ("*", "") else [int(s) for s in chosen.split(",")]
    if not channels:
        return windows, slice(None)
    first, last = (int(c) for c in channels.split("~"))
    return windows, slice(first, last + 1)


def combine(vis: np.ndarray, weight: np.ndarray, good: np.ndarray) -> tuple[np.ndarray, ...]:
    """The weighted mean of two hands, its weight, whether it is good, and the larger hand."""
    w = np.where(good, weight, 0.0)
    total = w[..., 0] + w[..., 1]
    safe = np.where(total > 0, total, 1.0)
    a, b = np.where(good, vis, 0.0)[..., 0], np.where(good, vis, 0.0)[..., 1]
    largest = np.maximum(np.abs(a), np.abs(b))
    return (a * w[..., 0] + b * w[..., 1]) / safe, total, total > 0, largest


def antenna_index(truth: Any, *, stations: bool) -> dict[str, int]:
    """The label the reader should give each row of the ``ANTENNA`` table, to that row."""
    names = [str(n) for n in truth["antenna"]]
    pads = [str(n) for n in truth["station"]]
    used = pads if stations and len(set(pads)) > 1 else names
    used = [n[:8].strip() for n in used]
    bare = [re.sub(r"^\D+", "", n) if "VLA" in str(truth["telescope"][0]) else n for n in names]
    numbered = all(n.isdigit() for n in bare)
    numbers = [int(n) if numbered else i + 1 for i, n in enumerate(bare)]
    return {(n if n and used.count(n) == 1 else str(numbers[i])): i for i, n in enumerate(used)}


def expected(files: Path, name: str, got: VisibilitySet, stokes: str | None) -> dict[str, Any]:
    """What the measurement set holds for each sample of *got*, matched by time and baseline."""
    truth = np.load(files / f"{name}.npz")
    options = entry(files, name)["options"]
    windows, channels = selected(options, truth)
    index = antenna_index(truth, stations=options.get("writestation") is not False)
    n_chan = truth[f"freq{windows[0]}"][channels].size
    step = n_chan * len(windows)
    labels = got.extra_coords["baseline"][::step]
    pair = _pairs(labels, index)
    first, second = np.array([pair[label] for label in labels]).T
    times = np.unique(np.concatenate([truth[f"time{d}"] for d in windows if f"time{d}" in truth]))
    seconds = got.extra_coords["mjd"][::step] * 86400.0
    at = np.clip(np.searchsorted(times, seconds), 1, max(times.size - 1, 1))
    at = np.where(
        np.abs(times[at - 1] - seconds) < np.abs(times[at % times.size] - seconds), at - 1, at
    )
    at = np.minimum(at, times.size - 1)
    assert np.abs(times[at] - seconds).max() < 0.02
    base = len(truth["antenna"])
    wanted = (at * base + first) * base + second

    shape = (labels.size, len(windows), n_chan)
    out: dict[str, Any] = {
        "uvw": np.zeros((*shape, 3)),
        "vis": np.zeros(shape, dtype=complex),
        "weight": np.zeros(shape),
        "good": np.zeros(shape, dtype=bool),
        "size": np.zeros(shape),
        "frequency": np.zeros(shape),
    }
    rows = 0
    for w, d in enumerate(windows):
        frequency = truth[f"freq{d}"]
        out["frequency"][:, w] = frequency[channels]
        if f"time{d}" not in truth:
            continue
        take = np.ones(truth[f"time{d}"].size, dtype=bool)
        if options.get("field"):
            take = truth[f"field{d}"] == int(options["field"])
        moment = np.searchsorted(times, truth[f"time{d}"][take])
        key = (moment * base + truth[f"a1{d}"][take]) * base + truth[f"a2{d}"][take]
        assert np.unique(key).size == key.size
        order = np.argsort(key)
        place = np.minimum(np.searchsorted(key[order], wanted), key.size - 1)
        found = key[order][place] == wanted
        rows += int(found.sum())
        assert found.sum() == key.size  # every row of the measurement set is in the file
        row = np.flatnonzero(take)[order][place]
        out["uvw"][:, w] = truth[f"uvw{d}"][row][:, None] * frequency[channels][:, None] / C
        hands = [CORRELATIONS[c] for c in truth[f"corr{d}"]]
        # numpy sees (row, channel, correlation).
        vis = truth[f"data{d}"][row][:, channels].astype(complex)
        flags = truth[f"flag{d}"][row][:, channels] | truth[f"flag_row{d}"][row][:, None, None]
        if f"wtsp{d}" in truth:
            weight = truth[f"wtsp{d}"][row][:, channels].astype(float)
        else:  # exportuvfits spreads WEIGHT over the channels of the window
            weight = truth[f"weight{d}"][row][:, None, :] / frequency.size * np.ones(vis.shape)
        good = ~flags & (weight > 0) & np.isfinite(vis) & found[:, None, None]
        good &= (first != second)[:, None, None]
        if stokes == "I":
            both = [hands.index(h) for h in (("XX", "YY") if "XX" in hands else ("RR", "LL"))]
            one = combine(vis[..., both], weight[..., both], good[..., both])
        else:
            i = hands.index(stokes) if stokes else 0
            one = vis[..., i], weight[..., i], good[..., i], np.abs(vis[..., i])
        for key, values in zip(("vis", "weight", "good", "size"), one, strict=True):
            out[key][:, w] = values
    assert rows > 0
    seen = out["good"].any(axis=(0, 2))
    empty = ~(np.abs(out["vis"]) > 0).any(axis=(0, 2))
    assert not (seen & empty).any(), "a window of zeros would agree with anything"
    return {k: v.reshape(-1, 3) if k == "uvw" else v.reshape(-1) for k, v in out.items()}


def _pairs(labels: np.ndarray, index: dict[str, int]) -> dict[str, list[int]]:
    """Antenna indices of each ``A-B`` label; names may themselves hold a hyphen."""
    out = {}
    for label in np.unique(labels):
        parts = str(label).split("-")
        splits = [("-".join(parts[:i]), "-".join(parts[i:])) for i in range(1, len(parts))]
        (match,) = [s for s in splits if s[0] in index and s[1] in index]
        out[label] = [index[m] for m in match]
    return out


def check(files: Path, name: str, stokes: str | None = None) -> VisibilitySet:
    """Case 1: every sample of the file against the measurement set, to single precision."""
    got = read(files, name, stokes, conjugate=False)
    want = expected(files, name, got, stokes)
    good = want["good"]
    np.testing.assert_array_equal(~got.mask, good)
    np.testing.assert_allclose(got.spectral_axis.values, C / want["frequency"] * 1e6, rtol=1e-9)
    longest = np.abs(want["uvw"]).max()
    np.testing.assert_allclose(got.u.values[good], want["uvw"][good, 0], atol=2e-7 * longest)
    np.testing.assert_allclose(got.v.values[good], want["uvw"][good, 1], atol=2e-7 * longest)
    size = want["size"][good]  # of the hands: their mean may nearly cancel
    assert (np.abs(got.visibility[good] - want["vis"][good]) <= 3e-7 * size + 1e-12).all()
    np.testing.assert_allclose(got.uncertainty[good], want["weight"][good] ** -0.5, rtol=3e-7)
    np.testing.assert_array_equal(
        read(files, name, stokes).visibility[good], np.conj(got.visibility[good])
    )
    return got


def point(data: VisibilitySet, source: dict[str, Any]) -> np.ndarray:
    """The package's own closed-form model of a point at *source*'s offset.

    A pair whose primary has a flux 1e-12 of the secondary's: the secondary is
    what sits off the phase centre.
    """
    x, y = source["offset"]
    model = BinaryVisibilities.from_observed(
        data,
        separation=float(np.hypot(x, y)) * 1e3,
        position_angle=float(np.arctan2(x, y)),
        flux_ratio=1e12,
        flux=source["flux"][0],
        component_fwhm=1e-6,
    )
    return model.evaluate()["vis"].visibility


def with_uv(data: VisibilitySet, ucoord: np.ndarray, vcoord: np.ndarray) -> VisibilitySet:
    return VisibilitySet(
        ucoord, vcoord, data.spectral_axis.values * u.micron, data.visibility, unit=u.Jy
    )


#: Exports with a sky, and the products they hold.
ROUND_TRIPS = [
    *[(n, ("I", "XX", "YY")) for n in ("centre", "east", "north", "both", "gaussian", "sloped")],
    *[(n, ("I", "XX", "YY")) for n in ("four", "four_padded", "four_one", "four_subset")],
    ("four_channels", ("I",)),
    *[(f"{n}_padded", ("I", "XX")) for n in ("staggered", "alternating", "gaps", "triple")],
    ("vla_four", ("I", "RR", "LL")),
    *[(n, ("I", "XX")) for n in ("continuum", "continuum_one")],
    ("vla_continuum", ("I", "RR")),
    ("unequal_nchan_one", ("I",)),
    *[(n, ("I", "YY")) for n in ("falling", "mixed", "iram_pdb_one")],
    ("vla_falling", ("I",)),
    ("linear2", ("I", "XX", "YY")),
    ("linear4", ("I", "XX", "XY", "YX", "YY")),
    ("circular2", ("I", "RR", "LL")),
    ("circular4", ("I", "RR", "RL", "LR", "LL")),
    ("single", (None, "YY")),
    *[(n, ("I", "XX", "YY")) for n in ("flags", "zero_weight")],
    *[(n, ("I", "XX")) for n in ("noise_weight", "noise_spectrum")],
    *[
        (f"noise_statwt_{n}{s}", ("I", "XX"))
        for n in ("data", "corrected")
        for s in ("", "_spectrum")
    ],
    *[(n, ("I",)) for n in ("single_source", "antenna_names", "scans", "auto", "executions")],
    *[(n, ("I",)) for n in ("fields_first", "fields_second", "vla_names", "unitless")],
    *[(n, (None, "XX")) for n in ("many60", "many255", "many260")],
    ("casa_simulated", ("I", "XX", "YY")),
]


@pytest.mark.parametrize(
    ("name", "stokes"), [(n, s) for n, products in ROUND_TRIPS for s in products]
)
def test_round_trip(files: Path, name: str, stokes: str | None) -> None:
    check(files, name, stokes)


class TestSky:
    """Cases 2, 3 and 5: a known sky comes back where it was put."""

    @pytest.mark.parametrize(
        "name",
        ["centre", "east", "north", "both", "four", "vla_four", "continuum", "mixed", "scans"],
    )
    def test_a_point_source_is_where_it_was_simulated(self, files: Path, name: str) -> None:
        source = entry(files, name)["source"]
        data = read(files, name, "I")
        x, y = (o * ARCSEC for o in source["offset"])
        phase = -2j * np.pi * (data.u.values * x + data.v.values * y)
        np.testing.assert_allclose(data.visibility, source["flux"][0] * np.exp(phase), atol=1e-4)
        np.testing.assert_allclose(data.visibility, point(data, source), atol=1e-4)

    @pytest.mark.parametrize(
        ("name", "products"),
        [
            ("linear4", {"XX": 1.2, "YY": 0.8, "XY": 0.1 + 0.05j, "YX": 0.1 - 0.05j, "I": 1.0}),
            ("circular4", {"RR": 1.05, "LL": 0.95, "RL": 0.2 + 0.1j, "LR": 0.2 - 0.1j, "I": None}),
        ],
    )
    def test_each_product_of_a_polarised_source(
        self, files: Path, name: str, products: dict[str, complex | None]
    ) -> None:
        """Stokes (1, 0.2, 0.1, 0.05): I + Q, I - Q, U + iV; I + V, I - V, Q + iU."""
        source = entry(files, name)["source"]
        for stokes, flux in products.items():
            data = read(files, name, stokes)
            shape = point(data, source)
            if flux is None:  # the hands' weights differ, so the mean lies between them
                amplitude = np.abs(data.visibility)
                assert amplitude.min() >= 0.95 - 1e-4
                assert amplitude.max() <= 1.05 + 1e-4
            elif stokes == "I":
                ratio = data.visibility / shape
                np.testing.assert_allclose(ratio.imag, 0.0, atol=1e-4)
                assert ratio.real.min() >= 0.8 - 1e-4
                assert ratio.real.max() <= 1.2 + 1e-4
            else:
                np.testing.assert_allclose(data.visibility, np.conj(flux) * shape, atol=1e-4)

    def test_every_wrong_convention_would_show(self, files: Path) -> None:
        source = entry(files, "both")["source"]
        data = read(files, "both", "I")
        uu, vv = data.u.values, data.v.values
        wrong = {
            "conjugated": with_uv(data, -uu, -vv),
            "u reversed": with_uv(data, -uu, vv),
            "v reversed": with_uv(data, uu, -vv),
            "u and v exchanged": with_uv(data, vv, uu),
        }
        for label, other in wrong.items():
            assert np.abs(point(other, source) - data.visibility).max() > 1.0, label
        stands = read(files, "both", "I", conjugate=False)
        assert np.abs(point(stands, source) - stands.visibility).max() > 1.0

    def test_the_dirty_image_recipe_and_casas_own_image_agree(self, files: Path) -> None:
        """The recipe of the documentation page, and ``tclean``'s peak."""
        data = read(files, "both", "I")
        offsets = np.arange(-2000, 2001, 100)  # mas
        weighted = data.visibility / data.uncertainty**2
        mas = ARCSEC / 1e3
        lines = np.outer(offsets, data.u.values)
        image = [
            (np.exp(2j * np.pi * mas * (lines + y * data.v.values)) @ weighted).real
            for y in offsets
        ]
        north, east = np.unravel_index(np.argmax(image), (offsets.size, offsets.size))
        found = np.array([offsets[east], offsets[north]]) / 1e3
        np.testing.assert_allclose(found, entry(files, "both")["source"]["offset"])
        np.testing.assert_allclose(entry(files, "both")["tclean_peak"], found, atol=0.01)

    def test_an_ellipse_has_its_position_angle(self, files: Path) -> None:
        source = entry(files, "gaussian")["source"]
        data = read(files, "gaussian", "I")
        major, minor, angle = source["shape"]
        flux = source["flux"][0]

        def closed(degrees: float) -> np.ndarray:
            s, c = np.sin(np.deg2rad(degrees)), np.cos(np.deg2rad(degrees))
            along = data.u.values * s + data.v.values * c
            across = data.u.values * c - data.v.values * s
            size = (major * along) ** 2 + (minor * across) ** 2
            return flux * np.exp(-(np.pi**2) * ARCSEC**2 * size / (4.0 * np.log(2.0)))

        np.testing.assert_allclose(data.visibility, closed(angle), atol=1e-4)
        for wrong in (-angle, 90.0 - angle, 90.0 + angle):
            assert np.abs(closed(wrong) - data.visibility).max() > 0.1

        # The package's own transform of an image with x east and y north.
        grid = np.linspace(-3000.0, 3000.0, 151)  # mas
        x, y = np.meshgrid(grid, grid, indexing="ij")
        s, c = np.sin(np.deg2rad(angle)), np.cos(np.deg2rad(angle))
        size = ((x * s + y * c) / major) ** 2 + ((x * c - y * s) / minor) ** 2
        brightness = np.exp(-4.0 * np.log(2.0) * size / 1e6)
        cell = (grid[1] - grid[0]) ** 2 * (ARCSEC / 1e3) ** 2
        image = Image(
            grid * u.mas,
            grid * u.mas,
            brightness * flux / (brightness.sum() * cell),
            unit=u.Jy / u.sr,
        )
        step = FourierSample.from_observed(data, field_of_view=6000.0)
        np.testing.assert_allclose(step.apply(image, {}).visibility, data.visibility, atol=2e-3)

    @pytest.mark.parametrize(("name", "sign"), [("sloped", 1), ("falling", -1)])
    def test_the_spectrum_keeps_its_order(self, files: Path, name: str, sign: int) -> None:
        source = entry(files, name)["source"]
        data = read(files, name, "I")
        frequency = C / data.spectral_axis.values * 1e6
        assert (np.sign(np.diff(frequency[:4])) == sign).all()
        want = (frequency / 230e9) ** source["index"]
        np.testing.assert_allclose(data.visibility, point(data, source) * want, atol=1e-4)


class TestWindows:
    """Case 4: what several spectral windows become."""

    def test_the_ifs_are_the_windows_in_order(self, files: Path) -> None:
        data = read(files, "four", "I")
        frequency = C / data.spectral_axis.values[:16:4] * 1e6
        np.testing.assert_allclose(frequency, [230e9, 244e9, 218e9, 232e9], rtol=1e-12)

    @pytest.mark.parametrize(
        "name",
        ["unequal_nchan", "unequal_nchan_separate", "unequal_width", "unequal_width_separate"],
    )
    def test_casa_refuses_unequal_windows(self, files: Path, name: str) -> None:
        assert entry(files, name)["error"] is not None
        assert not (files / f"{name}.uvfits").exists()

    @pytest.mark.parametrize("name", ["four_separate", "staggered_separate"])
    def test_uncombined_windows_are_refused(self, files: Path, name: str) -> None:
        with pytest.raises(UVTableError, match="combinespw=True"):
            read(files, name, "I")

    def test_the_partial_file_of_a_failed_export_is_refused(self, files: Path) -> None:
        """CASA leaves a file behind when it stops part of the way."""
        assert entry(files, "staggered")["error"] is not None
        with pytest.raises(UVTableError, match="no AIPS FQ table"):
            read(files, "staggered", "I")

    @pytest.mark.parametrize(
        ("name", "parts", "copies"),
        [
            ("staggered", ("first", "second"), 1),
            ("alternating", ("first", "second"), 2),
            ("gaps", ("first", "second"), 2),
            ("triple", ("first", "second", "third"), 2),
        ],
    )
    def test_a_padded_export_reads_as_the_unpadded(
        self, files: Path, name: str, parts: tuple[str, ...], copies: int
    ) -> None:
        """W8.35: CASA writes some rows twice; the reader masks the copy.

        The unpadded export of the same measurement set is one file per window.
        """
        with pytest.warns(UserWarning, match="padwithflags"):
            data = read(files, f"{name}_padded", "I")
        assert data.meta["n_padding_copy"] == copies * 4

        def samples(sets: list[VisibilitySet]) -> np.ndarray:
            table = np.concatenate(
                [
                    np.stack(
                        [
                            x.u.values,
                            x.v.values,
                            x.spectral_axis.values,
                            x.visibility.real,
                            x.visibility.imag,
                            x.uncertainty,
                        ],
                        axis=1,
                    )[~x.mask]
                    for x in sets
                ]
            )
            return table[np.lexsort(table.T[::-1])]

        separate = [read(files, f"{name}_{part}", "I") for part in parts]
        np.testing.assert_allclose(samples([data]), samples(separate), rtol=1e-6, atol=1e-6)

    def test_channel_directions_the_file_states_wrongly_are_refused(self, files: Path) -> None:
        with pytest.raises(UVTableError, match="direction of the channels"):
            read(files, "vla_mixed", "I")

    def test_frequencies_casa_does_not_write_are_refused(self, files: Path) -> None:
        with pytest.raises(UVTableError, match="IRAM"):
            read(files, "iram_pdb", "I")


class TestWeights:
    """Case 7: a weight is the inverse variance of each of the two parts."""

    @staticmethod
    def chi_square(files: Path, name: str) -> float:
        data = read(files, name, "XX")
        residual = data.visibility - point(data, entry(files, name)["source"])
        parts = np.concatenate([residual.real, residual.imag])
        return float(np.mean((parts / np.tile(data.uncertainty, 2)) ** 2))

    @pytest.mark.parametrize(
        "name",
        ["noise_spectrum", "noise_statwt_data_spectrum", "noise_statwt_corrected_spectrum"],
    )
    def test_a_weight_spectrum_gives_unit_scatter(self, files: Path, name: str) -> None:
        assert self.chi_square(files, name) == pytest.approx(1.0, abs=0.05)

    @pytest.mark.parametrize("name", ["noise_weight", "noise_statwt_corrected"])
    def test_without_one_casa_divides_by_the_channels(self, files: Path, name: str) -> None:
        """``exportuvfits`` writes ``WEIGHT / nchan``, so sigma is sqrt(16) too large."""
        assert self.chi_square(files, name) == pytest.approx(1.0 / 16.0, rel=0.05)

    def test_statwt_on_data_does_not_reach_the_file(self, files: Path) -> None:
        """It sets SIGMA; WEIGHT is still the 1 it was, which is what is exported."""
        data = read(files, "noise_statwt_data", "XX")
        np.testing.assert_allclose(data.uncertainty, 4.0)


class TestLayout:
    """Case 8 and what the container says of the file."""

    @pytest.mark.parametrize("name", ["fields", "fields_single_source"])
    def test_two_fields_are_refused(self, files: Path, name: str) -> None:
        with pytest.raises(UVTableError, match="2 sources"):
            read(files, name, "I")

    @pytest.mark.parametrize(
        ("name", "target"),
        [("both", "field0"), ("single_source", "field0"), ("fields_second", "field1")],
    )
    def test_the_target_is_the_field(self, files: Path, name: str, target: str) -> None:
        assert read(files, name, "I").meta["target"] == target

    @pytest.mark.parametrize("name", ["auto", "many260"])
    def test_autocorrelations_are_masked(self, files: Path, name: str) -> None:
        truth = np.load(files / f"{name}.npz")
        count = int((truth["a10"] == truth["a20"]).sum()) * truth["freq0"].size
        data = read(files, name, "XX")
        assert count > 0
        assert data.meta["n_autocorrelation"] == count

    @pytest.mark.parametrize(
        ("name", "label"),
        [
            ("both", "A001-A002"),
            ("antenna_names", "DA41-DA42"),
            ("vla_names", "ea03-ea28"),
            ("executions", "A001-A002"),
            ("many255", "T000-T001"),
        ],
    )
    def test_labels(self, files: Path, name: str, label: str) -> None:
        stokes = "XX" if name == "many255" else "I"
        assert read(files, name, stokes).extra_coords["baseline"][0] == label

    def test_no_keyword_is_needed(self, files: Path) -> None:
        path = files / "both.uvfits"
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            native = read_uvtable(path, stokes="I")
            stated = read_uvtable(path, stokes="I", convention="casa")
        assert ["BUNIT" in str(w.message) for w in caught] == [True, True]
        assert native.meta["convention"] == "casa"
        assert native.meta["convention_source"] == "header"
        assert native.meta["conjugated"] is True
        np.testing.assert_array_equal(stated.visibility, native.visibility)
        with pytest.warns(UserWarning, match="^ampere: .*contradicts the header"):
            read_uvtable(path, stokes="I", convention="ampere")


@pytest.mark.parametrize(
    ("name", "windows", "options"),
    [
        ("both", ALMA_BAND, {}),
        ("single_source", ALMA_BAND, {"multisource": False}),
        ("linear4", ALMA_BAND, {"codes": (-5, -6, -7, -8)}),
        ("continuum", ((230.0e9,), (244.0e9,), (218.0e9,)), {}),
        ("vla_four", None, {"codes": (-1, -2), "telescope": "VLA"}),
        ("mixed", (*ALMA_BAND, (244.0e9, 243.5e9, 243.0e9, 242.5e9)), {}),
        ("iram_pdb", None, {"telescope": "IRAM_PDB"}),
    ],
)
def test_the_synthetic_layout_is_casas(
    files: Path, tmp_path: Path, name: str, windows: Any, options: dict[str, Any]
) -> None:
    """The always-on tests' writer against the real file: cards, parameters and tables."""
    if windows is None:
        truth = np.load(files / f"{name}.npz")
        windows = [truth[k] for k in sorted(truth.files) if k.startswith("freq")]
    path, *_ = write_casa(tmp_path / "synthetic.uvfits", windows, **options)
    with fits.open(path) as mine, fits.open(files / f"{name}.uvfits") as casas:
        skipped = {"GCOUNT", "DATE-OBS", "COMMENT", "HISTORY", "EPOCH", "BLOCKED", "", "RESTFREQ"}
        skipped |= {"OBSERVER", "SORTORD", "BSCALE", "BZERO"}
        for card in set(casas[0].header) - skipped:
            wanted = casas[0].header[card]
            if isinstance(wanted, float):
                wanted = pytest.approx(wanted, rel=1e-12)
            assert mine[0].header[card] == wanted, card
        assert mine[0].data.parnames == casas[0].data.parnames
        assert [h.name for h in mine[1:]] == [h.name for h in casas[1:]]
        ours, theirs = mine["AIPS FQ"], casas["AIPS FQ"]
        assert ours.columns.names == theirs.columns.names
        assert ours.columns.formats == theirs.columns.formats
        for column in theirs.columns.names:
            np.testing.assert_allclose(ours.data[column], theirs.data[column], err_msg=column)
        for table in ("AIPS AN", *(["AIPS SU"] if "AIPS SU" in mine else [])):
            for column in mine[table].columns:
                assert casas[table].columns[column.name].format == column.format


def real(files: Path) -> list[str]:
    listed = json.loads((files / "manifest.json").read_text())
    names = [n for n, e in listed.items() if n.startswith("real_") and e["error"] is None]
    if not names:
        pytest.skip("no real data in the directory")
    return names


def test_real_data_round_trip(files: Path) -> None:
    """Case 10: every ``real_*`` export in the directory, every product of each."""
    for name in real(files):
        truth = np.load(files / f"{name}.npz")
        hands = {CORRELATIONS[c] for c in truth["corr0"]}
        both = {"XX", "YY"} <= hands or {"RR", "LL"} <= hands
        for stokes in [*sorted(hands), *(["I"] if both else [])]:
            check(files, name, stokes)


def test_real_data_image(files: Path) -> None:
    """A real source is where ``tclean`` puts it, and not at its mirror position."""
    names = [n for n in real(files) if "tclean_peak" in entry(files, n)]
    if not names:
        pytest.skip("no real data was imaged")
    for name in names:
        data = read(files, name, "I")
        want = np.array(entry(files, name)["tclean_peak"])
        good = np.flatnonzero(~data.mask)[:: max(1, data.n_samples // 200_000)]
        weighted = data.visibility[good] / data.uncertainty[good] ** 2
        steps = np.arange(-4, 5) / 10.0
        near = want + np.stack(np.meshgrid(steps, steps), axis=-1).reshape(-1, 2)
        power = [
            float(
                (
                    np.exp(
                        2j * np.pi * ARCSEC * (data.u.values[good] * x + data.v.values[good] * y)
                    )
                    @ weighted
                ).real
            )
            for x, y in [*near, -want]
        ]
        assert np.abs(near[np.argmax(power[:-1])] - want).max() < 0.15, name
        assert max(power[:-1]) > 1.5 * power[-1], name
