"""The CASSIS reader against a real *Spitzer*/IRS product and rewritten copies of it (W8.10).

The file is HD 105's low-resolution spectrum (AOR 5295616), with provenance,
checksum and redistribution basis in ``tests/data/README.md``. The round-trip
rows hold the reader to the file's own structure; the selection, the other mask
branches and the refusals are exercised on copies rewritten with
``astropy.io.fits``.

The file is vendored; if the vendored copy is ever removed (one ``git rm``), the
fixture downloads the pinned copy to a cache and skips by name when offline. The
download route is exercised here with a patched opener, never over the network.
"""

from __future__ import annotations

import hashlib
import io
import os
import tempfile
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest
from astropy.io import fits

from ampere.spectroscopy import CASSISError, read_cassis
from ampere.spectroscopy.cassis import FLAG_COLUMNS

NAME = "cassis_yaaar_spcfw_5295616t.fits"
SHA256 = "205f6cbe95d76088438f97dc028d8bcc5b78b75b06cdebd57fcdfa0c5afd7340"
URL = (
    "https://raw.githubusercontent.com/ICSM/ampere/"
    f"a56ededfcf8b9124cfd794278c67ac688da3b45b/examples/star_disc/{NAME}"
)
VENDORED = Path(__file__).resolve().parents[1] / "data" / NAME

#: The file's own numbers (``tests/data/README.md``).
N_ROWS, N_SHARED, N_FLAGGED_ROWS = 387, 27, 91
#: A second real product, present in a checkout but not copied into ``tests/data``.
SECOND = (
    Path(__file__).resolve().parents[2]
    / "examples"
    / "test_data"
    / "cassis_yaaar_spcfw_14191360t.fits"
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _obtain(vendored: Path, cache: Path) -> Path:
    """The vendored file, or the pinned copy downloaded to *cache*; checksum-verified.

    A download is written to a temporary file in *cache* and moved into place
    only once its checksum matches, so no partial or wrong file is left behind.
    """
    if vendored.is_file():
        assert _sha256(vendored) == SHA256, f"{vendored} does not match tests/data/README.md"
        return vendored
    target = cache / NAME
    if target.is_file():
        if _sha256(target) != SHA256:
            target.unlink()
            pytest.fail(f"the cached {target} did not match the pinned SHA-256 and was removed")
        return target
    cache.mkdir(parents=True, exist_ok=True)
    try:
        with urllib.request.urlopen(URL, timeout=60) as response:
            content = response.read()
    except (urllib.error.URLError, OSError) as exc:
        pytest.skip(f"{NAME} is not vendored and could not be downloaded from {URL}: {exc}")
    with tempfile.NamedTemporaryFile(dir=cache, suffix=".part", delete=False) as handle:
        partial = Path(handle.name)
    try:
        partial.write_bytes(content)
        if _sha256(partial) != SHA256:
            pytest.fail(
                f"the download from {URL} does not match the pinned SHA-256; it was removed"
            )
        partial.replace(target)
    finally:
        partial.unlink(missing_ok=True)
    return target


@pytest.fixture(scope="module")
def sample() -> Path:
    cache = Path(os.environ.get("AMPERE_TEST_DATA", Path.home() / ".cache" / "ampere-test-data"))
    return _obtain(VENDORED, cache)


@pytest.fixture(scope="module")
def table(sample: Path) -> np.ndarray:
    return np.asarray(fits.getdata(sample), dtype=np.float64)


def _rewrite(sample: Path, out: Path, edit: Callable[[fits.PrimaryHDU], None]) -> Path:
    with fits.open(sample, memmap=False) as hdus:
        hdu = fits.PrimaryHDU(data=hdus[0].data.copy(), header=hdus[0].header.copy())
    edit(hdu)
    hdu.writeto(out, overwrite=True)
    return out


# ---------------------------------------------------------------------------
# The download route, offline
# ---------------------------------------------------------------------------


class TestTheDownloadRoute:
    def test_skips_by_name_when_offline(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def offline(*args: object, **kwargs: object) -> None:
            raise urllib.error.URLError("no network")

        monkeypatch.setattr(urllib.request, "urlopen", offline)
        with pytest.raises(pytest.skip.Exception, match=NAME):
            _obtain(tmp_path / "absent.fits", tmp_path / "cache")

    def test_fetches_the_pinned_url_and_checks_it(
        self, sample: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        asked: list[str] = []

        def opener(url: str, **kwargs: object) -> io.BytesIO:
            asked.append(url)
            return io.BytesIO(sample.read_bytes())

        monkeypatch.setattr(urllib.request, "urlopen", opener)
        got = _obtain(tmp_path / "absent.fits", tmp_path / "cache")
        assert asked == [URL] and got == tmp_path / "cache" / NAME
        assert list((tmp_path / "cache").iterdir()) == [got]

    def test_a_wrong_download_is_removed(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(urllib.request, "urlopen", lambda url, **kwargs: io.BytesIO(b"<html>"))
        with pytest.raises(pytest.fail.Exception, match="it was removed"):
            _obtain(tmp_path / "absent.fits", tmp_path / "cache")
        assert list((tmp_path / "cache").iterdir()) == []

    def test_a_damaged_cached_file_is_removed(self, tmp_path: Path) -> None:
        (tmp_path / NAME).write_bytes(b"partial")
        with pytest.raises(pytest.fail.Exception, match="was removed"):
            _obtain(tmp_path / "absent.fits", tmp_path)
        assert not (tmp_path / NAME).exists()


# ---------------------------------------------------------------------------
# The round trip
# ---------------------------------------------------------------------------


class TestTheRoundTrip:
    def test_the_orders_are_stitched(self, sample: Path, table: np.ndarray) -> None:
        spectrum = read_cassis(sample, mask_flags=())
        assert table.shape == (N_ROWS, 16)
        assert spectrum.n_samples == N_ROWS - N_SHARED
        assert spectrum.meta["n_duplicate"] == N_SHARED
        assert spectrum.spectral_axis.unit == u.micron
        assert u.Unit(spectrum.unit) == u.Jy
        axis = spectrum.spectral_axis.values
        assert np.array_equal(axis, np.unique(table[:, 0]))
        assert not spectrum.mask.any()
        # Each value and error is the file's, the nominal order where two share
        # a wavelength.
        order = np.asarray(spectrum.extra_coords["order"])
        module = np.asarray(spectrum.extra_coords["module"])
        for i in range(0, spectrum.n_samples, 37):
            (row,) = np.flatnonzero(
                (table[:, 0] == axis[i]) & (table[:, 8] == module[i]) & (table[:, 9] == order[i])
            )
            assert spectrum.values[i] == table[row, 1]
            assert spectrum.uncertainty[i] == table[row, 2]
        shared = [w for w in axis if (table[:, 0] == w).sum() > 1]
        assert len(shared) == N_SHARED
        assert np.all(order[np.isin(axis, shared)] != 3)

    def test_flag1_does_not_mask_by_default(self, sample: Path) -> None:
        spectrum = read_cassis(sample)
        assert spectrum.meta["mask_flags"] == ["status", "flag2", "flag3"]
        assert spectrum.meta["n_masked"] == spectrum.meta["n_flagged"] == 0
        assert not spectrum.mask.any()
        assert np.any(np.asarray(spectrum.extra_coords["flag1"]) != 0)

    def test_every_flag_masks_when_asked(self, sample: Path, table: np.ndarray) -> None:
        assert np.any(table[:, 11:15] != 0, axis=1).sum() == N_FLAGGED_ROWS
        spectrum = read_cassis(sample, mask_flags=FLAG_COLUMNS)
        flag = np.asarray(spectrum.extra_coords["flag1"])
        assert np.array_equal(spectrum.mask, flag != 0)
        assert spectrum.meta["n_masked"] == spectrum.meta["n_flagged"] == spectrum.mask.sum()
        assert np.all(spectrum.values[spectrum.mask] == 0.0)
        assert np.all(spectrum.uncertainty[spectrum.mask] == 1.0)
        # An unmasked sample wins over a masked one at a shared wavelength, so
        # fewer are masked than the file has flagged rows. Always preferring
        # the nominal order would mask 84.
        assert spectrum.mask.sum() == 80

    def test_an_unmasked_bonus_sample_wins_over_a_masked_nominal_one(
        self, sample: Path, table: np.ndarray
    ) -> None:
        rows = table[np.abs(table[:, 0] - 8.06) < 0.005]
        (nominal,) = rows[rows[:, 9] != 3]
        (bonus,) = rows[rows[:, 9] == 3]
        assert nominal[12] != 0 and bonus[12] == 0 and nominal[1] != bonus[1]
        for flags, row in ((FLAG_COLUMNS, bonus), ((), nominal)):
            spectrum = read_cassis(sample, mask_flags=flags)
            (i,) = np.flatnonzero(spectrum.spectral_axis.values == bonus[0])
            assert not spectrum.mask[i]
            assert (spectrum.values[i], spectrum.uncertainty[i]) == (row[1], row[2])
            assert np.asarray(spectrum.extra_coords["order"])[i] == row[9]

    def test_the_meta_counts_the_bonus_samples(self, sample: Path) -> None:
        for flags, count in ((FLAG_COLUMNS, 5), ((), 1)):
            spectrum = read_cassis(sample, mask_flags=flags)
            assert spectrum.meta["n_bonus_order"] == count
            assert (np.asarray(spectrum.extra_coords["order"]) == 3).sum() == count

    def test_mask_flags_chooses_the_columns(self, sample: Path) -> None:
        spectrum = read_cassis(sample, mask_flags=("status", "flag2", "flag3"))
        assert not spectrum.mask.any()
        assert spectrum.meta["mask_flags"] == ["status", "flag2", "flag3"]
        assert read_cassis(sample, mask_flags="flag1").mask.any()

    def test_the_meta(self, sample: Path) -> None:
        meta = read_cassis(sample).meta
        assert {
            key: meta[key]
            for key in (
                "aorkey",
                "aor_label",
                "target",
                "instrument",
                "program",
                "pipeline_version",
                "file",
                "module",
                "n_rows",
            )
        } == {
            "aorkey": "5295616",
            "aor_label": "IRSS-S148",
            "target": "HD_105",
            "instrument": "IRSX",
            "program": 148,
            "pipeline_version": "S18.18.0",
            "file": NAME,
            "module": "all",
            "n_rows": N_ROWS,
        }


@pytest.mark.parametrize("which", ["sample", "second"])
def test_the_coding_the_docstring_states(which: str, sample: Path) -> None:
    # Module numbers against orders and wavelengths, and the error column as
    # the linear sum (not the quadrature sum) of its two terms.
    path = sample if which == "sample" else SECOND
    if not path.is_file():
        pytest.skip(f"{path.name} is not in this checkout")
    data = np.asarray(fits.getdata(path), dtype=np.float64)
    found = {
        (int(m), int(o)): (
            round(float(data[(data[:, 8] == m) & (data[:, 9] == o), 0].min()), 3),
            round(float(data[(data[:, 8] == m) & (data[:, 9] == o), 0].max()), 3),
        )
        for m, o in np.unique(data[:, 8:10], axis=0)
    }
    assert found == {
        (0, 1): (7.576, 13.987),
        (1, 2): (5.247, 7.485),
        (1, 3): (7.455, 8.483),
        (2, 1): (20.589, 37.355),
        (3, 2): (14.069, 20.505),
        (3, 3): (19.912, 21.436),
    }
    total, rms, systematic = data[:, 2], data[:, 3], data[:, 4]
    assert np.allclose(total, rms + systematic, rtol=1e-6, atol=0.0)
    assert not np.allclose(total, np.hypot(rms, systematic), rtol=0.1, atol=0.0)


class TestTheSelection:
    @pytest.mark.parametrize(
        ("name", "number", "first", "last"),
        [
            ("SL1", 107, 7.576, 13.987),
            ("SL2", 75, 5.247, 7.485),
            ("SL3", 18, 7.455, 8.483),
            ("LL1", 100, 20.589, 37.355),
            ("LL2", 77, 14.069, 20.505),
            ("LL3", 10, 19.912, 21.436),
        ],
    )
    def test_each_order(
        self, sample: Path, name: str, number: int, first: float, last: float
    ) -> None:
        spectrum = read_cassis(sample, module=name, mask_flags=())
        axis = spectrum.spectral_axis.values
        assert spectrum.n_samples == number
        assert axis[0] == pytest.approx(first, abs=1e-3)
        assert axis[-1] == pytest.approx(last, abs=1e-3)
        assert spectrum.meta["module"] == name

    def test_the_two_modules_partition_the_whole(self, sample: Path) -> None:
        sl = read_cassis(sample, module="sl", mask_flags=())
        ll = read_cassis(sample, module="LL", mask_flags=())
        both = read_cassis(sample, mask_flags=())
        assert (sl.n_samples, ll.n_samples) == (183, 177)
        assert np.array_equal(
            np.concatenate([sl.spectral_axis.values, ll.spectral_axis.values]),
            both.spectral_axis.values,
        )

    def test_unknown_names_are_refused(self, sample: Path) -> None:
        with pytest.raises(CASSISError, match="module='SH' is not one of"):
            read_cassis(sample, module="SH")
        with pytest.raises(CASSISError, match=r"mask_flags names \['flag9'\]"):
            read_cassis(sample, mask_flags=("flag9",))


# ---------------------------------------------------------------------------
# Rewritten copies: the other masks, units, layouts
# ---------------------------------------------------------------------------


class TestTheMasks:
    def test_nonfinite_and_nonpositive_samples(self, sample: Path, tmp_path: Path) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            hdu.data[0, 1] = np.nan  # SL1's first flux
            hdu.data[1, 2] = 0.0  # its second error
            hdu.data[2, 0] = np.nan  # its third wavelength: dropped

        spectrum = read_cassis(
            _rewrite(sample, tmp_path / "bad.fits", edit), module="SL1", mask_flags=()
        )
        meta = spectrum.meta
        assert (meta["n_nonfinite"], meta["n_nonpositive_error"], meta["n_masked"]) == (1, 1, 2)
        assert meta["n_nonfinite_wavelength"] == 1 and spectrum.n_samples == 106
        assert np.all(np.isfinite(spectrum.values)) and np.all(spectrum.uncertainty > 0.0)


class TestTheRefusals:
    def test_separate_nods_or_repeated_rows(self, sample: Path, tmp_path: Path) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            nod = hdu.data.copy()
            nod[:, 10] = 2.0
            hdu.data = np.vstack([hdu.data, nod]).astype(hdu.data.dtype)

        path = _rewrite(sample, tmp_path / "nods.fits", edit)
        for module in (None, "LL2"):
            with pytest.raises(CASSISError, match="separate nods or repeated rows"):
                read_cassis(path, module=module)

    def test_a_file_that_is_not_fits(self, sample: Path, tmp_path: Path) -> None:
        text = tmp_path / "table.tbl"
        text.write_text("wavelength flux\n1 2\n")
        cut = tmp_path / "cut.fits"
        cut.write_bytes(sample.read_bytes()[:12000])
        for path in (text, cut):
            with pytest.raises(CASSISError, match=f"{path.name} cannot be read as a FITS"):
                read_cassis(path)

    @pytest.mark.parametrize("value", ["s", "MJy/sr", "um"])
    def test_a_unit_that_is_no_flux_density(self, sample: Path, tmp_path: Path, value: str) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            hdu.header["BUNIT"] = value

        with pytest.raises(CASSISError, match="not a spectral flux density"):
            read_cassis(_rewrite(sample, tmp_path / "unit.fits", edit))

    def test_a_missing_file(self, tmp_path: Path) -> None:
        with pytest.raises(FileNotFoundError, match="no CASSIS file"):
            read_cassis(tmp_path / "nothing.fits")

    def test_a_missing_column(self, sample: Path, tmp_path: Path) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            hdu.header["COL03DEF"] = "flux_error"

        with pytest.raises(CASSISError, match=r"lacks the column\(s\) \['error \(RMS\+SYS\)'\]"):
            read_cassis(_rewrite(sample, tmp_path / "column.fits", edit))

    def test_no_column_names(self, tmp_path: Path) -> None:
        path = tmp_path / "plain.fits"
        fits.PrimaryHDU(data=np.zeros((3, 4))).writeto(path)
        with pytest.raises(CASSISError, match="not a CASSIS spectrum table"):
            read_cassis(path)

    @pytest.mark.parametrize(
        ("value", "match"), [(None, "declares no flux unit"), ("furlongs-ish", "cannot parse")]
    )
    def test_the_flux_unit(
        self, sample: Path, tmp_path: Path, value: str | None, match: str
    ) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            if value is None:
                del hdu.header["BUNIT"]
            else:
                hdu.header["BUNIT"] = value

        with pytest.raises(CASSISError, match=match):
            read_cassis(_rewrite(sample, tmp_path / "unit.fits", edit))

    def test_an_unknown_module_number(self, sample: Path, tmp_path: Path) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            hdu.data[0, 8] = 4.0

        with pytest.raises(CASSISError, match="modules 0 to 3"):
            read_cassis(_rewrite(sample, tmp_path / "module.fits", edit))

    def test_a_module_with_no_sample(self, sample: Path, tmp_path: Path) -> None:
        def edit(hdu: fits.PrimaryHDU) -> None:
            hdu.data[:, 9] = 1.0

        with pytest.raises(CASSISError, match="holds no sample of module='LL3'"):
            read_cassis(_rewrite(sample, tmp_path / "order.fits", edit), module="LL3")
