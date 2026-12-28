"""The uv-table and UVFITS reader against sources with closed-form visibilities (W8.12).

Every file here is written by the test: a point source off the phase centre and a
circular Gaussian have visibilities in one line each, so a units, sign,
weight or ordering error shows up as a wrong number. No file from ``frank`` or
``galario`` is vendored (``tests/data/README.md`` lists none for this reader);
the text and ``.npz`` layouts below are the ones those tools document.
"""

from __future__ import annotations

import gzip
import warnings
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st
from astropy.io import fits

from ampere.core import Dataset, DatasetCollection, FittingProblem, Instrument, Likelihood
from ampere.interferometry import (
    Binary,
    ComplexGaussianFamily,
    FourierSample,
    UVTableError,
    VisibilitySet,
    read_uvtable,
)

# Most tests are not about the sign; TestSign checks the warning itself.
pytestmark = pytest.mark.filterwarnings("ignore:.*the phase sign was not stated")

MAS = np.pi / (180.0 * 3600.0 * 1000.0)
C = 299792458.0
WAVE = 1.3e-3  # m
FLUX = 0.25  # Jy
OFFSET = (40.0, -25.0)  # mas, east and north
SIGMA = 30.0  # mas, the Gaussian's

N = 40


def baselines_m() -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(8120)
    return rng.uniform(-900.0, 900.0, N), rng.uniform(-900.0, 900.0, N)


def point_source(ul: np.ndarray, vl: np.ndarray) -> np.ndarray:
    """A point of ``FLUX`` at ``OFFSET``: ``F exp(-2 pi i (u x + v y))``."""
    x, y = (o * MAS for o in OFFSET)
    return FLUX * np.exp(-2j * np.pi * (ul * x + vl * y))


def gaussian(ul: np.ndarray, vl: np.ndarray) -> np.ndarray:
    return point_source(ul, vl) * np.exp(-2.0 * np.pi**2 * (SIGMA * MAS) ** 2 * (ul**2 + vl**2))


def columns(source: Any = gaussian, *, metres: bool = False) -> dict[str, np.ndarray]:
    um, vm = baselines_m()
    vis = source(um / WAVE, vm / WAVE)
    weight = np.linspace(100.0, 4000.0, N)
    return {
        "u": um if metres else um / WAVE,
        "v": vm if metres else vm / WAVE,
        "re": vis.real,
        "im": vis.imag,
        "weight": weight,
    }


def write_text(path: Path, table: Mapping[str, np.ndarray], header: str = "") -> Path:
    rows = np.column_stack(list(table.values()))
    body = "\n".join(" ".join(repr(float(x)) for x in row) for row in rows)
    text = header + body + "\n"
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return path


def check(container: VisibilitySet, source: Any = gaussian) -> None:
    um, vm = baselines_m()
    np.testing.assert_allclose(container.u.values, um / WAVE, rtol=1e-6)
    np.testing.assert_allclose(container.v.values, vm / WAVE, rtol=1e-6)
    np.testing.assert_allclose(container.visibility, source(um / WAVE, vm / WAVE), rtol=1e-6)
    np.testing.assert_allclose(
        container.uncertainty, 1.0 / np.sqrt(np.linspace(100.0, 4000.0, N)), rtol=1e-6
    )
    assert container.spectral_axis.unit == u.micron
    np.testing.assert_allclose(container.spectral_axis.values, WAVE * 1e6, rtol=1e-6)
    assert container.unit == u.Jy
    assert container.n_samples == N
    assert not np.any(container.mask)


class TestText:
    @pytest.mark.parametrize("source", [point_source, gaussian])
    def test_wavelengths_with_arguments(self, tmp_path: Path, source: Any) -> None:
        path = write_text(tmp_path / "uv.txt", columns(source))
        got = read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m)
        check(got, source)
        assert got.meta["format"] == "text"
        assert got.meta["observable"] == "complex_visibility"

    def test_galario_metres_with_a_header(self, tmp_path: Path) -> None:
        header = f"# Columns: u[m] v[m] Re(V)[Jy] Im(V)[Jy] w\n# wavelength[m] = {WAVE}\n"
        check(read_uvtable(write_text(tmp_path / "uv.txt", columns(metres=True), header)))

    def test_a_frequency_header_commas_and_gzip(self, tmp_path: Path) -> None:
        path = write_text(
            tmp_path / "uv.dat.gz", columns(), f"# frequency = {C / WAVE / 1e9} GHz\n"
        )
        check(read_uvtable(path, uv_unit="lambda"))
        text = gzip.decompress(path.read_bytes()).decode()
        csv = tmp_path / "uv.csv"
        csv.write_text(
            "\n".join(
                line if line.startswith("#") else line.replace(" ", ",")
                for line in text.splitlines()
            )
        )
        check(read_uvtable(csv, uv_unit="lambda"))

    def test_klambda_and_millijansky(self, tmp_path: Path) -> None:
        table = columns()
        table["u"], table["v"] = table["u"] / 1e3, table["v"] / 1e3
        table["re"], table["im"] = table["re"] * 1e3, table["im"] * 1e3
        table["weight"] = table["weight"] / 1e6
        header = "# u[klambda] v[klambda] Re[mJy] Im[mJy] weight[mJy^-2]\n"
        check(read_uvtable(write_text(tmp_path / "uv.txt", table, header), wavelength=WAVE * u.m))

    def test_a_named_frequency_column_and_columns_argument(self, tmp_path: Path) -> None:
        table = columns()
        table["freq"] = np.full(N, C / WAVE)
        table["spwid"] = np.zeros(N)
        header = "# u[lambda] v[lambda] Re Im weight freq[Hz] spwid\n"
        check(read_uvtable(write_text(tmp_path / "a.txt", table, header)))
        reordered = {key: table[key] for key in ("weight", "u", "v", "re", "im", "spwid", "freq")}
        got = read_uvtable(
            write_text(tmp_path / "b.txt", reordered),
            uv_unit="lambda",
            columns=["weight", "u", "v", "re", "im", "skip", "freq"],
        )
        check(got)

    @pytest.mark.parametrize(
        ("name", "value", "match"),
        [
            ("freq", 230.0, r"read in hertz.*freq\[GHz\]"),
            ("freq", 230.0e3, "read in hertz"),
            ("wavelength", 1.3, r"read in metres.*wavelength\[mm\]"),
            ("wavelength", 1300.0, "read in metres"),
        ],
    )
    @pytest.mark.parametrize("by_argument", [False, True])
    def test_an_implausible_spectral_column_without_a_unit_is_refused(
        self, tmp_path: Path, name: str, value: float, match: str, by_argument: bool
    ) -> None:
        table = columns()
        table[name] = np.full(N, value)
        header = "" if by_argument else f"# u v Re Im weight {name}\n"
        names = ["u", "v", "re", "im", "weight", name] if by_argument else None
        path = write_text(tmp_path / "uv.txt", table, header)
        with pytest.raises(UVTableError, match=match):
            read_uvtable(path, uv_unit="lambda", columns=names)

    def test_a_header_gives_the_unit_beside_columns(self, tmp_path: Path) -> None:
        table = columns()
        table["freq"] = np.full(N, C / WAVE / 1e9)
        path = write_text(tmp_path / "uv.txt", table, "# u v Re Im weight freq[GHz]\n")
        names = ["u", "v", "re", "im", "weight", "freq"]
        check(read_uvtable(path, uv_unit="lambda", columns=names))
        check(read_uvtable(path, uv_unit="lambda"))

    def test_several_channels(self, tmp_path: Path) -> None:
        um, vm = baselines_m()
        waves = np.where(np.arange(N) % 2 == 0, WAVE, 2 * WAVE)
        table = columns(metres=True)
        table["wavelength"] = waves
        header = "# u[m] v[m] Re Im weight wavelength[m]\n"
        got = read_uvtable(write_text(tmp_path / "uv.txt", table, header))
        np.testing.assert_allclose(got.u.values, um / waves)
        np.testing.assert_allclose(got.v.values, vm / waves)
        np.testing.assert_allclose(got.spectral_axis.values, waves * 1e6)
        np.testing.assert_array_equal(got.extra_coords["channel"], np.arange(N) % 2)

    def test_conjugate(self, tmp_path: Path) -> None:
        table = columns()
        table["im"] = -table["im"]
        got = read_uvtable(
            write_text(tmp_path / "uv.txt", table),
            uv_unit="lambda",
            wavelength=WAVE * u.m,
            conjugate=True,
        )
        check(got)
        assert got.meta["conjugated"] is True

    def test_bad_weights_and_values_are_masked_and_counted(self, tmp_path: Path) -> None:
        table = columns()
        table["weight"][0] = 0.0
        table["weight"][1] = -1.0
        table["re"][2] = np.nan
        table["weight"][3] = np.nan
        table["weight"][4] = np.inf
        got = read_uvtable(
            write_text(tmp_path / "uv.txt", table), uv_unit="lambda", wavelength=WAVE * u.m
        )
        np.testing.assert_array_equal(np.flatnonzero(got.mask), np.arange(5))
        np.testing.assert_array_equal(got.visibility[:5], 0)
        np.testing.assert_array_equal(got.uncertainty[:5], 1)
        assert got.meta["n_flagged"] == 2
        assert got.meta["n_nonfinite"] == 2
        assert got.meta["n_nonpositive_error"] == 1


FRANK_UNITS = {"u": "lambda", "v": "lambda", "V": "Jy", "weights": "Jy^-2"}


class TestNpz:
    def test_franks_own_archive_with_its_pickled_units(self, tmp_path: Path) -> None:
        t = columns()
        path = tmp_path / "uv.npz"
        # As frank.io.save_uvtable writes it; the dict is stored as a pickled object.
        vis = t["re"] + 1j * t["im"]
        np.savez(path, u=t["u"], v=t["v"], V=vis, weights=t["weight"], units=FRANK_UNITS)
        check(read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m))
        with pytest.raises(UVTableError, match="what units u and v are in"):
            read_uvtable(path, wavelength=WAVE * u.m)

    @pytest.mark.parametrize(
        ("header", "kwargs"),
        [
            ("u [lambda]\tv [lambda]\tRe(V)  [Jy]\tIm(V) [Jy]\tWeight [Jy^-2]", {}),
            ("u  [m]          v  [m]          Re  [Jy]        Im  [Jy]        w", {"m": True}),
        ],
    )
    def test_the_tools_own_text_headers(
        self, tmp_path: Path, header: str, kwargs: dict[str, bool]
    ) -> None:
        path = tmp_path / "uv.txt"
        table = columns(metres=bool(kwargs))
        np.savetxt(path, np.column_stack(list(table.values())), header=header)
        check(read_uvtable(path, wavelength=WAVE * u.m))
        if kwargs:
            with pytest.raises(UVTableError, match="no observing wavelength"):
                read_uvtable(path)

    def test_a_real_v_is_refused(self, tmp_path: Path) -> None:
        t = columns()
        np.savez(tmp_path / "uv.npz", u=t["u"], v=t["v"], V=t["re"], weights=t["weight"])
        with pytest.raises(UVTableError, match="V is real"):
            read_uvtable(tmp_path / "uv.npz", uv_unit="lambda", wavelength=WAVE * u.m)

    @pytest.mark.parametrize("key", ["u", "v", "weights", "freq"])
    @pytest.mark.parametrize("factor", [1.0 + 1.0j, "1"])
    def test_an_array_that_is_not_real_is_refused(
        self, tmp_path: Path, key: str, factor: Any
    ) -> None:
        t = columns()
        arrays: dict[str, Any] = {"u": t["u"], "v": t["v"], "V": t["re"] + 1j * t["im"]}
        arrays.update({"weights": t["weight"], "freq": np.full(N, C / WAVE)})
        arrays[key] = np.full(N, factor)
        np.savez(tmp_path / "uv.npz", **arrays)
        with pytest.raises(UVTableError, match="not real numbers"):
            read_uvtable(tmp_path / "uv.npz", uv_unit="lambda")

    @pytest.mark.parametrize(
        ("key", "value", "match"),
        [
            ("freq", 230.0, "read in hertz"),
            ("frequency", 230e3, "read in hertz"),
            ("wavelength", 870.0, "read in metres"),
        ],
    )
    def test_an_implausible_spectral_array_is_refused(
        self, tmp_path: Path, key: str, value: float, match: str
    ) -> None:
        t = columns()
        arrays: dict[str, Any] = {"u": t["u"], "v": t["v"], "Re": t["re"], "Im": t["im"]}
        arrays.update({"w": t["weight"], key: value})
        np.savez(tmp_path / "uv.npz", **arrays)
        with pytest.raises(UVTableError, match=match):
            read_uvtable(tmp_path / "uv.npz", uv_unit="lambda")

    def test_frank_form(self, tmp_path: Path) -> None:
        t = columns()
        path = tmp_path / "uv.npz"
        np.savez(path, u=t["u"], v=t["v"], V=t["re"] + 1j * t["im"], weights=t["weight"])
        got = read_uvtable(path, uv_unit="lambda", wavelength=C / WAVE * u.Hz)
        check(got)
        assert got.meta["format"] == "npz"

    def test_split_parts_metres_and_a_frequency_key(self, tmp_path: Path) -> None:
        t = columns(metres=True)
        path = tmp_path / "uv.npz"
        np.savez(path, u=t["u"], v=t["v"], Re=t["re"], Im=t["im"], w=t["weight"], freq=C / WAVE)
        check(read_uvtable(path, uv_unit=u.m))


class TestNotReadSilently:
    """W8.35: what an archive or a header says that the reader does not use is warned about."""

    @staticmethod
    def archive(tmp_path: Path, **extra: Any) -> Path:
        table = columns()
        arrays = {
            "u": table["u"],
            "v": table["v"],
            "V": table["re"] + 1j * table["im"],
            "weights": table["weight"],
            "wavelength": WAVE,
            **extra,
        }
        path = tmp_path / "v.npz"
        np.savez(path, **arrays)
        return path

    @staticmethod
    def quiet(path: Path) -> VisibilitySet:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            return read_uvtable(path, uv_unit="lambda", convention="ampere")

    @pytest.mark.parametrize("wavelength", [1.3, np.r_[WAVE, np.full(N - 1, 0.21)]])
    def test_a_long_wavelength_in_an_npz(self, tmp_path: Path, wavelength: Any) -> None:
        path = self.archive(tmp_path, wavelength=wavelength)
        with pytest.warns(UserWarning, match=r"ampere\.interferometry.*millimetres.*frequency"):
            data = read_uvtable(path, uv_unit="lambda", convention="ampere")
        np.testing.assert_allclose(data.spectral_axis.values, np.broadcast_to(wavelength, N) * 1e6)

    def test_a_long_wavelength_that_is_confirmed_is_quiet(self, tmp_path: Path) -> None:
        path = self.archive(tmp_path, wavelength=0.21)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            read_uvtable(path, uv_unit="m", wavelength=21 * u.cm, convention="ampere")

    @pytest.mark.parametrize(
        ("unit", "said"), [("m", "every u and v, given in metres"), ("lambda", "spectral axis")]
    )
    def test_the_long_wavelength_warning_suits_the_unit(
        self, tmp_path: Path, unit: str, said: str
    ) -> None:
        path = self.archive(tmp_path, wavelength=0.21)
        with pytest.warns(UserWarning, match=rf"{said}.*Pass wavelength="):
            read_uvtable(path, uv_unit=unit, convention="ampere")

    def test_an_outlier_does_not_hide_a_disagreement(self, tmp_path: Path) -> None:
        table = columns()
        vis = table["re"] + 1j * table["im"]
        vis[0] = 1e7
        real = 2.0 * vis.real
        real[0] = 1e7
        path = self.archive(tmp_path, V=vis, Re=real)
        with pytest.warns(UserWarning, match="holds V and Re that do not agree"):
            read_uvtable(path, uv_unit="lambda", convention="ampere")

    @pytest.mark.parametrize(
        ("key", "flag"),
        [("mask", np.arange(N) < 3), ("flag", (np.arange(N) < 3).astype(float))],
    )
    def test_a_mask_or_a_float_flag_array(self, tmp_path: Path, key: str, flag: np.ndarray) -> None:
        path = self.archive(tmp_path, **{key: flag})
        with pytest.warns(UserWarning, match=rf"{key} array is not read, and flags 3 sample"):
            read_uvtable(path, uv_unit="lambda", convention="ampere")

    @pytest.mark.parametrize("flag", [np.zeros(N), np.False_, np.zeros(3, dtype=bool)])
    def test_flags_that_mark_nothing_are_quiet(self, tmp_path: Path, flag: np.ndarray) -> None:
        check(self.quiet(self.archive(tmp_path, flag=flag)))

    @pytest.mark.parametrize(
        ("unit", "line"),
        [
            ("m", "# m m Jy Jy Jy^-2"),
            ("m", "#(m) (m) (Jy) (Jy) (1/Jy2)"),
            ("m", "# metres metres Jansky Jansky"),
            ("lambda", "# units: lambda"),
            ("lambda", "# unit: the visibilities are in Jy"),
        ],
    )
    def test_units_that_agree_are_quiet(self, tmp_path: Path, unit: str, line: str) -> None:
        path = write_text(tmp_path / "v.txt", columns(), f"# u v Re Im weight\n{line}\n")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            read_uvtable(path, uv_unit=unit, wavelength=WAVE * u.m, convention="ampere")

    def test_units_lines_are_warned_of_once(self, tmp_path: Path) -> None:
        header = "# u v Re Im weight\n" + "# m m Jy/beam Jy/beam 1\n" * 3
        path = write_text(tmp_path / "v.txt", columns(), header)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            read_uvtable(path, uv_unit="m", wavelength=WAVE * u.m, convention="ampere")
        assert len(caught) == 1
        assert "and 2 more" in str(caught[0].message)

    def test_parts_that_agree_with_v_are_quiet(self, tmp_path: Path) -> None:
        table = columns()
        check(self.quiet(self.archive(tmp_path, Re=table["re"].astype(np.float32), Im=table["im"])))

    @pytest.mark.parametrize(
        ("extra", "named"),
        [
            ({"Re": 2.0 * columns()["re"]}, "Re"),
            ({"im": -columns()["im"]}, "Im"),
            ({"Re": columns()["re"][:3]}, "Re"),
        ],
    )
    def test_parts_that_disagree_with_v(
        self, tmp_path: Path, extra: dict[str, np.ndarray], named: str
    ) -> None:
        path = self.archive(tmp_path, **extra)
        with pytest.warns(UserWarning, match=rf"holds V and {named} that do not agree.*V is used"):
            check(read_uvtable(path, uv_unit="lambda", convention="ampere"))

    @pytest.mark.parametrize("key", ["flag", "FLAGS"])
    def test_a_flag_array(self, tmp_path: Path, key: str) -> None:
        flag = np.arange(N) < 3
        path = self.archive(tmp_path, **{key: flag})
        with pytest.warns(UserWarning, match=rf"{key} array is not read, and flags 3 sample"):
            data = read_uvtable(path, uv_unit="lambda", convention="ampere")
        assert not data.mask.any()

    @pytest.mark.parametrize("flag", [np.ones(3, dtype=bool), np.array([None] * N)])
    def test_a_flag_array_that_cannot_be_matched(self, tmp_path: Path, flag: np.ndarray) -> None:
        path = self.archive(tmp_path, flag=flag)
        with pytest.warns(UserWarning, match="cannot be matched"):
            check(read_uvtable(path, uv_unit="lambda", convention="ampere"))

    def test_a_flag_array_that_changes_nothing_is_quiet(self, tmp_path: Path) -> None:
        check(self.quiet(self.archive(tmp_path, flag=np.zeros(N, dtype=bool))))
        weight = np.where(np.arange(N) < 3, 0.0, columns()["weight"])
        data = self.quiet(self.archive(tmp_path, weights=weight, flag=np.arange(N) < 3))
        assert data.mask.sum() == 3

    @pytest.mark.parametrize(
        "line",
        [
            "# m m Jy Jy",
            "# [lambda], [lambda], [mJy], [mJy], [Jy^-2]",
            "! units: metres throughout",
            "# Unit = mJy",
        ],
    )
    def test_a_line_of_units(self, tmp_path: Path, line: str) -> None:
        header = f"# u v Re Im weight\n{line}\n"
        path = write_text(tmp_path / "v.txt", columns(), header)
        with pytest.warns(UserWarning, match=r"states units on its own, and is not read"):
            check(read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m, convention="ampere"))

    def test_prose_is_not_a_line_of_units(self, tmp_path: Path) -> None:
        header = "# u[lambda] v[lambda] Re Im weight\n# 12 m array, uv in s\n# Jy\n# - -\n"
        path = write_text(tmp_path / "v.txt", columns(), header)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            check(read_uvtable(path, wavelength=WAVE * u.m, convention="ampere"))


class TestThirdCoordinate:
    """``w`` is the weights in one file and the third baseline coordinate in another."""

    W = np.linspace(-50.0, 60.0, N)

    @pytest.mark.parametrize("key", ["weights", "Weights", "weight", "wgt", "wt", "sigma", "Sigma"])
    def test_npz_w_beside_the_uncertainties_is_not_used(self, tmp_path: Path, key: str) -> None:
        t = columns()
        values = t["weight"] if key.lower() != "sigma" else 1.0 / np.sqrt(t["weight"])
        path = tmp_path / "uv.npz"
        np.savez(path, u=t["u"], v=t["v"], w=self.W, V=t["re"] + 1j * t["im"], **{key: values})
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            check(read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m, conjugate=False))

    def test_npz_with_only_w(self, tmp_path: Path) -> None:
        t = columns()
        arrays = {"u": t["u"], "v": t["v"], "V": t["re"] + 1j * t["im"]}
        path = tmp_path / "uv.npz"
        np.savez(path, **arrays, w=t["weight"])
        with pytest.warns(UserWarning, match="^ampere.*w is read as the weights"):
            check(read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m))
        np.savez(path, **arrays, w=self.W)
        with pytest.raises(UVTableError, match=r"third baseline coordinate.*'weights'"):
            read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m)

    def test_npz_with_two_statements_of_the_uncertainties(self, tmp_path: Path) -> None:
        t = columns()
        path = tmp_path / "uv.npz"
        vis = t["re"] + 1j * t["im"]
        np.savez(path, u=t["u"], v=t["v"], V=vis, weights=t["weight"], sigma=t["weight"])
        with pytest.raises(UVTableError, match="more than once"):
            read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m)

    def test_text(self, tmp_path: Path) -> None:
        t = columns(metres=True)
        five = {"u": t["u"], "v": t["v"], "w": self.W, "re": t["re"], "im": t["im"]}
        kwargs: dict[str, Any] = {"wavelength": WAVE * u.m}
        path = write_text(tmp_path / "five.txt", five, "# u[m] v[m] w Re Im\n")
        with pytest.raises(UVTableError, match="third baseline coordinate"):
            read_uvtable(path, **kwargs)
        with pytest.raises(UVTableError, match="third baseline coordinate"):
            read_uvtable(path, columns=["u", "v", "w", "re", "im"], **kwargs)
        header = "# u[m] v[m] w[m] Re Im weight\n"
        path = write_text(tmp_path / "six.txt", {**five, "weight": t["weight"]}, header)
        check(read_uvtable(path, **kwargs))

    def test_columns_can_say_that_it_is_the_weight(self, tmp_path: Path) -> None:
        t = columns(metres=True)
        moved = {"u": t["u"], "v": t["v"], "w": t["weight"] / 1e6}
        moved.update(re=t["re"] * 1e3, im=t["im"] * 1e3)
        header = "# u[m] v[m] w[mJy^-2] Re[mJy] Im[mJy]\n"
        path = write_text(tmp_path / "uv.txt", moved, header)
        names = ["u", "v", "weight", "re", "im"]
        check(read_uvtable(path, wavelength=WAVE * u.m, columns=names))


def write_uvfits(
    path: Path,
    *,
    stokes: tuple[int, ...] = (-5,),
    n_if: int = 1,
    n_freq: int = 1,
    fq: bool = True,
    weights: Any = None,
    sources: np.ndarray | None = None,
    bunit: str = "JY",
    widths: tuple[float, ...] | None = None,
    sidebands: tuple[int, ...] | None = None,
    baselines: np.ndarray | None = None,
    uv_names: tuple[str, str] = ("UU---SIN", "VV---SIN"),
    date_name: str = "DATE",
    lost: int | None = None,
) -> tuple[Path, np.ndarray]:
    """A random-groups UVFITS of the Gaussian; returns the path and channel frequencies."""
    um, vm = baselines_m()
    f0, df, dif = C / WAVE, 2.0e9, 8.0e9
    per_if = (df,) * n_if if widths is None else widths
    freqs = np.array([f0 + i * dif + j * per_if[i] for i in range(n_if) for j in range(n_freq)])
    cube = np.zeros((N, 1, 1, n_if, n_freq, len(stokes), 3), dtype=np.float64)
    for c, freq in enumerate(freqs):
        vis = gaussian(um * freq / C, vm * freq / C)
        i, j = divmod(c, n_freq)
        for s in range(len(stokes)):
            cube[:, 0, 0, i, j, s, 0] = vis.real
            cube[:, 0, 0, i, j, s, 1] = vis.imag
            cube[:, 0, 0, i, j, s, 2] = 100.0 if weights is None else weights[s]
    names = [*uv_names, "WW---SIN", "DATE", date_name, "BASELINE"]
    pardata = [
        um / C,
        vm / C,
        np.zeros(N),
        np.full(N, 2460000.5),
        np.full(N, 0.25),
        np.full(N, 256.0 * 1 + 2) if baselines is None else baselines,
    ]
    if sources is not None:
        names.append("SOURCE")
        pardata.append(sources)
    if lost is not None:
        pardata[0] = np.where(np.arange(N) == lost, np.nan, pardata[0])
        cube[lost, ..., 2] = -1.0
    groups = fits.GroupData(cube.astype(np.float32), parnames=names, pardata=pardata, bitpix=-32)
    hdu = fits.GroupsHDU(groups)
    cards = [
        ("COMPLEX", 1.0, 1.0),
        ("STOKES", float(stokes[0]), -1.0),
        ("FREQ", f0, df),
        ("IF", 1.0, 1.0),
        ("RA", 0.0, 1.0),
        ("DEC", 0.0, 1.0),
    ]
    for number, (kind, crval, cdelt) in enumerate(cards, start=2):
        hdu.header[f"CTYPE{number}"] = kind
        hdu.header[f"CRVAL{number}"] = crval
        hdu.header[f"CDELT{number}"] = cdelt
        hdu.header[f"CRPIX{number}"] = 1.0
    hdu.header["OBJECT"] = "synthetic"
    hdu.header["BUNIT"] = bunit
    hdus = fits.HDUList([hdu])
    antennas = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="ANNAME", format="8A", array=np.array(["DA41", "DA42"])),
            fits.Column(name="NOSTA", format="1J", array=np.array([1, 2])),
        ],
        name="AIPS AN",
    )
    hdus.append(antennas)
    if fq:
        offsets = (np.arange(n_if) * dif)[np.newaxis, :]
        table = [
            fits.Column(name="FRQSEL", format="1J", array=np.array([1])),
            fits.Column(name="IF FREQ", format=f"{n_if}D", array=offsets),
        ]
        if widths is not None:
            table.append(fits.Column(name="CH WIDTH", format=f"{n_if}E", array=np.array([widths])))
        if sidebands is not None:
            table.append(
                fits.Column(name="SIDEBAND", format=f"{n_if}J", array=np.array([sidebands]))
            )
        hdus.append(fits.BinTableHDU.from_columns(table, name="AIPS FQ"))
    hdus.writeto(path)
    return path, freqs


class TestUVFITS:
    def test_channels_ifs_and_labels(self, tmp_path: Path) -> None:
        path, freqs = write_uvfits(tmp_path / "v.uvfits", n_if=2, n_freq=3)
        got = read_uvtable(path)
        um, vm = baselines_m()
        n_channels = freqs.size
        f = np.tile(freqs, N)
        uu, vv = np.repeat(um, n_channels) * f / C, np.repeat(vm, n_channels) * f / C
        np.testing.assert_allclose(got.u.values, uu, rtol=1e-6)
        np.testing.assert_allclose(got.v.values, vv, rtol=1e-6)
        np.testing.assert_allclose(got.spectral_axis.values, C / f * 1e6, rtol=1e-12)
        np.testing.assert_allclose(got.visibility, gaussian(uu, vv), rtol=1e-6)
        np.testing.assert_allclose(got.uncertainty, 0.1)
        assert got.unit == u.Jy
        np.testing.assert_array_equal(got.extra_coords["channel"][:7], [0, 1, 2, 3, 4, 5, 0])
        np.testing.assert_allclose(got.extra_coords["mjd"], 60000.25)
        assert got.extra_coords["baseline"][0] == "DA41-DA42"
        assert got.meta["format"] == "uvfits"
        assert got.meta["target"] == "synthetic"
        assert got.meta["stokes"] == "XX"

    @staticmethod
    def rescale(path: Path, factor: float, cunit: str | None, *, table_unit: str = "") -> Path:
        """Divide every frequency in the file by *factor*; the CUNIT and TUNIT are optional."""
        with fits.open(path) as hdus:
            header = hdus[0].header
            header["CRVAL4"] /= factor
            header["CDELT4"] /= factor
            if cunit is not None:
                header["CUNIT4"] = cunit
            if "AIPS FQ" in hdus:
                table = hdus["AIPS FQ"]
                for number, name in enumerate(table.columns.names, start=1):
                    if name in ("IF FREQ", "CH WIDTH"):
                        table.data[name][:] /= factor
                        if table_unit:
                            table.header[f"TUNIT{number}"] = table_unit
            hdus.writeto(path.with_name("rescaled.uvfits"), overwrite=True)
        return path.with_name("rescaled.uvfits")

    @pytest.mark.parametrize(("cunit", "factor"), [("GHz", 1e9), ("MHZ", 1e6), ("HZ", 1.0)])
    def test_the_frequency_axis_has_its_unit_honoured(
        self, tmp_path: Path, cunit: str, factor: float
    ) -> None:
        path, freqs = write_uvfits(tmp_path / "one.uvfits", n_freq=2, fq=False)
        got = read_uvtable(self.rescale(path, factor, cunit))
        np.testing.assert_allclose(C / got.spectral_axis.values[:2] * 1e6, freqs, rtol=1e-12)
        path, freqs = write_uvfits(
            tmp_path / "two.uvfits", n_if=2, n_freq=2, widths=(2.0e9, 2.0e9), sidebands=(1, 1)
        )
        got = read_uvtable(self.rescale(path, factor, cunit, table_unit=cunit))
        np.testing.assert_allclose(C / got.spectral_axis.values[:4] * 1e6, freqs, rtol=1e-6)

    def test_a_frequency_axis_in_an_unknown_unit_is_refused(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "one.uvfits", n_freq=2, fq=False)
        with pytest.raises(UVTableError, match=r"230.*read in hertz.*CUNIT4"):
            read_uvtable(self.rescale(path, 1e9, None))
        with pytest.raises(UVTableError, match="'km/s', which is not a frequency unit"):
            read_uvtable(self.rescale(path, 1.0, "km/s"))
        path, _ = write_uvfits(tmp_path / "two.uvfits", n_if=2, n_freq=2)
        with pytest.raises(UVTableError, match="IF FREQ states no unit"):
            read_uvtable(self.rescale(path, 1e9, "GHz"))

    def test_each_if_has_its_own_width_and_sideband(self, tmp_path: Path) -> None:
        path, freqs = write_uvfits(
            tmp_path / "v.uvfits", n_if=2, n_freq=4, widths=(2.0e9, -2.0e6), sidebands=(1, -1)
        )
        got = read_uvtable(path)
        f = np.tile(freqs, N)
        np.testing.assert_allclose(got.spectral_axis.values, C / f * 1e6, rtol=1e-12)
        assert np.all(np.diff(freqs[4:]) < 0)
        um, _ = baselines_m()
        np.testing.assert_allclose(got.u.values, np.repeat(um, 8) * f / C, rtol=1e-6)

    @pytest.mark.parametrize(
        ("widths", "sidebands"),
        [((2.0e9, 2.0e6), (1, -1)), ((2.0e9, -2.0e6), (1, 1)), ((2.0e9, 0.0), (1, 1))],
    )
    def test_an_unclear_channel_direction_is_refused(
        self, tmp_path: Path, widths: tuple[float, ...], sidebands: tuple[int, ...]
    ) -> None:
        path, _ = write_uvfits(
            tmp_path / "v.uvfits", n_if=2, n_freq=2, widths=widths, sidebands=sidebands
        )
        with pytest.raises(UVTableError, match="direction of the channels"):
            read_uvtable(path)

    def test_baselines_in_wavelengths_are_refused(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", uv_names=("UU-L-SIN", "VV-L-SIN"))
        with pytest.raises(UVTableError, match=r"UU-L-SIN, VV-L-SIN.*wavelengths"):
            read_uvtable(path)

    def test_autocorrelations_are_masked(self, tmp_path: Path) -> None:
        codes = np.full(N, 256.0 + 2)
        codes[:3] = 257.0  # antenna 1 with itself
        codes[3] = 2048 * 300 + 300 + 65536  # the form for more than 255 antennas
        codes[4] = 2048 * 1 + 300 + 65536
        path, _ = write_uvfits(tmp_path / "v.uvfits", baselines=codes)
        got = read_uvtable(path)
        np.testing.assert_array_equal(np.flatnonzero(got.mask), np.arange(4))
        assert got.meta["n_autocorrelation"] == 4
        assert got.meta["n_flagged"] == 0
        assert list(got.extra_coords["baseline"][[0, 4]]) == ["DA41-DA41", "DA41-300"]

    def test_a_second_date_spelled_with_an_underscore(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", date_name="_DATE")
        np.testing.assert_allclose(read_uvtable(path).extra_coords["mjd"], 60000.25)

    def test_a_flagged_row_with_no_u_is_masked(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", lost=1)
        got = read_uvtable(path)
        np.testing.assert_array_equal(np.flatnonzero(got.mask), [1])
        assert got.u.values[1] == 0.0

    def test_stokes(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", stokes=(-5, -6), weights=(100.0, 300.0))
        with pytest.raises(UVTableError, match=r"XX.*YY.*stokes="):
            read_uvtable(path)
        one = read_uvtable(path, stokes="yy")
        np.testing.assert_allclose(one.uncertainty, 1.0 / np.sqrt(300.0))
        both = read_uvtable(path, stokes="I")
        np.testing.assert_allclose(both.uncertainty, 1.0 / np.sqrt(400.0))
        np.testing.assert_allclose(both.visibility, one.visibility, rtol=1e-6)
        assert both.meta["stokes"] == "I (XX+YY)"
        with pytest.raises(UVTableError, match="cannot be had"):
            read_uvtable(path, stokes="Q")

    def test_a_flagged_hand_contributes_nothing(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", stokes=(-1, -2), weights=(-100.0, 300.0))
        got = read_uvtable(path, stokes="I")
        assert not np.any(got.mask)
        np.testing.assert_allclose(got.uncertainty, 1.0 / np.sqrt(300.0))
        flagged = read_uvtable(path, stokes="RR")
        assert np.all(flagged.mask)
        assert flagged.meta["n_flagged"] == N

    def test_a_sample_with_no_good_hand_is_counted_for_its_reason(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", stokes=(-5, -6), weights=(100.0, 300.0))
        nan, inf = np.nan, np.inf
        # Each row: (Re of XX, Re of YY), (weight of XX, weight of YY).
        cases = [
            ((nan, nan), (1.0, 1.0)),  # both lost
            ((0.0, 0.0), (nan, nan)),
            ((nan, 0.0), (1.0, -1.0)),  # one lost, the other flagged
            ((0.0, 0.0), (0.0, -1.0)),  # both flagged
            ((nan, nan), (-1.0, 0.0)),
            ((0.0, 0.0), (inf, inf)),
            ((nan, 0.5), (1.0, 4.0)),  # one good hand
        ]
        with fits.open(path) as hdus:
            cube = hdus[0].data.data
            for row, (real, weight) in enumerate(cases):
                cube[row, 0, 0, 0, 0, :, 0] = real
                cube[row, 0, 0, 0, 0, :, 2] = weight
            hdus.writeto(tmp_path / "bad.uvfits")
        got = read_uvtable(tmp_path / "bad.uvfits", stokes="I")
        np.testing.assert_array_equal(np.flatnonzero(got.mask), np.arange(6))
        assert got.meta["n_nonfinite"] == 3
        assert got.meta["n_flagged"] == 2
        assert got.meta["n_nonpositive_error"] == 1
        assert got.visibility[6].real == pytest.approx(0.5)
        assert got.uncertainty[6] == pytest.approx(0.5)

    @pytest.mark.parametrize(
        ("kwargs", "match"),
        [
            ({"n_if": 2, "fq": False}, "no AIPS FQ table"),
            ({"sources": np.arange(N) % 2 + 1.0}, "2 sources"),
            ({"bunit": "UNCALIB"}, "UNCALIB"),
        ],
    )
    def test_refusals(self, tmp_path: Path, kwargs: dict[str, Any], match: str) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits", **kwargs)
        with pytest.raises(UVTableError, match=match):
            read_uvtable(path)

    def test_table_arguments_are_refused(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits")
        with pytest.raises(UVTableError, match="uv_unit, wavelength"):
            read_uvtable(path, uv_unit="m", wavelength=1 * u.mm)

    def test_a_fits_image_is_not_uvfits(self, tmp_path: Path) -> None:
        path = tmp_path / "image.fits"
        fits.PrimaryHDU(np.zeros((4, 4))).writeto(path)
        with pytest.raises(UVTableError, match="not a random-groups UVFITS"):
            read_uvtable(path)


class TestRefusals:
    @pytest.mark.parametrize(
        ("header", "kwargs", "match"),
        [
            ("", {"wavelength": WAVE * u.m}, "what units u and v are in"),
            ("", {"uv_unit": "lambda"}, "no observing wavelength"),
            ("", {"uv_unit": "Jy", "wavelength": WAVE * u.m}, "not a unit of u and v"),
            ("", {"uv_unit": "lambda", "wavelength": 1.3}, "must be a Quantity"),
            ("", {"stokes": "I"}, "no polarisation axis"),
            ("# wavelength = 0.0013\n", {"uv_unit": "lambda"}, "with no unit"),
            ("# u v amp phase weight\n", {"uv_unit": "lambda"}, "'amp', 'phase'"),
            ("# u[m] v[m] Re Im noise\n", {}, "'noise'"),
            ("# u v |V| Im weight\n", {"uv_unit": "lambda"}, r"'\|'"),
            ("# u[m] v[m] Re Im sigma\n", {"uv_unit": "lambda"}, "contradicts"),
            ("# u (m) v (m) Re Im weight\n", {"uv_unit": "lambda"}, "contradicts"),
            ("# u v Re[K] Im[K] weight\n", {"uv_unit": "lambda"}, "not a flux density"),
            ("# u[m] v[m] Re Im weight\n", {"uv_unit": "lambda"}, "contradicts"),
            ("# u[m] v[lambda] Re Im weight\n", {}, "different units"),
            ("# wavelength[mm] = 1.3\n", {"uv_unit": "m", "wavelength": 3 * u.mm}, "header says"),
            (
                "# wavelength[mm] = 1.3\n# frequency = 100 GHz\n",
                {"uv_unit": "m"},
                "more than one wavelength",
            ),
            ("u v re im weight\n", {}, "not a numeric table"),
        ],
    )
    def test_text(self, tmp_path: Path, header: str, kwargs: dict[str, Any], match: str) -> None:
        path = write_text(tmp_path / "uv.txt", columns(), header)
        with pytest.raises(UVTableError, match=match):
            read_uvtable(path, **kwargs)

    def test_columns_overrides_a_line_that_is_not_understood(self, tmp_path: Path) -> None:
        table = columns()
        table["u"], table["v"] = table["u"] / 1e3, table["v"] / 1e3
        table["re"], table["im"] = table["re"] * 1e3, table["im"] * 1e3
        table["weight"] = table["weight"] / 1e6
        header = "# u[klambda] v[klambda] visr[mJy] visi[mJy] weight[mJy^-2]\n"
        path = write_text(tmp_path / "uv.txt", table, header)
        check(read_uvtable(path, columns=["u", "v", "re", "im", "weight"], wavelength=WAVE * u.m))

    @pytest.mark.parametrize(
        "header",
        [
            "u[klambda] v[klambda] Real[mJy] Imag[mJy] wgt",
            "u (klambda) v (klambda) Re (mJy) Im (mJy) weight",
            "u[klambda]\tv[klambda]\tV_re[mJy]\tV_im[mJy]\tweights[mJy^-2]",
        ],
    )
    def test_units_in_other_spellings(self, tmp_path: Path, header: str) -> None:
        table = columns()
        table["u"], table["v"] = table["u"] / 1e3, table["v"] / 1e3
        table["re"], table["im"] = table["re"] * 1e3, table["im"] * 1e3
        table["weight"] = table["weight"] / 1e6
        path = write_text(tmp_path / "uv.txt", table, f"# {header}\n")
        check(read_uvtable(path, wavelength=WAVE * u.m))

    def test_a_sigma_column(self, tmp_path: Path) -> None:
        table = columns()
        table["weight"] = 1e3 / np.sqrt(table["weight"])  # sigma in mJy
        header = "# u[lambda] v[lambda] Re Im sigma[mJy]\n"
        path = write_text(tmp_path / "uv.txt", table, header)
        check(read_uvtable(path, wavelength=WAVE * u.m))
        table["weight"][0], table["weight"][1] = 0.0, np.nan
        got = read_uvtable(write_text(path, table, header), wavelength=WAVE * u.m)
        np.testing.assert_array_equal(np.flatnonzero(got.mask), [0, 1])
        assert (got.meta["n_flagged"], got.meta["n_nonfinite"]) == (1, 1)

    @pytest.mark.parametrize(
        "statement",
        [
            "rest frequency = 345.796 GHz",
            "Rest-frequency: 345.796 GHz",
            "reference frequency[GHz] = 345.796",
            "source HD 1, max freq = 345.796 GHz",
            "min wavelength = 0.8 mm",
        ],
    )
    def test_a_qualified_header_value_is_not_the_observing_one(
        self, tmp_path: Path, statement: str
    ) -> None:
        path = write_text(tmp_path / "uv.txt", columns(), f"# {statement}\n")
        with pytest.raises(UVTableError, match=r"no observing wavelength .*is not taken for it"):
            read_uvtable(path, uv_unit="lambda")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            got = read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m, conjugate=False)
        check(got)
        both = f"# {statement}\n# frequency = {C / WAVE / 1e9} GHz\n"
        check(read_uvtable(write_text(path, columns(), both), uv_unit="lambda"))

    @pytest.mark.parametrize(
        "statement",
        [
            "Observing wavelength[mm] = 1.3",
            "mean wavelength: 1.3 mm.",
            "wavelength[mm] = 1.3 mm, spectral setup: continuum",
            "source: HD 1; wavelength = 1.3e-3 m; bandwidth = 2 GHz",
        ],
    )
    def test_one_plain_header_value_is_read(self, tmp_path: Path, statement: str) -> None:
        path = write_text(tmp_path / "uv.txt", columns(), f"# {statement}\n")
        check(read_uvtable(path, uv_unit="lambda"))

    @pytest.mark.parametrize(
        "header",
        [
            "wavelength = 0.0013",
            "freq = 230 (GHz)",
            "frequency[GHz] = 230, 231, 232",
            "frequency[GHz] = 230-346",
            "frequency[GHz] = 230 to 346",
            "frequency[GHz] = 230,538",
            "frequency = 230 GHz - 346 GHz",
            "frequency = 230 GHz, and 346 GHz",
            "frequency = 230 GHz; 346 GHz",
            "frequency[GHz] = 230 MHz",
        ],
    )
    def test_an_unread_header_value_gives_way_to_the_argument(
        self, tmp_path: Path, header: str
    ) -> None:
        path = write_text(tmp_path / "uv.txt", columns(), f"# {header}\n")
        with pytest.raises(UVTableError, match="pass wavelength="):
            read_uvtable(path, uv_unit="lambda")
        with pytest.warns(UserWarning, match="read_uvtable: ignoring a header statement"):
            got = read_uvtable(path, uv_unit="lambda", wavelength=WAVE * u.m, conjugate=False)
        check(got)

    def test_unnamed_extra_columns(self, tmp_path: Path) -> None:
        table = columns()
        table["extra"] = np.zeros(N)
        with pytest.raises(UVTableError, match="6 columns and no comment line"):
            read_uvtable(write_text(tmp_path / "uv.txt", table), uv_unit="lambda")

    def test_npz_missing_and_empty(self, tmp_path: Path) -> None:
        np.savez(tmp_path / "uv.npz", u=np.zeros(2), v=np.zeros(2))
        with pytest.raises(UVTableError, match="no array for weight, re, im"):
            read_uvtable(tmp_path / "uv.npz", uv_unit="lambda")
        (tmp_path / "empty.txt").write_text("# nothing\n")
        with pytest.raises(UVTableError, match="no data rows"):
            read_uvtable(tmp_path / "empty.txt")

    def test_damaged_tables(self, tmp_path: Path) -> None:
        t = columns()
        kwargs: dict[str, Any] = {"uv_unit": "lambda", "wavelength": WAVE * u.m}
        zipped = write_text(tmp_path / "uv.txt.gz", t).read_bytes()
        corrupt = zipped[:20] + b"\xff" * 30 + zipped[50:]
        for content in (zipped[:15], zipped[:-12], corrupt):
            (tmp_path / "bad.gz").write_bytes(content)
            with pytest.raises(UVTableError, match=r"bad\.gz is a damaged or incomplete gzip"):
                read_uvtable(tmp_path / "bad.gz", **kwargs)
        whole = tmp_path / "uv.npz"
        np.savez_compressed(
            whole, u=t["u"], v=t["v"], V=t["re"] + 1j * t["im"], weights=t["weight"]
        )
        archive = whole.read_bytes()
        corrupt = archive[:60] + b"\xff" * 60 + archive[120:]
        for content in (b"", archive[:300], corrupt):
            (tmp_path / "bad.npz").write_bytes(content)
            with pytest.raises(UVTableError, match=r"bad\.npz is not a readable \.npz"):
                read_uvtable(tmp_path / "bad.npz", **kwargs)
        np.save(tmp_path / "one.npy", t["u"])
        (tmp_path / "one.npy").rename(tmp_path / "one.npz")
        with pytest.raises(UVTableError, match=r"one\.npz holds one bare array"):
            read_uvtable(tmp_path / "one.npz", **kwargs)
        none = np.zeros(0)
        np.savez(tmp_path / "none.npz", u=none, v=none, V=none + 0j, weights=none)
        with pytest.raises(UVTableError, match=r"none\.npz holds no data rows"):
            read_uvtable(tmp_path / "none.npz", **kwargs)

    def test_a_measurement_set_and_a_missing_path(self, tmp_path: Path) -> None:
        (tmp_path / "source.ms").mkdir()  # a measurement set is a directory
        with pytest.raises(UVTableError, match="exportuvfits"):
            read_uvtable(tmp_path / "source.ms")
        (tmp_path / "source.ms.contsub").mkdir()
        (tmp_path / "source.ms.contsub" / "table.dat").write_bytes(b"")
        with pytest.raises(UVTableError, match="exportuvfits"):
            read_uvtable(tmp_path / "source.ms.contsub")
        with pytest.raises(FileNotFoundError, match="read_uvtable: no uv table"):
            read_uvtable(tmp_path / "absent.txt")


def binary_table(position_angle: float, *, frank: bool = False) -> dict[str, np.ndarray]:
    """A uv table of a binary; ``frank`` writes it with the exp(+2 pi i) sign."""
    um, vm = baselines_m()
    # Short baselines, so a coarse image grid serves.
    ul, vl = um / 2.0e-2 * 1000.0, vm / 2.0e-2 * 1000.0
    x, y = (BINARY_SEPARATION * f(position_angle) * MAS for f in (np.sin, np.cos))
    envelope = np.exp(-2.0 * np.pi**2 * (BINARY_FWHM / 2.354820045 * MAS) ** 2 * (ul**2 + vl**2))
    vis = envelope * (1.0 + 0.3 * np.exp(-2j * np.pi * (ul * x + vl * y))) / 1.3
    if frank:
        vis = np.conj(vis)
    return {"u": ul, "v": vl, "re": vis.real, "im": vis.imag, "weight": np.full(N, 1.0e4)}


BINARY_SEPARATION, BINARY_FWHM = 5.0, 0.9  # mas


def binary_problem(data: VisibilitySet) -> FittingProblem:
    fov = 16.0 * u.mas
    instrument = Instrument(
        [FourierSample.from_observed(data, field_of_view=fov)], channel="sky", label="uv"
    )
    model = Binary.on_field(
        fov,
        4,
        channels="sky",
        component_fwhm=BINARY_FWHM,
        separation=st.uniform(2.0, 8.0),
        position_angle=st.uniform(0.0, 2 * np.pi),
        flux_ratio=0.3,
        flux=1.0,
    )
    return FittingProblem(
        model,
        DatasetCollection(
            {
                "uv": Dataset(
                    data, instrument, likelihood=Likelihood(ComplexGaussianFamily()), label="uv"
                )
            }
        ),
        seed=8120,
    )


def margin(data: VisibilitySet, position_angle: float) -> float:
    """log p at the true position angle minus log p at the mirrored one."""
    problem = binary_problem(data)
    truth = {"model.separation": BINARY_SEPARATION, "model.position_angle": position_angle}
    at_truth = problem.log_prob(truth)
    assert np.isfinite(at_truth)
    mirrored = {**truth, "model.position_angle": position_angle + np.pi}
    return float(at_truth - problem.log_prob(mirrored))


def test_the_container_composes_and_the_sign_is_the_steps(tmp_path: Path) -> None:
    """A binary read from a table scores higher at its position angle than mirrored."""
    pa = float(np.deg2rad(30.0))
    path = write_text(tmp_path / "uv.txt", binary_table(pa))
    data = read_uvtable(path, uv_unit="lambda", wavelength=2.0 * u.um, conjugate=False)
    assert margin(data, pa) > 100.0


class TestSign:
    def test_a_frank_convention_table_needs_conjugate(self, tmp_path: Path) -> None:
        east = float(np.pi / 2.0)
        path = write_text(tmp_path / "uv.txt", binary_table(east, frank=True))
        kwargs: dict[str, Any] = {"uv_unit": "lambda", "wavelength": 2.0 * u.um}
        right = read_uvtable(path, conjugate=True, **kwargs)
        assert margin(right, east) > 100.0
        wrong = read_uvtable(path, conjugate=False, **kwargs)
        assert margin(wrong, east) < -100.0

    def test_an_unstated_sign_warns_once(self, tmp_path: Path) -> None:
        path = write_text(tmp_path / "uv.txt", columns())
        kwargs: dict[str, Any] = {"uv_unit": "lambda", "wavelength": WAVE * u.m}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            got = read_uvtable(path, **kwargs)
        assert len(caught) == 1
        message = str(caught[0].message)
        assert message.startswith("ampere.interferometry.read_uvtable: uv.txt")
        assert "Pass convention=" in message
        assert "exportuvfits" not in message
        assert caught[0].filename == __file__
        assert got.meta["conjugate_stated"] is False
        assert got.meta["conjugated"] is False
        assert got.meta["convention"] is None
        assert got.meta["convention_source"] == "unstated"
        check(got)
        for stated in (True, False):
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                got = read_uvtable(path, conjugate=stated, **kwargs)
            assert got.meta["conjugate_stated"] is True
            assert got.meta["conjugated"] is stated
            assert got.meta["convention"] is None
            assert got.meta["convention_source"] == "conjugate"

    def test_an_unstated_sign_warns_for_uvfits(self, tmp_path: Path) -> None:
        path, _ = write_uvfits(tmp_path / "v.uvfits")
        with pytest.warns(UserWarning, match=r"Pass convention=.*needs convention='casa'"):
            got = read_uvtable(path)
        assert got.meta["conjugated"] is False
        assert got.meta["convention_source"] == "unstated"

    @pytest.mark.parametrize("form", ["text", "npz", "uvfits"])
    @pytest.mark.parametrize(("convention", "conjugated"), [("casa", True), ("ampere", False)])
    def test_the_convention_can_be_stated_for_any_format(
        self, tmp_path: Path, form: str, convention: str, conjugated: bool
    ) -> None:
        t = columns()
        kwargs: dict[str, Any] = {"uv_unit": "lambda", "wavelength": WAVE * u.m}
        if form == "text":
            path = write_text(tmp_path / "uv.txt", t)
        elif form == "npz":
            path = tmp_path / "uv.npz"
            np.savez(path, u=t["u"], v=t["v"], V=t["re"] + 1j * t["im"], weights=t["weight"])
        else:
            path, _ = write_uvfits(tmp_path / "v.uvfits")
            kwargs = {}
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            got = read_uvtable(path, convention=convention, **kwargs)
            # The switch it stands for may be given beside it.
            read_uvtable(path, convention=convention, conjugate=conjugated, **kwargs)
        sky = gaussian(got.u.values, got.v.values)
        assert np.abs(sky.imag).max() > 0.01
        np.testing.assert_allclose(got.visibility, np.conj(sky) if conjugated else sky, atol=1e-6)
        assert got.meta["conjugated"] is conjugated
        assert got.meta["conjugate_stated"] is True
        assert got.meta["convention"] == convention
        assert got.meta["convention_source"] == "convention"

    @pytest.mark.parametrize(("convention", "conjugate"), [("casa", False), ("ampere", True)])
    def test_a_contradictory_pair_is_refused(
        self, tmp_path: Path, convention: str, conjugate: bool
    ) -> None:
        table = write_text(tmp_path / "uv.txt", columns())
        uvfits, _ = write_uvfits(tmp_path / "v.uvfits")
        for path in (table, uvfits):
            with pytest.raises(
                UVTableError, match=f"convention='{convention}' and conjugate={conjugate}"
            ):
                read_uvtable(path, convention=convention, conjugate=conjugate)

    @pytest.mark.parametrize("name", ["CASA", "aips", ""])
    def test_an_unknown_convention_is_refused(self, tmp_path: Path, name: str) -> None:
        path = write_text(tmp_path / "uv.txt", columns())
        with pytest.raises(UVTableError, match="'casa', 'ampere', or None"):
            read_uvtable(path, convention=name)
