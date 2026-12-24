"""``ampere.photometry.library``: filters from every source, resolved by name (W8.5).

Offline throughout, on invented curves in the SVO's layout (``conftest.py``). The
rows on the SVO's own replies skip unless a developer has fetched them, and the one live
row without ``AMPERE_NETWORK_TESTS=1``.
"""

from __future__ import annotations

import http.client
import json
import textwrap
import threading
import urllib.error
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest
from astropy.table import Table

from ampere.backends.reference import SyntheticPhotometry, bundled_filter_library
from ampere.core import Spectrum, TransformationError
from ampere.photometry import (
    ALMA_BANDS,
    FilterError,
    FilterLibrary,
    TopHat,
    UnknownFilterError,
    from_windows,
    library,
)

from .conftest import CENTRES, DATA, real_names, svo_votable, triangle

C_UM_GHZ = 299792.458  # micron x GHz

NOT_ON_SVO = (
    b'<?xml version="1.0"?>\n<VOTABLE version="1.1"><INFO name="QUERY_STATUS" value="ERROR">'
    b"<DESCRIPTION>Filter not found: </DESCRIPTION></INFO></VOTABLE>"
)


def ramp(grid: np.ndarray) -> Spectrum:
    """``f_nu = lambda``, Jy with lambda in micron."""
    return Spectrum(grid * u.um, grid * u.Jy)


class TestTheSVO:
    def test_a_reply_is_read_in_its_own_unit_and_convention(self, tmp_path: Path) -> None:
        # A lopsided curve, so that the two conventions' pivots differ.
        x, y = np.array([1.0, 1.1, 1.5, 2.0]), np.array([0.0, 1.0, 0.2, 0.0])
        # The trapezoid rule's weights, by hand; the end points count for nothing here.
        w = y * np.array([0.0, 0.25, 0.45, 0.0])
        expected = {
            "photon": np.sqrt(np.sum(w * x) / np.sum(w / x)),
            "energy": np.sqrt(np.sum(w) / np.sum(w / x**2)),
        }
        assert expected["photon"] / expected["energy"] > 1.005
        (tmp_path / "Made").mkdir()
        for detector, pivot in expected.items():
            for unit, factor in (("Angstrom", 1e4), ("nm", 1e3), ("um", 1.0)):
                name = f"Made/Up.{detector}-{unit}"
                (tmp_path / f"{name}.vot").write_bytes(
                    svo_votable(
                        name,
                        x * factor,
                        y,
                        unit=unit,
                        detector=detector,
                        params={"ZeroPoint": "1594.0", "ZeroPointUnit": "Jy", "MagSys": "Vega"},
                    )
                )
                item = FilterLibrary(cache=tmp_path, offline=True)[name]
                assert (item.unit, item.detector) == (u.Unit(unit), detector)  # type: ignore[attr-defined]
                assert item.pivot == pytest.approx(pivot, rel=1e-12)
                assert item.zero_point == 1594.0 and item.meta["mag_sys"] == "Vega"
                assert item.meta["svo_id"] == name

    # Pivots and zero points as the SVO publishes them; the 2MASS and WISE zero
    # points are the surveys' own (Cohen et al. 2003; Jarrett et al. 2011).
    @pytest.mark.parametrize(
        ("name", "detector", "pivot", "zero_point"),
        [
            ("2MASS/2MASS.J", "photon", 1.2393088853, 1594.0),
            ("2MASS/2MASS.Ks", "photon", 2.1638605862, 666.8),
            ("WISE/WISE.W1", "energy", 3.3682213250, 309.54),
            ("IRAS/IRAS.60mu", "energy", 58.190390846, 1.3418581865),
            ("APEX/LABOCA.345GHz", "energy", 875.52111540, 0.0046086349731),
        ],
    )
    def test_the_pivot_and_zero_point_are_the_published_ones(
        self, service: FilterLibrary, name: str, detector: str, pivot: float, zero_point: float
    ) -> None:
        item = service[name]
        assert item.detector == detector
        # The pivot is computed here, from the curve; the service only checks it.
        assert item.pivot == pytest.approx(pivot, rel=1e-6)
        assert item.zero_point == pytest.approx(zero_point, rel=1e-9)
        assert item.meta["svo_id"] == name

    def test_every_real_pivot_agrees_with_the_service(self, service: FilterLibrary) -> None:
        # Both conventions: the photon formula misses an energy filter by per cents.
        for name in service._cached():
            item = service[name]
            assert item.pivot == pytest.approx(item.meta["svo_pivot_um"], rel=1e-6), name

    def test_a_fetch_fills_the_cache_and_the_cache_serves_offline(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        asked: list[str] = []
        body = triangle("2MASS/2MASS.J", 1.24)

        def serve(url: str, **kwargs: object) -> bytes:
            asked.append(url)
            return body

        monkeypatch.setattr(library, "_download", serve)
        first = FilterLibrary(cache=tmp_path).fetch("2MASS/2MASS.J")
        assert asked == [f"{library.SVO_URL}?ID=2MASS/2MASS.J"]
        assert [str(p.relative_to(tmp_path)) for p in tmp_path.rglob("*.vot*")] == [
            "2MASS/2MASS.J.vot"
        ]
        assert (tmp_path / "2MASS" / "2MASS.J.vot").read_bytes() == body
        again = FilterLibrary(cache=tmp_path, offline=True).fetch("2MASS/2MASS.J")
        assert len(asked) == 1 and again == first

    def test_a_cache_in_the_services_layout_serves_every_filter(
        self, synthetic: FilterLibrary
    ) -> None:
        assert sorted(synthetic._cached()) == sorted(real_names())
        for name, centre in CENTRES.items():
            assert synthetic[name].pivot == pytest.approx(centre, rel=3e-3), name

    def test_the_default_cache_is_the_users(self, tmp_path: Path) -> None:
        assert FilterLibrary().cache == tmp_path / "xdg" / "ampere" / "filters"

    def test_a_name_the_service_does_not_know_is_refused_and_not_cached(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        listing = (
            b'<VOTABLE version="1.1"><RESOURCE><TABLE><FIELD name="filterID" datatype="char" '
            b'arraysize="*"/><DATA><TABLEDATA><TR><TD>Roman/WFI.Prism</TD></TR><TR><TD>'
            b"Roman/WFI.F213</TD></TR></TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
        )
        monkeypatch.setattr(
            library, "_download", lambda url, **kw: listing if "Facility=" in url else NOT_ON_SVO
        )
        with pytest.raises(UnknownFilterError, match=r"not on the SVO.*'Roman/WFI\.Prism'"):
            FilterLibrary(cache=tmp_path)["Roman/WFI.FPrism"]
        assert not list(tmp_path.rglob("*.vot*"))

    def test_an_unreachable_service_and_an_offline_library_say_so(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        def down(url: str, **kwargs: object) -> bytes:
            raise urllib.error.URLError("no route to host")

        monkeypatch.setattr(library, "_download", down)
        with pytest.raises(UnknownFilterError, match=r"could not be reached.*no route to host"):
            FilterLibrary(cache=tmp_path)["2MASS/2MASS.J"]
        with pytest.raises(UnknownFilterError, match="offline"):
            FilterLibrary(cache=tmp_path, offline=True)["2MASS/2MASS.J"]

    @pytest.mark.parametrize("damage", ["empty", "html", "half", "no table"])
    def test_a_damaged_cache_file_is_fetched_again_or_named(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, damage: str
    ) -> None:
        body = triangle("2MASS/2MASS.J", 1.24)
        path = tmp_path / "2MASS" / "2MASS.J.vot"
        path.parent.mkdir()
        path.write_bytes(
            {
                "empty": b"",
                "html": b"<html>Log in to continue</html>",
                "half": body[: len(body) // 2],
                "no table": NOT_ON_SVO,
            }[damage]
        )
        with pytest.raises(
            UnknownFilterError, match=r"'2MASS/2MASS\.J' \(its cache file"
        ) as caught:
            FilterLibrary(cache=tmp_path, offline=True)["2MASS/2MASS.J"]
        assert str(path) in str(caught.value) and "offline" in str(caught.value)
        assert "did you mean" not in str(caught.value)
        monkeypatch.setattr(library, "_download", lambda url, **kw: body)
        assert FilterLibrary(cache=tmp_path)["2MASS/2MASS.J"].detector == "photon"
        assert path.read_bytes() == body

    def test_a_reply_cut_short_is_an_unreachable_service(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        def cut(*args: object, **kwargs: object) -> None:
            raise http.client.IncompleteRead(b"<VOT", 100)

        monkeypatch.setattr(library.urllib.request, "urlopen", cut)
        with pytest.raises(UnknownFilterError, match=r"could not be reached: IncompleteRead"):
            FilterLibrary(cache=tmp_path)["2MASS/2MASS.J"]

    def test_a_cache_that_cannot_be_written_costs_a_warning_not_the_curve(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        body = triangle("2MASS/2MASS.J", 1.24)
        monkeypatch.setattr(library, "_download", lambda url, **kw: body)
        (tmp_path / "file").write_text("in the way")
        cache = tmp_path / "file" / "cache"
        with pytest.warns(UserWarning, match=r"^ampere\.photometry: the filter cache") as caught:
            item = FilterLibrary(cache=cache)["2MASS/2MASS.J"]
        assert item.pivot == pytest.approx(1.24, rel=3e-3)
        assert str(cache) in str(caught[0].message) and caught[0].filename == __file__

    def test_eight_threads_may_fetch_one_filter(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        body = triangle("2MASS/2MASS.J", 1.24)
        together = threading.Barrier(8, timeout=30)

        def serve(url: str, **kwargs: object) -> bytes:
            together.wait()
            return body

        monkeypatch.setattr(library, "_download", serve)
        for attempt in range(20):
            cache = tmp_path / str(attempt)
            with ThreadPoolExecutor(8) as pool, warnings.catch_warnings():
                warnings.simplefilter("error")
                got = list(
                    pool.map(lambda _, c=cache: FilterLibrary(cache=c)["2MASS/2MASS.J"], range(8))
                )
            assert all(item == got[0] for item in got)
            kept = [path for path in cache.rglob("*") if path.is_file()]
            assert kept == [cache / "2MASS" / "2MASS.J.vot"] and kept[0].read_bytes() == body
            assert [path.name for path in cache.rglob("*") if path.is_dir()] == ["2MASS"]
        # As readable as any other file its owner writes: the cache may be shared.
        plain = tmp_path / "plain"
        plain.write_bytes(b"")
        assert kept[0].stat().st_mode == plain.stat().st_mode

    def test_a_cached_file_for_another_filter_is_not_served(self, tmp_path: Path) -> None:
        # What a case-insensitive file system does to '2MASS.j'.
        (tmp_path / "2MASS").mkdir()
        (tmp_path / "2MASS" / "2MASS.j.vot").write_bytes(triangle("2MASS/2MASS.J", 1.24))
        with pytest.raises(UnknownFilterError, match=r"2MASS.j"):
            FilterLibrary(cache=tmp_path, offline=True)["2MASS/2MASS.j"]

    @pytest.mark.parametrize("name", ["../2MASS.J", "2MASS/../x", "/etc/passwd", "a/b/c", "a/.b"])
    def test_a_name_cannot_leave_the_cache(self, synthetic: FilterLibrary, name: str) -> None:
        with pytest.raises(UnknownFilterError, match=r"not in the library|not in the cache"):
            synthetic[name]
        assert name == "2MASS/../x" or library._svo_parts(name) is None

    @pytest.mark.svo_live
    def test_the_service_still_answers_as_recorded(self, tmp_path: Path) -> None:
        live = FilterLibrary(cache=tmp_path)["2MASS/2MASS.J"]
        assert live.pivot == pytest.approx(1.2393088853, rel=1e-6)
        with pytest.raises(UnknownFilterError, match=r"did you mean .*'Roman/WFI\.Prism'"):
            FilterLibrary(cache=tmp_path)["Roman/WFI.FPrism"]


class TestEdges:
    @pytest.mark.parametrize("name", list(ALMA_BANDS))
    def test_an_alma_band_sits_at_its_handbook_edges(self, name: str) -> None:
        low, high = ALMA_BANDS[name]
        item = FilterLibrary()[name]
        assert item.detector == "energy"
        blue, red = C_UM_GHZ / high, C_UM_GHZ / low
        assert item.edges()[0] == pytest.approx([blue, red], rel=1e-12)  # type: ignore[attr-defined]
        # A top-hat's energy pivot is the geometric mean of its edges.
        assert item.pivot == pytest.approx(np.sqrt(blue * red), rel=1e-12)
        grid = np.linspace(0.9 * blue, 1.1 * red, 20001)
        step = SyntheticPhotometry.from_library([name], grid, library=FilterLibrary())
        assert step.pivots()[0] == pytest.approx(np.sqrt(blue * red), rel=1e-4)

    def test_alma_band_six_is_the_table_of_the_handbook(self) -> None:
        assert ALMA_BANDS["ALMA/ALMA.B6"] == (211.0, 275.0)
        assert list(ALMA_BANDS) == [f"ALMA/ALMA.B{n}" for n in range(1, 11)]

    def test_a_top_hat_takes_micron_frequency_and_either_order(self) -> None:
        grid = np.linspace(1000.0, 1500.0, 501)
        blue, red = C_UM_GHZ / 275.0, C_UM_GHZ / 211.0
        expected = ((grid >= blue) & (grid <= red)).astype(float)
        for item in (
            TopHat("a", 211 * u.GHz, 275 * u.GHz),
            TopHat("a", 275 * u.GHz, 211 * u.GHz),
            TopHat("a", blue, red),
            TopHat("a", 0.275, 0.211, unit="THz"),
        ):
            assert np.array_equal(item.response(grid), expected)

    def test_the_photon_pivot_of_a_top_hat(self) -> None:
        item = TopHat("t", 1.0, 2.0, detector="photon")
        assert item.pivot == pytest.approx(np.sqrt(1.5 / np.log(2.0)), rel=1e-12)

    def test_windows_are_one_inside_and_zero_between(self) -> None:
        item = from_windows("B6", [[213, 215], [230, 228], [214, 217]])
        nu = np.linspace(205.0, 240.0, 3501)[::-1]
        inside = ((nu >= 213) & (nu <= 217)) | ((nu >= 228) & (nu <= 230))
        away = np.min(np.abs(nu[:, None] - [213, 217, 228, 230]), axis=1) > 1e-6
        got = item.response(C_UM_GHZ / nu)
        assert np.array_equal(got[away], inside[away].astype(float))
        assert item.edges().shape == (2, 2)  # the overlapping pair is merged

    def test_a_window_no_grid_point_falls_in_is_refused(self) -> None:
        item = from_windows("B6", [[213, 215], [228, 230]])
        with pytest.raises(FilterError, match="no point of the wavelength grid"):
            item.response(np.array([1290.0, 1310.0, 1350.0]))

    def test_bad_edges_are_refused(self) -> None:
        for windows in ([[1.0, 1.0]], [[1.0, 2.0, 3.0]], [[0.0, 1.0]], [1.0, 2.0]):
            with pytest.raises(FilterError):
                from_windows("bad", windows)
        with pytest.raises(FilterError, match="both"):
            TopHat("bad", 1.0, 2.0 * u.um)
        with pytest.raises(FilterError, match="not a unit of wavelength"):
            TopHat("bad", 1.0, 2.0, unit="Jy")


class TestAUsersOwnCurve:
    """A triangle, 0 at 1 um, 1 at 2 um and 0 at 3 um, integrated by hand.

    With ``f_nu = lambda`` the photon mean is ``INT T / INT T/lambda`` and the
    energy mean ``INT T/lambda / INT T/lambda**2``; the integrals are 1,
    ``S = 3 ln 1.5 - ln 2`` and ``ln(4/3)``.
    """

    WAVELENGTH = np.array([1.0, 2.0, 3.0])
    CURVE = np.array([0.0, 1.0, 0.0])
    S = 3.0 * np.log(1.5) - np.log(2.0)
    EXPECTED = {"photon": 1.0 / S, "energy": S / np.log(4.0 / 3.0)}  # noqa: RUF012
    GRID = np.linspace(0.8, 3.2, 4801)

    @pytest.mark.parametrize("detector", ["photon", "energy"])
    def test_it_integrates_to_the_hand_computed_value_beside_a_library_filter(
        self, any_library: FilterLibrary, detector: str
    ) -> None:
        any_library.add("MINE", self.WAVELENGTH, self.CURVE, unit="um", detector=detector)
        step = SyntheticPhotometry.from_library(
            ["2MASS/2MASS.H", "MINE"], self.GRID, library=any_library
        )
        assert step.detectors == ("photon", detector)
        values = step(ramp(self.GRID), None).values
        assert values[1] == pytest.approx(self.EXPECTED[detector], rel=1e-6)
        curve = any_library["2MASS/2MASS.H"].response(self.GRID)
        by_hand = np.trapezoid(curve, self.GRID) / np.trapezoid(curve / self.GRID, self.GRID)
        assert values[0] == pytest.approx(by_hand, rel=1e-9)

    @pytest.mark.parametrize(
        ("item", "grid", "covered"),
        [
            # The triangle loses the corner beyond 2.5 um: 0.5 x 0.5 / 2 of its unit area.
            ("triangle", np.linspace(0.5, 2.5, 401), "87.5"),
            ("triangle", np.linspace(2.0, 4.0, 401)[::-1], "50"),
            ("top-hat", np.linspace(1.25, 9.0, 401), "75"),
        ],
    )
    def test_a_filter_the_grid_cuts_off_is_warned_about(
        self, item: str, grid: np.ndarray, covered: str
    ) -> None:
        held = FilterLibrary([TopHat("top-hat", 1.0, 2.0)])
        held.add("triangle", self.WAVELENGTH, self.CURVE, unit="um", detector="photon")
        with pytest.warns(
            UserWarning, match=rf"covers only {covered} per cent.*'{item}'"
        ) as caught:
            got = held[item].response(grid)
        assert len(caught) == 1 and str(caught[0].message).startswith("ampere.photometry: ")
        assert "Extend the model's grid" in str(caught[0].message)
        # Said, not changed.
        x, y = {"triangle": (self.WAVELENGTH, self.CURVE), "top-hat": ([1, 2], [1, 1])}[item]
        assert np.array_equal(got, np.interp(grid, x, y, left=0.0, right=0.0))
        # Through a step, the warning points at the line that asked for it.
        with pytest.warns(UserWarning, match=f"per cent.*'{item}'") as caught:
            SyntheticPhotometry.from_library([item], np.sort(grid), library=held)
        assert caught[0].filename == __file__

    def test_a_filter_inside_the_grid_or_all_but_is_not(self) -> None:
        held = FilterLibrary(
            [TopHat("top-hat", 1.0, 2.0), from_windows("W", [[213, 217], [228, 232]])]
        )
        held.add("triangle", self.WAVELENGTH, self.CURVE, unit="um", detector="photon")
        held.add("box", self.WAVELENGTH, np.ones(3), unit="um", detector="energy")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for name in ("top-hat", "triangle", "box"):
                held[name].response(self.GRID)
                held[name].response(np.linspace(1.0, 3.0, 401))  # to its very edges
            held["W"].response(np.linspace(1200.0, 1500.0, 3001))
            held["triangle"].response(np.linspace(1.0, 2.9, 401))  # half a per cent lost
            held["triangle"].response(np.array([1.5]))

    def test_every_form_gives_the_same_filter(self, tmp_path: Path) -> None:
        nm = self.WAVELENGTH * 1000.0
        plain = tmp_path / "plain.dat"
        plain.write_text("# a comment\n1000 0\n2000 1\n3000 0\n")
        legacy = tmp_path / "legacy.csv"  # makeFilterSet.py's layout
        legacy.write_text("Wavelength, Transmission\nnm, photon\n1000, 0\n2000, 1\n3000, 0\n")
        vot = tmp_path / "mine.vot"
        Table({"Wavelength": nm * u.nm, "Transmission": self.CURVE}).write(vot, format="votable")
        held = FilterLibrary()
        items = [
            held.add("a", nm, self.CURVE, unit="nm", detector="photon"),
            held.add("b", nm * u.nm, self.CURVE, detector="photon"),
            held.add("c", Table({"w": nm * u.nm, "t": self.CURVE}), detector="photon"),
            held.add("d", plain, unit="nm", detector="photon"),
            held.add("e", legacy),
            held.add("f", vot, detector="photon"),
        ]
        for item in items:
            assert np.array_equal(item.wavelength, nm)  # type: ignore[attr-defined]
            assert (item.unit, item.detector) == (u.nm, "photon")  # type: ignore[attr-defined]
            assert np.allclose(item.response(self.GRID), items[0].response(self.GRID), atol=1e-15)

    def test_an_svo_votable_brings_its_own_detector(self, any_cache: Path) -> None:
        item = FilterLibrary().add("J", any_cache / "2MASS" / "2MASS.J.vot")
        assert (item.name, item.detector) == ("J", "photon")

    def test_a_users_votable_without_a_unit_needs_one_and_takes_it(self, tmp_path: Path) -> None:
        path = tmp_path / "mine.vot"
        path.write_bytes(svo_votable(None, self.WAVELENGTH * 1000.0, self.CURVE, unit=None))
        held = FilterLibrary()
        with pytest.raises(FilterError, match=r"'x'.*no unit\. Pass unit="):
            held.add("x", path)
        item = held.add("x", path, unit="nm")
        assert item.unit == u.nm and item.meta["source"] == "user"  # type: ignore[attr-defined]
        assert np.allclose(item.response([1.0, 1.5, 2.0, 3.0]), [0.0, 0.5, 1.0, 0.0])
        # The service's own reply is in angstrom, said or not.
        path.write_bytes(svo_votable("Made/Up.X", [1e4, 2e4, 3e4], self.CURVE, unit=None))
        assert held.add("y", path).unit == u.AA  # type: ignore[attr-defined]
        with pytest.raises(FilterError, match="drop one"):
            held.add("z", path, unit="nm")

    def test_the_detector_and_the_unit_are_never_guessed(self, tmp_path: Path) -> None:
        held = FilterLibrary()
        with pytest.raises(FilterError, match="detector='photon'"):
            held.add("x", self.WAVELENGTH, self.CURVE, unit="um")
        with pytest.raises(FilterError, match="no unit"):
            held.add("x", self.WAVELENGTH, self.CURVE, detector="photon")
        with pytest.raises(FilterError, match="drop one"):
            held.add("x", self.WAVELENGTH * u.um, self.CURVE, unit="nm", detector="photon")
        with pytest.raises(FilterError, match=r"'photon'.*or.*'energy'"):
            held.add("x", self.WAVELENGTH, self.CURVE, unit="um", detector="ccd")
        assert "x" not in held

    def test_a_bad_curve_is_refused_by_name(self) -> None:
        held = FilterLibrary()
        for wavelength, curve, reason in (
            ([1.0, 3.0, 2.0], [0, 1, 0], "neither increasing nor decreasing"),
            ([1.0, 2.0, 3.0], [0, np.nan, 0], "non-finite"),
            ([0.0, 2.0, 3.0], [0, 1, 0], "positive"),
            ([1.0, 2.0, 3.0], [0, 0, 0], "nowhere positive"),
            ([1.0, 2.0], [0, 1, 0], "one length"),
        ):
            with pytest.raises(FilterError, match=f"'x'.*{reason}"):
                held.add("x", wavelength, curve, unit="um", detector="photon")

    def test_a_held_name_is_not_overwritten_unless_told(self) -> None:
        held = FilterLibrary()
        with pytest.raises(FilterError, match="already holds"):
            held.add(TopHat("ALMA/ALMA.B6", 213 * u.GHz, 217 * u.GHz))
        held.add(TopHat("ALMA/ALMA.B6", 213 * u.GHz, 217 * u.GHz), replace=True)
        assert held["ALMA/ALMA.B6"].pivot == pytest.approx(C_UM_GHZ / np.sqrt(213 * 217), rel=1e-12)

    def test_the_library_is_saved_and_reloaded_unchanged(
        self, synthetic: FilterLibrary, tmp_path: Path
    ) -> None:
        synthetic.fetch("2MASS/2MASS.J", "IRAS/IRAS.60mu")
        synthetic.add("MINE", self.WAVELENGTH / 3.0, self.CURVE, unit="nm", detector="energy")
        synthetic.add(from_windows("W", [[213, 217], [228, 230.1]]))
        path = synthetic.save(tmp_path / "filters.json")
        loaded = FilterLibrary.load(path, offline=True)
        assert loaded == synthetic and loaded.names == synthetic.names
        names = ["2MASS/2MASS.J", "IRAS/IRAS.60mu", "W", "ALMA/ALMA.B7"]
        grid = np.geomspace(0.9, 1500.0, 8000)
        a = SyntheticPhotometry.from_library(names, grid, library=synthetic)
        b = SyntheticPhotometry.from_library(names, grid, library=path)
        for buffer in ("response", "weights", "pivot"):
            assert np.array_equal(a.buffers[buffer].array, b.buffers[buffer].array)
        assert a.detectors == b.detectors

    def test_a_file_that_is_not_a_library_is_refused(self, tmp_path: Path) -> None:
        path = tmp_path / "x.json"
        path.write_text("[]")
        with pytest.raises(FilterError, match="not a filter library"):
            FilterLibrary.load(path)
        path.write_text(json.dumps({"format": "ampere-filter-library", "version": 99}))
        with pytest.raises(FilterError, match="version 99"):
            FilterLibrary.load(path)


class TestFromAList:
    """Issue #84's ``filters.csv``, offline."""

    def test_the_issues_file_names_the_two_filters_the_svo_does_not_have(
        self, any_cache: Path
    ) -> None:
        with pytest.raises(UnknownFilterError) as caught:
            FilterLibrary.from_csv(DATA / "filters.csv", cache=any_cache, offline=True)
        text = str(caught.value)
        assert "2 of 42 filters not found" in text
        assert "ROMAN_WFI_FPRISM" in text and "'Roman/WFI.Prism'" in text
        assert "ROMAN_WFI_FGRISM" in text and "'Roman/WFI.Grism'" in text

    def test_the_other_forty_build_a_library(self, any_cache: Path) -> None:
        with pytest.warns(UserWarning, match="left out"):
            held = FilterLibrary.from_csv(
                DATA / "filters.csv", cache=any_cache, offline=True, missing="warn"
            )
        wanted = [line.split(",")[0] for line in (DATA / "filters.csv").read_text().splitlines()]
        assert set(wanted) - set(held) == {"ROMAN_WFI_FPRISM", "ROMAN_WFI_FGRISM"}
        assert held["ALMA_B6"].pivot == held["ALMA/ALMA.B6"].pivot
        assert held["AKARI_S9"].meta["svo_id"] == "AKARI/IRC.S9W"
        assert held["EUCLID_NISP_Y"].detector == "photon"

    def test_the_corrected_list_loads_whole(self, tmp_path: Path, any_cache: Path) -> None:
        path = tmp_path / "filters.csv"
        text = (DATA / "filters.csv").read_text()
        path.write_text(
            "name,svo name\n" + text.replace("FPrism", "Prism").replace("FGrism", "Grism")
        )
        held = FilterLibrary.from_csv(path, cache=any_cache, offline=True)
        assert len(held) == 42 + len(FilterLibrary())

    def test_a_curve_beside_the_list_is_used_first(self, tmp_path: Path) -> None:
        # gen_alma_effective_filter_curve.py writes ALMA/ALMA.B6.csv; a user who
        # has one means it, not the whole band.
        (tmp_path / "ALMA").mkdir()
        (tmp_path / "ALMA" / "ALMA.B6.csv").write_text(
            "wavelength, transmission\num, energy\n1300, 0\n1310, 1\n1320, 0\n"
        )
        (tmp_path / "list.csv").write_text("# mine\nMINE,ALMA/ALMA.B6\nBAND,ALMA/ALMA.B7\n")
        held = FilterLibrary.from_csv(tmp_path / "list.csv", offline=True)
        assert held["MINE"].pivot == pytest.approx(1310.0, rel=1e-3)
        assert held["BAND"] == held["ALMA/ALMA.B7"].renamed("BAND")

    def test_only_recognised_titles_are_skipped(
        self, tmp_path: Path, synthetic_cache: Path
    ) -> None:
        path = tmp_path / "l.csv"
        for titles in ("name,source", "Filter,SVO_ID", "Filter Name, svo-identifier"):
            path.write_text(f"{titles}\nJ,2MASS/2MASS.J\n")
            held = FilterLibrary.from_csv(path, cache=synthetic_cache, offline=True)
            assert set(held) - set(FilterLibrary()) == {"J"}
        # A mistyped first row is a filter that cannot be found, not a title.
        for first, reason in (
            ("MY_FILTER,my_filtr", r"1 of 2 filters not found\. MY_FILTER: 'my_filtr'"),
            ("H,2MASS.H", r"H: '2MASS\.H'.*did you mean.*'2MASS/2MASS\.H'"),
        ):
            path.write_text(f"{first}\nJ,2MASS/2MASS.J\n")
            with pytest.raises(UnknownFilterError, match=reason):
                FilterLibrary.from_csv(path, cache=synthetic_cache, offline=True)

    def test_a_malformed_list_is_refused(self, tmp_path: Path, synthetic_cache: Path) -> None:
        path = tmp_path / "l.csv"
        path.write_text("A,2MASS/2MASS.J\nA,2MASS/2MASS.H\n")
        with pytest.raises(FilterError, match="more than once"):
            FilterLibrary.from_csv(path, cache=synthetic_cache, offline=True)
        path.write_text("A,2MASS/2MASS.J,extra\n")
        with pytest.raises(FilterError, match="two entries"):
            FilterLibrary.from_csv(path, cache=synthetic_cache, offline=True)


class TestThePyphotLibraries:
    NAMES = ("2MASS_J", "STROMGREN_B", "AKARI_S9W", "HERSCHEL_SPIRE_PLW", "JCMT_SCUBA2_850")
    GRID = np.geomspace(0.3, 1000.0, 5000)

    def test_an_imported_filter_is_the_one_pyphot_reads(self) -> None:
        pyphot = pytest.importorskip("pyphot")
        opened = pyphot.get_library(fname=str(bundled_filter_library()))
        by_path = FilterLibrary.from_pyphot(names=self.NAMES)
        by_object = FilterLibrary.from_pyphot(opened, names=self.NAMES)
        curves = opened.load_filters(list(self.NAMES), interp=True, lamb=self.GRID * u.um)
        for held in (by_path, by_object):
            step = SyntheticPhotometry.from_library(self.NAMES, self.GRID, library=held)
            for row, pivot, kind, curve in zip(
                step.buffers["response"].array, step.pivots(), step.detectors, curves, strict=True
            ):
                assert np.abs(row - curve.transmit).max() <= 1e-12
                assert pivot == pytest.approx(curve.lpivot.to_value(u.um), rel=1e-12)
                assert kind == curve.dtype

    def test_the_file_the_docs_write_for_a_legacy_script_reads_in_pyphot(
        self, synthetic: FilterLibrary, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        pyphot = pytest.importorskip("pyphot")
        page = (DATA.parents[1] / "docs" / "source" / "photometry_spectra.rst").read_text()
        block = page.split("_photometry-spectra-legacy-filters:")[1]
        block = block.split(".. code-block:: python\n\n")[1].split("\nCheck the names")[0]
        monkeypatch.chdir(tmp_path)
        names = ["2MASS/2MASS.J", "ALMA/ALMA.B6"]
        exec(textwrap.dedent(block), {"library": synthetic, "names": names})
        opened = pyphot.get_library(fname="my_filters.hd5")
        for name in names:
            curve = opened[name.replace("/", "_")]
            assert curve.dtype == synthetic[name].detector
            assert curve.lpivot.to_value(u.um) == pytest.approx(synthetic[name].pivot, rel=1e-4)

    def test_a_path_mixes_with_the_built_in_bands(self) -> None:
        step = SyntheticPhotometry.from_library(
            ["2MASS_J", "ALMA/ALMA.B9"], self.GRID, library=bundled_filter_library()
        )
        assert step.detectors == ("photon", "energy")

    def test_an_unknown_name_lists_its_near_matches_whatever_the_case(self) -> None:
        # PR #83: STROMGREN_b against the library's STROMGREN_B, dropped silently
        # by the legacy reader.
        for ask in (
            lambda: SyntheticPhotometry.from_library(["STROMGREN_b"], self.GRID),
            lambda: FilterLibrary.from_pyphot(names=["STROMGREN_b"]),
        ):
            with pytest.raises(UnknownFilterError, match=r"did you mean 'STROMGREN_B'"):
                ask()

    def test_an_unknown_name_is_still_a_key_error_with_a_plain_message(
        self, synthetic: FilterLibrary
    ) -> None:
        with pytest.raises(KeyError) as caught:
            synthetic["NOPE"]
        assert isinstance(caught.value, FilterError) and isinstance(caught.value, ValueError)
        assert str(caught.value).startswith("unknown filter(s): 'NOPE' (not in the library)")
        assert str(caught.value) == caught.value.args[0]

    def test_every_unknown_name_is_reported_at_once(self, synthetic: FilterLibrary) -> None:
        with pytest.raises(UnknownFilterError, match=r"'2mass/2mass\.j'.*'2MASS/2MASS\.J'.*'NOPE'"):
            synthetic.resolve(["2mass/2mass.j", "NOPE"])

    def test_the_fallback_warns_and_names_the_fix(self) -> None:
        with pytest.warns(UserWarning, match=r"ampere\.photometry: \['2MASS_J'\].*\.save\("):
            SyntheticPhotometry.from_library(["2MASS_J", "ALMA/ALMA.B9"], self.GRID)

    def test_a_library_given_explicitly_does_not_warn(self, tmp_path: Path) -> None:
        path = FilterLibrary.from_pyphot(names=["2MASS_J"]).save(tmp_path / "f.json")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            SyntheticPhotometry.from_library(["2MASS_J"], self.GRID, library=path)

    def test_without_the_bundle_the_name_is_refused(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(library, "bundled_filter_library", lambda: Path("/nowhere/x.hd5"))
        with pytest.raises(UnknownFilterError, match="2MASS_J"):
            SyntheticPhotometry.from_library(["2MASS_J"], self.GRID)
        with pytest.raises(FilterError, match="does not carry ampere_allfilters"):
            FilterLibrary.from_pyphot()

    def test_a_filter_that_declares_no_detector_must_be_told(self, tmp_path: Path) -> None:
        h5py = pytest.importorskip("h5py")
        rows = np.array(
            [(0.0, 1.0), (1.0, 2.0), (0.0, 3.0)], dtype=[("THROUGHPUT", "f8"), ("WAVELENGTH", "f8")]
        )
        path = tmp_path / "mine.hd5"
        with h5py.File(path, "w") as handle:
            node = handle.create_group("filters").create_dataset("MINE", data=rows)
            node.attrs["WAVELENGTH_UNIT"] = b"um"
        with pytest.raises(TransformationError, match="does not declare a usable detector"):
            SyntheticPhotometry.from_library(["MINE"], self.GRID, library=path)
        step = SyntheticPhotometry.from_library(
            ["MINE"], self.GRID, library=path, detector="energy"
        )
        assert step.detectors == ("energy",)


@pytest.mark.parametrize("backend", ["reference", "torch", "jax"])
@pytest.mark.parametrize("override", [None, "photon", "energy"])
def test_arrays_and_the_library_give_one_pivot_and_the_same_flux(
    backend: str, override: str | None, synthetic: FilterLibrary
) -> None:
    pytest.importorskip("numpy" if backend == "reference" else backend)
    module = pytest.importorskip(f"ampere.backends.{backend}")
    if backend == "jax":
        module.configure_x64()
    names = ["APEX/LABOCA.870", "ALMA/ALMA.B6", "2MASS/2MASS.J"]
    items = synthetic.resolve(names)
    grid = np.geomspace(1.0, 1600.0, 60001)
    kinds = [override or item.detector for item in items]
    response = np.vstack([item.response(grid) for item in items])
    by_name = module.SyntheticPhotometry.from_library(
        names, grid, library=synthetic, detector=override
    )
    by_array = module.SyntheticPhotometry(names, grid, response, detector=kinds)
    assert np.array_equal(by_name.pivots(), by_array.pivots())
    expected = [
        library.pivot_wavelength(*curve) for curve in zip([grid] * 3, response, kinds, strict=True)
    ]
    assert by_name.pivots() == pytest.approx(expected, rel=1e-12)
    if override is None:  # the grid is fine enough to recover the filter's own
        assert by_name.pivots() == pytest.approx([item.pivot for item in items], rel=1e-4)
    # The flux is the detector's weighted mean of f_nu, whatever the pivots say.
    spectrum = Spectrum(grid * u.um, grid**-2.0 * u.Jy)
    labelled = module.SyntheticPhotometry(
        names, grid, response, detector=kinds, pivots=[880.0, 1300.0, 1.2]
    )
    middle = 0.5 * (grid[1:] + grid[:-1])
    width = np.zeros(grid.size)
    width[1:-1] = np.diff(middle)  # no curve reaches the grid's ends
    for row, kind, *fluxes in zip(
        response,
        kinds,
        *(step(spectrum, None).values for step in (by_name, by_array, labelled)),
        strict=True,
    ):
        weight = row * width / grid ** {"photon": 1.0, "energy": 2.0}[kind]
        assert fluxes == pytest.approx([(weight * grid**-2.0).sum() / weight.sum()] * 3, rel=1e-12)


@pytest.mark.parametrize("backend", ["torch", "jax"])
def test_every_backend_builds_the_same_step(backend: str, any_library: FilterLibrary) -> None:
    pytest.importorskip(backend)
    module = pytest.importorskip(f"ampere.backends.{backend}")
    if backend == "jax":
        module.configure_x64()
    names = ["2MASS/2MASS.J", "IRAS/IRAS.60mu", "ALMA/ALMA.B8"]
    grid = np.geomspace(0.9, 1500.0, 4000)
    native = module.SyntheticPhotometry.from_library(names, grid, library=any_library)
    reference = SyntheticPhotometry.from_library(names, grid, library=any_library)
    assert native.detectors == reference.detectors
    for buffer in ("response", "weights", "pivot"):
        np.testing.assert_allclose(
            np.asarray(native.buffers[buffer].array), reference.buffers[buffer].array, rtol=1e-12
        )
