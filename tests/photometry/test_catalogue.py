"""``read_photometry``: a user's table and VizieR's, into ``PhotometricPoints`` (W8.5)."""

from __future__ import annotations

import hashlib
import http.client
import re
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st
from astropy.table import Table

from ampere.core import (
    Dataset,
    FittingProblem,
    GaussianFamily,
    IndependentNoise,
    Instrument,
    Likelihood,
)
from ampere.photometry import (
    FilterLibrary,
    PhotometryError,
    SyntheticPhotometry,
    UnknownFilterError,
    library,
    query_vizier_sed,
    read_photometry,
)

from .conftest import DATA, VIZIER, Reply

HD105 = DATA.parents[1] / "examples" / "star_disc"


def table(**columns: object) -> Table:
    base = {
        "filter": ["2MASS/2MASS.J", "2MASS/2MASS.H"],
        "flux": [4.0, 3.0] * u.Jy,
        "uncertainty": [0.1, 0.2] * u.Jy,
    }
    return Table({**base, **columns})


class TestAUsersTable:
    def test_hd105s_votable(self) -> None:
        with pytest.warns(UserWarning, match="bundled with ampere"):
            points, censoring = read_photometry(HD105 / "HD105_SED.vot")
        assert points.n_samples == 23 and censoring is None and points.mask is None
        assert points.unit == u.Jy
        index = list(points.filters).index("2MASS_J")
        assert (points.values[index], points.uncertainty[index]) == (4.139, 0.09574)
        assert points.spectral_axis.values[index] == pytest.approx(1.239, abs=1e-3)
        assert points.filters[0] == "STROMGREN_B" and points.filters[-1] == "ATCA/ATCA.9mm"

    def test_a_csv_with_its_own_columns_names_and_limits(
        self, synthetic: FilterLibrary, tmp_path: Path
    ) -> None:
        # HD 105's CSV: units only in the column names, filters by private codes.
        rows = (HD105 / "HD105_SED.csv").read_text().splitlines()
        path = tmp_path / "sed.csv"
        path.write_text("\n".join([rows[0], *[r for r in rows if "2MASS" in r or "LBCA" in r]]))
        points, censoring = read_photometry(
            path,
            flux="flux_Jy",
            uncertainty="error_Jy",
            unit="Jy",
            names={
                "2MASS__J": "2MASS/2MASS.J",
                "2MASS__H": "2MASS/2MASS.H",
                "2MASS_Ks": "2MASS/2MASS.Ks",
                "APEX_LBCA": "APEX/LABOCA.870",
            },
            library=synthetic,
        )
        assert list(points.filters)[-1] == "APEX/LABOCA.870"
        assert points.values[-1] == 1.07e-2 and points.uncertainty[-1] == 5.9e-3
        assert censoring is not None
        assert (censoring.n_samples, censoring.n_censored) == (4, 1)
        assert points.meta["names_in_table"][0] == "2MASS__J"
        assert points.meta["n_upper_limits"] == 1

    def test_the_result_composes_and_the_limit_is_scored_as_one(
        self, synthetic: FilterLibrary
    ) -> None:
        from ampere.backends.reference import PowerLaw

        points, censoring = read_photometry(table(upper_limit=[False, True]), library=synthetic)
        grid = np.geomspace(1.0, 2.0, 500)
        step = SyntheticPhotometry.from_library(list(points.filters), grid, library=synthetic)
        model = PowerLaw(grid, norm=st.uniform(0.0, 10.0), index=0.0, reference_wavelength=1.5)
        likelihood = Likelihood(GaussianFamily(), IndependentNoise(), censoring=censoring)
        problem = FittingProblem(model, {"sed": Dataset(points, Instrument([step]), likelihood)})
        got = problem.evaluate({"model.norm": 3.9}).contributions["sed"]
        expected = st.norm.logpdf(4.0, 3.9, 0.1) + st.norm.logcdf((3.0 - 3.9) / 0.2)
        assert got == pytest.approx(expected, rel=1e-6)

    def test_fluxes_come_out_in_jansky(self, synthetic: FilterLibrary) -> None:
        mixed = table(flux=[4000.0, 3000.0] * u.mJy)
        points, _ = read_photometry(mixed, library=synthetic)
        assert points.unit == u.Jy
        assert points.values == pytest.approx([4.0, 3.0]) and points.uncertainty[0] == 0.1

    def test_a_saved_librarys_own_name_beats_vizier_s_meaning(
        self, synthetic: FilterLibrary, tmp_path: Path
    ) -> None:
        synthetic.add(synthetic["2MASS/2MASS.J"].renamed("WISE:W1"))
        path = synthetic.save(tmp_path / "filters.json")
        for held in (synthetic, path):
            points, _ = read_photometry(table(filter=["WISE:W1", "2MASS/2MASS.J"]), library=held)
            assert list(points.filters) == ["WISE:W1", "2MASS/2MASS.J"]


class TestRefusals:
    def test_an_unknown_filter_is_refused_with_its_near_matches(
        self, synthetic: FilterLibrary
    ) -> None:
        with pytest.raises(UnknownFilterError, match=r"'2mass/2mass\.j'.*'2MASS/2MASS\.J'"):
            read_photometry(table(filter=["2mass/2mass.j", "2MASS/2MASS.H"]), library=synthetic)

    @pytest.mark.parametrize(
        ("columns", "keywords", "reason"),
        [
            ({"flux": [4.0, 3.0]}, {}, "'flux' declares no unit"),
            ({"uncertainty": [0.1, 0.2]}, {}, "'uncertainty' declares no unit"),
            ({}, {"unit": "mJy"}, "is in Jy but unit='mJy'"),
            ({"flux": [4.0, 3.0] * u.mag}, {}, "not a flux density per unit frequency"),
            ({"flux": [4.0, 3.0] * u.W / u.m**2 / u.um}, {}, "not a flux density"),
            ({"sed_flux": [1.0, 1.0] * u.Jy}, {}, "several columns that could be the flux"),
            ({}, {"flux": "Flux"}, "no column 'Flux'"),
            ({"filter": ["2MASS/2MASS.J"] * 2}, {}, r"several rows.*2MASS/2MASS\.J"),
            ({"filter": ["2MASS/2MASS.J", ""]}, {}, r"no filter name in row\(s\) \[1\]"),
            ({"upper_limit": ["no", "<"]}, {}, r"flags upper limits with \['<', 'no'\]"),
            ({"flux": ["4.0", "<3.0"]}, {"unit": "Jy"}, "is in Jy but|not numbers"),
            ({}, {"catalogues": ["II/246/out"]}, "'_tabname'"),
        ],
    )
    def test_each_ambiguity_is_named(
        self,
        synthetic: FilterLibrary,
        columns: dict[str, object],
        keywords: dict[str, object],
        reason: str,
    ) -> None:
        with pytest.raises(PhotometryError, match=reason):
            read_photometry(table(**columns), library=synthetic, **keywords)  # type: ignore[arg-type]

    @pytest.mark.parametrize("name", ["mag(AB)", "mag(ST)", "mag(Jy)", "dex(Jy)", "dB(Jy)"])
    def test_a_logarithmic_unit_is_refused_by_name(
        self, synthetic: FilterLibrary, tmp_path: Path, name: str
    ) -> None:
        # astropy converts most of these to Jy, so asking it is not a refusal.
        listed = Table({key: np.asarray(column) for key, column in table().items()})
        path = tmp_path / "bare.csv"
        listed.write(path, format="ascii.csv")
        with pytest.raises(PhotometryError, match=rf"is in {re.escape(name)}, which is not a flux"):
            read_photometry(path, unit=u.Unit(name), library=synthetic)
        listed["flux"].unit = listed["uncertainty"].unit = name
        with pytest.raises(PhotometryError, match=rf"is in {re.escape(name)}, which is not a flux"):
            read_photometry(listed, library=synthetic)

    def test_astropys_abmag_and_an_unknown_unit_are_refused(
        self, synthetic: FilterLibrary, tmp_path: Path
    ) -> None:
        path = tmp_path / "bare.csv"
        path.write_text("filter,flux,uncertainty\n2MASS/2MASS.J,10.0,0.1\n")
        with pytest.raises(PhotometryError, match="not a flux density per unit frequency"):
            read_photometry(path, unit=u.ABmag, library=synthetic)
        listed = Table.read(path)
        listed["flux"].unit = u.Unit("ABmag", parse_strict="silent")
        with pytest.raises(PhotometryError, match="is in ABmag, which is not a flux"):
            read_photometry(listed, library=synthetic)

    @pytest.mark.parametrize("name", ["ulim", "Upper Limit", "is_limit"])
    def test_a_column_that_looks_like_a_limit_flag_is_warned_about(
        self, synthetic: FilterLibrary, name: str
    ) -> None:
        listed = table(**{name: [0, 1]})
        with pytest.warns(UserWarning, match=rf"\['{name}'\].*upper_limit='{name}'"):
            _, censoring = read_photometry(listed, library=synthetic)
        assert censoring is None
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            _, censoring = read_photometry(listed, upper_limit=name, library=synthetic)
        assert censoring is not None and censoring.n_censored == 1

    def test_a_missing_file(self) -> None:
        with pytest.raises(FileNotFoundError, match=r"nowhere.csv"):
            read_photometry("nowhere.csv")

    def test_a_row_without_an_uncertainty_is_masked_loudly(self, synthetic: FilterLibrary) -> None:
        with pytest.warns(UserWarning, match=r"read_photometry.*\['2MASS/2MASS\.H'\]"):
            points, _ = read_photometry(table(uncertainty=[0.1, np.nan] * u.Jy), library=synthetic)
        assert points.mask is not None and list(points.mask) == [False, True]
        assert points.meta["n_masked"] == 1


class TestVizieR:
    """A table in the service's layout, and its own reply for HD 105 where present."""

    @pytest.mark.skipif(not VIZIER.is_file(), reason=f"tests/data/{VIZIER.name} is absent")
    def test_the_fixture_is_the_one_the_readme_describes(self) -> None:
        digest = hashlib.sha256(VIZIER.read_bytes()).hexdigest()
        assert digest in (DATA / "README.md").read_text()

    def test_a_catalogue_is_read_and_its_names_translated(
        self, synthetic: FilterLibrary, vizier_reply: Reply
    ) -> None:
        points, censoring = read_photometry(
            vizier_reply.path,
            catalogues=["II/328/allwise", "II/297/irc", "II/311/wise"],
            library=synthetic,
        )
        assert censoring is None
        assert sorted(points.filters) == [
            "2MASS/2MASS.H",
            "2MASS/2MASS.J",
            "2MASS/2MASS.Ks",
            "AKARI/IRC.S9W",
            *(f"WISE/WISE.W{n}" for n in range(1, 5)),
        ]
        at = dict(zip(points.filters, points.values, strict=True))
        # W2 is in both WISE releases; the first catalogue listed wins.
        assert at["WISE/WISE.W2"] == pytest.approx(vizier_reply.w2, rel=1e-6)
        assert at["AKARI/IRC.S9W"] == pytest.approx(vizier_reply.s9w, rel=1e-6)
        assert points.meta["n_rows"] == vizier_reply.n_rows
        assert set(points.meta["catalogues"]) == {"II/328/allwise", "II/297/irc"}

    def test_the_whole_table_is_refused_with_the_way_to_choose(
        self, synthetic: FilterLibrary, vizier_reply: Reply
    ) -> None:
        with pytest.raises(PhotometryError, match=r"several rows.*catalogues="):
            read_photometry(vizier_reply.path, library=synthetic)

    def test_a_later_catalogue_stands_in_for_one_without_an_uncertainty(
        self, synthetic: FilterLibrary
    ) -> None:
        def rows(second: float) -> Table:
            return Table(
                {
                    "_tabname": ["A", "A", "B", "B", "C"],
                    "sed_filter": ["2MASS:J", "2MASS:H", "2MASS:J", "2MASS:H", "2MASS:J"],
                    "sed_flux": [4.0, 3.0, 4.1, 3.1, 4.2] * u.Jy,
                    "sed_eflux": [np.nan, 0.1, second, 0.1, 0.3] * u.Jy,
                }
            )

        with pytest.warns(UserWarning, match=r"'2MASS/2MASS\.J' from 'B' instead of 'A'") as caught:
            points, _ = read_photometry(rows(0.2), catalogues=["A", "B", "C"], library=synthetic)
        assert len(caught) == 1 and points.mask is None
        assert dict(zip(points.filters, points.values, strict=True)) == {
            "2MASS/2MASS.H": 3.0,
            "2MASS/2MASS.J": 4.1,
        }
        assert points.meta["catalogues"] == ["A", "B"]
        # None usable: the first listed that has it, masked, as before.
        with pytest.warns(UserWarning, match="masked") as caught:
            points, _ = read_photometry(rows(0.0), catalogues=["A", "B"], library=synthetic)
        assert len(caught) == 1 and points.meta["catalogues"] == ["A", "A"]
        assert points.mask is not None and list(points.mask) == [True, False]

    def test_a_repeat_inside_one_catalogue_does_not_advise_what_was_done(
        self, synthetic: FilterLibrary
    ) -> None:
        repeated = table(filter=["2MASS:J", "2MASS:J"], _tabname=["A", "A"])
        with pytest.raises(PhotometryError, match="several rows") as caught:
            read_photometry(repeated, catalogues=["A"], library=synthetic)
        assert "catalogues=" not in str(caught.value)

    def test_a_catalogue_that_is_not_there(
        self, synthetic: FilterLibrary, vizier_reply: Reply
    ) -> None:
        with pytest.raises(PhotometryError, match=r"no rows from.*II/999/x.*II/328/allwise"):
            read_photometry(vizier_reply.path, catalogues=["II/999/x"], library=synthetic)

    def test_an_ambiguous_vizier_name_is_refused_until_said(
        self, synthetic: FilterLibrary, vizier_reply: Reply
    ) -> None:
        # The 2MASS catalogue's own rows are labelled Johnson:J, H and K.
        with pytest.raises(UnknownFilterError, match="Johnson:J"):
            read_photometry(vizier_reply.path, catalogues=["II/246/out"], library=synthetic)
        said = {
            f"Johnson:{a}": f"2MASS/2MASS.{b}" for a, b in (("J", "J"), ("H", "H"), ("K", "Ks"))
        }
        points, _ = read_photometry(
            vizier_reply.path, catalogues=["II/246/out"], names=said, library=synthetic
        )
        assert points.n_samples == 3

    def test_the_query_is_the_services_and_its_reply_reads(
        self, monkeypatch: pytest.MonkeyPatch, vizier_reply: Reply
    ) -> None:
        asked: list[str] = []

        def serve(url: str, **kwargs: object) -> bytes:
            asked.append(url)
            return vizier_reply.path.read_bytes()

        monkeypatch.setattr(library, "_download", serve)
        got = query_vizier_sed("HD 105", radius=3 * u.arcsec, server="vizier.example")
        assert asked == ["https://vizier.example/viz-bin/sed?-c=HD+105&-c.rs=3"]
        assert len(got) == vizier_reply.n_rows

    def test_a_reply_that_is_not_a_table_and_a_dead_server_are_named(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(library, "_download", lambda url, **kw: b"<html>gone</html>")
        with pytest.raises(PhotometryError, match="no photometry table for 'X'"):
            query_vizier_sed("X")

        def down(url: str, **kwargs: object) -> bytes:
            raise OSError("404")

        monkeypatch.setattr(library, "_download", down)
        with pytest.raises(PhotometryError, match=r"did not answer.*mirror"):
            query_vizier_sed("X")

    def test_a_reply_cut_short_is_a_server_that_did_not_answer(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def cut(*args: object, **kwargs: object) -> None:
            raise http.client.IncompleteRead(b"<VOT", 100)

        monkeypatch.setattr(library.urllib.request, "urlopen", cut)
        with pytest.raises(PhotometryError, match=r"did not answer \(IncompleteRead.*mirror"):
            query_vizier_sed("X")
