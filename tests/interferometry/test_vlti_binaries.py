"""Fits to real VLTI files, against the published answer (W8.36).

Four PIONIER products of the ESO archive (``tests/data/README.md`` has their
provenance), two for KW Hya and two for NN Del, read by ``read_oifits`` and fitted
with the shipped ``Binary``. The reference is Gallenne et al. (2019,
arXiv:1910.03393), Table 1, whose offsets another group's software found. The
example is ``examples/vlti_binary``; its ``data`` module states the paper's
conventions.

**What a mirrored answer would mean.** Moving the companion to the opposite side
and inverting the flux ratio (naming the other star the primary) are the same
change to every observable here, so these files alone cannot say which happened.
:class:`TestTheMirror` therefore also scores the 2008 contest's file, whose truth
is simulated and stated from the bright component to the faint one. If the KW Hya
row fails on the mirrored side and the contest row fails too, the **sign** is wrong
(the reader's, or the Fourier step's); if the contest row still passes, the sign is
right and the **components** have been swapped.
"""

from __future__ import annotations

import hashlib
from typing import Any, ClassVar

import astropy.units as u
import numpy as np
import pytest

from ampere.core import realise
from ampere.interferometry import (
    BinaryVisibilities,
    ClosurePhase,
    UniformDiscVisibilities,
    read_oifits,
)
from examples.vlti_binary import study
from examples.vlti_binary.data import DATA, STARS, TOLERANCE, read

#: The committed copies' checksums. ESO writes the time of the download into a header
#: comment, so a fresh download of the same product has a different one.
SHA256 = {
    "pionier_kw_hya_1.fits": "92c64e015ec5f441ddc3683656c78d2e2e0c7cb7bf2a49a4258f68fe673e69a7",
    "pionier_kw_hya_2.fits": "459f16d4091b5bf4cd9aa1f492b82f1805e837559346240536db5e4ac4594bbe",
    "pionier_nn_del_1.fits": "7b25ff6401377a6e437b5f2c3c4da4822442d264f57880a077e1dc2320311704",
    "pionier_nn_del_2.fits": "7622c8ab2661c9a7bd0cdd5ae7e66fad0da08b72608a95121ed81a76933f5cd5",
}
#: ``EFF_WAVE`` of each star's six channels, micron, and the mid-exposure MJD of its files.
WAVELENGTHS = {
    "KW Hya": (1.5161, 1.5623, 1.6136, 1.6667, 1.7182, 1.7606),
    "NN Del": (1.5235, 1.5735, 1.6231, 1.6769, 1.7280, 1.7681),
}
MJD = {"KW Hya": (57482.0661, 57482.0845), "NN Del": (58016.1067, 58016.1241)}
#: Shortest and longest projected baseline over a star's two files, metres.
BASELINES = {"KW Hya": (58.137, 132.396), "NN Del": (58.042, 131.935)}

each_star = pytest.mark.parametrize("star", STARS.values(), ids=lambda star: star.name)


@pytest.mark.parametrize("name", SHA256)
def test_the_committed_file_is_the_one_the_readme_describes(name: str) -> None:
    digest = hashlib.sha256((DATA / name).read_bytes()).hexdigest()
    assert digest == SHA256[name]
    assert digest in (DATA / "README.md").read_text(encoding="utf-8")


@each_star
class TestWhatTheReaderReturns:
    def test_the_selection(self, star: Any) -> None:
        for name in star.files:
            contents = read_oifits(DATA / name)
            assert contents.target == star.name.replace(" ", "_")
            assert contents.array == "VLTI"
            assert contents.instrument.startswith("PIONIER")
            assert contents.visibilities is None

    def test_counts_and_mask(self, star: Any) -> None:
        """Six baselines and four triangles in six channels, twice, nothing flagged."""
        observed = read(star)
        assert {label: data.n_samples for label, data in observed.items()} == {
            "vis2_1": 36,
            "t3_1": 24,
            "vis2_2": 36,
            "t3_2": 24,
        }
        for data in observed.values():
            assert data.mask is None or not np.any(data.mask)

    def test_units_wavelengths_and_dates(self, star: Any) -> None:
        for label, data in read(star).items():
            kind, number = label.split("_")
            waves = np.unique(data.spectral_axis.values)
            assert data.spectral_axis.unit == u.um
            np.testing.assert_allclose(waves, WAVELENGTHS[star.name], atol=6e-5)
            assert data.unit == (None if kind == "vis2" else u.rad)
            np.testing.assert_allclose(
                np.unique(data.extra_coords["mjd"]), MJD[star.name][int(number) - 1], atol=1e-4
            )

    def test_the_baselines(self, star: Any) -> None:
        """``(u, v)`` times the wavelength is the projected baseline the array has."""
        lengths = np.concatenate(
            [
                np.hypot(data.u.values, data.v.values) * data.spectral_axis.values * 1e-6
                for label, data in read(star).items()
                if label.startswith("vis2")
            ]
        )
        np.testing.assert_allclose((lengths.min(), lengths.max()), BASELINES[star.name], atol=1e-2)


class TestThePublishedParameters:
    """No fit: the paper's numbers, through ampere's model and steps, on ampere's containers."""

    #: Chi-square per sample. The first pair of numbers uses the paper's two diameters and
    #: is what an independent script finds from the raw tables with two uniform discs
    #: (0.607 and 1.664 for KW Hya); the second is ``Binary`` as it ships, with one width.
    EXPECTED: ClassVar[dict[tuple[str, bool], tuple[float, float]]] = {
        ("KW Hya", True): (0.607, 1.664),
        ("NN Del", True): (0.708, 1.060),
        ("KW Hya", False): (0.644, 1.614),
        ("NN Del", False): (0.706, 1.051),
    }

    @pytest.mark.parametrize("unequal", [True, False], ids=["two widths", "one width"])
    @each_star
    def test_the_chi_squares(self, star: Any, unequal: bool) -> None:
        score = study.chi_square(star, star.east, star.north, star.flux_ratio, unequal=unequal)
        assert (score["vis2"], score["t3"]) == pytest.approx(
            self.EXPECTED[star.name, unequal], abs=1.5e-3
        )

    @each_star
    def test_a_scale_or_axis_error_would_show(self, star: Any) -> None:
        """Exchanged axes, a flipped axis, or a 2 per cent wavelength error, each score worse."""
        right = study.chi_square(star, star.east, star.north, star.flux_ratio)
        for east, north in (
            (star.north, star.east),
            (-star.east, star.north),
            (star.east, -star.north),
            (1.02 * star.east, 1.02 * star.north),
        ):
            wrong = study.chi_square(star, east, north, star.flux_ratio)
            assert sum(wrong.values()) > 2.0 * sum(right.values())


class TestTheMirror:
    @each_star
    def test_a_mirrored_companion_is_rejected_by_the_closure_phases_alone(self, star: Any) -> None:
        right = study.chi_square(star, star.east, star.north, star.flux_ratio)
        mirrored = study.chi_square(star, -star.east, -star.north, star.flux_ratio)
        assert mirrored["t3"] > 900.0
        # A squared visibility has no phase: it cannot tell the two apart.
        assert mirrored["vis2"] == pytest.approx(right["vis2"], rel=1e-6)

    @each_star
    def test_an_inverted_flux_ratio_is_the_same_failure(self, star: Any) -> None:
        mirrored = study.chi_square(star, -star.east, -star.north, star.flux_ratio)
        inverted = study.chi_square(star, star.east, star.north, 1.0 / star.flux_ratio)
        assert inverted["t3"] == pytest.approx(mirrored["t3"], rel=1e-3)

    def test_the_contest_file_says_the_sign_is_right(self) -> None:
        """The arbiter between the two: a truth stated from bright to faint (module docstring).

        Two uniform discs, 1.2 and 0.75 mas, 5 mas apart at 30 degrees east of north, 8.9
        to 1. The companion's phase comes out of ampere's own binary, whose sign is at issue.
        """
        observed = read_oifits(DATA / "contest-2008-binary.oifits").closure_phases
        faint = 1.0 / 8.9

        def values(model: Any, **kwargs: Any) -> Any:
            return model.from_observed(observed, **kwargs).evaluate()["vis"]

        discs = [
            values(UniformDiscVisibilities, diameter=diameter).values for diameter in (1.2, 0.75)
        ]
        residual = {}
        for side, turn in (("stated", 0.0), ("mirrored", np.pi)):
            points = values(
                BinaryVisibilities,
                separation=5.0,
                position_angle=np.deg2rad(30.0) + turn,
                flux_ratio=faint,
                component_fwhm=1e-3,
            )
            shift = ((1.0 + faint) * points.values - 1.0) / faint
            source = points.with_values(discs[0] + faint * discs[1] * shift)
            predicted = ClosurePhase().apply(source, {}).values
            wrapped = np.angle(np.exp(1j * (observed.values - predicted)))
            residual[side] = float(np.median(np.abs(wrapped / observed.uncertainty)))
        assert residual["stated"] < 1.5
        assert residual["mirrored"] > 20.0


class TestTheFit:
    """KW Hya by emcee at a short budget; NN Del's larger image is the heavy row below."""

    @staticmethod
    def check(name: str, backend: str, budget: study.Budget, ess: float = 100.0) -> None:
        result = study.run_arm(name, backend, "independent", budget)
        assert result.distance <= TOLERANCE, result
        assert result.right_side == 1.0
        assert abs(result.flux_sigma) < 3.0
        assert result.ess > ess
        assert result.rhat < 1.1

    def test_kw_hya(self) -> None:
        self.check("KW Hya", "reference", study.CI_BUDGET)

    @pytest.mark.heavy
    def test_nn_del(self) -> None:
        self.check("NN Del", "reference", study.CI_BUDGET)

    @pytest.mark.heavy
    @pytest.mark.parametrize("backend", ["torch", "jax"])
    def test_kw_hya_under_nuts(self, backend: str) -> None:
        pytest.importorskip(backend)
        budget = study.Budget("nuts", chains=2, draws=300, warmup=200)
        self.check("KW Hya", backend, budget, ess=50.0)


class TestTheTwoFiles:
    def test_kw_hyas_files_disagree(self) -> None:
        """File 1 alone misses the tolerance; the pass rests on the two together.

        Least squares, so there are no draws to pin. The offsets are 0.025, 0.008 and
        0.009 mas from the paper's and the files 0.032 mas apart, northward.
        """
        star = STARS["KW Hya"]
        parts = study.split(star)
        distance = {
            files: float(np.hypot(*(parts[files, "both"][0][:2] - (star.east, star.north))))
            for files in ("1", "2", "1 and 2")
        }
        assert distance["1"] > TOLERANCE
        assert max(distance["2"], distance["1 and 2"]) < 0.75 * TOLERANCE
        north = parts["1", "both"][0][1] - parts["2", "both"][0][1]
        assert north == pytest.approx(0.032, abs=0.005)


class TestWhatTheSharedWidthCosts:
    def test_far_less_than_the_tolerance(self) -> None:
        found = study.width_cost(STARS["KW Hya"])
        one, two = found["one width"], found["two widths"]
        assert np.hypot(*(one - two)[:2]) < 0.1 * TOLERANCE
        assert abs(one[2] - two[2]) < 0.005


class TestTheComposition:
    @pytest.mark.parametrize("arm", study.ARMS)
    def test_every_arm_shares_one_binary(self, arm: str) -> None:
        problem = study.build_problem(STARS["KW Hya"], "reference", arm)
        assert set(problem.datasets) == {"vis2_1", "t3_1", "vis2_2", "t3_2"}
        names = [name for name in problem.parameters.free_names if name.startswith("model.")]
        assert names == ["model.separation", "model.position_angle", "model.flux_ratio"]

    @pytest.mark.parametrize("arm", ["independent", "flexible"])
    @pytest.mark.parametrize("backend", ["torch", "jax"])
    @each_star
    def test_the_backends_score_the_same_posterior(self, star: Any, backend: str, arm: str) -> None:
        """Each native density at the published point, against the reference backend's."""
        pytest.importorskip(backend)
        scores = []
        for name in ("reference", backend):
            problem = study.build_problem(star, name, arm)
            point = problem.prior_transform(np.full(problem.free_size, 0.5))
            published = (star.separation, star.position_angle, star.flux_ratio)
            for column, parameter in enumerate(problem.parameters.free_names):
                if parameter.startswith("model."):
                    point[column] = published[column]
            if name == "reference":
                scores.append(problem.log_prob(point))
            else:
                assert problem.backend == backend
                scores.append(float(realise(problem).log_prob(point)))
        assert scores[1] == pytest.approx(scores[0], rel=1e-9)

    def test_an_unknown_arm_or_backend_is_refused(self) -> None:
        with pytest.raises(ValueError, match="unknown arm"):
            study.build_problem(STARS["KW Hya"], "reference", "rigid")
        with pytest.raises(ValueError, match="unknown backend"):
            study.build_problem(STARS["KW Hya"], "numpy")
