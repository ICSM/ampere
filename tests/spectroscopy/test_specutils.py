"""``from_specutils`` against a real SDSS spectrum and spectra built with specutils (W8.11).

The file is SDSS DR17's spectrum of plate 266, MJD 51602, fibre 1, with its
provenance and checksum in ``tests/data/README.md``. Every row here needs
specutils and skips by name without it; what happens without it is tested in
``test_front_door.py``.
"""

from __future__ import annotations

import hashlib
import warnings
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st
from astropy.io import fits
from astropy.nddata import (
    InverseVariance,
    StdDevUncertainty,
    UnknownUncertainty,
    VarianceUncertainty,
)

from ampere.spectroscopy import SpecutilsError, from_specutils

specutils = pytest.importorskip("specutils", reason="the specutils extra is not installed")

#: ``Spectrum1D`` before specutils 2.
SpecutilsSpectrum = getattr(specutils, "Spectrum", None) or specutils.Spectrum1D

SDSS = Path(__file__).resolve().parents[1] / "data" / "spec-0266-51602-0001.fits"
SHA256 = "2cc165705a3eddbd68bc3daca83fdea2fbec0aab3708fea26284c137230fbf42"
SDSS_UNIT = u.Unit("1e-17 erg / (Angstrom cm2 s)")
N_ROWS = 3835

#: The wavelengths the synthetic spectra are built at, micron, increasing.
WAVELENGTH = np.array([0.4, 0.5, 0.65, 0.9, 1.6])


def make(axis: Any = None, flux: Any = None, **kwargs: Any) -> Any:
    axis = WAVELENGTH * u.um if axis is None else axis
    flux = np.arange(1.0, len(axis) + 1.0) * u.Jy if flux is None else flux
    return SpecutilsSpectrum(spectral_axis=axis, flux=flux, **kwargs)


def read(path: Path) -> Any:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", u.UnitsWarning)  # the file's "Ang" spelling
        return SpecutilsSpectrum.read(path)


@pytest.fixture(scope="module")
def table() -> np.ndarray:
    assert hashlib.sha256(SDSS.read_bytes()).hexdigest() == SHA256
    return np.asarray(fits.getdata(SDSS, 1))


class TestTheSDSSFile:
    def test_it_agrees_with_an_independent_read_of_the_table(self, table: np.ndarray) -> None:
        spectrum = from_specutils(read(SDSS), require_uncertainty=True)
        wavelength = 10.0 ** np.asarray(table["loglam"], dtype=np.float64) / 1e4
        ivar = np.asarray(table["ivar"], dtype=np.float64)
        bad = (table["and_mask"] != 0) | (ivar <= 0.0)
        assert spectrum.n_samples == table.size == N_ROWS
        assert spectrum.spectral_axis.unit == u.um
        axis = spectrum.spectral_axis.values
        assert np.all(np.diff(axis) > 0.0)
        np.testing.assert_allclose(axis, wavelength, rtol=1e-6)
        assert spectrum.unit == SDSS_UNIT
        np.testing.assert_array_equal(spectrum.mask, bad)
        assert bad.sum() == spectrum.meta["n_flagged"] == spectrum.meta["n_masked"] == 14
        flux = np.asarray(table["flux"], dtype=np.float64)
        np.testing.assert_allclose(spectrum.values[~bad], flux[~bad], rtol=1e-7)
        np.testing.assert_allclose(spectrum.uncertainty[~bad], ivar[~bad] ** -0.5, rtol=1e-6)
        assert spectrum.meta["uncertainty_type"] == "InverseVariance"
        assert spectrum.meta["spectral_axis_unit"] == "Angstrom"
        assert spectrum.meta["reordered"] is None and "sort_order" not in spectrum.meta

    def test_zero_inverse_variance_is_masked_not_infinite(self, tmp_path: Path) -> None:
        with fits.open(SDSS, memmap=False) as hdus:
            hdus[1].data["ivar"][[10, 2000]] = 0.0
            hdus[1].data["and_mask"][[10, 2000]] = 0
            hdus.writeto(tmp_path / "spec.fits")
        spectrum = from_specutils(read(tmp_path / "spec.fits"))
        assert spectrum.mask is not None and spectrum.uncertainty is not None
        assert spectrum.mask[[10, 2000]].all()
        assert spectrum.meta["n_nonpositive_error"] == 2
        assert np.isfinite(spectrum.uncertainty).all()
        assert np.all(spectrum.uncertainty[[10, 2000]] == 1.0)


class TestTheSpectralAxis:
    @pytest.mark.parametrize("unit", ["Angstrom", "nm", "um", "Hz", "GHz", "1/cm", "eV"])
    def test_every_kind_round_trips_to_the_same_micron(self, unit: str) -> None:
        axis = (WAVELENGTH * u.um).to(unit, equivalencies=u.spectral())
        spectrum = from_specutils(make(axis))
        np.testing.assert_allclose(spectrum.spectral_axis.values, WAVELENGTH, rtol=1e-12)
        assert spectrum.spectral_axis.unit == u.um
        # The samples are given in order of wavelength, so none moves, even
        # where the axis as given (a frequency, say) descends.
        assert spectrum.meta["reordered"] is None
        np.testing.assert_array_equal(spectrum.values, np.arange(1.0, 6.0))
        assert spectrum.meta["spectral_axis_unit"] == str(u.Unit(unit))

    def test_an_ascending_frequency_axis_is_reversed_with_the_flux(self) -> None:
        axis = (WAVELENGTH[::-1] * u.um).to(u.THz, equivalencies=u.spectral())
        spectrum = from_specutils(make(axis))
        np.testing.assert_allclose(spectrum.spectral_axis.values, WAVELENGTH, rtol=1e-12)
        np.testing.assert_array_equal(spectrum.values, [5.0, 4.0, 3.0, 2.0, 1.0])
        assert spectrum.meta["reordered"] == "reversed"

    def test_a_descending_wavelength_axis_is_reversed_with_everything(self) -> None:
        spectrum = from_specutils(
            make(
                WAVELENGTH[::-1] * u.um,
                uncertainty=StdDevUncertainty([0.1, 0.2, 0.3, 0.4, 0.5]),
                mask=np.array([True, False, False, False, False]),
            )
        )
        np.testing.assert_array_equal(spectrum.values, [5.0, 4.0, 3.0, 2.0, 0.0])
        np.testing.assert_array_equal(spectrum.uncertainty, [0.5, 0.4, 0.3, 0.2, 1.0])
        np.testing.assert_array_equal(spectrum.mask, [False] * 4 + [True])
        assert spectrum.meta["reordered"] == "reversed"
        assert spectrum.meta["sort_order"] == [4, 3, 2, 1, 0]

    @pytest.mark.parametrize("convention", ["optical", "radio", "relativistic"])
    def test_a_velocity_axis_with_its_rest_value(self, convention: str) -> None:
        velocity = np.array([-200.0, 0.0, 300.0]) * u.km / u.s
        rest = 0.6563 * u.um
        spectrum = from_specutils(make(velocity, rest_value=rest, velocity_convention=convention))
        equivalency = {
            "optical": u.doppler_optical,
            "radio": u.doppler_radio,
            "relativistic": u.doppler_relativistic,
        }[convention]
        expected = velocity.to_value(u.um, equivalencies=equivalency(rest))
        np.testing.assert_allclose(spectrum.spectral_axis.values, np.sort(expected), rtol=1e-12)
        assert spectrum.meta["velocity_convention"] == convention

    @pytest.mark.parametrize(
        "kwargs, message",
        [
            ({"velocity_convention": "optical"}, "no rest value"),
            ({"rest_value": 6563.0 * u.AA}, "no velocity convention"),
            (
                {"rest_value": 0.0 * u.AA, "velocity_convention": "optical"},
                "must be positive and finite",
            ),
        ],
    )
    def test_a_velocity_axis_without_them_is_refused(
        self, kwargs: dict[str, Any], message: str
    ) -> None:
        with pytest.raises(SpecutilsError, match=message):
            from_specutils(make(np.arange(3.0) * u.km / u.s, **kwargs))

    def test_a_pixel_axis_is_refused(self) -> None:
        with pytest.raises(SpecutilsError, match="cannot be converted to micron"):
            from_specutils(make(np.arange(1.0, 4.0) * u.pix))

    def test_a_non_positive_coordinate_is_refused(self) -> None:
        with pytest.raises(SpecutilsError, match="zero or negative"):
            from_specutils(make(np.array([-1.0, 1.0, 2.0]) * u.um))

    def test_an_infinite_wavelength_is_dropped(self) -> None:
        spectrum = from_specutils(make(np.array([0.0, 1.0e14, 2.0e14]) * u.Hz))
        assert spectrum.n_samples == 2 and spectrum.meta["n_nonfinite_wavelength"] == 1

    def test_a_repeated_wavelength_keeps_one_sample_and_warns(self) -> None:
        axis = np.array([1.0, 2.0, 2.0, 3.0]) * u.um
        with pytest.warns(UserWarning, match="share a wavelength"):
            spectrum = from_specutils(make(axis))
        np.testing.assert_array_equal(spectrum.values, [1.0, 2.0, 4.0])
        assert spectrum.meta["n_duplicate"] == 1
        # The unmasked one of the two is kept, and nothing unmasked is lost.
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            masked = from_specutils(make(axis, mask=np.array([False, True, False, False])))
        np.testing.assert_array_equal(masked.values, [1.0, 3.0, 4.0])


class TestTheUncertaintyAndMask:
    @pytest.mark.parametrize(
        "uncertainty",
        [
            StdDevUncertainty([0.5, 0.25, 2.0, 1.0, 4.0]),
            StdDevUncertainty([500.0, 250.0, 2000.0, 1000.0, 4000.0], unit=u.mJy),
            VarianceUncertainty([0.25, 0.0625, 4.0, 1.0, 16.0]),
            VarianceUncertainty([0.25e6, 0.0625e6, 4e6, 1e6, 16e6], unit=u.mJy**2),
            InverseVariance([4.0, 16.0, 0.25, 1.0, 0.0625]),
            InverseVariance([4e-6, 16e-6, 0.25e-6, 1e-6, 0.0625e-6], unit=u.mJy**-2),
        ],
        ids=["std", "std-mJy", "var", "var-mJy2", "ivar", "ivar-mJy-2"],
    )
    def test_each_type_becomes_a_standard_deviation_in_the_flux_unit(
        self, uncertainty: Any
    ) -> None:
        spectrum = from_specutils(make(uncertainty=uncertainty))
        np.testing.assert_allclose(spectrum.uncertainty, [0.5, 0.25, 2.0, 1.0, 4.0])
        assert spectrum.unit == u.Jy
        assert spectrum.meta["uncertainty_type"] == type(uncertainty).__name__

    @pytest.mark.parametrize("cls", [StdDevUncertainty, VarianceUncertainty, InverseVariance])
    def test_not_positive_and_not_finite_are_masked(self, cls: type) -> None:
        flux = np.array([1.0, np.nan, 3.0, 4.0, 5.0]) * u.Jy
        spectrum = from_specutils(make(flux=flux, uncertainty=cls([1.0, 1.0, 0.0, -1.0, np.nan])))
        np.testing.assert_array_equal(spectrum.mask, [False, True, True, True, True])
        np.testing.assert_array_equal(spectrum.values, [1.0, 0.0, 0.0, 0.0, 0.0])
        assert np.isfinite(spectrum.uncertainty).all()
        assert spectrum.meta["n_nonpositive_error"] == 2
        assert spectrum.meta["n_nonfinite"] == 2

    def test_an_infinite_inverse_variance_is_masked_not_a_zero_error(self) -> None:
        spectrum = from_specutils(make(uncertainty=InverseVariance([1.0, 1.0, 1.0, 1.0, np.inf])))
        np.testing.assert_array_equal(spectrum.mask, [False] * 4 + [True])
        np.testing.assert_array_equal(spectrum.uncertainty, np.ones(5))
        assert spectrum.meta["n_nonpositive_error"] == spectrum.meta["n_masked"] == 1

    def test_an_inverse_variance_that_overflows_float32_is_masked(self) -> None:
        sigma = np.array([1e-21, 1e-19, 1e-19, 1e-19, 1e-19], dtype=np.float32)
        with np.errstate(over="ignore"):
            ivar = sigma**-2
        assert np.isinf(ivar[0]) and np.isfinite(ivar[1:]).all()
        spectrum = from_specutils(make(uncertainty=InverseVariance(ivar)))
        np.testing.assert_array_equal(spectrum.mask, [True] + [False] * 4)
        assert np.all(spectrum.uncertainty > 0.0)

    @pytest.mark.parametrize(
        "kwargs, expected",
        [
            ({}, {}),
            ({"redshift": 0.5}, {"redshift": 0.5}),
            ({"radial_velocity": 30.0 * u.km / u.s}, {"radial_velocity": "30.0 km / s"}),
        ],
        ids=["none", "redshift", "radial_velocity"],
    )
    def test_a_redshift_is_recorded_and_the_axis_not_shifted(
        self, kwargs: dict[str, Any], expected: dict[str, Any]
    ) -> None:
        spectrum = from_specutils(make(**kwargs))
        np.testing.assert_allclose(spectrum.spectral_axis.values, WAVELENGTH, rtol=1e-12)
        if not expected:
            assert "redshift" not in spectrum.meta and "radial_velocity" not in spectrum.meta
        for key, value in expected.items():
            if key == "redshift":
                assert spectrum.meta[key] == pytest.approx(value)
            else:
                assert u.Quantity(spectrum.meta[key]).to_value(u.km / u.s) == pytest.approx(30.0)

    def test_an_integer_mask_and_no_uncertainty(self) -> None:
        flux = np.array([1.0, 2.0, np.inf, 4.0, 5.0]) * u.Jy
        spectrum = from_specutils(make(flux=flux, mask=np.array([0, 4, 0, 0, 0])))
        assert spectrum.uncertainty is None and spectrum.meta["uncertainty_type"] is None
        np.testing.assert_array_equal(spectrum.mask, [False, True, True, False, False])

    def test_a_dimensionless_flux_is_kept(self) -> None:
        spectrum = from_specutils(make(flux=np.ones(5) * u.dimensionless_unscaled))
        assert spectrum.unit is None or spectrum.unit == u.dimensionless_unscaled


class TestTheRefusals:
    def test_no_uncertainty_when_required(self) -> None:
        with pytest.raises(SpecutilsError, match="require_uncertainty=True"):
            from_specutils(make(), require_uncertainty=True)

    def test_an_unknown_uncertainty_type(self) -> None:
        with pytest.raises(SpecutilsError, match="UnknownUncertainty"):
            from_specutils(make(uncertainty=UnknownUncertainty(np.ones(5))))

    @pytest.mark.parametrize("unit", [u.ABmag, u.STmag, u.mag, u.dex(u.Jy), u.dB(u.Jy)], ids=str)
    def test_a_logarithmic_flux(self, unit: Any) -> None:
        with pytest.raises(SpecutilsError, match="logarithmic"):
            from_specutils(make(flux=u.Quantity(np.ones(5), unit, subok=True)))

    def test_a_complex_flux(self) -> None:
        with pytest.raises(SpecutilsError, match="complex"):
            from_specutils(make(flux=np.ones(5) * (1 + 1j) * u.Jy))

    def test_an_uncertainty_unit_that_cannot_convert(self) -> None:
        # astropy refuses one at attachment, so it has to be changed afterwards.
        spectrum = make(uncertainty=StdDevUncertainty(np.ones(5)))
        spectrum.uncertainty._unit = u.K
        with pytest.raises(SpecutilsError, match="does not match a flux"):
            from_specutils(spectrum)

    @pytest.mark.parametrize(
        "kwargs",
        [
            {"mask": np.ones(5, dtype=bool)},
            {"uncertainty": InverseVariance(np.zeros(5))},
        ],
        ids=["mask", "ivar-0"],
    )
    def test_no_usable_sample(self, kwargs: dict[str, Any]) -> None:
        with pytest.raises(SpecutilsError, match="every sample is masked"):
            from_specutils(make(**kwargs))

    def test_two_spectra_in_one_object(self) -> None:
        # From specutils 2 the spectral axis of a 2-D flux has to be named.
        named = {"spectral_axis_index": 1} if hasattr(specutils, "Spectrum") else {}
        spectrum = make(flux=np.ones((2, 5)) * u.Jy, **named)
        with pytest.raises(SpecutilsError, match="more than one spectrum"):
            from_specutils(spectrum)

    @pytest.mark.parametrize("given", [[1.0, 2.0], None])
    def test_something_that_is_not_a_spectrum(self, given: Any) -> None:
        with pytest.raises(SpecutilsError, match=type(given).__name__):
            from_specutils(given)

    def test_a_spectrum_list(self) -> None:
        with pytest.raises(SpecutilsError, match="one of its spectra"):
            from_specutils(specutils.SpectrumList([make()]))


class TestTheFit:
    def test_the_sdss_spectrum_evaluates_in_a_problem(self) -> None:
        # The block docs/source/photometry_spectra.rst shows.
        from ampere.backends.reference import PowerLaw
        from ampere.core import Dataset, FittingProblem, IndependentNoise, Instrument, Likelihood
        from ampere.spectroscopy import GaussianFamily, Resample

        spectrum = from_specutils(read(SDSS).with_flux_unit(u.Jy))
        assert spectrum.unit == u.Jy
        model = PowerLaw(
            np.geomspace(0.35, 1.0, 2000),
            norm=st.loguniform(1e-6, 1e-2),
            index=st.uniform(-4.0, 8.0),
            reference_wavelength=0.6,
        )
        instrument = Instrument([Resample(spectrum.spectral_axis.values)])
        likelihood = Likelihood(GaussianFamily(), IndependentNoise())
        problem = FittingProblem(model, {"sdss": Dataset(spectrum, instrument, likelihood)})
        theta = problem.prior_transform(np.full(len(problem.parameters.free_names), 0.5))
        assert np.isfinite(problem.log_prob(theta))

    def test_an_unconverted_flux_per_wavelength_is_refused_at_composition(self) -> None:
        from ampere.backends.reference import PowerLaw
        from ampere.core import Dataset, FittingProblem, IndependentNoise, Instrument, Likelihood
        from ampere.spectroscopy import GaussianFamily, Resample

        spectrum = from_specutils(read(SDSS))
        model = PowerLaw(np.geomspace(0.35, 1.0, 2000), norm=st.loguniform(1e-6, 1e-2))
        instrument = Instrument([Resample(spectrum.spectral_axis.values)])
        likelihood = Likelihood(GaussianFamily(), IndependentNoise())
        with pytest.raises(Exception, match="unit"):
            FittingProblem(model, {"sdss": Dataset(spectrum, instrument, likelihood)})
