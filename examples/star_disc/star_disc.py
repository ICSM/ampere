"""The v2 twin of ``examples/star_disc.py`` -- W6.13 (6).

The legacy script (unchanged) fits HD 105, a Sun-like star with a cold debris
belt, using ``QuickSEDModel`` (``ampere/legacy/models/QuickSED.py``): a
Starfish-emulated PHOENIX photosphere plus a modified blackbody. The data are
the tracked ``HD105_SED.vot`` photometry, a Spitzer IRS spectrum and a
synthetic Gaia-RVS spectrum, fitted with emcee. ``QuickSED`` is the one legacy
model class with no v2 counterpart yet; :class:`StarDisc` is that
counterpart. The star comes from ampere's own PHOENIX emulator
(:mod:`examples.phoenix_star.emulator`), not Starfish.

The model
---------
Parameters, with the legacy labels and ``lims`` as flat priors:

==================  ============  =====================================
twin                legacy        prior
==================  ============  =====================================
``luminosity``      ``lstar``     U(0.7, 1.3) L_sun, **linear** (legacy)
``teff``            ``tstar``     U(5500, 6500) K
``logg``            ``log_g``     U(4.1, 4.9)
``feh``             ``[fe/h]``    U(0.01, 0.1)
``log_area``        ``Adust``     U(-3, 3), log10 au
``t_dust``          ``tdust``     U(30, 100) K
``lambda_0``        ``lam0``      U(50, 500) micron
``beta``            ``beta``      U(0, 4)
==================  ============  =====================================

``distance`` is a buffer at ``1000 / 25.7534`` pc (the Gaia parallax the
legacy fixes). The emulator's [Fe/H] axis has only two nodes, 0.0 and +0.5,
so ``feh`` in 0.01-0.1 is GP interpolation between two planes. That is an
honest limit, and the legacy shared it through Starfish.

The star is :mod:`examples.phoenix_star`'s arithmetic: the emulator's
unit-bolometric shape scaled to ``F_nu`` in Jy for ``luminosity`` at
``distance``, with the correct inverse-square law (see "what changed"). It is
placed on the grid by log-log interpolation and extrapolated beyond 5.5
micron as ``F_nu ~ lambda**-2``, which is the legacy's ``F_lambda ~
lambda**-4``. There is no extinction, because ``QuickSED`` has none. The dust
is transcribed exactly from ``QuickSED.__call__`` (lines 158-164):
``B_nu(T_dust)`` in Jy sr^-1 (astropy's ``BlackBody().evaluate`` with bare
numbers returns cgs, and the legacy's ``1e23`` turns it into Jy), times
``(lambda_0 / lambda)**beta`` for ``lambda >= lambda_0``, times ``pi
((10**log_area au) / (d pc))**2``. The model's ``"sed"`` channel is the
legacy grid ``np.logspace(log10(0.31), 4, 1000)`` micron. A second channel,
``"rvs"``, carries the same star plus dust on the RVS window at R = 11 000,
read from the emulator's own R = 11 000 segment.

The data
--------
* ``"photometry"``: the votable's twenty-three points as one
  :class:`~ampere.core.PhotometricPoints`. They are read with
  :func:`~ampere.photometry.read_photometry`, and every filter resolves in one
  :class:`~ampere.photometry.FilterLibrary` (:func:`.generators.filter_library`)
  through ``SyntheticPhotometry.from_library``. Twenty-one filters are measured
  curves imported from ampere's bundled library (the four
  Strömgren ``uvby`` points added by PR #83 on 2026-10-16 under the library's
  upper-case names ``STROMGREN_U`` ... ``STROMGREN_Y``; the legacy reader
  silently drops a name the library does not hold, so the case matters). The other two,
  ``ALMA/ALMA.B6`` and ``ATCA/ATCA.9mm``, have no measured curve and are the
  filter library's built-in top-hats (``detector="energy"``): ALMA band 6 as
  211-275 GHz (1.090-1.421 mm), ATCA 9 mm as 30-38 GHz (7.889-9.993 mm). The legacy comment
  approximates the ATCA point this way, and the twin treats both the same.
* ``"rvs"``: the synthetic Gaia-RVS spectrum of ``star_disc.py`` lines 96-125,
  drawn from the twin's own emulator at the Marshall et al. (2018) parameters
  (1.216 L_sun, 6034 K, log g 4.478, [Fe/H] 0.02) with no dust. It spans
  0.847-0.871 micron at R = 11 000 with 5 % noise, ``calUnc=0.10`` as
  ``CalibrationScale(st.lognorm(0.10, scale=1.0))``, and ``scaleLengthPrior=
  0.01`` as the ``Matern32`` length-scale prior ``st.halfnorm(scale=0.01)``
  micron. The amplitude prior is weakly informative, ``st.halfnorm(scale=0.1)``
  Jy, a few per cent of the RVS flux. ``--no-gp`` uses ``IndependentNoise``.
* **IRS.** The Spitzer spectrum the legacy reads,
  ``examples/star_disc/cassis_yaaar_spcfw_5295616t.fits`` (AOR 5295616), is fitted
  by default, as two datasets, ``"sl"`` and ``"ll"``, read with
  :func:`~ampere.spectroscopy.read_cassis` by :func:`.generators.read_irs`,
  each with ``Resample``, a ``CalibrationScale`` and independent noise. Where
  two orders share a wavelength one sample is kept, and ``flag1`` does not mask
  (:data:`.generators.IRS_MASK_FLAGS`), so the fit sees every sample the legacy
  reads bar those repeats. ``--irs PATH`` reads another file of the same kind;
  ``--no-irs`` leaves the spectrum out. Under ``--synthetic`` the fluxes are
  replaced by the model at the truth with noise at the file's uncertainties.

  A free scale per module can absorb part of a smooth additive excess, so the
  IRS spectrum alone constrains the dust weakly: it is the mid- and
  far-infrared photometry that holds the dust temperature.

  **The default real-data fit with the IRS arm has not been validated.** No
  converged real-data fit is recorded, and a quick optimiser run put the star
  on its prior bounds, driven by the optical photometry (``STROMGREN_U`` lies
  134 sigma from the model at the published star, which predates the IRS arm).
* **The two upper limits.** ``HD105_SED.csv`` flags two points, SPIRE 500
  micron and LABOCA 880 micron, as upper limits. The votable the legacy reads
  does not carry them, so the legacy never used them. The twin adds them, by
  default (``build_problem(limits=True)``), as censored observations:
  :func:`.generators.read_limits` reads the two flagged rows, the photometry
  holds twenty-five points (the votable's twenty-three, then the two), and
  ``Censoring.upper_limits(flags)`` on the photometry's ``Likelihood`` makes
  each contribute the probability that the true flux lies below the recorded
  one (``likelihoods.md`` section 9) rather than a Gaussian density. SPIRE 500
  is the library's ``HERSCHEL_SPIRE_PLW``; LABOCA is a
  third built-in top-hat (315-375 GHz, 800-952 micron: centred at 345 GHz, 60 GHz wide,
  Siringo et al. 2009), whose pivot replaces the catalogue's 880 micron as for
  ALMA and ATCA (the energy detector's pivot since W8.5: 869.8 micron here,
  where the photon counter's formula used before gave 872.0). The recorded
  value and uncertainty are the CSV's, exactly.
  Both rows are measurements below three times their error (2.1 against 21 mJy
  and 10.7 against 17.7 mJy) that the catalogue flagged, not stated
  3 sigma limits; declaring 3 sigma as the recorded value would
  be the alternative reading, and is not done. ``limits=False`` is the
  twenty-three points with no declaration. The recorded uncertainties (7 and
  5.9 mJy) are large, so the censored terms bind only where the model is
  well above the limit: on the real data the fitted model already sits at
  0.1-1 mJy at both bands, and the posterior moves by less than the chains'
  own noise (see the measurement below).

``--synthetic`` replaces the votable's fluxes by the model at
:data:`.generators.SYNTHETIC_TRUTH` (the Marshall star with ``log_area =
0.5``, ``t_dust = 60``, ``lambda_0 = 150``, ``beta = 1.0``) plus Gaussian
noise at the votable's own uncertainties. That is the coverage run's truth.

What changed in the translation
-------------------------------
* **The inverse-square law and the flux constant.** The legacy divides the
  star by ``4 pi d**2`` (``QuickSED.py`` line 148) although ``fbol_1l1p``
  already carries the ``4 pi``, and converts to ``F_nu`` with ``3.34e5``
  (line 147), ten times the constant. Together its photosphere is
  ``10 / (4 pi)``, about 0.80, of the correct one. The twin reproduces
  neither. A luminosity fitted by the legacy is ``4 pi / 10``, about 1.26,
  times the twin's.
* **The bolometric normalisation** integrates the emulated spectrum over
  500 A-5.5 micron. The legacy integrates over an extension to 1 cm, and the
  Rayleigh-Jeans tail beyond 5.5 micron adds about 0.1 % for these stars.
* **Vacuum wavelengths**, and ``Resample`` in place of ``spectres``, as in
  :mod:`examples.phoenix_star`.
* **The IRS noise model and calibration prior.** The legacy gives each IRS
  chunk (SL and LL) three nuisance parameters: a scale with a
  ``norm(0, 0.01)`` prior on its base-10 logarithm (about 2.3 per cent), the
  weight of a correlated-noise (RBF) component with a ``halfnorm(0.2)`` prior,
  and that component's length scale with a ``halfnorm(0.1)`` prior in micron.
  The twin gives each only a scale, with a ``lognorm(0.10)`` prior, 4.3 times
  wider, and independent noise. The gap to the legacy fit is therefore
  narrowed, not closed. The quoted errors are far larger than the scatter (at
  best fits with the star fixed, chi-squared is about 52 for the 183 SL samples
  and 22 for the 177 LL samples), so they are not independent from sample to
  sample, and a correlated component is what the legacy had for that.

::

    python -m examples.star_disc                   # votable + RVS + IRS, emcee
    python -m examples.star_disc --synthetic       # the coverage run
    python -m examples.star_disc --irs PATH        # another CASSIS file
    python -m examples.star_disc --no-irs          # without the IRS spectrum

Coverage run (Accept criterion)
-------------------------------
**Recorded with the previous emulator and the previous flux constant** (before
2026-12-24, when the emulator was retrained and ``FNU_FACTOR`` corrected from
3.34e5 to 3.34e4, which makes the photosphere ten times fainter) and without
the IRS spectrum (since W8.10 part of the default fit): the run and its table
have not been re-run.

*Measured on the votable as it stood on 2026-10-08, nineteen points, before
the four Strömgren rows of PR #83 (2026-10-16); the counts below are that
run's and it has not been re-run on the twenty-three.*

``pixi run -e dev python -m examples.star_disc --synthetic``: the twenty-one
photometric points (the votable's nineteen and the two limits, each replaced
by the model at ``generators.SYNTHETIC_TRUTH`` plus noise at the CSV's own
uncertainty, with the censoring declaration kept) and the synthetic RVS
spectrum, at ``generators.SEED`` (20260930); emcee on the reference backend at
the legacy budget, 40 walkers, 4000 steps with 1000 burn-in (3000 kept draws
per walker); 767 s wall clock, 2026-10-08. The default start fell back to
prior draws (the optimiser's mode sits on a bound of the prior, as a
half-normal GP amplitude's does whenever the model fits). All eight truths
fall inside the 95 % intervals, **but the run has not converged**: R-hat is
1.44-2.14 on the physical parameters and 1.24-1.47 on the others, against the
criterion's R-hat < 1.05, and the minimum bulk ESS is 52, against ESS > 400.
The coverage verdict therefore does not count at this budget. The data differ
from the nineteen-point run this table replaces (two more points consume the
random stream), so the numbers are not comparable draw for draw. The model
flux at the truth is 80 and 17 mJy at the two bands, far above the real
catalogue's 2.1 and 10.7 mJy, but the synthetic limits are regenerated at
the truth, so the run does not score a contradiction.

==========================  =========  ==============================  =========  =====
parameter                   mean       95 % interval                   truth      R-hat
==========================  =========  ==============================  =========  =====
``beta``                    1.0128     [0.9569, 1.1153]                1.0 ok     1.438
``feh``                     0.0220     [0.0103, 0.0593]                0.02 ok    1.424
``lambda_0``                151.94     [145.60, 168.73]                150 ok     1.460
``log_area``                0.4968     [0.4873, 0.5020]                0.5 ok     1.521
``logg``                    4.474      [4.369, 4.514]                  4.478 ok   2.139
``luminosity``              1.2168     [1.2144, 1.2294]                1.216 ok   1.474
``t_dust``                  60.20      [59.80, 60.91]                  60 ok      1.508
``teff``                    5996.7     [5502.0, 6095.9]                6034 ok    1.923
calibration scale           0.9995     [0.9892, 1.0387]                           1.473
GP amplitude                0.089      [0.0043, 0.215]                            1.343
GP length scale             9.1e-3     [4.7e-4, 2.4e-2]                           1.240
==========================  =========  ==============================  =========  =====

The real data's limits (measurement, 2026-10-08)
------------------------------------------------
*Also measured on the nineteen-point votable, before PR #83's Strömgren rows,
and* **with the previous emulator and flux constant** *(before 2026-12-24):
the photosphere was then ten times too bright for the real data, so the
table and the posterior-median fluxes below do not describe the present
model and have not been re-run.*

Real HD 105 data, ``gp=True``, 40 walkers x 800 steps (200 burn-in), prior
start, three seeds, without then with the declaration; posterior medians. The
shift is below the chains' noise, with no stable sign:

=========  ==================  ==================  ====================  ===================
seed       ``t_dust``          ``beta``            ``lambda_0``          ``log_area``
=========  ==================  ==================  ====================  ===================
20260930   60.50 -> 60.50      2.342 -> 2.342      102.0 -> 101.8        -1.117 -> -1.117
20260931   69.53 -> 68.75      3.872 -> 3.855      408.0 -> 415.1        -0.690 -> -0.693
20260932   94.38 -> 94.38      1.473 -> 1.473      400.3 -> 400.3        -1.457 -> -1.457
=========  ==================  ==================  ====================  ===================

The posterior-median model flux at 500 and 880 micron is 0.29 and 0.09 mJy,
1.10 and 0.15 mJy, and 0.42 and 0.13 mJy at the three seeds, with and without
the limits alike: below both recorded values (2.1 and 10.7 mJy), where the
Tobit term is nearly flat. At a point that sits above them the limits do bind
(the figures for the synthetic truth recomputed on 2026-12-24 with the present
emulator and constant): at the synthetic truth the two terms are -65.1 and -1.8, and their
sum falls monotonically as ``t_dust`` rises (-16 at 35 K, -67 at 60 K, -179 at
90 K, the other parameters at the truth), which is the direction they imply, a cooler
disc; ``tests/examples/test_star_disc.py`` pins that sign. A 40 x 3000
independent-noise run moves ``t_dust`` from 53.64 to 53.64 (seed 20260930) and
from 34.45 to 33.91 (seed 20260931), and importance-reweighting the
nineteen-point draws by the Tobit terms moves it by -0.01 and +0.85 K: the
posterior is multimodal and unconverged at these budgets, and the limits'
recorded uncertainties (7 and 5.9 mJy) make them weak constraints.
"""

from __future__ import annotations

import argparse
import sys
import time
from collections.abc import Mapping
from pathlib import Path
from typing import Any, ClassVar

import astropy.units as u
import numpy as np
import scipy.stats as st
from astropy import constants

from ampere.backends.reference import CalibrationScale, Resample, SyntheticPhotometry
from ampere.core import (
    DTYPE,
    ChannelRequirements,
    Censoring,
    Dataset,
    DatasetCollection,
    DenseGP,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    IndependentNoise,
    Instrument,
    Likelihood,
    Matern32,
    Model,
    ModelResult,
    Spectrum,
)
from ampere.photometry import FilterLibrary, TopHat
from examples.phoenix_star.emulator import (
    EMULATOR_FILE,
    NUMPY_OPS,
    ChannelPlan,
    as_parameter,
    channel_plan,
    emulator_arrays,
    load_emulator,
    log_shape,
    plan_arrays,
    star_log_flux,
)

from . import generators

__all__ = [
    "GRID",
    "PARALLAX",
    "PRIORS",
    "QUALIFIED_TRUTH",
    "TOPHATS",
    "StarDisc",
    "build_instruments",
    "build_model",
    "build_problem",
    "dust_flux",
    "fit",
    "main",
    "photometry_step",
    "planck_jy",
    "recovers_truth",
    "report",
]

#: The legacy model grid (``star_disc.py`` line 139), micron.
GRID = np.logspace(np.log10(0.31), np.log10(10000), 1000, endpoint=True)

#: The Gaia DR2 parallax the legacy fixes, mas.
PARALLAX = 25.7534

PRIORS: dict[str, Any] = {
    "luminosity": st.uniform(0.7, 0.6),
    "teff": st.uniform(5500.0, 1000.0),
    "logg": st.uniform(4.1, 0.8),
    "feh": st.uniform(0.01, 0.09),
    "log_area": st.uniform(-3.0, 6.0),
    "t_dust": st.uniform(30.0, 70.0),
    "lambda_0": st.uniform(50.0, 450.0),
    "beta": st.uniform(0.0, 4.0),
}

#: The three points with no measured curve, which the filter library holds as
#: top-hats: name -> (blue edge, red edge) in micron, from 211-275 GHz,
#: 30-38 GHz and, for the CSV's LABOCA upper limit, 315-375 GHz (centred at
#: 345 GHz, 60 GHz wide; Siringo et al. 2009, A&A 497, 945).
TOPHATS: dict[str, tuple[float, float]] = {
    name: (float(item.edges()[0, 0]), float(item.edges()[0, 1]))
    for name in ("ALMA/ALMA.B6", "ATCA/ATCA.9mm", "APEX/LABOCA.870")
    if isinstance(item := FilterLibrary()[name], TopHat)
}

CALIBRATION_PRIOR = st.lognorm(0.10, scale=1.0)
IRS_CALIBRATION_PRIOR = st.lognorm(0.10, scale=1.0)
GP_LENGTH_SCALE_PRIOR = st.halfnorm(scale=0.01)
GP_AMPLITUDE_PRIOR = st.halfnorm(scale=0.1)

QUALIFIED_TRUTH: dict[str, float] = {f"model.{k}": v for k, v in generators.SYNTHETIC_TRUTH.items()}

# The legacy budget (40 walkers, 4000 samples, 1000 burn-in) and --quick's.
DEFAULT_WALKERS = 40
DEFAULT_STEPS = 4000
DEFAULT_BURN_IN = 1000
QUICK_STEPS = 800
QUICK_BURN_IN = 200

_H = constants.h.cgs.value
_C = constants.c.cgs.value
_K = constants.k_B.cgs.value
#: The legacy's own constants (``QuickSED.py`` lines 57-58), metres; only
#: their ratio enters.
_AU = 1.495978707e11
_PC = 3.0857e16


def planck_jy(wavelength: Any, temperature: Any) -> np.ndarray:
    """``B_nu(T)`` in Jy sr^-1 at *wavelength* (micron): cgs Planck x 1e23."""
    nu = _C / (np.asarray(wavelength, dtype=float) * 1e-4)
    # Deep in the Wien tail expm1 overflows to inf and the flux is exactly 0.
    with np.errstate(over="ignore"):
        return 1e23 * 2.0 * _H * nu**3 / _C**2 / np.expm1(_H * nu / (_K * temperature))


def dust_flux(
    wavelength: Any, log_area: float, t_dust: float, lambda_0: float, beta: float, distance: float
) -> np.ndarray:
    """``QuickSED``'s dust term, Jy (lines 158-164, transcribed)."""
    wavelength = np.asarray(wavelength, dtype=float)
    emission = planck_jy(wavelength, t_dust)
    modified = wavelength >= lambda_0
    emission = np.where(modified, emission * (lambda_0 / wavelength) ** beta, emission)
    return emission * np.pi * ((10**log_area * _AU) / (distance * _PC)) ** 2


class StarDisc(Model):
    """``QuickSEDModel``'s twin: an emulated PHOENIX star plus a modified blackbody.

    Parameters
    ----------
    wavelength
        The ``"sed"`` channel's grid, micron (default :data:`GRID`).
    rvs_wavelength
        The ``"rvs"`` channel's grid (default :func:`.generators.rvs_grid`).
    luminosity, teff, logg, feh, log_area, t_dust, lambda_0, beta
        A prior to fit it, or a number to hold it fixed.
    distance
        Buffer, parsec.
    """

    CHANNELS: ClassVar[tuple[str, ...]] = ("sed", "rvs")
    AXIS: ClassVar[str] = "spectral_axis"

    def __init__(
        self,
        wavelength: Any = GRID,
        *,
        rvs_wavelength: Any = None,
        distance: float = 1000.0 / PARALLAX,
        path: str | Path = EMULATOR_FILE,
        **priors: Any,
    ) -> None:
        unknown = set(priors) - set(PRIORS)
        if unknown:
            raise TypeError(f"StarDisc has no parameter(s) {sorted(unknown)}")
        self.data = load_emulator(path)
        for name, default in PRIORS.items():
            self.register_parameter(as_parameter(name, priors.get(name, default)))
        self.register_buffer("distance", np.asarray(distance, dtype=DTYPE), unit=u.pc)
        self.arrays = emulator_arrays(NUMPY_OPS, self.data)
        self.plans: dict[str, ChannelPlan] = {}
        self.plan_arrays: dict[str, dict[str, Any]] = {}
        self.templates: dict[str, Spectrum] = {}
        rvs = generators.rvs_grid() if rvs_wavelength is None else rvs_wavelength
        self._adopt("sed", np.asarray(wavelength, dtype=DTYPE))
        self._adopt("rvs", np.asarray(rvs, dtype=DTYPE))

    def _adopt(self, channel: str, grid: np.ndarray) -> None:
        plan = channel_plan(self.data, channel, grid, extinction=False)
        self.plans[channel] = plan
        self.plan_arrays[channel] = plan_arrays(NUMPY_OPS, plan)
        self.templates[channel] = Spectrum(grid * u.um, np.zeros(grid.size, dtype=DTYPE), unit=u.Jy)

    def compile_for(self, requirements: Mapping[str, ChannelRequirements]) -> Model:
        """Adopt the negotiated grid for each channel, once."""
        for channel in self.CHANNELS:
            asked = requirements.get(channel)
            if asked is None or self.AXIS not in asked:
                continue
            self._adopt(channel, np.asarray(asked[self.AXIS].coordinates(), dtype=DTYPE))
        return self

    def star(self, channel: str, ctx: Mapping[str, Any]) -> np.ndarray:
        """The photosphere on *channel*, Jy."""
        shape = log_shape(NUMPY_OPS, self.arrays, ctx["teff"], ctx["logg"], ctx["feh"])
        log_flux = star_log_flux(
            NUMPY_OPS,
            self.plans[channel],
            self.plan_arrays[channel],
            shape,
            np.log10(float(ctx["luminosity"])),
            ctx["distance"],
        )
        return 10.0**log_flux

    def dust(self, channel: str, ctx: Mapping[str, Any]) -> np.ndarray:
        """The dust on *channel*, Jy."""
        return dust_flux(
            self.plans[channel].wavelength,
            float(ctx["log_area"]),
            float(ctx["t_dust"]),
            float(ctx["lambda_0"]),
            float(ctx["beta"]),
            float(ctx["distance"]),
        )

    def evaluate(self, **values: Any) -> ModelResult:
        ctx = self.context(values)
        emitted = {}
        for channel in self.CHANNELS:
            total = self.star(channel, ctx) + self.dust(channel, ctx)
            emitted[channel] = self.templates[channel].with_values(np.asarray(total, dtype=DTYPE))
        return ModelResult(emitted)


def build_model() -> StarDisc:
    """The star-plus-disc model with the legacy ``lims`` as flat priors."""
    return StarDisc()


def photometry_step(names: list[str]) -> SyntheticPhotometry:
    """One step for all the named filters, measured curves and top-hats alike."""
    return SyntheticPhotometry.from_library(names, GRID, library=generators.filter_library())


def _gp_likelihood(*, gp: bool) -> Likelihood:
    if not gp:
        return Likelihood(GaussianFamily(), IndependentNoise())
    kernel = Matern32(
        GP_AMPLITUDE_PRIOR,
        GP_LENGTH_SCALE_PRIOR,
        amplitude_unit=u.Jy,
        length_scale_unit=u.um,
        axes=("spectral_axis",),
    )
    return Likelihood(GaussianFamily(), GaussianProcessNoise(kernel, DenseGP()))


def build_instruments(names: list[str], irs: list[Spectrum] | None = None) -> dict[str, Instrument]:
    """The photometry (``"sed"``), the RVS spectrograph (``"rvs"``) and any IRS chunks."""
    instruments = {
        "photometry": Instrument([photometry_step(names)], channel="sed", label="photometry"),
        "rvs": Instrument(
            [Resample(generators.rvs_grid()), CalibrationScale(CALIBRATION_PRIOR)],
            channel="rvs",
            label="rvs",
        ),
    }
    for label, spectrum in zip(("sl", "ll"), irs or [], strict=False):
        instruments[label] = Instrument(
            [Resample(spectrum.spectral_axis.values), CalibrationScale(IRS_CALIBRATION_PRIOR)],
            channel="sed",
            label=label,
        )
    return instruments


def build_problem(
    *,
    synthetic: bool = False,
    gp: bool = True,
    irs: str | Path | None = generators.IRS_FILE,
    limits: bool = True,
    seed: int = generators.SEED,
) -> FittingProblem:
    """The composed problem: the votable (or its synthetic twin), RVS, IRS.

    ``irs`` is a CASSIS file, by default the vendored one, or ``None`` for no
    IRS datasets.

    With ``limits`` (the default) the photometry also holds the CSV's two
    flagged upper limits as censored points, twenty-five in all; ``limits=False``
    is the votable's twenty-three with no declaration.
    """
    rng = np.random.default_rng(seed)
    names, flux, error = generators.read_votable()
    if limits:
        limit_names, _, limit_flux, limit_error = generators.read_limits()
        names = [*names, *limit_names]
        flux = np.concatenate([flux, limit_flux])
        error = np.concatenate([error, limit_error])
    chunks = generators.read_irs(irs) if irs is not None else None
    instruments = build_instruments(names, chunks)
    unity = {"calibration_scale.scale": 1.0}
    calibration = {label: unity for label in instruments if label != "photometry"}

    # The RVS spectrum: the Marshall star, no dust, 5 % noise (both modes).
    star_only = {**generators.MARSHALL, "log_area": -3.0, "t_dust": 30.0}
    star_only |= {"lambda_0": 50.0, "beta": 0.0}
    rvs_truth = generators.observe(
        build_model(), {"rvs": instruments["rvs"]}, star_only, {"rvs": unity}
    )["rvs"]
    rvs_sigma = generators.RVS_FRACTIONAL_NOISE * np.abs(rvs_truth.values)
    observed_rvs = generators.with_values(
        rvs_truth, rvs_truth.values + rng.normal(0.0, rvs_sigma), rvs_sigma
    )

    truth = generators.SYNTHETIC_TRUTH
    shapes = generators.observe(build_model(), instruments, truth, calibration)
    phot = shapes["photometry"]
    values = phot.values + rng.normal(0.0, error) if synthetic else flux
    observed = {
        "photometry": generators.with_values(phot, values, error),
        "rvs": observed_rvs,
    }
    for label, spectrum in zip(("sl", "ll"), chunks or [], strict=False):
        if synthetic:
            sigma = spectrum.uncertainty
            spectrum = generators.with_values(
                shapes[label],
                shapes[label].values + rng.normal(0.0, sigma),
                sigma,
                mask=spectrum.mask,
            )
        observed[label] = spectrum

    # The limits are a declaration on an independent-noise dataset: a flag per
    # photometric point, True for the CSV's two (likelihoods.md section 9).
    flags = np.arange(len(names)) >= len(names) - (2 if limits else 0)
    photometry = Likelihood(
        GaussianFamily(),
        IndependentNoise(),
        censoring=Censoring.upper_limits(flags) if limits else None,
    )
    datasets = {
        label: Dataset(
            observed[label],
            instrument,
            likelihood=photometry
            if label == "photometry"
            else _gp_likelihood(gp=gp)
            if label == "rvs"
            else Likelihood(GaussianFamily(), IndependentNoise()),
        )
        for label, instrument in instruments.items()
    }
    return FittingProblem(build_model(), DatasetCollection(datasets), seed=seed)


def fit(
    problem: FittingProblem,
    *,
    walkers: int | None = None,
    steps: int | None = None,
    burn_in: int | None = None,
    progress: bool = False,
) -> Any:
    """emcee, the legacy's engine, at the legacy budget by default."""
    from ampere.inference import EmceeEngine

    engine = EmceeEngine(problem, walkers=walkers or DEFAULT_WALKERS)
    return engine.run(
        steps or DEFAULT_STEPS,
        burn_in=DEFAULT_BURN_IN if burn_in is None else burn_in,
        progress=progress,
    )


def recovers_truth(run: Any, *, level: float = 0.95) -> dict[str, bool]:
    """Whether each of the eight parameters' central *level* interval covers the synthetic truth."""
    posterior = run["posterior"].dataset
    tail = (1.0 - level) / 2.0 * 100.0
    covered: dict[str, bool] = {}
    for name, truth in QUALIFIED_TRUTH.items():
        values = np.asarray(posterior[name], dtype=float).ravel()
        lower, upper = np.percentile(values, [tail, 100.0 - tail])
        covered[name] = bool(lower <= truth <= upper)
    return covered


def report(run: Any, *, synthetic: bool = True) -> str:
    """The posterior summary (truth flagged under ``--synthetic``), R-hat and ESS."""
    from examples.phoenix_star.phoenix_star import report as _report

    text = _report(run, QUALIFIED_TRUTH if synthetic else {})
    try:
        import arviz as az

        ess = az.ess(run["posterior"].dataset)
        worst = min(float(ess[name]) for name in ess.data_vars)
        text += f"\n  minimum bulk ESS {worst:.0f}"
    except Exception:
        pass
    return text


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--synthetic", action="store_true", help="the coverage-run data")
    parser.add_argument("--irs", type=Path, default=generators.IRS_FILE, help="a CASSIS file")
    parser.add_argument("--no-irs", dest="irs", action="store_const", const=None)
    parser.add_argument("--no-gp", dest="gp", action="store_false", help="IndependentNoise")
    parser.add_argument("--quick", action="store_true", help="800 steps, 200 burn-in")
    parser.add_argument("--seed", type=int, default=generators.SEED)
    parser.add_argument("--walkers", type=int, default=None)
    parser.add_argument("--steps", type=int, default=None)
    parser.add_argument("--burn-in", type=int, default=None)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(sys.argv[1:] if argv is None else argv)
    problem = build_problem(synthetic=args.synthetic, gp=args.gp, irs=args.irs, seed=args.seed)
    print(f"free parameters: {problem.parameters.free_names}")
    steps = args.steps or (QUICK_STEPS if args.quick else None)
    burn_in = args.burn_in if args.burn_in is not None else (QUICK_BURN_IN if args.quick else None)
    started = time.perf_counter()
    run = fit(problem, walkers=args.walkers, steps=steps, burn_in=burn_in)
    elapsed = time.perf_counter() - started
    print(report(run, synthetic=args.synthetic))
    print(f"  {elapsed:.1f} s wall clock")
    return 0
