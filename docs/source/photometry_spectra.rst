Photometry and several spectra, with calibration uncertainty
================================================================

:doc:`sed_composition` is the one-model, two-instrument case: a spectrum and
a photometric catalogue. Real SED fits are usually richer than that — more
than one spectrograph, each with its own uncertain absolute flux
calibration — and that is the case ``spectrum_photometry.md`` §4 leaves to
an example and no example shows, until now. This page is the worked case:
the runnable example is ``examples/photometry_spectra``, a small package
(:download:`__init__.py <../../examples/photometry_spectra/__init__.py>`,
:download:`__main__.py <../../examples/photometry_spectra/__main__.py>`,
:download:`generators.py <../../examples/photometry_spectra/generators.py>`,
:download:`photometry_spectra.py <../../examples/photometry_spectra/photometry_spectra.py>`)
that fits one :class:`~ampere.backends.reference.ModifiedBlackBody` to
**three observations of one source** — a photometric catalogue and two
spectra of different resolving power — with each spectrum's calibration
factor either free or tied to the other, and the flexible likelihood as
the complement for what tying a calibration factor cannot explain (W6.2).

Run it yourself::

    python -m examples.photometry_spectra                  # untied, independent noise
    python -m examples.photometry_spectra --tie
    python -m examples.photometry_spectra --gp
    python -m examples.photometry_spectra --tie --gp

``tests/examples/test_photometry_spectra.py`` is this page's own coverage —
see that module's docstring for exactly what it does and does not check.

The physics, briefly
---------------------

A spectrograph measures a shape well and an absolute level poorly: its
wavelength-dependent throughput is calibrated against a standard, and that
calibration carries its own uncertainty, so the flux it reports is the
truth times an unknown multiplicative factor close to one — the "calibration
factor" this page is about. A photometric catalogue is not immune to this
either, but by convention it is treated as the calibration reference a
spectrum's factor is measured relative to, which is why the catalogue in
this composition carries none. Two spectrographs covering adjacent
wavelength ranges (here, the Spitzer IRS "short-low" and "long-low" modules'
shape, synthetic) each carry their *own* factor, and there is no reason the
two should agree — :mod:`examples.photometry_spectra.generators` gives them
different truths, 0.92 and 1.08, on purpose.

The five nouns, for three observations
-----------------------------------------

The negotiate-then-``compile_for`` dance, the label-collision lesson, and
why synthetic data needs the negotiated grid rather than the model's own are
all :doc:`sed_composition`'s ground to cover, not this page's — read that
page first if you have not. What is new here is a third observation on the
same channel, ``"sed"``: **one model**
(:class:`~ampere.backends.reference.ModifiedBlackBody`, the sibling
example's exact declaration — same priors, same ``channels="sed"``);
**three instruments**, all bound to channel ``"sed"`` with distinct labels
— ``"sl"``, a slit spectrograph at resolving power 100 over 5-14 micron;
``"ll"``, one at resolving power 60 over 14-38 micron; ``"catalogue"``, six
bundled mid/far-infrared filters (:data:`~examples.photometry_spectra.photometry_spectra.FILTERS`,
spanning about 22-161 micron) via
:meth:`~ampere.backends.reference.SyntheticPhotometry.from_library`; **three
datasets**, one per instrument, each with its own
:class:`~ampere.core.Likelihood`; **one fitting problem**, negotiating all
three instruments' requirements onto one union grid exactly as the sibling
page's two-instrument case does, just with a third source added to the
union.

Each spectrograph's chain is
:class:`~ampere.backends.reference.LSFConvolution`, then
:class:`~ampere.backends.reference.Resample`, then
:class:`~ampere.backends.reference.CalibrationScale` — the same three-step
shape the sibling page's ``"irs"`` instrument uses, once per spectrograph.

Calibration as a step with a prior
-------------------------------------

:class:`~ampere.backends.reference.CalibrationScale`'s own docstring gives
the natural prior: log-normal about one, since a calibration factor is
positive and multiplicative. Declared once and reused for both
spectrographs' own steps:

.. code-block:: python

    CALIBRATION_PRIOR = st.lognorm(0.05, scale=1.0)

    sl = Instrument(
        [LSFConvolution(resolving_power=100.0), Resample(SL_OBSERVED_WAVELENGTH),
         CalibrationScale(CALIBRATION_PRIOR)],
        channel="sed", label="sl",
    )
    ll = Instrument(
        [LSFConvolution(resolving_power=60.0), Resample(LL_OBSERVED_WAVELENGTH),
         CalibrationScale(CALIBRATION_PRIOR)],
        channel="sed", label="ll",
    )

Left alone, this is the **untied** case: ``sl.instrument.calibration_scale.scale``
and ``ll.instrument.calibration_scale.scale`` are two independent free
parameters, each with its own posterior.

**Tying** the two together — one shared factor rather than two — is a
composition-time decision, not a change to either step, and it is declared
on the :class:`~ampere.core.dataset.FittingProblem`, not on the collection:
its own docstring is explicit about why (``ampere/core/dataset.py`` line
2262) — *"Declared here because this is the only level at which every site
is visible; a tie names sites by their full merged path"*:

.. code-block:: python

    tie = Tie(
        "calibration",
        ("sl.instrument.calibration_scale.scale", "ll.instrument.calibration_scale.scale"),
        prior=CALIBRATION_PRIOR,
    )
    problem = FittingProblem(model, datasets, ties=(tie,), seed=seed)

``problem.parameters.free_names`` then carries one ``"calibration"`` name in
place of the two qualified ones — the tied problem has exactly one fewer
free parameter than the untied one (4 against 5, or 8 against 9 with the
GP arm below), which
``tests/examples/test_photometry_spectra.py::TestTheCompositionBuilds::test_tying_removes_exactly_one_free_parameter``
asserts directly.

But the truth gives the two spectrographs *different* factors, 0.92 and
1.08, and one shared parameter cannot recover two different numbers. The
measured cost, at 68 % (:func:`~examples.photometry_spectra.photometry_spectra.fit`'s
own defaults, seed :data:`~examples.photometry_spectra.generators.SEED`) is
the third and fourth rows of the table below: **without** the flexible likelihood,
the tied factor does not even land at the two truths' mean (1.00) — it
settles at 1.21, pulled past both truths by the "ll" spectrum's unexplained
residual (below), and drags ``model.beta`` and ``model.scale`` off with it.
**With** the flexible likelihood, the tied factor lands at 0.96, close to
the mean the untied case's own two numbers bracket, and the physical
parameters recover.

The flexible likelihood as the complement
---------------------------------------------

The generator also injects a smooth Gaussian bump — 10 % amplitude, 4
micron width, centred at 25 micron — into the ``"ll"`` spectrum alone
(:data:`~examples.photometry_spectra.generators.BUMP_FRACTION`,
:data:`~examples.photometry_spectra.generators.BUMP_WIDTH`,
:data:`~examples.photometry_spectra.generators.BUMP_CENTRE`): the classic
"the dust is not one blackbody" feature, and something no three-parameter
greybody can express regardless of temperature, emissivity index or scale.
``build_problem(gp=True)`` keeps :class:`~ampere.core.IndependentNoise` on
the photometry (three or four broadband points carry no exploitable
correlation structure at this resolution) but gives each spectrum its own
:class:`~ampere.core.GaussianProcessNoise` — a Matérn-3/2 in wavelength with
log-uniform ("shrinkage-free") priors on the amplitude and length scale,
following :class:`~ampere.core.GaussianProcessNoise`'s own docstring
example; a prior with mass piled up near zero would pull a genuinely
present feature back towards "no GP needed", which is the opposite of what
this page needs to show.

When the data are a handful of photometric points with no shared structure
between them, the GP has nothing to learn from: its hyperparameters stay at
their prior and the fit is the independent one at extra cost. The flexible
likelihood earns its place on a spectrum, or on a catalogue dense enough to
carry correlated residuals — which is why the photometry here keeps
:class:`~ampere.core.IndependentNoise`.

Four combinations, four fits, the physical parameters and the calibration
factor(s) at 68 % central credible intervals (truth in brackets; the full
95 % coverage check and every free parameter are in the branch report and
``tests/examples/test_photometry_spectra.py``):

At the example's default budget none of the four chains has converged: the
run's own check gives R-hat between 1.21 and 1.27 (untied, independent), 1.62
and 2.12 (untied, GP), 1.14 and 1.16 (tied, independent) and 1.40 and 1.63
(tied, GP). Read the table for the comparison between the arms, not for the
widths of its intervals. For the untied GP arm, a run of 3000 steps (1000
discarded; R-hat still up to 1.14) gives a temperature of 178.35
[177.33, 179.40], well inside the table's wider interval.

.. list-table::
   :header-rows: 1

   * - Arm
     - Temperature (K) [180]
     - :math:`\beta` [1.6]
     - Calibration, sl [0.92]
     - Calibration, ll [1.08]
   * - Untied, independent
     - 179.09 [178.76, 179.44]
     - 1.615 [1.602, 1.626]
     - 0.914 [0.895, 0.932]
     - 1.100 [1.081, 1.120]
   * - Untied, GP
     - 178.24 [176.55, 180.00]
     - 1.611 [1.577, 1.642]
     - 0.939 [0.905, 0.975]
     - 1.078 [1.042, 1.113]
   * - Tied, independent
     - 178.87 [178.47, 179.26]
     - 1.487 [1.475, 1.500]
     - 1.209 [1.185, 1.235] (shared)
     - 1.209 [1.185, 1.235] (shared)
   * - Tied, GP
     - 178.29 [176.90, 179.74]
     - 1.601 [1.567, 1.634]
     - 0.964 [0.931, 0.997] (shared)
     - 0.964 [0.931, 0.997] (shared)

Reading the table is the point. **Untied, independent** looks almost fine —
both calibration factors land close to their own truths — but the fit is
precise enough (226 points across three datasets) that the unmodelled bump
still shows up as a small, real bias: ``model.temperature``'s 68 % interval
does not reach 180 K, and neither does its 95 % one (a MISS in the branch
report, by a fraction of a kelvin). **Untied, GP** absorbs the bump instead
of biasing the physical parameters; both calibration factors and the
temperature move back within reach of their truths (95 % coverage: all
five parameters). **Tied, independent** is the sharpest illustration in the
table: forced to explain both spectrographs' calibration *and* the "ll"
residual with one number, the shared factor overshoots past both truths to
1.21, and ``model.beta`` (1.49 against a truth of 1.6) and ``model.scale``
are pulled along with it — every one of the four parameters misses at 95 %
in the branch report, not only at 68 %. **Tied, GP** recovers: with the
bump absorbed separately, the one shared factor is free to settle near the
two truths' honest compromise (0.96, against a mean of 1.00), and the
physical parameters recover alongside it.

.. _photometry-spectra-limits:

An upper limit is a likelihood statement, not a datum
-----------------------------------------------------

A non-detection is not a measurement of zero with a small error bar, and
fitting it as one pulls the model towards a flux nobody observed. HD 105's
catalogue (``HD105_SED.csv``) flags two far-infrared points as upper limits,
SPIRE 500 micron and LABOCA 870 micron, and the star-disc twin
(:doc:`migrating`) declares them as censored observations on its photometry:

.. code-block:: python

    names, _, limit_flux, limit_error = generators.read_limits()  # the two flagged rows
    names = [*votable_names, *names]                             # twenty-three, then the limits
    flags = np.arange(len(names)) >= len(names) - 2             # True for the last two
    photometry = Likelihood(
        GaussianFamily(),
        IndependentNoise(),
        censoring=Censoring.upper_limits(flags),
    )

Each flagged point then contributes the log of the probability that the true
flux lies *below* its recorded value, :math:`\log \Phi(z)` with :math:`z =
(\text{recorded} - \text{predicted}) / \sigma`, in place of the Gaussian
density; the other twenty-three are untouched. This is the Tobit term of the
likelihood contract (``docs/design/contracts/likelihoods.md``, section 9). Two
rules go with it. A masked sample contributes nothing whatever its limit
kind, so masking beats censoring. And a limit under a correlated-noise model
is refused when the problem is composed, not approximated, so declare limits
on an independent-noise dataset: which is why the twin puts its Gaussian
processes on the spectra and not on the photometry. The recorded value of
a limit is whatever the catalogue holds; here that is a flux below three
times its error, flagged by the catalogue, and a reader who wants a stated
:math:`3\sigma` limit declares that number as the recorded value instead.

Running it
-------------

.. code-block:: text

    python -m examples.photometry_spectra                  # untied, independent noise
    python -m examples.photometry_spectra --tie             # one shared calibration factor
    python -m examples.photometry_spectra --gp              # the flexible likelihood on both spectra
    python -m examples.photometry_spectra --tie --gp

Each finishes in one to three minutes on the reference backend with
:class:`~ampere.inference.EmceeEngine` (78-166 s across the four arms on
2026-12-27, the whole command, on a machine shared with other work —
untied/independent 97 s, untied/GP 166 s, tied/independent 78 s, tied/GP
139 s; the GP arms are slower, both for the extra dimensions
and for the Cholesky solve :class:`~ampere.core.GaussianProcessNoise`'s
default :class:`~ampere.core.DenseGP` does every evaluation). Add
``--figures DIR`` to any of them to write ``corner.png``,
``posterior_predictive.png`` and (for
the ``--gp`` arms) ``gp_localisation.png`` into *DIR* — the last one is the
GP's own conditioned mean on the ``"ll"`` dataset, showing the bump it
localised. No figure is committed (AGENTS.md ground rule 7).

**Where the walkers start.** The example does not draw its initial
positions from the prior, and it does not use
:class:`~ampere.inference.EmceeEngine`'s default, which since 1.0.0b2 is a ball
at the mode found by :func:`~ampere.inference.optimise` (:doc:`optimisers`; prior
draws are now ``initial="prior"``). It starts every walker in a tight ball around the known synthetic
truth (``_initial_positions`` in ``photometry_spectra.py``). Writing this
page found out why that matters: with ``model.scale``'s prior spanning two
decades, about one walker in ten drawn from the joint prior lands on a
finitely-scored but astronomically improbable point and then never accepts
a proposal in thousands of steps, silently corrupting every flattened
statistic. Starting near a good point is ordinary MCMC practice; on a
synthetic problem the truth is that point, and on real data it is a
preliminary optimum, which the engine's default now supplies.

.. _photometry-spectra-jwst:

Reading a JWST spectrum: the front door
-----------------------------------------

Everything above starts from synthetic arrays. A real spectrum starts from a
file, and for JWST that file is the pipeline's one-dimensional product: an
``x1d`` (one ``EXTRACT1D`` table per extracted source or slit) or a ``c1d``
(one ``COMBINE1D`` table per combined source).
:func:`~ampere.spectroscopy.read_jwst` reads one table into a
:class:`~ampere.core.Spectrum` in one line, and :mod:`ampere.spectroscopy` is
the front door it lives behind — the kinds, the families, the reference
instrument steps and the reader in one import, in the shape
:mod:`ampere.interferometry` set for interferometry (:doc:`interferometry`
§10). ``import ampere`` does not import it.

.. code-block:: python

    from ampere.spectroscopy import read_jwst

    spectrum = read_jwst("tests/data/jw01536-o027_t008_miri_p750l_x1d.fits")

The file is the test suite's own: a MIRI low-resolution-spectrometer
fixed-slit spectrum of the flux standard BD+60 1753 from calibration
programme 1536, 196 kB, public domain (``tests/data/README.md`` has its
provenance). What the reader did with it is in ``spectrum.meta``:

* **where it came from** — ``instrument`` ``"MIRI"``, ``detector``,
  ``filter`` ``"P750L"``, ``grating`` (``None``: MIRI has none),
  ``exp_type`` ``"MIR_LRS-FIXEDSLIT"``, ``program``, ``observation``,
  ``target`` ``"BD+60 1753"``, ``date_obs``, ``pipeline_version`` (the
  file's ``CAL_VER``, ``"3.0.0"``), and the table read: ``product`` ``"x1d"``,
  ``extension`` (its ``EXTVER``), ``slit`` and ``srctype`` ``"POINT"``;
* **what it changed** — the table's 388 rows run from long to short
  wavelength, so they were reversed (``reordered = "reversed"``); the last row
  repeats the wavelength of the one before it, and an axis cannot repeat a
  coordinate, so the padding row of the two was dropped (``n_duplicate = 1``),
  leaving 387 samples;
* **what it masked** — ``mask`` is the pipeline's ``DO_NOT_USE`` data-quality
  bit (``DQ & 1``), together with any non-finite value or uncertainty and any
  uncertainty that is not positive; ``n_do_not_use``, ``n_nonfinite``,
  ``n_nonpositive_error`` and ``n_masked`` count them (one padding row here,
  at the long-wavelength end). The other ``DQ`` bits mask nothing and are kept
  raw in ``spectrum.extra_coords["dq"]``, beside ``npixels``.

The axis is in micron, as the reference steps take it; the flux is in the
unit the file declares (Jy here, read from the column's ``TUNIT``, never
assumed). ``read_jwst(path, surface_brightness=True)`` reads ``SURF_BRIGHT``
and ``SB_ERROR`` in MJy/sr instead — the quantity to fit for an extended
source. A file holding several spectra (a NIRSpec fixed-slit exposure writes
one table per slit) is refused, with every table listed, until ``source=``
(a slit name such as ``"S200A1"``, or a source id) or ``extension=`` (the
table's ``EXTVER``) says which; the reader never picks the first for you.

**The line-spread function is yours to give.** The pipeline does not write a
resolving power into its products, so the reader carries none. Supply the
mode's resolution to :class:`~ampere.backends.reference.LSFConvolution` from
the instrument's documentation: today the step takes one constant
``resolving_power`` (or one ``fwhm``), so take your resolution curve's value
at the band's centre — about 100 near 7.5 µm for the LRS prism. A
wavelength-dependent :math:`R(\lambda)` is the step's next extension; the LRS
curve rises from about 40 at 5 µm to about 160 at 10 µm (the MIRI
documentation's figures), and
a fit that cares about line shapes across the band should know that it is
using one value.

**The fit.** The ``Spectrum`` composes into this page's pattern unchanged — a
model on a grid covering the band, the instrument chain built on the
observed axis, and the flexible likelihood:

.. code-block:: python

    import astropy.units as u
    import numpy as np
    import scipy.stats as st

    from ampere.backends.reference import PowerLaw
    from ampere.core import Dataset, FittingProblem, GaussianProcessNoise, Instrument
    from ampere.core import Likelihood, Matern32
    from ampere.inference import EmceeEngine
    from ampere.spectroscopy import GaussianFamily, LSFConvolution, Resample, read_jwst

    spectrum = read_jwst("tests/data/jw01536-o027_t008_miri_p750l_x1d.fits")
    model = PowerLaw(np.geomspace(3.0, 15.0, 400), norm=st.loguniform(1e-3, 1e-1),
                     index=st.uniform(-4.0, 4.0), reference_wavelength=7.5)
    instrument = Instrument([LSFConvolution(resolving_power=100.0),
                             Resample(spectrum.spectral_axis.values)])
    kernel = Matern32(st.loguniform(1e-5, 1e-2), st.loguniform(0.1, 10.0),
                      amplitude_unit=u.Jy, length_scale_unit=u.um)
    likelihood = Likelihood(GaussianFamily(), GaussianProcessNoise(kernel))
    problem = FittingProblem(model, {"miri": Dataset(spectrum, instrument, likelihood)})
    run = EmceeEngine(problem, walkers=16).run(1000, burn_in=500)

The block is not executed when the documentation builds; it runs as
``tests/spectroscopy/test_jwst.py::TestTheFit``, at a token budget of eight
steps and with ``initial="prior"`` in place of the engine's default optimiser
warm start, since the row asserts that the reader's ``Spectrum`` composes and
fits, not what the fit finds. The ``model`` and ``instrument`` lines are
this page's example with one spectrograph and no photometry. A power law is a deliberately crude model of a star's
spectrum — the Rayleigh–Jeans tail of an A star falls about as
:math:`\lambda^{-2}`, but the calibrated spectrum is not a pure power law
across a factor of four in wavelength — and the Matérn-3/2 process is what
absorbs the difference while the index is fitted: the page's theme, on a
real file.

At the block's budget the fit took about twelve minutes on one laptop core
(the optimiser's warm start, then 16 000 evaluations of a 387-sample dense
Gaussian process) and returned a median index of −1.60 with the GP's
amplitude at about 1.2 mJy and its length scale at about 0.25 µm; emcee's
diagnostics flagged the index (R-hat 1.11), so a fit meant to be quoted
runs longer. That the index is shallower than −2 with a short-length-scale
process beside it is the flexible likelihood doing its job, not a stellar
measurement: the residual structure is the instrument's and the model's, and
this page does not try to tell them apart.

.. _photometry-spectra-cassis:

Reading a Spitzer IRS spectrum from CASSIS
-------------------------------------------

The Cornell Atlas of *Spitzer*/IRS Sources (CASSIS) serves each low-resolution
observation as one ``cassis_yaaar_*.fits`` file.
:func:`~ampere.spectroscopy.read_cassis` reads it into a
:class:`~ampere.core.Spectrum`::

    from ampere.spectroscopy import read_cassis

    spectrum = read_cassis("tests/data/cassis_yaaar_spcfw_5295616t.fits")
    short_low = read_cassis(path, module="SL")    # or "LL", "SL1", "LL2", ...

By default the orders are stitched into one spectrum in order of wavelength;
where a bonus order repeats a wavelength, one sample is kept (an unmasked one
before a masked one, then the nominal order), ``meta["n_duplicate"]`` counts
the rest and ``meta["n_bonus_order"]`` those kept from a bonus order. Fit the two halves as separate
datasets if you want a calibration scale of their own for each, which is what
the star-disc twin (``examples/star_disc``) does with HD 105's spectrum. The
header's AOR key is in ``meta["aorkey"]``.

**What the flags mask.** By default a non-zero ``status``, ``flag2`` or
``flag3`` masks a sample, and ``meta["n_masked"]`` says how many. ``flag1`` does
not: in the CASSIS pipeline's source it marks a sample whose two nods disagreed
and which was corrected towards one of them (values 1 and 2 say which), with the
nod difference added to its uncertainty, or a module taken from a single nod. It
is set on 91 of the 387 rows of HD 105's file (about a quarter). Add it with
``mask_flags=("status", "flag1", "flag2", "flag3")`` for a stricter selection;
this changes values as well as the mask, since an unmasked sample wins at a
shared wavelength, and four of HD 105's samples are then taken from the bonus
order. :func:`~ampere.spectroscopy.read_cassis` gives each flag's meaning and
source. The uncertainties are
``error (RMS+SYS)``, the linear sum (not the quadrature sum) of the statistical
and systematic columns; the calibration offset column is not read, so put a
:class:`~ampere.backends.reference.CalibrationScale` on each module.

The line-spread function is not in the file either, and the high-resolution
products are not read.

.. _photometry-spectra-specutils:

Any other format: through specutils
-----------------------------------

`specutils <https://specutils.readthedocs.io>`_ already reads most
one-dimensional formats: SDSS, the ESO Science Data Products, HST STIS and COS,
generic FITS tables and ASCII. :func:`~ampere.spectroscopy.from_specutils` turns
what it read into a :class:`~ampere.core.Spectrum`, so ampere needs no reader of
its own for each. specutils is optional:

.. code-block:: console

    $ pip install "ampere-astro[specutils]"

The file here is the test suite's SDSS spectrum (plate 266, MJD 51602, fibre 1;
``tests/data/README.md`` has its provenance)::

    import astropy.units as u
    from specutils import Spectrum      # Spectrum1D before specutils 2
    from ampere.spectroscopy import from_specutils

    loaded = Spectrum.read("tests/data/spec-0266-51602-0001.fits")
    spectrum = from_specutils(loaded.with_flux_unit(u.Jy))

The spectral axis comes out in micron whatever it went in as (a wavelength,
frequency, wavenumber or photon energy, or a velocity with its rest value and
convention). The flux keeps the unit it has. An SDSS spectrum is a flux per unit
*wavelength*, while ampere's models emit Jy, and a problem that mixes the two is
refused when it is composed; specutils' ``with_flux_unit``, as above, converts
flux and uncertainty together. Inverse variances, variances and standard
deviations all become standard deviations. The input's mask is kept, and a
sample with no usable error (SDSS's ``ivar = 0``) is masked rather than given an
infinite one. ``spectrum.meta`` counts what was masked and dropped;
:func:`~ampere.spectroscopy.from_specutils` states the rules and the refusals.

From there the spectrum goes into a problem like any other::

    import numpy as np
    import scipy.stats as st

    from ampere.backends.reference import PowerLaw
    from ampere.core import Dataset, FittingProblem, IndependentNoise, Instrument, Likelihood
    from ampere.spectroscopy import GaussianFamily, Resample

    model = PowerLaw(
        np.geomspace(0.35, 1.0, 2000),
        norm=st.loguniform(1e-6, 1e-2),
        index=st.uniform(-4.0, 8.0),
        reference_wavelength=0.6,
    )
    instrument = Instrument([Resample(spectrum.spectral_axis.values)])
    likelihood = Likelihood(GaussianFamily(), IndependentNoise())
    problem = FittingProblem(model, {"sdss": Dataset(spectrum, instrument, likelihood)})

Choose the line-spread function
(:class:`~ampere.backends.reference.LSFConvolution`) and the noise model for your
science; the adapter carries no line-spread function over.

.. _photometry-spectra-native-pixels:

Fit the pixels that were observed
---------------------------------

A spectrum that has been resampled onto a new grid, or coadded from several
exposures, has smoothed lines and noise that is correlated between neighbouring
pixels, which a column of independent error bars does not say. Where you have
the pixels as observed, fit those: give each epoch its own
:class:`~ampere.core.Dataset`, with its own
:class:`~ampere.backends.reference.Resample` onto that epoch's pixels and its own
radial-velocity step, and let the model meet each one where it was measured.
ampere ships no radial-velocity step yet, so that shift is a
:class:`~ampere.core.Transformation` of your own (or part of your model). Data
that only exist already resampled should carry their covariance, through
:class:`~ampere.core.FixedCovarianceNoise` (:doc:`sed_composition`). Its matrix
is *added* to the container's own error bars, so a spectrum fitted with its
whole covariance must not carry the diagonal errors as well: build the
``Spectrum`` without uncertainties, or keep only a further independent error on
it. An SDSS
``spec`` file is such a product, a coadd on a common logarithmic grid, and it
publishes per-pixel inverse variances only.

.. _photometry-spectra-reader:

Reading a photometric table: the reader
-----------------------------------------

The catalogue above is synthetic too. A real one is a table of filter names,
fluxes and uncertainties, and :func:`~ampere.photometry.read_photometry` turns
it into the :class:`~ampere.core.PhotometricPoints` a fit takes.
:mod:`ampere.photometry` is the front door it lives behind, beside the filter
library (next section) and the photometry step, in the shape of
:mod:`ampere.spectroscopy`:

.. code-block:: python

    from ampere.core import Dataset, IndependentNoise, Instrument, Likelihood
    from ampere.photometry import (
        FilterLibrary, GaussianFamily, SyntheticPhotometry, read_photometry,
    )

    library = FilterLibrary.load("filters.json")       # or any library; see below
    points, censoring = read_photometry("HD105_SED.vot", library=library)

    step = SyntheticPhotometry.from_library(list(points.filters), grid, library=library)
    likelihood = Likelihood(GaussianFamily(), IndependentNoise(), censoring=censoring)
    dataset = Dataset(points, Instrument([step], channel="sed"), likelihood)

The source is an astropy ``Table``, a CSV file or a VOTable. What the reader
holds you to:

* **Columns** are found by name (``sed_filter``, ``sed_flux`` and
  ``sed_eflux``, or plainer names such as ``filter``, ``flux`` and
  ``uncertainty``); ``filters=``, ``flux=`` and ``uncertainty=`` name others.
* **Units** come from the table. ``unit="Jy"`` supplies one for columns that
  declare none, as a CSV's cannot; a column with no unit from either is
  refused, and so are magnitudes (AB magnitudes included) and
  :math:`F_\lambda`. Fluxes come out in Jy.
* **Filter names** must resolve in the library. One that does not is refused,
  with the names it is close to whatever their case, and is never dropped.
  ``names={"WISEBAND1": "WISE/WISE.W1"}`` translates a table's private codes.
* **Upper limits** are a column of true/false or 1/0 flags, ``upper_limit``.
  They come back as ``censoring``, the declaration of
  :ref:`the section above <photometry-spectra-limits>` (``None`` when no row is
  flagged). It is aligned with the points index by index, so build the step
  from ``points.filters``, as here. A column that only looks like one (``ulim``,
  ``limit``) draws a warning: name it with ``upper_limit=``.
* **A row with no usable uncertainty** is masked, with a warning that names it.

**Photometry from VizieR.** :func:`~ampere.photometry.query_vizier_sed`
downloads what VizieR's photometry service holds around a position. The same
measurement usually comes back many times, copied from catalogue to catalogue,
so the reader refuses the table until ``catalogues=`` says which to trust, in
order of preference:

.. code-block:: python

    from ampere.photometry import query_vizier_sed

    table = query_vizier_sed("HD 105", radius=3.0)               # slow: keep a copy
    table.write("hd105_vizier.vot", format="votable")
    points, censoring = read_photometry(
        table, catalogues=["II/328/allwise", "II/297/irc"], library=library)

A filter is taken from the first catalogue listed that has a usable flux and
uncertainty for it; when that passes over an earlier one, a warning names both.

VizieR's own filter names (``2MASS:J``) are translated to the SVO's where their
meaning is certain (:data:`~ampere.photometry.VIZIER_FILTERS`). ``Johnson:J``,
which some catalogues use for 2MASS fluxes, is not: say what it is with
``names=``. If the main server does not answer, pass a mirror, for example
``server="vizier.cfa.harvard.edu"``.

.. _photometry-spectra-filters:

The filter library
--------------------

A :class:`~ampere.photometry.FilterLibrary` holds the filters one analysis
needs, from any mixture of sources, and
:meth:`~ampere.backends.reference.SyntheticPhotometry.from_library` (on any
backend) builds a single step from it:

.. code-block:: python

    import astropy.units as u
    from ampere.photometry import FilterLibrary, TopHat, from_windows

    library = FilterLibrary()
    library.fetch("2MASS/2MASS.J", "Euclid/NISP.Y", "AKARI/IRC.S9W")
    library.add("MY_FILTER", wavelength, transmission, unit="nm", detector="photon")
    library.add(TopHat("ATCA_7MM", 41 * u.GHz, 45 * u.GHz))
    library.add(from_windows("MY_B6", [[213, 215], [215, 217], [228, 230], [230, 232]]))

    names = ["2MASS/2MASS.J", "MY_FILTER", "MY_B6", "ALMA/ALMA.B7"]
    step = SyntheticPhotometry.from_library(names, grid, library=library)
    library.save("filters.json")                    # FilterLibrary.load reads it back

**From the SVO.** Any filter of the `SVO Filter Profile Service
<https://svo2.cab.inta-csic.es/theory/fps/>`_ by the service's own identifier.
A curve is downloaded once and kept in ``~/.cache/ampere/filters`` (or
``cache=``); ``offline=True`` reads only that cache, for a compute node with no
network. A damaged file there is fetched again, or named in the refusal when
offline. If you publish with them, the service asks for an acknowledgement and
a citation (Rodrigo et al. 2012, 2020, 2024; its pages give the wording).

**The grid must cover the filters.** A step integrates each filter over the
model's wavelength grid, so a band that runs off its end is cut there. When more
than one per cent of a filter's response is lost that way, a warning names the
filter and the fraction covered: extend the grid.

**By their edges.** :class:`~ampere.photometry.TopHat` and
:func:`~ampere.photometry.from_windows` need no table. ALMA is not on the SVO, so
every library already holds its ten receiver bands, ``ALMA/ALMA.B1`` to
``ALMA/ALMA.B10``, at the edges in the Cycle 13 Technical Handbook. Those are
the whole bands: a continuum flux was measured in a few windows inside one, and
``from_windows`` describes them.

**Your own curve.** :meth:`~ampere.photometry.FilterLibrary.add` takes two
arrays, an astropy ``Table``, a two-column text file or an SVO VOTable. It is
stored as you gave it and interpolated only when a step is built. You must say
what the detector measures: ``"photon"`` for a photon counter (a CCD, most
optical and near-infrared filters), ``"energy"`` for a bolometer or a radiometer.
The two give different fluxes, so it is never guessed.

**From a list.** A two-column file, your name for each filter and the SVO's,
builds a library in one call:

.. code-block:: text

    AKARI_S9,AKARI/IRC.S9W
    EUCLID_NISP_Y,Euclid/NISP.Y
    ALMA_B6,ALMA/ALMA.B6

.. code-block:: python

    library = FilterLibrary.from_csv("filters.csv")

A curve file beside the list is used before the built-in bands and the SVO, so
``ALMA/ALMA.B6.csv`` with your own windows replaces the whole band. Rows that
cannot be found are all named in one refusal; ``missing="warn"`` leaves them
out instead. The test suite's ``tests/data/filters.csv`` is a worked example of
42 rows, two of which show that refusal.

.. _photometry-spectra-porting-filters:

Porting a legacy filter library
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A pyphot ``.hd5`` library, one you built with ``makeFilterSet.py`` or the
898-filter ``ampere_allfilters.hd5`` that ampere bundles, imports whole or by
name, and does not need pyphot:

.. code-block:: python

    library = FilterLibrary.from_pyphot("my_filters.hd5")
    library = FilterLibrary.from_pyphot(names=["2MASS_J", "WISE_RSR_W1"])   # ampere's own

The curves, the detector types and the pivots are the ones pyphot reads.
**The bundled file leaves the package at 1.0.0, or its first release
candidate.** Until then ``from_library(["2MASS_J"], grid)`` still finds it, with
a warning. To keep an analysis that uses it, save the filters it needs once
(``FilterLibrary.from_pyphot(names=[...]).save("filters.json")``) and pass
``library="filters.json"``.

Moving to the SVO's curves instead can change the numbers: the tables may differ,
and so may the detector type. The bundled WISE filters are photon counters, for
example, and the SVO lists WISE as energy detectors.

.. _photometry-spectra-legacy-filters:

A local library for a legacy script
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A script on the legacy API takes a pyphot ``.hd5`` file as
``Photometry.fromFile(..., libName="my_filters.hd5")``, and ``makeFilterSet.py``
was the way to build one. It no longer runs as it stands: it calls ``logging``
without importing it, pyphot 2 cannot write a library, and it reads the SVO's
present files as photon counters whatever they say. Legacy is frozen, so write
the file from a v2 library instead:

.. code-block:: python

    import h5py
    import numpy as np

    with h5py.File("my_filters.hd5", "w") as handle:
        group = handle.create_group("filters")
        for name in names:
            item = library[name]
            grid = np.geomspace(item.pivot / 3, item.pivot * 3, 20001)   # micron
            rows = np.zeros(grid.size, dtype=[("THROUGHPUT", "f8"), ("WAVELENGTH", "f8")])
            rows["WAVELENGTH"], rows["THROUGHPUT"] = grid, item.response(grid)
            node = group.create_dataset(name.replace("/", "_"), data=rows)
            node.attrs.update(NAME=name.replace("/", "_"), DETECTOR=item.detector,
                              WAVELENGTH_UNIT="micron")

Check the names against your table. The legacy reader turns ``/`` and ``:`` into
``_``, ``WISE`` into ``WISE_RSR`` and ``Spitzer`` into ``SPITZER`` before it looks a
filter up, and it **drops a filter it does not find with only a log message**:
``STROMGREN_b`` against a library's ``STROMGREN_B`` is lost that way.

See also
---------

* :doc:`sed_composition` — the two-instrument groundwork this page builds
  on: the five nouns, the negotiated grid, and the label-collision lesson.
* :doc:`m2_misspecification` — the flagship misspecification study the same
  flexible likelihood underlies, at three data sizes and on all three
  backends.
* :mod:`ampere.spectroscopy` — the front door's API page, and
  :func:`~ampere.spectroscopy.read_jwst`'s full statement of what it reads,
  masks and refuses, :func:`~ampere.spectroscopy.read_cassis`'s and
  :func:`~ampere.spectroscopy.from_specutils`'s.
* :mod:`ampere.photometry` — the same for photometry: the reader, the filter
  library and every filter source in full.
* :doc:`line_fluxes` — the same model compared with a table of integrated
  emission-line fluxes instead of a spectrum.
* :doc:`astrometry` — another worked example of
  :class:`~ampere.core.GaussianProcessNoise` against an injected systematic,
  on a very different kind of axis (time, not wavelength).
