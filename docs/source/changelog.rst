Changelog
=========

This page is maintained by hand, one section per release. It says what you
can do with each release, not which pull requests made it.

Unreleased
----------

* **One call covers a joint fit of visibilities and real data.**
  ``add_residuals``, ``add_posterior_predictive``, ``add_predictions`` and
  ``gp_localisation`` now apply ``component=`` to the complex datasets and store
  the real ones beside them, and the plots and diagnostics read both under the
  same ``component=`` once you name the datasets with ``datasets=``. Results over
  one kind of data are unchanged.
* **Derived results work on images.** A masked pixel no longer makes an image
  impossible to evaluate (``log_likelihood`` raised a schema error), and
  ``add_residuals``, ``add_posterior_predictive``, ``gp_localisation`` and
  ``add_pointwise_log_likelihood`` now store their values on the image's own
  two axes (the first three raised, and the last stored a flat row without
  coordinates). The one-dimensional plots and diagnostics still do not draw an
  image, and now say how to draw one from the stored group. A pointwise group
  written for an image before this change is flat: it still loads, but
  ``arviz.compare`` cannot set it beside one written after it until
  ``add_pointwise_log_likelihood`` is re-run on the old tree.
* **``read_uvtable`` and CASA's padded exports.** ``exportuvfits(padwithflags=True)``
  writes some rows twice, the first time at the wrong ``(u, v)``; in a file read as
  CASA's the first of the two is now masked, with a warning. Where the values cannot
  show whether a row is the copy (a noiseless or constant-valued file) the file is
  refused, and ``padding_copy="keep"`` or ``"mask"`` decides. An unconfirmed ``.npz``
  wavelength beyond 0.1 m, ``Re``/``Im`` that disagree with ``V``, a ``flag`` or ``mask``
  array that would have masked data, and a header line of bare units that differs
  from the units applied are now warned about instead of passed over silently.
* **Two real binaries, fitted from the telescope's files.** ``examples/vlti_binary``
  reads the VLTI/PIONIER files of KW Hya and NN Del with ``read_oifits``, fits them
  on every backend, and finds each companion within 0.02 mas of where Gallenne et
  al. (2019) published it. KW Hya's two files disagree, and one of them alone would
  not pass; see :doc:`interferometry`.
* **A run records its joint noise groups.** ``ampere_joint_noise`` names each
  group's members, kernel, solver, whether the solver is exact, and its
  settings, so an evidence computed with an approximate solver in a group is
  now marked and warned about, as a dataset's is; a run written before this
  draws a warning that its group's solver was never recorded. A group's solver
  whose settings have no JSON form is now refused, as a dataset's already was.
  **Known issue, not yet fixed:** what is inside a group (kernel, solver,
  coupling, members) is in no hash, so the trained-artefact cache cannot tell
  two problems apart that differ only there; see the warning under *Caching a
  trained posterior* on the SBI page.
* **A problem with another group is no longer taken for the run's.** The
  predictive check, the evidence and derived-group functions and
  ``append_training_set`` compare the recorded group and refuse a difference.
  The hashes still do not see inside a group: its kernel (a sum against a
  product included), coupling class, solver, settings, member datasets and
  channel order move neither ``ampere_problem_hash`` nor the trained-artefact
  cache key, so the cache can still serve a network trained under another.
* **Spectra in any format specutils reads.**
  :func:`~ampere.spectroscopy.from_specutils` turns a specutils ``Spectrum`` (or
  ``Spectrum1D``) into ampere's, the axis in micron and the mask and uncertainty
  carried, behind the new ``specutils`` extra. See
  :ref:`photometry-spectra-specutils`.
* **Corrected: a wrong covariance in 1.0.0b1 and 1.0.0b2.** It is that of
  ``optimise(method="map")`` with ``QuasisepGP``. On torch the Hessian lacked
  every second-derivative term through the solver, silently and at every
  signal-to-noise ratio: the covariance was refused as "a saddle" where there was
  none, or could be returned wrong. On jax, with ``QuasisepGP`` as it comes on a
  CPU, the call raised ``NotImplementedError`` after the fit. Discard any such covariance, and
  an ensemble start drawn from it. The modes were right, and values and gradients
  are unchanged, so fits with NUTS or an ensemble sampler, and VI with any guide
  but ``"laplace"``, are unaffected. The covariance now comes from differences of
  the gradient, with one :class:`~ampere.inference.HessianFallbackWarning` per fit
  that says how well they agree, and the result's ``message`` records it
  (:doc:`optimisers`). A second derivative through the torch solver now
  raises an error naming it, so ``VIEngine(guide="laplace")`` and
  ``optimise(method="vi")``, which had the same fault, refuse ``QuasisepGP`` on
  torch; on jax, where they raised already, the error now names the solver and
  the alternatives.
* **Four examples' numbers moved.** ``examples/sed_composition``,
  ``examples/linear_sed``, ``examples/portable_model`` (and so the quickstart
  and portable-model notebooks) and ``examples/photometry_spectra`` computed
  some far-infrared bands from only part of the filter, because their grids
  ended inside it. The grids now reach far enough that every filter keeps at
  least 99 per cent of its response, the synthetic data are regenerated with the
  same seeds, and posteriors quoted for these examples are re-derived.
  ``linear_sed`` therefore no longer uses the legacy script's grid. In
  ``sed_composition`` and ``linear_sed`` most of the change is not the grid's,
  whose own effect there is below sampling noise: the quoted figures predated the
  default start that 1.0.0b2 introduced for ``EmceeEngine`` (the optimiser's
  mode instead of prior draws), and in the old ``sed_composition`` run five of
  the sixteen walkers were stuck, which inflated its quoted widths. At its
  unchanged budget ``linear_sed`` now quotes intervals narrower than the
  converged ones; its docstring says by how much.
* **The plots' series can be told apart with a colour-vision deficiency.** They
  take colours based on the Okabe and Ito set and, outside the trace panel, a
  line style each: thirty distinct pairs. Pass ``color=`` or ``linestyle=`` to
  override; in ``plot_coverage`` and ``plot_anomaly_score`` a ``color=`` given
  without ``linestyle=`` no longer implies a solid line.
* **The PHOENIX example's emulator was retrained and its flux constant
  corrected.** ``examples/phoenix_star`` and ``examples/star_disc`` now give
  :math:`F_\nu` ten times fainter than before (the old conversion constant was
  wrong) and a spectral shape that keeps its temperature dependence between
  log g nodes: a behaviour change for anyone comparing numbers from these
  examples.
* **The star-disc example fits its Spitzer spectra more nearly as legacy does, and
  on torch and jax.** Each IRS half of ``examples/star_disc`` has legacy's calibration
  prior (about 2.3 per cent, where it was 4.3 times wider) and a Gaussian process
  of its own, and ``--engine nuts`` samples it. The recorded fits of this example
  and of ``examples/phoenix_star`` were run again with the present emulator and
  data; the scripts that made them (``recorded_runs.py``) come with the examples.
* **The legacy page records three known defects:** the kernel truncation of
  ``ampere.data.Spectrum``, the flux constant of ``QuickSEDModel`` (which
  also revises the factor between legacy and twin luminosities to
  :math:`4\pi/10`) and a luminosity applied twice in ``examples/star_disc.py``;
  see :doc:`legacy`.
* **Your own routine in a native problem.** ``ForeignModel`` and
  ``ForeignFunction``, on torch and jax, put a numpy, C or Fortran routine
  inside a model that NUTS and VI can fit, given a ``jacobian=``: your own, or
  ``"finite-difference"`` with an explicit ``step=``. A step too small to
  measure anything is not passed over: one that rounding removes, or whose
  difference is not finite, stops the run with an error naming the parameter,
  and one that leaves the routine's output bit-identical (float32 internals, a
  table) warns. See :doc:`advanced`.
* **It is found wherever you hold it.** A ``ForeignFunction`` on an instrument
  step, on a noise model or in a helper object is recorded with the run and
  enters the hashes a cached artefact is keyed on, and one with no ``jacobian=``
  makes NUTS and VI refuse the problem before they start, naming it. Where all
  its arguments are held fixed, say ``fixed_arguments=True`` (a
  ``ForeignModel`` works it out, on its own or as a part of another model); a call
  that breaks the promise stops the run, one that cannot be checked (from a helper
  you compiled yourself, from a function whose trace jax keeps, or from another
  thread) is refused before it starts, and a
  grid that keeps changing warns. ``VIEngine`` and ``BlackjaxEngine`` now check a
  ``density=`` of yours at the reference values, as ``NUTSEngine`` did.
  Setting ``DIFFERENTIABLE = True`` by hand no longer does. A place that AMPERE
  could not look into is named in a warning when the problem is composed.
* **Better slopes for your own routine.** A finite difference on a
  ``ForeignModel`` now stays inside the parameter's prior, so a table valid
  only there no longer stops a NUTS run at its edge.
  ``jacobian="central-difference"`` and :class:`~ampere.core.RelativeStep` are
  new options, and :func:`~ampere.core.check_jacobian` says, before a fit,
  whether a step or a Jacobian of yours can be trusted. A slope that you know to
  be approximate, such as a fitted one, is declared
  ``approximate_jacobian=True``: NUTS corrects for it, and VI,
  ``optimise(method="map")`` and ``BlackjaxEngine``, which cannot, warn
  (:class:`~ampere.inference.ApproximateJacobianWarning`). ``optimise`` also
  says when a foreign function forced its covariance onto finite differences
  (:class:`~ampere.inference.HessianFallbackWarning`). Using any of the new
  options on an existing function changes the problem's hash, so what was cached
  for it is computed again. See :doc:`advanced`.
* **Your own routine's calls side by side.** ``executor=`` on ``ForeignModel`` and
  ``ForeignFunction`` makes the calls of a finite difference, and the parameter
  sets of a batched density, on a pool of processes or threads, with the same
  numbers to the last bit (under jax, on POSIX). It is off by default, and a run
  records the executor's class, which is in no hash. **A Fortran or C routine that is
  not thread-safe gives wrong numbers and no error under threads**, so use
  :class:`~ampere.core.ProcessExecutor` unless you know that yours is. A worker
  that dies or runs out of time stops the run
  (:class:`~ampere.core.ForeignCallLostError`). See :doc:`advanced`.
* **Photometry has a front door,** ``ampere.photometry``.
  :func:`~ampere.photometry.read_photometry` reads a table of fluxes (CSV,
  VOTable or astropy ``Table``), or VizieR's photometry for a target, into a
  dataset, upper limits included. See :ref:`photometry-spectra-reader`.
* **Filters by name, from anywhere.** A
  :class:`~ampere.photometry.FilterLibrary` fetches curves from the SVO Filter
  Profile Service and caches them, and holds your own curves, top-hats, sets of
  spectral windows and the ALMA bands beside them; it can be built from a list,
  imported from a pyphot ``.hd5`` file, and saved to share. A filter that the
  model's wavelength grid cuts off now draws a warning. See
  :ref:`photometry-spectra-filters`.
* **``ampere_allfilters.hd5`` will leave the package** at 1.0.0 or its first
  release candidate. Filter names found only there (``2MASS_J``) still work and
  now warn, naming the way to keep them. An unknown filter name is refused with
  its near matches (``ampere.photometry.UnknownFilterError``, still a
  ``KeyError``).
* **A band's pivot wavelength follows its detector.** ``SyntheticPhotometry``
  built from arrays without ``pivots=`` used the photon counter's formula for
  every filter; an energy detector now gets its own, the pivot
  :meth:`~ampere.backends.reference.SyntheticPhotometry.from_library` gives, on
  every backend. The top-hats of ``examples/star_disc`` move with it: ALMA band 6
  from 1252.41 to 1244.84 micron, ATCA 9 mm from 8912.16 to 8873.58, LABOCA from
  872.03 to 869.78. Predicted fluxes are unchanged: the pivot is where a point is
  labelled and plotted.
* **A missing dependency can name its own install command.**
  :class:`~ampere.core.OptionalDependencyError` takes an optional
  ``install_command=``, kept as an attribute, in place of
  ``pip install <package>``; no existing message changes. Its ``args`` are
  now the constructor's arguments rather than the message, and the exception
  survives pickling and copying.
* **The at-a-bound check measures a logarithmic box in its logarithm.**
  :func:`~ampere.inference.saturated_bounds` no longer reports a well-measured
  value low in a positive box spanning a decade or more (a ``loguniform``
  scale) as sitting at its bound, so ``optimise`` warns less and the ensemble
  engines keep the optimiser's start there. At the upper end of such a box the
  flagged zone is wider than before.
* **The model's prediction can be stored per draw.**
  :func:`~ampere.results.add_predictions` writes the derived group
  ``predictions`` (noise-free, per dataset and, with ``channels=True``, per
  model channel on the model's grid), and
  :func:`~ampere.results.plot_posterior_predictive` draws it when present.
* **A posterior predictive check in observation space.**
  :func:`~ampere.results.predictive_check` compares the observation's
  discrepancy with that of replicates at each posterior draw, for any engine's
  run, and returns a p-value and an ``ok`` or ``overdispersed`` verdict per
  dataset and in total, with the excess of the observed discrepancy's mean over
  its minimum as a number to compare with the count of free parameters (a
  posterior far too wide in one parameter usually passes the p-value); it writes them into the ``calibration`` group, and
  :func:`~ampere.results.plot_predictive_check` draws them. Calibrating a run
  no longer drops a predictive check already stored in that group.
  :meth:`~ampere.inference.SBIEngine.calibrate` runs the check on the run given
  by ``attach_to`` unless ``predictive=False``.
* **The predictive check says what its excess should be.**
  :class:`~ampere.results.PredictiveCheck` gains ``excess_expected``, what an exact
  Gaussian posterior under a flat prior averages with your numbers of parameters and
  draws, and
  ``excess_tail``, the fraction of such posteriors whose excess is at least yours.
  Neither is a verdict: a narrow prior, free noise parameters (a Gaussian process's
  included) or a non-Gaussian posterior can make the tail small too, and :doc:`sbi`
  gives the measured rates. ``excess_note`` names what is known to spoil the
  comparison, and what makes it inapplicable: a latent Gaussian process or a
  population.
* **Models can be compared across runs of the same data.**
  :func:`~ampere.results.evidence_table` gives evidences, Bayes factors and model
  probabilities with their errors; :func:`~ampere.results.bridge_evidence`
  estimates the evidence of an emcee, zeus or NUTS run from its stored draws;
  :func:`~ampere.results.savage_dickey` tests a parameter fixed at a value from the
  wider model's run alone; and :func:`~ampere.results.average_predictives`
  averages predictions over the models. The new page :doc:`compare` says when to
  trust each.
* **A recipe for the learnt harmonic mean,** for those who install the third-party
  package ``harmonic`` themselves: :ref:`compare-learnt-harmonic` gives the code,
  the package's non-commercial licence condition, what it measured against known
  evidences beside the bridge, and when to prefer which. The recipe warns when the chains
  have not converged. ampere does not depend on the package.
* **"Is this component needed?" from one run.**
  :func:`~ampere.results.savage_dickey` now takes a value on the edge of its
  prior, such as an amplitude of zero under a half-normal, where it used to refuse.
  It refuses a prior whose density at the edge is zero or unbounded. A bounded
  parameter given a bijection that is finite at the edge (``Identity``) was not
  refused before: it got an answer about 0.8 too low in ln BF, with a warning, and is
  now right. It remains a check on the two evidences; see
  :ref:`compare-savage-dickey-edge`.

* **A covariance you already have.** ``FixedCovarianceNoise(matrix)`` takes a
  given covariance over a dataset's samples, full or block-diagonal, as its
  noise model on every backend, alone or added to a ``GaussianProcessNoise``
  with ``+``. ``family="student_t", n_realisations=N`` is for a covariance
  estimated from a finite sample. See :doc:`sed_composition`.
* **A covariance with a unit on data without one is refused by name.**
  ``FixedCovarianceNoise(matrix * u.Jy**2)`` on a container whose values have no
  unit raised a bare ``TypeError``; it is now a ``LikelihoodError`` that names both
  sides and says to give the values their unit or the matrix as plain numbers.
* **An estimated covariance beside other noise is now exact, and fits that used it
  change.** ``FixedCovarianceNoise(matrix, family="student_t", n_realisations=N)``
  can be added to a ``GaussianProcessNoise`` with ``+``, and beside the container's
  uncertainties it no longer uses a moment-matched approximation: both are the
  exact marginal likelihood, integrated numerically. Results of a run with
  uncertainties *and* an estimated covariance move. Its log-likelihood changes by
  under 0.6 for three samples and by up to several units for hundreds (7.4 was
  the largest of 4320 cases, 48.5 in an independent check); a fitted model
  amplitude moved by up to 0.3 of its uncertainty. Evidences from such runs
  should be recomputed. Such an evaluation costs 3 to 20 times what it did on torch
  and jax, and 20 to 50 times on the numpy path, still 0.1 to 2 ms. A covariance with nothing beside it is
  unchanged. More than ``p + 4`` realisations are no longer required, only more than
  ``p``. ``quadrature_tolerance`` sets how far the integral may move the
  log-likelihood, in nats; ``quadrature_step`` sets its spacing directly, instead. What
  was resolved is in the noise model's ``repr``, in its ``quadrature_spacing``,
  ``quadrature_nodes`` and ``quadrature_bound``, and in the log. See
  :ref:`estimated-covariance`.
* **Spitzer IRS spectra from CASSIS.**
  :func:`~ampere.spectroscopy.read_cassis` reads a low-resolution
  ``cassis_yaaar_*.fits`` file into a ``Spectrum``, stitched or one module or
  order at a time; see :ref:`photometry-spectra-cassis`. By default it masks on
  ``status``, ``flag2`` and ``flag3``; ``flag1``, which marks a sample the
  pipeline corrected, is kept. ``examples/star_disc``
  now fits HD 105's IRS spectrum by default (``--no-irs`` leaves it out), so
  its default fit differs from before.
* **Radio and millimetre visibilities from uv tables and UVFITS.**
  :func:`~ampere.interferometry.read_uvtable` reads the ``.npz`` and text tables
  that ``frank`` and ``galario`` use, and UVFITS, into a ``VisibilitySet``. The files
  CASA's ``exportuvfits`` writes are read natively, their opposite phase sign
  included; for any other file ``convention=`` states the sign, and leaving it out
  warns. Units of ``u`` and ``v`` that the file does not state are asked for, never
  guessed. See :doc:`interferometry`.
* **A second reduced-rank Gaussian-process solver on every backend.**
  ``EquispacedFourierGP``, until now a numpy prototype, runs on torch and jax with
  gradients and batches, on a CPU or an accelerator. It approximates the same
  kernels as ``HilbertSpaceGP`` without storing a basis function per sample, so it
  reaches larger images; :doc:`solvers` says which solver suits which data, and on
  what device. From 10 000 points up it sums over the data with a non-uniform FFT,
  for the likelihood, the conditional mean and variance, the leave-one-out terms and
  latent draws alike: a likelihood with its gradient is 1.6 to 6 times faster on a CPU.
  A batch of parameter vectors on one axis is better served by
  ``assembly="direct"``, as :doc:`solvers` explains.
  Each transform uses one CPU thread; ``nufft_threads=``, or the environment variable
  ``AMPERE_NUFFT_THREADS``, asks for more.
  On jax, its gradient and Hessian were wrong, with no error, for data with a
  signal-to-noise ratio of about 10 000 or more; anyone who fitted such data with the
  development version should fit it again. The value was not affected.
  This makes ``finufft`` a dependency of the base install, and ``jax-finufft`` one of
  the ``jax`` extra except on Windows.

1.0.0b2 — the second beta
-------------------------

*Released from the* ``v1.0.0b2`` *tag on 2026-10-15.*

What this release is
~~~~~~~~~~~~~~~~~~~~

The second beta of the same v2 line: everything the ``1.0.0b1`` section below
describes still holds, except where a bullet here says otherwise, and nothing
has been removed. It adds what the first beta listed as planned and what
using it showed was missing, in five themes: derived parameters and
populations over a dataset's own nuisance parameters, measured on the
misspecification study's pattern; two file readers (OIFITS and JWST spectra)
and emission-line fluxes as an observable; the jax quasiseparable solver on an
accelerator, a bound-aware scipy optimiser, and ensemble engines that start
from the optimiser's mode and say when a run has not converged; a
blackbody's ``scale`` as a flux in Jy (a **behaviour change** for a fit
written against the old one) and one model written once for three backends;
and pages on reading the diagnostics, a spectroscopist's walkthrough and
accessibility. It lifts three of the first beta's known limitations — the two
design items planned for after it (``Derived`` and the per-dataset
population), the absence of any file reader, and the jax quasiseparable
solver's restriction to the CPU; the list at the end of this section says
what stands.

Installing it is unchanged: ``pip install ampere-astro`` installs the newest
beta while there is no final release (``pip install --pre ampere-astro`` once
there is), with the same extras as before — ``pip install
"ampere-astro[jax]"`` and so on. Python 3.12 to 3.14. See :doc:`install`.

Hierarchy and derived parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **Derived parameters.** ``Parameter(name, Derived("mu + sigma * z"))``
  declares a parameter computed from others — no sampler dimension, no prior
  term, handed to the model like any other value and stored in the
  ``posterior`` beside the sampled ones on every engine (named in the run's
  ``ampere_derived`` attribute; provenance schema 10). It makes the
  non-centred population declarable (a member no model declares is internal
  to the population, see :doc:`population`) and gives
  :func:`~ampere.core.shrinkage_horseshoe` Piironen & Vehtari's slab as
  ``tail="slab"``. A population member must now be declared by every
  component it is routed to; one that is not is refused when the problem is
  composed, rather than failing at the first model evaluation.
* **A population over each dataset's own nuisance parameters.** A
  :class:`~ampere.core.Population`'s ``over`` entries may now be a path
  inside a dataset — ``"d0.likelihood"`` for the flexible likelihood's GP
  amplitude, ``"d0.instrument.calibrate"`` for one calibration step — so a
  per-dataset nuisance is drawn from one shared prior with a fitted spread,
  and ``DatasetCollection.plate(..., within="likelihood")`` writes those
  entries from the dataset labels. An emitted run's plate dimension is
  labelled by the dataset labels, and the declaration is recorded in the
  run's provenance as ``ampere_populations`` (provenance schema 12). A
  dataset named in ``over`` without a path is still refused, now with this
  form as the remedy. See :doc:`population`.
* **Tie, independent or population, measured.** ``examples/m2_populations``
  runs milestone M2's pattern over eight spectra — the sharp line injected in
  three, one clean member at five times the noise — with the GP amplitudes
  declared independent, tied, or as the non-centred population over
  ``d*.likelihood``, and ``tests/m2/test_populations.py`` pins what it
  finds: the population keeps the deviated spectra honest and localised,
  recovers the amplitudes' spread, narrows the poorly constrained member's
  amplitude without shrinking the deviated ones, and is calibrated under
  SBC. :doc:`population` says which declaration to use when, with the
  measured table.

Readers and observables
~~~~~~~~~~~~~~~~~~~~~~~

* **Read OIFITS files.** :func:`ampere.interferometry.read_oifits` turns an
  OIFITS file's squared visibilities, closure phases and complex visibilities
  into the interferometric containers, ready for a fit, and the new
  :mod:`ampere.interferometry` is the one place to import interferometry
  from; :class:`~ampere.backends.reference.SquaredAmplitude` fits squared
  visibilities as they were measured. See :doc:`interferometry` §10.
* **Read JWST spectra.** :func:`ampere.spectroscopy.read_jwst` turns a JWST
  pipeline ``x1d`` or ``c1d`` product into a :class:`~ampere.core.Spectrum` —
  the axis in micron, the flux in the file's own unit, the pipeline's
  ``DO_NOT_USE`` bit as the mask, the instrument, exposure and pipeline
  version in ``meta`` — and refuses a file holding several spectra unless
  ``source=`` or ``extension=`` says which. The new :mod:`ampere.spectroscopy`
  is the one place to import spectra, photometry and their instrument steps
  from. See :ref:`photometry-spectra-jwst`.
* **Fit a table of emission-line fluxes.** :class:`~ampere.core.LineFluxes`
  holds one integrated flux per transition (a label, a rest wavelength, a
  flux in W m⁻² — a table in erg s⁻¹ cm⁻² converts with ``.to_unit``), and
  ``LineIntegration`` (reference, torch and jax) integrates a model spectrum
  in Jy over a window around each line, in km/s or µm, optionally subtracting
  a linear continuum through the window's edges, so a model is compared with
  a line list rather than a spectrum. An observed table aligns with the
  chain's lines by transition label in any order, as photometry aligns by
  filter name, and the flexible likelihood's kernel runs over rest
  wavelength, where a misspecified excitation ladder shows as a correlated
  residual. See :doc:`line_fluxes`.
* **Interferometry housekeeping (W7.4).** (1)
  ``SquaredAmplitude(normalisation="model")`` divides each ``|V|**2`` by the
  model's own zero-spacing value, for a model whose total flux is free; it
  asks the Fourier step for each sample's ``(0, 0)`` twin (twice the DFT's
  samples), on all three backends, refuses by name on the analytic route, and
  leaves the buffer form the default. (2)
  ``FourierSample.from_observed`` emits the observed container's own spectral
  unit, so a container in nanometres no longer fails alignment at composition.
  (3) The conformance protocol's ``InterferometryPieces`` gains
  ``squared_amplitude`` and the native-piece check reads its names from the
  protocol. (4) A conformance row fits the shipped ``Binary`` to the 2008
  contest file and recovers the published geometry; Appendix D's odd optimum
  was ``position_angle`` entered in degrees where the model takes radians, and
  :doc:`interferometry` now says so beside the DFT sign.

Solvers and inference
~~~~~~~~~~~~~~~~~~~~~

* **The jax quasiseparable solver runs on an accelerator.**
  :class:`ampere.backends.jax.QuasisepGP` gains ``provider=`` — ``"auto"``
  (the default), ``"celerite2"`` or ``"scan"`` — and a second implementation
  of its O(N) recursions, written in jax itself as ``lax.scan``, which runs on
  any device and, unlike celerite2's compiled kernels, can be batched with
  ``vmap`` (``QuasisepGP(provider="scan").BATCHABLE`` is true, so
  ``log_prob_unconstrained_batched`` works on a quasiseparable problem). The
  default chooses by the device you ask for: celerite2 on the CPU, where it is
  six to nine times faster, and the scan anywhere else, so
  ``QuasisepGP(device="cuda")`` now fits instead of refusing. The run's
  provenance records which one computed the numbers (``library`` and
  ``provider`` in the solver's configuration); the answers agree to rounding.
* **The scipy optimiser no longer stops at a corner of the prior box.**
  ``optimise(method="scipy")`` now moves a parameter with a box or half-line
  prior in its own normalised value, kept inside the box, rather than
  through a saturating sigmoid. On the NGC6302 twin's sixteen
  parameters this takes the MAP from eleven coordinates at a bound to one.
  :func:`ampere.inference.saturated_bounds` names a converged parameter
  that still sits at a bound, and the route warns with
  :class:`~ampere.inference.BoundSaturationWarning`. The
  :class:`~ampere.results.Optimum` records the coordinates its minimiser
  moved in (``coordinates``). :func:`~ampere.inference.warm_start_gp`
  accepts a GP hyperparameter that a tie has renamed. See
  :doc:`optimisers`.
* **emcee and zeus start from the optimiser's mode, and say when a run has
  not converged.** ``run()`` with no ``initial=`` now runs
  ``optimise(problem, method="scipy", starts=1)`` and starts the walkers
  in a ball at its mode; ``initial="prior"`` restores the former prior
  start exactly. A problem the optimiser cannot start at all falls back to
  the prior with a :class:`~ampere.inference.DefaultStartWarning` (an
  optimum on a prior bound did too, until the mixed start two bullets
  below). The run records ``ampere_start_kind`` (provenance schema 11).
  :func:`ampere.results.check_convergence` gives a verdict on R-hat and
  bulk ESS with a remedy in words, and ``emit`` and
  :func:`~ampere.results.summary` warn with it when a chain-based run
  fails; VI and SBI runs are never warned. An ensemble given sixteen or
  more free parameters warns once, naming NUTS. See :doc:`faqs`.
* **A bound-pinned mode starts mixed, and the verdict's R-hat threshold is
  1.1.** A half-normal GP amplitude's mode sits on its floor at zero whenever
  the model fits, so every flexible-likelihood fit of a good model used to warn
  with a :class:`~ampere.inference.DefaultStartWarning` and start from the
  prior. The ensembles' default start is now **mixed** in that case: the ball
  at the optimiser's mode on the other coordinates and, on each pinned one,
  every walker's own prior draw, silently, recorded as
  ``ampere_start_kind = "mixed"`` with the coordinates in
  ``ampere_start_fallback``; only a problem the optimiser cannot start at all
  still falls back to the whole prior with the warning. The default R-hat of
  :func:`~ampere.results.check_convergence`, and so of the ``ResultsWarning``
  from ``emit`` and ``summary``, is 1.1, the ensemble convention (1.05 was
  stricter than a well-run ensemble reaches at a modest budget).

Models and conventions
~~~~~~~~~~~~~~~~~~~~~~

* **Behaviour change: a blackbody's ``scale`` is a flux in Jy, and a
  catalogue's own wavelengths are accepted.** On
  :class:`~ampere.backends.reference.ModifiedBlackBody` and
  :class:`~ampere.backends.reference.BlackBody` (and their torch and jax
  twins) ``scale`` is now the flux density in Jy at ``reference_wavelength``
  — the Planck function divided by its own value there — rather than a
  multiplier of the Planck radiance in Jy/sr, so ``scale=1`` is 1 Jy, not
  10¹⁵; ``BlackBody`` gains ``reference_wavelength`` (default 250 µm, its
  sibling's). The old form is ``solid_angle=`` (steradian, in place of
  ``scale=``), and the parameter's unit in ``to_spec`` and the provenance
  (``Jy`` or ``sr``) says which a run used. A fit written against the old
  ``scale`` needs ``scale=`` renamed ``solid_angle=``, or its prior's bounds
  multiplied by :math:`B_\nu(T, \lambda_{\rm ref})` at a representative
  temperature, as the two shipped SED examples now do. ``PhotometricPoints``
  now align with a prediction by filter name: a catalogue built on its own pivot wavelengths,
  in its own order, is accepted, and the instrument chain's wavelengths are
  adopted. Also: :func:`~ampere.results.add_posterior_predictive`,
  :func:`~ampere.results.add_residuals` and
  :func:`~ampere.results.gp_localisation` keep at most
  :data:`~ampere.results.MAX_DERIVED_DRAWS` (200) draws by default
  (``thin=1`` for every draw); :meth:`ampere.core.FittingProblem.predict`
  gives the model curve at a point in one call; the localisation plot's
  caveat no longer overdraws the axis label, and a corner plot no longer
  logs "too few points to create valid contours".
* **Writing a model once for three backends.** :class:`ampere.core.ArrayOps`
  is widened from a kernel's namespace to a model's (``asarray``,
  ``asindex``, ``to_numpy``, ``where``, ``interp``, ``cumsum``,
  ``trapezoid``, ``power``, ``clip``, ``log10``, ``sum``), with
  :class:`~ampere.backends.jax.JaxOps` and
  :class:`~ampere.backends.torch.TorchOps` now public.
  :class:`ampere.core.PortableModel` is a base whose one method ``_flux`` is
  written against it; ``ampere.backends.jax.PortableModel`` and
  ``ampere.backends.torch.PortableModel`` make a native twin one line. The
  new guide :doc:`notebooks/portable_model` rewrites the quickstart's model
  on it and fits it with emcee on numpy and NUTS on jax.
* **The star-disc twin fits HD 105's two upper limits.** The CSV's SPIRE
  500 micron and LABOCA 870 micron non-detections, which the legacy never
  used, are declared with ``Censoring.upper_limits`` on the twin's
  photometry (twenty-one points, ``build_problem(limits=True)`` by default;
  ``limits=False`` is the nineteen of before). :doc:`photometry_spectra`
  gains the worked censoring example.

Documentation
~~~~~~~~~~~~~

* **Reading the diagnostics.** A new page, :doc:`reading_the_diagnostics`,
  says what the residual, GP-localisation, posterior-predictive and
  anomaly-score plots show and what they do not, opening with a power law
  fitted to an IRS spectrum (the GP carrying the silicate emission), and
  closing with how to choose a kernel's priors against the model's own
  scales. Its figures are the first to be built with the documentation, by
  matplotlib's plot directive from ``docs/source/plots/``, at a reduced
  budget.
* **A spectroscopist's walkthrough on a real spectrum.** The
  :doc:`NGC 6302 notebook <notebooks/ngc6302>` expands the Kemper et al. twin
  into a tutorial that reads the *ISO* data by hand, declares the two-shell
  dust model species by species, fits it with independent noise and with a GP
  from the published solution, reads the convergence verdict and every
  diagnostic of :doc:`reading_the_diagnostics`, and ends on the dust-mass table
  and the second posterior mode the twin's record found.
* **An accessibility statement for the documentation.** The new page
  :doc:`accessibility` records what was checked (WCAG 2.1 AA contrast,
  keyboard order, figure alt text), what fails and how to report a problem.
  The footer and several syntax colours were darkened to pass, the page
  language is declared, and a figure without ``:alt:`` text in a
  reStructuredText page is now a build warning.
* **Install from PyPI throughout the documentation.** The overview, the SBI
  guide and the torch and jax backend pages say ``pip install
  ampere-astro[...]`` rather than an install from a clone; the development
  install stays on :doc:`install`.
* **Migrating note: the legacy star scripts are** :math:`4\pi` **too faint.**
  :doc:`migrating` now says that the legacy ``phoenixstar.py`` and
  ``star_disc.py``/``QuickSED`` divide by :math:`4\pi d^2` twice; the twins
  use the correct law.

For developers
~~~~~~~~~~~~~~

* **For developers.** A ``heavy`` pytest marker keeps the optimiser rows that
  need a 40-second emcee run out of ``pixi run test-fast``; ``test-all`` and CI
  still run them. ``SyntheticPhotometry.from_library`` no longer depends on a
  legacy module.
* **Training sets keep long failure messages and extra-coordinate dtypes.**
  Appending a batch whose failure message (or context record) is longer than
  any in the file no longer truncates it on write: every string variable of a
  training set is stored variable-length. Integer and boolean extra
  coordinates are covered by a test through write, append and read-back.

Known limitations at 1.0.0b2
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **No pre-fit diagnostics module.** ``ampere.diagnostics`` (RHMF screening
  of a dataset before fitting) has not landed: the exploratory trial did not
  meet the maturity gate set for it. Post-fit residual diagnostics are in
  :mod:`ampere.results`. Re-checked at ``1.0.0b2``: the upstream gate is still
  unmet.
* **One level of hierarchy.** A population may range over model parameters
  or over a dataset's own parameters (each spectrum's GP amplitude drawn from
  one shared prior), and a ``Derived`` parameter makes its non-centred form
  declarable; but a parameter still carries at most one plate, so a plate
  within a plate (objects within surveys) cannot be declared. See
  :doc:`population`.
* **GPU support is exercised by smoke tests only**, run by hand on a cluster
  at release time, never in continuous integration; the hosted CI is
  CPU-only. Both quasiseparable solvers were CPU-only at ``1.0.0b1`` (that
  release's note that the torch one had no such limit was wrong: it declares
  the CPU as its device and refuses an accelerator by name). At ``1.0.0b2``
  the jax ``QuasisepGP`` runs on an accelerator through its scan provider,
  chosen by the device you ask for, while **the torch quasiseparable solver
  remains CPU-only**; ``DenseGP`` and ``HilbertSpaceGP`` serve an accelerator on both
  backends.
* **Two file readers.** :func:`ampere.interferometry.read_oifits` for OIFITS
  files and :func:`ampere.spectroscopy.read_jwst` for JWST ``x1d`` and ``c1d``
  spectra; every other observation is built from arrays you read yourself.
  Readers for catalogue photometry, generic spectra and uv tables are planned.
* **A population fit needs a native backend in practice.** In the
  populations measurement the reference path's emcee did not converge in
  fifty dimensions where NUTS did, so hierarchical work is run on torch or
  jax — ``pip install "ampere-astro[jax]"`` or ``"[torch]"`` (see
  :doc:`population` and :doc:`install`).
* **The jax scan provider is slower on the CPU.** It is six to nine times
  slower than celerite2 there, so :class:`ampere.backends.jax.QuasisepGP`'s
  default chooses it only off the CPU (see :doc:`solvers`).

1.0.0b1 — the first beta of ampere v2
-------------------------------------

*Released from the* ``v1.0.0b1`` *tag on 2026-10-05.*

What this release is
~~~~~~~~~~~~~~~~~~~~

ampere v2 is a ground-up redesign of the package, and this beta is its first
release and the first ampere on PyPI. The idea is the same as before — fit a
physical model to heterogeneous astronomical data under a likelihood that is
robust to the model being imperfect — but the package around that idea is
new: you *declare* a fit from named parts (parameters with priors, a model,
an instrument, a dataset with its likelihood, an engine) instead of
subclassing a framework, and the same declaration runs unchanged on numpy,
torch or jax. The old code is not gone: it lives in ``ampere.legacy``, still
answers to its old import names, and is kept indefinitely (see
:doc:`legacy`). The two halves do not interoperate; :doc:`migrating` is the
bridge, with every legacy name mapped and the same fit shown side by side.
The final release of this line will be ``1.0.0``.

Installing it: ``pip install ampere-astro`` (the name ``ampere`` on PyPI
belongs to an unrelated package); the import name is still ``ampere``. The
base install is a complete fitting environment — the reference backend, the
flexible likelihood with its exact O(N) solver, the gradient-free engines and
the results tools. Extras add a backend or an engine:
``pip install "ampere-astro[torch]"``, ``"[jax]"``, ``"[sbi]"``,
``"[nautilus]"``, ``"[ultranest]"``, ``"[blackjax]"``, ``"[zeus]"``,
``"[extinction]"`` or ``"[all]"``. Python 3.12 to 3.14. See :doc:`install`.

What you can fit
~~~~~~~~~~~~~~~~

* **Spectra and SEDs**, singly or combined, including photometry and spectra
  in one fit with the calibration uncertainty of each instrument as a
  parameter (:doc:`sed_composition`, :doc:`photometry_spectra`). Synthetic
  photometry comes from a bundled filter library or one of your own.
* **Images**, with PSF convolution and noise correlated across the grid
  (:doc:`image`).
* **Interferometric visibilities and closure phases**, with Fourier sampling
  of an image model, bandwidth and time smearing, a von Mises likelihood for
  the phases and a complex Gaussian process for correlated visibility
  residuals (:doc:`interferometry`).
* **Astrometric time series** (:doc:`astrometry`), and other time series
  through the same container.
* **Several objects at once**: a population fitted hierarchically in one
  joint run, or built afterwards by reweighting archived single-object fits
  (:doc:`population`).
* **Anything with a simulator and no likelihood** — a radiative-transfer code
  behind a Python call, say — by simulation-based inference (below).

Data arrive as plain arrays in containers (:class:`~ampere.core.Spectrum`,
:class:`~ampere.core.Image`, :class:`~ampere.core.VisibilitySet`,
:class:`~ampere.core.TimeSeries`) indexed by their coordinates, with masks
for missing values and no assumption of a regular grid. There are no file
readers yet (see the limitations below).

The flexible likelihood
~~~~~~~~~~~~~~~~~~~~~~~

The reason to use ampere. A Gaussian process over the residuals absorbs the
structure a wrong or incomplete model leaves behind and is marginalised
while the physical parameters are fitted, so the posterior on those
parameters stays honest. On a deliberately misspecified 20 000-point
spectrum, a chi-square fit lands 113 posterior standard deviations from the
truth; the flexible likelihood lands within 0.6 (:doc:`m2_misspecification`;
:doc:`concept` explains why). Attaching it to a dataset is one line —
:class:`~ampere.core.GaussianProcessNoise` in place of
:class:`~ampere.core.IndependentNoise` — and from there:

* **Kernels** (:doc:`kernels`): seven families, sums and products, spectral
  mixtures, a damped oscillator for periodic residuals, a selector for which
  axis of multi-dimensional data a kernel acts on, and a registry for a
  kernel of your own. Non-stationary noise through a warped kernel, and a
  shrinkage prior that switches off noise components a fit does not need.
* **Solvers** (:doc:`solvers`): the default Matérn-3/2 kernel is solved
  exactly in O(N) by the quasiseparable solver, with the dense solver beside
  it; for data too large or too high-dimensional for either there are
  reduced-rank, Vecchia, inducing-point and structured-grid solvers, each
  documented with its error envelope.
* **Joint noise** across several channels, for astrometric and similar data.
* **Other likelihood families** where a Gaussian is wrong: Student-t,
  Cauchy, Poisson, Rice, von Mises and complex Gaussian, all with the same
  noise models.

Models and instruments
~~~~~~~~~~~~~~~~~~~~~~

A model is a class with named parameters and an ``evaluate`` method that
returns a container; written once, it runs on every backend. Priors are any
scipy distribution, with ties, fixed values and conditional priors
(:doc:`arbitrary_priors`, :doc:`conditional_priors`). Any
**astropy.modeling** model, compound models included, becomes an ampere model
with :func:`~ampere.core.from_astropy` (:doc:`astropy`). An **instrument** is
a chain of transformations — resampling, convolution, synthetic photometry,
a calibration scale — applied to the model's prediction before it meets the
data, so one physical model serves several instruments.

Inference and results
~~~~~~~~~~~~~~~~~~~~~

Nine engines share one interface, so changing sampler is changing one name:
:class:`~ampere.inference.EmceeEngine`, :class:`~ampere.inference.ZeusEngine`
and :class:`~ampere.inference.DynestyEngine` on any backend;
:class:`~ampere.inference.NautilusEngine` and
:class:`~ampere.inference.UltranestEngine` for nested sampling with an
evidence; :class:`~ampere.inference.NUTSEngine` and
:class:`~ampere.inference.VIEngine` (mean-field, full-rank, Laplace and
normalising-flow guides) with gradients on torch and jax;
:class:`~ampere.inference.BlackjaxEngine` (MCLMC, Pathfinder) on jax.
:func:`~ampere.inference.optimise` gives a fast point estimate or Laplace
approximation and :func:`~ampere.inference.warm_start_gp` the GP's
hyperparameters in milliseconds; any engine can start from either
(:doc:`optimisers`).

:class:`~ampere.inference.SBIEngine` fits a model with no likelihood by
neural posterior, likelihood or ratio estimation, or truncated marginal
ratio estimation; simulations run in a process pool with timeouts and crash
capture, trained networks are cached and reused, one network can be
amortised over differently-sampled observations, and calibration checks
(simulation-based calibration, TARP, coverage) say whether to trust the
result (:doc:`sbi`, :doc:`wstat_comparison`).

Every run returns an ArviZ ``DataTree``: the posterior, the sample
statistics, the posterior predictive and residuals, and provenance — the
problem's hash, the seed, the library versions — so a result can be saved
(:func:`~ampere.results.to_netcdf`), reloaded, compared and reproduced.
:mod:`ampere.results` plots it: corner, trace, posterior predictive,
residuals, and a view of where the GP absorbed structure the model missed.

What changed in the interface
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If you have code against the old ampere, this is what to expect.

* **The name on PyPI** is ``ampere-astro``; ``import ampere`` is unchanged.
* **The old modules moved**: ``ampere.data``, ``ampere.models``,
  ``ampere.infer``, ``ampere.utils`` and ``ampere.logger`` are now
  ``ampere.legacy.data`` and so on. The old names still import, as aliases
  of the same modules, with no warning and no removal date, so old scripts
  keep running (:doc:`legacy`).
* **A fit is declared, not subclassed.** Where the old code asked for a
  ``Model`` subclass with ``__call__``, ``lnprior`` and ``prior_transform``,
  a ``Spectrum`` data object carrying its own noise parameters, and an
  ``EmceeSearch`` holding both, v2 separates them:

  .. code-block:: python

      model = ASimpleModel(wavelength)                  # parameters and priors declared inside
      observed = Spectrum(wave, flux, uncertainty=uncertainty)
      dataset = Dataset(observed, likelihood=Likelihood(GaussianFamily(), GaussianProcessNoise(...)))
      problem = FittingProblem(model, [dataset], seed=1)
      run = EmceeEngine(problem, walkers=32).run(steps=2000, burn_in=1000)

  Priors attach to named :class:`~ampere.core.Parameter` declarations; the
  noise model is a named choice on the dataset; the engine is bound to the
  problem rather than mixed into the model. The same fit is shown in full,
  old and new, in :doc:`migrating`.
* **Results are a** ``DataTree``, not the sampler's raw chain and a
  ``postProcess`` call; plots are functions in :mod:`ampere.results` that
  take the tree.
* **Filters and photometry** are the reference backend's
  :class:`~ampere.backends.reference.SyntheticPhotometry` over a bundled
  pyphot library; the legacy filter-building helpers are carried unchanged
  under ``ampere.legacy.utils``.
* **Backends are explicit.** The base install is the numpy reference
  backend; torch and jax are extras, chosen when a model or problem is
  built, and a device (a GPU) is asked for by name and never detected.

The complete name-by-name table is :ref:`migrating-every-name`.

Known limitations at the beta
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **No pre-fit diagnostics module.** ``ampere.diagnostics`` (RHMF screening
  of a dataset before fitting) has not landed: the exploratory trial did not
  meet the maturity gate set for it. Post-fit residual diagnostics are in
  :mod:`ampere.results`.
* **One level of hierarchy.** A parameter carries at most one plate, so
  nested populations (objects within surveys) cannot be declared.
* **Two design items are planned for the next phase, not shipped**: a
  population over a dataset's own parameters (each spectrum's GP amplitude
  drawn from one shared prior), and a ``Derived`` parameter node (a parameter
  that is a function of others). Until then, a per-dataset model component
  that owns the nuisance, or a tie, is the workaround.
* **GPU support is exercised by smoke tests only**, run by hand on a cluster
  at release time, never in continuous integration; the hosted CI is
  CPU-only. The first such run, before this release, found and fixed three
  device-placement faults; one limitation it found stands: **the jax
  ``QuasisepGP`` solver is CPU-only**, because celerite2's jax primitives have
  CPU lowerings alone — on an accelerator it refuses by name, and ``DenseGP``
  or ``HilbertSpaceGP`` is the solver to use there. The torch quasiseparable
  solver has no such limit.
* **No file readers yet.** Observations are built from arrays you read
  yourself; an OIFITS reader for interferometric data is planned after the
  beta.

Deprecations
~~~~~~~~~~~~

* ``ampere.core.regularised_horseshoe`` is a deprecated alias of
  :func:`~ampere.core.shrinkage_horseshoe` (same signature, same return
  value). It emits a ``DeprecationWarning`` and will be removed in ``1.0.0``.
