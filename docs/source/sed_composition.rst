Combining a spectrum and photometry
=====================================

Real sources are rarely observed once. A dust-dominated infrared source
might have a spectrograph scan and a handful of catalogue magnitudes, both
telling you about the same physical emission — and ampere's answer is not a
special "SED fitting" mode, but the same five nouns :doc:`overview` already
introduced, composed twice over one model channel. This page is the worked
case: the runnable example is ``examples/sed_composition``, a small package
(:download:`generators.py <../../examples/sed_composition/generators.py>`,
:download:`sed_composition.py <../../examples/sed_composition/sed_composition.py>`,
:download:`__main__.py <../../examples/sed_composition/__main__.py>`) that
fits one :class:`~ampere.backends.reference.ModifiedBlackBody` to a spectrum *and* a
photometric catalogue at once, on the reference backend with
:class:`~ampere.inference.EmceeEngine` or on ``torch``/``jax`` with
:class:`~ampere.inference.NUTSEngine` — the same script, one flag. It is
memo §7.1's worked example (``docs/design/phase4_placement_memo.md``),
expanded into a runnable example and this page (W4.11).

Run it yourself::

    python -m examples.sed_composition                 # reference, emcee, ~1-2 minutes
    python -m examples.sed_composition --backend torch  # NUTS

``tests/examples/test_sed_composition.py`` is this page's own coverage — see
that module's docstring for exactly what it does and does not check.

The physics, briefly
---------------------

The injected source (``examples.sed_composition.generators.TRUTH``) is a
180 K, optically thin dust greybody with emissivity index 1.6 — cool enough
that it has essentially nothing to say in the near infrared and most of its
flux beyond 20 micron, which is realistic for the instrument combination
below (a debris disk or an embedded protostar, not a stellar photosphere).
``scale`` is the flux density in Jy at the model's 250 µm reference
wavelength — 6.749e-3 Jy for this source (since W7.15; it was the solid angle,
1e-15 sr, before) — and the flux the instruments actually see comes out at a
few tenths of a Jy to a few Jy, a sensible size for a catalogued
mid/far-infrared source. The catalogue's five
filters, below, are mid/far-infrared only for exactly this reason — a first
draft of this example included 2MASS J/Ks and found the source at
:math:`10^{-19}` Jy there: harmless for emcee, but the extreme dynamic range
across the dataset made the NUTS variant's warmup pathologically slow, for a
point that constrains nothing. A filter with no real signal is not free
information; it is a numerical liability.

The five nouns, for this case
-------------------------------

**One model.** :class:`~ampere.backends.reference.ModifiedBlackBody` (``ampere.backends.reference``,
or its ``torch``/``jax`` twin), on channel ``"sed"``, given its own fallback
grid at construction. That grid is a starting point only — the next
paragraph is why it never actually gets used once an instrument is bound.

**Two instruments, one channel.** ``"irs"`` — a slit spectrograph:
:class:`~ampere.backends.reference.LSFConvolution` at constant resolving power 100, then
:class:`~ampere.backends.reference.Resample` onto a 120-point observed grid from 5 to 35
micron, then a :class:`~ampere.backends.reference.CalibrationScale` nuisance parameter for
the instrument's own flux calibration. ``"catalogue"`` —
:meth:`~ampere.backends.reference.SyntheticPhotometry.from_library`, five
bundled mid/far-infrared filters (WISE W3/W4, IRAS 60, Spitzer MIPS 70,
Herschel PACS 100) tabulated on a 530-point grid that reaches 130 micron, far
enough that every one of the five keeps at least 99 per cent of its response. Both bind channel ``"sed"``.

**Two datasets**, one per instrument, each with its own
:class:`~ampere.core.Likelihood` — :class:`~ampere.core.GaussianFamily` over
:class:`~ampere.core.IndependentNoise` (the ordinary chi-square; there is no
GP here, so no flexible-likelihood story on this page).
When the data come with a *covariance* rather than error bars,
:class:`~ampere.core.FixedCovarianceNoise` takes its place:
``Likelihood(GaussianFamily(), FixedCovarianceNoise(matrix))``, with the matrix
in the order of the container's rows and no uncertainties on the container
unless there is a further independent error to add. Give the matrix as a
``Quantity`` (``matrix * u.Jy**2``): its unit is then checked, whereas plain
numbers raise a warning and are wrong if the container is later converted with
``to_unit``. A container built with
``from_unsorted`` is refused until the matrix has been sorted with it, as the
class's notes on row order show. An azimuthally averaged
profile (its bins share a beam), a photometric table with a published covariance
(a Gaia or other catalogue solution) and a spectrum rebinned by a resampler that
returns its covariance are all this case. Adding it to a
:class:`~ampere.core.GaussianProcessNoise` with ``+`` keeps the flexible
likelihood as well, and a covariance *estimated* from a finite number of
realisations says so with ``family="student_t", n_realisations=N``, which widens
the likelihood accordingly (with few realisations *and* uncertainties on the
container, trust it for parameters but not for model comparison).

**One fitting problem.** :class:`~ampere.core.dataset.FittingProblem` binds
the model and the :class:`~ampere.core.DatasetCollection`, and does
everything below in its constructor: negotiates the channel's requirements,
compiles the model onto the union grid, merges the parameters, validates.

Why synthetic data needs the negotiated grid
----------------------------------------------

There is no reader in v2 (:doc:`migrating`), so an example builds its
"observed" data by hand: evaluate the model at the truth, push the result
through each instrument, add noise. The tempting way to write that —
``model(**truth)`` on the model's own declared grid, then straight into the
photometry step — fails, and it is worth seeing the failure once, because it
is the reason ``examples.sed_composition.generators.synthetic_data``
does something less obvious:

.. code-block:: pycon

    >>> from examples.sed_composition import generators, sed_composition as example
    >>> model = example.build_model("reference")
    >>> _, camera = example.build_instruments("reference")
    >>> raw_result = model(**generators.TRUTH)           # the model's own grid
    >>> camera(raw_result)
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.SchemaError: axis 'spectral_axis' has no coordinate
    within COORDINATE_RTOL (1e-12) of 1.0092438512884936, 1.018573151363631,
    1.0279886901012885, 1.0374912646788381, 1.0470816796426403 (and 524 more).
    The axis spans [1, 200] over 2000 point(s). A step should only ask for
    coordinates it published as a points= requirement, so this is a
    negotiation defect rather than a usage error.

The photometry step tabulated its filter responses on 530 particular
wavelengths and asks for exactly those back
(:meth:`~ampere.core.Axis.locate`); the model's own 2000-point
fallback grid does not contain them, so the lookup fails, correctly — "a
negotiation defect rather than a usage error" is the message being explicit
that this is not a bounds check with a sensible fallback, because a silent
nearest-neighbour substitution here is exactly the bug class
(``spectrum_photometry.md`` Gap 1) that a *published* requirement exists to
prevent.

The fix is memo §7.1 finding 1: do what
:class:`~ampere.core.dataset.FittingProblem` itself does before evaluating
anything —

.. code-block:: python

    requirements = negotiate([spectrograph, camera])
    compiled = model.compile_for(requirements)
    truth = compiled(**generators.TRUTH)
    spectrum_truth = spectrograph(truth, {"calibration_scale.scale": generators.CALIBRATION_TRUTH})
    photometry_truth = camera(truth)

— :func:`~ampere.core.negotiate` collects what both instruments ask of
channel ``"sed"``, :meth:`~ampere.core.transform.Model.compile_for` adopts
the union grid as the model's template (once; every later evaluation refills
values on the same axis object), and only then does an instrument have
something it is safe to read from. Passing the same, now-compiled ``model``
on to :class:`~ampere.core.dataset.FittingProblem` costs nothing extra: its
constructor calls ``compile_for`` again on the same requirements, which is
idempotent.

Requirements, printed and explained
--------------------------------------

Once the problem is built, ``problem.requirements`` is the negotiation
record — what each source asked of the channel, and what the union of those
demands turned into. Running the example prints exactly this::

    negotiated channels: ['sed']
    sources asking of channel 'sed': ('irs', 'catalogue')
      axis spectral_axis: <AxisRequirement 'spectral_axis' micron [4.89383,35.7432]@R>=706.446 [5,35]@step<=0.12605 530 point(s)>
    free parameters: ('model.temperature', 'model.beta', 'model.scale', 'irs.instrument.calibration_scale.scale')

One requirement, three clauses, each contributed by a different step:

- ``R>=706.446`` over ``[4.89, 35.74]`` micron is :class:`~ampere.backends.reference.LSFConvolution`'s:
  it learned its output range from :class:`~ampere.backends.reference.Resample` *after* it
  in the chain (:meth:`~ampere.core.transform.Transformation.configure_from`,
  gap I-3) — padded by several kernel widths beyond ``[5, 35]`` so the
  convolution is never evaluated against an edge — and asked to be sampled
  several times finer than its own resolving power (100) so the kernel is not
  itself under-resolved.
- ``[5,35]@step<=0.12605`` is :class:`~ampere.backends.reference.Resample`'s own density
  requirement: cover its target range, sampled finer than half its coarsest
  output bin.
- ``530 point(s)`` is :class:`~ampere.backends.reference.SyntheticPhotometry`'s exact
  tabulation — the same 530 wavelengths the previous section's failure was
  about.

Negotiation takes the union: the coverage from every clause, the sampling
density at its strictest wherever the clauses overlap, and the photometry
step's exact points folded in regardless. The model never sees three
requests — it is compiled once, onto the single grid that satisfies all
three, and the four free parameters are the physics (temperature, beta,
scale) plus the one nuisance parameter the "irs" instrument's calibration
scale contributes.

The label collision, and the fix
-----------------------------------

An :class:`~ampere.core.Instrument`'s label defaults to its channel name, so
two instruments bound to one channel collide **unless you name them**. Build
the two instruments the way a first attempt might, without ``label=``:

.. code-block:: pycon

    >>> import numpy as np
    >>> from ampere.backends.reference import LSFConvolution, Resample, SyntheticPhotometry
    >>> from ampere.core import Dataset, DatasetCollection, Instrument
    >>> grid, tabulation = np.linspace(5.0, 35.0, 120), np.geomspace(1.0, 130.0, 530)
    >>> spectrograph = Instrument([LSFConvolution(resolving_power=100.0), Resample(grid)], channel="sed")
    >>> camera = Instrument([SyntheticPhotometry.from_library(["WISE_RSR_W3"], tabulation)], channel="sed")
    >>> spectrograph.label, camera.label
    ('sed', 'sed')
    >>> observed_spectrum, observed_photometry = generators.synthetic_data(
    ...     model, *example.build_instruments("reference"))
    >>> DatasetCollection([Dataset(observed_spectrum, spectrograph), Dataset(observed_photometry, camera)])
    Traceback (most recent call last):
        ...
    ampere.core.exceptions.DatasetError: two datasets are labelled 'sed'. Labels
    are the component names of the joint parameter space, so they must be
    unique. Both labels came from an Instrument's own label, which itself
    defaults to the channel name — so two instruments bound to one channel
    collide unless you name them. Pass label='...' to the Dataset (or to the
    Instrument), or build the collection from a mapping whose keys are the
    labels.

The message names the fix, and ``examples.sed_composition.sed_composition.build_instruments``
takes it: ``label="irs"`` and ``label="catalogue"`` at construction. This is
not a corner case — ``core/dataset.py``'s own comment on the check names
"the photometry case" as its motivating example — it is what happens the
first time a second instrument reads a channel a first one already does, and
:doc:`the composition paragraph in the overview page </overview>` links here
for exactly this reason.

Fitting it: reference backend, emcee
----------------------------------------

.. code-block:: python

    from examples.sed_composition.sed_composition import build_problem, fit, report

    problem = build_problem("reference")
    run = fit(problem, backend="reference")   # EmceeEngine, the module's own defaults
    print(report(run))

Sizing the budget is measurement, not guesswork: twenty calls to
``problem.log_prob`` at the truth (this is W4.11's own acceptance-sizing
step) took in the high teens of milliseconds each under ampere's default,
multi-threaded BLAS — the LSF convolution's ``(n, n)`` operator is now built
once and cached across draws (W4.0), but the matrix-vector multiply against
it still runs every evaluation, on a roughly 2 100-point union grid. Small
matrices like that do not repay multi-threaded BLAS's own thread-pool
overhead, so ``python -m examples.sed_composition`` restricts every BLAS
thread pool to one thread before numpy is imported (see
``examples/sed_composition/__main__.py``'s docstring) — measured, that
roughly halves the per-evaluation time. With that restriction, 16 walkers x
450 steps (180 discarded as burn-in — 7 200 evaluations) finished in about a
minute on the reference backend (53 s on 2026-12-27, the whole command, on a
machine shared with other work), and recovered all four parameters inside their central 95 %
interval:

.. code-block:: text

    emcee on reference: 16 chain(s) x 270 draw(s)
      posterior (truth in brackets, 95 % coverage flagged):
        irs.instrument.calibration_scale.scale        +0.999 +- 0.020   95%[+0.960, +1.042]  (truth +1.02)  ok
        model.beta                                    +1.625 +- 0.018   95%[+1.590, +1.661]  (truth +1.6)  ok
        model.scale                                   +0.00660 +- 0.00025   95%[+0.00611, +0.00711]  (truth +0.00675)  ok
        model.temperature                             +179.0 +- 0.5   95%[+178.0, +180.1]  (truth +180)  ok

(Figures are rounded here, from a run of 2026-12-27; every random draw is
seeded, so re-running the script reproduces them. They are much narrower than
those this page quoted before, mainly because the walkers now start at the
optimiser's mode, the default since 1.0.0b2, rather than from prior draws, from
which five of the sixteen had stuck; the longer tabulation's own effect is below
sampling noise.) The temperature is a borderline pass: its 95 % interval only
just contains the truth, and a converged NUTS run on the jax backend gives
[177.95, 179.94], which just misses 180 K. ``model.temperature``,
``model.beta`` and ``model.scale`` are the classic modified-blackbody
degeneracy, correlated with each other, which is why this page reads the
interval and not the point estimate. At this budget the run's own convergence
check still warns (R-hat between 1.14 and 1.33), so treat these numbers as
showing that the composition fits, and run longer before quoting a result.

The NUTS variant: one flag
------------------------------

.. code-block:: python

    problem = build_problem("torch")            # or "jax"
    run = fit(problem, backend="torch")          # NUTSEngine

Nothing about the *composition* changes: the same ``ModifiedBlackBody``,
the same two instruments on the same channel, the same two labelled
datasets. What changes is which module
supplied every backend-declared piece —
``examples.sed_composition.sed_composition.backend_module`` reaches
into ``ampere.backends.torch`` instead of ``ampere.backends.reference`` for
the model and the instrument steps, and
``examples.sed_composition.sed_composition.noise_module`` reaches into
the same module for :class:`~ampere.backends.torch.IndependentNoise` rather
than ``ampere.core.IndependentNoise`` — composing the reference
backend's ``IndependentNoise`` into a torch problem is refused as a backend
disagreement (:doc:`overview`'s one-backend rule), because it would leave a
numpy island in an otherwise differentiable chain. :class:`~ampere.core.Instrument`,
:class:`~ampere.core.Dataset` and :class:`~ampere.core.dataset.FittingProblem`
are backend-neutral, so none of that code changes at all — only
``examples.sed_composition.sed_composition.build_model`` and
``examples.sed_composition.sed_composition.build_instruments``, which
this example already routes through one backend-name flag.

See also
---------

* :doc:`overview` — the five nouns, and the one-backend rule this page's NUTS
  variant relies on.
* :doc:`m2_misspecification` — the flexible likelihood this page's
  composition does not use; the GP over the residuals is a property of a
  dataset's own :class:`~ampere.core.Likelihood`, so it composes with
  everything on this page unchanged.
* :doc:`sbi` — for a model with no likelihood to write down at all, rather
  than the two ordinary ones here.
* :doc:`interferometry` — the same composition (one model, two instruments,
  one channel) with a kind-changing step, a complex container and a wrapped
  family added; cites this page as "the case you already know" before
  showing the rest.
