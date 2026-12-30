Adding a modality: interferometric visibilities
=================================================

Phase 4 asked one modality to prove the redesign end to end: a
kind-changing, coordinate-changing step in the middle of the chain, complex
data, a wrapped angular family, and two datasets sharing one sky model. This
page is written as the template for the *next* modality (W4.9's astrometric
time series, and whatever comes after it): each section below is a piece a
new modality supplies, in the order a reader adds one — the kind, the step,
the composition, the likelihoods, the conformance rows, the native twins, the
study and, last, **a reader** that fills the kind from the file format its
data arrive in (§10). If you have not built
a combined fit before, read :doc:`sed_composition` first — it is the same
five nouns with no kind change and no complex container, and this page cites
it throughout as "the case you already know".

The runnable example is ``examples/interferometry``
(:download:`generators.py <../../examples/interferometry/generators.py>`,
:download:`model.py <../../examples/interferometry/model.py>`,
:download:`study.py <../../examples/interferometry/study.py>`,
:download:`figures.py <../../examples/interferometry/figures.py>`,
:download:`__main__.py <../../examples/interferometry/__main__.py>`): a
synthetic resolved binary with a fainter, more extended disc, observed as
both visibilities and closure phases, fitted three ways to ask M2's question
of this modality, plus a fourth, chromatic scenario. Run it yourself::

    python -m examples.interferometry                    # 3 arms, reference, emcee
    python -m examples.interferometry --chromatic         # arm (d)
    python -m examples.interferometry --calibration       # the SBC coverage row
    python -m examples.interferometry --backend torch     # NUTS

``tests/interferometry`` and ``tests/examples/test_interferometry_study.py``
are this page's own coverage.

1. The kind: three class attributes, and a convention worth stating
---------------------------------------------------------------------

A modality's data starts as a new :class:`~ampere.core.results_schema.FunctionSamples`
subclass — :class:`~ampere.core.VisibilitySet` and
:class:`~ampere.core.ClosurePhases` here. Three class attributes are the
whole of what a kind declares about its shape:

.. code-block:: python

    class VisibilitySet(FunctionSamples):
        AXES = (
            AxisSpec("u", physical_types=("dimensionless",), equivalent_units=(u.rad**-1,)),
            AxisSpec("v", physical_types=("dimensionless",), equivalent_units=(u.rad**-1,)),
            AxisSpec("spectral_axis", physical_types=("length", "frequency", "energy"), order=Order.ANY),
        )
        LAYOUT = Layout.POINTS
        ALLOW_COMPLEX = True

``AXES`` names the coordinates and their units (a photometric point has one
axis, a spectrum one, an image two, a visibility three — one wavelength *per
sample*, ``Order.ANY`` because a ``(u, v)`` point set has no natural order);
``LAYOUT`` says whether the axes are a shared grid or a scattered point set;
``ALLOW_COMPLEX`` says whether a value may be complex. Nothing else about a
kind is negotiable, and nothing else needs to be — the whole of
``ampere.core``'s generic machinery (masking, unit checking, the likelihood
contract) reads only these three things.

:class:`~ampere.core.ClosurePhases` is the same three attributes, and it is
also the example of a kind carrying a **convention** rather than only a
shape. A triangle of telescopes has three baselines but only two are
independent (the third is minus their sum), and there are three ways to pick
which two to store. Two files that picked differently would look unrelated
to a kernel and would fail the bit-identical coordinate pairing a likelihood
needs (``transformations.md`` §10), so the kind fixes one: telescopes labelled
``i < j < k`` by the array's own order, ``(u1, v1)`` the baseline ``ij`` and
``(u2, v2)`` the baseline ``jk``, the third baseline ``ki`` implied and never
stored. **A kind that has more than one way to represent the same
observation must pick one and say so in its docstring** — that is the
transferable lesson, not the specific ordering.

The chromatic amendment (§6 below) is also a lesson about a kind's shape:
Peter's question of 2026-09-11 found that a *chromatic* model error is sharp
in wavelength and smooth in ``(u, v)``, which the two-axis form
:class:`VisibilitySet` shipped with could not express at all — not
approximately, not by widening a kernel, but literally not, because a kernel
sees a container's axes and nothing else. The fix was a third axis, not a
new kind, and it needed a decision-log entry and a conformance update in the
same PR (ground rule 9). **When a new modality's residual structure needs a
coordinate the kind does not carry, add the axis; do not reach for the
kernel to make up the difference.**

2. The step: what it takes from the observed data, and what it publishes
--------------------------------------------------------------------------

The kind-changing step here is
:class:`~ampere.backends.reference.interferometry.FourierSample`,
``Image -> VisibilitySet``: a direct discrete Fourier transform, no FFT, no
gridding, chosen so its output is exact rather than approximate. Every step
declares ``ACCEPTS``/``PRODUCES`` — the two kinds it converts between, which
is what lets :func:`~ampere.core.negotiate` know an instrument chain type-checks
before anything runs:

.. code-block:: python

    class FourierSample(_Step):
        ACCEPTS: ClassVar[tuple[type, ...]] = (Image,)
        PRODUCES: ClassVar[type] = VisibilitySet

The ``(u, v, wavelength)`` triple a ``FourierSample`` samples at is a
**buffer taken from the observed container** at construction
(``FourierSample.from_observed(container, field_of_view=...)``), never
recomputed and never a parameter. ``architecture.md`` §6's question — "would
you ever put a prior on it?" — answers itself, and taking the coordinates
from the data rather than from the model is what makes
``check_alignment``'s comparison a comparison of two independent things
rather than a tautology (gap I-2). This is the second transferable lesson: a
new modality's kind-changing step reads its own coordinates off the observed
data it is given, by name, at construction — it does not invent them and it
does not ask the model for them.

What the step *publishes* is the other half. A ``FourierSample`` asks for an
image covering ``+-field_of_view/2`` on both axes, sampled at
``max_step = 1/(2 s u_max)`` where ``s`` is an oversampling factor and
``u_max`` the longest baseline observed — the Nyquist limit of the array,
computed once from the data and handed to whichever model is bound to the
channel. An image sampled more coarsely **aliases**: power from beyond the
limit folds back onto the sampled baselines, indistinguishable from real
source structure (gap I-4), so the requirement is enforced as a refusal
(:class:`~ampere.core.exceptions.CompositionError`) rather than a warning,
with an explicit opt-out (``FittingProblem(lenient_compile=True)``) for a
caller who wants the unconfigured model anyway. **A step that changes what a
model must provide says so by publishing a requirement, not by silently
tolerating whatever it is given.**

3. ``configure_from``: one step asking another for its samples
-----------------------------------------------------------------

:class:`~ampere.backends.reference.interferometry.BandwidthSmearing` and
:class:`~ampere.backends.reference.interferometry.TimeSmearing` average a
visibility over several sub-samples of ``(u, v)`` — the array's finite
bandwidth or integration time smears a point into a small patch — and they
need the *preceding* ``FourierSample`` to have computed those sub-samples
before they can average them. ``configure_from`` is the hook: after a chain
is assembled, each step is asked, in order, whether it wants to look at what
comes after it. ``FourierSample`` uses it to learn how many extra samples
per point the smearing step needs and widens its own published pixel scale
accordingly; the smearing step uses it to read the extra samples back.

This is the first **cross-kind** use of ``configure_from`` in ``ampere``
(``LSFConvolution`` already uses it *within* a kind, to learn its output
range from a ``Resample`` after it) — worth citing because it is the
generalisation a new modality is likely to need if its steps come in a
chain longer than one: a step publishing a requirement that only the step
after it can compute is exactly this shape, whatever the kinds involved.

**If your instrument chain is only one step long, there is nothing for
``configure_from`` to do, and that is the right answer, not a gap to fill.**
:doc:`astrometry` §3 found this the hard way: its ``EpochSample`` step is the
whole of its chain, so it does not override ``configure_from`` at all, and
the template as written gave no way to tell whether that silence meant
"correct" or "forgotten". It means correct — a step with no successor has
nothing to read ahead of, and leaving the hook at its no-op default is the
entire implementation a one-step chain needs. State this explicitly when you
build a new modality: a chain that never overrides ``configure_from``, and
says so in its own docstring or page, has made a decision, not skipped a
section of this template.

4. The two-dataset composition: two instruments on one channel
-------------------------------------------------------------------

**Name the shape, because it is one of at least two that ship.** This
section builds **two instruments on one model channel** — visibilities and
closure phases, both reading the ``sky`` channel — which is one composition
shape, not *the* composition shape. :doc:`astrometry` §4 builds the mirror
image, **one model, two channels** (an orbit's ``ra`` and ``dec``, each with
its own instrument and its own dataset), and the two are genuinely
different: this shape's label collision (below) cannot happen in the other
one, because two instruments bound to *different* channels never compete
for a default label. A reader arriving here first should not assume every
multi-dataset composition looks like this one.

This is where the page stops being new and becomes :doc:`sed_composition`
again — literally the same code, with the kind swapped:

.. code-block:: python

    from ampere.core import (Dataset, DatasetCollection, FittingProblem, Instrument,
                             Likelihood, ComplexGaussianFamily, VonMisesFamily,
                             IndependentNoise, VisibilitySet, ClosurePhases, negotiate)
    from ampere.backends.reference import Binary, FourierSample, ClosurePhase

    # 1. One model, one channel "sky".
    model = Binary(x, y, separation=st.uniform(6.0, 20.0), flux_ratio=st.uniform(0.1, 0.8), channels="sky")

    # 2. Two instruments on that channel, distinct labels, coordinates from the data.
    vis_instrument = Instrument(
        [FourierSample.from_observed(observed_vis, field_of_view=40 * u.mas)], channel="sky", label="vis")
    t3_instrument = Instrument(
        [FourierSample.from_observed(observed_t3, field_of_view=40 * u.mas), ClosurePhase()],
        channel="sky", label="t3")

    # 3. Two datasets, two likelihoods -- a complex family on the visibilities, a
    #    wrapped one on the closure phases.
    datasets = DatasetCollection({
        "vis": Dataset(observed_vis, vis_instrument,
                       likelihood=Likelihood(ComplexGaussianFamily(), IndependentNoise()), label="vis"),
        "t3":  Dataset(observed_t3, t3_instrument,
                       likelihood=Likelihood(VonMisesFamily(), IndependentNoise()), label="t3"),
    })

    # 4. One negotiation, one compile, the model built once per draw.
    problem = FittingProblem(model, datasets, seed=20260913)
    problem.requirements["model"]["sky"].sources   # ('vis', 't3')

Both instruments ask ``negotiate`` for an image covering their own field of
view at their own Nyquist step; the union of the two requirements is one
grid, and ``Binary`` is compiled onto it once. Every draw of the sampler
therefore evaluates the binary's image **once**, not twice, and each
instrument reads its own baselines out of that one evaluation — the whole
argument for negotiation (``DEVELOPMENT_PLAN.md`` §4.3), unaffected by which
kind the two instruments happen to emit.

The one new thing an unwary reader meets here that :doc:`sed_composition`
does not have is the label collision that page's own section walks through:
two instruments bound to one channel default their label to the channel
name and collide unless named — ``label="vis"``/``label="t3"`` above is the
fix, not a stylistic choice.

``examples/interferometry/generators.py`` builds this study's own truth — a
binary plus a fainter, partially-resolved circular disc — the same way
:mod:`examples.sed_composition.generators` does: negotiate, ``compile_for``,
evaluate at the truth, push through each instrument, add noise. See that
module's page section "Why synthetic data needs the negotiated grid" for the
failure this dance avoids; it is unchanged here.

5. The likelihoods: a complex Gaussian, a wrapped angle, a circular GP
--------------------------------------------------------------------------

Visibilities are complex, so the family scoring them is
:class:`~ampere.core.ComplexGaussianFamily` — circular complex noise, the
standard interferometric assumption, one real ``sigma`` applying
independently to the real and imaginary parts. Closure phases are angles in
``(-pi, pi]``, so theirs is :class:`~ampere.core.VonMisesFamily`, the wrapped
family for a value with no ordinary residual.

The flexible likelihood — the point of the whole exercise — is
:class:`~ampere.core.GaussianProcessNoise` with an ``axes`` selector, W4.2's
circular complex Gaussian process:

.. code-block:: python

    kernel = Matern32(st.halfnorm(scale=0.1), st.loguniform(2e7, 2e8), axes=("u", "v"))
    noise = GaussianProcessNoise(kernel, DenseGP())

``axes=("u", "v")`` matters because a ``VisibilitySet``'s three axes carry
**mixed units** — dimensionless ``(u, v)`` and a spectral wavelength — and an
isotropic kernel over all three is refused by ``GPSolver.check_compatible``'s
single-unit rule; the selector is what lets a kernel act on a named subset.
The GP is **on the visibilities, not on the closure phases**, in the three
arms of this study: a GP composed with :class:`~ampere.core.ComplexGaussianFamily`
marginalises analytically (one Cholesky of the covariance, no latent block),
while a GP composed with a *wrapped* family like
:class:`~ampere.core.VonMisesFamily` is a **latent** composition — fitted
only on a modern backend under NUTS or VI, never on the reference path with
emcee (``phase4_placement_memo.md`` §7.2 calls this "the blind alley" its own
walk-through found; the three arms run on emcee, so the choice there is
structural rather than a preference). That latent composition landed at
W5.1 and has its own arm — see "A latent GP on the closure phases" below.
Note also the O(N) refusal
this modality forces: a ``(u, v)`` point has no ordered one-dimensional
coordinate whatever a kernel selects, so :class:`~ampere.core.QuasisepGP`
refuses a visibility kernel by name — ``DenseGP`` only, here.

**A GP-flexible likelihood answers one question**: does it keep the
*physical* parameters calibrated when the sky model is wrong, by absorbing
the misspecification's own smooth correlation in the residual, rather than
letting it bias the parameters that are actually of interest? That is M2's
question, asked of this modality — see §7 below for the numbers.

6. The chromatic argument (memo §3.6), measured rather than argued
-----------------------------------------------------------------------

Peter's question: if a model is missing a spectral feature confined to a
patch of sky, is the residual correlated across wavelength, across
``(u, v)``, or does one absorb the other? Write the missing component as
``dI(x, y, lambda) = P(x, y) S(lambda)`` — a patch with a band profile — and
its effect on baseline **B** at wavelength lambda is
``dV(B, lambda) = S(lambda) F(B/lambda)``: a product of two functions on two
*different* coordinates, sharp in wavelength, smooth in spatial frequency.
Along one baseline's spoke, wavelength and ``|u|`` move together, so
projecting onto ``(u, v)`` alone half-works; on a *different* baseline the
same band sits at a different radius, so two points close in ``(u, v)`` can
be at wavelengths a factor of two apart — one in the band, one out of it. An
isotropic ``(u, v)`` kernel is asked to do two incompatible things at once
and cannot; the fix is a kernel that sees wavelength as its own axis, and a
``Product`` of a spatial block and a spectral block:
``k(u, v, lambda) = k_uv(u, v) . k_lambda(lambda)``.

``examples/interferometry``'s chromatic scenario measures the claim rather
than arguing it: an achromatic binary (the fitted model throughout — the
disc of arms (a)-(c) plays no part here) plus a compact, unresolved patch
whose flux follows a narrow Gaussian line in wavelength, observed at several
distinct wavelengths of the *same* baselines (dispersed coverage:
``(u, v) = B/lambda`` differs per channel even though the physical baseline
does not). Three noise models are fitted to the same data: ``Matern32(axes=("u",
"v"))``, ``Matern32(axes=("spectral_axis",))``, and their ``Product`` —
fixing one kernel's amplitude to ``1.0`` in the product, since a product's
marginal variance is the product of its terms' and two free amplitudes
over-parameterise it by one degree of freedom.

**Measured, one seed, the per-PR budget** (``|median - truth|`` in posterior
widths on ``(separation, flux_ratio)``; see the branch report for the
documentation-budget numbers)::

    spatial-only   0.50   2.16
    spectral-only  1.17   5.21
    product        1.97   1.51

The item's own word for this scenario is *informational*, and the honest
report is that the product does not straightforwardly dominate at this
budget — the spatial-only kernel's flux-ratio bias is smaller than the
product's in this particular draw, though the spectral-only kernel is
clearly the worst of the three throughout. Two things are worth separating
here: whether a kernel finds the *right structure* (does its own
length-scale posterior land near the injected line width?) and whether that
translates into the smallest bias on two parameters from a 168-point, single
draw — the second is a noisier question than the first at this budget, and
this page reports the numbers rather than smoothing them into a cleaner
story than the data support. ``tests/interferometry/test_chromatic.py``
asserts only that all three kernels compose and produce a finite posterior;
``pytest -m interferometry_full`` re-runs the three at the documentation
budget for a less noisy comparison.

7. What the conformance suite owes a new modality
-----------------------------------------------------

``tests/conformance/test_interferometry.py`` is the checklist this modality
paid, and it is the transferable list for the next one:

- **a row per step against a closed form** — the direct DFT of a band-limited
  image against :class:`~ampere.backends.reference.interferometry.GaussianSourceVisibilities`'s
  analytic visibility, the closure phase of a binary against its closed
  form and its sign convention;
- **a mask-propagation row** — a masked input baseline masks every closure
  triangle it takes part in (the many-to-one rule,
  ``results_schema.md`` §16);
- **a two-dataset row** — two instruments on one channel, both recorded in
  ``problem.requirements``, the model evaluated once per draw;
- **a draw row** — ``FittingProblem.simulate`` producing both kinds from one
  model, and ``simulate_many(native=True)`` agreeing with the loop on the
  modern backends.

A new modality that cannot state its own version of these four rows has not
yet demonstrated that its steps, its kind and its composition behave the way
every other modality's do.

8. The native twins: the inheriting pattern, and why
--------------------------------------------------------

Two patterns exist in this codebase for associating a backend's step with
its reference counterpart — there is no step registry
(``phase4_placement_memo.md`` §1.2), so association is by **the same class
name in the backend's own module**, plus the native
``apply_flux``/``native_flux`` surface and the ``BACKEND`` declaration.
``ampere.backends.torch.instrument`` **re-declares** every step and is held
to the reference backend by the conformance battery; the interferometry
steps and models instead **inherit** their reference counterpart on both
modern backends and override only the four capability flags and the
arithmetic:

.. code-block:: python

    class GaussianSource(_JaxImageModel, _ReferenceGaussianSource):
        ...  # only _brightness_native is new; compile_for, negotiation, from_observed are inherited

The reason is specific to this modality: here the *declaration* is
substantial (the Nyquist requirement, the expanded-coverage bookkeeping
:class:`FourierSample` does for the smearing steps, ``compile_for``'s grid
adoption) and the arithmetic is comparatively small, the reverse of an
instrument step like an LSF convolution. Writing the declaration twice would
risk two backends negotiating *slightly* different pixel scales for the same
requirement — invisible until an image sampled just below Nyquist aliases,
which looks like real source structure rather than a bug (gap I-4). **When a
new modality's per-backend declaration is the expensive, dangerous half and
the arithmetic the cheap half, inherit; when the declaration is thin and the
arithmetic is the whole of the step, re-declare** (``ampere.backends.torch.instrument``'s
own reasoning, for the opposite case).

That rule has two clauses and :doc:`astrometry` needed a third. Its
``EpochSample`` has no arithmetic at all (``apply`` is the identity) *and*
its declaration is a few lines, so neither clause fires — both halves are
cheap, and the rule as written does not say what to do. **When both the
declaration and the arithmetic are cheap, inherit anyway, for the
one-pattern-per-codebase argument, not because duplicating either half would
be dangerous**: there is nothing to gain from a second, hand-maintained copy
of a two-channel template that must stay bit-identical across backends, and
a codebase with one twinning convention is easier to read than one with two
conventions and a rule for choosing between them that only sometimes
applies.

``examples/interferometry/model.py``'s ``BinaryWithDisc`` — the "correct"
sky model of §9 below — takes the same lesson one step further: rather than
adding a fourth subclass to ``ampere.backends.*``, it is a small,
hand-written :class:`~ampere.core.transform.Model` that **delegates** to one
``Binary`` and one ``GaussianSource`` instance and adds their brightness,
following ``native_grid``/``native_flux`` through unchanged. It composes
under NUTS on every backend that declares those two classes, and it needed
no change to ``ampere`` at all — the transferable claim being that a user's
own model can be built this way, out of existing pieces, without touching
the library.

For a model of your own, the inheriting pattern is now the default rather
than a modality author's choice: :class:`ampere.core.PortableModel` (W7.13)
is a base whose ``_flux`` is written once against the array namespace, and a
native twin is one line inheriting from ``ampere.backends.jax.PortableModel``
or ``ampere.backends.torch.PortableModel`` — see
:doc:`notebooks/portable_model`.

9. The study: does the flexible likelihood survive an unmodelled disc?
---------------------------------------------------------------------------

``examples/interferometry/generators.py`` builds one truth: a resolved
binary (the same synthetic source ``tests/backends/interferometry_fixtures.py``
builds, reused rather than re-derived — see that module for the array
geometry) plus a fainter, partially-resolved circular
:class:`~ampere.backends.reference.interferometry.GaussianSource` disc,
sized against the array's own resolution so it neither sits invisibly under
the binary's own signal nor resolves out to nothing on every baseline
observed. It is observed once, as both visibilities and closure phases, and
fitted three ways:

============  ==============================  ================
Arm           Model                           Visibility noise
============  ==============================  ================
correct       binary + disc (disc fixed)       independent
incomplete    binary alone (disc omitted)      independent
flexible      binary alone (disc omitted)      Matern-3/2 GP over (u, v)
============  ==============================  ================

The closure phases stay under independent von Mises noise in these three
arms — the flagship GP is on the visibilities (§5). The latent GP on the
closure phases has its own arm, below.

**The claim is about coverage, not about one draw's luck**, so
``examples/interferometry/study.run_calibration`` asks it through simulation-based
calibration (:func:`~ampere.results.calibration.sbc`, in
``tests/m2/test_visibility_calibration.py``'s shape): draw a fresh binary
from the fitted models' own prior, simulate a fresh two-dataset observation
from the **correct** truth, refit under one arm's formulation, repeat twelve
times. Measured at the pinned seed, central-90 % coverage on
``(separation, flux_ratio)``:

.. code-block:: text

    correct      [1.00, 1.00]   -- calibrated, as a well-specified fit should be
    incomplete   [0.25, 0.00]   -- confidently wrong: the omitted disc biases both parameters
    flexible     [0.92, 0.92]   -- recovered: the GP absorbed the disc's smooth (u, v) excess

``tests/interferometry/test_calibration.py`` pins the direction and a margin
(twelve simulations is a smoke budget in Talts et al.'s sense — evidence of a
gross effect, not a fine one), not these exact figures. The whole run — three
arms, twelve simulations each — takes about two and a half minutes on the
reference backend.

10. Reading a data file: the front door
---------------------------------------------

Everything above builds its containers from arrays. Real interferometric data
arrive as OIFITS files (Pauls et al. 2005; Duvert, Young & Hummel 2017), and
:mod:`ampere.interferometry` is where a fit to one starts: the observable's
**front door**, one import for the kinds, the families, the reference steps,
the source models and the reader. It is a user-facing layer over the
placement the contracts fix (the placement memo's option D), not a place code
moves to: the kinds stay in :mod:`ampere.core` and the steps in each
backend's ``interferometry`` module, and torch and jax users still compose
from their own backend's pieces — the containers the reader returns are
backend-neutral and feed any backend's ``FourierSample.from_observed``.
``import ampere`` does not import it.

:func:`~ampere.interferometry.read_oifits` reads ``OI_VIS2``, ``OI_T3`` and
``OI_VIS`` into a :class:`~ampere.core.VisibilitySet` of squared
visibilities, a :class:`~ampere.core.ClosurePhases` and a complex
``VisibilitySet``, each ``None`` when the file has no such table. The test
file is the 2008 Imaging Beauty Contest's binary (``tests/data``, with its
provenance), and §4's composition rebuilt on it is a dozen lines:

.. code-block:: python

    import astropy.units as u
    import scipy.stats as st
    from ampere.core import Dataset, DatasetCollection, FittingProblem, Instrument, Likelihood
    from ampere.interferometry import (read_oifits, Binary, FourierSample, ClosurePhase,
                                       SquaredAmplitude, GaussianFamily, VonMisesFamily)

    data = read_oifits("tests/data/contest-2008-binary.oifits")   # Gam_Vic, MIRC_H, CHARA
    v2, t3 = data.squared_visibilities, data.closure_phases       # 600 and 800 samples
    fov = 16 * u.mas

    vis2 = Instrument([FourierSample.from_observed(v2, field_of_view=fov),
                       SquaredAmplitude(normalisation=1 * u.Jy)], channel="sky", label="vis2")
    phases = Instrument([FourierSample.from_observed(t3, field_of_view=fov), ClosurePhase()],
                        channel="sky", label="t3")
    model = Binary.on_field(fov, 4, channels="sky", component_fwhm=0.9, flux=1.0,
                            separation=st.uniform(2, 8), position_angle=0.52,
                            flux_ratio=st.uniform(0.02, 0.5))
    problem = FittingProblem(model, DatasetCollection({
        "vis2": Dataset(v2, vis2, likelihood=Likelihood(GaussianFamily()), label="vis2"),
        "t3": Dataset(t3, phases, likelihood=Likelihood(VonMisesFamily()), label="t3"),
    }))

(``tests/interferometry/test_oifits.py`` runs this composition. The
contest's components are uniform discs and ``Binary``'s are Gaussians, so it
is a smoke test of the plumbing, not a claim about the fit.)

**Porting a published geometry.** ``Binary``'s ``position_angle`` is in
**radians**, east of north, with the secondary at ``(x, y) = s (sin PA, cos
PA)`` (``x`` east, ``y`` north) and the phase ``exp(-2 pi i (u x + v y))`` of
§7, so the contest's 30 degrees enters as ``np.deg2rad(30)``: a bare ``30``
is 30 radians, 279 degrees, and fits to a different binary altogether.

The reader enforces two conventions, and both are where a silent error would
otherwise live.

**The canonical triangle.** An ``OI_T3`` row lists its stations ``(a, b, c)``
in any order, with ``(U1, V1)`` the baseline ``a -> b``, ``(U2, V2)`` the
baseline ``b -> c`` and ``T3PHI = arg(V_ab V_bc V_ca)``. The container wants
§1's canonical order: stations ``i < j < k``, ``(u1, v1)`` the baseline
``ij`` and ``(u2, v2)`` the baseline ``jk`` (each ``r_j - r_i``), and the
value ``arg(V_ij V_jk V_ki)`` that :class:`~ampere.backends.reference.ClosurePhase`
computes. The reader takes each stored baseline from the file's three,
negated where the file traverses it the other way, and negates the phase
exactly when the permutation ``(a, b, c) -> (i, j, k)`` is **odd**: a cyclic
shift is the same loop and leaves the bispectrum alone, a transposition
reverses the loop and conjugates it. Every baseline, on a visibility table
too, is stored in that ``i < j`` sense. The rows that hold this are against
the contest's published truth, not against ampere: the closure phases agree
with two uniform discs at 5.0 mas and 30° east of north to a median of 0.66
sigma, and the mirrored source (the signature of a sign error) is off by 47.

**Squared visibilities are a step, not a transformation of the data.**
``OI_VIS2`` holds ``|V|**2``, normalised to the zero spacing, because that is
what was measured: its noise is close to Gaussian there, and not after a
square root. So the container holds ``VIS2DATA`` and ``VIS2ERR`` as given,
with no unit, and the *prediction* is squared to meet it by
:class:`~ampere.backends.reference.SquaredAmplitude` — with
``normalisation`` set to the model's total flux, held fixed, since a
normalised visibility carries no information about it, or, when the total
flux is a free parameter, ``normalisation="model"``, which divides each
``|V|**2`` by the model's own zero-spacing value at the cost of the Fourier
step evaluating twice the samples. A
:class:`~ampere.core.GaussianFamily` on ``V**2`` is then the standard fit.
Without ``normalisation`` the step returns ``|V|**2`` in the square of the
visibility's unit (``Jy**2``), and the alignment check refuses it against an
``OI_VIS2``, rather than letting a factor of the flux squared through.

The smaller rules: ``FLAG`` is the mask (OIFITS ``True`` is bad, as ours is),
non-finite values and non-positive uncertainties are masked too and counted
in ``meta``; the spectral axis is ``EFF_WAVE`` in micron, and a ``FourierSample``
built with ``from_observed`` emits the observed container's own spectral unit
(the alignment check compares the unit and the axis values, so a container in
nanometres meets its prediction in nanometres);
station, baseline and triangle names, the channel, the MJD and ``EFF_BAND``
ride in ``extra_coords``; and a file with several targets, instruments or
arrays is refused until ``target=``, ``insname=`` or ``arrname=`` says which,
never read as its first. An ``OI_VIS`` table becomes the complex container
with ``VISAMPERR`` as its circular sigma — OIFITS reports amplitude and phase
errors separately, and that is the symmetric approximation; fit amplitudes
with :class:`~ampere.backends.reference.Amplitude` and
:class:`~ampere.core.RiceFamily` where it matters.

**Radio and millimetre data: uv tables and UVFITS.**
:func:`~ampere.interferometry.read_uvtable` reads the other two forms
visibilities arrive in into one complex :class:`~ampere.core.VisibilitySet`
in jansky: the uv table that ``frank`` and ``galario`` consume (a ``.npz`` of
``u``, ``v``, ``V`` and ``weights``, or a text table of ``u v Re Im weight``,
optionally gzipped), and UVFITS:

.. code-block:: python

    from ampere.interferometry import read_uvtable

    frank = read_uvtable(
        "disc.npz", uv_unit="lambda", wavelength=1.3 * u.mm, convention="casa"
    )
    # header: u[m] v[m] ... and wavelength[m] = 0.00089
    galario = read_uvtable("uvtable.txt", convention="casa")
    # written by CASA: its header says so, and no convention is needed
    casa = read_uvtable("source.uvfits", stokes="I")

A CASA measurement set is not read; CASA's ``exportuvfits`` writes the UVFITS,
and these are the two steps that matter there:

.. code-block:: python

    # in CASA: a weight for every channel, without which the weights come out too small
    initweights(vis="source.ms", wtmode="weight", dowtsp=True)
    exportuvfits(
        vis="source.ms",
        fitsfile="source.uvfits",
        datacolumn="data",  # or "corrected": whichever holds the calibrated data
        field="0",  # one source per file
        padwithflags=True,  # for windows observed together that lack a few rows (see below)
    )

The prediction side is the same as above:
``FourierSample.from_observed(data, field_of_view=...)``, scored with a
:class:`~ampere.core.ComplexGaussianFamily`.

* **Units of (u, v)** are never guessed, because metres and wavelengths differ
  by about a thousand at millimetre wavelengths: the header
  (``u[m]``, ``u[klambda]``) or ``uv_unit=`` says, or the file is refused. A
  header line that starts with ``u`` and ``v`` must be understood in full, or
  the file is refused and ``columns=`` names the columns. The container holds
  wavelengths; UVFITS stores seconds, multiplied by each channel's frequency.
  ``frank``'s ``.npz`` keeps its units in a pickled dict, which is not loaded,
  so those archives need ``uv_unit="lambda"``.
* **The spectral axis** comes from a header line (``# wavelength[m] = ...`` or
  ``# frequency = 230 GHz``), from ``wavelength=``, or from a per-row column; a
  continuum table is one channel, a UVFITS file one per IF and channel.
  A header line must give one number and its unit: a list, a range or ``230,538`` is
  refused, unless ``wavelength=`` is given to replace it. A qualified name (``rest
  frequency``, ``reference frequency``, ``max frequency``) is passed over, because it
  is not the observing one; ``observing``, ``mean`` and ``central`` are accepted.
  State the unit of a text column in the line that names the columns
  (``# u[m] v[m] Re Im weight freq[GHz]``), which works beside ``columns=`` too. A
  column without one is read in hertz or metres, and the file is refused when a
  frequency is outside 3 MHz to 3000 THz or a wavelength outside 100 nm to 0.1 m
  (``.npz`` arrays, which cannot state a unit, are refused beyond 100 m, and a
  wavelength beyond 0.1 m that ``wavelength=`` does not confirm is warned about, in
  case it is in millimetres). Units on a
  header line of their own (``# m m Jy Jy``, ``# units: ...``) are not read, and are
  warned about when they differ from the units applied.
  A UVFITS frequency is in hertz unless its ``CUNIT`` card says kHz, MHz, GHz or
  THz, and is refused outside 3 MHz to 3000 THz.
  Frequencies are taken as written: no correction of the velocity frame is
  applied.
* **What an** ``.npz`` **holds beside what is read.** ``Re``/``Im`` that do not agree with
  a ``V`` are not used, and neither is a ``flag``, ``flags`` or ``mask`` array; each is
  warned about (the flags only if they mark samples that have weight). Set the weights of flagged
  samples to zero.
* **A column or array called** ``w`` may be the weights or the third baseline
  coordinate. Beside a ``weight`` or ``sigma`` it is the coordinate and is not used.
  With neither, it is the weights in a text table that has it after ``Re`` and
  ``Im``, and the file is refused when it stands elsewhere (``u v w Re Im``); in a ``.npz``
  it is read as the weights with a warning, or refused if any value is negative.
* **Weights** are inverse variances of each of the real and imaginary parts,
  so the sigma is ``1 / sqrt(weight)``. Zero and negative weights are masked and
  counted in ``meta`` (with ``stokes="I"``, a sample neither of whose hands can be used is
  ``n_nonfinite`` rather than ``n_flagged`` if one was lost to a NaN), as are autocorrelations in a UVFITS
  (``n_autocorrelation``). A wrong factor in them biases every posterior width,
  and a CASA file has two ways of being wrong. First, a measurement set with no
  ``WEIGHT_SPECTRUM`` column is exported with its ``WEIGHT`` **divided by the number
  of channels in the window**, so every uncertainty is ``sqrt(n_channels)`` too
  large; the file does not say so, and ``initweights(..., wtmode="weight",
  dowtsp=True)`` before the export avoids it. Second, the weights are inverse
  variances only up to a factor unless ``statwt`` or an equivalent was run. On
  ``datacolumn="data"``, ``statwt`` changes ``SIGMA`` and not the ``WEIGHT`` that is
  exported: follow it with ``initweights(..., wtmode="sigma", dowtsp=True)``; on
  ``datacolumn="corrected"`` follow it with ``wtmode="weight"``. Then compare the
  scatter of visibilities at similar ``(u, v)`` with the reported uncertainties,
  or fit a noise scale.
* **Flux unit.** CASA writes ``BUNIT = 'UNCALIB'`` for any column that states no
  unit, which is nearly every measurement set, calibrated or not. Such a file is
  read as jansky with a warning; from any other program ``UNCALIB`` is refused,
  unless ``convention="casa"`` says that the file is CASA's.
* **Spectral windows** become IFs in the order of the measurement set, each with
  its own frequencies. CASA itself refuses windows with different channel counts
  or widths: export those one per file (``spw="2"``). A file written with
  ``combinespw=False`` and more than one window is refused here, and so is one whose
  IFs all have the same frequency, because CASA writes that for the IRAM PdBI when it
  has lost the real ones: export those one per file as well. Windows observed
  at different times should also go one per file. ``padwithflags=True`` combines
  them, but ``exportuvfits`` then writes some rows twice: where a time and baseline
  lacks a window and the next row is in that window, the next row goes into both,
  the first time at the wrong ``(u, v)`` (a change of tuning, or a row missing
  from windows observed together). In a file read as CASA's (its header, or
  ``convention="casa"``) the reader masks the first of the two, with a warning, and
  counts the samples of the masked blocks in ``meta["n_padding_copy"]`` (those
  already flagged in the product read among them). A file read in any other way
  keeps the copy, with a warning that it looks like a padded export.

  The reader knows the copy by its place and by being identical to the next row,
  so **a noiseless or constant-valued padded file cannot be judged**: where the
  same values occur elsewhere, or are all zero, or the two rows share a
  ``(u, v)``, the row may be data, and the file is refused. Decide with
  ``padding_copy=``: ``"keep"`` reads such a row as data, ``"mask"`` masks it, and
  ``"refuse"`` is the default. For telescopes
  other than ALMA, CASA gives every IF the channel direction of the first, so do
  not combine windows that run in opposite directions.
* **Polarisation.** A UVFITS with several products is refused until ``stokes=``
  says which; ``"I"`` averages the parallel hands by weight, which assumes an
  unpolarised source. In a file read in CASA's convention a cross-hand (``XY``,
  ``RL``) has its own complex flux conjugated too. Several sources or frequency setups in one file are
  refused.
* **Damaged files.** A truncated or corrupt gzip, ``.npz`` or FITS file, and one with
  no samples, is refused by name. A UVFITS cut off exactly between two of its tables
  cannot be told from one that never had the rest.
* **Memory.** The whole file is read into memory as float64: about nine times
  the file's size for a UVFITS (203 MB at the peak for a 22 MB file).

**Sign.** The container, and §7's forward model, use ``V = integral of I
exp(-2 pi i (u x + v y))`` with ``x`` east and ``y`` north. CASA's visibilities
follow the opposite sign, ``exp(+2 pi i (u x + v y))`` with the ``(u, v)`` it stores,
and ``exportuvfits`` changes neither, so they must be conjugated on reading: read
as they stand, an off-centre source is fitted at its mirror position through the
phase centre. **A UVFITS file that CASA wrote is read natively**: its ``ORIGIN``
card names CASA, and the reader conjugates it with no keyword. This was checked
with CASA 6.4.4 and 6.7.6 on simulated sources at known offsets and on ALMA data
against CASA's own image (``tests/interferometry/test_uvtable_casa.py``).

No other file says which sign it has, so say it with ``convention=``, in any format:

* ``convention="casa"``: ``exp(+2 pi i (u x + v y))``. This is also the sign that
  ``frank`` and ``galario`` use (``frank``'s ``io.py`` and ``geometry.py``,
  ``galario``'s ``galario.cpp``), so it is the one for tables made for them. On a
  UVFITS whose header does not name CASA it does all that the header would,
  the flux unit above included.
* ``convention="ampere"``: ``exp(-2 pi i (u x + v y))``, taken as it stands.

With neither a keyword nor CASA's header the values are read as they stand, with a
warning. ``conjugate=True`` or ``False`` is the switch underneath, for a file that
neither name describes; a pair that contradicts itself, such as
``convention="casa", conjugate=False``, is refused. A keyword always wins over the
header, and warns when it contradicts CASA's. ``data.meta`` records ``conjugated``,
``convention`` and, in ``convention_source``, what settled it (``"header"``,
``"convention"``, ``"conjugate"`` or ``"unstated"``).

To check a file from elsewhere, make the dirty image of a source whose offset from
the phase centre you know (or compare with the image CASA makes of the same data)
and see where the peak falls:

.. code-block:: python

    import numpy as np
    from ampere.interferometry import read_uvtable

    data = read_uvtable("source.uvfits", stokes="I")
    mas = np.pi / (180 * 3600 * 1000)
    offsets = np.arange(-500, 501, 10)  # mas; choose the step to suit the beam
    good = np.flatnonzero(~data.mask)[:: max(1, data.n_samples // 2000)]
    u_, v_ = data.u.values[good], data.v.values[good]
    weighted = data.visibility[good] / data.uncertainty[good] ** 2
    image = np.array(
        [
            (np.exp(2j * np.pi * mas * (np.outer(offsets, u_) + y * v_)) @ weighted).real
            for y in offsets
        ]
    )
    north, east = np.unravel_index(image.argmax(), image.shape)
    print(f"brightest at {offsets[east]} mas east, {offsets[north]} mas north")

If the source comes out at minus its offset, the other convention is the right one.

**Before trusting a new file**, check:

1. the units of ``u`` and ``v`` (the longest baseline should match the array's);
2. the sign, as above;
3. the weights, against the scatter of the data (a reduced chi-square near one
   over the number of channels is the missing ``WEIGHT_SPECTRUM`` above);
4. the counts of masked samples in ``data.meta``.

The next modalities follow the same shape when their first readers land: an
``ampere.astrometry`` or ``ampere.image`` package that re-exports its kinds
and reference pieces by name, one module per file format, and a section like
this one on its page.

Two real binaries, against a published answer (W8.36)
-----------------------------------------------------

Everything the reader was checked on above is either simulated or compared with
itself. ``examples/vlti_binary``
(:download:`data.py <../../examples/vlti_binary/data.py>`,
:download:`study.py <../../examples/vlti_binary/study.py>`,
:download:`__main__.py <../../examples/vlti_binary/__main__.py>`) fits two binaries
that a telescope observed and another group published: **KW Hya** and **NN Del**,
eclipsing binaries resolved by PIONIER, the VLTI's four-telescope H-band combiner.
Each star has two calibrated files from one night, from the ESO archive, in
``tests/data`` (its README has the credit and the licence): 72 squared
visibilities and 48 closure phases per star. The reference is Table 1 of Gallenne
et al. (2019, *A&A* 632, A31, `arXiv:1910.03393
<https://arxiv.org/abs/1910.03393>`_), whose authors fitted the same observations
with CANDID. ::

    python -m examples.vlti_binary --published                       # no fit
    python -m examples.vlti_binary --split                           # by file, no sampling
    python -m examples.vlti_binary                                   # emcee
    python -m examples.vlti_binary --backend jax --arms independent  # NUTS

**The conventions agree.** The paper's offsets are the secondary's position
relative to the primary, east and north, and its flux ratio is the secondary's
flux over the primary's. ``Binary`` says the same with a separation, a position
angle east of north and a ``flux_ratio``.

**The composition** is §4's, with a second file: one ``Binary`` on one ``sky``
channel, and four datasets (two of squared visibilities with a Gaussian family,
two of closure phases with a von Mises one), so both files constrain one
companion. The priors are the same for both stars and know nothing of the paper:
0.5 to 6 mas in separation, the whole circle in position angle, and 0.05 to 0.98
in flux ratio. The noise models are

* *independent*: the files' errors as they are;
* *flexible*: a Matérn-3/2 process over ``(u, v)`` on each file's squared
  visibilities, on top of those errors;
* *flexible, phases*: the same, and a latent process on each file's closure phases
  (:ref:`below <interferometry-latent-phases>`), which needs a gradient, so
  the reference backend cannot run it.

**The test was fixed before the fits**: the median offset must lie within 0.02 mas
of the published one, for both stars. The flux ratio is reported and not tested.

.. list-table:: KW Hya
   :header-rows: 1

   * - Noise model
     - Backend
     - Engine and budget
     - Wall time (s)
     - Worst R-hat
     - Smallest bulk ESS
     - East (mas)
     - North (mas)
     - From the paper (mas)
     - Flux ratio
     - Its difference (sigma)
   * - *Gallenne et al. 2019*
     - –
     - –
     - –
     - –
     - –
     - 1.332
     - 0.365
     - –
     - 0.460 ± 0.002
     - –
   * - independent
     - reference
     - emcee, 32 x 2000 after 500
     - 311
     - 1.022
     - 1588
     - 1.3339 (+0.0018, -0.0018)
     - 0.3734 (+0.0030, -0.0031)
     - 0.0086
     - 0.461 (+0.002, -0.002)
     - +0.55
   * - independent
     - reference
     - dynesty, 400 live points
     - 575
     - –
     - –
     - 1.3339 (+0.0017, -0.0019)
     - 0.3734 (+0.0030, -0.0031)
     - 0.0086
     - 0.461 (+0.002, -0.002)
     - +0.57
   * - independent
     - torch
     - NUTS, 2 x 500 after 300
     - 266
     - 1.007
     - 349
     - 1.3339 (+0.0017, -0.0016)
     - 0.3732 (+0.0031, -0.0028)
     - 0.0084
     - 0.461 (+0.002, -0.002)
     - +0.55
   * - independent
     - jax
     - NUTS, 4 x 1000 after 500
     - 157
     - 1.003
     - 1434
     - 1.3339 (+0.0017, -0.0018)
     - 0.3735 (+0.0030, -0.0030)
     - 0.0087
     - 0.461 (+0.002, -0.002)
     - +0.51
   * - flexible
     - reference
     - emcee, 32 x 2000 after 500
     - 321
     - 1.076
     - 293
     - 1.3417 (+0.0044, -0.0040)
     - 0.3789 (+0.0037, -0.0036)
     - 0.0170
     - 0.447 (+0.007, -0.007)
     - -1.93
   * - flexible [#thin]_
     - torch
     - NUTS, 2 x 500 after 300
     - 1257
     - 1.038
     - 60
     - 1.3420 (+0.0041, -0.0039)
     - 0.3789 (+0.0038, -0.0038)
     - 0.0172
     - 0.446 (+0.007, -0.007)
     - -2.07
   * - flexible
     - jax
     - NUTS, 4 x 1000 after 500
     - 591
     - 1.009
     - 296
     - 1.3414 (+0.0043, -0.0039)
     - 0.3787 (+0.0039, -0.0036)
     - 0.0166
     - 0.447 (+0.006, -0.007)
     - -1.87
   * - flexible, phases [#thin]_
     - jax
     - NUTS, 4 x 1000 after 500
     - 629
     - 1.056
     - 91
     - 1.3366 (+0.0057, -0.0046)
     - 0.3637 (+0.0073, -0.0060)
     - 0.0047
     - 0.447 (+0.009, -0.008)
     - -1.44

.. list-table:: NN Del
   :header-rows: 1

   * - Noise model
     - Backend
     - Engine and budget
     - Wall time (s)
     - Worst R-hat
     - Smallest bulk ESS
     - East (mas)
     - North (mas)
     - From the paper (mas)
     - Flux ratio
     - Its difference (sigma)
   * - *Gallenne et al. 2019*
     - –
     - –
     - –
     - –
     - –
     - 0.113
     - 4.637
     - –
     - 0.590 ± 0.004
     - –
   * - independent
     - reference
     - emcee, 24 x 1500 after 400
     - 1116
     - 1.031
     - 785
     - 0.1096 (+0.0032, -0.0031)
     - 4.6479 (+0.0049, -0.0046)
     - 0.0115
     - 0.580 (+0.003, -0.003)
     - -1.85
   * - independent
     - reference
     - dynesty, 400 live points
     - 2079
     - –
     - –
     - 0.1098 (+0.0031, -0.0032)
     - 4.6484 (+0.0050, -0.0050)
     - 0.0118
     - 0.580 (+0.004, -0.003)
     - -1.84
   * - independent
     - torch
     - NUTS, 2 x 400 after 250
     - 2318
     - 1.008
     - 199
     - 0.1095 (+0.0030, -0.0029)
     - 4.6484 (+0.0047, -0.0052)
     - 0.0119
     - 0.580 (+0.003, -0.003)
     - -1.89
   * - independent
     - jax
     - NUTS, 4 x 1000 after 500
     - 1312
     - 1.002
     - 986
     - 0.1097 (+0.0031, -0.0032)
     - 4.6481 (+0.0050, -0.0049)
     - 0.0116
     - 0.580 (+0.003, -0.004)
     - -1.78
   * - flexible [#same]_
     - reference
     - emcee, 32 x 4000 after 1500
     - 1958
     - 1.094
     - 253
     - 0.1102 (+0.0036, -0.0035)
     - 4.6481 (+0.0054, -0.0051)
     - 0.0115
     - 0.579 (+0.004, -0.004)
     - -1.91
   * - flexible [#no]_
     - torch
     - NUTS, 2 x 400 after 250
     - 7433
     - 1.147
     - 11
     - 0.1103 (+0.0036, -0.0038)
     - 4.6475 (+0.0056, -0.0051)
     - 0.0108
     - 0.580 (+0.004, -0.004)
     - -1.80
   * - flexible [#same]_
     - torch
     - emcee, 32 x 4000 after 1500
     - 4431
     - 1.094
     - 253
     - 0.1102 (+0.0036, -0.0035)
     - 4.6481 (+0.0054, -0.0051)
     - 0.0115
     - 0.579 (+0.004, -0.004)
     - -1.91
   * - flexible [#thin]_
     - jax
     - NUTS, 4 x 500 after 300
     - 1708
     - 1.057
     - 61
     - 0.1103 (+0.0033, -0.0037)
     - 4.6480 (+0.0049, -0.0048)
     - 0.0113
     - 0.579 (+0.004, -0.004)
     - -1.91

Each interval is from the 16th to the 84th percentile. R-hat and the bulk
effective sample size (ESS) are the worst over every sampled parameter, the
Gaussian processes' own included. dynesty's draws are not a chain and have
neither. The sigma of a flux ratio is the posterior's standard deviation and the
paper's error added in quadrature. Wall times are of one shared desktop machine
with other work running, so read them as orders of magnitude.

.. [#thin] An ESS below 100: enough to place a median roughly, too little for a tail
   or for the last digits.
.. [#no] **Not converged** (R-hat above 1.1). The row is shown because it was run; it
   is not evidence, and nothing below rests on it.
.. [#same] The same seed on the same density, so the two rows agree to every figure.
   They check torch's lowering and are not two opinions on the star.

**Every arm that converged passes**, and that is every row but the marked torch one.
Under independent noise the four samplers agree with one another to better than 0.001
mas in each coordinate, and put KW Hya's companion 0.009 mas and NN Del's 0.012 mas
from the published positions. The nested sampler, which was told nothing about where to
look, finds the same place. The flux ratios agree within 2.1 sigma throughout; NN
Del's is low by 1.8 to 1.9 sigma in every arm. **KW Hya's pass needs both its files**:
one of them alone would fail, as the next tables show.

**Why the tolerance is in mas.** PIONIER's wavelength scale is known to 0.35 per cent,
and an error in it stretches every offset by as much: 0.005 mas for KW Hya and
0.016 mas for NN Del, most of the tolerance. The paper says that it added this term to
both axes of its error ellipses, yet one printed axis of each star is smaller: 0.003 of
KW Hya's 0.008 and 0.003 mas, and 0.008 of NN Del's 0.008 and 0.017. Taken at its word,
KW Hya's ellipse puts the least-squares fit three sigma away. The archive's reduction
need not be the one the paper used, either. Both fits do lie outward of the paper's
position, by 0.29 per cent for KW Hya and 0.24 for NN Del, so a common difference of
scale would account for nearly all of NN Del's offset and half of KW Hya's. That is a
suggestion and not a finding, and it means that this test catches a wrong sign, axis or
unit, not a wavelength scale that is out by a third of a per cent.

**KW Hya's two files disagree with each other.** They were taken 26 minutes apart. Each
row here is a least-squares fit (``--split``) with one shared width; the errors are
formal, from the files' own, and a distance in bold is outside the tolerance.

.. list-table:: KW Hya, least squares on each file and observable
   :header-rows: 1

   * - File
     - Observables
     - East (mas)
     - North (mas)
     - From the paper (mas)
     - Flux ratio
     - Chi-square per sample
   * - 1 and 2
     - both
     - 1.3338 ± 0.0018
     - 0.3734 ± 0.0031
     - 0.0086
     - 0.461 ± 0.002
     - 0.936
   * - 1 and 2
     - squared visibilities
     - 1.3359 ± 0.0044
     - 0.3570 ± 0.0068
     - 0.0089
     - 0.462 ± 0.002
     - 0.552
   * - 1 and 2
     - closure phases
     - 1.3480 ± 0.0054
     - 0.3837 ± 0.0041
     - **0.0246**
     - 0.437 ± 0.008
     - 1.079
   * - 1
     - both
     - 1.3371 ± 0.0022
     - 0.3894 ± 0.0043
     - **0.0250**
     - 0.462 ± 0.002
     - 0.653
   * - 1
     - squared visibilities
     - 1.3429 ± 0.0054
     - 0.3607 ± 0.0093
     - 0.0117
     - 0.463 ± 0.002
     - 0.239
   * - 1
     - closure phases
     - 1.3531 ± 0.0081
     - 0.4037 ± 0.0057
     - **0.0441**
     - 0.436 ± 0.010
     - 0.203
   * - 2
     - both
     - 1.3287 ± 0.0029
     - 0.3578 ± 0.0044
     - 0.0079
     - 0.461 ± 0.003
     - 0.643
   * - 2
     - squared visibilities
     - 1.3239 ± 0.0078
     - 0.3524 ± 0.0101
     - 0.0150
     - 0.463 ± 0.004
     - 0.723
   * - 2
     - closure phases
     - 1.3441 ± 0.0092
     - 0.3665 ± 0.0067
     - 0.0122
     - 0.431 ± 0.015
     - 0.334

.. list-table:: NN Del, least squares on each file and observable
   :header-rows: 1

   * - File
     - Observables
     - East (mas)
     - North (mas)
     - From the paper (mas)
     - Flux ratio
     - Chi-square per sample
   * - 1 and 2
     - both
     - 0.1097 ± 0.0032
     - 4.6482 ± 0.0049
     - 0.0117
     - 0.580 ± 0.004
     - 0.775
   * - 1 and 2
     - squared visibilities
     - 0.1103 ± 0.0050
     - 4.6423 ± 0.0073
     - 0.0059
     - 0.583 ± 0.005
     - 0.680
   * - 1 and 2
     - closure phases
     - 0.1086 ± 0.0048
     - 4.6541 ± 0.0070
     - 0.0176
     - 0.576 ± 0.005
     - 0.887
   * - 1
     - both
     - 0.1125 ± 0.0059
     - 4.6541 ± 0.0107
     - 0.0171
     - 0.573 ± 0.007
     - 0.852
   * - 1
     - squared visibilities
     - 0.1132 ± 0.0087
     - 4.6587 ± 0.0128
     - **0.0217**
     - 0.575 ± 0.008
     - 0.694
   * - 1
     - closure phases
     - 0.1209 ± 0.0099
     - 4.6443 ± 0.0211
     - 0.0107
     - 0.559 ± 0.016
     - 0.968
   * - 2
     - both
     - 0.1075 ± 0.0038
     - 4.6471 ± 0.0055
     - 0.0115
     - 0.583 ± 0.004
     - 0.645
   * - 2
     - squared visibilities
     - 0.1080 ± 0.0061
     - 4.6347 ± 0.0090
     - 0.0055
     - 0.588 ± 0.006
     - 0.574
   * - 2
     - closure phases
     - 0.1049 ± 0.0055
     - 4.6559 ± 0.0075
     - **0.0206**
     - 0.579 ± 0.006
     - 0.617

.. list-table:: Each file sampled alone, with independent noise
   :header-rows: 1

   * - Star
     - File
     - Backend
     - Engine and budget
     - Wall time (s)
     - Worst R-hat
     - Smallest bulk ESS
     - East (mas)
     - North (mas)
     - From the paper (mas)
     - Flux ratio
     - Its difference (sigma)
   * - KW Hya
     - 1
     - reference
     - emcee, 32 x 2000 after 500
     - 208
     - 1.023
     - 1518
     - 1.3371 (+0.0022, -0.0022)
     - 0.3893 (+0.0045, -0.0043)
     - **0.0248**
     - 0.462 (+0.002, -0.002)
     - +0.66
   * - KW Hya
     - 2
     - reference
     - emcee, 32 x 2000 after 500
     - 180
     - 1.031
     - 1136
     - 1.3287 (+0.0029, -0.0029)
     - 0.3579 (+0.0044, -0.0043)
     - 0.0079
     - 0.461 (+0.003, -0.003)
     - +0.19
   * - NN Del
     - 1
     - reference
     - emcee, 32 x 2000 after 500
     - 653
     - 1.024
     - 1392
     - 0.1124 (+0.0060, -0.0057)
     - 4.6538 (+0.0108, -0.0114)
     - 0.0168
     - 0.573 (+0.007, -0.007)
     - -2.13
   * - NN Del
     - 2
     - reference
     - emcee, 32 x 2000 after 500
     - 667
     - 1.023
     - 1260
     - 0.1076 (+0.0037, -0.0040)
     - 4.6468 (+0.0054, -0.0054)
     - 0.0112
     - 0.584 (+0.004, -0.004)
     - -1.16

*File 1 alone fails the test*, at 0.025 mas, by least squares and by emcee alike; file
2 alone is 0.008 mas away. The files are 0.032 mas apart in the north, 5.1 of their
formal sigmas (chi-square 34.6 for three parameters). The orbit does not explain it: the
paper's elements move the companion by 0.005 mas between the two, almost all of it
east. Nor is it one observable against the other everywhere. In file 1 the squared
visibilities and the closure phases disagree (26.2 for three), with the closure phases
alone 0.044 mas from the paper; in file 2 they do not (4.4). So file 1's closure phases
stand out, and the joint fit's 0.009 mas is an average of two discrepant files, with
an interval that does not show it. The files do not say why; a calibration error is the
obvious guess and only that. NN Del's files agree with each other (3.2 for three), and
so do its observables. Two of its rows are in bold too, but
each holds a third of the data or less, and their own errors are 0.006 to 0.013 mas.

**That is also why the flexible likelihood moves KW Hya.** The *flexible* arm lets the
squared visibilities be wrong and takes the closure phases at their word. Its process is
larger on file 2's squared visibilities (a median amplitude of 0.028, 0.017 to 0.045) than
on file 1's (0.011, 0.006 to 0.021), so what gives way is the data that hold the answer near the paper's, and what
gains is file 1's closure phases. The companion moves towards them, to 0.017 mas: inside
the tolerance with little to spare, with an interval twice as wide in the east and a
flux ratio two sigma low. When the closure phases may be wrong too, the process on file
1's has a median amplitude of 0.049 rad (0.033 to 0.069) and the one on file 2's 0.007
(0.002 to 0.021), and the companion comes back to within 0.005 mas of the published place. The likelihood picks
out the same closure phases as the fits by file do, without being told there are two
files that disagree; that arm's ESS is 91, so read its digits loosely. A flexible
likelihood on *some* of the data is not automatically the safer choice: it hands the
answer to the data it still trusts. NN Del has no such conflict, and does not move.

**The flexible rows mix slowly.** The Gaussian processes' amplitudes and length scales
are barely constrained by 36 samples a file, and the chains wander in them. At an ESS
of 60 a median is known to about a sixth of a posterior sigma, and a tail hardly at all.
NN Del's NUTS row on torch has an ESS of 11 after two hours; the row to read for that
backend is emcee's, on the same torch density. NN Del's two flexible emcee rows are
second runs, made because shorter ones stopped at an R-hat of 1.24 and 1.14; the medians
moved by 0.0003 mas at most. The *flexible, phases* arm was run on jax for KW Hya only.
The test suite holds the three backends' log posteriors to one another at a point, to
nine figures, for the first two noise models and both stars.

**A mirrored companion is rejected outright.** Put on the opposite side of the
primary, the published companion scores a chi-square of 4071 per closure phase
for KW Hya and 938 for NN Del, against 1.61 and 1.05 on the right side; the
squared visibilities, which have no phase, do not change at all. The same
happens if the flux ratio is inverted instead (4071 and 938 again), because
naming the other star the primary *is* a mirror. A failure on these files alone
could therefore mean a wrong sign in the reader or swapped components. The 2008
contest's file, whose truth is stated from the bright component to the faint
one, tells the two apart, and the test suite scores it next to these.

**What one shared width costs.** The paper gives the two stars two
limb-darkened diameters, held fixed (0.228 and 0.159 mas for KW Hya; 0.115 and 0.084 for NN
Del). ``Binary`` gives them one Gaussian width, also fixed: here the width whose
visibility matches the flux-weighted mean square of two uniform discs of those
diameters, 0.123 and 0.062 mas. (The weight is the paper's fitted flux ratio, so one of
its results does enter; any weight from 0.05 to one moves the offset by 0.0002 mas at
most.) With two widths, the published parameters score 0.607 per squared
visibility and 1.664 per closure phase for KW Hya, as an independent script
finds with the paper's discs; with one, 0.644 and 1.614. At the best fit the
shared width moves KW Hya's companion by 0.001 mas, a twentieth of the
tolerance, and its flux ratio from 0.459 to 0.461; NN Del's stars are too small
for it to matter (0.0001 mas and 0.0004).

**Two things to copy into a fit of your own.** First, *give a compact source its own
even grid, and do not let it adopt the instruments'*. Both ways of not doing so fail
without a warning. Every number here is the largest error in a squared visibility at the
published position, against the closed form; the files' own errors are about 0.02.

* *The adopted grid at the default* ``oversampling=1`` is far too coarse. The
  baselines ask for pixels of about 1 mas, and these stars' Gaussians have a sigma of 0.05
  and 0.03 mas, so the model falls between the pixels. The error is **0.99** for KW Hya
  and **1.3e4** for NN Del, and KW Hya's chi-square at the published answer is 1205 per
  squared visibility instead of 0.64. One file is enough for an error of 0.99 on
  either star; NN Del's larger one takes both.
* *A finer* ``oversampling`` *cures one dataset and not several.* With pixels of about
  1.3 sigma or finer, one dataset's error is 4e-4 or less. Files whose baselines differ ask for slightly
  different steps, and the negotiated grid is the union of their requests, which is
  unevenly spaced: with a star's four datasets the error is **3e-4 to 1.1e-2**, and it
  does not fall steadily as ``oversampling`` rises. A fit still runs, with a
  prediction wrong by up to half an error bar.

Until ampere merges such requests into one even grid, fit several OIFITS files as
``study.build_problem`` does: build the model with ``Binary.on_field(...,
adopt_grid=False)``, a field of at least twice the largest separation, and enough pixels
that the step is at most 1.25 of the narrowest component's sigma (its ``component_fwhm``
over 2.355). The error is then 2e-5 or less here. Check it by doubling the number of
pixels: the predictions should not change. Second, *look for the companion before sampling*. The
likelihood has a maximum at every fringe, and a chain started from the prior stays
at the one it lands on. ``study.find_companion`` scores a grid of offsets first,
as CANDID does, and the chains start at its best. Their R-hat then says that
they agree about that maximum, not that there is no other: for that, the grid and
the nested-sampling rows, which draw from the whole prior, are the evidence.

Three engines, as the item asked
-----------------------------------

``examples/interferometry/study.run`` dispatches on the problem's own
backend, exactly as :mod:`examples.m2_misspecification.study` does: emcee on
the reference backend (every number above), NUTS on torch through
:class:`~ampere.inference.NUTSEngine` (``tests/interferometry/test_engines.py``
fits both the "correct" and "flexible" arms at a smoke budget — the composite
model's ``native_grid``/``native_flux`` surface, exercised), and
:class:`~ampere.inference.SBIEngine` for neural posterior estimation on the
"flexible" arm, with ``layout="set"`` (a complex, two-dataset container needs
it — W3.3's coordinate-value-mask encoding is the first thing that reaches a
visibility). Its calibration row quotes **TARP and the coverage curve**
rather than the marginal rank histograms' KS p-value, for
``tests/inference/test_interferometry.py``'s reason: a posterior correct in
each parameter's own margin and wrong about their correlation passes a
marginal test and fails TARP, which is the failure mode that matters for a
two-parameter fit whose parameters are exactly as correlated as a binary's
separation and flux ratio are.

.. _interferometry-latent-phases:

A latent GP on the closure phases (W5.1)
-------------------------------------------

A GP *added* to a wrapped observable does not marginalise in closed form, so
:class:`~ampere.core.GaussianProcessNoise` on
:class:`~ampere.core.ClosurePhases` is a **latent** composition: a phase
error ``f ~ GP(0, K)`` over the triangle geometry, and each observed closure
phase von Mises around ``model + f``. It landed at W5.1:

.. code-block:: python

    from ampere.backends import jax as backend

    kernel = backend.Matern32(
        st.halfnorm(scale=0.6), st.loguniform(1e7, 2e8), axes=("u1", "v1", "u2", "v2")
    )
    noise = backend.GaussianProcessNoise(kernel, backend.DenseGP())
    likelihood = Likelihood(VonMisesFamily(), noise)   # LATENT: N whitened values join theta

It is fitted **on the native path only** — NUTS or VI on the torch or jax
backend, through ``ampere.core.realise``. Every gradient-free engine refuses
it by name, because the engine would have to sample one latent value per
triangle. ``DenseGP`` is the solver: a closure phase sits at a point of the
four-dimensional ``(u1, v1, u2, v2)`` space, which has no ordering that makes
it one coordinate, so :class:`~ampere.core.QuasisepGP` is refused by name, as
it is on visibilities. A ``Product`` with a spectral block,
``Matern32(axes=("spectral_axis",))``, is the dispersed form.

``examples/interferometry/study.run_phase_calibration`` puts it on trial in
W4.4's shape: the two-dataset binary is simulated from the prior without a
disc, a fixed, smooth phase error of 0.6 rad (twelve times the per-triangle
uncertainty) is added to every replica's closure phases, and each replica is
refitted twice under NUTS on jax. The visibilities stay under independent
noise in both arms. Central-90 % coverage on ``(separation, flux_ratio)``,
twelve simulations, at the pinned seed:

.. code-block:: text

    rigid    [0.42, 0.08]   -- the error is invisible to it, so it drags the binary
    latent   [1.00, 1.00]   -- the latent absorbs the error, and the binary stays calibrated

At a second seed the figures are ``[0.25, 0.33]`` and ``[0.92, 0.92]``.
``tests/interferometry/test_phase_calibration.py`` pins the direction with
W4.4's own floor, ceiling and gap. Both arms take about three and a half
minutes on jax together, so the rows run under ``-m interferometry_full``.
Two measured choices are worth knowing about. First, with the visibilities
in the fit, a 0.25 rad error barely moves a rigid fit, because the
visibilities pin the binary and the phases lose the tug of war. Second, on
the closure phases alone the separation is determined poorly enough that
even the latent arm covered it only 0.58 and 0.67 of the time, so the pinned
arm keeps the visibilities.

The plots: a found limitation, lifted at W5.3
-----------------------------------------------

Four of the "six shipped plots" —
:func:`~ampere.results.plot_posterior_predictive`,
:func:`~ampere.results.plot_residuals`,
:func:`~ampere.results.plot_gp_localisation` and
:func:`~ampere.results.plot_anomaly_score` — read a stored group through
:func:`ampere.results._plotting.coordinate_of`, which used to need **exactly
one ordered coordinate axis** and refuse a "point kind with several axes" by
name, citing ``results.md`` §4 and ``DEVELOPMENT_PLAN.md`` §4.4/§4.8's own
staging — the plan's Phase 4 landed summary named this exact gap among what
it carried to Phase 5: multi-axis point kinds refused by four of the six
plots. Both of this study's kinds are exactly that — a
:class:`~ampere.core.VisibilitySet`
sample is a joint ``(u, v, spectral_axis)`` point with no natural order, and
a :class:`~ampere.core.ClosurePhases` sample five such coordinates. This was
not the complex-valued gap W4.2's own carried note anticipated ("W4.4's
figures must pick a component or modulus of the complex conditional mean")
— that note undersold it: even a real, single-component view of the same
data still had no ordered axis to plot against, because the refusal was
about the *coordinate*, not the *value type*.

**W5.3 lifts both halves.** The four renderers gain a ``coordinate=``
argument — an axis name, or a callable resolving one from the kind's own
axes — and ``coordinate_of`` resolves it in one place: the argument, if
given; else a **default** the kind itself may declare
(``FunctionSamples.PLOT_COORDINATE``, a ``ClassVar`` beside ``AXES``);
else a refusal naming the kind's own axes, unchanged in spirit from before.
:class:`~ampere.core.VisibilitySet` declares baseline length
(``hypot(u, v)``); :class:`~ampere.core.ClosurePhases` declares the longest
of its three baselines (the implied third, ``-(ij + jk)``, included) — both
default coordinates this study's figures now use without passing
``coordinate=`` at all. The complex-valued half gets its own answer:
``component="real"|"imag"|"abs"|"phase"``, threaded through
:func:`~ampere.results.derived.add_posterior_predictive`,
:func:`~ampere.results.derived.add_residuals` and
:func:`~ampere.results.derived.gp_localisation` alongside the plotting
functions themselves — this study's ``vis`` arm uses ``component="abs"``,
the visibility amplitude, the same view :meth:`~ampere.core.VisibilitySet.amplitude`
exposes on the container itself. A dataset with no default and no
``coordinate=`` still refuses, listing its axes; a complex dataset with no
``component=`` still refuses, naming the four choices — the guard did not
go away, it gained an escape hatch.

``examples/interferometry/figures.py`` now renders all six of the shipped
plots for every arm: the two posterior-only ones
(:func:`~ampere.results.plot_corner`, :func:`~ampere.results.plot_trace`)
as before, and the four data-coordinate ones for both ``vis`` (``component=
"abs"``) and ``t3`` (its default longest-baseline coordinate, no
``component=`` needed — closure phases are real). ``python -m
examples.interferometry --figures DIR`` (add ``--calibration`` for the
coverage figures) writes them; nothing is committed (ground rule 7).

**The transferable lesson for the next modality**: a multi-axis point set (an
interferometric visibility, a set of astrometric positions) needs its
default plotted coordinate stated somewhere a plot can find it without being
told each time — ``PLOT_COORDINATE`` is that "somewhere", and a kind that
declares nothing simply keeps asking its caller by name. Checking whether a
new kind wants one, and what its natural default is, is worth the two
minutes it costs.

A hazard the models here never raise: periodic models and prior width
-----------------------------------------------------------------------------

Every source model this page fits — a Gaussian, a uniform disc, a binary —
has a smooth, unimodal likelihood in its own parameters over any prior wide
enough to be "uninformative". Nothing here says what to do about a model
that is not, and :doc:`astrometry` §6 found one: a reflex orbit is
**periodic**, and a period prior wide enough to reach past the observed
epochs' own baseline is genuinely multi-modal — an emcee ensemble and a
multi-chain NUTS run both locked onto a spurious period and stayed there,
not because of slow mixing but because a chain that started near a real
second mode has no reason to leave it. **A modality whose model is periodic
(or otherwise genuinely multi-modal in its own right, independent of the
likelihood or noise machinery) needs its own discussion of prior width,
separate from the composition questions the rest of this page is about**:
two remedies, both now measured (**W5.15**, :doc:`astrometry` §6). The
cheap one is an informed prior centred on a value a periodogram or a
previous epoch has already suggested, not a search over decades hoping the
sampler finds the right one. The other is for when no such value is
available: nested sampling does not need to choose a mode at all, and
returns every alias as a separately-weighed one, evidence included — at
the cost of a real compute budget an ensemble or a gradient sampler never
pays (and never needs to, since they never see the other modes to weigh).
:doc:`astrometry` §6 has the measured table, the corner-plot description,
and the caveat the evidence comparison needs (two different priors on the
same data, not a check of which one is "right"). Check whether your new
modality's model has this shape before trusting a wide "uninformative"
prior to behave the way it does for every model on this page.

See also
------------

* :doc:`sed_composition` — the simple case this page cites throughout: one
  model, two instruments, one channel, no kind change and no complex
  container.
* :doc:`astrometry` — the second worked modality, built by following this
  page section by section; its closing section records where this page
  needed fixing, which is what W4.8 did.
* :doc:`m2_misspecification` — the flagship study this page's arms
  reproduce the *shape* of on a different observable: a correctly and an
  incorrectly specified model, with and without the flexible likelihood.
* ``docs/design/phase4_placement_memo.md`` §3.6-3.7 and §7.2 — the chromatic
  argument in full, and the worked composition this page's §4 is drawn from.
