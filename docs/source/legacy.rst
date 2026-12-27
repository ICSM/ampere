The legacy API: kept, frozen, and where it lives
=================================================

Ampere's first API — the ``Spectrum``/``Photometry`` data classes, the
``Model`` base class and its subclasses, the ``ampere.infer`` searches and
their post-processors — produced the published science, and it stays.
This page is the policy: what "kept" and "frozen" mean, where the code now
lives, and the one rule that applies to v2's own deprecations instead.

Where it lives
--------------

Since W6.0 the legacy code is one subpackage, :mod:`ampere.legacy`:
``ampere.legacy.data``, ``ampere.legacy.models``, ``ampere.legacy.infer``,
``ampere.legacy.utils`` and ``ampere.legacy.logger``. A legacy script gets
its whole old surface under one name with a single substitution::

    from ampere import legacy as ampere

    spec = ampere.data.Spectrum(...)        # was ampere.data.Spectrum
    search = ampere.infer.emceesearch.EmceeSearch(...)

**The old top-level names still import.** ``import ampere.data``,
``from ampere.models import Model``, ``from ampere.infer.sbi import SBI_SNPE``
and ``ampere.utils.pyphot_compat`` all keep working, with no warning and no
removal date: they are aliases, resolved on first import to the module under
:mod:`ampere.legacy`. The alias and the target are the *same* module object,
so ``ampere.data is ampere.legacy.data`` and a class's ``__module__``,
its repr and any pickle of it say ``ampere.legacy.data``. Prefer the
``ampere.legacy`` spelling in new writing; the old names are kept for the
scripts that already exist.

**One thing the substitution does not carry is the package path.**
``ampere.legacy.__file__`` is the subpackage's own ``__init__.py``, so a
script that locates the filter library as
``ampere.__file__.strip("__init__.py") + "ampere_allfilters.hd5"`` — the
minimal working examples do — looks one directory too deep once ``ampere``
is bound to ``ampere.legacy``, and pyphot reports the first filter name as
missing. Keep a plain ``import ampere`` for that line, or locate the file
by package name, which works under either binding::

    from importlib.resources import files

    libname = str(files("ampere") / "ampere_allfilters.hd5")

``import ampere`` itself no longer loads any of this. It binds the version
and licence attributes and installs the aliases; the legacy modules and
their dependencies are imported the first time one of them is named. v2's
namespaces — :mod:`ampere.core`, :mod:`ampere.backends`,
:mod:`ampere.inference`, :mod:`ampere.results` — are likewise imported
only when asked for.

What "kept" means
------------------

* **Indefinitely.** There is no removal scheduled, no deprecation warning,
  and no date after which a legacy import stops working. Ruled at Phase 6
  (D1 (b), 2026-09-28) over the alternatives of a deprecation interval or
  a removal at the beta: the published science was produced with this
  code, and every script that reproduces it should keep running.
* **Documented as legacy.** The reference stays on the site
  (:doc:`ampere.legacy`), under its own heading, with the banner that says
  what it is. Its docstrings pre-date the project's conventions and render
  with warnings that are left alone rather than fixed in place.
* **Tested.** The characterisation suite (``tests/characterisation``, the
  ``test-characterisation`` pixi task) runs the minimal working examples
  end to end on the frozen code, and is what "legacy still works" means.
  It runs on every release.

What "frozen" means
--------------------

* **Unchanged.** No new features, no refactors, no renames, no style or
  typing passes. The only edits are the mechanical relocation above and
  bug fixes that are **a line** — never a behaviour change, and each with
  a characterisation row that would have caught the bug.
* **It implements none of the v2 contracts.** A legacy ``Model`` is not an
  :class:`ampere.core.Model`; a legacy search is not an
  :class:`ampere.inference.Engine`; a legacy ``Photometry`` is not a
  :class:`~ampere.core.Dataset`. The two halves do not interoperate, and a
  fit is built entirely on one side or the other. :doc:`migrating` maps
  each legacy piece to the v2 piece that plays its role.
* **Its dependencies are its own.** A package only the legacy code needs
  is installed by the extra that names it and imported only when the
  legacy module that uses it is; a missing optional dependency never blocks
  ``import ampere`` or any v2 namespace (``tests/test_imports.py`` holds
  the package to this).

Known defects, documented and not fixed
----------------------------------------

Frozen means a defect whose fix would change the behaviour of existing
scripts is recorded here and left. The known ones:

* **The kernel truncation of** ``ampere.data.Spectrum`` **can make the
  covariance matrix indefinite.** ``Spectrum.cov`` builds
  :math:`C_{ij} = \sigma_i \sigma_j (\delta_{ij} + w\, m_{ij})` with
  :math:`m` a squared-exponential correlation matrix, and to save work sets
  every correlation below ``covarianceTruncation`` (default ``1e-3``) to
  zero. A truncated squared-exponential matrix is not guaranteed to be
  positive semi-definite, so for a large amplitude :math:`w` at a length
  scale of many pixels :math:`C` acquires negative eigenvalues. The only
  check is the sign of the determinant, which an even number of negative
  eigenvalues passes, and the likelihood is then unbounded: a sampler runs
  away to enormous log-probabilities and meaningless parameters with no
  error raised. An odd number fails the check instead, and the
  likelihood returns minus infinity, so those regions of the
  hyperparameter space are excluded without a message; and
  ``Spectrum.simulate`` draws its noise from the same matrix, where numpy
  warns and continues, so a simulation-based fit trains on noise with the
  wrong variance. Measured on a 200-point spectrum (the misspecification
  study of the ampere paper's Sect. 3.1): positive definite up to
  :math:`w \sim 100` at a length scale of 23 pixels, four negative
  eigenvalues at :math:`w = 361`.

  The default amplitude prior (half-normal, scale 0.2) keeps a fit far from
  that regime. **If you widen** ``covWeightPrior``\ **, pass**
  ``covarianceTruncation=0.0`` to ``Spectrum``: nothing is truncated and the
  matrix is positive definite for every :math:`w \ge 0`. Give the prior's
  scale as a float: an integer, or a frozen scipy distribution such as
  ``halfnorm(scale=25.)``, is silently ignored and the default scale of 0.2
  used. **To check a fit already made**, call ``spec.cov([w, l])`` at
  amplitude and length-scale values the sampler returned and look at
  ``numpy.linalg.eigvalsh(spec.covMat)[0]``: a negative value means the fit
  visited the indefinite regime and should be re-run with the truncation
  off. The v2 solvers
  (:class:`ampere.core.DenseGP`, :class:`ampere.core.QuasisepGP`) do not
  truncate and are not affected.

* **The** ``F_lambda`` **to** ``F_nu`` **constant of** ``QuickSEDModel`` **is ten
  times too large.** ``ampere/legacy/models/QuickSED.py`` (line 147) converts
  :math:`F_\lambda` in erg s\ :sup:`-1` cm\ :sup:`-2` Å\ :sup:`-1` to
  :math:`F_\nu` in Jy as ``3.34e5 * wavelength**2``, with the wavelength in
  ångström. Since :math:`F_\nu = F_\lambda \lambda^2 / c` and 1 Jy is
  :math:`10^{-23}` erg s\ :sup:`-1` cm\ :sup:`-2` Hz\ :sup:`-1`, the constant
  is :math:`10^{23} / c = 3.34 \times 10^4`, so the model's photospheric
  :math:`F_\nu` comes out a factor of ten high. The dust term does not use it.
  It affects anything built on ``QuickSEDModel``, which in this repository is
  ``examples/star_disc.py``; that script also repeats the constant
  (line 104) to synthesise its Gaia-RVS spectrum, and
  ``examples/examples_paper/phoenixstar.py`` carries its own copy in the same
  way. In all of these the luminosity is a free parameter that multiplies the
  whole photosphere, so it absorbs the factor. It does so together with the
  second division by :math:`4\pi d^2` (:ref:`migrating-twin-star-disc`), which
  works the other way: the legacy photosphere is :math:`10 / 4\pi \approx
  0.80` of the correct one at a given luminosity, and a luminosity fitted with
  it is :math:`4\pi / 10 \approx 1.26` times the physical one. **Do not read
  the fitted luminosity as physical**, and note that any prior limits on it
  apply to the biased value. The v2 twins (``examples/phoenix_star``,
  ``examples/star_disc``) use ``3.34e4``.

* ``examples/star_disc.py`` **applies the luminosity twice to its synthetic
  Gaia-RVS spectrum.** The bolometric scale already contains it
  (``10 ** theta[0]``, with ``theta[0] = np.log10(1.216)``), and the spectrum is
  then resampled from ``1.216 * fl``. The synthetic spectrum is therefore 1.216
  times brighter than the star it is meant to be, an offset of 0.085 in log10
  against that spectrum's calibration prior of width 0.10. The twin applies it
  once.

v2's own deprecations are a separate rule
-------------------------------------------

The policy above is about the legacy code. Names that **v2** deprecates —
a helper renamed, a keyword replaced — follow the ordinary rule instead:
the old name keeps working through a :class:`DeprecationWarning` that
names the replacement and the version the old name is removed in, and it
is removed at **1.0.0 final**. Deprecations made during the beta are
therefore gone at 1.0.0; nothing deprecated after 1.0.0 is removed before
the next major version. The current list:

* :func:`ampere.core.regularised_horseshoe` → :func:`ampere.core.shrinkage_horseshoe`
  (renamed at W5.27; removed at 1.0.0 final).

The examples
------------

The legacy examples under ``examples/`` — the minimal working examples and
their engine variants, ``NGC6302``, the modified blackbody, the PHOENIX
star, the carbon star, the star-plus-disc model — stay exactly as they
are and keep running on the legacy code; the minimal working examples are
the characterisation suite's anchors. Each gains a **v2 twin** beside it
(the same model, data and question written against :mod:`ampere.core`),
and the migration guide links the pairs as its side-by-side material.
