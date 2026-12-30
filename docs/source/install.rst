Installing AMPERE
=================

Ampere runs on **Python 3.12, 3.13 and 3.14**; those are the versions CI
tests (the 3.11 floor was raised on 2026-09-22: the results layer needs
arviz 1.x, which needs 3.12).

Ampere has three names. The **distribution** you install is
``ampere-astro``; the **import** name is ``ampere``; the **documentation** is
at `ampere.readthedocs.io <https://ampere.readthedocs.io/>`_. (The PyPI name
``ampere`` belongs to an unrelated package.)

From PyPI
---------

In a clean virtual environment (conda, venv, uv — whichever you prefer):

.. code-block:: console

    $ python -m venv .venv && source .venv/bin/activate
    $ pip install ampere-astro

That gives you the **base install**, which is a complete fitting environment
rather than a stub: the reference backend, the whole of :mod:`ampere.core`
including the flexible GP likelihood and its exact O(N) solver, the
gradient-free engines, and :mod:`ampere.results`.

Add extras in the usual way — the quotes stop your shell reading the
brackets:

.. code-block:: console

    $ pip install "ampere-astro[torch]"
    $ pip install "ampere-astro[jax]"
    $ pip install "ampere-astro[all]"

The ``1.0.0b2`` beta is a pre-release: ``pip install ampere-astro`` installs
it while there is no final release, and ``pip install --pre ampere-astro``
picks up later betas once a final release exists.

From a clone (contributors)
---------------------------

To work on ampere itself, or to run its test suites, examples and
documentation build, install from a clone of the repository:

.. code-block:: console

    $ git clone https://github.com/ICSM/ampere.git
    $ cd ampere

With pixi (recommended)
~~~~~~~~~~~~~~~~~~~~~~~

`pixi <https://pixi.sh>`_ is the supported route for a clone: it builds the
whole environment — the interpreter included — from ``pyproject.toml`` and the
committed lock file, so everyone gets the same package set. With only pixi
installed:

.. code-block:: console

    $ pixi install -e dev

That is the daily-use environment: Python 3.13, ampere as an editable
install, the developer tooling, and the ``zeus``, ``extinction`` and
``specutils`` extras.
Then run anything through ``pixi run``:

.. code-block:: console

    $ pixi run test-phase1          # the core, results and conformance suites
    $ pixi run test-all             # everything the v2 namespaces own
    $ pixi run test-fast            # the local pre-commit run (~3 min): core,
                                     # results, conformance, backends, inference
    $ pixi run lint                 # ruff
    $ pixi run typecheck            # pyrefly, scoped to the v2 namespaces
    $ pixi run docs                 # build this documentation

A plain ``pixi run <task>`` is the same as ``pixi run -e dev <task>``. Other
environments are selected with ``-e``:

.. code-block:: console

    $ pixi run -e torch test-all    # the torch backend and its suites
    $ pixi run -e jax test-all      # the jax backend and its suites
    $ pixi run -e sbi  test-characterisation

``pixi.lock`` is committed; ``.pixi/`` is not. The contributing guide,
``CONTRIBUTING.md`` at the repository's root, says what to run before a pull
request.

With pip
~~~~~~~~

If you would rather manage the environment yourself, install the clone
editable, with whichever extras you need:

.. code-block:: console

    $ pip install -e .
    $ pip install -e ".[dev]"
    $ pip install -e ".[torch]"

Extras
------

.. list-table::
   :header-rows: 1
   :widths: 16 34 50

   * - Extra
     - Adds
     - Unlocks

   * - *(none)*
     - numpy, scipy, astropy, matplotlib, spectres, tqdm, pyphot, emcee,
       dynesty, corner, **celerite2**, **finufft**, **arviz**, **h5netcdf**
     - The base install. The reference backend, the flexible likelihood, the
       O(N) solver, the non-uniform FFT that
       :class:`~ampere.core.EquispacedFourierGP` uses on large data (on the
       torch backend too), emcee and dynesty, and the ArviZ results format. This must
       always work; a CI job installs exactly this and imports the package.

   * - ``torch``
     - torch, pyro-ppl
     - :mod:`ampere.backends.torch`, and therefore
       :class:`~ampere.inference.NUTSEngine` and
       :class:`~ampere.inference.VIEngine` on a torch problem

   * - ``jax``
     - jax, numpyro, equinox; jax-finufft, except on Windows
     - :mod:`ampere.backends.jax`, the same two engines on a jax problem, and
       :class:`~ampere.inference.NumpyroEngine` (its ``nested`` method needs
       two more packages that no extra installs:
       ``pip install "jaxns<3" tfp-nightly``). ``jax-finufft`` has no Windows
       wheel, and none with GPU support: :ref:`solvers-assembly` says what
       happens without it

   * - ``zeus``
     - zeus-mcmc
     - :class:`~ampere.inference.ZeusEngine`

   * - ``nautilus``
     - nautilus-sampler
     - :class:`~ampere.inference.NautilusEngine`

   * - ``ultranest``
     - ultranest
     - :class:`~ampere.inference.UltranestEngine`

   * - ``blackjax``
     - blackjax
     - :class:`~ampere.inference.BlackjaxEngine` (MCLMC and Pathfinder);
       needs the ``jax`` extra beside it for the jax backend it drives

   * - ``sbi``
     - torch, sbi
     - Simulation-based inference:
       :class:`~ampere.inference.SBIEngine` (NPE, NLE, NRE and truncated
       marginal ratio estimation — see :doc:`sbi`), and the legacy
       ``ampere.infer.sbi``. Installs torch but **not** ``pyro-ppl``, so it
       does not by itself unlock :class:`~ampere.inference.NUTSEngine`/
       :class:`~ampere.inference.VIEngine` on a torch problem

   * - ``extinction``
     - dust_extinction
     - Legacy ``ampere.models.extinctionModels.F99Extinction``

   * - ``specutils``
     - specutils
     - :func:`~ampere.spectroscopy.from_specutils`, a spectrum in any format
       specutils reads (:ref:`photometry-spectra-specutils`)

   * - ``dev``
     - pytest, pytest-cov, pytest-benchmark, pytest-xdist, coverage, ruff,
       pyrefly, build, twine, check-wheel-contents, and the ``docs`` extra
       (sphinx, nbsphinx, nbconvert, ipykernel)
     - Contributor tooling. Building this documentation also needs ``pandoc``
       and ``ipykernel``, which are not Python packages — the pixi ``dev``
       environment installs them for you.

   * - ``all``
     - every feature extra above (not ``dev``)
     - —

Two notes on the table. **celerite2 is a base dependency, not an extra**: the
reference backend's whole point is being a complete, scalable environment
with no heavy dependencies, and a base install that still had the O(N³)
problem would defeat it. **arviz and h5netcdf are base dependencies too**, as
of the engine drivers — a base install that could build a run but not save it
would be a base install that cannot sample. There is deliberately no
``arviz`` extra any more, not even as an empty alias.

**One pixi environment is not an extra at all.** The carbon-star example,
``examples/cstar``, runs the Hyperion Monte Carlo radiative-transfer code,
which is a Fortran program packaged on conda-forge only, so no ``pip`` extra
could deliver it. It lives in the pixi ``hyperion`` feature instead —
conda-forge's ``hyperion`` and ``hyperion-fortran`` 0.9.11 plus ``miepython``,
which computes the dust opacities — composed with the ``sbi`` environment's
set:

.. code-block:: console

    $ pixi install -e hyperion
    $ pixi run -e hyperion python -m examples.cstar --help

It is an example-only requirement: nothing in the ``ampere`` package imports
Hyperion, the example's Hyperion tests skip where it is absent, and CI does not
install it.

**One pixi environment carries both backends.** Every other environment has
torch or jax, never both, but the ``gpu`` environment, which exists only to run
``tests/gpu`` on an accelerator, installs both from their CUDA 12 wheels. It is
locked and never installed on a development machine; the procedure is in
``docs/development.md``.

Nothing outside ``ampere/backends/torch`` and ``ampere/backends/jax`` imports
torch or jax, at any depth, even lazily. Importing a backend is your explicit
opt-in to its dependency, and a missing optional dependency raises
:class:`~ampere.core.OptionalDependencyError` on *use*, naming the package and
the extra, rather than a bare ``ModuleNotFoundError`` three frames down.

Checking it worked
------------------

.. code-block:: console

    $ python -c "import ampere; from ampere.core import FittingProblem; print(ampere.__version__)"
    $ python -c "import ampere; ampere.cite()"

and, from a clone with the ``dev`` tooling present:

.. code-block:: console

    $ pixi run test-all
