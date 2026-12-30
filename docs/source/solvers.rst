GP solver strategies
=====================

:doc:`kernels` is the covariance function; this page is *how the algebra is
done* — the swappable :class:`~ampere.core.GPSolver` strategy behind
:class:`~ampere.core.GaussianProcessNoise` and (since W5.9) behind
:class:`~ampere.core.JointGaussianProcessNoise`. Every strategy computes the
same quantity, ``log N(residual; 0, K(theta) + diag(sigma^2))``, and
:class:`~ampere.core.DenseGP` is the definition of the right answer against
which every other one is measured (``likelihoods.md`` §7 is the frozen
contract this page documents the shipped implementation of).

.. code-block:: pycon

    >>> from ampere.core import (
    ...     DenseGP, QuasisepGP, HilbertSpaceGP, EquispacedFourierGP, VecchiaResponseGP,
    ... )
    >>> (DenseGP.EXACT, QuasisepGP.EXACT, HilbertSpaceGP.EXACT)
    (True, True, False)
    >>> (EquispacedFourierGP.EXACT, VecchiaResponseGP.EXACT)
    (False, False)

1. Exact: ``DenseGP`` and ``QuasisepGP``
------------------------------------------

:class:`~ampere.core.DenseGP` requires nothing about the kernel or the
container: any kernel, any layout, a dense ``N×N`` Cholesky, ``O(N³)``. It
is what every other strategy is checked against, and the fallback the error
message of every refusal below names.

:class:`~ampere.core.QuasisepGP` is the celerite2-backed O(N) path, and it
requires two things at composition, checked before anything about
implementation status: **one ordered axis** (``REQUIRES_ORDERED_1D`` counts
the axes the kernel *selects*, not how many the container has), and an
**exactly quasiseparable kernel** — one of :doc:`kernels`' families and
``Sum``\ s of them, since a ``Product`` of quasiseparable terms is not itself
quasiseparable and is refused by name rather than silently costing more:

.. code-block:: pycon

    >>> from ampere.core import GaussianProcessNoise, SquaredExponential
    >>> noise = GaussianProcessNoise(SquaredExponential(0.3, 2.0), QuasisepGP())
    >>> noise.solver.REQUIRES_QUASISEPARABLE
    True

On the **jax** backend :class:`ampere.backends.jax.QuasisepGP` runs the same
recursions through one of two *providers*: celerite2's compiled kernels, which
lower on the CPU alone and cannot be batched, or a ``lax.scan`` written in jax
itself, which runs on any device and under ``vmap``. ``provider="auto"`` (the
default) chooses by the device you ask for — celerite2 on the CPU, where it is
six to nine times faster, and the scan anywhere else — so
``QuasisepGP(device="cuda")`` fits where ``1.0.0b1`` refused; ``"celerite2"``
or ``"scan"`` forces one, and the run's provenance records which computed the
numbers (``library`` and ``provider`` in the solver's configuration). The two
agree to rounding; the measurement is ``docs/design/performance_memo.md`` §9.
The **torch** ``QuasisepGP`` remains CPU-only; :class:`~ampere.core.DenseGP`,
:class:`~ampere.core.HilbertSpaceGP` and :class:`~ampere.core.EquispacedFourierGP`
serve an accelerator on both.

Both are implemented on all three backends, and both are checked
bit-tightly against each other in the conformance battery (the
``cross_solver`` tolerance, ``1e-6`` by default) rather than against a
looser one, because they compute the same number by genuinely different
recursions.

**``Layout.GRID`` since W5.21.** Until W5.21, both solvers' composition-time
check refused *any* correlated noise model over a ``Layout.GRID`` container
outright — a gate that predated an image ever being observed, not a
mathematical restriction. A stationary kernel over a grid's axes is a
function of coordinates exactly as it is over a point set, and
:func:`~ampere.core.sample_coordinates` already broadcasts a grid's separable
axes into the ``(N, d)`` matrix a kernel wants (W5.5). ``GPSolver.check_compatible``
now accepts ``Layout.POINTS`` **or** ``Layout.GRID``, so
:class:`~ampere.core.DenseGP` and :class:`~ampere.core.HilbertSpaceGP` (below)
compose over an :class:`~ampere.core.Image` exactly as they do over a
:class:`~ampere.core.Spectrum` — see :doc:`image` §5. The ordered-1D rule is
unchanged: :class:`~ampere.core.QuasisepGP` still refuses a kernel that
selects both of a grid's axes, because it counts the kernel's *selected*
axes rather than the container's layout, so a 2-D grid needs ``DenseGP`` or
one of the approximate strategies below.

``conditional_loo`` — the leave-one-out decomposition ``results.md`` §6
names — is where the two exact strategies diverge: ``DenseGP`` computes it
in closed form from the same Cholesky (Sundararajan & Keerthi 2001); the
**reference** ``QuasisepGP`` defers it (celerite2's public numpy interface
exposes no O(N) route to the diagonal a leave-one-out term needs) and
refuses by name rather than quietly costing O(N²) under an O(N) name. Both
differentiable backends' own ``QuasisepGP`` supply it anyway, by the same
O(N) backward accumulation their autodiff already does over the
factorisation — the deferral was a coupling to celerite2's numpy
factorisation convention, not a fact about the mathematics.

2. Approximate: reduced rank, ``EXACT = False``
--------------------------------------------------

:class:`~ampere.core.HilbertSpaceGP` (**W5.4**) is the first of two shipped
reduced-rank solvers, on all three backends. On a box containing the data, a
stationary kernel with a closed-form spectral density (the three Matérns,
:class:`~ampere.core.SquaredExponential`, :class:`~ampere.core.SHO`, and any
``Sum`` of those) is diagonalised by the Dirichlet Laplacian's eigenfunctions,
``K ≈ Φ diag(S) Φᵀ`` with ``m`` basis members, and every quantity
follows from Woodbury at ``O(N m + m³)``. Two things the plan's Phase 5
bullet got wrong in passing, both corrected at W5.4: the approximation's
parameters are **dataclass fields**, not merely recorded metadata, so they
enter the spec hash — two runs at different ``m`` are not the same model —
and the latent block a NUTS draw samples is sized ``m``, not ``N``:

.. code-block:: pycon

    >>> solver = HilbertSpaceGP(basis_size=32, boundary_factor=2.0)
    >>> solver.provenance_config()
    {'basis_size': [32], 'boundary_factor': 2.0}
    >>> from ampere.core import Matern32
    >>> solver.latent_size(Matern32(0.3, 2.0), 500)
    32

``conditional_loo`` is **exact in the approximation** here — the same
Sundararajan & Keerthi identity ``DenseGP`` uses, applied to the Woodbury
factorisation ``HilbertSpaceGP`` actually holds — rather than deferred the
way the reference ``QuasisepGP``'s is. That is the general rule this
contract holds every ``EXACT = False`` strategy to: ``conditional_loo`` is
either exact in the approximation, or refused by name; never silently
approximate on top of an approximation.

:class:`~ampere.core.EquispacedFourierGP` (**W5.6**, on all three backends since
**W8.7**) is the second. It approximates the same kernels by the same kind of
rank-``m`` factorisation, on an *equispaced grid of frequencies* instead of a box
of sines, and that choice has one consequence: the ``m``-by-``m`` matrix the solve
needs is Toeplitz, so it is assembled from sums over the data, at
``O(N + m log m)`` by a non-uniform FFT (:ref:`solvers-assembly`), and the
``(N, m)`` block of basis functions that dominates ``HilbertSpaceGP``'s memory is
never formed. The factorisation itself is still an
exact ``O(m³)`` Cholesky: a likelihood needs a log-determinant, and the fast
estimates of one are random, which would hand a sampler a noisy target.
``basis_size`` is the number of grid points per axis and is **odd**, because the
grid is symmetric about zero; ``m + 1`` of them reach the same frequency as
``HilbertSpaceGP``'s ``m``:

.. code-block:: pycon

    >>> solver = EquispacedFourierGP(basis_size=33, boundary_factor=2.0)
    >>> solver.latent_size(Matern32(0.3, 2.0), 500)
    33

Everything else is shared: ``conditional_loo`` is exact in the approximation, the
latent block is ``m`` long, and the same kernels are refused. On torch and jax a
batch of parameter vectors runs in one call (torch's ``HilbertSpaceGP`` does not
batch).

**Choose the basis at the number of points you are fitting.** What a truncated
basis leaves out of the kernel's variance is a fixed amount *per sample*, so for
both solvers the disagreement with the exact likelihood grows with N: a basis
that is a few nats out on a thousand pixels is a few tens out on three thousand
of the same image. Refine ``basis_size`` until the likelihood stops moving, on the
data you have.

**When they are accurate.** What decides it is the length scale against the data's
half-extent along an axis, ℓ/S. At the default ``boundary_factor`` of 2 the window is
roughly

- 0.1 ≤ ℓ/S ≤ 1,
- a Matérn-3/2 kernel or a smoother one,
- a noise of at least a tenth of the kernel's amplitude, and
- one or two axes.

Inside it, in sweeps of 60 to 400 points drawn from the exact process, 51 of 54
came within half a nat of ``DenseGP`` at the largest basis tried (128 or 256 on one
axis, 24 per axis on two) and 32 or 33 within 0.05, for either solver. Outside it
about one in six came within half a nat:

- **A length scale below about 0.03 S** is finer than the basis resolves. The
  approximation then switches the correlated process off instead of failing: with a
  Matérn-3/2 kernel the answer is wrong by tens to thousands of nats, without an
  error.
- **A length scale above about 3 S** leaves an error of a fraction of a nat to tens
  of nats that does not fall with ``basis_size`` at a fixed ``boundary_factor``.
- **Matérn-1/2** is too rough almost everywhere: about 14 of 96 sweeps came within
  half a nat.
- **Three axes** at 8 members each: at most 6 of 64 sweeps did.

Where N allows an exact solver, use it, or check a spectral one against it on a
subset of the data. If the length scale is free, give its prior a lower bound the
basis can resolve.

**Choose the box from the longest length scale.** ``boundary_factor`` sets how far
the approximation's box, or the Fourier grid's period, extends beyond the data. Take
it to be about three times the largest ℓ/S you expect, and never less than 2. A wider
box spreads the same basis more thinly, so raise ``basis_size`` in proportion. For 200
points, a Matérn-3/2 kernel and a noise of a tenth of its amplitude, the error in nats
(``HilbertSpaceGP`` / ``EquispacedFourierGP``, median of six draws, 256 members on
one axis):

============  ===============  ===============  ===============
ℓ/S           factor 2         factor 3         factor 10
============  ===============  ===============  ===============
0.3           0.009 / 0.009    0.07 / 0.07      2.9 / 2.9
1             0.16 / 0.04      0.01 / 0.002     0.11 / 0.10
3             1.2 / 0.34       0.38 / 0.05      0.005 / 0.005
============  ===============  ===============  ===============

The last row at factor 2 is the same to 0.001 nat with 64 members as with 256.
``HilbertSpaceGP`` meets this limit first, because its basis functions vanish at the
walls of the box: on a 14 × 14 image with ℓ = S it stops about half a nat from the
exact likelihood at the default factor, with 24 members per axis or with 48.

**One prototype stays in the tree.** :class:`~ampere.core.VecchiaResponseGP` was
built for the same bake-off, on the reference backend only, and is not promoted:
**Vecchia** (``VecchiaGP``, still a slot) is the right method for a short-range,
*rough* process in 2–3D that a spectral method needs a large ``m`` for, and at
N = 65 536 it took 14.3 s against 0.41 s for ``HilbertSpaceGP`` and 0.64 s for
``EquispacedFourierGP``. The measurement is in ``likelihoods.md`` §7.

**The tolerance class.** An ``EXACT = False`` solver cannot be held to a
fixed number against ``DenseGP`` — how close it comes depends on the
kernel, the data and the approximation's own parameters — so the
conformance suite asserts a **convergence** instead
(``tests/conformance/protocol.py``'s ``Tolerances.approximation_order`` /
``approximation_floor`` / ``approximation_final`` and its
``approximation_envelope`` function, exercised by
``tests/conformance/test_likelihoods.py``'s
``TestApproximateSolverConvergence``). Refining the
approximation must reduce the disagreement with ``DenseGP`` at a rate the
method's own spectral analysis predicts for the kernel under test (an
isotropic Matérn-:math:`\nu`'s error falls as :math:`m^{-2\nu}`), down to a
floor the method's finite box or grid imposes rather than to zero, and the
*finest* setting in a sweep must actually reach a stated final tolerance. A
wrong implementation — the wrong box, a spectral density with the wrong
dimension, a Woodbury solve missing a factor — fails this in a way a fixed
tolerance would not catch, because more basis members converge to the wrong
process just as happily as to the right one.

.. _solvers-assembly:

How ``EquispacedFourierGP`` sums over the data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Its sums over the samples are taken in one of two ways (**W8.37**), which represent
the same covariance and agree to about 1e-8 nats at 20 000 points:

* **a non-uniform FFT** (the ``finufft`` library), from 10 000 points up;
* **direct sums** below that, where there is little between them.

The choice is automatic. ``assembly="direct"`` or ``assembly="nufft"`` makes it by
hand. It is configuration, not part of the model: it changes no hash, and a run
records what was used under ``ampere_solver_config``:

.. code-block:: pycon

    >>> solver = EquispacedFourierGP(basis_size=33)
    >>> [solver.provenance_at(n)["assembly_used"] for n in (500, 50_000)]
    ['direct', 'nufft']
    >>> EquispacedFourierGP(basis_size=33, assembly="direct").provenance_config()
    {'basis_size': [33], 'boundary_factor': 2.0, 'assembly': 'direct'}

On a CPU, the value with its gradient at 10 000 points was three times faster by
transform on one axis (jax 2.0 ms against 7.0, torch 5.4 against 17.2) and 1.6 to 1.9
times on an image; at 100 000 it was five to six times faster on one axis and two to
three on an image. At a thousand points the two were within a factor of two, either
way round. The table in §4 has every figure.

**For a batch of parameter vectors on one axis, ask for** ``assembly="direct"``. The
direct sums share their tables across the batch and the transform repeats its work for
each member, so for 32 vectors the transform took one and a half to three times as
long. The automatic rule sees the number of points and not the batch. On an image the
transform was ahead for a batch too.

**Where the library comes from.** ``finufft`` is part of the base install and serves
the reference and torch backends on a CPU. The ``jax`` extra adds ``jax-finufft``,
except on **Windows**, where it has no wheel. There jax keeps the direct sums: quietly
below 10 000 points, with an ``AmpereAssemblyFallbackWarning`` above, and with an error
once their tables would pass 0.5 GB. For such data on Windows, use the torch backend,
or WSL.

**On a GPU** the transform needs a CUDA build that no extra installs. For torch it is
``pip install cufinufft``. For jax, ``jax-finufft`` must be compiled from source with
``JAX_FINUFFT_USE_CUDA=ON``, or taken from conda-forge. Without them the direct sums
are used, with a warning above 10 000 points. Neither has yet been run on a GPU by
this project, and the 10 000 will be set again when they are.

**At a very high signal-to-noise ratio** both assemblies lose digits.
The quadratic term is a difference of two numbers that each grow with the square of
the ratio, and their digits cancel. Against a 50-digit calculation, over 12 000 points
in one dimension with a grid of 33, the log-likelihood was wrong by:

.. list-table::
   :header-rows: 1

   * - amplitude over noise
     - direct sums (nats)
     - transform (nats)
   * - 1000
     - 6e-6 to 2e-5
     - 2e-5
   * - 10 000
     - 0.001 to 0.003
     - 0.001
   * - 100 000
     - 0.02 to 0.04
     - 0.12 to 0.15
   * - 1 000 000
     - 7 to 36
     - 5 to 7

Neither is good to 0.01 nats at 100 000 and above, so ``assembly="direct"`` is not a
way out there; :class:`~ampere.core.DenseGP`, on data small enough for it, does not
take this difference. The gradient is good to a few parts in 100 000 at 10 000 and to a
few in 1000 at 100 000, and at 1 000 000 it may have no correct digit.
If you differentiate a torch problem yourself at 10 000 or above, use the reverse mode
(``torch.autograd``, ``torch.func.grad``): ``torch.func.jacfwd`` and
``torch.func.hessian`` are wrong there, without an error.

**Each transform uses one CPU thread** unless you ask for more, whatever
``OMP_NUM_THREADS`` says, so a sampler's pool of worker processes neither
oversubscribes the machine nor hangs. ``nufft_threads=`` changes that for one solver,
and the environment variable ``AMPERE_NUFFT_THREADS`` for every solver that does not
pass it:

.. code-block:: pycon

    >>> EquispacedFourierGP(basis_size=33, nufft_threads=4)
    EquispacedFourierGP(basis_size=(33,), boundary_factor=2.0, jitter=0.0, nufft_threads=4)

The argument takes a whole number, or ``None`` to leave the number to ``finufft``, which
then uses every core or as many as ``OMP_NUM_THREADS`` allows. The variable takes a
whole number, or ``none`` (or nothing) for the same. A value passed to the solver wins
over the variable, ``nufft_threads=1`` included. The variable is read at each
transform, but a function that jax has compiled keeps the count it was compiled with. A
GPU ignores both.

* **One is the safe choice.** On an idle machine several threads made a transform 1.5
  to 4 times faster at 100 000 points and more, with ``OMP_NUM_THREADS`` set to match.
* **For several, set** ``OMP_NUM_THREADS`` **to the same number before Python starts.**
  For any count above one ``finufft`` wakes every OpenMP thread there is, so
  ``nufft_threads=4`` alone was as slow as all twelve cores.
* **None is for a machine whose load you control.** On a 12-core machine with other
  work running, ``finufft``'s own choice of all the cores was 10 to 55 times
  *slower* than one thread at 10 000 points.
* **The last bits of a result depend on the count.** It is in no hash, and a run
  records it under ``ampere_solver_config``; use the same count for the same bits.
* **Forked workers use one thread.** The library's threads do not survive a
  ``fork``: once a process has used them, a child it forks would wait for ever. A child
  forked from a process that had imported ampere therefore uses one, with an
  ``AmpereForkedTransformWarning``. Worker processes started by ``spawn`` or
  ``forkserver`` (:class:`~ampere.core.ProcessExecutor`'s default) keep the count. jax
  itself does not survive a fork, whatever the count.

3. Joint: noise over a tuple of channels
--------------------------------------------

:class:`~ampere.core.JointGaussianProcessNoise` (**W5.9**) is a solver
question too, not only a noise-model one: it scores ``T`` channels of one
model on **one shared grid** together, ``K = B ⊗ K_x``, where ``B`` is
a ``T×T`` :class:`~ampere.core.ChannelCoupling` and ``K_x`` is an ordinary
kernel on the grid. Diagonalising ``B = Q Λ Qᵀ`` and rotating the
residuals by ``Qᵀ`` decouples the joint problem into ``T`` scalar GPs
sharing ``K_x``, so the **bound solver** — ``DenseGP`` by default,
:class:`~ampere.core.QuasisepGP` on an ordered one-dimensional grid for the
O(N) path — decides once for every rotated output, exactly as it would for
one dataset:

.. code-block:: pycon

    >>> import numpy as np, scipy.stats as st
    >>> from ampere.core import JointGaussianProcessNoise, RotationCoupling
    >>> noise = JointGaussianProcessNoise(
    ...     Matern32(1.0, st.loguniform(1.0, 1e3), axes=("time",)),
    ...     QuasisepGP(),
    ...     datasets=("ra", "dec"),
    ...     coupling=RotationCoupling(
    ...         st.uniform(0.0, np.pi), st.norm(-7.0, 2.0), st.norm(-7.0, 2.0)
    ...     ),
    ... )
    >>> noise.datasets
    ('ra', 'dec')
    >>> noise.JOINT, noise.CORRELATED
    (True, True)

:class:`~ampere.core.RotationCoupling` is the ``T = 2`` case (a rotation
angle and two log-variances — the astrometric and polarimetric
parameterisation, in the physical coordinates rather than as three raw
matrix entries) and :class:`~ampere.core.CholeskyCoupling` the general
``T`` (``B = L Lᵀ``). ``K_x``'s own amplitude is refused as a free
parameter at construction, because a free amplitude and a free ``B`` are
exactly degenerate.

**Heteroscedastic channels (W5.24).** W5.9 shipped with one restriction:
every channel had to share the same per-sample uncertainty vector, because
``Qᵀ ⊗ I`` leaves ``diag(σ_t²)`` diagonal only when every channel's ``σ_t``
is the same vector. W5.24 lifts it with two routes, chosen by
``JointGaussianProcessNoise.route(variance)`` from the channels' variances
and the bound solver — never by an explicit argument, so equal channels
always keep the cheaper rotated path bit-identically:

* **Dense**, bound to :class:`~ampere.core.DenseGP`: ``B ⊗ (K_x + j²I)
  + blockdiag(diag(σ_t²))`` factorised directly, exact for any
  ``σ``, ``O((TN)³)``.
* **Reduced-rank**, bound to :class:`~ampere.core.HilbertSpaceGP` or
  :class:`~ampere.core.EquispacedFourierGP`: Woodbury against the
  per-channel diagonal with ``K_x``'s own Φ̃ feature map, exact
  in the approximation at ``O(TN·(Tm)²)``, with a ``T·m`` whitened
  block.

Unequal variances under any other solver — :class:`~ampere.core.QuasisepGP`
above all, which has no Kronecker-free O(N) form once the diagonal couples
the rotated outputs — are refused at composition, by name, with the fix
named. **A jitter-convention note, carried from W5.24's review**: the two
unequal-variance routes add the solver's ``jitter`` differently — ``B ⊗
j²I`` on the dense route, a per-channel diagonal term on the reduced-rank
one — both defaulting to zero, so the difference is invisible until a
non-default jitter and unequal channels are combined; the general
(non-Kronecker) linear model of coregionalisation and mismatched grids
remain a follow-on beyond both routes.

4. Which solver, by data shape and device
------------------------------------------

Start from the data's shape. On a **CPU**, the measurements below decide:

* **One ordered axis (a spectrum, a light curve), a quasiseparable kernel:**
  :class:`~ampere.core.QuasisepGP`, at every size. It is exact and nothing in the
  table is faster.
* **One axis, many parameter vectors at once** (a batched sampler, simulation
  for :doc:`sbi`): :class:`~ampere.core.EquispacedFourierGP` with
  ``assembly="direct"``, whose batch shares the sums over the data. On jax, ``QuasisepGP(provider="scan")`` is the exact
  alternative, about ten times slower at 10 000 points.
* **One axis, a kernel that is not quasiseparable** (a squared exponential):
  either reduced-rank solver, or ``DenseGP`` at a thousand points or fewer.
* **An image, or any two or three axes:** ``DenseGP`` up to about a thousand
  samples, where it is exact and a gradient still takes a fifth of a second;
  ``EquispacedFourierGP`` above that. ``HilbertSpaceGP`` answers the same question more
  slowly and needs far more memory: it did not fit 3 GB at 100 000 pixels, where
  ``EquispacedFourierGP`` used 0.4 to 0.5 GB.
* **A rough process whose length scale is a small fraction of the field:** no
  approximate solver here is cheap. Raise ``basis_size`` until the likelihood stops
  moving, or stay with ``DenseGP``.

The value with its gradient, one evaluation and a batch of 32, in milliseconds
(the best of five):

.. list-table::
   :header-rows: 1
   :widths: 20 30 12 12 12 12

   * - Data
     - Solver
     - jax
     - jax × 32
     - torch
     - torch × 32
   * - Spectrum, 1 000
     - ``DenseGP``
     - 93.0
     - > 3 GB
     - 119
     - 6.51 s
   * - Spectrum, 1 000
     - ``QuasisepGP`` (celerite2)
     - 0.32
     - —
     - 1.6
     - —
   * - Spectrum, 1 000
     - ``QuasisepGP`` (scan)
     - 2.2
     - 18.0
     - —
     - —
   * - Spectrum, 1 000
     - ``HilbertSpaceGP``
     - 7.6
     - 110
     - 2.7
     - —
   * - Spectrum, 1 000
     - ``EquispacedFourierGP``, direct
     - 2.5
     - 9.4
     - 3.5
     - 17.2
   * - Spectrum, 1 000
     - ``EquispacedFourierGP``, nufft
     - 1.3
     - 16.6
     - 5.9
     - 26.2
   * - Spectrum, 10 000
     - ``DenseGP``
     - > 3 GB
     - > 3 GB
     - > 3 GB
     - > 3 GB
   * - Spectrum, 10 000
     - ``QuasisepGP`` (celerite2)
     - 2.3
     - —
     - 2.9
     - —
   * - Spectrum, 10 000
     - ``QuasisepGP`` (scan)
     - 23.8
     - 221
     - —
     - —
   * - Spectrum, 10 000
     - ``HilbertSpaceGP``
     - 22.1
     - 994
     - 38.0
     - —
   * - Spectrum, 10 000
     - ``EquispacedFourierGP``, direct
     - 7.0
     - 21.7
     - 17.2
     - 26.8
   * - Spectrum, 10 000
     - ``EquispacedFourierGP``, nufft
     - 2.0
     - 44.2
     - 5.4
     - 68.2
   * - Spectrum, 100 000
     - ``QuasisepGP`` (celerite2)
     - 29.6
     - —
     - 18.8
     - —
   * - Spectrum, 100 000
     - ``QuasisepGP`` (scan)
     - 258
     - > 3 GB
     - —
     - —
   * - Spectrum, 100 000
     - ``HilbertSpaceGP``
     - 251
     - > 3 GB
     - 485
     - —
   * - Spectrum, 100 000
     - ``EquispacedFourierGP``, direct
     - 95.0
     - 200
     - 107
     - 402
   * - Spectrum, 100 000
     - ``EquispacedFourierGP``, nufft
     - 14.9
     - 581
     - 22.5
     - 586
   * - Image, 32 × 32
     - ``DenseGP``
     - 167
     - > 3 GB
     - 155
     - 7.60 s
   * - Image, 32 × 32
     - ``HilbertSpaceGP``
     - 71.4
     - 2.04 s
     - 157
     - —
   * - Image, 32 × 32
     - ``EquispacedFourierGP``, direct
     - 31.7
     - 1.35 s
     - 37.7
     - 2.02 s
   * - Image, 32 × 32
     - ``EquispacedFourierGP``, nufft
     - 31.5
     - 1.29 s
     - 66.5
     - 1.99 s
   * - Image, 100 × 100
     - ``DenseGP``
     - > 3 GB
     - > 3 GB
     - > 3 GB
     - > 3 GB
   * - Image, 100 × 100
     - ``HilbertSpaceGP``
     - 485
     - > 3 GB
     - 607
     - —
   * - Image, 100 × 100
     - ``EquispacedFourierGP``, direct
     - 54.8
     - 1.28 s
     - 87.1
     - 2.01 s
   * - Image, 100 × 100
     - ``EquispacedFourierGP``, nufft
     - 29.4
     - 1.18 s
     - 55.6
     - 1.59 s
   * - Image, 316 × 316
     - ``HilbertSpaceGP``
     - > 3 GB
     - > 3 GB
     - > 3 GB
     - > 3 GB
   * - Image, 316 × 316
     - ``EquispacedFourierGP``, direct
     - 205
     - > 3 GB
     - 376
     - 7.22 s
   * - Image, 316 × 316
     - ``EquispacedFourierGP``, nufft
     - 83.6
     - 2.90 s
     - 124
     - 4.00 s

"direct" and "nufft" are ``EquispacedFourierGP``'s two assemblies
(:ref:`solvers-assembly`). "> 3 GB" is a cell stopped at the memory limit the measurement ran under; a dash
means that the solver does not batch, or does not exist, on that backend. The
timings come from a shared 12-core machine and are indicative. The basis is 64 or
65 functions for the spectrum and 24² or 25² for the image; a process with more
structure needs more. The whole table, with values alone, a million points, memory
and compilation, is ``docs/design/performance_memo.md`` §10. **On the jax CPU
backend, set** ``OPENBLAS_NUM_THREADS=1`` **before starting a fit with a reduced-rank
solver**: at 1 000 points it made one gradient three to six times faster, and
EquispacedFourierGP's batch thirty times.

On an **accelerator** the same rows have not been run yet, so this page makes no
speed recommendation for one. What is settled is what can run: on torch,
``DenseGP``, ``HilbertSpaceGP`` and ``EquispacedFourierGP``; on jax those three and
``QuasisepGP`` through its scan provider.

See also
------------

* :doc:`kernels` — the covariance functions these strategies factorise;
  §3's ``WarpedKernel`` composes with every exact strategy above unchanged.
* :doc:`image` §5–§7 — ``Layout.GRID`` composing with ``DenseGP`` and
  ``HilbertSpaceGP``, measured.
* :doc:`astrometry` §10 — ``JointGaussianProcessNoise`` and heteroscedastic
  channels, the worked modality.
* ``docs/design/contracts/likelihoods.md`` §7 — the frozen solver-strategy
  contract this page documents the shipped implementation of, including the
  strategies that remain declared slots (``WindowedSparseGP``,
  ``InducingPointGP``, ``StructuredGridGP``, ``VecchiaGP``).
