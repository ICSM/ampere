Point estimates and warm starts
===============================

A sampler that starts from draws of the joint prior which merely score finitely
(:meth:`~ampere.inference.Engine.initial_positions`) is honest and needs no
tuning, and that is also where a hard problem goes wrong first. NUTS, blackjax
and VI still start there by default; the ensembles, emcee and zeus, have since
1.0.0b2 started by default in a ball at the optimiser's mode (below). ``examples/photometry_spectra`` measured it (W6.2): on that
composition about one emcee walker in ten, started from a technically
scoreable but astronomically improbable prior draw — ``model.scale``'s prior
alone spans two decades — never accepts a single proposal in thousands of
steps, because the stretch move cannot climb back from so far off, and every
flattened statistic of the run is corrupted by it. The tutorial worked around
it by starting near the known synthetic truth, which a real fit does not
have. That measurement was made from prior draws, ``initial="prior"`` today.

:func:`ampere.inference.optimise` is the general answer: a cheap point
estimate of the posterior mode, stored as an :class:`ampere.results.Optimum`
that every sampler can start from. :func:`ampere.inference.warm_start_gp` does
the same for a GP likelihood's hyperparameters, in milliseconds.
``inference.md`` §10b is the contract.

What is maximised
-----------------

Every route maximises the **constrained-space posterior density**,
``log p(θ) + log p(D | θ)`` at ``θ = constrain(u)`` — so every iterate stays
inside the prior's support, and the answer does not depend on which bijection
maps a bounded parameter to the real line. (``log_prob_unconstrained``, the
density NUTS samples, adds the change-of-variables term, and its maximum
moves with the bijection.) The :class:`~ampere.results.Optimum` records both
numbers, each named for what it is. Which coordinates a minimiser *moves in*
is a separate choice that leaves the function's value alone: the gradient
routes move the packed unconstrained vector ``u``; the scipy route moves a
bounded parameter in its own units (below).

The three routes
----------------

**scipy** runs on every backend, without gradients: multi-start
:func:`scipy.optimize.minimize` (Powell by default; ``minimiser="L-BFGS-B"``
selectable) from ``starts`` prior draws, the best kept, and the covariance
from a central-difference Hessian in ``u``. A parameter with a box prior
(``Logit``) or a half-line one (``Log``) is moved in its **constrained**
value, kept inside its support, and every other parameter in ``u``. In
``u`` a box's sigmoid saturates, and a Powell line search runs out to where
the objective goes flat and stops at a corner of the box. The constrained
value is normalised, because scipy's line searches work in absolute units.
A box is scaled to ``[0, 1]``. A half-line is scaled by its prior median's
distance from the floor. A positive box spanning a decade or more, such as
a ``loguniform`` flux scale, moves in its normalised logarithm. L-BFGS-B,
TNC, SLSQP and trust-constr receive the box as ``bounds=``. Powell and every
other method move in coordinates *reflected* into it: a step past a bound
folds back inside. scipy's Powell, given ``bounds=``, swaps its local line
search for a search over the whole segment between the bounds, which can end
worse than it started and still report success.
:attr:`Optimum.coordinates <ampere.results.Optimum.coordinates>` records the
choice per entry. When a converged parameter still sits at a bound,
:func:`~ampere.inference.saturated_bounds` names it and the route warns
with :class:`~ampere.inference.BoundSaturationWarning`. The
:class:`~ampere.results.Optimum` is still returned (see "At a bound"
below).

.. code-block:: pycon

    >>> import numpy as np, scipy.stats as st, astropy.units as u
    >>> from ampere.backends.reference import PowerLaw
    >>> from ampere.core import Dataset, FittingProblem, Spectrum
    >>> from ampere.inference import optimise
    >>> grid = np.geomspace(1.0, 10.0, 20)
    >>> rng = np.random.default_rng(7)
    >>> flux = 2.0 / grid + rng.normal(0.0, 0.2, grid.size)
    >>> observed = Spectrum(grid * u.um, flux * u.Jy, uncertainty=np.full(20, 0.2) * u.Jy)
    >>> model = PowerLaw(grid, norm=st.norm(2.0, 0.5), index=st.uniform(-3.0, 3.0),
    ...                  reference_wavelength=1.0)
    >>> problem = FittingProblem(model, [Dataset(observed)], seed=20260929)
    >>> optimum = optimise(problem, method="scipy", starts=4)
    >>> optimum.route, optimum.converged, len(optimum.starts)
    ('scipy', True, 4)
    >>> {name: round(value, 3) for name, value in optimum.constrained.items()}
    {'model.norm': 2.014, 'model.index': -1.103}

**map** is the gradient route on a torch or jax problem, through
:func:`ampere.core.realise`: ``torch.optim.LBFGS`` or
``jax.scipy.optimize.minimize(method="BFGS")``, with Adam (``optax.adam`` on
jax) as the fallback — a quasi-Newton step from a prior draw can leap into a
saturated bijection, so the fallback walks into the bulk with Adam and
finishes with the quasi-Newton method again. The covariance is an autodiff
Hessian, with two exceptions that :class:`~ampere.inference.HessianFallbackWarning`
announces: a problem that holds a foreign function, which has no second
derivative, takes finite differences of the density; and where a piece of the
density has a first derivative and no second, central differences of the
gradient (see "When the covariance comes from differences" below). The route
finds the same mode as the scipy route to ``1e-3`` in every unconstrained
coordinate (a conformance row says so on every backend with a realisation), and
on the reference backend it refuses by name:

.. code-block:: pycon

    >>> optimise(problem, method="map")
    Traceback (most recent call last):
        ...
    ampere.inference.exceptions.EngineError: optimise(method='map') needs a gradient through ampere.core.realise, ...

On a native problem ``method="auto"`` (the default) takes this route, and
the scipy route everywhere else.

**vi** fits :class:`~ampere.inference.VIEngine`'s ``laplace`` guide and
returns its mean and covariance. The Laplace guide centres on the mode of
the density NUTS samples, so on a problem with bounded parameters it sits a
little apart from the other two routes: it is the alternative *start*, not a
third estimate of the same number.

**warm_start_gp** handles a :class:`~ampere.core.GaussianProcessNoise`
likelihood's ``amplitude``, ``length_scale`` and ``scale``. On a
reduced-rank solver (:class:`~ampere.core.HilbertSpaceGP`,
:class:`~ampere.core.EquispacedFourierGP`) the covariance is linear in its
features at a fixed length scale, so one eigendecomposition of the whitened
feature Gram matrix per length scale gives the marginal likelihood in closed
form as a function of the noise-to-amplitude ratio; the amplitude profiles
out, a bracketed root find gives the ratio, and a twelve-point log grid over
the length-scale prior's central 99 % gives the rest. A
:class:`~ampere.core.DenseGP` dataset is searched on a temporary
``HilbertSpaceGP(basis_size=32)``, which the result's ``message`` says. The
three hyperparameters are found through the problem's parameter mapping, so
one that a :class:`~ampere.core.Tie` has renamed (two datasets sharing one
amplitude, say) is warm-started under its merged name.

.. code-block:: pycon

    >>> from ampere.core import GaussianFamily, GaussianProcessNoise, HilbertSpaceGP
    >>> from ampere.core import Likelihood, Matern32
    >>> from ampere.inference import warm_start_gp
    >>> gp = Likelihood(GaussianFamily(), GaussianProcessNoise(
    ...     Matern32(st.loguniform(0.05, 5.0), st.loguniform(0.3, 20.0)),
    ...     HilbertSpaceGP(basis_size=24), scale=st.loguniform(0.3, 3.0)))
    >>> gp_problem = FittingProblem(model, [Dataset(observed, likelihood=gp)], seed=20260929)
    >>> hyper = warm_start_gp(gp_problem)["default"]
    >>> hyper.route, hyper.free_names
    ('empirical_bayes', ('default.likelihood.amplitude', 'default.likelihood.length_scale', 'default.likelihood.scale'))

The bridge to the samplers
--------------------------

An :class:`~ampere.results.Optimum` is a start. ``initial_positions(count,
around=optimum)`` draws a ball at the mode — ``u* + 0.5 L z`` in the
unconstrained coordinates, ``L`` the covariance's Cholesky factor, so the
ball is tighter than the posterior and no walker starts in a tail — and
every sampling engine's ``run(initial=)`` takes the optimum directly: emcee
and zeus through that ball, NUTS and blackjax with every chain at the mode
plus a small jitter, VI at the mode exactly. The nested samplers refuse it by
name: they draw their live points from the prior transform and have no start.
:meth:`Optimum.combine <ampere.results.Optimum.combine>` joins a model's
optimum and its GP's hyperparameters into one start.

**The bridge is the ensembles' default** (W7.12). ``EmceeEngine(...).run()``
and ``ZeusEngine(...).run()`` with no ``initial=`` run
``optimise(problem, method="scipy", starts=1)`` themselves and start from
its ball, recording ``ampere_start_kind = "optimum"`` beside the route and
record above; ``initial="prior"`` restores the prior-draw start, and passing
``initial=optimise(problem)`` is how to ask for the full eight-start route
(or any other optimum) instead of the one-start default. An optimum on a
bound of the prior's support (a half-normal amplitude's floor, say) starts
**mixed** and silently: the ball at the mode on the other coordinates, each
walker's own prior draw on the pinned ones, named in
``ampere_start_fallback`` (``ampere_start_kind = "mixed"``, W7.17). Only no
start the optimiser can score falls back to the whole prior, with a
:class:`~ampere.inference.DefaultStartWarning`.

A short emcee or zeus run (a token budget, a documentation example) should pass
``initial="prior"``: the default start's optimiser can cost most of such a
run's wall time (43 s of a 51 s fit in one JWST example).

.. code-block:: pycon

    >>> from ampere.inference import EmceeEngine
    >>> start = optimise(gp_problem, method="scipy", starts=2)
    >>> run = EmceeEngine(gp_problem, walkers=12).run(50, initial=start)
    >>> run.attrs["ampere_start_route"], run.attrs["ampere_schema_version"]
    ('scipy', 12)

What an Optimum records, and saving it
--------------------------------------

The mode as the packed unconstrained vector and as constrained values by
qualified name; the density in both conventions; the covariance (inverse
Hessian, unconstrained coordinates) or a ``covariance_refusal`` naming why
the Hessian was not positive definite — never a silently regularised matrix;
whether it converged, the optimiser's message and the evaluation count; one
summary per start; which coordinates the minimiser moved each entry in
(``coordinates``: ``"constrained"`` or ``"unconstrained"``); and the
problem's provenance at the time. A run seeded
from it records ``ampere_start`` (the route, the optimum's identity hash, the
density, the evaluations and convergence) and every run records
``ampere_start_route`` — provenance schema 9 — and, since schema 11,
``ampere_start_kind`` (``"optimum"``, ``"mixed"``, ``"prior"`` or
``"supplied"``).
``to_datatree()`` writes an ``optimum`` group and **no** ``posterior``, so it
goes through the ordinary netCDF route and back:

.. code-block:: pycon

    >>> from ampere.results import Optimum, from_netcdf, to_netcdf
    >>> path = to_netcdf(optimum.to_datatree(), "optimum.nc")
    >>> Optimum.from_datatree(from_netcdf(path)).identity == optimum.identity
    True
    >>> print(optimum.summary())
    Optimum by route 'scipy' on backend 'reference': converged after ... evaluations over 4 start(s)
    log p (constrained) = 6.42836; log p (unconstrained) = 6.06802
    parameter       constrained   unconstrained     sd (unc.)
    model.norm          2.01405         2.01405      0.125458
    model.index         -1.1029         0.54238      0.157001
    message: scipy.optimize.minimize('Powell'): Optimization terminated successfully.

The honest limits
-----------------

* **A mode is not a posterior.** The covariance is the local curvature at one
  point; it says nothing about skew, heavy tails or a second mode. Use it to
  start a sampler, not to replace one.
* **Multimodality.** Multi-start keeps the best of ``starts`` local optima
  and summarises the others; it does not find every mode, and a best-by-
  objective start inside a minor mode is possible. The per-start summaries
  are there to be read: starts that ended at very different objectives are a
  warning.
* **The harvest's warning stands** (``docs/design/harvest/optim_only/``): a
  local optimiser on a badly conditioned or ridge-shaped posterior converges
  somewhere, reports success and is wrong about where the mass is. The
  covariance refusal catches a flat direction; it cannot catch a banana.

At a bound
~~~~~~~~~~

A :class:`~ampere.inference.BoundSaturationWarning` means that a converged
coordinate sits within ``tolerance`` of either end of its box, on a scale
where the box runs from 0 to 1, or within ``tolerance ×`` the prior median's
distance from a half-line's floor (the problem's ``reference_values``);
``tolerance`` is ``1e-3`` by default. The box is measured as the scipy route
moves it: in its normalised logarithm for a positive box spanning a decade or
more (a ``loguniform`` scale, or a wide ``uniform`` one), and as a fraction of
its width otherwise. On ``loguniform(1e-3, 10)`` that is below about 0.00101
or above about 9.91.
The posterior there is flat, or still rising, towards the edge. Sometimes that is the right answer: an absent dust species' abundance
belongs at its floor. Sometimes it is a prior that cuts off the mode, or a
direction the data do not constrain. Either way the Hessian in ``u`` is flat
along that coordinate, and the covariance is often refused. The user-journeys
memo's power-law fit to PG 1011-040 (``docs/design/user_journeys_memo.md``,
Appendix B) is the case to remember: the optimum put ``norm`` at its prior's
lower bound, and an emcee ball drawn around it was 24 identical positions, so
every walker stayed on the bound. Before starting a sampler from an optimum, call
``saturated_bounds(problem, optimum.unconstrained)``, and if it names
anything, start from the prior instead.

Bayesian optimisation is deliberately not offered. Its surrogate assumes a
high-dimensional standard-normal latent and a locally linear objective, which
a posterior of ten to fifty curved, often multimodal parameters does not
supply; an expensive simulator is the SBI layer's case first.

When the covariance comes from differences
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:class:`~ampere.core.QuasisepGP` on torch, and on jax with its default provider
on a CPU, runs celerite2's compiled recursions, which have a gradient exact to
rounding and no second derivative. ``method="map"`` then takes the Hessian by
central differences of that gradient and issues one
:class:`~ampere.inference.HessianFallbackWarning` per fit. The mode is not
affected. Python shows the same message once per line of your code, so fits in a
loop whose messages agree show the first only.

It costs at least two gradient calls per free parameter. That doubles where the
gradient's rounding shows, as in long spectra at a high signal-to-noise ratio,
and is twelve per parameter at the very most. ``Optimum.evaluations`` counts them.

At the same point, the standard deviations (relative) and the correlations agreed
with :class:`~ampere.core.DenseGP`'s exact ones to ``2e-5`` or better in every case
tried: 50 and 300 points with 2, 5 and 12 parameters on both backends, and
3000 points with 2 and 5 parameters on torch, each at signal-to-noise ratios of 1,
100, 1000 and 10 000. The error grows with the number of points and with the
signal-to-noise ratio, so the warning says how well two estimates from the same
differences agree. Where they disagree by more than ``1e-3`` it says plainly that
the covariance is approximate. Their agreement shows the rounding, and is not a
bound on the error. The result's ``message`` records the same in one clause (the
differences, the gradient calls, the agreement), so a saved result still says it.

For an exact Hessian use ``DenseGP``, or ``QuasisepGP(provider="scan")`` on jax.
``VIEngine(guide="laplace")`` and ``optimise(method="vi")`` need one, take no
differences, and refuse ``QuasisepGP`` by name on torch and on jax's default
provider. With a :class:`~ampere.core.ForeignFunction` in the problem the
density is differenced and not its gradient, as it was before.

**A piece of your own.** ampere takes this fall-back when a backend says that a
second derivative is missing. A ``torch.autograd.Function`` that computes its
``backward`` outside torch, with or without ``once_differentiable``, does not say
so: torch returns a Hessian without that piece's second derivatives, silently, and
ampere cannot tell. Check such a covariance against ``method="scipy"``.

Known issues in the betas
~~~~~~~~~~~~~~~~~~~~~~~~~

* **1.0.0b1 and 1.0.0b2: do not use the covariance of** ``optimise(method="map")``
  **with** ``QuasisepGP`` **on torch.** The Hessian lacked every second-derivative
  term that passes through the solver, at every signal-to-noise ratio and
  without an error. In the cases tried the covariance was refused as "a saddle", a
  false diagnosis; a wrong covariance could also be returned. On jax, with
  ``QuasisepGP`` as it comes on a CPU, the same call raised ``NotImplementedError``
  after the fit.
  The mode, the density and its gradient are right, so NUTS and the ensemble
  samplers are unaffected. ``VIEngine(guide="laplace")`` and
  ``optimise(method="vi")``, which take the same Hessian, are affected in the
  same way; the other guides are not. Upgrade, or use ``DenseGP``.
