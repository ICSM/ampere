Advanced usage
==============

The previous guides described how to do fairly simple things with AMPERE like defining a model. However, you will often want to do something more complex than that. These tutorials are intended to help you achieve that.

Model comparison
----------------

Which of several models do the data support? :doc:`compare` is the guide: a
table of evidences and Bayes factors for runs over the same data, bridge
sampling for the engines that do not estimate an evidence themselves,
Savage–Dickey density ratios for nested models, model-averaged predictions, and
when to trust each.

Noise models: beyond the default kernel
------------------------------------------

:doc:`concept` introduces the flexible likelihood with its default
Matérn-3/2 kernel; :doc:`kernels` is the full reference for
:class:`~ampere.core.GaussianProcessNoise`'s algebra, for the cases the
default does not cover.

**A residual with a period** — interference fringing, an instrumental
ripple — wants :class:`~ampere.core.SHO`, celerite's damped
simple-harmonic-oscillator term, rather than a stationary Matérn kernel that
has no notion of periodicity at all. Composed with the default through
:class:`~ampere.core.Sum`, a broad Matérn plus a narrow ``SHO`` still costs
O(N) on :class:`~ampere.core.QuasisepGP` — a sum of quasiseparable terms is
quasiseparable, because the semiseparable generators concatenate and the
ranks simply add. ``examples/m2_misspecification/fringing.py`` demonstrates
exactly this: refitting M2's ``fringing`` scenario with ``Matern32 + SHO``
against the stationary default, with the bias and calibration improvement
reported.

**A residual correlated in two different ways at once** — a missing patch
of sky with a spectral profile, smooth across spatial frequency and sharp
across wavelength — wants a :class:`~ampere.core.Product` of two kernels,
each acting on a named subset of the container's axes through the
``axes=`` selector, rather than one isotropic kernel that cannot express
two structures on two coordinates simultaneously. :doc:`interferometry` §6
measures this case end to end.

**A kernel ampere does not ship** works on the dense solver the moment you
write its covariance function — :class:`~ampere.core.Kernel` is a public
ABC — and reaches the O(N) path once you register its celerite
representation with :func:`~ampere.core.register_quasiseparable_term`, out
of tree, with no change to ``ampere.core``. :doc:`kernels` §6 walks through
the registration with the same trivial worked example
``tests/core/test_kernels.py`` uses to prove the route.

Shrinkage priors on kernel amplitudes
-------------------------------------

A ``Sum`` of noise kernels is as easy to write as one kernel, and that freedom needs a guard: a component the data do not need will otherwise be fitted to whatever the others leave over. :func:`~ampere.core.shrinkage_horseshoe` declares the guard — one global scale shared by every component, one local scale per component under it, and each component's amplitude under its own local scale — and :func:`~ampere.core.with_shrinkage` puts it on a kernel without changing anything else about it. :doc:`kernels` §1 is the reference for both, with the declaration written out; here is the short form, which names the amplitudes of the two components by their labels:

.. code-block:: python

    kernel = with_shrinkage(
        Sum(Matern32(...), Matern32(...), labels=("broad", "narrow")),
        shrinkage_horseshoe(("broad.amplitude", "narrow.amplitude")),
    )

The shared global scale is what makes this a *sparsity* prior rather than several independent shrinkage priors: a component the data insist on pulls the global scale up, and every other component is then shrunk against that same scale. Reach for it whenever you add a second or third term to a ``Sum`` — a broad term for the smooth residual plus a narrow one for the structure the model has not got, say — and you do not know in advance that the data support all of them. It is the recommended prior for any ``Sum`` of noise components, and the same hierarchical shape is what the warped kernels' default priors give their knots (:doc:`kernels` §3).

It is not the right tool when the question is *which structure*, rather than *how many components*. The prior shrinks amplitudes towards zero; it does not tell two components which of them should survive, so if the data cannot distinguish the terms (two nearly degenerate Matérn terms are the extreme case), the prior decides the split, and an answer that depends on the prior is a statement about the prior. Nor does it help when a single component has the wrong *shape*: shrinking its amplitude only hides the misfit, and the remedy is a different kernel (:doc:`kernels` §3's warps, for a deviation whose length scale changes across the band). For a lone component with a sensible amplitude prior of its own there is nothing to share a scale across, and the three levels only add a funnel to the posterior, which an ensemble sampler explores unevenly (:doc:`m2_misspecification` makes the same point about its own assertions).

What the M2 study measured is on :doc:`m2_misspecification`, under "A sum of noise components needs a sparsity guard". Two nearly degenerate Matérn terms were fitted to a spectrum whose deviation has exactly one smooth component, so the likelihood pins their total and says almost nothing about how it is divided. Under a flat prior the larger amplitude had a posterior median of 0.0118 Jy and the median ratio of the smaller amplitude to the larger was 0.254, with 0.257 of the posterior mass below a ratio of 0.1; under the horseshoe the figures were 0.0077 Jy, 0.087 and 0.537. The redundant component's share fell by a factor of 2.9 and the posterior mass at "the fit chose one component" rose by 2.1, while the component the truth does have survived — which is the check that matters, since a prior that shrank everything would move both numbers together and be useless. ``python -m examples.m2_misspecification.many_lines --shrinkage`` prints that table.

**What is and is not the regularised horseshoe.** The default ``tail="regularised"`` is Piironen and Vehtari's idea in the form this version of ampere can declare, not their exact construction. Their slab bounds the local scale through :math:`\tilde\lambda_j^2 = c^2\lambda_j^2/(c^2 + \tau^2\lambda_j^2)`, which is a deterministic function of two sampled parameters, and the parameter contract declares parameters and priors rather than deterministic nodes. What it declares instead is a gamma-tailed local scale, ``gamma(a=1/2, scale=tau)``: the same spike at zero, where all the shrinkage comes from, with an exponential tail in place of the Cauchy one, which bounds the tails and calms the geometry as the slab is meant to. The exact slab waits on a ``Derived`` node (see :doc:`kernels` §1 and ``likelihoods.md`` §6 for the account); ``tail="cauchy"`` gives the plain horseshoe if you want the heavier tail.

Populations: fitting many objects together
------------------------------------------

Sometimes the objects are not independent: a hundred discs, each with its own
spectrum and its own fit, whose spectral indices you believe are drawn from
*one* distribution. Fitting them separately throws that belief away; fitting
them with a shared index asserts something much stronger than you believe.
The middle is a hierarchical, or population, model — each object keeps its own
value, and the values are draws from a parent distribution whose parameters
are fitted too.

:class:`~ampere.core.Population` is how you say that, and the point of it is
that you say it **once, where you compose the fit**, not inside each object's
model:

.. code-block:: python

   from ampere.core import FittingProblem, HierarchicalPrior, Parameter, Population
   import scipy.stats as st

   discs = Population(
       "discs",
       members=[Parameter("index", HierarchicalPrior("norm", {"loc": "mu", "scale": "sigma"}))],
       hyperpriors=[Parameter("mu", st.norm(-1.0, 1.0)),
                    Parameter("sigma", st.halfnorm(0.0, 1.0))],
       over=[f"disc{i}" for i in range(50)],
   )
   problem = FittingProblem(models, datasets, populations=[discs])

``models`` here is fifty ordinary models — library models, written by someone
who had never heard of your survey. None of them declares ``mu`` or ``sigma``,
and none of them is modified: the declaration replaces each one's own prior on
``index`` with its draw from the population, and hands it back a plain scalar
under the name it already uses. ``problem.parameters`` then holds ``discs.mu``,
``discs.sigma`` and one array-valued ``discs.index`` of fifty elements — 52
dimensions, three parameter objects.

That last sentence is the reason to prefer this over writing the hierarchy out
by hand. The fifty draws are **one** parameter, so they are one sample site,
and on the torch and jax backends they lower to a real ``pyro``/``numpyro``
plate; NUTS then fits the whole population jointly. The hand-written form —
fifty scalar parameters sharing a prior — is still available as
``Population(..., layout="flat")``, declares exactly the same density, and is
refused above 128 members, because the prior evaluation is linear in the
number of parameter *objects*: measured at 46 ms per evaluation at a hundred
members and 373 ms at a thousand, against about 1.3 ms for the same structure
as one plate. A user who has read that cost and wants the flat layout anyway
can turn the refusal into a loud warning with
``ampere.core.settings.override(flat_population_cap="warn")`` — a one-field
setting, not a ``Population`` argument, and it does not change the limit.

A hierarchical prior's default unconstraining bijection is inferred, not just
for location-scale families: a shape family whose support does not move with
its shape — ``gamma``, ``beta``, ``lognorm`` — infers correctly provided at
least one shape argument is given as a constant, while a family whose support
does move with its shape (``truncnorm``) still asks for an explicit
``Parameter(bijection=...)``.

Two companions are worth knowing about:

- :meth:`DatasetCollection.plate <ampere.core.DatasetCollection.plate>` builds
  the population from a list of datasets in order, which is the natural form
  when each member *is* a dataset — a spaxel of an IFU cube, an échelle order,
  one catalogue entry. The draws are routed to the models those datasets name.
- :func:`ampere.results.fit_population` gets population hyperparameters out of
  fits you have **already run**, by importance reweighting, with no joint fit
  at all. It cannot shrink the members towards each other the way a joint fit
  does, but it costs nothing beyond the archive and scales to any number of
  objects. Fit jointly when the members are being fitted anyway or when the
  shrinkage is part of the answer; reweight when the archive already exists.

Your own routine in a native problem
------------------------------------

You have a routine ampere cannot trace: a Fortran opacity code behind :mod:`ctypes`, a C interpolator, a numpy function you do not want to rewrite.
It can still sit inside a torch or jax problem.
Wrap it, say what it returns, and every gradient-free engine runs it on the native path with the rest of the likelihood on the backend:

.. code-block:: python

    from ampere.backends.jax import ForeignModel, configure_x64
    from ampere.core import ForeignOutput, Parameter

    configure_x64()

    def my_flux(wavelength, temperature, scale):   # micron in, Jy out, numpy throughout
        return my_library.sed(wavelength, temperature, scale)

    model = ForeignModel(
        my_flux,
        output=ForeignOutput(wavelength_grid, channels="sed"),
        parameters=[Parameter("temperature", st.uniform(20, 100)), Parameter("scale", st.uniform(0, 5))],
        version="my_library 2.1",
    )

The routine is called as ``fn(grid, **values)``, with a float64 array and one Python float per scalar parameter, and must return a float64 array of the grid's shape.
Anything else is refused by name. Set ``fixed_grid=True`` on the output if it only answers on its own grid; otherwise it is called on whatever grid your instruments ask for.
:class:`ampere.backends.torch.ForeignModel` and, for the reference backend, :class:`ampere.core.ForeignModel` take the same arguments.

**Gradients.** A host routine has none, so ``DIFFERENTIABLE`` is ``False`` and NUTS and VI refuse the problem, naming the model.
You can declare one.
``jacobian="finite-difference"`` needs an explicit ``step=``, in each parameter's own unit (``{"temperature": 1e-3, "scale": 1e-5}``), and costs **one extra call per parameter per gradient**: a good trade for a millisecond routine with five parameters, and a bad one for a radiative-transfer code.
If you have the derivatives, pass a function returning them by parameter name instead.
A number is an absolute step, not a fraction of the value, and should be small beside the parameter's scale.
A step that is too large biases the gradient and one that is too small drowns it in rounding, or in the routine's own convergence noise, so check it, as below, before trusting a NUTS run.
A routine that works in float32 needs a larger step than you might expect: about 2e-5 of the parameter's own size is the smallest that is safe.

There are two options for when a plain forward difference is not good enough:

* ``jacobian="central-difference"`` steps both ways. It costs two calls per parameter instead of one, and its error falls with the square of the step: on the opacity routine below, with a step of 1e-4, it is wrong by 1.4e-7 where a forward difference is wrong by 4.9e-3.
* :class:`~ampere.core.RelativeStep` makes the step a fraction of the value, for a parameter that ranges over decades. For ``sqrt(a)`` at ``a = 1e-8``, a step of 1e-4 gives a slope that is 98 per cent too small; ``RelativeStep(1e-4)`` is right to 3e-5. At zero a fraction of the value is no step at all, so give a ``smallest=`` if the parameter can pass through it. It can be given for one parameter among others: ``step={"temperature": 1e-3, "abundance": RelativeStep(1e-4)}``.

**Check the slope before the fit.**
:func:`~ampere.core.check_jacobian` takes the slope again with another step, or, if you wrote the Jacobian yourself, compares it with a central difference whose step you give:

.. code-block:: python

    from ampere.core import check_jacobian

    print(check_jacobian(model, {"temperature": 60.0, "scale": 1.2}))

It reports, by parameter, a slope that is zero, one that changes with the step, and a Jacobian that disagrees with the difference.
Its verdict is on the largest disagreement of any output over the largest slope of any output, so it cannot see a slope that is badly wrong only in outputs that respond far less than the others: in a float32 routine where half the outputs responded 500 times less, theirs were up to 42 per cent wrong and the verdict was "ok, to 0.2 per cent".
``worst_output`` on each of its ``slopes`` is the largest disagreement of a single output relative to its own slope, and the report mentions it when it is above the tolerance.
A slope of zero is flagged although it can be right, at a minimum for instance; the message says whether the outputs responded.
Try a few points, and some near the edges of the prior.

**A step the routine cannot see.**
Two faults stop the run, with an error naming the parameter, its value and the step: a step so small that adding it does not change the value (1e-5 on a value of 1e12), and a difference that is not finite although the routine's output is.
A third gives a warning, once per parameter: the step left the whole output bit-identical, so the gradient there is exactly zero.
That is right for a routine that is flat there, because it clips or saturates, and wrong for one that computes in float32, or reads a table or rounds its output, and never saw the step.
If you were not expecting a flat routine, give a larger ``step=`` or a callable ``jacobian=`` before using the fit.
A fourth is silent: a step that moves *some* of the outputs of such a routine and not the others gives a wrong slope and no warning, and only ``check_jacobian`` finds it.
On jax the error arrives as a ``JaxRuntimeError`` with a long traceback inside it: the line that begins ``ForeignDerivativeError`` is the one to read.

**The step stays inside your prior.**
A table valid on ``[0, 4]`` under a ``U(0, 4)`` prior can be differentiated up to its edges: where a ``ForeignModel``'s step would cross a bound of the parameter's prior, it is taken the other way.
Which way depends on the parameter's value and on nothing else, so NUTS stays exact.
At the value where a forward difference turns, its slope jumps by the step times the second derivative, twice the difference's own error: by 0.24 for ``a**3`` near 4 with a step of 1e-2.
A central difference next to a bound stays second order, with twice the error it has away from one.
A parameter that is derived, or whose hierarchical prior has bounds that move with its hyperparameters, has no fixed bounds to respect, also where you gave that prior a ``bijection=`` of your own.
**An unbounded prior protects nothing**: if the routine is valid only on part of what the prior allows, as a table under a normal prior is, a step can leave its range. Give the parameter a prior that ends where the routine does.
Nor has a bare ``ForeignFunction`` (``self.FOREIGN``, below), which does not know your priors: it is called at ``value + step``, and the routine's own error stops the run if that is outside its table.
There, let the table reach one step further than the prior if you can.
A negative step cures the upper bound and moves the problem to the lower one, and listing the exception in ``failures=`` keeps the run going with a gradient that is NaN within one step of the bound.

**One foreign piece in a native model** is usually the better shape, because the native part then keeps its own exact gradient and only the routine's own arguments need a declared one.
Inside a :class:`~ampere.core.PortableModel`, ``self.FOREIGN`` is the wrapper for whichever backend the model runs on:

.. code-block:: python

    class OpacityDust(PortableModel):
        def __init__(self, wavelength, **kwargs):
            super().__init__(wavelength, **kwargs)
            ...                                    # temperature, log_mass, log_size
            self.opacity = self.FOREIGN(
                grain_opacity, ["log_size"], jacobian="finite-difference", step=1e-4,
                version="kappa-1.0",
            )
            self.DIFFERENTIABLE = self.opacity.DIFFERENTIABLE

        def _flux(self, grid, context):
            return column(context) * self.opacity(grid, context) * planck(grid, context)

The ``self.DIFFERENTIABLE`` line says that the model has a gradient when its routine does.
If you forget it nothing goes wrong: when the problem is composed, AMPERE looks for routines with no ``jacobian=`` in every model, instrument step and noise model and in the objects they hold, and NUTS and VI refuse the problem, naming the routine and where it is.

**When the routine's arguments are all held fixed** no Jacobian is needed.
A ``ForeignModel`` whose parameters are all fixed works that out for itself.
If it is a part of another model, NUTS and VI also check that the outer model always passes it the same values, and stop, naming the argument, if it does not; emcee, dynesty and the other gradient-free engines do not need this and do not check it.
They can only check a call that your model makes directly.
NUTS and VI refuse the problem, when you build the engine, if they find the routine called in one of these ways:

* from a helper that you compiled yourself with ``jax.jit``: leave it uncompiled, since AMPERE compiles the whole density;
* on jax, from a function whose trace jax keeps although you compiled nothing, which is one wrapped in ``jax.checkpoint``, the body of a ``lax.scan`` or a branch of a ``lax.cond``, if you store it or define it at module level: write it as a lambda or a function inside ``_flux``;
* from another thread: call it on the thread that runs your model;
* by another fit that is running in another thread while you build the engine: build the engine first.

Or wrap the routine with ``fixed_arguments=True`` as below, which works in all of them.
If you use a compiled helper in an instrument step, the order of the fits matters as well: NUTS after emcee may be refused where NUTS before emcee runs.

This is found at the problem's reference values only.
A call of that kind that is made only elsewhere in the parameter space is not found, and its gradient would be wrong without an error; a stored ``lax.cond`` branch that is not taken at the reference values is enough for that.
A call in another process is not found either: AMPERE warns that the routine was not called.

If you apply one routine to several constants, use ``vmap`` over them; ``lax.scan``, ``lax.map`` and a Python ``if`` that reorders the calls are refused.
Anywhere else, say so where you wrap the routine::

    self.opacity = self.FOREIGN(grain_opacity, ["log_size"], fixed_arguments=True)

AMPERE checks it as the fit runs: a call with other arguments than the first one's stops the run, naming the argument.
For a second fit at another fixed value, wrap the routine again.

.. warning::

   ``fixed_arguments=True`` says nothing about the *grid*.
   If your code shifts the grid by a fitted parameter, such as a redshift, and cuts it from the graph on the way (``detach``, ``stop_gradient``, or a copy into numpy), the gradient of that parameter is wrong and no error says so.
   AMPERE warns once when such a routine has been called on more than 64 different grids.
   Pass the parameter to the routine as an argument, with a ``jacobian=``, and shift the grid inside it.

``examples/foreign_opacity/`` is that model in full: a grain-size quadrature with a Fortran calling convention, its ``ctypes`` wrapper, one-line twins on both backends and a NUTS fit.

**A fitted slope.**
A callable ``jacobian=`` need not be the routine's own derivative.
You can tabulate the routine beforehand, fit something smooth, and return the *fit's* derivative, while the routine itself still supplies every value:

.. literalinclude:: ../../examples/foreign_opacity/surrogate.py
   :language: python
   :pyobject: fitted_slope

.. code-block:: python

    problem = build_problem("jax", jacobian=fitted_slope(GRID), approximate_jacobian=True)
    run = NUTSEngine(problem).run(draws=500, warmup=500, initial=optimise(problem, method="scipy"))

``python -m examples.foreign_opacity.surrogate jax`` runs this example in full. Its slope is about five per cent wrong at the answer, and its posterior agrees with emcee's.
Change ``version=`` when you refit, because the hash of the function's source cannot see the fit's numbers.

NUTS accepts or refuses each step on the density itself, so a poor slope costs calls and does not move the answer.
**That holds on two conditions**: the routine is deterministic, and the fit is frozen before the first kept draw.
Variational inference, ``optimise(method="map")`` and :class:`~ampere.inference.BlackjaxEngine` have no such step and inherit the slope's error.
``approximate_jacobian=True`` tells AMPERE that the slope is not exact, and those engines then warn, naming the routine.
Declaring it, like changing the step or its rule, changes the problem's hash: anything cached for the problem before is not found again, and is computed anew.

We measured fitted slopes with numpyro's NUTS:

* *The answer stays right.* At eight arguments the largest shift of a posterior mean was 0.011 standard deviations; a deliberately wrong target, for comparison, moved it by 0.85.
* *It can pay.* At three arguments it took 13 calls of the routine per effective sample, against 52 for forward differences; with 24 native parameters beside them, 118 against 472. Both posteriors were nearly Gaussian.
* *A wrong slope caps the acceptance rate, however small the step.* The cap was 1.00 at three arguments, 0.91 at eight, and 0.74 on an optical-depth degeneracy. Where it is below the sampler's target, the step size collapses. On that degeneracy a fitted slope took 138,000 calls per effective sample, against 4,230 for forward differences and 146 for emcee; on a sharp moving edge, 576,000 against 318 and 89.
* *Raising the target makes it worse.* A ``target_accept_prob`` of 0.95, the usual answer to divergences, collapsed six of seven runs at eight arguments.

**Use emcee, started from the optimiser's mode, instead** when the whole model is the routine and the posterior is curved, bounded or multimodal, or has about eight arguments.
We have not measured pyro or the torch backend, AMPERE's default diagonal mass matrix, noisy routines, or a few foreign arguments among many native parameters with a *curved* posterior.

**What it costs.** Every evaluation leaves the compiled computation.
On a GPU the arguments are copied to the host, the device waits, and the result is copied back, so a foreign model is worth placing there (``device="cuda"``) only when something else in the likelihood, a large Gaussian process say, is what the GPU is for.
On the CPU it is the routine's own running time that matters.
A batched density hands the whole stack of parameter vectors over in one crossing and loops over your routine there; pass ``vectorised=True`` if the routine takes the stack itself, in which case every value arrives with a leading axis, of length one for a single evaluation, and the result must have one too.

**Several calls at once.**
You can have the calls of a finite difference, and the parameter sets of a batched density, made side by side by a pool of workers.
Before you do, find out whether your routine is safe to run twice at the same time.

.. warning::

   **Threads can give wrong numbers with no error.**
   :mod:`ctypes` releases Python's interpreter lock while a compiled routine runs, so a pool of threads really does run it several times at once, in the same memory.
   A routine that keeps anything there (a Fortran ``COMMON`` block, a ``SAVE`` variable or one given a value where it is declared, a C ``static``, a scratch file with a fixed name) then mixes one call's numbers with another's.
   Nothing can detect this, and the fit goes on with wrong values and slopes.
   **If you do not know that the routine is thread-safe, use processes**: each has a memory of its own.
   A scratch file with a fixed name is shared by processes too.
   A routine that hands back its own buffer, the same memory at every call, is right in series and wrong under threads for the same reason.

.. code-block:: python

    from ampere.core import ProcessExecutor

    if __name__ == "__main__":
        with ProcessExecutor(8) as pool:
            model = ForeignModel(
                my_flux, output=..., parameters=[...],
                jacobian="finite-difference", step={"temperature": 1e-3, "scale": 1e-5},
                executor=pool,
            )
            ...                                    # compose the problem and run it in here

The numbers are those of the calls made one after another, to the last bit (on jax with processes this needs a POSIX system if the routine computes with numbers below 1e-308, and AMPERE warns where it cannot promise it).
For a routine that takes 0.1 s, with eight parameters, the density and its gradient took 0.90 s in series and 0.21 s with eight workers (1.71 s and 0.31 s for central differences), alike on the three backends.
It pays for a routine that takes tens of milliseconds or more, because handing a call to a process costs a fraction of a millisecond.

* **Processes need to import your routine**, so define it, a ``jacobian=`` function and the exceptions in ``failures=`` at the top level of a module, not in a notebook or as a lambda. In a script, keep the work under ``if __name__ == "__main__":``, as above. The function is sent afresh for each gradient, so let it read a large table from its module rather than carry it.
* **A call that is lost stops the run.** If a worker dies, or passes the ``timeout=`` of the executor, you get a :class:`~ampere.core.ForeignCallLostError` naming the routine and the arguments, also where ``failures=`` lists every exception: a slope with that point missing would be wrong. An exception of the routine's own does what it does without a pool.
* **A single call is made directly**, without the pool, so its ``timeout=`` does not apply and a crash is a crash of your run. That is every evaluation by emcee, and a forward difference of a routine with one scalar argument.
* **A routine that calls another wrapped routine.** If the inner one has no ``jacobian=`` (a ``ForeignModel`` whose parameters are all fixed, say), NUTS and VI must check that it is always called with the same values, and cannot do so inside a pool. They refuse the problem, naming both, even if nothing varies. An inner one declared ``fixed_arguments=True`` is refused with any engine. Take the executor off, or call the inner routine itself, unwrapped, and make whatever varies in it an argument of the outer one that has a slope. Without an executor AMPERE does make this check, except on jax once the density is compiled, which is how NUTS and VI run it: there a value that you cut from the graph loses its slope and no error says so.
* **The executor stays in its own process.** If you also give ``simulate_many`` a :class:`~ampere.core.ProcessExecutor`, or fork, or copy the wrapped routine with ``pickle``, ``copy.copy`` or ``copy.deepcopy``, the copies make their calls one after another, and AMPERE warns once.
* **Interrupting a run** with Ctrl-C does not stop the calls that are under way. With processes you get the prompt back at once, but the workers finish those calls and the next gradient waits behind them; with threads the interrupt arrives only when they end.
* **A pool of your own** from :mod:`concurrent.futures` works too. On jax, start its workers before the fit: one that starts during a compiled call goes on treating numbers below 1e-308 as zero in whatever else it does. AMPERE's own executors leave no such worker behind.
* **It is recorded, and is not part of the run's identity.** A run says which class of executor each routine had (``executor``, and ``executor_workers`` where you gave AMPERE's own a ``max_workers=``, beside the routine in ``ampere_foreign_callables``; a routine without one has neither), so you can tell later which results were made under threads. No hash includes it: runs with and without a pool compare equal, and nothing cached is lost.
* ``vectorised=True`` and ``executor=`` together are refused, since a vectorised routine is given all the rows in one call.

**When it fails.** List the exceptions that mean "this point cannot be computed" in ``failures=``: they score as ``-inf``. Any other exception stops the run, because it is probably a bug.
A routine that returns NaN or infinity without raising is treated as having failed at that point too. If only the stepped point of a finite difference fails, the density there stands and the gradient is NaN.

**What the run records.** The routine's qualified name and a hash of its Python source, in ``ampere_foreign_callables``, and both enter the model hash a cached artefact is keyed on.
A hash of a wrapper cannot see the compiled library behind it, so say which version it is with ``version=``.

**It is found wherever you hold it**: on a model, an instrument step or a noise model, in a list or a dictionary, or in a helper object any of them holds.
The record says where, as ``instrument.gain.helper.routine`` under the dataset's label.
What is *not* found is a ``ForeignFunction`` that you build afresh inside a method, keep in a dictionary or an object at the top of a module (``ROUTINES["grain"]``) or in a ``pandas`` table, reach through another module's function, get from a mapping that makes its values on request, or attach to an array or a tensor, and a routine that you call without wrapping it.
Swapping one of those changes the fit and no hash, and ``version=`` does not help there.
When you compose the problem AMPERE warns, naming the place, about an object that it cannot look into, about a dictionary whose keys are objects of your own class (it then cannot record which key goes with which routine), and about a routine that belongs to another piece and is reached only through an object that points back to this one, such as a project that lists all your steps.
It cannot warn about the cases in the list above, because nothing shows it that something was missed.
Hold the wrapped routine on the piece that calls it, wrapped once for each place that uses it; if you cannot, register a number that you change with the routine, ``self.register_buffer("routine_version", 2.0)``, which the hashes do include.


Very slow models
----------------

AMPERE allows you to use a wide variety of models to interpret your data, which may include models which take a very long time to compute, or whose likelihood cannot be written down at all — a compiled radiative-transfer code behind a Python call, say.
If the routine is slow but its likelihood is an ordinary one, "Your own routine in a native problem" above is the shorter road.
Otherwise simulation-based inference is the right tool: :class:`~ampere.inference.SBIEngine` trains a neural network on simulated ``(theta, x)`` pairs, drawn through :meth:`~ampere.core.dataset.FittingProblem.simulate_many`, instead of consuming ``log_prob``.
It runs under a process pool with per-simulation timeouts and crash capture, so a slow or occasionally-crashing external simulator is the case it is built for rather than an edge case it tolerates.
:doc:`sbi` is the full tutorial — a black-box simulator fitted end to end, caching the trained posterior, truncated marginal ratio estimation for a tighter fit, and checking the result is calibrated; the runnable scripts are ``examples/sbi/``.

.. note::

   This is the **current** route. ``ampere.infer.sbi`` is legacy and frozen
   (``pip install "ampere-astro[sbi]"`` unlocks either): it still runs and is the
   fullest worked example of an SED fit in this repository's legacy
   notebooks, but it gains nothing new and the two APIs do not interoperate
   — see :doc:`migrating`'s ``SBI_SNPE`` row. :class:`~ampere.inference.SBIEngine`
   is where new SBI work lands, over ``sbi`` 0.27 (NPE, NLE, NRE and TMNRE),
   consuming the same :class:`~ampere.core.FittingProblem` every other v2
   engine does.


Embedding networks for automatic summary statistics
-----------------------------------------------------

Neural posterior/likelihood/ratio estimation needs a fixed-size summary of the observed data to condition the network on. When your data is high dimensional, comparing raw simulated and observed data directly makes training slow and can make a poor summary; a network that learns the summary statistics — an embedding network — usually does better than one hand-picked, and generalises across problems a hand-picked one would not.

:class:`~ampere.inference.SBIEngine` supports this two ways, chosen with ``layout=``/``embedding=``. The default, ``layout="flat"``, is a fixed-size vector — each dataset's observed values, masked samples dropped, concatenated in ``datasets`` order — which is the simple, sufficient choice for a single fitting problem, since the data layout never changes between simulation and inference. Where the layout itself can vary between simulated draws — irregular sampling, missing data, or amortising across differently-configured instruments — ``layout="set"`` packs every dataset through the coordinate–value–mask **encoding** (:class:`~ampere.core.encoding.EncodingLayout`) and reads it with a masked permutation-invariant (``embedding="set"``) or attention (``embedding="transformer"``) network, so the summary is learned over data whose shape is not fixed in advance. Both are ``sbi`` 0.27 nets behind an ampere wrapper that handles the mask column and pools every retained token, at a default output width of ``max(2 * free_size, 32)`` — a default, not a finding: which width and readout suit which combination of data, model and structure is a deferred study (``DEVELOPMENT_PLAN.md`` §6). :doc:`sbi`'s "Embedding choices" section works through both, and the legacy dict-based embedding vocabulary this section used to describe is documented, under the legacy warning, in :doc:`notebooks/Embedding_nets`.

Parallelised evaluation
-----------------------

There is deliberately **no multiprocessing pool** in :mod:`ampere.inference`.
The failure history a run records is per-process, so a pooled run would leave every worker with its own counts and the run's aggregate silently incomplete; aggregating them properly is real work rather than a keyword argument, and it is not done yet.

Two things do already parallelise the evaluation, and neither needs a pool.
On the torch backend, ``log_prob_unconstrained_batched`` evaluates a whole stack of parameter vectors in one ``torch.func.vmap`` call, for any problem whose parts all report ``BATCHABLE``.
On either differentiable backend, the gradient itself is what buys the speed: a NUTS draw guided by a gradient is worth many blind ensemble evaluations, and :doc:`m2_misspecification` measures both sides of that trade.
Failing those, you can parallelise your model itself if that makes sense.


Defining new data types
-----------------------

AMPERE packages a selection of container types suitable for the most common astronomical datasets - spectra, photometry, images, cubes, time series, interferometric visibilities and closure phases - but these might not always cover what you need.

In v2 a container **kind** is a registered, extensible thing rather than a fixed list: :func:`ampere.results.register_kind` adds yours, :func:`~ampere.results.registered_kinds` lists what is known, and the registration is what lets a run store, hash and reload data of your kind alongside everything else.
:doc:`interferometry` is now the worked guide, not a sketch — a kind-changing step, a complex container, and the two composition shapes ("two instruments on one channel" and, in :doc:`astrometry`, "one model, two channels") that ship — written as a template a new modality follows section by section. The design sketches in ``docs/design/modalities/`` cover what has not shipped yet - IFU cubes, awkward instruments, and the joint 2-vector GP over correlated channels deferred to Phase 5 - and are the place to start for those.
