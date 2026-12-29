Comparing models
================

You have fitted the same data with two or more models and want to know which of
them the data support. The Bayesian answer is a ratio of **evidences**. A
model's evidence, :math:`Z = p(y \mid M)`, is its likelihood averaged over its
prior; the ratio of two is the **Bayes factor**, which multiplies whatever odds
you gave the models beforehand. A model is charged for prior volume the data
rule out, so an extra parameter has to earn its place.

The functions on this page are all in :mod:`ampere.results` and work on runs
you already have, including ones read back from netCDF.

.. list-table::
   :header-rows: 1
   :widths: 32 34 34

   * - You have
     - Use
     - It needs
   * - Runs from a nested engine
     - :func:`~ampere.results.evidence_table`
     - Nothing more: the evidence is stored in the run
   * - A run from emcee, zeus or NUTS
     - :func:`~ampere.results.bridge_evidence`
     - The problem, and one model evaluation per proposal draw
   * - A run of a model, and the question whether one of its parameters should
       have been held fixed
     - :func:`~ampere.results.savage_dickey`, as a check
     - Both problems, but a run of the wider one only
   * - Several models, and a prediction to make
     - :func:`~ampere.results.average_predictives`
     - A table, and each run's stored predictions

Nested sampling and the bridge are the routes to an evidence and to a Bayes
factor. Savage–Dickey is a cross-check on them (see
:ref:`when to trust each estimator <compare-when-to-trust>`).

The table
---------

.. code-block:: python

   from ampere.inference import DynestyEngine
   from ampere.results import evidence_table

   table = evidence_table({
       "one component": DynestyEngine(problem_1).run(),
       "two components": DynestyEngine(problem_2).run(),
   })
   print(table)
   table.bayes_factor("two components", "one component")

The table takes any run that carries ``ampere_log_evidence``,
``ampere_log_evidence_err`` and ``ampere_evidence_method``, whichever engine
wrote them, and prints the method beside the value. It gives the log Bayes
factors against the best model (or the ``reference=`` you name) and the
posterior probability of each model, with the evidences' errors propagated to
both. The models are equally probable beforehand unless you pass
``prior_probabilities=``.

**Runs over different data are refused.** Evidences are comparable only if every
model was asked about the same numbers, so the runs must share a data hash. A
changed mask, uncertainty or dataset label is a difference; the message names
the dataset.

**An approximate Gaussian-process solver is marked.** A run fitted with
:class:`~ampere.core.HilbertSpaceGP`, :class:`~ampere.core.VecchiaResponseGP` or
:class:`~ampere.core.EquispacedFourierGP` has the evidence of its approximation.
The printed table puts an asterisk on that model's method and explains it below:

.. code-block:: text

   ========  ======  =====  ================  ======  =====  ==============
   model     ln Z    error  method            ln BF   error  probability
   ========  ======  =====  ================  ======  =====  ==============
   flexible  -3.000  0.100  nested_sampling*  +0.000  0.000  0.731 +/- 0.03
   rigid     -4.000  0.100  nested_sampling   -1.000  0.141  0.269 +/- 0.03
   ========  ======  =====  ================  ======  =====  ==============

   * likelihood evaluated with an approximate GP solver (HilbertSpaceGP): ln Z is the approximation's.

``table.notes`` gives the same by model name, and is empty when there is nothing
to say. Building the table also warns, unless every model used the same
approximation with the same settings. Refit with an exact solver, or compare only
models that share the approximation.

A bridge or Savage–Dickey evidence from such a run is marked too, whether passed
to the table directly or stored with
:func:`~ampere.results.attach_evidence`, and
:func:`~ampere.results.bridge_evidence` and
:func:`~ampere.results.savage_dickey` warn as they compute it. An
``Evidence`` you construct by hand says nothing about a solver and is not
marked. Nor is a run whose approximate solver belongs to a
:class:`~ampere.core.JointGaussianProcessNoise`, which the run does not record:
check that solver yourself.

**The prior is part of the model.** Doubling the width of a uniform prior
that the data already constrain costs :math:`\ln 2` in :math:`\ln Z` and changes
nothing about the posterior. If a prior range was chosen for convenience, the
Bayes factor inherits that choice; quote it with the prior, and vary the prior to
see how much it matters. If your parameters have no physical meaning and their
priors no justification, predictive measures such as ArviZ's leave-one-out
cross-validation are the better question (every ampere run is an ArviZ
``DataTree``).

Bridge sampling: an evidence from posterior draws
-------------------------------------------------

.. code-block:: python

   from ampere.results import attach_evidence, bridge_evidence

   evidence = bridge_evidence(run, problem)
   evidence.log_evidence, evidence.log_evidence_err

   evidence_table({"one component": evidence, "two components": nested_run})
   attach_evidence(run, evidence)      # optional: store it in the run

This is the iterative optimal bridge of Meng and Wong (1996). It fits a normal
distribution to half of the run's draws, in the coordinates where every
parameter is unbounded, draws from it, and combines the posterior density of
those draws with that of the other half. It is applied to one model at a time,
so the models need share nothing but the data.

It uses each stored draw's ``log_prior`` and ``log_likelihood``, which every
engine stores, and evaluates the model only at the proposal's draws (at most
5000 by default; ``executor=`` spreads them over processes). A run stored
without those columns is refused, and so is one whose draws come from an
approximation (variational, Laplace, Pathfinder or simulation-based).

**The chains must mix.** The error is computed from the draws, so it leaves out
whatever the chains never reached. The function warns when the posterior draws in
the bridge are worth fewer than 100 independent ones; run the sampler for longer
or thin less aggressively, and check convergence. Measured on a curved posterior
with an exact answer, with four random-walk chains thinned by different amounts
(60 runs each):

=============================  ====  ====  ====  ====  ====  ====
steps between stored draws     1     3     5     10    15    30
=============================  ====  ====  ====  ====  ====  ====
300 stored draws a chain
rms deviation / stated error   1.8   1.8   1.3   0.9   1.0   1.0
runs that warn                 100%  88%   62%   55%   55%   40%
1000 stored draws a chain
rms deviation / stated error   2.0   1.1   1.2   1.1   1.1   0.8
runs that warn                 77%   57%   58%   38%   33%   32%
=============================  ====  ====  ====  ====  ====  ====

So the warning marks slow mixing, and it is common where the error is too small.
It does not tell a good run from a bad one: over all the runs measured, those that
did not warn were no more honest than those that did (1.3 against 1.2), because a
chain that never visited the tail looks better mixed than one that did. No
warning is not a certificate.

Savage–Dickey: is this parameter needed?
----------------------------------------

If the narrower model is the wider one with a parameter fixed, the Bayes factor
is the wider model's posterior density at that value over its prior density
there. Nothing else has to be sampled, so a run you already have can say whether
the data want the parameter free. Treat the answer as a check: for a Bayes factor
to quote, estimate both evidences by nested sampling or the bridge.

.. code-block:: python

   from ampere.results import savage_dickey

   result = savage_dickey(wide_run, wide_problem, narrow_problem)
   result.log_bayes_factor             # positive favours the fixed value
   result.fixed                        # {"model.index": 2.0}

   # Beside the wider model's evidence in a table, as a cross-check.
   evidence_table({"free": wide_run, "fixed": result.evidence(wide_run)})

The parameters tested, and their values, are read off the two problems. For a
component the narrower model lacks altogether, say which value of the wider
model's parameter it corresponds to: ``at={"model.offset": 0.0}``.

That the models really are nested is checked at a few stored draws: with the
parameter at the fixed value, the two problems must give the same likelihood and
the same prior for everything else. The function also refuses a value at the edge of the prior
(an amplitude of zero under a prior that starts at zero, for instance), a
parameter with a hierarchical prior, and a value that hardly any draws reach. In
each case the way out is to estimate both evidences instead. A version for a value
at the prior's edge is later work.

Averaging predictions over models
---------------------------------

When no model wins outright, choosing one understates your uncertainty.
:func:`~ampere.results.average_predictives` draws from the mixture of the
models' predictions, each weighted by its probability:

.. code-block:: python

   from ampere.results import (
       add_posterior_predictive, average_predictives, plot_posterior_predictive,
   )

   runs = {"one component": run_1, "two components": run_2}
   add_posterior_predictive(run_1, problem_1)
   add_posterior_predictive(run_2, problem_2)
   average = average_predictives(evidence_table(runs), runs)
   plot_posterior_predictive(average.tree)

``group="predictions"`` averages the noise-free predictions of
:func:`~ampere.results.add_predictions` instead.

.. _compare-when-to-trust:

When to trust each estimator
----------------------------

The first three methods are in order of preference. The first two estimate an
evidence; the third does not, and should not be the source of one you quote. The
last is not part of ampere and stands outside the order:
:ref:`its section <compare-learnt-harmonic>` has the measurements behind its row.

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - Method
     - Trust it when
     - Be careful when
   * - ``nested_sampling``
     - Always the first choice for a new problem, and the only one here that
       looks for separate modes
     - The model is slow or has many parameters. The error is often a few tenths
       of a nat, so a Bayes factor near one needs more live points or a bridge
   * - ``bridge``
     - The chains have converged and the posterior has one mode, roughly normal
       in the unbounded coordinates. Then it is much more precise than nested
       sampling
     - The sampler missed a mode: the bridge cannot know, and its error will not
       say so. Chains that mix slowly give too small an error, with a warning
       below 100 effective draws. A strongly curved or heavy-tailed posterior gives
       a large error and, above 0.3, a warning
   * - ``savage_dickey``
     - As a cross-check on the two above, or to ask of a run you already have
       whether the data want a parameter free. The fixed value should lie among
       the run's draws, with one or two parameters fixed
     - The value is in the posterior's tail, where few draws set the density.
       Far enough out it is refused, and that refusal is itself a sign that the
       data dislike the value. The posterior changes sharply near the value: see
       below
   * - ``harmonic``, with a package you install
     - As a second opinion on the bridge from the same draws, without another
       model evaluation. The draws are nearly independent, in many chains that have
       all converged
     - The posterior has separate modes: the error is then usually too small (up
       to 2.6 times in the runs below). The sampler missed a mode: like the bridge, it
       cannot know

**Why Savage–Dickey ranks last.** Its error is an estimate, and near a sharp
feature of the marginal posterior it can be several times too small (3.4 times, in
the last row of the table below). Results that only just clear the refusal floor lean towards the
fixed model too, by about a third of a stated error, because the runs that pass
are those with a chance excess of draws near the value.

**Savage–Dickey near a sharp feature.** The density is smoothed over a kernel's
width, and part of the stated error is an estimate of the bias that causes. It is
an estimate, not a bound. Where the parameter's posterior has a cliff (typically
because another parameter's prior bound cuts it off) or far out in a tail, the
ratio can be off by several stated errors, always in the same direction, and more
draws help only slowly. Measured on a curved posterior with an exact answer, the
root mean square deviation in units of the stated error was:

=====================================  ==========  ==========
fixed value                            1000 draws  4000 draws
=====================================  ==========  ==========
three points in the smooth bulk        0.9 to 1.0  0.9
the peak beside a steep shoulder       1.4         1.4
on the steep shoulder                  1.4         1.1
just inside a cliff                    2.5         3.4
=====================================  ==========  ==========

The function warns when the smoothing part of the error exceeds the sampling part,
and when more than 70 per cent of the density comes from one side of the value,
which is what a cliff does. After the first, run the sampler for longer or estimate
both evidences, by bridge or by a nested engine; after the second, estimate both
evidences. That a cliff brings a warning and not a refusal is deliberate. The
error measured there, about half a nat, does not overturn a decisive ratio, and
the warning names the route to a number that can be quoted: the two evidences.
A few more things to know:

* **An error bar is the estimator's, not the model's.** It says how well
  :math:`Z` was computed, and nothing about whether either model is any good.
  Two poor models still have a Bayes factor. Look at the residuals first
  (:doc:`reading_the_diagnostics`).
* **The likelihood's level must be exact.** A posterior does not care about a
  constant in the likelihood; an evidence does. The approximate Gaussian-process
  solvers (:class:`~ampere.core.HilbertSpaceGP`,
  :class:`~ampere.core.VecchiaResponseGP`,
  :class:`~ampere.core.EquispacedFourierGP`) return the marginal likelihood of
  their approximation, so comparing a flexible-likelihood model fitted with one of
  them against a standard one compares the approximation, not the kernel you
  declared. Use an exact solver (:class:`~ampere.core.DenseGP`,
  :class:`~ampere.core.QuasisepGP`) for a comparison, or check that the evidence
  no longer moves as the approximation is refined. The table marks such runs where
  it can tell (see above). A surrogate likelihood learned
  by simulation-based inference has an approximate level too.
* **The draws must be the posterior's.** Draws from an approximation are refused.
  MCLMC's are accepted with a warning: it is a Markov chain without the
  accept-or-reject step that would make it exact, and the small bias that leaves
  is not in the error. Check such a result against a run from NUTS or a nested
  engine.
* **The tested parameter's prior width counts in Savage–Dickey too** (the
  Jeffreys–Lindley point): the ratio scales with that width exactly as an evidence
  does, so a wide enough prior favours the fixed value whatever the data.
* **Errors are combined as if independent.** A Bayes factor between a model and
  one whose evidence was derived from it by ``result.evidence(...)`` therefore
  has too large an error in the table, and so have the model probabilities; the
  Savage–Dickey result has the direct one. A bridge row and a Savage–Dickey row
  built from the same draws are also treated as independent, which they are not.

Methods to come
~~~~~~~~~~~~~~~

``ampere_evidence_method`` has a fixed vocabulary
(``ampere.results.EVIDENCE_METHODS``), and three of its words are reserved for
estimators that this version does not provide:

* ``harmonic``: the learnt harmonic mean, from posterior draws alone. Later work,
  behind an optional extra: :func:`~ampere.results.harmonic_evidence` says so and
  points to the bridge. Until then, :ref:`compare-learnt-harmonic` does it by hand.
* ``importance_sampling``: an amortised posterior used as the proposal against the
  exact likelihood.
* ``enfr``: an evidence learned from simulations, for models with no likelihood,
  recorded with the validation it passed.

.. _compare-learnt-harmonic:

The learnt harmonic mean, with ``harmonic`` installed by you
------------------------------------------------------------

**Read the licence first: it is not ampere's.** The package
`harmonic <https://pypi.org/project/harmonic/>`_ is released under the GPL-3 *and*
a second file, ``LICENSE_EXT.txt``, a "Non-Commercial Use License Condition",
which says:

    The rights granted under the Licence apply to the use of the Software for
    academic, research and other similar non-commercial uses. Without limiting
    other conditions in the License, the grant of rights under the License will
    not include, and the License does not grant to you, the right to use the
    Software for commercial uses.

ampere neither ships ``harmonic`` nor depends on it, and nothing in ampere
installs it for you. Whether your use is one the condition allows is for you to
decide before you install it.

**What it does.** A normalising flow learns the shape of the posterior from half of
the chains. The average, over the other half, of the flow's density divided by the
posterior's is then :math:`1/Z` (`McEwen et al. 2021
<https://arxiv.org/abs/2111.12720>`_, `Polanska et al. 2024
<https://arxiv.org/abs/2405.05969>`_; cite both if you use it). The model is never
evaluated again, where the bridge evaluates it at up to 5000 new points.

**Installing it.** In an environment of its own, on Python 3.12 or 3.13:

.. code-block:: bash

   python3.13 -m venv harmonic-env
   harmonic-env/bin/pip install harmonic ampere-astro

This was done with ``harmonic`` 1.3.1 in December 2026: wheels for Linux and for
macOS on Apple silicon, none for Python 3.14, and 1.6 GB installed (it brings jax,
flax and Jupyter). It requires exactly ``setuptools==68.0.0`` and
``wheel==0.41.0``, which is why it should have its own environment: installed
beside ampere's ``torch`` or ``sbi`` extra, it makes pip choose an older PyTorch,
because current ones need a newer setuptools. If you would rather keep it apart
from your fits, save the run with :func:`~ampere.results.to_netcdf` and read it back
in the other environment, where you will need the problem too.

**The recipe.** It is ``examples/harmonic_evidence/recipe.py`` in the repository,
where ``python -m examples.harmonic_evidence.recipe`` runs it beside the bridge in
about a minute:

.. literalinclude:: ../../examples/harmonic_evidence/recipe.py
   :language: python
   :start-after: # [recipe-start]
   :end-before: # [recipe-end]

Three things in it are easy to get wrong:

* **The coordinates.** A run stores its draws, and ``log_prior`` and
  ``log_likelihood``, in the parameters' own coordinates. The recipe moves the draws
  to the unconstrained ones, so the density needs the Jacobian, which
  ``lnprior_unconstrained`` includes.
* **The density.** It is prior times likelihood with every constant kept. A
  constant dropped from the likelihood is a constant added to :math:`\ln Z`.
* **The error.** The second number ``compute_ln_evidence`` returns is the logarithm
  of the standard deviation of :math:`Z`, not the error of :math:`\ln Z`.

The draws must be the posterior's. The recipe refuses an approximation's, as the
bridge does, but makes none of the bridge's other checks.

**What was measured.** Both estimators read the same draws, 32 chains of 1000, on
problems whose evidence is known exactly, over 20 seeds each. "Independent" draws
come from the exact posterior; the others are emcee's. The two-mode problems
have a likelihood that is a mixture of two normals, of weights 0.7 and 0.3 and widths
1 and 0.5, a given distance apart, and there emcee started from the prior. "Pull" is
the deviation divided by the stated error, so an honest error gives a root mean
square (rms) pull of 1.

==============================  ===========  =========  ==============  =============  ============  =========  ========
problem                         draws        method     mean deviation  rms deviation  median error  mean pull  rms pull
==============================  ===========  =========  ==============  =============  ============  =========  ========
line, normal priors             independent  harmonic   -0.0007         0.0018         0.0020        -0.31      0.97
\                               \            bridge     -0.0000         0.0001         0.0001        -0.33      0.93
line, normal priors             emcee        harmonic   +0.0049         0.0095         0.0085        +0.53      0.98
\                               \            bridge     -0.0000         0.0011         0.0009        +0.00      1.08
line, bounded slope             emcee        harmonic   +0.0024         0.0129         0.0109        +0.24      1.09
\                               \            bridge     -0.0029         0.0113         0.0097        -0.29      1.22
two modes, 5 apart              independent  harmonic   +0.0005         0.0031         0.0026        +0.17      1.20
\                               \            bridge     +0.0050         0.0101         0.0098        +0.52      1.04
two modes, 5 apart              emcee        harmonic   +0.0035         0.0219         0.0150        -0.02      1.30
\                               \            bridge     -0.0059         0.0159         0.0164        -0.34      0.95
two modes, 12 apart             independent  harmonic   +0.0057         0.0076         0.0029        +2.00      2.59
\                               \            bridge     +0.0026         0.0208         0.0199        +0.14      1.05
two modes, 12 apart             emcee        harmonic   -0.0279         0.0914         0.0609        -0.60      1.41
\                               \            bridge     -0.0115         0.0296         0.0326        -0.36      0.89
two modes, 5 apart, 5-D         independent  harmonic   -0.0011         0.0110         0.0119        +0.24      0.91
\                               \            bridge     -0.0041         0.0092         0.0111        -0.37      0.83
two modes, 5 apart, 5-D         emcee        harmonic   -0.0359         0.0679         0.0431        -0.79      1.54
\                               \            bridge     -0.0169         0.0302         0.0275        -0.57      1.04
==============================  ===========  =========  ==============  =============  ============  =========  ========

On the pair of models of the next section, with three emcee seeds, it gave a log
Bayes factor of 4.40, 4.38 and 4.39, each with an error of 0.02, where the bridge
gave 4.40, 4.40 and 4.41 with an error of 0.003.

**When to prefer it over the bridge.** On these measurements, seldom:

* **With one mode it is honest and less precise**: its error was much the bridge's on
  the bounded line, and some seven to twenty times larger on the others.
* **With two modes its error is usually too small**, in five of the six rows above.
  On emcee's draws it was off by two to
  three times as much as the bridge in the wider and the five-dimensional cases, and
  1.4 times in the other. On independent draws in two dimensions it was the more
  precise of the two, by about a factor of three, but with the modes far apart its
  error was 2.6 times too small and its :math:`\ln Z` leaned high. A flow is one
  continuous map, and leaves a little of its density in the empty space between the
  modes, where there are no draws to show it.
* **Neither finds a mode the sampler missed.** On the two modes 12 apart, emcee from
  its default start (a ball at the optimiser's mode) saw only one of them in all ten
  runs. Both estimators then missed by at least 0.34 nats, with stated errors
  below 0.01. A nested engine is the way to look for separate modes.
* **It is worth its minute** where each model evaluation is so slow that the
  bridge's few thousand are too many, where the model can no longer be
  run, or as a check on the bridge that shares its draws but not its normal proposal.

A failure is not always announced: if the two estimators disagree, believe neither
until a nested engine has settled it. The table is printed, a row at a time, by
``python -m examples.harmonic_evidence.measure``.

Three estimators on one problem
-------------------------------

The test suite holds the estimators to the closed form of a linear Gaussian
model, and to each other on the toy of :doc:`m2_misspecification`: its
absorption-line spectrum (200 points, no deviation, the standard likelihood)
fitted with the continuum slope free and with the slope fixed at its true value.
The log Bayes factor in favour of fixing it:

===============  ============================  =====  =====
method           runs used                     ln BF  error
===============  ============================  =====  =====
nested_sampling  dynesty, both models          3.96   0.59
bridge           emcee, both models            4.40   0.01
savage_dickey    dynesty, the free model only  4.30   0.07
savage_dickey    emcee, the free model only    4.38   0.05
===============  ============================  =====  =====

They agree within their errors. Fixing a parameter at its true value
is rewarded by about :math:`e^{4.4} \approx 80`, which is the price of the wide
prior on the slope.

Does the evidence find the right model?
---------------------------------------

How often does the evidence prefer the flexible likelihood to the standard one
when the data contain a fringe the model does not know about? Counted over 20
noise realisations at each strength (measured on 2026-12-24, before this version's
release, with the command below at its defaults); a positive ln BF favours the
flexible likelihood:

==========  =============  ==================  ============  ============
fringe      fringe/noise   flexible preferred  median ln BF  median error
==========  =============  ==================  ============  ============
0           0              0 of 20             -4.96         0.03
0.005       0.5            2 of 20             -3.39         0.03
0.01        1              20 of 20            +16.09        0.02
0.025       2.5            20 of 20            +234.47       0.02
0.07        7              20 of 20            +2223.13      0.02
==========  =============  ==================  ============  ============

When the standard likelihood generated the data it wins every time, by about 5
nats, which is the price of the flexible likelihood's extra parameters. A fringe
at half the noise is not detected: the evidence still prefers the standard
likelihood in 18 of 20. From a fringe as strong as the noise upwards the flexible
likelihood wins every time.

The command that prints it, in this form (about 25 s a realisation, so some 40
minutes in all)::

    python -m examples.m2_misspecification.compare_models
