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
the same prior for everything else. The function also refuses a parameter with a
hierarchical prior and a value that hardly any draws reach. In each case the way
out is to estimate both evidences instead.

.. _compare-savage-dickey-edge:

Is this component needed? A value at the prior's edge
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An amplitude of zero under a prior that starts at zero is on the edge of that
prior, and all the draws are on one side of it. The call is the same, and the
density there comes from a one-sided estimate: a straight line fitted to the log
density near the edge. The ratio exists only under these conditions, and a
failure of any is refused by name:

* **The prior's density at the edge is finite and not zero.** A half-normal's, an
  exponential's or a uniform's is. A log-normal's is zero there, and a gamma's
  with a shape below one is unbounded.
* **The narrower model is the wider one's limit.** Their likelihoods must agree at
  the edge, as everywhere, and the wider model's must not jump just inside it. The
  second is looked for one very small step from the edge (a hundred-millionth of the
  posterior's width), so a jump further in is not seen.
* **One value is fixed.** An edge together with any other fixed value is refused.

A value within rounding of the edge counts as the edge. One merely close to it is
refused, and the message names the edge to use instead.

Measured on a Gaussian model with an exact answer (an amplitude under a
half-normal prior, fixed at zero; 200 runs for each entry), the root mean square
deviation in units of the stated error, and the mean stated error in
:math:`\ln` BF, were:

======================================  ============  ============  ============
posterior of the amplitude at zero      1000 draws    4000 draws    16000 draws
======================================  ============  ============  ============
flat                                    0.97 (0.13)   0.89 (0.07)   0.92 (0.04)
falling steeply                         0.99 (0.10)   0.96 (0.06)   0.91 (0.03)
rising to a peak 1 sigma away           0.97 (0.18)   0.84 (0.10)   0.95 (0.06)
rising to a peak 2 sigma away           0.88 (0.34)   0.91 (0.20)   0.93 (0.12)
rising to a peak 3 sigma away           refused       refused       0.93 (0.38)
======================================  ============  ============  ============

The draws are independent; correlated chains count for fewer, and the error allows for
that. A component detected at three sigma or more leaves too few draws near zero and
is usually refused, which is itself a sign that the data want it.

Four situations make the error too small. The numbers are again root mean square
deviations in stated errors, over 100 or 200 runs.

**A likelihood that nearly vanishes at the edge gives too much support to the narrower
model, often without a warning.** Take care with this one, because it is the usual
upper-limit question: is there a source at all, when a few counts lie over a small
known background? With one count over an expected background of 0.2, the ratio favoured
"no source" by 1.6 stated errors at 1000 draws. Just over half of those runs gave no
warning, and they were off by 2.0. With a background of 0.05 it was 3.8, nearly always
with a warning. With a background of 1 and up to three counts it was 0.7 to 1.3. The
bias is always towards the narrower model, so do not read such a ratio as evidence that
the component is absent: compare the two evidences.

**A prior that is steep at its edge gives too much support to the wider model.** The
usual case is a log-uniform prior fixed at its lower end. With ``loguniform(0.01, 10)``
and data that say nothing, :math:`\ln` BF should be 0 and came out at -1.2 at 1000 draws
and -0.9 at 16000, five to six stated errors low. The function warns when the prior's
log density changes by more than 1 across the kernel, and says that more draws will not
help much. Fit the logarithm of the parameter under a uniform prior instead: it is the
same model, and the ratio is then right. Just below that threshold the ratio was off by
1.1 to 1.4 stated errors, in the same direction.

**A sharp feature close to the edge can put the ratio off by many stated errors.** With
a cliff a fifth of a posterior width from the edge it was 3.0 at 1000 draws. With a
spike a tenth of a width from the edge, holding a tenth of the posterior, it was 7 at
1000 draws and 13 at 4000. Both favour the narrower model. A spike of that size on the
edge itself cost 1.5 the other way, mostly without a warning. The function warns when halving the kernel's width moves the
answer by more than its sampling error allows, and when the smoothing part of the error
exceeds the sampling part. Those warnings need roughly 1000 effective draws. At 1000
independent draws the cliff was always marked and the spike in 98 per cent of runs, but
at 300 draws, or in a strongly correlated chain, most runs with such a spike gave no
warning. On the smooth posteriors above at most 3 per cent of runs warned.

**A very heavy tail** costs less: for a posterior shaped like a half-Cauchy it was 1.3,
towards the narrower model, seldom with a warning.

With one chain stuck at a single value about seven runs in ten were refused, and the
rest were off by 2 to 3 without a warning from this function. The convergence warning
given when the run was stored is the guard against that.

The ranking does not change at an edge: this is a check, and the evidences of both
models are the numbers to quote.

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
       the run's draws, with one or two parameters fixed. At the edge of a prior,
       with that one alone (:ref:`above <compare-savage-dickey-edge>`)
     - The value is in the posterior's tail, where few draws set the density.
       Far enough out it is refused, and that refusal is itself a sign that the
       data dislike the value. The posterior changes sharply near the value: see
       below
   * - ``harmonic``, with a package you install
     - As a second opinion on the bridge from the same draws, without another
       model evaluation. The chains are many, long and converged
     - The chains are short or have not mixed: it can then be wrong by many stated
       errors, and the recipe below warns. The modes are far apart: with the spline
       flow the error is too small, by about 1.6 times in the runs below. The sampler
       missed a mode: like the bridge, it cannot know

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
which is what a cliff does (at a prior's edge, where all of it does, :ref:`another
test <compare-savage-dickey-edge>` takes its place). After the first, run the sampler for longer or estimate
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

**Installing it.** In an environment of its own:

.. code-block:: bash

   python3.13 -m venv harmonic-env
   harmonic-env/bin/pip install harmonic ampere-astro

This was done on Python 3.12 and 3.13 with ``harmonic`` 1.3.1 in December 2026, with
ampere from its repository, and the recipe below ran to its end on both; the
measurements further down are from 3.13. There are wheels for Linux and for macOS on
Apple silicon, none for Python 3.14, and 1.6 GB is installed (it brings jax, flax
and Jupyter). It requires exactly ``setuptools==68.0.0`` and ``wheel==0.41.0``,
which is why it should have its own environment: installed beside ampere's ``torch``
or ``sbi`` extra, it makes pip choose an older PyTorch, because current ones need a
newer setuptools. If you would rather keep it apart from your fits, save the run
with :func:`~ampere.results.to_netcdf` and read it back in the other environment,
where you will need the problem too.

**The recipe.** It is ``examples/harmonic_evidence/recipe.py`` in the repository,
where ``python -m examples.harmonic_evidence.recipe`` runs it beside the bridge in
about two minutes:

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

**What it refuses, and what it warns of.** It refuses a run over another problem
(by the problem's hash, as the bridge does), draws from an approximation, and fewer
than eight chains: half of the chains train the flow and the error is the scatter
between the others, so eight leave four, and an error itself uncertain by 40 per
cent. A nested engine's run is stored as one chain, and is refused for that reason.
It warns in two cases:

* **The chains have not converged**, by :func:`~ampere.results.check_convergence`
  (R-hat above 1.1, or fewer than 100 effective draws).
* **The learnt density is not contained in the posterior.** ``harmonic``'s tutorial
  asks you to check this by plotting draws of the one over the other. The recipe
  counts the learnt density's draws that lie away from every draw of the posterior,
  and warns when their share exceeds the stated error.

**Neither check can detect a mode that no walker ever visited.** Both look only at
the draws there are. Nor does the autocorrelation time show it: see the last two
tables below.

**What was measured.** Every method read the same draws, on problems whose evidence
is known exactly. "Independent" draws come from the exact posterior, 32 chains of
1000. The others are emcee's: 32 walkers of 1500 steps, the first 500 discarded, or,
for "long chains", 100 walkers of 14,000 steps (45,000 in five dimensions), thinned
to 50,000 draws in all. The two-mode problems have a likelihood that is a mixture of
two normals, of weights 0.7 and 0.3 and widths 1 and 0.5, a given distance apart;
except in the last table, emcee started there from the prior. The methods are the
recipe with its spline flow; the recipe with ``harmonic``'s modified Gaussian mixture
in place of the flow, which ``harmonic``'s own documentation recommends for
multimodal posteriors; and the bridge with its default 5000 points and with 50,000.

"Pull" is the deviation divided by the stated error, so an honest error gives a root
mean square (rms) pull of about 1. The ± on it is its own uncertainty from the number of
seeds: 1.2 ± 0.2 is not evidence of a wrong error. "Warned: draws" counts the runs
in which the method warned that the chains were poor, and "warned: fit" those in which
it warned of its own result. The seconds, on two threads of a machine
doing other work, leave out the sampling, and are good to a factor of two.

.. csv-table:: line, normal priors; independent (10 seeds)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.0006, 0.0017, 0.0018, -0.33, 1.02 ± 0.23, 2.4, 0, 0, 0, 18
   "spline, 50 epochs", -0.0010, 0.0024, 0.0020, -0.38, 1.00 ± 0.22, 2.5, 0, 0, 0, 45
   "Gaussian mixture", +0.0059, 0.0234, 0.0115, +0.94, 1.94 ± 0.43, 4.1, 0, 6, 0, 14
   "bridge, 5000 points", -0.0001, 0.0001, 0.0001, -0.43, 0.92 ± 0.21, 1.7, 0, 0, 5000, 2
   "bridge, 50000 points", -0.0000, 0.0000, 0.0001, -0.54, 1.05 ± 0.23, 1.9, 0, 0, 50000, 18

.. csv-table:: line, normal priors; emcee (10 seeds; autocorrelation time 24 steps, 42 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", +0.0069, 0.0117, 0.0087, +0.67, 1.13 ± 0.25, 2.2, 0, 0, 0, 19
   "spline, 50 epochs", +0.0028, 0.0084, 0.0067, +0.26, 1.18 ± 0.26, 3.0, 0, 0, 0, 43
   "Gaussian mixture", +0.5038, 0.7796, 0.0623, +5.00, 7.55 ± 1.69, 15.3, 0, 4, 0, 13
   "bridge, 5000 points", +0.0005, 0.0011, 0.0008, +0.45, 1.07 ± 0.24, 2.2, 0, 0, 5000, 2
   "bridge, 50000 points", -0.0002, 0.0004, 0.0003, -0.55, 1.34 ± 0.30, 3.2, 0, 0, 50000, 17

.. csv-table:: line, bounded slope; emcee (10 seeds; autocorrelation time 26 steps, 39 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", +0.0010, 0.0128, 0.0119, +0.08, 0.84 ± 0.19, 1.5, 0, 0, 0, 22
   "spline, 50 epochs", +0.0050, 0.0108, 0.0087, +0.42, 0.92 ± 0.21, 1.5, 0, 0, 0, 47
   "Gaussian mixture", +0.5792, 0.8768, 0.0648, +6.68, 11.59 ± 2.59, 27.3, 0, 4, 0, 15
   "bridge, 5000 points", -0.0008, 0.0071, 0.0098, -0.06, 0.70 ± 0.16, 1.2, 0, 0, 5000, 2
   "bridge, 50000 points", +0.0000, 0.0039, 0.0037, -0.02, 1.00 ± 0.22, 2.0, 0, 0, 50000, 19

.. csv-table:: two modes, 5 apart; independent (20 seeds)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", +0.0005, 0.0031, 0.0026, +0.17, 1.20 ± 0.19, 2.5, 0, 0, 0, 20
   "spline, 50 epochs", +0.0008, 0.0027, 0.0022, +0.30, 1.43 ± 0.23, 4.2, 0, 0, 0, 47
   "Gaussian mixture", -0.0002, 0.0065, 0.0044, -0.17, 1.44 ± 0.23, 3.7, 0, 0, 0, 15
   "bridge, 5000 points", +0.0050, 0.0101, 0.0098, +0.52, 1.04 ± 0.17, 2.6, 0, 0, 5000, 2
   "bridge, 50000 points", +0.0014, 0.0044, 0.0043, +0.32, 1.04 ± 0.16, 2.2, 0, 0, 50000, 17

.. csv-table:: two modes, 5 apart; emcee, long chains (20 seeds; autocorrelation time 227 steps, 53 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.0003, 0.0031, 0.0025, -0.10, 1.01 ± 0.16, 2.1, 0, 0, 0, 31
   "spline, 50 epochs", -0.0004, 0.0021, 0.0021, -0.24, 1.00 ± 0.16, 1.9, 0, 0, 0, 69
   "Gaussian mixture", -0.0005, 0.0126, 0.0098, -0.20, 0.74 ± 0.12, 1.5, 0, 0, 0, 25
   "bridge, 5000 points", +0.0003, 0.0111, 0.0104, +0.03, 1.07 ± 0.17, 3.3, 0, 0, 5000, 2
   "bridge, 50000 points", +0.0002, 0.0045, 0.0048, +0.03, 0.93 ± 0.15, 1.8, 0, 0, 50000, 19

.. csv-table:: two modes, 5 apart; emcee, chains too short (20 seeds; autocorrelation time 75 steps, 13 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.0081, 0.0207, 0.0164, -0.65, 1.44 ± 0.23, 4.6, 20, 0, 0, 18
   "spline, 50 epochs", -0.0097, 0.0195, 0.0151, -0.70, 1.37 ± 0.22, 4.4, 20, 0, 0, 43
   "Gaussian mixture", +0.0935, 0.2023, 0.0496, +1.50, 3.38 ± 0.53, 13.3, 20, 3, 0, 13
   "bridge, 5000 points", -0.0026, 0.0152, 0.0165, -0.16, 0.95 ± 0.15, 3.1, 1, 0, 5000, 2
   "bridge, 50000 points", +0.0002, 0.0050, 0.0052, +0.02, 0.86 ± 0.14, 2.3, 1, 0, 50000, 15

.. csv-table:: two modes, 5 apart, 5-D; independent (10 seeds)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.0044, 0.0138, 0.0124, +0.16, 0.98 ± 0.22, 1.9, 0, 0, 0, 41
   "spline, 50 epochs", -0.0067, 0.0149, 0.0093, -0.41, 1.26 ± 0.28, 2.5, 0, 0, 0, 80
   "Gaussian mixture", +0.0029, 0.0044, 0.0042, +0.58, 1.02 ± 0.23, 2.3, 0, 0, 0, 26
   "bridge, 5000 points", -0.0065, 0.0106, 0.0111, -0.58, 0.95 ± 0.21, 1.9, 0, 0, 5000, 4
   "bridge, 50000 points", -0.0024, 0.0057, 0.0053, -0.45, 1.08 ± 0.24, 1.6, 0, 0, 50000, 28

.. csv-table:: two modes, 5 apart, 5-D; emcee, long chains (20 seeds; autocorrelation time 665 steps, 60 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.0005, 0.0202, 0.0084, +0.55, 1.53 ± 0.24, 4.3, 0, 0, 0, 55
   "spline, 50 epochs", -0.0046, 0.0278, 0.0076, +0.24, 1.10 ± 0.17, 2.6, 0, 0, 0, 117
   "Gaussian mixture", -0.0040, 0.0146, 0.0092, -0.17, 1.21 ± 0.19, 2.7, 0, 0, 0, 38
   "bridge, 5000 points", -0.0012, 0.0157, 0.0126, -0.09, 1.24 ± 0.20, 2.8, 0, 0, 5000, 3
   "bridge, 50000 points", -0.0008, 0.0054, 0.0064, -0.13, 0.84 ± 0.13, 1.8, 0, 0, 50000, 26

.. csv-table:: two modes, 12 apart; independent (40 seeds)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", +0.0045, 0.0064, 0.0026, +1.59, 2.19 ± 0.24, 5.2, 0, 30, 0, 24
   "spline, 50 epochs", +0.0023, 0.0035, 0.0023, +1.01, 1.64 ± 0.18, 4.0, 0, 12, 0, 52
   "Gaussian mixture", -0.0007, 0.0061, 0.0047, -0.26, 1.29 ± 0.14, 2.8, 0, 0, 0, 17
   "bridge, 5000 points", +0.0017, 0.0204, 0.0199, +0.10, 1.03 ± 0.12, 2.6, 0, 0, 5000, 2
   "bridge, 50000 points", +0.0007, 0.0074, 0.0077, +0.09, 0.96 ± 0.11, 2.1, 0, 0, 50000, 20

.. csv-table:: two modes, 12 apart; emcee, the sampler did not mix (no walker crossed between the modes): these are not posterior draws (20 seeds; autocorrelation time 42 steps, 24 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", +0.0319, 0.0650, 0.0796, +0.30, 0.78 ± 0.12, 2.2, 20, 0, 0, 20
   "spline, 50 epochs", +0.0306, 0.0645, 0.0804, +0.23, 0.78 ± 0.12, 1.7, 20, 0, 0, 45
   "Gaussian mixture", +0.4899, 0.7363, 0.1450, +3.09, 5.15 ± 0.82, 11.5, 20, 9, 0, 13
   "bridge, 5000 points", -0.0057, 0.0413, 0.0320, -0.17, 1.28 ± 0.20, 2.9, 12, 0, 5000, 2
   "bridge, 50000 points", +0.0030, 0.0107, 0.0106, +0.28, 1.00 ± 0.16, 2.7, 12, 0, 50000, 16

.. csv-table:: two modes, 12 apart; emcee, saw one mode (10 seeds; autocorrelation time 26 steps, 39 of them kept)
   :header: method, mean deviation, rms deviation, median error, mean pull, rms pull, largest pull, warned: draws, warned: fit, extra evaluations, seconds

   "spline, 15 epochs", -0.4427, 0.5110, 0.0061, -76.66, 96.10 ± 21.49, 241.8, 0, 0, 0, 25
   "spline, 50 epochs", -0.4440, 0.5122, 0.0071, -69.29, 85.39 ± 19.09, 210.2, 0, 0, 0, 51
   "Gaussian mixture", -0.4435, 0.5102, 0.0017, -272.08, 339.49 ± 75.91, 744.6, 0, 1, 0, 15
   "bridge, 5000 points", -0.4432, 0.5097, 0.0009, -610.54, 759.50 ± 169.83, 1549.2, 0, 0, 5000, 2
   "bridge, 50000 points", -0.4430, 0.5094, 0.0003, -1818.95, 2242.43 ± 501.42, 4494.0, 0, 0, 50000, 17

``python -m examples.harmonic_evidence.measure run`` measures a row, and its
``table`` command prints it in this form. Where the chains are too short, so is the
autocorrelation time estimated from them: 75 steps at 5 apart, against 227 from long
chains.

On the pair of models of the next section, with three emcee seeds, the flow gave a
log Bayes factor of 4.40, 4.37 and 4.40, each with an error of 0.02, where the
bridge gave 4.40, 4.40 and 4.41 with an error of 0.003.

What the tables show:

* **With one mode the flow was honest and less precise than the bridge**: by 1.5
  times on the bounded line and eight times on the other, from emcee's draws,
  against the bridge's default.
* **With two modes and good draws the flow was the more precise in two dimensions.**
  At 5 apart, on long chains, its rms deviation was 0.0021 against the default
  bridge's 0.0111, with an honest error. Ten times the points brought the bridge to
  0.0045. In five dimensions the flow was the less precise, 0.028 against 0.016,
  most of it from one run of the twenty, whose stated error was large too.
* **With the spline flow, the error at 12 apart is too small**, by 1.6 ± 0.2 times,
  and :math:`\ln Z` leans high. A flow is one continuous map, and leaves a little of
  its density in the empty space between the modes. This belongs to the flow and not
  to the learnt harmonic mean: the Gaussian mixture showed no such lean, at 1.3 ±
  0.1. The containment check warned in 12 of the 40 runs.
* **The Gaussian mixture is no safe default.** The two-mode targets are themselves
  Gaussian mixtures, which favours it, and with independent draws it did well on
  them. On four of the five sets of emcee's shorter chains it failed, by 0.2 to 0.9
  nats rms with errors several times too small. Two of the four were the lines,
  which have one mode and whose chains had converged. The containment check warned
  in only 20 of those 60 runs, so the check does not make this model safe.
* **Fifty epochs of training are the recipe's default** rather than fifteen. That
  took about twice as long in all, and nearly halved the rms deviation at 12 apart
  (0.0064 to 0.0035). It gained less elsewhere, and nothing in five dimensions or on
  the line with independent draws.
* **On chains that are too short or did not mix, the flow is the more fragile.** Its
  rms deviation was then larger than the bridge's, and the convergence check warned
  in all forty runs. The worst case is rare: in 10 of 879 starts at 12 apart every
  chain of the second half was in the same mode. On the first three of those, sought
  out on purpose and in no table, :math:`\ln Z` was wrong by 0.18 to 0.25 nats, 14
  to 25 stated errors. Both of the recipe's checks warned each time. The default
  bridge, on the same draws, was wrong by up to 0.26 nats, 1 to 5 stated errors, and
  warned too.
* **Nothing finds a mode the sampler missed.** In the last table emcee started from
  its default, a ball at the optimiser's mode, and saw one mode only. Every method
  missed by 0.34 nats or more with a stated error near or below 0.01, and neither
  the flow nor the bridge gave a warning. A nested engine is the way to look for
  separate modes.

**When to prefer which.** ``harmonic`` needs no further likelihood evaluations. The
bridge's default adds 5000, about 10 per cent to an emcee run of 48,000; 50,000
points double it, and make the bridge two to three times more precise. The bridge
takes seconds, and the flow the better part of a minute, before the cost of your own
model. So:

* **Where you know the chains have mixed, use the flow.** It costs no model
  evaluations, and with two modes it was the more precise of the two here.
* **Where you are in doubt and the model is affordable, compare as many diagnostics
  as you can**: R-hat and the effective sample size over all the chains, the
  containment share above, and the bridge beside the flow.
* **Where the two disagree**, the likeliest cause is chains that have not mixed.
  Neither method mends them: run longer chains, or more of them, or take another
  approach, a nested engine for one.

The flow's worst case here was caught by the ordinary diagnostics. In the run where
every walker of the inference half sat in one mode, the flow stated an error of 0.002
and was wrong by 0.16; the bridge, on the same draws, was wrong by 0.13 and stated
0.06. Over all 32 walkers R-hat was 1.23 and the bulk effective sample size 99, both
outside this package's thresholds, although the autocorrelation time, 29 steps of
20,000, looked harmless, and the inference half taken alone had an R-hat of 1.00.
Look at the diagnostics over every chain before trusting either number.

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

The same, for a component that is not there: the spectrum without its second line,
fitted with that line's depth free from zero upwards and with the depth fixed at zero,
the edge of its prior:

===============  ============================  =====  =====
method           runs used                     ln BF  error
===============  ============================  =====  =====
nested_sampling  dynesty, both models          4.18   0.61
bridge           emcee, both models            3.90   0.01
savage_dickey    dynesty, the free model only  4.00   0.14
savage_dickey    emcee, the free model only    3.61   0.25
===============  ============================  =====  =====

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
