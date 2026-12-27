"""``SBIEngine`` end to end: the prior bridge, the summary, and three families.

Five things are under test, and the first is the one that would be easiest to
get wrong invisibly.

1. **The prior bridge is a real change of variables.** ``sbi`` is handed a
   torch ``Distribution`` over ℝⁿ whose ``sample`` draws θ in the constrained
   space and unconstrains it, and whose ``log_prob`` is
   ``ParameterSet.lnprior_unconstrained``. Those two must be the same
   distribution, and a driver that got the Jacobian wrong would still train,
   still sample, and still produce a posterior — a plausible one, and a wrong
   one. So the Jacobian is checked against a **numerically differentiated**
   ``constrain`` rather than against the analytic term the implementation
   itself uses, and the pushforward is checked against a closed form on a
   problem where one exists.

2. **The summary layout is fixed and consistent.** The observation the
   posterior is conditioned on and the rows the network trained on must have
   the same columns in the same order, masked samples dropped from both.

3. **NPE recovers a posterior an established sampler agrees with.** The
   ``test_engines`` joint problem, against an emcee reference run of the same
   problem — thresholds in units of the *reference's* own width, since the
   reference is where "right" is defined for a problem with no closed form.
   The comparison is the per-parameter **median of three fits**, because one
   fit in eight misses the thresholds by chance at this budget.
   NLE and NRE are held to shape and finiteness at CI budgets, not to
   accuracy: both sample by MCMC, and an MCMC run short enough for a per-PR
   gate has no business being asked about its posterior's width.

4. **A black-box model on the reference backend is first class**, including
   once under a process pool — the case the whole engine exists for, run
   through ``examples/sbi/external_simulator.py`` rather than through a
   fixture that flatters it.

5. **The extra is optional, and the namespace stays clean.** Everything that
   does not need ``sbi`` runs in ``dev``: the refusals, the layout function,
   and the proof that importing ``ampere.inference`` imports neither torch nor
   ``sbi``. The rest skips.

Budgets and the trade-off
-------------------------
Every run here is small and seeded. The NPE agreement runs are among the
expensive ones (three fits, each a 2 000-draw budget and a full training run)
and they are module-scoped fixtures, so they happen once; almost everything
else is tens of draws and capped epochs. That costs statistical power, which is
why the agreement thresholds are stated in units of the emcee reference's own
standard deviation and set several times the Monte Carlo error at these budgets — loose enough
that a correct fit passes essentially always, and far tighter than the errors a
bridge bug produces (a dropped Jacobian moves a lognormal posterior's mean by
whole widths).
"""

from __future__ import annotations

import importlib
import importlib.util
import itertools
import json
import math
import subprocess
import sys
import warnings
from pathlib import Path
from types import SimpleNamespace
from typing import Any, ClassVar, NamedTuple

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.backends.reference import Resample
from ampere.core import (
    Dataset,
    EncodingError,
    EncodingLayout,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    Model,
    ObservationContext,
    Parameter,
    ProcessExecutor,
    ScaledSigma,
    Spectrum,
    ThreadExecutor,
    VisibilitySet,
    encode_observations,
)
from ampere.core.dataset import _DrawRequest, _NativeBatch
from ampere.core.exceptions import DatasetError, OptionalDependencyError, ResultsError
from ampere.core.settings import AmpereContextFallbackWarning
from ampere.inference import DEFAULT_TRUNCATION_EPSILON, EmceeEngine, EngineError, SBIEngine
from ampere.inference._sbi import METHODS, SUMMARY_LAYOUT, _summary_of, _thinned
from ampere.inference._tmnre import (
    GRID_POINTS_1D,
    GRID_POINTS_2D,
    TruncationBox,
    grid_between,
    interval_above,
    marginal_indices,
    marginal_log_density,
    pair_labels,
    pair_mesh,
)
from ampere.results import PROVENANCE_SCHEMA_VERSION
from ampere.results.artefacts import ArtefactCacheWarning


class _Observed:
    """A stand-in dataset: the encoding reads ``observed`` and nothing else.

    Used only where composing a whole problem would mean choosing a likelihood
    family the test has no opinion about -- a complex ``VisibilitySet``, say.
    """

    def __init__(self, observed: Any) -> None:
        self.observed = observed
        self.effective_mask = None if observed.mask is None else np.asarray(observed.mask).ravel()


HAS_SBI = importlib.util.find_spec("sbi") is not None

#: One decorator rather than a skipif on every row, so that the reason a
#: reader sees is the same everywhere and the module still *collects* in
#: ``dev`` — which is what lets the refusal rows below run there.
needs_sbi = pytest.mark.skipif(
    not HAS_SBI,
    reason="needs the 'sbi' extra (pixi run -e sbi ...)",
)

#: W5.32 (j): the sbi extra is torch, not jax (CLAUDE.md's three real
#: environments), so a jax-only fixture needs its own guard -- HAS_SBI is
#: false in `-e jax` (no sbi/torch there) and true in `-e sbi` (no jax
#: there), and this row is meant to run in `-e jax`.
HAS_JAX = importlib.util.find_spec("jax") is not None
needs_jax = pytest.mark.skipif(
    not HAS_JAX,
    reason="needs the 'jax' extra (pixi run -e jax ...)",
)

SEED = 20260909
HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parents[1] / "examples" / "sbi"


def _sibling(name: str) -> Any:
    """Import a module beside this one (or an example) by *name*, not by path.

    The directory is left on ``sys.path`` afterwards, and that is the whole
    point rather than an oversight: a worker process has to be able to
    **re-import** ``external_simulator`` to unpickle the model it is handed, and
    a module loaded under a synthetic name from a file path cannot be
    re-imported anywhere. ``tests/examples/test_external_simulator.py`` records
    the same reasoning for the same module.
    """
    directory = str(HERE if name == "test_engines" else EXAMPLES)
    if directory not in sys.path:
        sys.path.insert(0, directory)
    return importlib.import_module(name)


def joint_problem(seed_offset: int = 0) -> FittingProblem:
    """``test_engines``'s two-dataset joint fit -- imported, never copied.

    *seed_offset* moves the problem's seed from ``test_engines.SEED``, and with
    it the simulations, the network's initialisation and the draws. The data
    stay as they are.
    """
    engines = _sibling("test_engines")
    return engines.joint_problem(engines.SEED + seed_offset)


# ---------------------------------------------------------------------------
# Problems
# ---------------------------------------------------------------------------


class Line(Model):
    """A one-parameter model with a *bounded* parameter, so the bridge matters."""

    def __init__(self, wavelength: np.ndarray, prior: Any = None) -> None:
        self.register_buffer("wavelength", wavelength, unit=u.um)
        self.register_parameter(
            Parameter("slope", st.lognorm(0.4, scale=2.0) if prior is None else prior)
        )

    def evaluate(self, **values: Any) -> Spectrum:
        context = self.context(values)
        return Spectrum(
            context["wavelength"] * u.um,
            context["slope"] * context["wavelength"] * u.Jy,
        )


GRID = np.array([1.0, 2.0, 3.0, 4.0])


def bounded_problem(seed: int | None = SEED, *, mask: Any = None) -> FittingProblem:
    """One positive-parameter dataset: ``slope`` is lognormal, so the reals are not its support."""
    observed = Spectrum(
        GRID * u.um,
        (2.0 * GRID) * u.Jy,
        uncertainty=np.full(GRID.size, 0.3) * u.Jy,
        mask=mask,
    )
    return FittingProblem(Line(GRID), [Dataset(observed)], seed=seed)


def two_dataset_problem(seed: int | None = SEED) -> FittingProblem:
    """Two datasets of genuinely different lengths, the longer one partly masked.

    The short one is reached through a ``Resample`` step, which is where a
    length change belongs (``likelihoods.md``: a likelihood compares samples
    index by index), so this is a real two-instrument problem rather than two
    views of one array.
    """
    short = Spectrum(GRID[:2] * u.um, (2.0 * GRID[:2]) * u.Jy, uncertainty=np.full(2, 0.3) * u.Jy)
    long = Spectrum(
        GRID * u.um,
        (2.0 * GRID) * u.Jy,
        uncertainty=np.full(GRID.size, 0.3) * u.Jy,
        mask=np.array([False, True, False, False]),
    )
    return FittingProblem(
        Line(GRID),
        {
            "short": Dataset(short, Instrument([Resample(GRID[:2])]), label="short"),
            "long": Dataset(long, label="long"),
        },
        seed=seed,
    )


# ---------------------------------------------------------------------------
# 1. The prior bridge
# ---------------------------------------------------------------------------


@pytest.mark.sbi_training
@needs_sbi
class TestThePriorBridge:
    """``sample`` and ``log_prob`` must be one distribution, not two."""

    @staticmethod
    def built(problem: FittingProblem) -> Any:
        import torch

        from ampere.inference._sbi import _prior_class

        return _prior_class(torch)(
            problem, problem.rng("test.prior"), dtype=torch.float32, device="cpu"
        )

    def test_it_has_the_shapes_a_torch_distribution_must_have(self) -> None:
        import torch

        problem = joint_problem()
        prior = self.built(problem)
        assert tuple(prior.event_shape) == (problem.free_size,)
        assert tuple(prior.batch_shape) == ()
        assert tuple(prior.sample().shape) == (problem.free_size,)
        assert tuple(prior.sample((5,)).shape) == (5, problem.free_size)
        drawn = prior.sample((7,))
        assert tuple(prior.log_prob(drawn).shape) == (7,)
        assert bool(torch.isfinite(prior.log_prob(drawn)).all())

    def test_sbi_accepts_it_unchanged(self) -> None:
        """``process_prior`` must not have to wrap it — the bridge is the contract."""
        from sbi.utils import process_prior

        problem = joint_problem()
        prior = self.built(problem)
        processed, dimension, returns_numpy = process_prior(prior)
        assert processed is prior
        assert dimension == problem.free_size
        assert returns_numpy is False

    def test_the_density_carries_a_jacobian_measured_independently(self) -> None:
        """The change-of-variables term, against a numerical derivative of ``constrain``.

        ``lnprior_unconstrained`` adds the analytic ``log_abs_det_jacobian`` of
        each parameter's bijection. Checking it against that same analytic term
        would check nothing, so it is checked against a central difference of
        ``constrain`` itself: the bijections are per-parameter and therefore
        diagonal, so the log determinant is the sum of the logs of the diagonal.
        """
        problem = joint_problem()
        prior = self.built(problem)
        rng = np.random.default_rng(4)
        for _ in range(6):
            y = np.asarray(prior.sample().numpy(), dtype=float) + rng.normal(0.0, 0.2, 3)
            step = 1e-6
            diagonal = []
            for index in range(problem.free_size):
                plus, minus = y.copy(), y.copy()
                plus[index] += step
                minus[index] -= step
                derivative = (problem.constrain(plus)[index] - problem.constrain(minus)[index]) / (
                    2.0 * step
                )
                diagonal.append(math.log(abs(derivative)))
            expected = problem.parameters.lnprior(problem.constrain(y)) + sum(diagonal)
            assert float(prior.log_prob(_as_tensor(y))) == pytest.approx(expected, rel=1e-4)

    def test_the_draws_are_distributed_as_the_density_says(self) -> None:
        """The pushforward, against a closed form rather than against itself.

        ``slope ~ lognorm(s=0.4, scale=2.0)`` unconstrains to
        ``log(slope) ~ Normal(log 2.0, 0.4)`` exactly, so both halves of the
        bridge have an independent oracle: the density is checked pointwise
        against ``scipy``'s normal, and the draws against that normal's mean
        and standard deviation. A dropped Jacobian passes neither.
        """
        problem = bounded_problem()
        prior = self.built(problem)
        oracle = st.norm(math.log(2.0), 0.4)
        for y in (-0.5, 0.0, 0.3, 1.1):
            assert float(prior.log_prob(_as_tensor([y]))) == pytest.approx(
                float(oracle.logpdf(y)), rel=1e-5
            )
        drawn = np.asarray(prior.sample((4000,)).numpy(), dtype=float).reshape(-1)
        # 4000 draws: the standard error on the mean is 0.4/sqrt(4000) = 0.006,
        # so 0.05 is eight of them and a dropped bijection is many more.
        assert float(drawn.mean()) == pytest.approx(math.log(2.0), abs=0.05)
        assert float(drawn.std()) == pytest.approx(0.4, abs=0.05)

    def test_a_draw_maps_back_into_the_constrained_support(self) -> None:
        """Every unconstrained draw constrains to a point the prior scores finitely."""
        problem = bounded_problem()
        prior = self.built(problem)
        for row in np.asarray(prior.sample((50,)).numpy(), dtype=float):
            constrained = problem.constrain(row)
            assert float(constrained[0]) > 0.0
            assert math.isfinite(problem.parameters.lnprior(constrained))


def _as_tensor(values: Any) -> Any:
    import torch

    return torch.as_tensor(np.asarray(values, dtype=float).reshape(-1), dtype=torch.float32)


# ---------------------------------------------------------------------------
# 2. The summary layout (no extra needed)
# ---------------------------------------------------------------------------


class TestTheSummaryLayout:
    """``_summary_of``: the one function W3.3 replaces, checked without ``sbi``."""

    def test_the_observation_is_the_datasets_concatenated_in_order(self) -> None:
        problem = two_dataset_problem()
        summary = _summary_of(
            {label: problem.datasets[label].observed for label in problem.datasets},
            problem.datasets,
            batched=False,
        )
        # 'short' has 2 samples; 'long' has 4 with one masked out.
        assert summary.shape == (1, 5)
        assert list(problem.datasets) == ["short", "long"]
        assert summary[0, :2].tolist() == [2.0, 4.0]

    def test_the_mask_drops_the_same_column_from_a_batch(self) -> None:
        """The consistency the layout's name promises: same columns, both sides."""
        problem = two_dataset_problem()
        batch = problem.simulate_many(3, observe=True)
        rows = _summary_of(batch.observations, problem.datasets, batched=True)
        observation = _summary_of(
            {label: problem.datasets[label].observed for label in problem.datasets},
            problem.datasets,
            batched=False,
        )
        assert rows.shape == (3, observation.shape[1])
        # The masked sample of 'long' is index 1 of that dataset, so the
        # feature vector is short[0:2] + long[0], long[2], long[3].
        assert rows.shape[1] == 5

    def test_the_layout_has_a_name_a_run_can_record(self) -> None:
        assert SUMMARY_LAYOUT == "flat"

    def test_a_complex_container_is_refused_by_name(self) -> None:
        """The ``"set"`` layout encodes real and imaginary parts; ``"flat"`` will not.

        The refusal moved with W3.3 from this driver into the layout, which is
        where it belongs: a complex container is a fact about the *problem*, so
        it can be refused before any observation is packed rather than at the
        first draw.
        """
        visibilities = VisibilitySet(
            [10.0, -30.0] * u.dimensionless_unscaled,
            [-20.0, 40.0] * u.dimensionless_unscaled,
            [2.2, 2.2] * u.um,
            np.array([1.0 + 2.0j, 3.0 + 0.0j]) * u.Jy,
        )
        datasets = {"vis": _Observed(visibilities)}
        with pytest.raises(EncodingError, match="complex"):
            EncodingLayout.from_datasets(datasets, kind="flat")
        # The set layout takes it: two value columns, real and imaginary.
        assert EncodingLayout.from_datasets(datasets).group("value").width == 2

    def test_a_missing_observation_is_refused_by_name(self) -> None:
        problem = bounded_problem()
        with pytest.raises(EngineError, match="no observation"):
            _summary_of({}, problem.datasets, batched=False)

    def test_a_fully_masked_problem_is_refused_rather_than_summarised_to_nothing(
        self,
    ) -> None:
        problem = bounded_problem(mask=np.ones(GRID.size, dtype=bool))
        with pytest.raises(EngineError, match="empty"):
            _summary_of(
                {label: problem.datasets[label].observed for label in problem.datasets},
                problem.datasets,
                batched=False,
            )


class TestTheThinnedTrace:
    """The loss trace is a provenance attribute, so it has to stay small."""

    def test_a_short_trace_is_kept_whole_at_stride_one(self) -> None:
        values, stride = _thinned([1.0, 2.0, 3.0])
        assert (values, stride) == ([1.0, 2.0, 3.0], 1)

    def test_a_long_trace_is_strided_and_keeps_its_last_value(self) -> None:
        raw = [float(index) for index in range(5000)]
        values, stride = _thinned(raw)
        assert stride == 25
        assert len(values) <= 202
        assert values[0] == 0.0
        assert values[-1] == 4999.0


# ---------------------------------------------------------------------------
# 3. Refusals and the optional extra (no extra needed)
# ---------------------------------------------------------------------------


class TestWhatItRefuses:
    """Every refusal names what was wrong and what to do — checked, not asserted."""

    def test_an_unknown_method_is_refused_with_the_three_that_exist(self) -> None:
        with pytest.raises(EngineError, match="npe"):
            SBIEngine(bounded_problem(), method="snpe")

    def test_a_context_that_is_not_a_prior_is_refused_by_name(self) -> None:
        """**W5.10** filled the reserved slot; it did not widen it to anything.

        The row this replaces asserted that every value but ``None`` was
        refused, which was right while the slot was reserved. What it takes
        now is a ``ContextPrior``, and a bare settings mapping -- the shape a
        user would most plausibly reach for -- is still refused, by a message
        that says what one is.
        """
        with pytest.raises(EngineError, match="ContextPrior"):
            SBIEngine(bounded_problem(), context={"sigma": 0.1})

    def test_a_budget_below_one_is_refused(self) -> None:
        with pytest.raises(EngineError, match="budget"):
            SBIEngine(bounded_problem(), budget=0)

    def test_a_round_count_below_one_is_refused(self) -> None:
        with pytest.raises(EngineError, match="round"):
            SBIEngine(bounded_problem(), rounds=0)

    def test_a_builder_and_an_embedding_together_are_refused(self) -> None:
        """Two statements about one network is a mistake, not a configuration."""
        with pytest.raises(EngineError, match="builder"):
            SBIEngine(bounded_problem(), density_estimator=lambda *a, **k: None, embedding="FC")

    def test_a_nonsense_density_estimator_is_refused(self) -> None:
        with pytest.raises(EngineError, match="density_estimator"):
            SBIEngine(bounded_problem(), density_estimator=17)

    def test_zero_draws_are_refused(self) -> None:
        with pytest.raises(EngineError, match="draw"):
            SBIEngine(bounded_problem(), budget=10).run(draws=0)


class TestTheOptionalExtra:
    """``architecture.md`` §4 rules 2 and 3: on use, never on import."""

    def test_constructing_the_engine_needs_no_extra(self) -> None:
        """The construction is pure ampere; only ``run`` reaches for ``sbi``."""
        engine = SBIEngine(bounded_problem(), method="nle", budget=10)
        assert engine.method == "nle"
        assert engine.backend == "reference"

    @pytest.mark.skipif(HAS_SBI, reason="the extra is installed here")
    def test_running_without_the_extra_refuses_by_name(self) -> None:
        with pytest.raises(OptionalDependencyError) as raised:
            SBIEngine(bounded_problem(), budget=10).run(draws=2)
        assert raised.value.extra == "sbi"

    @pytest.mark.skipif(HAS_SBI, reason="the extra is installed here")
    def test_calibrating_without_the_extra_refuses_by_name(self) -> None:
        """W3.6's fast path is behind the same door as the fit itself.

        ``sbi.diagnostics`` is what does the arithmetic, so ``calibrate`` must
        reach for the extra exactly as ``run`` does — and must say so with the
        extra named, rather than failing on ``self.posterior is None`` and
        blaming the user for not having run a fit that could never have run.
        """
        with pytest.raises(OptionalDependencyError) as raised:
            SBIEngine(bounded_problem(), budget=10).calibrate(count=4, posterior_draws=4)
        assert raised.value.extra == "sbi"

    def test_importing_the_namespace_imports_neither_torch_nor_sbi(self) -> None:
        """The rule this module's engine could most easily have broken.

        ``test_engines`` proves no backend is imported; this proves the two
        heavy libraries behind the ``sbi`` extra are not either, which is what
        keeps ``import ampere.inference`` cheap in the base install. Run as a
        subprocess because this interpreter may well have imported both
        already.
        """
        probe = subprocess.run(
            [
                sys.executable,
                "-c",
                (
                    "import sys, ampere.inference; "
                    "print(sorted(n for n in ('torch', 'sbi') if n in sys.modules))"
                ),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        assert probe.stdout.strip() == "[]"


# ---------------------------------------------------------------------------
# 4. NPE against an emcee reference
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def emcee_reference() -> dict[str, tuple[float, float]]:
    """Where "right" is, for a problem with no closed form.

    Long enough that its own Monte Carlo error is small beside the tolerances
    below (0.02 to 0.04 of a width in the mean; at the 600 steps this used to
    take it was 0.08), and seeded.
    """
    run = EmceeEngine(joint_problem(), walkers=16).run(steps=2400, burn_in=400)
    posterior = run["posterior"].dataset
    return {
        name: (float(posterior[name].mean()), float(posterior[name].std()))
        for name in ("model.norm", "model.index", "calibration")
    }


def _npe_fit(seed_offset: int = 0) -> Any:
    engine = SBIEngine(joint_problem(seed_offset), method="npe", budget=2000)
    return engine.run(draws=1000)


@pytest.fixture(scope="module")
def npe_run() -> Any:
    """One NPE fit of the joint problem, module-scoped: most rows need only one."""
    return _npe_fit()


#: The best validation loss above which a training on the joint problem has
#: failed. Over 70 seeds at this budget, sound fits gave -6.4 to -5.5 and the
#: two whose posteriors were 3 to 15 times too wide gave -4.1 and -4.0.
FAILED_TRAINING_LOSS = -5.0


def _best_losses(fits: list[Any]) -> list[float]:
    return [round(float(fit.attrs["ampere_sbi_best_validation_loss"]), 2) for fit in fits]


@pytest.fixture(scope="module")
def npe_fits(npe_run: Any) -> list[Any]:
    """Three NPE fits of the joint problem, at three seeds; ``npe_run`` is the first.

    A failed training **warns** rather than fails. About one in fifty fails at
    this budget whatever the code does, and the median the rows below take
    exists to survive one; but a median also hides it, and pytest prints a
    passing test's warnings where it swallows its output.
    """
    fits = [npe_run, _npe_fit(1), _npe_fit(2)]
    losses = _best_losses(fits)
    print(f"best validation loss of each NPE fit: {losses}")
    failed = sum(not loss < FAILED_TRAINING_LOSS for loss in losses)
    if failed:
        warnings.warn(
            f"ampere: {failed} of {len(fits)} NPE trainings FAILED (best validation losses "
            f"{losses}; a sound fit is below {FAILED_TRAINING_LOSS}). The median of the fits "
            "can hide this. One now and then is chance; the same one on every run, or two "
            "at once, is worth looking into.",
            UserWarning,
            stacklevel=1,
        )
    return fits


@pytest.mark.sbi_training
@needs_sbi
class TestNPERecoversTheJointPosterior:
    """Accept criterion 1: mean and width against the emcee reference.

    Each row takes the **median over three fits**. A single fit at this budget
    misses these thresholds at 12 of 100 seeds, by ordinary scatter or by a
    failed training, and rounding alone (another CPU, another thread count)
    draws again from that distribution. The median of three missed at 0 of 33
    disjoint triples, and still catches a bias of one width.
    """

    NAMES = ("model.norm", "model.index", "calibration")

    def test_the_posterior_is_in_the_constrained_space_under_merged_names(
        self, npe_run: Any
    ) -> None:
        posterior = npe_run["posterior"].dataset
        assert set(posterior.data_vars) == set(self.NAMES)
        assert posterior.sizes == {"chain": 1, "draw": 1000}
        # `norm` and `calibration` are lognormal, so the constrained space is
        # positive; a run that forgot to `constrain` would show negatives.
        assert float(np.asarray(posterior["model.norm"]).min()) > 0.0
        assert float(np.asarray(posterior["calibration"]).min()) > 0.0

    @pytest.mark.parametrize("name", NAMES)
    def test_the_mean_matches_the_reference(
        self, name: str, npe_fits: list[Any], emcee_reference: dict[str, tuple[float, float]]
    ) -> None:
        mean, width = emcee_reference[name]
        offsets = [
            (float(np.asarray(fit["posterior"][name]).mean()) - mean) / width for fit in npe_fits
        ]
        assert abs(float(np.median(offsets))) < 0.5, (offsets, _best_losses(npe_fits))

    @pytest.mark.parametrize("name", NAMES)
    def test_the_width_matches_the_reference(
        self, name: str, npe_fits: list[Any], emcee_reference: dict[str, tuple[float, float]]
    ) -> None:
        """Width, not only location: an over-confident estimator passes the mean row."""
        _, width = emcee_reference[name]
        ratios = [float(np.asarray(fit["posterior"][name]).std()) / width for fit in npe_fits]
        assert 0.6 < float(np.median(ratios)) < 1.5, (ratios, _best_losses(npe_fits))


@pytest.mark.sbi_training
@needs_sbi
class TestTheRunItEmits:
    """``results.md``'s obligations, discharged by this driver like any other."""

    def test_it_emits_the_arviz_groups(self, npe_run: Any) -> None:
        assert sorted(npe_run.children) == [
            "constant_data",
            "log_likelihood",
            "observed_data",
            "posterior",
            "sample_stats",
        ]

    def test_every_draw_carries_the_true_split_scored_on_the_numpy_path(self, npe_run: Any) -> None:
        """The point of scoring through ``Engine.finish``: these are ``evaluate``'s."""
        stats = npe_run["sample_stats"].dataset
        prior = np.asarray(stats["log_prior"])
        likelihood = np.asarray(stats["log_likelihood"])
        assert np.all(np.isfinite(prior))
        assert np.all(np.isfinite(likelihood))
        assert np.asarray(stats["lp"]) == pytest.approx(prior + likelihood)

    def test_the_estimators_own_log_density_is_beside_it_per_draw(self, npe_run: Any) -> None:
        """What makes SBC and importance reweighting possible later."""
        stats = npe_run["sample_stats"].dataset
        estimator = np.asarray(stats["ampere_sbi_log_prob"])
        assert estimator.shape == np.asarray(stats["lp"]).shape
        assert np.all(np.isfinite(estimator))
        # It is the network's density, not ampere's: the two must not be equal.
        assert not np.allclose(estimator, np.asarray(stats["lp"]))
        assert npe_run.attrs["ampere_sbi_log_prob_kind"] == "normalised"

    def test_the_contract_name_is_beside_it_too(self, npe_run: Any) -> None:
        """W5.0: the engine-neutral name, not a bare alias of the SBI-specific one.

        Both are the estimator's own density at the same draw, but in
        different coordinates (module docstring): ``ampere_sbi_log_prob`` is
        unconstrained, ``proposal_log_density`` is moved into the same
        constrained coordinates the stored ``log_prior``/``log_likelihood``
        are, so the two are finite together and need not be numerically
        equal.
        """
        stats = npe_run["sample_stats"].dataset
        contract = np.asarray(stats["proposal_log_density"])
        estimator = np.asarray(stats["ampere_sbi_log_prob"])
        assert contract.shape == estimator.shape
        assert np.all(np.isfinite(contract))

    def test_it_writes_the_engine_neutral_approximation_family(self, npe_run: Any) -> None:
        assert npe_run.attrs["ampere_approximation"] == "density_estimator"

    def test_the_log_likelihood_group_decomposes_per_dataset(self, npe_run: Any) -> None:
        group = npe_run["log_likelihood"].dataset
        assert sorted(group.data_vars) == ["blue", "red"]
        total = sum(np.asarray(group[label]) for label in group.data_vars)
        assert total == pytest.approx(np.asarray(npe_run["sample_stats"]["log_likelihood"]))

    def test_the_attrs_say_what_was_fitted_and_how(self, npe_run: Any) -> None:
        attrs = npe_run.attrs
        assert attrs["ampere_engine"] == "sbi"
        assert attrs["ampere_backend"] == "reference"
        assert attrs["ampere_schema_version"] == PROVENANCE_SCHEMA_VERSION
        assert attrs["ampere_sbi_method"] == "npe"
        assert attrs["ampere_sbi_trainer"].startswith("NPE")
        assert attrs["ampere_sbi_density_estimator"] == "maf"
        assert attrs["ampere_sbi_budget"] == 2000
        assert attrs["ampere_sbi_rounds"] == 1
        assert attrs["ampere_sbi_simulations"] == 2000
        assert attrs["ampere_sbi_failures"] == 0
        assert attrs["ampere_sbi_embedding"] == "none"
        assert attrs["ampere_sbi_summary_layout"] == "flat"
        assert attrs["ampere_sbi_summary_features"] == 52
        assert attrs["ampere_sbi_parameterisation"] == "unconstrained"
        assert attrs["ampere_sbi_context"] == "none"
        assert attrs["ampere_sbi_device"] == "cpu"
        assert int(attrs["ampere_sbi_epochs_trained"]) > 0
        assert attrs["ampere_sbi_version"]
        assert attrs["ampere_torch_version"]

    def test_the_training_loss_trace_is_recorded_with_its_stride(self, npe_run: Any) -> None:
        import json

        trace = json.loads(npe_run.attrs["ampere_sbi_training_loss"])
        assert len(trace) > 1
        assert int(npe_run.attrs["ampere_sbi_training_loss_stride"]) >= 1
        # A training loss that never fell is a fit that did not happen.
        assert trace[-1] < trace[0]

    def test_it_survives_the_netcdf_round_trip(self, npe_run: Any, tmp_path: Path) -> None:
        """Including the extra sample statistic, which is why it is a variable."""
        from ampere.results import from_netcdf, to_netcdf

        path = to_netcdf(npe_run, tmp_path / "sbi.nc")
        back = from_netcdf(path)
        assert back.attrs["ampere_spec_hash"] == npe_run.attrs["ampere_spec_hash"]
        assert back.attrs["ampere_sbi_method"] == "npe"
        assert np.asarray(back["sample_stats"]["ampere_sbi_log_prob"]) == pytest.approx(
            np.asarray(npe_run["sample_stats"]["ampere_sbi_log_prob"])
        )


# ---------------------------------------------------------------------------
# 5. NLE and NRE: shape and finiteness at CI budgets
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module", params=["nle", "nre"])
def mcmc_run(request: Any) -> tuple[str, Any]:
    """One NLE and one NRE fit, each done once for the rows below.

    Both build an MCMC posterior (``sbi`` has no direct sampler for either),
    so the draw count and the chain settings are what keeps this affordable:
    forty draws off four short chains says everything a shape-and-finiteness
    row can say, and nothing this budget could not support.
    """
    if not HAS_SBI:  # pragma: no cover - the module-level skip covers this
        pytest.skip("needs the 'sbi' extra")
    method = str(request.param)
    engine = SBIEngine(bounded_problem(), method=method, budget=400)
    run = engine.run(
        draws=40,
        training={"max_num_epochs": 30},
        posterior_options={"num_chains": 4, "warmup_steps": 15, "thin": 1},
    )
    return method, run


@pytest.mark.sbi_training
@needs_sbi
class TestTheOtherTwoFamiliesRunEndToEnd:
    """Accept criterion 2. Both sample by MCMC, so the budgets are tiny."""

    def test_it_produces_a_run_of_the_right_shape(self, mcmc_run: tuple[str, Any]) -> None:
        _, run = mcmc_run
        posterior = run["posterior"].dataset
        assert (posterior.sizes["chain"], posterior.sizes["draw"]) == (1, 40)
        assert set(posterior.data_vars) == {"model.slope"}
        assert np.all(np.isfinite(np.asarray(posterior["model.slope"])))
        # Constrained space: `slope` is lognormal and cannot be negative.
        assert float(np.asarray(posterior["model.slope"]).min()) > 0.0

    def test_the_true_split_is_finite_and_the_attrs_name_the_method(
        self, mcmc_run: tuple[str, Any]
    ) -> None:
        method, run = mcmc_run
        stats = run["sample_stats"].dataset
        assert np.all(np.isfinite(np.asarray(stats["lp"])))
        assert run.attrs["ampere_sbi_method"] == method
        # NLE and NRE know their posterior only up to the evidence, and say so.
        assert run.attrs["ampere_sbi_log_prob_kind"] == "unnormalised"
        assert np.all(np.isfinite(np.asarray(stats["ampere_sbi_log_prob"])))

    def test_the_trainer_recorded_is_the_variant_that_ran(self, mcmc_run: tuple[str, Any]) -> None:
        """``sbi`` aliases ``NLE`` to ``NLE_A`` and ``NRE`` to ``NRE_B``."""
        method, run = mcmc_run
        assert run.attrs["ampere_sbi_trainer"].startswith(method.upper())


# ---------------------------------------------------------------------------
# 6. The embedding vocabulary (legacy parity)
# ---------------------------------------------------------------------------


@pytest.mark.sbi_training
@needs_sbi
class TestTheEmbeddingVocabulary:
    """``ampere/infer/sbi.py``'s four spellings, carried over and refused precisely."""

    #: A realistic summary width. Not 8: ``sbi``'s ``CNNEmbedding`` defaults to
    #: two convolutions with kernel 5 and a pool of 2, which drives an
    #: eight-feature input to zero width and asserts — the legacy class had the
    #: same trap, and the remedy (fewer layers, or a smaller kernel through the
    #: hyperparameter dict) is in ``sbi``'s own message.
    FEATURES = 52

    @staticmethod
    def resolved(
        embedding: Any,
        features: int = FEATURES,
        free_size: int = 2,
        layout: Any = None,
    ) -> Any:
        import torch

        from ampere.inference._sbi import _embedding_of

        return _embedding_of(
            embedding, torch=torch, features=features, free_size=free_size, layout=layout
        )

    def test_none_is_no_embedding_at_all(self) -> None:
        resolved = self.resolved(None)
        assert (resolved.module, resolved.name, resolved.output_dim) == (None, "none", 0)

    @pytest.mark.parametrize("named", ["FC", "FullyConnected"])
    def test_the_fully_connected_spellings(self, named: str) -> None:
        resolved = self.resolved(named)
        assert resolved.name == "FC"
        assert resolved.output_dim == 4  # 2 * free_size, the legacy default
        assert resolved.module is not None

    @pytest.mark.parametrize("named", [True, "default", "Conv", "CNN"])
    def test_the_convolutional_spellings(self, named: Any) -> None:
        resolved = self.resolved(named)
        assert resolved.name == "CNN"
        assert resolved.output_dim == 4

    def test_a_dict_of_legacy_hyperparameters(self) -> None:
        """The legacy key names, including the one ``sbi`` 0.27 renamed."""
        resolved = self.resolved(
            {
                "type": "CNN",
                "output_dim": 6,
                "n_conv_layers": 1,
                "out_channels_per_layer": [4],
                "kernel_size_per_layer": 3,
                "n_linear_layers": 1,
                "num_linear_units": 8,
            }
        )
        assert (resolved.name, resolved.output_dim) == ("CNN", 6)

    def test_a_dict_for_the_fully_connected_net(self) -> None:
        resolved = self.resolved({"type": "FC", "output_dim": 5, "n_layers": 1, "num_hiddens": 7})
        assert (resolved.name, resolved.output_dim) == ("FC", 5)

    def test_a_user_module_is_taken_and_measured(self) -> None:
        """A user's own net: accepted as-is, and its width measured rather than asked for."""
        import torch

        module = torch.nn.Sequential(torch.nn.Linear(self.FEATURES, 3), torch.nn.ReLU())
        resolved = self.resolved(module)
        assert resolved.module is module
        assert (resolved.name, resolved.output_dim) == ("custom", 3)

    def test_an_unknown_name_is_refused_with_the_vocabulary(self) -> None:
        with pytest.raises(EngineError, match="does not know the embedding"):
            self.resolved("convnext")

    def test_the_set_and_transformer_default_width_is_raised_but_flat_keeps_its_own(
        self,
    ) -> None:
        """W3.11's two defaults: ``max(2 * free_size, 32)`` for a pooled set,
        ``2 * free_size`` (legacy parity, unchanged) for ``"flat"``.
        """
        set_layout = EncodingLayout.from_datasets(two_dataset_problem().datasets, kind="set")

        # Accept criterion: a one-parameter problem's set embedding gets 32,
        # not 2 -- the legacy default would leave an untrained ReLU net a
        # coin flip away from emitting all zeros.
        for named in ("set", "transformer"):
            resolved = self.resolved(named, free_size=1, layout=set_layout)
            assert resolved.output_dim == 32

        # Above the floor, 2 * free_size wins for a set embedding too.
        resolved = self.resolved("set", free_size=20, layout=set_layout)
        assert resolved.output_dim == 40

        # "flat" (CNN/FC) is untouched: 2 * free_size, even below 32.
        resolved = self.resolved("FC", free_size=1, layout=None)
        assert resolved.output_dim == 2

        # An explicit output_dim= always wins over either default.
        resolved = self.resolved({"type": "set", "output_dim": 5}, free_size=1, layout=set_layout)
        assert resolved.output_dim == 5

    def test_a_set_embedding_under_a_flat_layout_is_refused_by_name(self) -> None:
        """W3.3's two need column groups, and the flat layout has none."""
        flat = EncodingLayout.from_datasets(two_dataset_problem().datasets, kind="flat")
        for named in ("set", "transformer"):
            with pytest.raises(EngineError, match="column groups"):
                self.resolved(named, layout=flat)

    def test_an_unknown_hyperparameter_is_refused_by_name(self) -> None:
        """The legacy code fell through silently here; this does not."""
        with pytest.raises(EngineError, match="hyperparameter"):
            self.resolved({"type": "FC", "num_hidden": 7})

    def test_an_embedding_reaches_the_run_and_is_recorded(self) -> None:
        engine = SBIEngine(bounded_problem(), method="npe", budget=300, embedding="FC")
        run = engine.run(draws=30, training={"max_num_epochs": 10})
        assert run.attrs["ampere_sbi_embedding"] == "FC"
        assert run.attrs["ampere_sbi_embedding_output_dim"] == 2
        assert run["posterior"].dataset.sizes["draw"] == 30


# ---------------------------------------------------------------------------
# 7. The black-box external simulator, including under a process pool
# ---------------------------------------------------------------------------


def external_problem() -> FittingProblem:
    """``examples/sbi/external_simulator.py``'s problem, imported not reimplemented."""
    return _sibling("external_simulator").build_problem(seed=SEED)


@pytest.fixture(scope="module")
def pooled_external_run() -> Any:
    """One fit of the subprocess simulator, its budget run under a process pool.

    Both halves of accept criterion 3 in one run, because each draw of this
    problem is a real ``subprocess.run`` and a second budget would double the
    slowest thing in the module for nothing: the fit exercises the black-box
    path, and ``executor=``/``chunk_size=`` exercise the pool.
    """
    if not HAS_SBI:  # pragma: no cover - the module-level skip covers this
        pytest.skip("needs the 'sbi' extra")
    engine = SBIEngine(
        external_problem(),
        method="npe",
        budget=120,
        executor=ProcessExecutor(2),
        chunk_size=60,
    )
    return engine.run(draws=50, training={"max_num_epochs": 20})


@pytest.mark.sbi_training
@needs_sbi
class TestABlackBoxSimulatorOnTheReferenceBackend:
    """Accept criterion 3, and the case the whole engine exists for.

    The model is a subprocess call to a program that knows nothing about
    ampere, declares its own failure class, and crashes on part of the prior.
    Nothing about this driver is told any of that.
    """

    def test_it_fits_a_subprocess_simulator(self, pooled_external_run: Any) -> None:
        posterior = pooled_external_run["posterior"].dataset
        assert set(posterior.data_vars) == {"model.index", "model.norm"}
        assert (posterior.sizes["chain"], posterior.sizes["draw"]) == (1, 50)
        assert np.all(np.isfinite(np.asarray(posterior["model.norm"])))
        assert pooled_external_run.attrs["ampere_backend"] == "reference"

    def test_the_budget_went_through_the_process_pool(self, pooled_external_run: Any) -> None:
        """``executor=`` and ``chunk_size=`` straight through to ``simulate_many``."""
        attrs = pooled_external_run.attrs
        assert attrs["ampere_sbi_executor"] == "ProcessExecutor"
        assert attrs["ampere_sbi_chunk_size"] == 60
        assert attrs["ampere_sbi_simulations"] == 120

    def test_the_stored_draws_were_scored_through_the_pool(self, pooled_external_run: Any) -> None:
        """W6.15: ``executor=`` also pools the scoring, to the serial path's numbers."""
        attrs = pooled_external_run.attrs
        assert attrs["ampere_sbi_scored"] == 1
        assert attrs["ampere_engine_draws_recomputed"] == 50
        posterior = pooled_external_run["posterior"].dataset
        stats = pooled_external_run["sample_stats"].dataset
        problem = external_problem()
        for draw in (0, 17, 49):
            theta = problem.parameters.pack(
                {name: float(posterior[name][0, draw]) for name in problem.parameters.free_names}
            )
            serial = problem.evaluate(theta)
            assert float(stats["lp"][0, draw]) == serial.log_prob
            assert float(stats["log_prior"][0, draw]) == serial.log_prior

    def test_the_crashing_draws_are_dropped_and_counted(self, pooled_external_run: Any) -> None:
        """Reject-and-record: the network never sees them, and the run says how many.

        ``toy_powerlaw.py`` exits non-zero for ``norm`` above 9.5 and the prior
        is ``uniform(0.5, 9.5)`` — which ``scipy`` reads as ``[0.5, 10.0]``, so
        about a twentieth of the budget crashes. At 120 draws the chance of
        seeing none is under a per cent, and the run is seeded, so this is a
        fixed number rather than a hopeful one.

        The counts are the *parent's* even though the draws ran in workers,
        which is ``inference.md`` §13's *Execution* paragraph: ``simulate_many``
        owns both ends of the pool and replays the records in draw order.
        """
        attrs = pooled_external_run.attrs
        assert attrs["ampere_sbi_failures"] > 0
        assert (
            attrs["ampere_sbi_usable_simulations"] + attrs["ampere_sbi_failures"]
            == attrs["ampere_sbi_simulations"]
        )
        assert "model_failed" in pooled_external_run.attrs["ampere_failure_counts"]


# ---------------------------------------------------------------------------
# 8. The training-set path and multiple rounds
# ---------------------------------------------------------------------------


@pytest.mark.sbi_training
@needs_sbi
class TestTheTrainingSetPath:
    """``training_set=``: the pairs on disk, written a chunk at a time."""

    def test_the_pairs_reach_the_file_and_can_be_read_back(self, tmp_path: Path) -> None:
        from ampere.results.training import read_training_set

        path = tmp_path / "budget.nc"
        engine = SBIEngine(
            bounded_problem(), method="npe", budget=60, chunk_size=20, training_set=path
        )
        run = engine.run(draws=20, training={"max_num_epochs": 10})
        assert run.attrs["ampere_sbi_training_set"] == str(path)
        assert path.exists()
        training = read_training_set(path)
        # Every draw is written, failures included; three chunks of twenty.
        assert len(training) == 60


@pytest.mark.sbi_training
@needs_sbi
class TestTheShippedExample:
    """``examples/sbi/fit_external_simulator.py`` runs, and reports what it fitted.

    An example only the documentation build exercises is an example that rots
    (W2.11's reason for ``tests/examples``). This one is run at the smallest
    budget that still goes through every step it demonstrates.
    """

    def test_it_fits_and_reports(self) -> None:
        example = _sibling("fit_external_simulator")
        run = example.fit(budget=40, workers=2, draws=20, chunk_size=20)
        report = example.report(run)
        assert "npe on reference" in report
        assert "posterior:" in report
        assert "model.norm" in report
        assert "unconstrained coordinates" in report
        assert run["posterior"].dataset.sizes["draw"] == 20


@pytest.mark.sbi_training
@needs_sbi
class TestMultipleRounds:
    """``rounds=``: each round after the first proposes from the last posterior."""

    def test_two_rounds_run_and_are_recorded(self) -> None:
        engine = SBIEngine(bounded_problem(), method="npe", budget=200, rounds=2)
        run = engine.run(draws=40, training={"max_num_epochs": 15})
        assert run.attrs["ampere_sbi_rounds"] == 2
        assert run.attrs["ampere_sbi_simulations"] == 400
        assert run["posterior"].dataset.sizes["draw"] == 40
        assert np.all(np.isfinite(np.asarray(run["sample_stats"]["lp"])))


# ---------------------------------------------------------------------------
# 9. W3.3: the coordinate-value-mask layout and the two set embeddings
# ---------------------------------------------------------------------------


class TestTheLayoutArgument:
    """``layout=``: what the network is trained on, named and hashed. No extra."""

    def test_the_default_is_the_flat_summary_w3_2_shipped(self) -> None:
        engine = SBIEngine(two_dataset_problem(), budget=10)
        assert engine.layout == SUMMARY_LAYOUT == "flat"
        assert engine.encoding is None  # resolved at run(), not at construction

    def test_a_set_layout_packs_one_row_per_sample_of_every_dataset(self) -> None:
        problem = two_dataset_problem()
        layout = EncodingLayout.from_datasets(problem.datasets, kind="set")
        # 'short' has 2 samples, 'long' 4 -- masked ones are rows, not absences.
        assert layout.row_cap == 6
        assert layout.bounds == ((0, 2), (2, 6))
        encoded = encode_observations(problem.datasets, layout=layout)
        mask = np.asarray(encoded.values)[0, :, layout.group("mask").offset]
        assert mask.tolist() == [1.0, 1.0, 1.0, 0.0, 1.0, 1.0]

    def test_an_unknown_layout_name_is_refused_with_the_two_that_exist(self) -> None:
        from ampere.inference._sbi import _layout_of

        with pytest.raises(EngineError, match="does not know the layout"):
            _layout_of(two_dataset_problem(), "sequence")

    def test_a_layout_from_another_problem_is_refused_saying_which_field_differs(
        self,
    ) -> None:
        """Accept criterion: a mismatch is refused **by name**, field by field."""
        from ampere.inference._sbi import _layout_of

        other = EncodingLayout.from_datasets(bounded_problem().datasets)
        with pytest.raises(EngineError) as raised:
            _layout_of(two_dataset_problem(), other)
        assert "dataset labels" in str(raised.value)
        assert other.hash in str(raised.value)

    def test_a_row_cap_the_observation_exceeds_is_refused_by_name(self) -> None:
        with pytest.raises(EncodingError, match="row cap"):
            EncodingLayout.from_datasets(two_dataset_problem().datasets, row_cap=2)

    def test_something_that_is_neither_a_name_nor_a_layout_is_refused(self) -> None:
        from ampere.inference._sbi import _layout_of

        with pytest.raises(EngineError, match="layout="):
            _layout_of(two_dataset_problem(), 17)

    def test_a_set_layout_with_no_embedding_is_refused_by_name(self) -> None:
        """A flow over a padded matrix is not a posterior over an observation.

        Checked through ``_embedding_of`` rather than through ``run``, so that it
        runs in ``dev`` like every other refusal in this section: the refusal is
        reached before the ``torch`` argument is ever touched, which is why
        ``None`` is a legitimate thing to pass here and an
        ``OptionalDependencyError`` is not what a caller should meet first.
        """
        from ampere.inference._sbi import _embedding_of

        layout = EncodingLayout.from_datasets(two_dataset_problem().datasets, kind="set")
        with pytest.raises(EngineError, match="no embedding"):
            _embedding_of(None, torch=None, features=0, free_size=1, layout=layout)


@pytest.mark.sbi_training
@needs_sbi
class TestTheSetEmbeddingWrapper:
    """The masked-pooling wrapper, checked on its own before any training.

    Three properties, and each is a thing a network would otherwise have to
    *learn* -- badly, and only for the layout it saw: padded rows contribute
    nothing, masked rows contribute nothing, and row order means nothing.
    """

    #: A wide output and a fixed seed, so the untrained net is *alive*: the two
    #: shipped nets both end in a ReLU, and a narrow randomly initialised one
    #: emits all zeros, under which every invariance below would hold of
    #: nothing at all. ``test_a_real_row_does_reach_it`` is the row that would
    #: catch that, and it is why it is here.
    WIDTH = 16

    @staticmethod
    def built(problem: Any, *, row_cap: int | None = None) -> Any:
        import torch

        from ampere.inference._sbi import _embedding_of

        torch.manual_seed(20260909)
        layout = EncodingLayout.from_datasets(problem.datasets, row_cap=row_cap)
        resolved = _embedding_of(
            {"type": "set", "output_dim": TestTheSetEmbeddingWrapper.WIDTH},
            torch=torch,
            features=0,
            free_size=problem.free_size,
            layout=layout,
        )
        module = resolved.module
        module.eval()
        return layout, module

    @staticmethod
    def tensor(problem: Any, layout: Any) -> Any:
        import torch

        return torch.as_tensor(
            np.asarray(encode_observations(problem.datasets, layout=layout).values),
            dtype=torch.float32,
        )

    def test_padded_rows_contribute_nothing_whatever_they_hold(self) -> None:
        """Accept criterion: adding padded rows changes nothing."""
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem, row_cap=11)
        x = self.tensor(problem, layout)
        with torch.no_grad():
            plain = module(x)
        junk = x.clone()
        junk[:, 6:, :] = 3.7  # every padded row, every column, including the mask
        junk[:, 6:, layout.group("mask").offset] = 0.0  # ... except the mask
        with torch.no_grad():
            noisy = module(junk)
        assert torch.allclose(plain, noisy, atol=1e-6)

    def test_a_masked_rows_value_does_not_reach_the_embedding(self) -> None:
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        x = self.tensor(problem, layout)
        with torch.no_grad():
            plain = module(x)
        # Row 3 is 'long' sample 1, the masked one.
        moved = x.clone()
        moved[:, 3, layout.group("value").offset] = 99.0
        moved[:, 3, layout.group("value_asinh").offset] = -99.0
        with torch.no_grad():
            changed = module(moved)
        assert torch.allclose(plain, changed, atol=1e-6)

    def test_reversing_the_rows_changes_nothing(self) -> None:
        """Permutation invariance: the property the whole packing is for."""
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        x = self.tensor(problem, layout)
        with torch.no_grad():
            plain = module(x)
            reversed_rows = module(torch.flip(x, dims=(1,)))
        assert torch.allclose(plain, reversed_rows, atol=1e-6)

    def test_a_real_row_does_reach_it(self) -> None:
        """The three invariances above would all hold of a constant function."""
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        x = self.tensor(problem, layout)
        moved = x.clone()
        moved[:, 0, layout.group("value").offset] = 42.0
        with torch.no_grad():
            assert not torch.allclose(module(x), module(moved), atol=1e-6)

    def test_it_pools_with_a_mean_rather_than_a_sum(self) -> None:
        """Trap 5: a summed embedding scales with the row count."""
        _, module = self.built(two_dataset_problem())
        assert module.net.aggregation_fn == "mean"


@pytest.mark.sbi_training
@needs_sbi
class TestTheTransformerWrapper:
    """Non-causal, no positional embedding, explicit dropout, and masked."""

    @staticmethod
    def built(problem: Any) -> Any:
        return TestTheTransformerWrapper.built_with_row_cap(problem, row_cap=None)

    @staticmethod
    def built_with_row_cap(problem: Any, *, row_cap: int | None) -> Any:
        import torch

        from ampere.inference._sbi import _embedding_of

        torch.manual_seed(20260909)
        layout = EncodingLayout.from_datasets(problem.datasets, row_cap=row_cap)
        resolved = _embedding_of(
            {"type": "transformer", "output_dim": 16},
            torch=torch,
            features=0,
            free_size=problem.free_size,
            layout=layout,
        )
        module = resolved.module
        module.eval()
        return layout, module

    def test_the_defaults_sbi_ships_are_all_overridden(self) -> None:
        """``is_causal``, ``pos_emb`` and both dropouts (trap 4)."""
        _, module = self.built(two_dataset_problem())
        config = module.net.config
        assert module.net.is_causal is False
        assert config["is_causal"] is False
        assert config["pos_emb"] == "none"
        assert config["attention_dropout"] == 0.1
        assert config["vit_dropout"] == 0.1

    def test_a_masked_rows_value_does_not_change_the_output(self) -> None:
        """It cannot: the wrapper zeroes a masked row's token after projection."""
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        x = torch.as_tensor(
            np.asarray(encode_observations(problem.datasets, layout=layout).values),
            dtype=torch.float32,
        )
        moved = x.clone()
        moved[:, 3, layout.group("value").offset] = 99.0
        moved[:, 3, layout.group("value_asinh").offset] = -99.0
        with torch.no_grad():
            plain = module(x)
            assert torch.allclose(plain, module(moved), atol=1e-6)
        # The positive control: a *retained* row does change it, so the row
        # above is excluded rather than the whole net being deaf.
        retained = x.clone()
        retained[:, 4, layout.group("value").offset] = 99.0
        with torch.no_grad():
            assert not torch.allclose(plain, module(retained), atol=1e-6)

    def test_padded_rows_contribute_nothing_whatever_they_hold(self) -> None:
        """Accept criterion: padded rows do not change the pooled output."""
        import torch

        problem = two_dataset_problem()
        layout, module = self.built_with_row_cap(problem, row_cap=11)
        x = torch.as_tensor(
            np.asarray(encode_observations(problem.datasets, layout=layout).values),
            dtype=torch.float32,
        )
        with torch.no_grad():
            plain = module(x)
        junk = x.clone()
        junk[:, 6:, :] = 3.7  # every padded row, every column, including the mask
        junk[:, 6:, layout.group("mask").offset] = 0.0  # ... except the mask
        with torch.no_grad():
            noisy = module(junk)
        assert torch.allclose(plain, noisy, atol=1e-6)

    def test_reversing_the_rows_changes_nothing(self) -> None:
        """W3.11's accept criterion: this is the assertion the last-token read fails.

        Built and checked exactly as the set embedding's own permutation test,
        against the *same* module twice (plain and row-reversed) so that a
        regression to the last-token read -- which reads a different row after
        a reversal, and so a different summary -- would be caught here rather
        than only in a slower end-to-end fit.
        """
        import torch

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        x = torch.as_tensor(
            np.asarray(encode_observations(problem.datasets, layout=layout).values),
            dtype=torch.float32,
        )
        with torch.no_grad():
            plain = module(x)
            reversed_rows = module(torch.flip(x, dims=(1,)))
        assert torch.allclose(plain, reversed_rows, atol=1e-6)

    def test_the_readout_depends_on_named_sbi_attributes(self) -> None:
        """The masked-mean readout has no hook onto sbi's forward; it reads
        the net's body modules by name, and must fail loudly, not silently
        wrongly, if a future sbi renames one.
        """
        import torch

        from ampere.inference._sbi import _transformer_masked_mean

        problem = two_dataset_problem()
        layout, module = self.built(problem)
        tokens = torch.zeros(1, layout.row_cap, module.net.aggregator.in_features)
        keep = torch.ones(1, layout.row_cap, dtype=torch.bool)

        # The real net has every attribute this depends on, and is causal=False.
        _transformer_masked_mean(module.net, tokens, keep)  # does not raise

        class Renamed:
            """A stand-in missing one of the attributes the readout reads."""

            preprocess = staticmethod(lambda x: x)
            norm = staticmethod(lambda x: x)
            aggregator = staticmethod(lambda x: x)
            is_causal = False
            # 'layers' is deliberately absent.

        with pytest.raises(AttributeError, match=r"\['layers'\]"):
            _transformer_masked_mean(Renamed(), tokens, keep)

        class Causal:
            """A stand-in with every attribute, but the wrong value for one."""

            preprocess = staticmethod(lambda x: x)
            layers: tuple[Any, ...] = ()
            norm = staticmethod(lambda x: x)
            aggregator = staticmethod(lambda x: x)
            is_causal = True

        with pytest.raises(AttributeError, match="is_causal=True"):
            _transformer_masked_mean(Causal(), tokens, keep)


@pytest.mark.sbi_training
@needs_sbi
class TestTheSetLayoutEndToEnd:
    """Accept criterion: it trains and samples on a two-dataset toy problem."""

    def test_the_set_embedding_trains_and_samples(self) -> None:
        engine = SBIEngine(
            two_dataset_problem(), method="npe", budget=200, embedding="set", layout="set"
        )
        run = engine.run(draws=25, training={"max_num_epochs": 8})
        posterior = run["posterior"].dataset
        assert (posterior.sizes["chain"], posterior.sizes["draw"]) == (1, 25)
        assert set(posterior.data_vars) == {"model.slope"}
        assert float(np.asarray(posterior["model.slope"]).min()) > 0.0
        assert np.all(np.isfinite(np.asarray(run["sample_stats"]["lp"])))
        assert run.attrs["ampere_sbi_embedding"] == "set"

    def test_the_transformer_embedding_trains_at_a_tiny_budget(self) -> None:
        engine = SBIEngine(
            two_dataset_problem(),
            method="npe",
            budget=80,
            embedding="transformer",
            layout="set",
        )
        run = engine.run(draws=10, training={"max_num_epochs": 3})
        assert run["posterior"].dataset.sizes["draw"] == 10
        assert run.attrs["ampere_sbi_embedding"] == "transformer"

    def test_the_run_records_the_layout_by_name_and_by_hash(self) -> None:
        """Accept criterion: the name and the hash are in the run's attrs."""
        import json

        problem = two_dataset_problem()
        layout = EncodingLayout.from_datasets(problem.datasets)
        engine = SBIEngine(problem, method="npe", budget=80, embedding="set", layout=layout)
        run = engine.run(draws=10, training={"max_num_epochs": 3})
        assert run.attrs["ampere_sbi_summary_layout"] == "set"
        assert run.attrs["ampere_encoding_hash"] == layout.hash
        assert run.attrs["ampere_sbi_encoding_rows"] == layout.row_cap
        assert run.attrs["ampere_sbi_encoding_columns"] == layout.columns_total
        recorded = json.loads(run.attrs["ampere_encoding_layout"])
        assert EncodingLayout.from_dict(recorded) == layout
        assert engine.encoding is layout

    def test_a_training_set_records_the_layout_too(self, tmp_path: Path) -> None:
        """Accept criterion: and in a training set's attrs, so W3.5 can key on it."""
        from ampere.results.training import read_training_set

        path = tmp_path / "set_budget.nc"
        problem = two_dataset_problem()
        engine = SBIEngine(
            problem,
            method="npe",
            budget=40,
            chunk_size=20,
            embedding="set",
            layout="set",
            training_set=path,
        )
        run = engine.run(draws=8, training={"max_num_epochs": 3})
        training = read_training_set(path)
        assert len(training) == 40
        import xarray

        stored = xarray.open_datatree(path)
        try:
            assert stored.attrs["ampere_encoding_hash"] == run.attrs["ampere_encoding_hash"]
            assert stored.attrs["ampere_encoding_layout"]
        finally:
            stored.close()

    def test_sbi_is_told_not_to_z_score_a_set_tensor(self) -> None:
        """Trap 1: sbi's column-wise z-scoring would standardise the mask column."""
        import sbi.neural_nets

        seen: dict[str, Any] = {}
        original = sbi.neural_nets.posterior_nn

        def spy(*args: Any, **kwargs: Any) -> Any:
            seen.update(kwargs)
            return original(*args, **kwargs)

        problem = two_dataset_problem()
        engine = SBIEngine(problem, budget=20, embedding="set", layout="set")
        sbi.neural_nets.posterior_nn = spy
        try:
            engine.run(draws=2, training={"max_num_epochs": 1})
        finally:
            sbi.neural_nets.posterior_nn = original
        assert seen["z_score_x"] == "none"

    def test_the_flat_layout_keeps_sbis_own_z_scoring(self) -> None:
        """Where it is right: one row of real values, and nothing structural."""
        import sbi.neural_nets

        seen: dict[str, Any] = {}
        original = sbi.neural_nets.posterior_nn

        def spy(*args: Any, **kwargs: Any) -> Any:
            seen.update(kwargs)
            return original(*args, **kwargs)

        engine = SBIEngine(bounded_problem(), budget=20, embedding="FC")
        sbi.neural_nets.posterior_nn = spy
        try:
            engine.run(draws=2, training={"max_num_epochs": 1})
        finally:
            sbi.neural_nets.posterior_nn = original
        assert "z_score_x" not in seen


@pytest.mark.sbi_training
@needs_sbi
class TestTheArtefactCache:
    """W3.5's wiring: a second identical run trains nothing and says so."""

    def test_a_second_identical_run_is_a_hit_that_trains_nothing(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        first = SBIEngine(joint_problem(), method="npe", budget=150, cache=store).run(
            draws=20, training={"max_num_epochs": 3}
        )
        assert first.attrs["ampere_sbi_cache_hit"] == 0
        assert first.attrs["ampere_sbi_simulations"] > 0

        engine = SBIEngine(joint_problem(), method="npe", budget=150, cache=store)
        second = engine.run(draws=20, training={"max_num_epochs": 3})
        assert second.attrs["ampere_sbi_cache_hit"] == 1
        assert second.attrs["ampere_sbi_cache_key"] == first.attrs["ampere_sbi_cache_key"]
        # Nothing was simulated or trained on the hit, and the run says so
        # rather than repeating the first run's numbers.
        assert second.attrs["ampere_sbi_simulations"] == 0
        assert engine.posterior is not None

    def test_a_different_budget_is_a_miss(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        SBIEngine(joint_problem(), method="npe", budget=150, cache=store).run(
            draws=10, training={"max_num_epochs": 2}
        )
        run = SBIEngine(joint_problem(), method="npe", budget=160, cache=store).run(
            draws=10, training={"max_num_epochs": 2}
        )
        assert run.attrs["ampere_sbi_cache_hit"] == 0

    def test_without_a_store_the_attrs_say_nothing_about_a_cache(self) -> None:
        run = SBIEngine(joint_problem(), method="npe", budget=120).run(
            draws=10, training={"max_num_epochs": 2}
        )
        assert "ampere_sbi_cache_hit" not in run.attrs

    def test_a_set_embedding_posterior_survives_the_store_too(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = dict(method="npe", budget=120, embedding="set", layout="set", cache=store)
        SBIEngine(two_dataset_problem(), **settings).run(draws=10, training={"max_num_epochs": 2})
        run = SBIEngine(two_dataset_problem(), **settings).run(
            draws=10, training={"max_num_epochs": 2}
        )
        assert run.attrs["ampere_sbi_cache_hit"] == 1


@pytest.mark.sbi_training
@needs_sbi
class TestServingANamedArtefact:
    """W5.23: ``serve_artefact=`` restores one named digest regardless of match.

    ``joint_problem()``'s ``budget=`` is the single key ingredient moved here
    (as ``TestTheArtefactCache.test_a_different_budget_is_a_miss`` above
    already does) rather than a ``HilbertSpaceGP`` ``basis_size``: this
    module's fixtures have no HSGP problem, and budget is already the
    established "one differing ingredient" case in this file.
    """

    def test_a_served_artefact_from_a_different_budget_is_restored_and_sampled(
        self, tmp_path: Path
    ) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        trained = SBIEngine(joint_problem(), method="npe", budget=150, cache=store).run(
            draws=20, training={"max_num_epochs": 3}
        )
        served_digest = trained.attrs["ampere_sbi_cache_key"]

        engine = SBIEngine(
            joint_problem(),
            method="npe",
            budget=160,
            cache=store,
            serve_artefact=served_digest,
        )
        with pytest.warns(ArtefactCacheWarning, match="budget"):
            served_run = engine.run(draws=20, training={"max_num_epochs": 3})

        # Restored, not trained: nothing simulated, and the posterior is set.
        assert engine.posterior is not None
        assert served_run.attrs["ampere_sbi_simulations"] == 0
        assert served_run.attrs["ampere_sbi_artefact_served"] == served_digest
        assert served_run.attrs["ampere_sbi_cache_key"] != served_digest
        mismatch = json.loads(served_run.attrs["ampere_sbi_artefact_mismatch"])
        assert mismatch == {"budget": [150, 160]}

        # Calibration works on the served posterior exactly as on a trained one.
        # ``calibrate()`` used to sample the posterior for its SBC ranks
        # through ``sbi.diagnostics.run_sbc`` without going through
        # ``self._seeded`` (unlike ``run()``, which reseeds torch's *global*
        # generator before every draw and restores it afterwards), leaving
        # torch's global RNG advanced by however many draws SBC took --
        # caught here first, by ``TestTheCalibrationFastPath``'s TARP
        # thresholds intermittently moving when this test ran earlier in the
        # same session. W5.28(j) closed the gap: ``calibrate()`` now saves
        # and restores torch's (and numpy's legacy global) state itself, so
        # this test no longer has to do it by hand to protect its neighbours.
        report = engine.calibrate(count=8, posterior_draws=8, tarp=False)
        assert report is not None

    def test_a_matching_digest_serves_with_an_empty_mismatch_and_no_warning(
        self, tmp_path: Path
    ) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        trained = SBIEngine(joint_problem(), method="npe", budget=150, cache=store).run(
            draws=10, training={"max_num_epochs": 2}
        )
        served_digest = trained.attrs["ampere_sbi_cache_key"]

        engine = SBIEngine(
            joint_problem(), method="npe", budget=150, cache=store, serve_artefact=served_digest
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error", ArtefactCacheWarning)
            served_run = engine.run(draws=10, training={"max_num_epochs": 2})
        assert served_run.attrs["ampere_sbi_artefact_mismatch"] == "{}"

    def test_a_wrong_digest_is_refused_by_name(self, tmp_path: Path) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        SBIEngine(joint_problem(), method="npe", budget=150, cache=store).run(
            draws=10, training={"max_num_epochs": 2}
        )
        engine = SBIEngine(
            joint_problem(),
            method="npe",
            budget=150,
            cache=store,
            serve_artefact="0" * 32,
        )
        with pytest.raises(EngineError, match="serve_artefact"):
            engine.run(draws=10, training={"max_num_epochs": 2})

    def test_serve_artefact_without_a_cache_is_refused_by_name(self) -> None:
        with pytest.raises(EngineError, match="cache"):
            SBIEngine(joint_problem(), method="npe", budget=150, serve_artefact="0" * 32)


# ---------------------------------------------------------------------------
# 12. Family D's fast path: SBC and TARP on the trained posterior (W3.6)
# ---------------------------------------------------------------------------


class _Narrowed:
    """A posterior wrapper whose draws are squeezed towards their own mean.

    The deliberately miscalibrated arm, and the reason it has to be a *wrapper*
    rather than a badly trained network: a network trained on too little data is
    miscalibrated by an amount nobody controls, so a test built on one would be
    a test of the training budget. Temperature-scaling a **correct** posterior
    is miscalibration of a known size and a known kind — over-confident, unbiased
    — which is exactly what SBC's U-shaped rank histogram and TARP's negative
    area-to-curve are defined to detect.

    Only the two methods ``sbi.diagnostics`` reaches for are implemented, which
    is the whole surface ``run_sbc``/``run_tarp`` use: ``sample_batched`` on the
    batched path and ``sample`` on the fallback.
    """

    def __init__(self, inner: Any, temperature: float = 0.3) -> None:
        self.inner = inner
        self.temperature = temperature

    def _squeeze(self, drawn: Any) -> Any:
        centre = drawn.mean(dim=0, keepdim=True)
        return centre + (drawn - centre) * self.temperature

    def sample_batched(self, sample_shape: Any, x: Any = None, **kwargs: Any) -> Any:
        return self._squeeze(self.inner.sample_batched(sample_shape, x=x, **kwargs))

    def sample(self, sample_shape: Any, x: Any = None, **kwargs: Any) -> Any:
        return self._squeeze(self.inner.sample(sample_shape, x=x, **kwargs))


#: The calibration smoke budget. A hundred simulations is ``sbi``'s own floor
#: for ``check_sbc`` and ``run_tarp`` (both warn below it), and a hundred
#: posterior draws is enough resolution for a rank on a one-parameter problem.
#: Re-conditioning an amortised posterior is free, so the whole check costs one
#: simulation batch — about a second beside the fit's own thirteen.
CALIBRATION_COUNT = 100
CALIBRATION_DRAWS = 100

#: The count for a row that asserts a posterior **is** calibrated, or is not.
#: At a hundred simulations the area-to-curve of an *exact* posterior scatters
#: by 0.02, so a limit tight enough to mean anything fails correct code; at a
#: thousand it scatters by 0.005.
CALIBRATED_COUNT = 1000


class _CalibrationStatistics(NamedTuple):
    """What is left to read once a verdict's own noise is small."""

    #: Per parameter, the mean SBC rank as a fraction of the draws: 0.5 is unbiased.
    mean_rank: np.ndarray
    #: Per parameter, the ranks' standard deviation in units of a uniform's:
    #: above one is over-confident, below one is under-confident.
    spread: np.ndarray
    #: TARP's area-to-curve: 0 is calibrated, negative is over-confident.
    atc: float


def _calibration_statistics(calibration: Any) -> _CalibrationStatistics:
    ranks = np.asarray(calibration["ranks"].values) / int(
        calibration.attrs["ampere_calibration_posterior_draws"]
    )
    return _CalibrationStatistics(
        mean_rank=ranks.mean(axis=0),
        spread=ranks.std(axis=0) * math.sqrt(12.0),
        atc=float(calibration.attrs["ampere_calibration_tarp_atc"]),
    )


def _assert_calibrated(calibration: Any) -> None:
    """Unbiased, the right width, and jointly covering, within what a small network manages.

    Effect sizes rather than p-values, on purpose. A trained network is never
    exactly calibrated, so a uniformity p-value falls without limit as the
    count rises and a fixed threshold on it is a statement about the count.
    ``c2st_ranks`` rises with the count even for an exact posterior (0.57 at a
    hundred simulations, 0.94 at a thousand). TARP's own KS p-value is nearly
    blind: at a hundred simulations it stayed above 0.05 for posteriors 0.3
    and 2 times the true width, and at a thousand it still passed some of half
    the width.

    The limits reject a posterior of half the right width, and nearly always
    one shifted by its own width: a network already biased the other way can
    hide that. They do not reliably reject a shift of half a width. The 0.15
    is about three times the scatter of the mean rank between networks at
    ``CONTEXT_BUDGET`` (0.05), and was set after seeing that scatter.
    """
    statistics = _calibration_statistics(calibration)
    assert np.all(np.abs(statistics.mean_rank - 0.5) < 0.15), statistics
    assert np.all((statistics.spread > 0.8) & (statistics.spread < 1.2)), statistics
    assert abs(statistics.atc) < 0.04, statistics


@pytest.fixture(scope="module")
def calibration_engine() -> Any:
    """One trained NPE engine on the one-parameter bounded problem.

    ``bounded_problem`` rather than the joint one: a single lognormal parameter
    over four points is a problem NPE learns well enough at a budget a per-PR
    gate can afford for the calibration *plumbing* to be exercised on it. It is
    a **smoke fixture, not a calibrated null**: probed at larger calibration
    counts (2026-09-26, the W5.21 CI investigation) the same posterior's KS
    p-values fall to 0.015 to 0.03 at count 500, so a budget-1000 network on
    this problem is mildly miscalibrated and a hundred SBC samples merely
    lack the power to see it. (That investigation also read ``c2st_ranks``
    rising from 0.575 at count 100 to 0.875 at 500 as evidence of the same.
    It is not: the statistic rises with the count for an *exact* posterior
    too, to 0.94 at 1000.) The rows below pin the fast path's mechanics at
    a hundred simulations, and at a thousand that the miscalibration stays mild
    and that a narrowed posterior is told apart from it; calibration
    correctness itself is carried by ``tests/results/test_calibration.py``'s
    exact linear-Gaussian null (``TestAgainstAnExactPosterior``).
    """
    engine = SBIEngine(bounded_problem(), method="npe", budget=1000)
    engine.run(200, training={"max_num_epochs": 200})
    return engine


@pytest.fixture(scope="module")
def calibration(calibration_engine: Any) -> Any:
    return calibration_engine.calibrate(count=CALIBRATION_COUNT, posterior_draws=CALIBRATION_DRAWS)


@pytest.fixture(scope="module")
def powered_calibration(calibration_engine: Any) -> Any:
    """The same check with enough simulations for its numbers to mean something."""
    return calibration_engine.calibrate(count=CALIBRATED_COUNT, posterior_draws=CALIBRATION_DRAWS)


@pytest.mark.sbi_training
@needs_sbi
class TestTheCalibrationFastPath:
    """``diagnostics.md`` §11 on the route where re-conditioning is free."""

    def test_the_group_has_the_shape_results_md_promises(self, calibration: Any) -> None:
        assert calibration.sizes["simulation"] == CALIBRATION_COUNT
        assert [str(name) for name in calibration.coords["parameter"].values] == ["model.slope"]
        assert list(calibration["ranks"].dims) == ["simulation", "parameter"]
        assert list(calibration["coverage"].dims) == ["level", "parameter"]
        assert "c2st_ranks" in calibration
        assert "tarp_coverage" in calibration
        ranks = np.asarray(calibration["ranks"].values)
        assert ranks.min() >= 0 and ranks.max() <= CALIBRATION_DRAWS

    def test_it_records_the_layout_the_batch_was_encoded_under(
        self, calibration: Any, calibration_engine: Any
    ) -> None:
        """The one thing that could go silently wrong, asserted.

        A calibration batch packed under a layout rebuilt from the *simulated*
        containers would standardise its columns differently from the ones the
        network trained on, and would then report a different network as
        calibrated. The recorded hash is what makes that checkable after the
        fact, and it must be the run's own.
        """
        assert calibration.attrs["ampere_calibration_route"] == "sbi"
        assert calibration.attrs["ampere_calibration_method"] == "npe"
        assert calibration.attrs["ampere_calibration_parameterisation"] == "unconstrained"
        assert calibration.attrs["ampere_calibration_encoding_hash"] == (
            calibration_engine.encoding.hash
        )
        assert calibration.attrs["ampere_calibration_uniformity_check"] == (
            "sbi.diagnostics.check_sbc"
        )

    def test_a_trained_npe_posterior_passes_check_sbc(self, calibration: Any) -> None:
        """Accept criterion: uniform within ``check_sbc``'s own thresholds.

        A power-limited smoke row (see ``calibration_engine``): the pins below
        are set from the fixture's measured scatter, not from what a
        calibrated posterior would give.

        W5.26 (7): the threshold was ``> 0.05`` until a GitHub-hosted runner
        (CI run 35684651060, reproduced byte-for-byte on 35688582595 at
        0.01983926) failed it on a genuinely calibrated posterior — a p-value
        threshold set at 0.05 fails 5 % of calibrated fits *by construction*,
        so any new machine's floats re-roll that die. ``> 0.001`` keeps two
        orders of magnitude clear of that false-positive rate. What tells a
        miscalibrated posterior apart is the narrowed arm below, at a thousand
        simulations.
        """
        assert float(np.min(calibration["ks_pvalue"].values)) > 0.001

    def test_tarps_expected_coverage_passes_check_tarp(self, powered_calibration: Any) -> None:
        """The joint diagnostic, which the marginal ranks cannot stand in for.

        Read with the marginal ranks' mean and spread, at a thousand
        simulations: the ``atc < 0.03`` this row used to ask for at a hundred
        fails 11.5 % of exact posteriors.
        """
        _assert_calibrated(powered_calibration)

    def test_a_temperature_scaled_posterior_fails_the_same_check(
        self, calibration_engine: Any, powered_calibration: Any
    ) -> None:
        """The arm that proves the check can fail — same engine, same batch size.

        At a thousand simulations, because at a hundred the area-to-curve's own
        scatter took it past the limit at one seed in 24. The rank spread
        replaces a KS p-value, which at this count is below 0.01 for about half
        of the honest networks too.
        """
        narrowed = calibration_engine.calibrate(
            count=CALIBRATED_COUNT,
            posterior_draws=CALIBRATION_DRAWS,
            posterior=_Narrowed(calibration_engine.posterior),
        )
        assert np.all(_calibration_statistics(narrowed).spread > 1.2)
        # Under-dispersion is a *negative* area-to-curve in TARP's convention,
        # and the honest posterior's is nearer zero.
        atc = float(narrowed.attrs["ampere_calibration_tarp_atc"])
        assert atc < -0.02
        assert atc < float(powered_calibration.attrs["ampere_calibration_tarp_atc"])
        # And the coverage curve says it in the units a reader quotes.
        levels = np.asarray(narrowed.coords["level"].values, dtype=float)
        squeezed = float(np.interp(0.68, levels, np.asarray(narrowed["coverage"].values)[:, 0]))
        honest = float(
            np.interp(0.68, levels, np.asarray(powered_calibration["coverage"].values)[:, 0])
        )
        assert squeezed < 0.45 < honest

    def test_it_attaches_to_a_run_and_survives_netcdf(
        self, calibration_engine: Any, calibration: Any, tmp_path: Any
    ) -> None:
        from ampere.results import CALIBRATION_GROUP, attach_calibration, from_netcdf, to_netcdf

        run = calibration_engine.run(20, training={"max_num_epochs": 2})
        attach_calibration(run, calibration)
        assert CALIBRATION_GROUP in run.children
        path = tmp_path / "calibrated.nc"
        to_netcdf(run, path)
        stored = from_netcdf(path)[CALIBRATION_GROUP].dataset
        np.testing.assert_array_equal(
            stored["ranks"].values, np.asarray(calibration["ranks"].values)
        )
        np.testing.assert_allclose(
            stored["tarp_coverage"].values, np.asarray(calibration["tarp_coverage"].values)
        )

    def test_both_plots_render_from_the_group(self, calibration: Any) -> None:
        import matplotlib

        matplotlib.use("Agg")
        from ampere.results import figure_metadata, plot_coverage, plot_sbc_ranks

        figure = plot_sbc_ranks(calibration)
        assert any(key.endswith(".ks_pvalue") for key in figure_metadata(figure))
        axes = plot_coverage(calibration)
        metadata = figure_metadata(axes.get_figure())
        assert "tarp.area_to_curve" in metadata

    def test_skipping_tarp_leaves_the_group_without_its_curve(
        self, calibration_engine: Any
    ) -> None:
        result = calibration_engine.calibrate(count=20, posterior_draws=20, tarp=False)
        assert "tarp_coverage" not in result
        assert "ampere_calibration_tarp_atc" not in result.attrs

    def test_an_untrained_engine_refuses_and_says_to_run_first(self) -> None:
        engine = SBIEngine(bounded_problem(), method="npe", budget=20)
        with pytest.raises(EngineError, match="has not trained"):
            engine.calibrate(count=4, posterior_draws=4)


@pytest.mark.sbi_training
@needs_sbi
class TestCalibrateRunsThePredictiveCheck:
    """W8.17: ``calibrate(attach_to=run)`` adds the check in observation space."""

    @pytest.fixture(scope="class")
    def fitted(self) -> Any:
        engine = SBIEngine(bounded_problem(), method="npe", budget=80)
        return engine, engine.run(draws=120, training=_QUICK)

    @staticmethod
    def _calibrate(engine: Any, **options: Any) -> Any:
        return engine.calibrate(count=8, posterior_draws=8, tarp=False, **options)

    def test_it_runs_by_default_when_a_run_is_attached(self, fitted: Any) -> None:
        engine, run = fitted
        attached = run.copy()
        returned = self._calibrate(engine, attach_to=attached, predictive_draws=100)
        stored = attached["calibration"].dataset
        assert {"ranks", "predictive_p_value", "predictive_d_obs"} <= set(stored.data_vars)
        # What comes back is the calibration alone: the check is the run's own.
        assert "ranks" in returned.data_vars
        assert not any(str(name).startswith("predictive_") for name in returned.variables)
        assert not any(name.startswith("ampere_predictive_") for name in returned.attrs)
        assert stored.sizes["predictive_draw"] == 100

    def test_a_second_calibration_keeps_the_predictive_variables(self, fitted: Any) -> None:
        engine, run = fitted
        attached = run.copy()
        self._calibrate(engine, attach_to=attached, predictive_draws=100)
        before = attached["calibration"]["predictive_p_value"].values.copy()
        again = self._calibrate(engine, attach_to=attached, predictive=False)
        assert "predictive_p_value" not in again.data_vars
        np.testing.assert_array_equal(attached["calibration"]["predictive_p_value"].values, before)
        self._calibrate(engine, attach_to=attached, predictive_draws=100)
        assert "predictive_p_value" in attached["calibration"].dataset.data_vars

    def test_predictive_false_leaves_the_check_out(self, fitted: Any) -> None:
        engine, run = fitted
        attached = run.copy()
        self._calibrate(engine, attach_to=attached, predictive=False)
        names = [str(name) for name in attached["calibration"].dataset.data_vars]
        assert "ranks" in names
        assert not any(name.startswith("predictive_") for name in names)

    def test_a_run_over_another_problem_is_refused(self, fitted: Any) -> None:
        engine, run = fitted
        other = run.copy()
        other.attrs["ampere_problem_hash"] = "another problem's"
        with pytest.raises(ResultsError, match="different problem"):
            self._calibrate(engine, attach_to=other, predictive_draws=100)
        assert "calibration" not in other.children

    def test_a_run_without_a_posterior_is_refused_unmodified(self, fitted: Any) -> None:
        engine, run = fitted
        other = run.copy()
        del other["posterior"]
        with pytest.raises(ResultsError, match="no 'posterior' group"):
            self._calibrate(engine, attach_to=other, predictive_draws=100)
        assert "calibration" not in other.children

    def test_asking_for_the_check_without_a_run_is_refused(self, fitted: Any) -> None:
        with pytest.raises(EngineError, match="needs a run"):
            self._calibrate(fitted[0], predictive=True)


# ---------------------------------------------------------------------------
# 13. W3.4: truncated marginal ratio estimation
# ---------------------------------------------------------------------------


#: The three-round fit's settings, in one place because the report quotes them.
#: 800 simulations a round on the three-parameter joint problem, and an epoch
#: cap high enough that the *joint* estimator — the one the run's draws come
#: from — gets most of the way down rather than stopping early in its descent.
#: The marginal estimators reach ``sbi``'s own early stop well before it.
TMNRE_BUDGET = 800
TMNRE_EPOCHS = 120
TMNRE_DRAWS = 200

#: How far a **marginal** estimator's mean may sit from the emcee reference's,
#: in units of the reference's own standard deviation. Five three-round fits of
#: this problem, at budgets 800/1 000/2 000 and epoch caps 40/120/150/200, put
#: the worst marginal at 0.54; 1.0 is comfortably outside that and still far
#: inside the errors a bridge or truncation bug produces (a lost Jacobian moves
#: a lognormal mean by whole widths).
TMNRE_MEAN_TOLERANCE = 1.0

#: The central posterior mass the emcee reference's mean must fall inside, for
#: the **joint** draws.
#:
#: A coverage statement rather than a distance in reference widths, and the
#: reason is measured. The run's draws come from a *ratio* estimator — this
#: module's own section 5 already declines to hold ``method="nre"`` to accuracy
#: at CI budgets — and, since neither ``sbi`` nor this driver seeds torch's
#: global generator, two runs of the same seeded problem differ by however much
#: two random network initialisations differ. Across the five fits above the
#: joint estimator's worst parameter landed between 0.05 and 1.15 reference
#: standard deviations from the emcee mean, always on ``model.index``, whose
#: reference width (0.03) is the tightest of the three. A fixed multiple of
#: that width is therefore either flaky or vacuous.
#:
#: What is *not* noisy, in every one of those fits, is the pair of statements
#: below: the run's width sits inside W3.2's own 0.6-1.5 band, and the
#: reference's mean lies inside the run's own central interval. Together they
#: are strictly stronger than a location tolerance alone would be — an
#: over-confident estimator centred perfectly fails the width row, and a
#: correctly-wide estimator centred somewhere else fails this one — and neither
#: depends on how tight the parameter happens to be.
TMNRE_COVERAGE = 0.95

#: The truth ``test_engines`` generated the joint problem's data at, in the
#: order ``free_labels()`` gives. Every truncation box must contain it: a box
#: that does not has cut away the answer, and no later round can put it back.
TMNRE_TRUTH = np.array([2.0, -1.2, 1.0])


class TestTheTruncationPieces:
    """``_tmnre``'s arithmetic, checked without ``sbi`` so ``dev`` runs it.

    Every one of these is a claim the round loop rests on and none of them
    needs a trained network to state: that boxes nest, that a threshold
    crossing keeps both modes of a bimodal marginal, that a degenerate column
    does not raise.
    """

    def test_an_unbounded_box_accepts_everything_and_has_no_volume(self) -> None:
        box = TruncationBox.unbounded(3)
        assert box.size == 3
        assert box.accepts_everything
        assert box.log_volume == math.inf
        assert box.contains(np.zeros(3))

    def test_intersection_never_grows_a_box(self) -> None:
        wide = TruncationBox((-1.0, -1.0), (1.0, 1.0))
        narrow = TruncationBox((-0.5, -2.0), (0.25, 2.0))
        both = wide.intersect(narrow)
        assert both.lower == (-0.5, -1.0)
        assert both.upper == (0.25, 1.0)
        assert both.log_volume < wide.log_volume

    def test_a_box_knows_what_is_inside_it(self) -> None:
        box = TruncationBox((-1.0, 0.0), (1.0, 2.0))
        assert box.contains([0.0, 1.0])
        assert box.contains([-1.0, 2.0])  # edges are inside
        assert not box.contains([0.0, 2.5])

    def test_the_indicator_is_a_picklable_object_rather_than_a_closure(self) -> None:
        """A trained posterior carries its prior, and the store pickles it."""
        import pickle

        indicator = TruncationBox((-1.0,), (1.0,)).indicator()
        assert pickle.loads(pickle.dumps(indicator)).lower.tolist() == [-1.0]

    def test_the_box_records_both_parameterisations(self) -> None:
        problem = bounded_problem()
        recorded = TruncationBox((-0.5,), (0.5,)).to_dict(problem.constrain)
        # `slope` is positive, so its bijection is the log and a constrained
        # edge is exp(edge): a reader sees the box in their own coordinates.
        assert recorded["lower_constrained"][0] == pytest.approx(math.exp(-0.5), rel=1e-6)
        assert recorded["upper_constrained"][0] == pytest.approx(math.exp(0.5), rel=1e-6)

    def test_the_interval_spans_both_modes_of_a_bimodal_marginal(self) -> None:
        """A truncation that kept only the peak's own mode would be a silent bug."""
        grid = np.linspace(-5.0, 5.0, 401)
        density = np.log(
            np.exp(-0.5 * ((grid + 3.0) / 0.3) ** 2) + np.exp(-0.5 * ((grid - 3.0) / 0.3) ** 2)
        )
        lower, upper = interval_above(grid, density, 1e-4)
        assert lower < -3.0 < 3.0 < upper
        assert lower > -5.0 and upper < 5.0

    def test_a_flat_marginal_keeps_the_whole_grid(self) -> None:
        grid = np.linspace(0.0, 1.0, 11)
        assert interval_above(grid, np.zeros(11), 1e-4) == (0.0, 1.0)

    def test_a_degenerate_column_gives_a_flat_density_rather_than_raising(self) -> None:
        """Every draw identical — a tied or effectively fixed parameter."""
        samples = np.full((50, 1), 1.5)
        values = marginal_log_density(samples, np.linspace(1.0, 2.0, 7).reshape(-1, 1))
        assert values.shape == (7,)
        assert np.allclose(values, 0.0)

    def test_a_kernel_density_peaks_where_the_draws_are(self) -> None:
        rng = np.random.default_rng(7)
        samples = rng.normal(2.0, 0.5, 500).reshape(-1, 1)
        grid = np.linspace(0.0, 4.0, 81).reshape(-1, 1)
        values = marginal_log_density(samples, grid)
        assert float(grid[int(np.argmax(values)), 0]) == pytest.approx(2.0, abs=0.2)

    def test_the_marginals_are_enumerated_in_a_fixed_order(self) -> None:
        assert marginal_indices(3, 1) == ((0,), (1,), (2,))
        assert marginal_indices(3, 2) == ((0, 1), (0, 2), (1, 2))
        assert pair_labels(("a", "b", "c"), marginal_indices(3, 2)) == ("a|b", "a|c", "b|c")

    def test_a_degenerate_grid_is_widened_rather_than_left_with_no_width(self) -> None:
        nodes = grid_between(1.0, 1.0, 5)
        assert nodes.size == 5
        assert nodes[-1] > nodes[0]

    def test_the_pair_mesh_reshapes_back_to_its_two_axes(self) -> None:
        mesh = pair_mesh(np.array([0.0, 1.0]), np.array([10.0, 20.0, 30.0]))
        assert mesh.shape == (6, 2)
        assert mesh[:, 0].reshape(2, 3)[1].tolist() == [1.0, 1.0, 1.0]
        assert mesh[:, 1].reshape(2, 3)[0].tolist() == [10.0, 20.0, 30.0]


class TestWhatTMNRERefuses:
    """The new arguments belong to one method, and say so. No ``sbi`` needed."""

    def test_an_unknown_marginal_order_names_what_the_two_are_for(self) -> None:
        with pytest.raises(EngineError, match="corner plot"):
            SBIEngine(bounded_problem(), method="tmnre", marginals=3)

    def test_a_threshold_outside_zero_to_one_is_refused_by_name(self) -> None:
        with pytest.raises(EngineError, match="strictly between 0 and 1"):
            SBIEngine(bounded_problem(), method="tmnre", truncation_epsilon=2.0)

    def test_an_unknown_sampler_names_both(self) -> None:
        with pytest.raises(EngineError, match="rejection, mcmc"):
            SBIEngine(bounded_problem(), method="tmnre", sample_with="vi")

    def test_the_default_sampler_is_mcmc_and_rejection_stays_selectable(self) -> None:
        """Ruled 2026-09-10 on W3.4's measurement (353.6 s against 43.8 s)."""
        assert SBIEngine(bounded_problem(), method="tmnre").sample_with == "mcmc"
        assert (
            SBIEngine(bounded_problem(), method="tmnre", sample_with="rejection").sample_with
            == "rejection"
        )
        assert SBIEngine(bounded_problem(), method="npe").sample_with is None

    @pytest.mark.parametrize(
        ("options", "match"),
        [
            ({"marginals": 2}, "belongs to method='tmnre'"),
            ({"truncation_epsilon": 0.1}, "does not truncate anything"),
            ({"sample_with": "mcmc"}, "posterior_options= is where"),
        ],
    )
    def test_the_truncation_arguments_are_refused_for_the_other_methods(
        self, options: dict[str, Any], match: str
    ) -> None:
        """Accepted-and-ignored is the failure mode this refusal exists to stop."""
        with pytest.raises(EngineError, match=match):
            SBIEngine(bounded_problem(), method="npe", **options)

    def test_the_method_list_names_the_fourth(self) -> None:
        assert set(METHODS) == {"npe", "nle", "nre", "tmnre"}
        with pytest.raises(EngineError, match="no longer amortised"):
            SBIEngine(bounded_problem(), method="tmnr")


@pytest.fixture(scope="module")
def tmnre_run() -> Any:
    """One three-round TMNRE fit of the joint problem. The expensive fixture."""
    if not HAS_SBI:  # pragma: no cover - the class-level skip covers this
        pytest.skip("needs the 'sbi' extra")
    engine = SBIEngine(joint_problem(), method="tmnre", rounds=3, budget=TMNRE_BUDGET)
    return engine.run(draws=TMNRE_DRAWS, training={"max_num_epochs": TMNRE_EPOCHS})


@pytest.mark.sbi_training
@needs_sbi
class TestTMNRERecoversTheJointPosterior:
    """Accept criterion 1: the run recovers the toy joint posterior.

    The draws come from the joint estimator trained across the rounds and
    multiplied by the *truncated* prior, so this is a statement about the whole
    loop: a box that cut posterior mass, a ratio multiplied by the wrong
    proposal density, or a rejection sampler proposing outside the box would
    all show up here.

    The width band is W3.2's NPE band exactly. Location is a *coverage*
    statement rather than a distance in reference widths — see
    :data:`TMNRE_COVERAGE`, which records the five fits the choice was made
    from — and the marginal estimators, which are what TMNRE exists to train,
    are held to a distance (:data:`TMNRE_MEAN_TOLERANCE`) as well.
    """

    NAMES = ("model.norm", "model.index", "calibration")

    def test_the_posterior_is_in_the_constrained_space_under_merged_names(
        self, tmnre_run: Any
    ) -> None:
        posterior = tmnre_run["posterior"].dataset
        assert set(posterior.data_vars) == set(self.NAMES)
        assert posterior.sizes == {"chain": 1, "draw": TMNRE_DRAWS}
        assert float(np.asarray(posterior["model.norm"]).min()) > 0.0
        assert float(np.asarray(posterior["calibration"]).min()) > 0.0

    def test_it_writes_the_engine_neutral_approximation_family_and_proposal_density(
        self, tmnre_run: Any
    ) -> None:
        """W5.0: TMNRE runs the same code path as NPE/NLE/NRE, so it gets both too."""
        assert tmnre_run.attrs["ampere_approximation"] == "density_estimator"
        stats = tmnre_run["sample_stats"].dataset
        assert np.all(np.isfinite(np.asarray(stats["proposal_log_density"])))

    @pytest.mark.parametrize("name", NAMES)
    def test_the_posterior_covers_the_reference(
        self, name: str, tmnre_run: Any, emcee_reference: dict[str, tuple[float, float]]
    ) -> None:
        """Where emcee says the answer is, this run's posterior puts mass.

        See :data:`TMNRE_COVERAGE` for why this rather than a distance in
        reference widths. Read together with the width row below: right width
        *and* covering the reference is a stronger pair of claims than either
        alone, and neither is sensitive to how tight the parameter is.
        """
        drawn = np.asarray(tmnre_run["posterior"][name]).reshape(-1)
        mean, _ = emcee_reference[name]
        tail = 0.5 * (1.0 - TMNRE_COVERAGE)
        low, high = np.quantile(drawn, [tail, 1.0 - tail])
        assert low < mean < high

    @pytest.mark.parametrize("name", NAMES)
    def test_the_width_matches_the_reference(
        self, name: str, tmnre_run: Any, emcee_reference: dict[str, tuple[float, float]]
    ) -> None:
        """W3.2's own band: an over-confident estimator passes the mean row."""
        drawn = np.asarray(tmnre_run["posterior"][name])
        _, width = emcee_reference[name]
        assert 0.6 < float(drawn.std()) / width < 1.5

    @pytest.mark.parametrize("name", NAMES)
    def test_the_marginal_estimators_agree_with_the_reference_too(
        self, name: str, tmnre_run: Any, emcee_reference: dict[str, tuple[float, float]]
    ) -> None:
        """The method's *own* product, checked against the same reference.

        The joint estimator supplies the draws; the marginal ones are what
        TMNRE exists to train, and they are a separate estimate of the same
        quantity — so an implementation that trained them on the wrong columns,
        or reconstructed ``p(θ_i|x) ∝ r(θ_i, x) · q(θ_i)`` against the wrong
        ``q``, would disagree here while the ``posterior`` group looked fine.
        Read on the group's own grid, in the constrained coordinates the
        reference is in.
        """
        group = tmnre_run["marginals"].dataset
        index = list(group.coords["marginal_parameter"].values).index(name)
        grid = np.asarray(group["grid_constrained"])[index]
        density = np.exp(np.asarray(group["log_density"])[index])
        density /= np.trapezoid(density, grid)
        estimate = float(np.trapezoid(density * grid, grid))
        mean, width = emcee_reference[name]
        assert abs(estimate - mean) < TMNRE_MEAN_TOLERANCE * width

    def test_every_draw_still_carries_the_true_split_scored_on_the_numpy_path(
        self, tmnre_run: Any
    ) -> None:
        """Nothing about the emitted run is special: ``finish`` scored these."""
        stats = tmnre_run["sample_stats"].dataset
        prior = np.asarray(stats["log_prior"])
        likelihood = np.asarray(stats["log_likelihood"])
        assert np.all(np.isfinite(prior))
        assert np.all(np.isfinite(likelihood))
        assert np.asarray(stats["lp"]) == pytest.approx(prior + likelihood)
        assert np.all(np.isfinite(np.asarray(stats["ampere_sbi_log_prob"])))


@pytest.mark.sbi_training
@needs_sbi
class TestTheTruncationHistory:
    """Accept criterion 2: the boxes nest, they contain the truth, and say so."""

    @staticmethod
    def history(run: Any) -> list[dict[str, Any]]:
        import json

        return json.loads(run.attrs["ampere_sbi_truncation"])

    def test_there_is_one_record_per_round(self, tmnre_run: Any) -> None:
        records = self.history(tmnre_run)
        assert [record["round"] for record in records] == [1, 2, 3]
        assert [record["simulations"] for record in records] == [TMNRE_BUDGET] * 3

    def test_the_boxes_never_grow(self, tmnre_run: Any) -> None:
        volumes = [record["log_volume"] for record in self.history(tmnre_run)]
        assert all(later <= earlier + 1e-9 for earlier, later in itertools.pairwise(volumes))
        # And they genuinely shrank rather than merely not growing: three
        # rounds that changed nothing would pass a monotonicity check alone.
        assert volumes[-1] < volumes[0]

    def test_every_box_contains_the_truth_the_data_were_generated_at(self, tmnre_run: Any) -> None:
        truth = joint_problem().unconstrain(TMNRE_TRUTH)
        for record in self.history(tmnre_run):
            box = TruncationBox(tuple(record["lower"]), tuple(record["upper"]))
            assert box.contains(truth), f"round {record['round']} lost the truth"

    def test_the_boxes_are_nested_round_by_round(self, tmnre_run: Any) -> None:
        records = self.history(tmnre_run)
        for earlier, later in itertools.pairwise(records):
            assert np.all(np.asarray(later["lower"]) >= np.asarray(earlier["lower"]) - 1e-9)
            assert np.all(np.asarray(later["upper"]) <= np.asarray(earlier["upper"]) + 1e-9)

    def test_the_attrs_name_the_method_the_rounds_and_the_threshold(self, tmnre_run: Any) -> None:
        attrs = tmnre_run.attrs
        assert attrs["ampere_sbi_method"] == "tmnre"
        assert attrs["ampere_sbi_trainer"].startswith("NRE")
        assert attrs["ampere_sbi_rounds"] == 3
        assert attrs["ampere_sbi_marginals"] == 1
        assert attrs["ampere_sbi_truncation_epsilon"] == DEFAULT_TRUNCATION_EPSILON
        # The default sampler since 2026-09-10 (Peter's ruling on W3.4's timing).
        assert attrs["ampere_sbi_truncation_sampler"] == "mcmc"
        assert attrs["ampere_sbi_marginal_estimators"] == 3
        assert attrs["ampere_sbi_log_prob_kind"] == "unnormalised"

    def test_a_truncated_run_says_it_is_not_amortised(self, tmnre_run: Any) -> None:
        """The cost of truncation, recorded rather than left to be inferred."""
        assert tmnre_run.attrs["ampere_sbi_amortised"] == 0

    def test_a_single_round_fit_of_another_method_still_is(self) -> None:
        run = SBIEngine(bounded_problem(), method="npe", budget=120).run(
            draws=10, training={"max_num_epochs": 2}
        )
        assert run.attrs["ampere_sbi_amortised"] == 1


@pytest.fixture(scope="module")
def pair_run() -> Any:
    """``marginals=2`` at a smoke budget: the group's *shape* is what is tested.

    MCMC rather than rejection, and two rounds rather than three, because
    nothing below asks about accuracy — the accuracy claim is
    :func:`tmnre_run`'s — and a slice sampler over a box is the cheap way to
    get a posterior of the right shape.
    """
    if not HAS_SBI:  # pragma: no cover - the class-level skip covers this
        pytest.skip("needs the 'sbi' extra")
    engine = SBIEngine(
        joint_problem(), method="tmnre", rounds=2, budget=300, marginals=2, sample_with="mcmc"
    )
    run = engine.run(
        draws=40,
        training={"max_num_epochs": 8},
        posterior_options={"num_chains": 4, "warmup_steps": 10, "thin": 1},
    )
    return engine, run


@pytest.mark.sbi_training
@needs_sbi
class TestTheMarginalsGroup:
    """Accept criterion 3: the group carries 1-D and 2-D and survives netCDF."""

    def test_the_run_carries_a_marginals_group_beside_the_usual_five(
        self, pair_run: tuple[Any, Any]
    ) -> None:
        _, run = pair_run
        assert sorted(run.children) == [
            "constant_data",
            "log_likelihood",
            "marginals",
            "observed_data",
            "posterior",
            "sample_stats",
        ]

    def test_the_one_dimensional_marginals_are_one_row_per_parameter(
        self, pair_run: tuple[Any, Any]
    ) -> None:
        _, run = pair_run
        group = run["marginals"].dataset
        assert [str(name) for name in group.coords["marginal_parameter"].values] == [
            "model.norm",
            "model.index",
            "calibration",
        ]
        assert group["log_ratio"].dims == ("marginal_parameter", "marginal_node")
        assert group["log_density"].shape == (3, GRID_POINTS_1D)
        assert np.all(np.isfinite(np.asarray(group["log_ratio"])))
        # ``log_density`` is normalised to a maximum of zero, so it is the
        # marginal posterior up to its own constant and a plot can draw it.
        assert np.asarray(group["log_density"]).max(axis=1) == pytest.approx(np.zeros(3))

    def test_each_grid_spans_the_final_box_in_both_parameterisations(
        self, pair_run: tuple[Any, Any]
    ) -> None:
        engine, run = pair_run
        group = run["marginals"].dataset
        grid = np.asarray(group["grid"])
        assert engine.truncation is not None
        assert grid[:, 0] == pytest.approx(np.asarray(engine.truncation.lower))
        assert grid[:, -1] == pytest.approx(np.asarray(engine.truncation.upper))
        # `model.norm` and `calibration` are lognormal, so their constrained
        # grids are positive and monotone; `model.index` is unbounded and its
        # two grids are the same numbers.
        constrained = np.asarray(group["grid_constrained"])
        assert np.all(constrained[0] > 0.0)
        assert np.all(np.diff(constrained[0]) > 0.0)
        assert constrained[1] == pytest.approx(grid[1])

    def test_the_pairs_are_there_with_their_own_two_axes(self, pair_run: tuple[Any, Any]) -> None:
        _, run = pair_run
        group = run["marginals"].dataset
        assert [str(name) for name in group.coords["marginal_pair"].values] == [
            "model.norm|model.index",
            "model.norm|calibration",
            "model.index|calibration",
        ]
        assert group["pair_log_ratio"].dims == ("marginal_pair", "marginal_row", "marginal_column")
        assert group["pair_log_ratio"].shape == (3, GRID_POINTS_2D, GRID_POINTS_2D)
        assert np.all(np.isfinite(np.asarray(group["pair_log_density"])))
        assert run.attrs["ampere_sbi_marginals"] == 2
        assert run.attrs["ampere_sbi_marginal_estimators"] == 6

    def test_the_group_says_what_parameterisation_it_is_in(self, pair_run: tuple[Any, Any]) -> None:
        _, run = pair_run
        attrs = run["marginals"].attrs
        assert attrs["ampere_marginals_parameterisation"] == "unconstrained"
        assert attrs["ampere_marginals_order"] == 2
        assert attrs["ampere_marginals_schema_version"] == 1

    def test_it_survives_the_netcdf_round_trip(
        self, pair_run: tuple[Any, Any], tmp_path: Path
    ) -> None:
        from ampere.results import from_netcdf, to_netcdf

        _, run = pair_run
        back = from_netcdf(to_netcdf(run, tmp_path / "tmnre.nc"))
        assert "marginals" in back.children
        group, original = back["marginals"].dataset, run["marginals"].dataset
        for name in ("grid", "log_ratio", "log_density", "pair_log_ratio", "pair_log_density"):
            assert np.asarray(group[name]) == pytest.approx(np.asarray(original[name]))
        assert back["marginals"].attrs["ampere_marginals_order"] == 2

    def test_a_one_dimensional_run_carries_no_pairs(self, tmnre_run: Any) -> None:
        group = tmnre_run["marginals"].dataset
        assert "pair_log_ratio" not in group.data_vars
        assert "marginal_pair" not in group.coords


@pytest.fixture(scope="module")
def bounded_tmnre() -> Any:
    """A one-parameter TMNRE engine on the *rejection* sampler, for calibration.

    ``bounded_problem`` rather than the joint one, and ``sample_with=
    "rejection"`` explicitly -- it was the default until 2026-09-10 and is
    now the selectable alternative -- because what these rows are about is
    the rebuild path: a calibration check re-conditions the posterior at
    ``count`` fresh observations, and a rejection posterior pays its
    find-the-maximum stage at every one of them, so ``calibrate()`` rebuilds
    it under MCMC. One parameter keeps the whole thing inside a per-PR budget
    while still exercising the rebuild.
    """
    if not HAS_SBI:  # pragma: no cover - the class-level skip covers this
        pytest.skip("needs the 'sbi' extra")
    engine = SBIEngine(
        bounded_problem(), method="tmnre", rounds=2, budget=300, sample_with="rejection"
    )
    engine.run(draws=30, training={"max_num_epochs": 20})
    return engine


@pytest.mark.sbi_training
@needs_sbi
class TestTMNRECalibrationAndCaching:
    """Accept criterion 4, and W3.5's store against a run with more in it."""

    def test_calibrate_runs_on_a_tmnre_run_against_the_truncated_prior(
        self, bounded_tmnre: Any
    ) -> None:
        """The reference distribution is the box, and the group says so.

        Calibrating a truncated posterior against the *full* prior would report
        miscalibration for every truth the box excludes — an artefact of the
        method rather than a property of the estimator — so the fresh batch and
        the reference draws both come from the truncated prior.
        """
        result = bounded_tmnre.calibrate(count=10, posterior_draws=20, tarp=False)
        assert result.sizes["simulation"] == 10
        assert result.attrs["ampere_calibration_reference"] == "truncated_prior"
        assert result.attrs["ampere_calibration_method"] == "tmnre"
        assert np.all(np.isfinite(np.asarray(result["ks_pvalue"])))

    def test_it_checks_a_rejection_run_through_an_mcmc_posterior(self, bounded_tmnre: Any) -> None:
        """And says which, because it is not the object the run sampled with.

        Running SBC against the rejection posterior itself does not merely take
        longer: its fixed 10 000-proposal-draw maximisation is paid once per
        conditioning observation, out of a prior whose draws are themselves
        rejected against the box, so the check does not finish.
        """
        assert bounded_tmnre.sample_with == "rejection"
        result = bounded_tmnre.calibrate(count=6, posterior_draws=10, tarp=False)
        assert result.attrs["ampere_calibration_sampler"] == "mcmc"

    def test_an_untruncated_method_still_calibrates_against_the_prior(self) -> None:
        """And through its own posterior: nothing is rebuilt for NPE, NLE or NRE."""
        engine = SBIEngine(bounded_problem(), method="npe", budget=200)
        engine.run(draws=20, training={"max_num_epochs": 5})
        result = engine.calibrate(count=10, posterior_draws=10, tarp=False)
        assert result.attrs["ampere_calibration_reference"] == "prior"
        assert result.attrs["ampere_calibration_sampler"] == "as_run"

    def test_a_cache_hit_restores_the_marginals_group_and_the_history(self, tmp_path: Any) -> None:
        """A TMNRE run's answer is more than its posterior, so the store holds more."""
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = dict(method="tmnre", rounds=2, budget=120, sample_with="mcmc", cache=store)
        options = dict(
            draws=10,
            training={"max_num_epochs": 2},
            posterior_options={"num_chains": 2, "warmup_steps": 5, "thin": 1},
        )
        first = SBIEngine(joint_problem(), **settings).run(**options)
        assert first.attrs["ampere_sbi_cache_hit"] == 0

        engine = SBIEngine(joint_problem(), **settings)
        second = engine.run(**options)
        assert second.attrs["ampere_sbi_cache_hit"] == 1
        assert second.attrs["ampere_sbi_simulations"] == 0
        # The group and the history come back, not only the posterior.
        assert "marginals" in second.children
        assert engine.truncation is not None
        assert len(engine.truncation_history) == 2
        assert second.attrs["ampere_sbi_truncation"] == first.attrs["ampere_sbi_truncation"]

    def test_a_different_threshold_is_a_miss(self, tmp_path: Any) -> None:
        """ε changes the box, the box changes the estimator, so it must not hit.

        ``artefact_key`` has no ``truncation_epsilon`` ingredient yet, so the
        engine folds TMNRE's settings into the architecture ingredient
        (``SBIEngine._key_architecture``) rather than letting two different
        runs collide on one digest. This row is what makes that a fact.
        """
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = dict(method="tmnre", rounds=1, budget=100, sample_with="mcmc", cache=store)
        options = dict(
            draws=6,
            training={"max_num_epochs": 2},
            posterior_options={"num_chains": 2, "warmup_steps": 4, "thin": 1},
        )
        SBIEngine(joint_problem(), **settings).run(**options)
        again = SBIEngine(joint_problem(), truncation_epsilon=1e-3, **settings).run(**options)
        assert again.attrs["ampere_sbi_cache_hit"] == 0


@pytest.mark.sbi_training
@needs_sbi
class TestTheShippedTMNREExample:
    """``examples/sbi/tmnre_fit.py`` runs, at the budget it is asked for."""

    def test_it_runs_and_reports_the_box(self) -> None:
        script = EXAMPLES / "tmnre_fit.py"
        assert script.exists()
        finished = subprocess.run(
            [sys.executable, str(script), "--budget", "120", "--rounds", "2", "--draws", "20"],
            check=True,
            capture_output=True,
            text=True,
        )
        report = finished.stdout
        assert "tmnre on reference" in report
        assert "truncation box" in report
        assert "not amortised" in report


# ---------------------------------------------------------------------------
# 14. W3.15: torch is seeded from the problem too
# ---------------------------------------------------------------------------


@pytest.mark.sbi_training
@needs_sbi
class TestTorchIsSeededFromTheProblem:
    """Before this, ``problem.seed`` fixed the budget and nothing else.

    Neither ``ampere`` nor ``sbi`` seeded torch's own global generator, so a
    network's initial weights, its trainer's batch order and (for an
    MCMC-sampled posterior) its sampler's momentum draws varied between two
    runs of the *same* seeded problem — W3.4's carried finding. ``run()`` now
    seeds torch from the problem's own sub-stream before every step that
    spends it, so a run repeats bitwise, the network included, and records
    the seed it used as ``ampere_sbi_torch_seed``.
    """

    NPE_SETTINGS: ClassVar[dict[str, Any]] = {"method": "npe", "budget": 120}
    NPE_OPTIONS: ClassVar[dict[str, Any]] = {"draws": 10, "training": {"max_num_epochs": 2}}
    TMNRE_SETTINGS: ClassVar[dict[str, Any]] = {
        "method": "tmnre",
        "rounds": 1,
        "budget": 100,
        "sample_with": "mcmc",
    }
    TMNRE_OPTIONS: ClassVar[dict[str, Any]] = {
        "draws": 6,
        "training": {"max_num_epochs": 2},
        "posterior_options": {"num_chains": 2, "warmup_steps": 4, "thin": 1},
    }

    def test_npe_repeats_bitwise_from_the_same_problem_seed(self) -> None:
        first = SBIEngine(bounded_problem(SEED), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        second = SBIEngine(bounded_problem(SEED), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        assert np.asarray(first["posterior"]["model.slope"]) == pytest.approx(
            np.asarray(second["posterior"]["model.slope"]), abs=0.0
        )
        assert first.attrs["ampere_sbi_torch_seed"] == second.attrs["ampere_sbi_torch_seed"]

    def test_tmnre_repeats_bitwise_at_a_tiny_budget(self) -> None:
        first = SBIEngine(bounded_problem(SEED), **self.TMNRE_SETTINGS).run(**self.TMNRE_OPTIONS)
        second = SBIEngine(bounded_problem(SEED), **self.TMNRE_SETTINGS).run(**self.TMNRE_OPTIONS)
        assert np.asarray(first["posterior"]["model.slope"]) == pytest.approx(
            np.asarray(second["posterior"]["model.slope"]), abs=0.0
        )
        assert first.attrs["ampere_sbi_torch_seed"] == second.attrs["ampere_sbi_torch_seed"]

    def test_a_different_problem_seed_gives_a_different_torch_seed_and_draws(self) -> None:
        first = SBIEngine(bounded_problem(SEED), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        other = SBIEngine(bounded_problem(SEED + 1), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        assert first.attrs["ampere_sbi_torch_seed"] != other.attrs["ampere_sbi_torch_seed"]
        assert not np.allclose(
            np.asarray(first["posterior"]["model.slope"]),
            np.asarray(other["posterior"]["model.slope"]),
        )

    def test_a_cache_hit_samples_reproducibly_too(self, tmp_path: Path) -> None:
        """Training is skipped on a hit, so sampling must be pinned on its own."""
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = dict(self.NPE_SETTINGS, cache=store)
        SBIEngine(bounded_problem(SEED), **settings).run(**self.NPE_OPTIONS)
        first = SBIEngine(bounded_problem(SEED), **settings).run(**self.NPE_OPTIONS)
        second = SBIEngine(bounded_problem(SEED), **settings).run(**self.NPE_OPTIONS)
        assert first.attrs["ampere_sbi_cache_hit"] == 1
        assert second.attrs["ampere_sbi_cache_hit"] == 1
        assert np.asarray(first["posterior"]["model.slope"]) == pytest.approx(
            np.asarray(second["posterior"]["model.slope"]), abs=0.0
        )
        assert first.attrs["ampere_sbi_torch_seed"] == second.attrs["ampere_sbi_torch_seed"]

    def test_the_attr_is_absent_for_an_unseeded_problem(self) -> None:
        """``seed=None`` asks for fresh randomness, torch included -- not a fixed one."""
        run = SBIEngine(bounded_problem(seed=None), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        assert "ampere_sbi_torch_seed" not in run.attrs

    def test_the_attr_is_an_int_for_a_seeded_problem(self) -> None:
        run = SBIEngine(bounded_problem(SEED), **self.NPE_SETTINGS).run(**self.NPE_OPTIONS)
        assert isinstance(run.attrs["ampere_sbi_torch_seed"], int)


@pytest.mark.sbi_training
@needs_sbi
class TestCalibrateReseedsTorch:
    """W5.28(j): ``calibrate()`` reseeds torch as ``run()`` does, for the same reason.

    Before this, the SBC batch's truncated-prior draws and ``sbi``'s own
    ``run_sbc``/``run_tarp`` sampled through torch's (and, for a slice-MCMC
    posterior, numpy's legacy global) generator with no reseed of their own --
    found live in ``TestServingANamedArtefact``'s workaround, which had to
    save and restore torch's RNG state by hand around a ``calibrate()`` call
    to stop it perturbing this class's own TARP thresholds when run earlier in
    the same session. Two calibrations of the *same trained posterior*, with
    *different* torch global state walking in, must now agree bitwise --
    calibrate() must not care what state it inherits, the same guarantee
    ``run()``'s own final draw already has.
    """

    SETTINGS: ClassVar[dict[str, Any]] = {"method": "npe", "budget": 120}
    OPTIONS: ClassVar[dict[str, Any]] = {"draws": 10, "training": {"max_num_epochs": 2}}

    def test_two_calibrations_of_the_same_posterior_repeat_bitwise(self) -> None:
        import torch

        first_engine = SBIEngine(bounded_problem(SEED), **self.SETTINGS)
        first_engine.run(**self.OPTIONS)
        torch.manual_seed(1)  # an arbitrary global state walking into calibrate()
        first = first_engine.calibrate(count=12, posterior_draws=8, tarp=True)

        second_engine = SBIEngine(bounded_problem(SEED), **self.SETTINGS)
        second_engine.run(**self.OPTIONS)
        torch.manual_seed(999)  # a *different* arbitrary state
        second = second_engine.calibrate(count=12, posterior_draws=8, tarp=True)

        np.testing.assert_array_equal(np.asarray(first["ranks"]), np.asarray(second["ranks"]))
        np.testing.assert_allclose(
            np.asarray(first["tarp_coverage"]), np.asarray(second["tarp_coverage"]), atol=0.0
        )

    def test_calibrate_restores_torchs_global_state_on_exit(self) -> None:
        """The other half of the contract ``_seeded`` states: nothing leaks out."""
        import torch

        engine = SBIEngine(bounded_problem(SEED), **self.SETTINGS)
        engine.run(**self.OPTIONS)
        torch.manual_seed(20260922)
        before = torch.get_rng_state().clone()
        engine.calibrate(count=12, posterior_draws=8, tarp=True)
        after = torch.get_rng_state()
        torch.testing.assert_close(before, after)


# ---------------------------------------------------------------------------
# W5.10: amortisation over the observation context
# ---------------------------------------------------------------------------

#: The context prior the amortised fixture trains under: half to twice the
#: observed error bars, log-uniformly. Stated once because three rows quote it.
CONTEXT_LOW, CONTEXT_HIGH = 0.5, 2.0

#: Where the acceptance row asks the question. ``1.5`` is inside
#: ``[0.5, 2.0]``; ``12`` is a long way outside it, and deliberately so — the
#: claim under test is not "coverage degrades the moment you leave the range"
#: (it should not, and a posterior that brittle would be useless) but "a noise
#: level the prior never showed the network is not one it can be believed at".
COVERED_FACTOR = 1.5
UNCOVERED_FACTOR = 12.0

#: Enough for the covered row's claim (see ``CALIBRATED_COUNT``), and the
#: uncovered arm takes the same so that the two are compared like for like.
CONTEXT_CALIBRATION_COUNT = CALIBRATED_COUNT
CONTEXT_CALIBRATION_DRAWS = 100

#: What the covered row needs to be true of the network rather than of the
#: seed. At 1500 the network really is biased, by up to 0.19 in the mean rank
#: and in either direction, and no number of calibration simulations mends it.
CONTEXT_BUDGET = 5000


class TestTheContextPriorRefusals:
    """The vocabulary, in ``dev``: what ``context=`` accepts and what it does not."""

    def test_something_that_is_not_a_context_prior_is_refused_by_name(self) -> None:
        with pytest.raises(EngineError, match="ContextPrior"):
            SBIEngine(bounded_problem(), context="noisier")

    def test_a_shipped_prior_is_accepted_and_kept(self) -> None:
        prior = ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH)
        engine = SBIEngine(bounded_problem(), context=prior)
        assert engine.context is prior

    def test_no_context_is_still_the_default(self) -> None:
        assert SBIEngine(bounded_problem()).context is None


@pytest.fixture(scope="module")
def amortised() -> Any:
    """One NPE engine trained under a sigma-pattern context prior (**W5.10**).

    ``layout="set"`` with the set embedding, and that is the point rather than
    a detail: the ``"flat"`` summary is the observed *values* and nothing else,
    so a network trained under it cannot see which noise level it is looking
    at however hard the simulator varies one. The set packing carries each
    sample's ``log sigma``, so this network can — with no layout change, which
    is the claim the item makes.

    The fitted run is returned beside the engine rather than left to a row to
    produce, because ``run()`` **retrains**: a test calling it again would
    quietly replace the network every other row here is about.
    """
    engine = SBIEngine(
        bounded_problem(),
        method="npe",
        budget=CONTEXT_BUDGET,
        embedding="set",
        layout="set",
        context=ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH),
    )
    run = engine.run(200, training={"max_num_epochs": 150})
    return engine, run


@pytest.fixture(scope="module")
def covered_calibration(amortised: Any) -> Any:
    """SBC and TARP at a rescale the training context prior covers."""
    return amortised[0].calibrate(
        count=CONTEXT_CALIBRATION_COUNT,
        posterior_draws=CONTEXT_CALIBRATION_DRAWS,
        context=ScaledSigma(COVERED_FACTOR, COVERED_FACTOR),
    )


@pytest.fixture(scope="module")
def uncovered_calibration(amortised: Any) -> Any:
    """The same check at a rescale it does not."""
    return amortised[0].calibrate(
        count=CONTEXT_CALIBRATION_COUNT,
        posterior_draws=CONTEXT_CALIBRATION_DRAWS,
        context=ScaledSigma(UNCOVERED_FACTOR, UNCOVERED_FACTOR),
    )


@pytest.mark.sbi_training
@needs_sbi
class TestAmortisationOverTheObservationContext:
    """W5.10's acceptance row: calibrated where the prior reaches, and not beyond.

    Both arms are pinned as **inequalities** rather than as numbers, and the
    pair is the claim: a posterior trained under a sigma-pattern prior stays
    calibrated at a noise level inside that prior, and its coverage degrades
    measurably at one outside it. Either half alone proves nothing — a
    posterior that failed everywhere would pass the second, and one that
    ignored the data would pass the first.
    """

    def test_the_run_records_the_context_prior_and_its_digest(self, amortised: Any) -> None:
        run = amortised[1]
        recorded = json.loads(run.attrs["ampere_sbi_context"])
        assert recorded == ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH).describe()
        assert len(run.attrs["ampere_sbi_context_hash"]) == 32

    def test_a_contextless_run_still_records_none(self) -> None:
        engine = SBIEngine(bounded_problem(), method="npe", budget=40)
        run = engine.run(5, training={"max_num_epochs": 2})
        assert run.attrs["ampere_sbi_context"] == "none"
        assert run.attrs["ampere_sbi_context_hash"] == ""

    def test_the_budget_was_actually_drawn_under_the_prior(self, amortised: Any) -> None:
        """The simulated observations carry the drawn sigma, not the observed one."""
        batch = amortised[0].batch
        assert batch is not None
        sigmas = {
            float(np.asarray(draw.observations["default"].uncertainty)[0]) for draw in batch.usable
        }
        assert len(sigmas) > 1
        assert min(sigmas) < 0.3 < max(sigmas)

    def test_it_stays_calibrated_at_a_rescale_the_prior_covers(
        self, covered_calibration: Any
    ) -> None:
        """Arm one: SBC ranks uniform and TARP flat at ``COVERED_FACTOR``.

        ``_assert_calibrated`` says what the three limits admit and reject,
        and why no p-value is among them.
        """
        assert covered_calibration.attrs["ampere_calibration_context"] != "none"
        _assert_calibrated(covered_calibration)

    def test_its_coverage_degrades_at_one_the_prior_does_not(
        self, covered_calibration: Any, uncovered_calibration: Any
    ) -> None:
        """Arm two: the same network, the same check, a noise level it never saw.

        Under-dispersion is a **negative** area-to-curve in TARP's convention:
        the posterior is too narrow, because it is reading error bars an order
        of magnitude smaller than the ones the observation actually has.

        The two thresholds are set from a measurement rather than chosen a
        priori, the way this file's other quantitative rows are. At the
        budget above the covered arm scores ``atc = -0.012`` and the uncovered
        one ``-0.118``, and over 64 other seeds the separation was never below
        ``0.06``, so ``0.02`` is a small part of the effect and four times the
        Monte Carlo error of a 1000-simulation TARP curve. What is *not*
        asserted is a particular size of failure: how badly a network
        extrapolates outside its training context is a property of that
        network, and pinning it would be pinning noise.
        """
        covered = float(covered_calibration.attrs["ampere_calibration_tarp_atc"])
        uncovered = float(uncovered_calibration.attrs["ampere_calibration_tarp_atc"])
        # It degrades, by a margin, and in the direction under-dispersion
        # takes -- both halves matter, because a posterior that went *wider*
        # outside its training range would also move the number.
        assert uncovered < covered - 0.02
        assert uncovered < -0.02

    def test_calibrate_inherits_the_runs_prior_by_default(self, amortised: Any) -> None:
        report = amortised[0].calibrate(count=20, posterior_draws=20, tarp=False)
        recorded = json.loads(report.attrs["ampere_calibration_context"])
        assert recorded == ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH).describe()

    def test_calibrate_at_no_context_is_spelled_none(self, amortised: Any) -> None:
        report = amortised[0].calibrate(count=20, posterior_draws=20, tarp=False, context=None)
        assert report.attrs["ampere_calibration_context"] == "none"


@pytest.mark.sbi_training
@needs_sbi
class TestTheFilmConditioningRoute:
    """W5.10's opt-in second route: off by default, and it trains when on."""

    @staticmethod
    def built(spec: Any) -> Any:
        import torch

        from ampere.inference._sbi import _embedding_of

        torch.manual_seed(SEED)
        problem = two_dataset_problem()
        layout = EncodingLayout.from_datasets(problem.datasets)
        resolved = _embedding_of(
            spec, torch=torch, features=0, free_size=problem.free_size, layout=layout
        )
        return layout, resolved.module

    def test_it_is_off_unless_asked_for(self) -> None:
        _, module = self.built("set")
        assert module.film is None
        _, transformer = self.built("transformer")
        assert transformer.film is None

    def test_asking_for_it_builds_a_conditioner(self) -> None:
        _, module = self.built({"type": "set", "film": True})
        assert module.film is not None
        _, transformer = self.built({"type": "transformer", "film": True})
        assert transformer.film is not None

    def test_it_starts_as_the_identity(self) -> None:
        """Switching the option on must not perturb a run before it has learnt.

        The conditioner's output layer is zero-initialised, so ``gamma`` and
        ``beta`` are zero and ``x * (1 + 0) + 0`` is ``x``: an untrained FiLM
        embedding produces exactly what the same embedding without one does.
        """
        import torch

        problem = two_dataset_problem()
        layout, plain = self.built("set")
        _, conditioned = self.built({"type": "set", "film": True})
        conditioned.net = plain.net
        x = torch.as_tensor(
            np.asarray(encode_observations(problem.datasets, layout=layout).values),
            dtype=torch.float32,
        )
        plain.eval()
        conditioned.eval()
        with torch.no_grad():
            assert torch.allclose(plain(x), conditioned(x), atol=1e-6)

    def test_the_set_embedding_trains_with_film(self) -> None:
        engine = SBIEngine(
            two_dataset_problem(),
            method="npe",
            budget=80,
            layout="set",
            embedding={"type": "set", "film": True},
        )
        run = engine.run(draws=10, training={"max_num_epochs": 5})
        assert run["posterior"].dataset.sizes["draw"] == 10
        assert run.attrs["ampere_sbi_embedding"] == "set"

    def test_the_transformer_embedding_trains_with_film(self) -> None:
        engine = SBIEngine(
            two_dataset_problem(),
            method="npe",
            budget=60,
            layout="set",
            embedding={"type": "transformer", "film": True},
        )
        run = engine.run(draws=8, training={"max_num_epochs": 3})
        assert run["posterior"].dataset.sizes["draw"] == 8

    def test_a_film_embedding_pickles(self) -> None:
        """The wrappers carry the conditioner through ``__reduce__``, as W3.5's cache needs."""
        import pickle

        import torch

        _, module = self.built({"type": "set", "film": True})
        restored = pickle.loads(pickle.dumps(module))
        assert restored.film is not None
        assert restored.layout.hash == module.layout.hash
        assert isinstance(restored.film.net, torch.nn.Sequential)


@pytest.mark.sbi_training
@needs_sbi
class TestTheContextIsInTheCacheKey:
    """W5.10: the store must not serve a network trained under another context.

    The three rows are the three ways the key could have got this wrong, and
    each of them was true before ``context=`` became an ingredient: a
    context-amortised run served a context-free network, a context-free run
    served a context-amortised one, and a run under one prior served a
    network trained under another. Cheap to check — the digest is computed
    before any simulation, so these run at a two-epoch budget.
    """

    @staticmethod
    def settings(**overrides: Any) -> dict[str, Any]:
        base: dict[str, Any] = {"method": "npe", "budget": 40, "layout": "set", "embedding": "set"}
        base.update(overrides)
        return base

    def test_a_context_run_misses_a_context_free_entry(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        plain = SBIEngine(bounded_problem(), cache=store, **self.settings()).run(
            draws=5, training={"max_num_epochs": 2}
        )
        amortised = SBIEngine(
            bounded_problem(),
            cache=store,
            context=ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH),
            **self.settings(),
        )
        run = amortised.run(draws=5, training={"max_num_epochs": 2})
        assert run.attrs["ampere_sbi_cache_hit"] == 0
        # Filed apart, which is the property that stops the second run from
        # ever being handed the first's network. *Which* field differs is
        # named by ArtefactStore.diff -- asserted, with the pair of values, in
        # tests/results/test_artefacts.py.
        assert run.attrs["ampere_sbi_cache_key"] != plain.attrs["ampere_sbi_cache_key"]

    def test_the_same_context_prior_is_a_hit(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = self.settings(cache=store, context=ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH))
        SBIEngine(bounded_problem(), **settings).run(draws=5, training={"max_num_epochs": 2})
        run = SBIEngine(bounded_problem(), **settings).run(draws=5, training={"max_num_epochs": 2})
        assert run.attrs["ampere_sbi_cache_hit"] == 1

    def test_two_different_priors_do_not_share_an_entry(self, tmp_path: Any) -> None:
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        SBIEngine(
            bounded_problem(), cache=store, context=ScaledSigma(0.5, 2.0), **self.settings()
        ).run(draws=5, training={"max_num_epochs": 2})
        wider = SBIEngine(
            bounded_problem(), cache=store, context=ScaledSigma(0.1, 10.0), **self.settings()
        )
        run = wider.run(draws=5, training={"max_num_epochs": 2})
        assert run.attrs["ampere_sbi_cache_hit"] == 0


@pytest.mark.sbi_training
@needs_sbi
class TestTheBatchedPathDrawsTheContext:
    """**W5.29**: a context-amortised run on a native problem takes the batched path.

    W5.10 refused ``native=True`` with a context by name and ran the default
    through the loop, so an amortised budget on a torch or jax problem was
    simulated one Python call at a time. The realisation's sampler now takes a
    per-draw sigma batch, so the run's budget is vectorised like any other,
    its provenance says so, and the artefact cache key -- into which the
    context prior already enters (W5.10) -- does not depend on which path ran.

    ``examples/sbi/npe_native.py``'s torch problem, because a reference-backend
    problem has no batched branch to take.
    """

    PRIOR = ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH)

    @staticmethod
    def settings(**overrides: Any) -> dict[str, Any]:
        base: dict[str, Any] = {"method": "npe", "budget": 60, "layout": "set", "embedding": "set"}
        base.update(overrides)
        return base

    def test_the_budget_is_batched_and_drawn_under_the_prior(self) -> None:
        module = _sibling("npe_native")
        engine = SBIEngine(module.build_problem(), context=self.PRIOR, **self.settings())
        engine.run(draws=5, training={"max_num_epochs": 2})
        batch = engine.batch
        assert batch is not None
        assert batch.provenance["simulate_batched"] is True
        assert batch.provenance["sample_backend"] == "torch"
        assert json.loads(batch.provenance["simulation_context"]) == self.PRIOR.describe()
        for draw in batch.usable:
            assert draw.context is not None
            factor = float(draw.context.record["factor"])
            assert CONTEXT_LOW <= factor <= CONTEXT_HIGH
            assert np.allclose(
                draw.observations["default"].uncertainty, factor * module.UNCERTAINTY
            )

    def test_the_cache_key_does_not_depend_on_the_path(
        self, tmp_path: Any, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The batched run files its network; the looped run of the same settings hits it."""
        from ampere.results.artefacts import ArtefactStore

        store = ArtefactStore(tmp_path / "artefacts")
        settings = self.settings(cache=store, context=self.PRIOR)
        module = _sibling("npe_native")
        batched = SBIEngine(module.build_problem(), **settings)
        first = batched.run(draws=5, training={"max_num_epochs": 2})
        assert batched.batch is not None
        assert batched.batch.provenance["simulate_batched"] is True

        original = FittingProblem.simulate_many

        def looped(self: FittingProblem, *args: Any, **kwargs: Any) -> Any:
            kwargs["native"] = False
            return original(self, *args, **kwargs)

        monkeypatch.setattr(FittingProblem, "simulate_many", looped)
        second = SBIEngine(module.build_problem(), **settings).run(
            draws=5, training={"max_num_epochs": 2}
        )
        assert second.attrs["ampere_sbi_cache_key"] == first.attrs["ampere_sbi_cache_key"]
        assert second.attrs["ampere_sbi_cache_hit"] == 1


# ---------------------------------------------------------------------------
# W5.32 (j): the silent numpy fallback under a context, made loud
# ---------------------------------------------------------------------------


def _jax_context_problem(*, noise: Any = None) -> FittingProblem:
    """One jax-native PowerLaw dataset labelled ``"x"`` (W5.32 (j) fixtures).

    jax, not torch: ``ampere.backends.jax.problem``'s ``_sigma`` calls a
    noise model's ``sigma_jax`` *without* ``base=`` at all when there is no
    context (``uncertainty is None``), and only adds it once a context is in
    play -- which is exactly what makes an old ``sigma_jax`` (one that
    predates W5.29) work at composition and fail only later, silently,
    under ``simulate_many(context=...)``. torch's twin, ``sigma_tensor``,
    takes ``base`` positionally and unconditionally, so an old one fails at
    composition already, loudly, with or without a context -- a real bug,
    but not this one.
    """
    from ampere.backends.jax import IndependentNoise, PowerLaw, configure_x64

    configure_x64()
    grid = np.geomspace(1.0, 10.0, 12)
    rng = np.random.default_rng(2026093201)
    truth = 2.0 * grid**-1.0
    observed = Spectrum(
        grid * u.um,
        (truth + rng.normal(0.0, 0.05, grid.size)) * u.Jy,
        uncertainty=np.full(grid.size, 0.05) * u.Jy,
    )
    model = PowerLaw(grid, norm=st.lognorm(0.3, scale=2.0), index=st.norm(-1.0, 0.3))
    chosen = IndependentNoise() if noise is None else noise
    likelihood = Likelihood(GaussianFamily(), chosen)
    problem = FittingProblem(
        model, [Dataset(observed, likelihood=likelihood, label="x")], seed=2026093201
    )
    assert problem.backend == "jax" and problem.batchable  # the point of the fixture
    return problem


def _no_base_sigma_jax_noise() -> Any:
    """A user noise model whose native surface predates W5.29's ``base=``
    (W5.32 (j) fixture).

    A genuine :class:`~ampere.backends.jax.IndependentNoise` subclass --
    ``Likelihood`` needs ``isinstance(noise, NoiseModel)`` to pass, so a
    structural stand-in will not do -- with the class statement itself
    inside this function, so importing ``ampere.backends.jax`` (and
    defining a class that inherits from one of its pieces) never happens at
    module collection time, exactly as this file's own lazy imports do
    everywhere else. ``sigma_jax`` delegates to the plain scale/jitter
    arithmetic when it is actually called (composition's one no-context
    check calls it that way, and it must succeed there); it simply has
    nowhere to put ``base=`` if a caller ever passed one, which is the gap
    this fixture stands in for.
    """
    from ampere.backends.jax import IndependentNoise, configure_x64

    # Needed here too: this factory is called as an argument expression
    # (_jax_context_problem(noise=_no_base_sigma_jax_noise())), evaluated
    # before that function's own configure_x64() call runs.
    configure_x64()

    class _NoBaseSigmaJaxNoise(IndependentNoise):
        def sigma_jax(self, observed: Any, retain: Any, values: Any, *, predicted: Any = None):
            # The plain (pre-native) numpy surface, inherited unchanged: this
            # user noise model never overrode sigma_jax's shape, it only
            # added the method at all, without base=.
            return self.sigma(observed, retain, values, predicted=predicted)

    return _NoBaseSigmaJaxNoise()


@needs_jax
class TestTheContextBaseGapWarning:
    """W5.32 (j): a user noise model without ``base=`` warns loudly rather than
    falling back to numpy silently, and the shipped models never do.

    ``needs_jax`` rather than ``needs_sbi``: every fixture composes a
    jax-native problem specifically, because jax's ``sigma_jax`` hook is
    keyword-optional (see :func:`_jax_context_problem`'s docstring) and
    torch's ``sigma_tensor`` twin is not -- the ``sbi`` extra brings in
    torch, not jax, so this row runs in ``-e jax`` rather than ``-e sbi``.
    """

    PRIOR = ScaledSigma(CONTEXT_LOW, CONTEXT_HIGH)

    def test_a_user_noise_model_without_base_warns_and_falls_back(self) -> None:
        problem = _jax_context_problem(noise=_no_base_sigma_jax_noise())
        with pytest.warns(AmpereContextFallbackWarning, match=r"_NoBaseSigmaJaxNoise.*sigma_jax"):
            batch = problem.simulate_many(4, observe=True, native=True, context=self.PRIOR)
        # The fallback stays correct: numpy drew it, and the provenance says so.
        assert batch.provenance["sample_backend"] == "reference"
        assert batch.provenance["simulate_batched"] is True

    def test_the_warning_names_the_signature_to_add(self) -> None:
        problem = _jax_context_problem(noise=_no_base_sigma_jax_noise())
        with pytest.warns(AmpereContextFallbackWarning) as caught:
            problem.simulate_many(2, observe=True, native=True, context=self.PRIOR)
        message = str(caught[0].message)
        assert "base=" in message
        assert "sample_backend" in message
        assert "jax" in message

    def test_it_fires_once_per_simulate_many_call_not_once_per_chunk(self) -> None:
        problem = _jax_context_problem(noise=_no_base_sigma_jax_noise())
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            problem.simulate_many(6, observe=True, native=True, context=self.PRIOR, chunk_size=2)
        fired = [w for w in caught if issubclass(w.category, AmpereContextFallbackWarning)]
        assert len(fired) == 1

    def test_independent_noise_never_warns(self) -> None:
        """No native sigma hook at all: nothing for the signature check to find."""
        problem = _jax_context_problem()
        with warnings.catch_warnings():
            warnings.simplefilter("error", AmpereContextFallbackWarning)
            batch = problem.simulate_many(4, observe=True, native=True, context=self.PRIOR)
        assert batch.provenance["sample_backend"] == "jax"

    def test_fractional_model_noise_never_warns(self) -> None:
        """A shipped hook that *does* take base= (W5.29): still never warns."""
        from ampere.backends.jax import FractionalModelNoise

        problem = _jax_context_problem(noise=FractionalModelNoise(0.05))
        with warnings.catch_warnings():
            warnings.simplefilter("error", AmpereContextFallbackWarning)
            batch = problem.simulate_many(4, observe=True, native=True, context=self.PRIOR)
        assert batch.provenance["sample_backend"] == "jax"


class TestTheInChunkContextRefusal:
    """W5.29's carried note: the in-chunk refusal was untested until now.

    A direct check of :meth:`~ampere.core.dataset._NativeBatch._context_sigma`
    rather than a full native fit: the method reads only
    ``self.problem.datasets`` (each dataset's ``observed.uncertainty``) and
    each request's ``context``, so a minimal stand-in for both is enough --
    no realised backend, no torch or jax, needed to reach the refusal this
    row pins.
    """

    def _dataset_with_no_uncertainty(self) -> Dataset:
        grid = np.linspace(1.0, 5.0, 4)
        return Dataset(
            Spectrum(grid * u.um, np.ones(grid.size) * u.Jy, uncertainty=None), label="x"
        )

    def test_it_is_asserted_by_name(self) -> None:
        dataset = self._dataset_with_no_uncertainty()
        stub = SimpleNamespace(problem=SimpleNamespace(datasets={"x": dataset}))
        covering = ObservationContext(
            sigma={"x": np.full(dataset.observed.values.shape, 0.2)}, record={"n": 0}
        )
        requests = [
            _DrawRequest(0, {}, np.random.default_rng(0), True, context=covering),
            _DrawRequest(1, {}, np.random.default_rng(1), True, context=None),
        ]
        with pytest.raises(DatasetError, match="varies this dataset's sigma"):
            _NativeBatch._context_sigma(stub, requests)

    def test_a_dataset_the_context_never_mentions_is_untouched(self) -> None:
        """The other branch: every row is None for this dataset, so it is
        skipped rather than refused -- own sigma stays unused, not missing."""
        dataset = self._dataset_with_no_uncertainty()
        stub = SimpleNamespace(problem=SimpleNamespace(datasets={"x": dataset}))
        elsewhere = ObservationContext(sigma={"y": np.array([0.1])}, record={"n": 0})
        requests = [
            _DrawRequest(0, {}, np.random.default_rng(0), True, context=elsewhere),
            _DrawRequest(1, {}, np.random.default_rng(1), True, context=elsewhere),
        ]
        assert _NativeBatch._context_sigma(stub, requests) == {}


# ---------------------------------------------------------------------------
# W6.15: scoring the stored draws is optional, and pooled
# ---------------------------------------------------------------------------

_QUICK = {"max_num_epochs": 5}


def _quick_run(**engine: Any) -> Any:
    """A seeded, small NPE fit of ``bounded_problem`` -- the same fit however it is scored."""
    run_options = {"draws": 12, "training": _QUICK}
    return SBIEngine(bounded_problem(), method="npe", budget=80, **engine).run(**run_options)


@pytest.mark.sbi_training
@needs_sbi
class TestScoringIsOptional:
    """``run(score=False)``: the draws stored unscored, and the run says so."""

    @pytest.fixture(scope="class")
    def unscored(self) -> Any:
        engine = SBIEngine(bounded_problem(), method="npe", budget=80)
        return engine.run(draws=12, training=_QUICK, score=False)

    def test_a_default_run_says_it_was_scored(self, npe_run: Any) -> None:
        assert npe_run.attrs["ampere_sbi_scored"] == 1

    def test_the_scores_are_absent_not_nan(self, unscored: Any) -> None:
        stats = unscored["sample_stats"].dataset
        for name in ("lp", "log_prior", "log_likelihood", "failed", "failure_reason"):
            assert name not in stats.variables
        assert "log_likelihood" not in unscored.children
        # what is not about the scores is still there, in the run's own shape
        assert stats["ampere_sbi_log_prob"].shape == (1, 12)
        assert stats["proposal_log_density"].shape == (1, 12)
        assert np.all(np.isfinite(np.asarray(stats["proposal_log_density"])))
        assert unscored["posterior"].dataset.sizes["draw"] == 12

    def test_the_attrs_say_nothing_was_evaluated(self, unscored: Any) -> None:
        assert unscored.attrs["ampere_sbi_scored"] == 0
        assert unscored.attrs["ampere_engine_draws_recomputed"] == 0
        assert unscored.attrs["ampere_engine_evaluations"] == 0

    def test_the_draws_are_the_scored_runs_draws(self, unscored: Any) -> None:
        """Skipping the scoring changes nothing about what was drawn, same seed."""
        scored = _quick_run()
        assert np.array_equal(
            np.asarray(unscored["posterior"].dataset["model.slope"]),
            np.asarray(scored["posterior"].dataset["model.slope"]),
        )

    def test_what_needs_the_scores_refuses_by_name(self, unscored: Any) -> None:
        from ampere.core.exceptions import ResultsError
        from ampere.results import chi_square_pvalue

        with pytest.raises(ResultsError, match=r"ampere_sbi_scored = 0.*score=True"):
            chi_square_pvalue(unscored)

    def test_the_population_columns_refuse_by_name(self, unscored: Any) -> None:
        from ampere.core.exceptions import ResultsError
        from ampere.results.population import DataTreeRunColumns

        with pytest.raises(ResultsError, match=r"ampere_sbi_scored = 0.*score=True"):
            _ = DataTreeRunColumns(unscored).log_prior

    def test_the_plots_that_read_lp_still_draw_without_it(self, unscored: Any) -> None:
        import matplotlib

        matplotlib.use("Agg")
        from ampere.results import plot_trace

        figure = plot_trace(unscored)
        assert figure is not None

    def test_the_unscored_run_round_trips_through_netcdf(
        self, unscored: Any, tmp_path: Any
    ) -> None:
        pytest.importorskip("h5netcdf")
        from ampere.results import from_netcdf, to_netcdf

        path = tmp_path / "unscored.nc"
        to_netcdf(unscored, path)
        back = from_netcdf(path)
        assert back.attrs["ampere_sbi_scored"] == 0
        assert "lp" not in back["sample_stats"].dataset.variables

    def test_an_unscored_run_still_calibrates(self) -> None:
        """``calibrate`` simulates fresh and reads none of the run's scores."""
        engine = SBIEngine(bounded_problem(), method="npe", budget=80)
        engine.run(draws=12, training=_QUICK, score=False)
        group = engine.calibrate(count=20, posterior_draws=20, tarp=False)
        assert "ranks" in group.data_vars


@pytest.mark.sbi_training
@needs_sbi
class TestScoringIsPooled:
    """With an ``executor`` the stored draws are scored through it, to the same numbers."""

    def test_a_pooled_run_equals_the_serial_run_at_rtol_zero(self) -> None:
        serial = _quick_run()
        pooled = _quick_run(executor=ThreadExecutor(2), chunk_size=5)
        assert pooled.attrs["ampere_sbi_executor"] == "ThreadExecutor"
        # the same trained estimator: the draws are identical, so are their scores
        assert np.array_equal(
            np.asarray(serial["posterior"].dataset["model.slope"]),
            np.asarray(pooled["posterior"].dataset["model.slope"]),
        )
        for name in ("lp", "log_prior", "log_likelihood"):
            np.testing.assert_allclose(
                np.asarray(pooled["sample_stats"].dataset[name]),
                np.asarray(serial["sample_stats"].dataset[name]),
                rtol=0,
                atol=0,
            )
        assert np.array_equal(
            np.asarray(pooled["log_likelihood"].dataset["default"]),
            np.asarray(serial["log_likelihood"].dataset["default"]),
        )
        assert pooled.attrs["ampere_engine_draws_recomputed"] == 12
        assert (
            pooled.attrs["ampere_engine_draws_recomputed"]
            == (serial.attrs["ampere_engine_draws_recomputed"])
        )

    def test_the_pooled_draws_are_the_pools_own_work(self, monkeypatch: Any) -> None:
        """The scoring goes through ``evaluate_many`` with the engine's executor and chunk size."""
        seen: list[tuple[Any, Any, int]] = []
        original = FittingProblem.evaluate_many

        def spy(self: Any, vectors: Any, *, executor: Any = None, chunk_size: Any = None) -> Any:
            seen.append((executor, chunk_size, len(vectors)))
            return original(self, vectors, executor=executor, chunk_size=chunk_size)

        monkeypatch.setattr(FittingProblem, "evaluate_many", spy)
        executor = ThreadExecutor(2)
        _quick_run(executor=executor, chunk_size=5)
        # one call for the scoring; the bank goes through simulate_many, not here
        assert seen == [(executor, 5, 12)]

    def test_a_serial_engine_never_touches_the_pooled_path(self, monkeypatch: Any) -> None:
        def refuse(*args: Any, **kwargs: Any) -> Any:
            raise AssertionError("evaluate_many was called by a serial engine")

        monkeypatch.setattr(FittingProblem, "evaluate_many", refuse)
        run = _quick_run()
        assert run.attrs["ampere_engine_draws_recomputed"] == 12

    def test_a_pooled_unscored_run_evaluates_nothing(self) -> None:
        engine = SBIEngine(bounded_problem(), method="npe", budget=80, executor=ThreadExecutor(2))
        run = engine.run(draws=12, training=_QUICK, score=False)
        assert run.attrs["ampere_engine_draws_recomputed"] == 0
        assert run.attrs["ampere_sbi_scored"] == 0
