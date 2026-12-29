"""``NumpyroEngine(method=)``: numpyro's SA, Barker and nested kernels (**W8.1**).

The agreement rows are on milestone M2's flexible problem
(``examples/m2_misspecification``, the ``strong_smooth`` scenario), against
NUTS on the same backend, at the study's own per-PR tolerances. The nested
method's evidence is held against dynesty's at the nested engines' tolerance
(``test_nested.py``'s).

``nested`` needs jaxns 2.x, which no locked environment has, so its real rows
skip there. A stand-in sampler (importance sampling from the prior) exercises
ampere's side of that path -- the model handed to numpyro, the site renaming,
the resampling and the evidence attributes -- in every jax environment. It says
nothing about jaxns.
"""

from __future__ import annotations

import importlib
import math
import sys
import types
import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

pytest.importorskip("jax")
pytest.importorskip("numpyro")

import numpyro

import ampere.backends.jax as backend
from ampere.core import (
    Dataset,
    FittingProblem,
    GaussianFamily,
    Likelihood,
    OptionalDependencyError,
    PoissonFamily,
    Spectrum,
)
from ampere.inference import (
    NUMPYRO_METHODS,
    DynestyEngine,
    EngineError,
    NumpyroEngine,
    SampleBudgetWarning,
)
from ampere.results import ResultsWarning, check_convergence, summary
from examples.m2_misspecification import study
from examples.m2_misspecification.generators import generate

backend.configure_x64()

SEED = 20260910
GRID = np.geomspace(1.0, 10.0, 24)
SIGMA = 0.05
DATA = Spectrum(
    GRID * u.um,
    (2.0 / GRID + np.random.default_rng(3).normal(0.0, SIGMA, GRID.size)) * u.Jy,
    uncertainty=np.full(GRID.size, SIGMA) * u.Jy,
)

#: The budgets on the M2 flexible problem. SA pays one density evaluation per
#: step and moves slowly, hence the long warm-up and the thinning.
M2_BUDGETS: dict[str, dict[str, Any]] = {
    "sa": {"draws": 1000, "warmup": 20_000, "thin": 50, "chains": 2},
    "barker": {"draws": 1000, "warmup": 2000, "thin": 5, "chains": 2},
}
#: ``test_nested.py``'s cross-engine evidence tolerance, in nats.
EVIDENCE_TOLERANCE = 0.8


def _has_nested() -> bool:
    try:
        importlib.import_module("numpyro.contrib.nested_sampling")
    except ImportError:
        return False
    return True


def m2_problem() -> FittingProblem:
    data = generate("strong_smooth", size=200)
    return study.build_problem(data, backend="jax", likelihood="flexible")


class RigidPowerLaw(backend.PowerLaw):
    """A traceable model that declares it cannot be differentiated."""

    DIFFERENTIABLE = False


def small_problem(model: type = backend.PowerLaw) -> FittingProblem:
    return FittingProblem(
        model(GRID, norm=st.norm(2.0, 0.5), index=st.norm(-1.0, 0.3)),
        [Dataset(DATA, likelihood=Likelihood(GaussianFamily(), backend.IndependentNoise()))],
        seed=SEED,
    )


# ---------------------------------------------------------------------------
# sa and barker on M2, against NUTS
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def nuts_summary() -> Any:
    run = study.run(m2_problem(), study.AGREEMENT_NUTS)
    return study.summarise(run, names=study.PHYSICAL_NAMES)


@pytest.fixture(scope="module")
def chain_runs() -> dict[str, Any]:
    with warnings.catch_warnings():
        # Barker's budget leaves the two kernel hyper-parameters at a bulk ESS
        # of about 60 (R-hat 1.04), short of the default 100, and says so;
        # test_the_chains_mixed holds both methods to a looser bound.
        warnings.filterwarnings("ignore", message="Not converged", category=ResultsWarning)
        return {
            method: NumpyroEngine(m2_problem(), method=method).run(**budget)
            for method, budget in M2_BUDGETS.items()
        }


@pytest.mark.parametrize("method", list(M2_BUDGETS))
class TestTheChainMethodsOnM2:
    def test_the_posterior_agrees_with_nuts(
        self, method: str, chain_runs: dict[str, Any], nuts_summary: Any
    ) -> None:
        mine = study.summarise(chain_runs[method], names=study.PHYSICAL_NAMES)
        for name, entry in study.agreement(nuts_summary, mine).items():
            assert entry.median <= study.CI_MEDIAN_TOLERANCE, f"{method} {name}: {entry!r}"
            assert entry.worst_interval <= study.CI_INTERVAL_TOLERANCE, (
                f"{method} {name}: {entry!r}"
            )

    def test_the_chains_mixed(self, method: str, chain_runs: dict[str, Any]) -> None:
        verdict = check_convergence(chain_runs[method], ess=40)
        assert verdict.applicable
        assert verdict.passed, str(verdict)

    def test_the_run_records_the_method(self, method: str, chain_runs: dict[str, Any]) -> None:
        run = chain_runs[method]
        budget = M2_BUDGETS[method]
        attrs = run.attrs
        assert attrs["ampere_engine"] == "numpyro"
        assert attrs["ampere_backend"] == "jax"
        assert attrs["ampere_numpyro_method"] == method
        assert attrs["ampere_approximation"] == "none"
        assert attrs["ampere_realised"] == 1
        assert attrs["ampere_engine_draws_recomputed"] == 0
        assert attrs["ampere_numpyro_thin"] == budget["thin"]
        assert 0.0 < attrs["ampere_numpyro_mean_accept_prob"] <= 1.0
        assert "ampere_log_evidence" not in attrs
        assert run["posterior"]["model.A"].shape == (budget["chains"], budget["draws"])
        assert {"lp", "log_prior", "log_likelihood"} <= set(run["sample_stats"].dataset.data_vars)


def test_sa_rejects_proposals_of_zero_density() -> None:
    # Negative norm is reachable under the Normal prior and gives a Poisson
    # rate below zero: zero density, which numpyro's SA would keep for ever.
    grid = np.geomspace(1.0, 10.0, 6)
    counts = np.array([3.0, 2.0, 2.0, 1.0, 1.0, 0.0])
    problem = FittingProblem(
        backend.PowerLaw(grid, norm=st.norm(2.0, 2.0), index=st.norm(-0.5, 0.3)),
        [
            Dataset(
                Spectrum(grid * u.um, counts * u.Jy),
                likelihood=Likelihood(PoissonFamily(), backend.IndependentNoise()),
            )
        ],
        seed=SEED,
    )
    run = NumpyroEngine(problem, method="sa").run(draws=500, warmup=5000, thin=10, chains=4)
    norm = np.asarray(run["posterior"]["model.norm"])
    assert not np.isnan(norm).any()
    assert np.isfinite(np.asarray(run["sample_stats"]["lp"])).all()

    # The posterior of norm on a grid, independently of the engine.
    a, b = np.meshgrid(np.linspace(1e-3, 12.0, 600), np.linspace(-1.7, 0.7, 400), indexing="ij")
    rate = a[..., None] * grid ** b[..., None]
    logp = (counts * np.log(rate) - rate).sum(-1)
    logp += st.norm(2.0, 2.0).logpdf(a) + st.norm(-0.5, 0.3).logpdf(b)
    marginal = np.exp(logp - logp.max()).sum(1)
    cumulative = np.cumsum(marginal) / marginal.sum()
    values = a[:, 0]
    median, low, high = np.interp([0.5, 0.16, 0.84], cumulative, values)
    assert abs(np.median(norm) - median) < 0.25 * 0.5 * (high - low)


# ---------------------------------------------------------------------------
# Gradient-free, reproducibility and refusals
# ---------------------------------------------------------------------------


def test_sa_runs_a_problem_that_declares_itself_not_differentiable() -> None:
    problem = small_problem(RigidPowerLaw)
    assert problem.differentiable is False
    with pytest.raises(EngineError, match="differentiable"):
        NumpyroEngine(problem, method="barker")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        run = NumpyroEngine(problem, method="sa").run(draws=500, warmup=5000, thin=10)
    assert abs(float(run["posterior"]["model.norm"].mean()) - 2.0) < 0.2


@pytest.mark.parametrize("method", ["sa", "barker"])
def test_a_seeded_problem_repeats_in_process(method: str) -> None:
    def draws() -> np.ndarray:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = NumpyroEngine(small_problem(), method=method).run(draws=50, warmup=50)
        return np.asarray(run["posterior"]["model.norm"])

    assert draws() == pytest.approx(draws())


class TestRefusals:
    def test_the_methods_are_listed(self) -> None:
        assert set(NUMPYRO_METHODS) == {"sa", "barker", "nested"}
        with pytest.raises(EngineError, match="'barker'"):
            NumpyroEngine(small_problem(), method="nuts")

    def test_no_method(self) -> None:
        with pytest.raises(EngineError, match="has no default") as error:
            NumpyroEngine(small_problem())
        for name, what in NUMPYRO_METHODS.items():
            assert f"{name!r} -- {what}" in str(error.value)
        assert "NUTSEngine" in str(error.value)

    def test_a_reference_problem(self) -> None:
        from ampere.backends import reference

        problem = FittingProblem(
            reference.PowerLaw(GRID, norm=st.norm(2.0, 0.5), index=-1.0),
            [Dataset(DATA)],
            seed=SEED,
        )
        with pytest.raises(EngineError, match="'reference' backend"):
            NumpyroEngine(problem, method="sa")

    @pytest.mark.parametrize(
        ("method", "options"),
        [("sa", {"live_points": 10}), ("barker", {"draws": 5, "adapt_state_size": 9})],
    )
    def test_another_methods_argument(self, method: str, options: dict[str, Any]) -> None:
        with pytest.raises(EngineError, match="does not take"):
            NumpyroEngine(small_problem(), method=method).run(**options)

    def test_no_draws(self) -> None:
        with pytest.raises(EngineError, match="at least one draw"):
            NumpyroEngine(small_problem(), method="sa").run()

    def test_nested_without_jaxns_says_how_to_install_it(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # None in sys.modules is Python's spelling of "this import fails".
        monkeypatch.setitem(sys.modules, "numpyro.contrib.nested_sampling", None)
        with pytest.raises(OptionalDependencyError, match=r'pip install "jaxns<3"') as error:
            NumpyroEngine(small_problem(), method="nested")
        assert error.value.package == "jaxns"
        assert "no ampere extra" in str(error.value)
        # Not the core's generic "pip install jaxns", which would bring jaxns 3.
        assert str(error.value) == (
            "running the numpyro engine (ampere.inference.NumpyroEngine) (no ampere extra "
            "provides this; numpyro's wrapper takes jaxns 2.x, and tensorflow-probability "
            "matching your jax) requires the optional dependency 'jaxns', which is not installed."
            '\nInstall it with: pip install "jaxns<3" tfp-nightly'
        )

    def test_nested_with_the_wrapper_but_no_jaxns_says_the_same(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _stand_in(monkeypatch, _PriorImportanceSampler)
        monkeypatch.setitem(sys.modules, "jaxns", None)
        with pytest.raises(OptionalDependencyError, match=r'pip install "jaxns<3"'):
            NumpyroEngine(small_problem(), method="nested")


# ---------------------------------------------------------------------------
# nested: ampere's side of it, with a stand-in sampler
# ---------------------------------------------------------------------------


class _PriorImportanceSampler:
    """The part of numpyro's ``NestedSampler`` the engine uses, without jaxns."""

    SIZE = 4000
    #: jaxns's bit mask: 2 is "evidence uncertainty below threshold", 1 is
    #: "used the whole sample budget".
    REASON = 2

    def __init__(self, model: Any, **kwargs: Any) -> None:
        self.model = model

    def run(self, key: Any) -> None:
        import jax
        from numpyro.handlers import seed, trace

        def one(subkey: Any) -> Any:
            sites = trace(seed(self.model, subkey)).get_trace()
            values = {
                name: site["value"]
                for name, site in sites.items()
                if site["type"] == "sample" and not site["is_observed"]
            }
            return values, sites["likelihood"]["fn"].log_factor

        samples, weights = jax.vmap(one)(jax.random.split(key, self.SIZE))
        assert all(name.isidentifier() for name in samples)
        self._samples, self._log_weights = samples, weights
        log_z = jax.scipy.special.logsumexp(weights) - math.log(self.SIZE)
        self._results = types.SimpleNamespace(
            total_num_samples=self.SIZE,
            total_num_likelihood_evaluations=self.SIZE,
            log_Z_mean=log_z,
            log_Z_uncert=0.1,
            termination_reason=np.asarray(self.REASON),
        )

    def get_weighted_samples(self) -> Any:
        return self._samples, self._log_weights


def _stand_in(monkeypatch: pytest.MonkeyPatch, sampler: type) -> None:
    fake = types.ModuleType("numpyro.contrib.nested_sampling")
    fake.NestedSampler = sampler  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "numpyro.contrib.nested_sampling", fake)
    monkeypatch.setitem(sys.modules, "jaxns", types.ModuleType("jaxns"))


@pytest.mark.parametrize("reason", [1, 1 | 4, 2])
def test_nested_warns_when_the_sample_budget_ran_out(
    reason: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Sampler(_PriorImportanceSampler):
        REASON = reason

    _stand_in(monkeypatch, Sampler)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run = NumpyroEngine(small_problem(), method="nested").run()
    loud = [w for w in caught if issubclass(w.category, SampleBudgetWarning)]
    assert run.attrs["ampere_numpyro_termination_reason"] == reason
    assert len(loud) == (reason & 1)
    if loud:
        assert "max_samples" in str(loud[0].message)


@pytest.mark.parametrize(
    ("lacking", "named"), [(None, "total_num_samples"), ("log_Z_mean", "log_Z_mean is missing")]
)
def test_nested_names_the_numpyro_version_when_the_results_have_moved(
    lacking: str | None, named: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Sampler(_PriorImportanceSampler):
        def run(self, key: Any) -> None:
            super().run(key)
            if lacking is None:
                del self._results
            else:
                delattr(self._results, lacking)

    _stand_in(monkeypatch, Sampler)
    with pytest.raises(EngineError, match=named) as error:
        NumpyroEngine(small_problem(), method="nested").run()
    message = str(error.value)
    assert f"numpyro {numpyro.__version__} is installed" in message
    assert "written against 0.21.0" in message
    assert "_results" in message


def test_nested_bookkeeping_with_a_stand_in_sampler(monkeypatch: pytest.MonkeyPatch) -> None:
    _stand_in(monkeypatch, _PriorImportanceSampler)
    # A two-parameter problem with a broad enough posterior for the prior to
    # be a usable proposal.
    values = np.asarray(DATA.values) * u.Jy
    observed = Spectrum(GRID * u.um, values, uncertainty=np.full(GRID.size, 0.5) * u.Jy)
    problem = FittingProblem(
        backend.PowerLaw(GRID, norm=st.norm(2.0, 0.5), index=st.norm(-1.0, 0.3)),
        [Dataset(observed, likelihood=Likelihood(GaussianFamily(), backend.IndependentNoise()))],
        seed=SEED,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResultsWarning)
        run = NumpyroEngine(problem, method="nested").run()
    reference = DynestyEngine(problem, live_points=200).run()
    attrs = run.attrs
    assert attrs["ampere_numpyro_method"] == "nested"
    assert attrs["ampere_evidence_method"] == "nested_sampling"
    assert attrs["ampere_log_evidence_err"] > 0.0
    assert attrs["ampere_log_evidence"] == pytest.approx(
        reference.attrs["ampere_log_evidence"], abs=EVIDENCE_TOLERANCE
    )
    for name in ("model.norm", "model.index"):
        theirs = np.asarray(reference["posterior"][name])
        mine = np.asarray(run["posterior"][name])
        assert abs(mine.mean() - theirs.mean()) < 0.5 * theirs.std()


def test_a_nested_run_is_judged_as_nested_and_sa_as_chains(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _stand_in(monkeypatch, _PriorImportanceSampler)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResultsWarning)
        run = NumpyroEngine(small_problem(), method="nested").run()
        summary(run)
    verdict = check_convergence(run)
    assert not verdict.applicable
    assert "nested sampler" in verdict.remedy

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        chain = NumpyroEngine(small_problem(), method="sa").run(draws=50, warmup=50)
    assert check_convergence(chain).applicable


# ---------------------------------------------------------------------------
# nested, for real
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not _has_nested(), reason="jaxns 2.x is not installed here (W8.1)")
def test_nested_agrees_with_dynesty_on_m2() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResultsWarning)
        run = NumpyroEngine(m2_problem(), method="nested").run()
    reference = DynestyEngine(m2_problem(), live_points=200).run()
    assert run.attrs["ampere_log_evidence"] == pytest.approx(
        reference.attrs["ampere_log_evidence"], abs=EVIDENCE_TOLERANCE
    )
    agreement = study.agreement(
        study.summarise(reference, names=study.PHYSICAL_NAMES),
        study.summarise(run, names=study.PHYSICAL_NAMES),
    )
    for name, entry in agreement.items():
        assert entry.median <= study.CI_MEDIAN_TOLERANCE, f"nested {name}: {entry!r}"
        assert entry.worst_interval <= study.CI_INTERVAL_TOLERANCE, f"nested {name}: {entry!r}"
