"""W8.6: evidences, Bayes factors and model averaging.

Everything here is held to the conjugate Gaussian linear model, whose evidence
and posterior are known in closed form. Agreement is asserted in units of the
estimator's own reported error, never against stored draws.
"""

from __future__ import annotations

import dataclasses
import math
import warnings
from typing import Any

import astropy.units as u
import matplotlib
import numpy as np
import pytest
import scipy.stats as st
from scipy.signal import lfilter
from scipy.special import expit, logit, ndtr

matplotlib.use("Agg")

from ampere.core import (
    Dataset,
    DenseGP,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    HilbertSpaceGP,
    Likelihood,
    Matern32,
    Model,
    Parameter,
    QuasisepGP,
    Spectrum,
)
from ampere.core.exceptions import ResultsError
from ampere.results import (
    EVIDENCE_METHODS,
    PLANNED_EVIDENCE_METHODS,
    Evidence,
    ResultsWarning,
    add_posterior_predictive,
    add_predictions,
    attach_evidence,
    average_predictives,
    bridge_evidence,
    emit,
    evidence_table,
    from_netcdf,
    harmonic_evidence,
    plot_posterior_predictive,
    savage_dickey,
    to_netcdf,
)

SEED = 20261224
SIGMA = 0.5
GRID = np.linspace(1.0, 3.0, 20)
PRIOR = {"slope": (1.5, 1.0), "offset": (0.0, 1.0)}
DATA = 2.0 * GRID + 0.2 + np.random.default_rng(SEED).normal(0.0, SIGMA, GRID.size)


class Line(Model):
    """``slope * x + offset``; a number in place of a prior fixes the parameter."""

    def __init__(self, slope: Any = None, offset: Any = None) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        for name, given in (("slope", slope), ("offset", offset)):
            if given is None:
                given = st.norm(*PRIOR[name])
            self.register_parameter(
                Parameter(name, value=given, fixed=True)
                if isinstance(given, float)
                else Parameter(name, given)
            )

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + c["offset"]) * u.Jy)


def observed(data: np.ndarray = DATA) -> Spectrum:
    return Spectrum(GRID * u.um, data * u.Jy, uncertainty=np.full(GRID.size, SIGMA) * u.Jy)


def problem(*, data: np.ndarray = DATA, label: str = "spec", **model: Any) -> FittingProblem:
    return FittingProblem(Line(**model), [Dataset(observed(data), label=label)], seed=SEED)


def conjugate(data: np.ndarray = DATA, **fixed: float) -> tuple[float, np.ndarray, np.ndarray]:
    """The exact log-evidence, posterior mean and covariance of the free parameters."""
    columns = {"slope": GRID, "offset": np.ones_like(GRID)}
    free = [name for name in columns if name not in fixed]
    residual = data - sum((columns[name] * value for name, value in fixed.items()), np.zeros(20))
    design = np.stack([columns[name] for name in free], axis=1)
    mean = np.array([PRIOR[name][0] for name in free])
    precision = np.diag([PRIOR[name][1] ** -2 for name in free])
    marginal = SIGMA**2 * np.eye(GRID.size) + design @ np.linalg.inv(precision) @ design.T
    log_evidence = st.multivariate_normal(design @ mean, marginal).logpdf(residual)
    covariance = np.linalg.inv(precision + design.T @ design / SIGMA**2)
    centre = covariance @ (precision @ mean + design.T @ residual / SIGMA**2)
    return float(log_evidence), centre, covariance


def exact_run(
    target: FittingProblem, *, draws: int = 2000, seed: int = 1, scale: float = 1.0, **fixed: float
) -> Any:
    """A run whose draws come from the closed-form posterior (times *scale* in width)."""
    _, centre, covariance = conjugate(**fixed)
    rng = np.random.default_rng(seed)
    theta = rng.multivariate_normal(centre, scale**2 * covariance, size=(2, draws // 2))
    return emit(target, theta, [[target.evaluate(row) for row in chain] for chain in theta])


@pytest.fixture(scope="module")
def wide() -> tuple[FittingProblem, Any]:
    target = problem()
    return target, exact_run(target)


@pytest.fixture(scope="module")
def narrow() -> tuple[FittingProblem, Any]:
    target = problem(offset=0.0)
    return target, exact_run(target, offset=0.0)


def with_evidence(run: Any, value: float, error: float, method: str = "nested_sampling") -> Any:
    out = run.copy()
    out.attrs = {
        **run.attrs,
        "ampere_log_evidence": value,
        "ampere_log_evidence_err": error,
        "ampere_evidence_method": method,
    }
    return out


class TestTheTable:
    def test_the_vocabulary(self) -> None:
        assert set(EVIDENCE_METHODS) == {"nested_sampling", "bridge", "savage_dickey", "harmonic"}
        assert set(PLANNED_EVIDENCE_METHODS) == {"importance_sampling", "enfr"}

    def test_bayes_factors_and_probabilities(self, wide: Any, narrow: Any) -> None:
        table = evidence_table(
            {
                "wide": with_evidence(wide[1], -10.0, 0.3),
                "narrow": with_evidence(narrow[1], -8.0, 0.4),
            }
        )
        assert table.reference == "narrow"
        factor = table.bayes_factor("wide")
        assert factor.log_bayes_factor == pytest.approx(-2.0)
        assert factor.log_bayes_factor_err == pytest.approx(0.5)
        assert table.bayes_factor("narrow", "wide").log_bayes_factor == pytest.approx(2.0)
        assert table.bayes_factor("narrow").log_bayes_factor_err == 0.0
        p = 1.0 / (1.0 + math.exp(-2.0))
        assert table.probabilities["narrow"] == pytest.approx(p)
        # Two models: dp = p (1 - p) d(ln BF).
        assert table.probability_errors["narrow"] == pytest.approx(p * (1 - p) * 0.5)
        assert table.probability_errors["wide"] == pytest.approx(p * (1 - p) * 0.5)

    def test_prior_probabilities_enter(self, wide: Any, narrow: Any) -> None:
        runs = {"a": with_evidence(wide[1], 0.0, 0.1), "b": with_evidence(narrow[1], 0.0, 0.1)}
        table = evidence_table(runs, prior_probabilities={"a": 3.0, "b": 1.0})
        assert table.probabilities["a"] == pytest.approx(0.75)
        with pytest.raises(ResultsError, match="one for each"):
            evidence_table(runs, prior_probabilities={"a": 1.0})
        with pytest.raises(ResultsError, match="positive"):
            evidence_table(runs, prior_probabilities={"a": 1.0, "b": 0.0})

    def test_the_method_is_rendered_beside_the_value(self, wide: Any, narrow: Any) -> None:
        text = str(
            evidence_table(
                {
                    "wide": with_evidence(wide[1], -1.25, 0.3),
                    "narrow": with_evidence(narrow[1], -8.0, 0.4, "bridge"),
                }
            )
        )
        row = next(line for line in text.splitlines() if line.startswith("narrow"))
        assert row.split()[1:4] == ["-8.000", "0.400", "bridge"]
        assert "nested_sampling" in text

    def test_very_different_evidences_do_not_overflow(self, wide: Any, narrow: Any) -> None:
        table = evidence_table(
            {"a": with_evidence(wide[1], 1e5, 0.1), "b": with_evidence(narrow[1], -1e5, 0.1)}
        )
        assert dict(table.probabilities) == {"a": 1.0, "b": 0.0}

    def test_other_data_are_refused_naming_the_runs_and_the_dataset(self, wide: Any) -> None:
        other = problem(data=DATA + 0.1)
        runs = {
            "first": with_evidence(wide[1], 0.0, 0.1),
            "second": with_evidence(exact_run(other, draws=20), 0.0, 0.1),
        }
        with pytest.raises(ResultsError, match=r"'first' and 'second'.*'spec'"):
            evidence_table(runs)

    def test_a_relabelled_dataset_is_refused(self, wide: Any) -> None:
        other = with_evidence(exact_run(problem(label="flux"), draws=20), 0.0, 0.1)
        with pytest.raises(ResultsError, match=r"'flux' .in only one"):
            evidence_table({"a": with_evidence(wide[1], 0.0, 0.1), "b": other})

    def test_a_run_without_evidence_is_refused_by_name(self, wide: Any, narrow: Any) -> None:
        with pytest.raises(ResultsError, match=r"run 'bare' carries no evidence.*bridge_evidence"):
            evidence_table({"ok": with_evidence(wide[1], 0.0, 0.1), "bare": narrow[1]})

    def test_a_non_finite_evidence_is_refused(self, wide: Any) -> None:
        with pytest.raises(ResultsError, match="cannot be compared"):
            evidence_table({"a": with_evidence(wide[1], 0.0, math.nan)})

    def test_an_unknown_method_and_a_repeated_problem_warn(self, wide: Any) -> None:
        with pytest.warns(ResultsWarning, match=r"does not know.*'guess'"):
            evidence_table({"a": with_evidence(wide[1], 0.0, 0.1, "guess")})
        with pytest.warns(ResultsWarning, match="'a' and 'b' are over the same problem"):
            evidence_table(
                {"a": with_evidence(wide[1], 0.0, 0.1), "b": with_evidence(wide[1], 1.0, 0.1)}
            )


def solver_run(solver: Any, *, draws: int = 2000, **model: Any) -> tuple[FittingProblem, Any]:
    """A problem under *solver*, and a short run over it."""
    noise = GaussianProcessNoise(Matern32(0.3, 1.0), solver=solver)
    dataset = Dataset(observed(), label="spec", likelihood=Likelihood(GaussianFamily(), noise))
    target = FittingProblem(Line(**model), [dataset], seed=SEED)
    return target, exact_run(target, draws=draws, **model)


def with_solver(solver: Any, *, value: float = -3.0, **model: Any) -> Any:
    """A short run under *solver*, with an evidence as a nested engine records it."""
    return with_evidence(solver_run(solver, draws=20, **model)[1], value, 0.1)


#: What the table printed before the mark existed, which a table without one still must.
EXACT_TABLE = """\
========  ======  =====  ===============  ======  =====  ===================
model     ln Z    error  method           ln BF   error  probability
========  ======  =====  ===============  ======  =====  ===================
wide      -1.250  0.300  nested_sampling  +0.000  0.000  0.684 +/- 0.07
narrow    -8.000  0.400  bridge           -6.750  0.500  0.000801 +/- 0.0004
dense     -3.000  0.100  nested_sampling  -1.750  0.316  0.119 +/- 0.03
quasisep  -2.500  0.100  nested_sampling  -1.250  0.316  0.196 +/- 0.04
========  ======  =====  ===============  ======  =====  ==================="""


class TestAnApproximateSolverIsMarked:
    """The mark comes from what each run records of its solver."""

    FOOTNOTE = "* likelihood evaluated with an approximate GP solver ({}): ln Z is the "

    def test_exact_solvers_leave_the_table_as_it_was(self, wide: Any, narrow: Any) -> None:
        runs = {
            "wide": with_evidence(wide[1], -1.25, 0.3),
            "narrow": with_evidence(narrow[1], -8.0, 0.4, "bridge"),
            "dense": with_solver(DenseGP()),
            "quasisep": with_solver(QuasisepGP(), value=-2.5),
        }
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResultsWarning)
            table = evidence_table(runs)
        assert dict(table.notes) == {}
        assert str(table) == EXACT_TABLE

    def test_a_mixed_table_warns_and_is_marked(self, wide: Any) -> None:
        runs = {
            "rigid": with_evidence(wide[1], -4.0, 0.1),
            "flexible": with_solver(HilbertSpaceGP(basis_size=16)),
        }
        with pytest.warns(ResultsWarning, match=r"'flexible' \(HilbertSpaceGP\).*Refit") as caught:
            table = evidence_table(runs)
        assert len(caught) == 1
        assert "'rigid'" not in str(caught[0].message)
        lines = str(table).splitlines()
        assert [line.split()[3] for line in lines[3:5]] == ["nested_sampling", "nested_sampling*"]
        assert lines[-1] == self.FOOTNOTE.format("HilbertSpaceGP") + "approximation's."
        assert lines[-2] == "" and lines[-3] == lines[0]
        assert list(table.notes) == ["flexible"]
        assert "HilbertSpaceGP" in table.notes["flexible"]

    def test_a_marked_table_can_be_pasted_into_a_page(self) -> None:
        core = pytest.importorskip("docutils.core")
        table = evidence_table({"flexible": with_solver(HilbertSpaceGP(basis_size=16))})
        page = core.publish_doctree(str(table), settings_overrides={"halt_level": 2})
        assert "table" in [node.tagname for node in page.children]

    def test_one_shared_approximation_is_marked_without_a_warning(self) -> None:
        free = with_solver(HilbertSpaceGP(basis_size=16))
        fixed = with_solver(HilbertSpaceGP(basis_size=16), offset=0.0)
        finer = with_solver(HilbertSpaceGP(basis_size=32), offset=0.0)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResultsWarning)
            same = evidence_table({"free": free, "fixed": fixed})
        assert set(same.notes) == {"free", "fixed"}
        assert str(same).count("nested_sampling*") == 2
        assert str(same).count("approximate GP solver") == 1
        with pytest.warns(ResultsWarning, match=r"'free'.*'fixed'.*same approximation"):
            evidence_table({"free": free, "fixed": finer})

    def test_a_bridge_on_an_approximate_run_warns_and_is_marked(self, wide: Any) -> None:
        target, run = solver_run(HilbertSpaceGP(basis_size=16))
        with pytest.warns(ResultsWarning, match=r"approximate GP solver \(HilbertSpaceGP\).*Refit"):
            bare = bridge_evidence(run, target, proposal_draws=500)
        attached = attach_evidence(run.copy(), bare)
        rigid = with_evidence(wide[1], -4.0, 0.1)
        for entry in (bare, attached):
            with pytest.warns(ResultsWarning, match=r"'flexible' \(HilbertSpaceGP\)") as caught:
                table = evidence_table({"rigid": rigid, "flexible": entry})
            assert len(caught) == 1
            assert "bridge*" in str(table)
            assert str(table).splitlines()[-1].startswith(self.FOOTNOTE.format("HilbertSpaceGP"))
            assert list(table.notes) == ["flexible"]
        fixed = with_solver(HilbertSpaceGP(basis_size=16), offset=0.0)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResultsWarning)
            shared = evidence_table({"free": bare, "fixed": fixed})
        assert set(shared.notes) == {"free", "fixed"}

    def test_a_bridge_on_an_exact_run_is_silent_and_unmarked(self) -> None:
        target, run = solver_run(DenseGP())
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResultsWarning)
            bare = bridge_evidence(run, target, proposal_draws=500)
            table = evidence_table({"dense": bare})
        assert not table.notes and "*" not in str(table)

    def test_a_savage_dickey_evidence_is_marked(self) -> None:
        target, run = solver_run(HilbertSpaceGP(basis_size=16), draws=2000)
        narrow, _ = solver_run(HilbertSpaceGP(basis_size=16), offset=0.0)
        with pytest.warns(ResultsWarning, match=r"HilbertSpaceGP.*Savage-Dickey ratio"):
            ratio = savage_dickey(run, target, narrow)
        wider = with_evidence(run, -3.0, 0.1)
        assert list(evidence_table({"narrow": ratio.evidence(wider)}).notes) == ["narrow"]

    def test_an_evidence_built_by_hand_is_not_marked(self) -> None:
        traced = Evidence.from_run(with_solver(HilbertSpaceGP(basis_size=16)))
        assert evidence_table({"a": traced}).notes
        by_hand = Evidence(
            traced.log_evidence,
            traced.log_evidence_err,
            traced.method,
            traced.data_hash,
            traced.data_hashes,
            traced.problem_hash,
        )
        assert not evidence_table({"a": by_hand}).notes


class TestAttaching:
    def test_an_attached_evidence_survives_netcdf(self, wide: Any, tmp_path: Any) -> None:
        source = Evidence.from_run(with_evidence(wide[1], -3.0, 0.2, "bridge"))
        run = attach_evidence(wide[1].copy(), source)
        to_netcdf(run, tmp_path / "run.nc")
        assert Evidence.from_run(from_netcdf(tmp_path / "run.nc")) == source

    def test_refusals(self, wide: Any, narrow: Any) -> None:
        run = with_evidence(wide[1], -3.0, 0.2)
        evidence = Evidence.from_run(run)
        with pytest.raises(ResultsError, match="overwrite=True"):
            attach_evidence(run, evidence)
        with pytest.raises(ResultsError, match="different problem"):
            attach_evidence(narrow[1].copy(), evidence)
        with pytest.raises(ResultsError, match=r"'guess'.*nested_sampling, bridge.*enfr"):
            attach_evidence(wide[1].copy(), dataclasses.replace(evidence, method="guess"))

    def test_a_replaced_evidence_is_kept(self, wide: Any, tmp_path: Any) -> None:
        bare = attach_evidence(wide[1].copy(), Evidence.from_run(with_evidence(wide[1], -3.0, 0.2)))
        assert not [name for name in bare.attrs if "evidence_previous" in name]
        run = with_evidence(wide[1], -3.0, 0.2)
        assert "ampere_evidence_source" not in run.attrs
        better = dataclasses.replace(
            Evidence.from_run(run), log_evidence=-3.1, log_evidence_err=0.01, method="bridge"
        )
        to_netcdf(attach_evidence(run, better, overwrite=True), tmp_path / "run.nc")
        attrs = from_netcdf(tmp_path / "run.nc").attrs
        assert Evidence.from_run(from_netcdf(tmp_path / "run.nc")) == better
        assert attrs["ampere_evidence_previous_log_evidence"] == -3.0
        assert attrs["ampere_evidence_previous_log_evidence_err"] == 0.2
        assert attrs["ampere_evidence_previous_method"] == "nested_sampling"
        assert attrs["ampere_evidence_source"] == "ampere.results.attach_evidence"


class Bounded(Model):
    """One parameter with a uniform prior: a sigmoid Jacobian and a truncated posterior."""

    def __init__(self) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        self.register_parameter(Parameter("slope", st.uniform(1.9, 0.6)))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, c["slope"] * c["x"] * u.Jy)


def strip(run: Any, *names: str) -> Any:
    out = run.copy()
    out["sample_stats"] = run["sample_stats"].dataset.drop_vars(list(names))
    return out


class TestTheBridge:
    def test_the_conjugate_evidence(self, wide: Any, narrow: Any) -> None:
        for (target, run), fixed in ((wide, {}), (narrow, {"offset": 0.0})):
            result = bridge_evidence(run, target, rng=np.random.default_rng(3))
            exact = conjugate(**fixed)[0]
            # The proposal is nearly the posterior itself here, so the error is tiny.
            assert 0.0 < result.log_evidence_err < 0.02
            assert abs(result.log_evidence - exact) < 4.0 * result.log_evidence_err
            assert result.method == "bridge"

    def test_the_error_describes_the_scatter(self) -> None:
        """Forty independent runs: the pulls have unit width, and no bias."""
        target = problem()
        exact = conjugate()[0]
        pulls = []
        for seed in range(40):
            run = exact_run(target, draws=400, seed=seed)
            result = bridge_evidence(run, target, rng=np.random.default_rng(1000 + seed))
            pulls.append((result.log_evidence - exact) / result.log_evidence_err)
        assert 0.7 < np.sqrt(np.mean(np.square(pulls))) < 1.4
        assert abs(np.mean(pulls)) < 3.0 / math.sqrt(40)

    def test_a_bounded_prior(self) -> None:
        """The Jacobian: a truncated normal posterior against quadrature."""
        target = FittingProblem(Bounded(), [Dataset(observed(), label="spec")], seed=SEED)
        nodes = np.linspace(1.9, 2.5, 4001)
        log_p = np.array([target.log_prob([node]) for node in nodes])
        density = np.exp(log_p - log_p.max())
        exact = math.log(np.trapezoid(density, nodes)) + log_p.max()
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]))])
        uniform = np.random.default_rng(5).uniform(size=(2, 1000))
        theta = np.interp(uniform, cdf / cdf[-1], nodes)[..., None]
        run = emit(target, theta, [[target.evaluate(row) for row in chain] for chain in theta])
        result = bridge_evidence(run, target, rng=np.random.default_rng(6))
        assert result.log_evidence_err < 0.1
        assert abs(result.log_evidence - exact) < 4.0 * result.log_evidence_err

    def test_repeated_draws_are_not_counted_as_independent(self) -> None:
        """A nested engine's equal-weight draws repeat; the error must know."""
        target = problem()
        run = exact_run(target, draws=400)
        theta = np.stack(
            [run["posterior"][f"model.{name}"].values for name in ("slope", "offset")], axis=-1
        ).reshape(-1, 2)
        repeated = theta[np.random.default_rng(7).integers(0, len(theta), 4000)][None]
        fat = emit(target, repeated, [[target.evaluate(row) for row in repeated[0]]])
        result = bridge_evidence(fat, target, rng=np.random.default_rng(8))
        assert result.n_posterior == 2000
        assert result.n_effective < 400

    def test_the_harmonic_slot_points_here(self, wide: Any) -> None:
        with pytest.raises(ResultsError, match=r"'compare' extra.*bridge_evidence"):
            harmonic_evidence(wide[1], wide[0])

    def test_it_enters_the_table(self, wide: Any, narrow: Any) -> None:
        table = evidence_table(
            {
                name: bridge_evidence(run, target)
                for name, (target, run) in {"wide": wide, "narrow": narrow}.items()
            }
        )
        factor = table.bayes_factor("wide", "narrow")
        exact = conjugate()[0] - conjugate(offset=0.0)[0]
        assert abs(factor.log_bayes_factor - exact) < 4.0 * factor.log_bayes_factor_err

    def test_refusals_name_what_is_missing(self, wide: Any, narrow: Any) -> None:
        target, run = wide
        with pytest.raises(ResultsError, match="different problem"):
            bridge_evidence(run, narrow[0])
        with pytest.raises(ResultsError, match=r"lacks log_likelihood.*emit"):
            bridge_evidence(strip(run, "log_likelihood"), target)
        unscored = run.copy()
        unscored.attrs = {**run.attrs, "ampere_sbi_scored": 0}
        with pytest.raises(ResultsError, match="score=True"):
            bridge_evidence(unscored, target)
        approximate = run.copy()
        approximate.attrs = {**run.attrs, "ampere_approximation": "laplace"}
        with pytest.raises(ResultsError, match=r"laplace.*exact sampler"):
            bridge_evidence(approximate, target)
        with pytest.raises(ResultsError, match="too few"):
            bridge_evidence(exact_run(target, draws=20), target)

    def test_unadjusted_draws_warn(self, wide: Any) -> None:
        """What BlackjaxEngine records of an MCLMC run."""
        target, run = wide
        unadjusted = run.copy()
        unadjusted.attrs = {**run.attrs, "ampere_blackjax_adjusted": 0}
        with pytest.warns(ResultsWarning, match=r"bridge sampling.*unadjusted.*MCLMC"):
            bridge_evidence(unadjusted, target)
        with pytest.warns(ResultsWarning, match=r"Savage-Dickey.*unadjusted.*MCLMC"):
            savage_dickey(unadjusted, target, problem(offset=0.2))

    def test_a_proposal_that_often_misses_warns(self) -> None:
        """The model fails over part of the space, where the proposal still goes."""
        target = FittingProblem(
            Failing(),
            [Dataset(observed(), label="spec")],
            seed=SEED,
            simulator_failures=(FloatingPointError,),
        )
        _, centre, covariance = conjugate()
        draws = np.random.default_rng(4).multivariate_normal(centre, covariance, size=4000)
        kept = draws[draws[:, 1] < 0.7][:1000].reshape(2, 500, 2)
        with pytest.warns(ResultsWarning, match=r"no posterior density.*failure_summary"):
            result = bridge_evidence(emitted(target, kept), target)
        assert result.n_outside > 0.05 * result.n_proposal

    def test_the_refusal_counts_distinct_draws(self, wide: Any) -> None:
        target, _ = wide
        _, centre, covariance = conjugate()
        few = np.random.default_rng(4).multivariate_normal(centre, covariance, size=5)
        with pytest.raises(ResultsError, match=r"5 distinct draw.s. are too few"):
            bridge_evidence(emitted(target, np.tile(few, (40, 1))[None]), target)

    def test_a_rejected_draw_is_refused(self, wide: Any) -> None:
        target, run = wide
        spoiled = run.copy()
        stats = run["sample_stats"].dataset.copy(deep=True)
        stats["log_prior"][0, 3] = -np.inf
        spoiled["sample_stats"] = stats
        with pytest.raises(ResultsError, match=r"1 stored draw.*burn-in"):
            bridge_evidence(spoiled, target)


class Failing(Line):
    """:class:`Line`, with no prediction for an offset above the posterior's centre."""

    def evaluate(self, **values: Any) -> Spectrum:
        if self.context(values)["offset"] > 0.7:
            raise FloatingPointError("no prediction for so large an offset")
        return super().evaluate(**values)


class Tilted(Line):
    """:class:`Line` with another likelihood: the same names, not nested."""

    def evaluate(self, **values: Any) -> Spectrum:
        base = super().evaluate(**values)
        return base.with_values(np.asarray(base.values) * 1.01)


class NoOffset(Model):
    """:class:`Line` without the offset, rather than with it fixed."""

    def __init__(self) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        self.register_parameter(Parameter("slope", st.norm(*PRIOR["slope"])))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, c["slope"] * c["x"] * u.Jy)


class TestSavageDickey:
    @pytest.mark.parametrize("value", [0.7, 0.2, 0.0])
    def test_the_conjugate_ratio(self, wide: Any, value: float) -> None:
        target, run = wide
        result = savage_dickey(run, target, problem(offset=value))
        exact = conjugate(offset=value)[0] - conjugate()[0]
        assert result.fixed == {"model.offset": value}
        assert result.log_prior_density == pytest.approx(st.norm(*PRIOR["offset"]).logpdf(value))
        assert result.log_bayes_factor_err < 0.25
        assert abs(result.log_bayes_factor - exact) < 4.0 * result.log_bayes_factor_err

    def test_the_error_describes_the_scatter(self) -> None:
        """Forty independent runs: the error is neither too small nor padded."""
        target, nested = problem(), problem(offset=0.0)
        exact = conjugate(offset=0.0)[0] - conjugate()[0]
        pulls = []
        for seed in range(40):
            # The value is two standard deviations out: 1000 draws leave 27 to 53
            # effective ones near it, on both sides of the refusal floor.
            result = savage_dickey(exact_run(target, draws=2000, seed=seed), target, nested)
            pulls.append((result.log_bayes_factor - exact) / result.log_bayes_factor_err)
        assert 0.5 < np.sqrt(np.mean(np.square(pulls))) < 1.4

    def test_a_logarithmic_coordinate(self) -> None:
        """A positive prior: the ratio must not depend on the Jacobian of the map."""
        prior = st.lognorm(0.5, scale=2.0)
        target = problem(slope=prior, offset=0.0)
        nested = problem(slope=1.95, offset=0.0)
        nodes = np.linspace(1.0, 3.0, 8001)
        log_p = np.array([target.log_prob([node]) for node in nodes])
        density = np.exp(log_p - log_p.max())
        log_z = math.log(np.trapezoid(density, nodes)) + log_p.max()
        cdf = np.cumsum(density)
        uniform = np.random.default_rng(9).uniform(size=(2, 2000))
        theta = np.interp(uniform, cdf / cdf[-1], nodes)[..., None]
        run = emit(target, theta, [[target.evaluate(row) for row in chain] for chain in theta])
        result = savage_dickey(run, target, nested)
        exact = nested_log_likelihood(nested) - log_z
        assert abs(result.log_bayes_factor - exact) < 4.0 * result.log_bayes_factor_err

    def test_the_narrow_evidence_enters_the_table(self, wide: Any) -> None:
        target, run = wide
        ratio = savage_dickey(run, target, problem(offset=0.0))
        wide_run = with_evidence(run, conjugate()[0], 0.05)
        table = evidence_table({"wide": wide_run, "narrow": ratio.evidence(wide_run)})
        assert table.evidences["narrow"].method == "savage_dickey"
        factor = table.bayes_factor("narrow", "wide")
        assert factor.log_bayes_factor == pytest.approx(ratio.log_bayes_factor)
        with pytest.raises(ResultsError, match="not the wider model's"):
            ratio.evidence(ratio.evidence(wide_run))

    def test_a_parameter_the_narrow_model_lacks(self, wide: Any) -> None:
        target, run = wide
        lacking = FittingProblem(NoOffset(), [Dataset(observed(), label="spec")], seed=SEED)
        with pytest.raises(ResultsError, match=r"at=\{'model.offset': value\}"):
            savage_dickey(run, target, lacking)
        given = savage_dickey(run, target, lacking, at={"model.offset": 0.0})
        fixed = savage_dickey(run, target, problem(offset=0.0))
        assert given.log_bayes_factor == pytest.approx(fixed.log_bayes_factor)
        with pytest.raises(ResultsError, match="not nested"):
            savage_dickey(run, target, lacking, at={"model.offset": 0.5})

    def test_what_is_not_nested_is_refused(self, wide: Any) -> None:
        target, run = wide
        tilted = FittingProblem(Tilted(offset=0.0), [Dataset(observed(), label="spec")], seed=SEED)
        with pytest.raises(ResultsError, match=r"not nested.*likelihoods differ"):
            savage_dickey(run, target, tilted)
        with pytest.raises(ResultsError, match=r"not nested.*priors differ"):
            savage_dickey(run, target, problem(slope=st.norm(1.5, 2.0), offset=0.0))
        with pytest.raises(ResultsError, match=r"different data.*'spec'"):
            savage_dickey(run, target, problem(data=DATA + 0.1, offset=0.0))
        with pytest.raises(ResultsError, match="nothing to test"):
            savage_dickey(run, target, problem())

    def test_a_value_no_draw_reaches_is_refused(self, wide: Any) -> None:
        target, run = wide
        with pytest.raises(ResultsError, match=r"effective draw.*bridge_evidence"):
            savage_dickey(run, target, problem(offset=4.0))

    def test_a_value_on_or_beyond_the_edge_of_the_prior(self) -> None:
        target = problem(slope=st.uniform(1.0, 2.0), offset=0.0)
        rng = np.random.default_rng(2)
        theta = rng.normal(2.05, 0.05, size=(2, 200, 1))
        run = emit(target, theta, [[target.evaluate(row) for row in chain] for chain in theta])
        # The edge itself is estimated now, but no draw is near this one.
        with pytest.raises(ResultsError, match=r"only 0\.0 effective draw"):
            savage_dickey(run, target, problem(slope=1.0, offset=0.0))
        with pytest.raises(ResultsError, match="no finite density"):
            savage_dickey(run, target, problem(slope=0.5, offset=0.0))


class EdgeExact:
    """:class:`Line` with a bounded prior on its offset, by quadrature over the offset.

    The slope, a nuisance here, is integrated in closed form at each offset. The
    data are shifted so that, were the offset unbounded, its posterior would centre
    *widths* of its own standard deviations inside the edge (outside, if negative).
    """

    def __init__(self, prior: Any, widths: float, *, edge: float = 0.0, side: int = 1) -> None:
        self.prior, self.edge = prior, edge
        _, (_, centre), covariance = conjugate()
        width = math.sqrt(covariance[1, 1])
        per_shift = conjugate(DATA + 1.0)[1][1] - centre
        self.data = DATA + (edge + side * widths * width - centre) / per_shift
        inward = np.concatenate([[0.0], np.geomspace(1e-5, 1.0, 4000)])
        nodes = edge + side * 12.0 * width * inward
        log_z = np.array([conjugate(self.data, offset=node)[0] for node in nodes])
        density = np.exp(log_z - log_z[0]) * prior.pdf(nodes)
        steps = 0.5 * (density[1:] + density[:-1]) * np.abs(np.diff(nodes))
        self.nodes, self.cdf = nodes, np.concatenate([[0.0], np.cumsum(steps)])
        self.log_bayes_factor = -math.log(self.cdf[-1])
        self.target = problem(data=self.data, offset=prior)
        self.narrow = problem(data=self.data, offset=edge)

    def run(self, seed: int, draws: int = 1000, *, rho: float = 0.0) -> Any:
        """A run of draws from the exact posterior, each with correlation *rho* to the last."""
        rng = np.random.default_rng(seed)
        steps = rng.normal(size=(2, draws // 2))
        steps[:, 1:] *= math.sqrt(1.0 - rho**2)
        return drawn(self.target, self.at(ndtr(lfilter([1.0], [1.0, -rho], steps, axis=1)), rng))

    def at(self, uniform: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        """Draws whose offsets are these quantiles of the exact posterior."""
        offset = np.interp(uniform, self.cdf / self.cdf[-1], self.nodes)
        # The slope given the offset is normal, with a mean linear in the offset.
        _, at_zero, variance = conjugate(self.data, offset=0.0)
        per_offset = conjugate(self.data, offset=1.0)[1] - at_zero
        slope = (
            at_zero
            + per_offset * offset
            + math.sqrt(variance[0, 0]) * rng.normal(size=offset.shape)
        )
        return np.stack([slope, offset], axis=-1)

    def ratio(self, seed: int, draws: int = 1000, *, rho: float = 0.0) -> Any:
        return savage_dickey(self.run(seed, draws, rho=rho), self.target, self.narrow)


def drawn(target: FittingProblem, theta: np.ndarray) -> Any:
    """A run of these draws. Savage-Dickey reads no stored likelihood, so one serves for all."""
    one = target.evaluate(theta[0, 0])
    return emit(target, theta, [[one] * theta.shape[1]] * theta.shape[0])


HALF_NORMAL = st.halfnorm(0.0, 1.0)


class TestSavageDickeyAtAPriorsEdge:
    def test_the_quadrature_is_the_closed_form(self) -> None:
        """Twice a normal prior, cut at zero: the evidence is known without a grid."""
        exact = EdgeExact(HALF_NORMAL, 0.7)
        log_z, centre, covariance = conjugate(exact.data)
        wide = log_z + math.log(2.0 * ndtr(centre[1] / math.sqrt(covariance[1, 1])))
        narrow = conjugate(exact.data, offset=0.0)[0]
        assert exact.log_bayes_factor == pytest.approx(narrow - wide, abs=1e-5)

    @pytest.mark.parametrize(
        ("prior", "edge", "widths", "draws", "rho"),
        [
            (HALF_NORMAL, 0.0, 0.0, 1000, 0.0),
            (HALF_NORMAL, 0.0, -3.0, 1000, 0.0),
            (HALF_NORMAL, 0.0, 1.5, 1000, 0.0),
            (HALF_NORMAL, 0.0, 0.0, 4000, 0.8),
        ],
        ids=["flat", "falling steeply", "rising steeply", "correlated draws"],
    )
    def test_the_error_describes_the_scatter(
        self, prior: Any, edge: float, widths: float, draws: int, rho: float
    ) -> None:
        """Forty runs of an amplitude fixed at the lower edge of its prior."""
        exact = EdgeExact(prior, widths, edge=edge)
        pulls = []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for seed in range(40):
                result = exact.ratio(seed, draws, rho=rho)
                pulls.append(
                    (result.log_bayes_factor - exact.log_bayes_factor) / result.log_bayes_factor_err
                )
        assert 0.7 < np.sqrt(np.mean(np.square(pulls))) < 1.4
        assert abs(np.mean(pulls)) < 0.5
        # An edge has all its draws on one side, which must not be what warns.
        assert sum(w.category is ResultsWarning for w in caught) <= 4

    def test_correlated_draws_count_for_less(self) -> None:
        """At a correlation of 0.8 a draw is worth a ninth of one: so is each near the edge."""
        exact = EdgeExact(HALF_NORMAL, 0.0)
        near = [
            np.median([exact.ratio(s, 4000, rho=r).n_effective for s in range(5)])
            for r in (0.0, 0.8)
        ]
        assert near[1] < 0.4 * near[0]

    def test_the_sampling_error_is_the_corrected_estimates(self) -> None:
        """The correction adds noise: its two bandwidths' estimates are not one's."""
        exact = EdgeExact(HALF_NORMAL, 0.0)
        results = [exact.ratio(seed) for seed in range(200)]
        scatter = np.std([r.log_bayes_factor for r in results])
        assert 0.85 < scatter / np.mean([r.sampling_err for r in results]) < 1.15

    def test_the_correction_takes_the_bias_out(self) -> None:
        """Draws at the posterior's own quantiles have no noise, only the kernel's bias."""
        exact = EdgeExact(HALF_NORMAL, 0.0)
        rng = np.random.default_rng(0)
        uniform = rng.permutation((np.arange(4000) + 0.5) / 4000).reshape(2, 2000)
        result = savage_dickey(
            drawn(exact.target, exact.at(uniform, rng)), exact.target, exact.narrow
        )
        assert abs(result.log_bayes_factor - exact.log_bayes_factor) < 0.5 * result.smoothing_err

    def test_a_likelihood_almost_zero_at_the_edge_warns(self) -> None:
        """One count over a small known background: the smoothing outweighs the sampling."""
        grid = np.linspace(0.0, 8.0, 8001)
        cdf = np.cumsum((grid + 0.05) * np.exp(-0.5 * grid**2))
        uniform = np.random.default_rng(0).uniform(size=(2, 4000))
        theta = np.stack([uniform, np.interp(uniform[::-1], cdf / cdf[-1], grid)], axis=-1)
        target = problem(offset=st.halfnorm(0.0, 3.0))
        with pytest.warns(ResultsWarning, match="smoothing part"):
            savage_dickey(drawn(target, theta), target, problem(offset=0.0))

    def test_a_steep_prior_warns_by_name(self) -> None:
        """The 1/x of a log-uniform prior is steeper at its edge than the fit can follow."""
        exact = EdgeExact(st.loguniform(0.01, 10.0), 0.0, edge=0.01)
        with pytest.warns(ResultsWarning, match=r"prior's log density changes by.*logarithm") as w:
            result = exact.ratio(0)
        assert not any("for longer" in str(warning.message) for warning in w)
        assert result.log_bayes_factor < exact.log_bayes_factor - 2.0 * result.log_bayes_factor_err

    def test_the_remedy_for_a_steep_prior(self) -> None:
        """In the logarithm the same prior is uniform and the ratio right."""
        exact = EdgeExact(st.loguniform(0.01, 10.0), 0.0, edge=0.01)

        class Logarithmic(Line):
            def evaluate(self, **values: Any) -> Spectrum:
                c = self.context(values)
                return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + np.exp(c["offset"])) * u.Jy)

        def logarithmic(offset: Any) -> FittingProblem:
            datasets = [Dataset(observed(exact.data), label="spec")]
            return FittingProblem(Logarithmic(offset=offset), datasets, seed=SEED)

        low, high = math.log(0.01), math.log(10.0)
        target, narrow = logarithmic(st.uniform(low, high - low)), logarithmic(low)
        pulls = []
        for seed in range(20):
            rng = np.random.default_rng(seed)
            theta = exact.at(rng.uniform(size=(2, 500)), rng)
            theta[..., 1] = np.log(theta[..., 1])
            result = savage_dickey(drawn(target, theta), target, narrow)
            pulls.append(
                (result.log_bayes_factor - exact.log_bayes_factor) / result.log_bayes_factor_err
            )
        assert np.sqrt(np.mean(np.square(pulls))) < 1.5

    def test_the_parts_of_the_result(self) -> None:
        exact = EdgeExact(HALF_NORMAL, 0.0)
        result = exact.ratio(3)
        assert result.fixed == {"model.offset": 0.0}
        assert result.log_prior_density == pytest.approx(HALF_NORMAL.logpdf(0.0))
        assert result.log_bayes_factor == pytest.approx(
            result.log_posterior_density - result.log_prior_density
        )
        assert result.log_bayes_factor_err == pytest.approx(
            math.hypot(result.sampling_err, result.smoothing_err)
        )

    def test_an_upper_edge(self) -> None:
        exact = EdgeExact(st.uniform(-1.0, 1.0), 0.5, side=-1)
        result = exact.ratio(4, draws=2000)
        assert result.log_bayes_factor_err < 0.2
        assert abs(result.log_bayes_factor - exact.log_bayes_factor) < (
            4.0 * result.log_bayes_factor_err
        )

    @pytest.mark.parametrize(
        ("prior", "why"),
        [
            (st.lognorm(0.5), "density is zero"),
            (st.gamma(1.5), "density is zero"),
            (st.invgamma(2.0), "density is zero"),
            (st.gamma(0.5), "density is unbounded"),
        ],
    )
    def test_a_prior_without_a_density_at_its_edge_is_refused(self, prior: Any, why: str) -> None:
        target = problem(offset=prior)
        theta = np.random.default_rng(1).uniform(0.1, 1.0, size=(2, 50, 2))
        with pytest.raises(ResultsError, match=rf"'model.offset'.*edge.*{why}.*bridge_evidence"):
            savage_dickey(emitted(target, theta), target, problem(offset=0.0))

    def test_a_prior_that_leaves_its_own_edge_out_is_refused(self) -> None:
        """scipy puts 0.1 + 0.2 in this support and, by rounding, no density there."""
        prior = st.uniform(0.1, 0.2)
        edge = float(prior.support()[1])
        assert prior.logpdf(edge) == -math.inf
        target = problem(offset=prior)
        theta = np.random.default_rng(1).uniform(0.1, 0.3, size=(2, 50, 2))
        with pytest.raises(ResultsError, match="not its limit from inside"):
            savage_dickey(emitted(target, theta), target, problem(offset=edge))

    def test_an_edge_missed_by_rounding_is_the_edge(self) -> None:
        """0.1 + 0.2 is not 0.3, but a value of 0.3 is at the end of this prior."""
        exact = EdgeExact(st.uniform(0.1, 0.2), 0.0, edge=float(np.nextafter(0.3, 1.0)), side=-1)
        exact.narrow = problem(data=exact.data, offset=0.3)
        assert exact.prior.support()[1] != 0.3
        result = exact.ratio(0)
        assert result.fixed == {"model.offset": 0.3}
        assert abs(result.log_bayes_factor - exact.log_bayes_factor) < (
            4.0 * result.log_bayes_factor_err
        )

    def test_a_value_beside_the_edge_is_sent_to_it(self) -> None:
        exact = EdgeExact(HALF_NORMAL, 0.0)
        with pytest.raises(ResultsError, match=r"1e-10 from the edge.*Fix it at 0\.0"):
            savage_dickey(exact.run(0), exact.target, problem(data=exact.data, offset=1e-10))

    def test_two_values_at_once_are_refused(self) -> None:
        target = problem(slope=st.halfnorm(0.0, 2.0), offset=HALF_NORMAL)
        theta = np.random.default_rng(1).uniform(0.1, 1.0, size=(2, 50, 2))
        run = emitted(target, theta)
        for slope in (0.0, 0.5):
            with pytest.raises(ResultsError, match="2 values are fixed at once"):
                savage_dickey(run, target, problem(slope=slope, offset=0.0))

    @pytest.mark.parametrize("edge", [0.0, 1e8])
    def test_a_likelihood_that_jumps_at_the_edge_is_refused(self, edge: float) -> None:
        """The narrower model agrees with the wider at the edge, but not in the limit.

        At 1e8 a step of 1e-8 of the draws' width would round to none at all.
        """

        class Jumping(Line):
            def evaluate(self, **values: Any) -> Spectrum:
                c = self.context(values)
                level = (c["offset"] - edge) + 0.1 * (c["offset"] > edge)
                return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + level) * u.Jy)

        def jumping(**model: Any) -> FittingProblem:
            return FittingProblem(Jumping(**model), [Dataset(observed(), label="spec")], seed=SEED)

        target = jumping(offset=st.halfnorm(edge, 1.0))
        theta = np.random.default_rng(1).uniform(0.1, 1.0, size=(2, 50, 2)) + np.array([0.0, edge])
        with pytest.raises(ResultsError, match="likelihood jumps"):
            savage_dickey(emitted(target, theta), target, jumping(offset=edge))

    def test_draws_on_the_edge_or_far_from_it_are_refused(self) -> None:
        target, narrow = problem(offset=HALF_NORMAL), problem(offset=0.0)
        rng = np.random.default_rng(1)
        theta = np.stack(
            [rng.normal(2.0, 0.1, size=(2, 400)), rng.normal(0.5, 0.05, size=(2, 400))], axis=-1
        )
        with pytest.raises(ResultsError, match=r"effective draw.*bridge_evidence"):
            savage_dickey(emitted(target, theta), target, narrow)
        theta[0, :3, 1] = 0.0
        with pytest.raises(ResultsError, match=r"3 draw\(s\).*exactly on the edge"):
            savage_dickey(emitted(target, theta), target, narrow)

    def test_a_cliff_near_the_edge_warns(self) -> None:
        """Half the draws within 0.2 of the edge and a drop beyond: narrower than the kernel."""
        target, narrow = problem(offset=HALF_NORMAL), problem(offset=0.0)
        for seed in range(6):
            rng = np.random.default_rng(seed)
            inner = rng.uniform(0.0, 0.2, size=(2, 500))
            outer = np.abs(rng.normal(size=(2, 500)))
            offset = np.where(rng.uniform(size=(2, 500)) < 0.5, inner, outer)
            theta = np.stack([rng.normal(2.0, 0.1, size=(2, 500)), offset], axis=-1)
            with pytest.warns(ResultsWarning, match=r"halving.*bridge_evidence"):
                savage_dickey(emitted(target, theta), target, narrow)


class Banana(Model):
    """A constant ``a + b**2``: a curved posterior, cut by the bounds of the prior on ``a``."""

    def __init__(self, a: float | None = None, b: float | None = None) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        for name, given, prior in (("a", a, st.uniform(-4.0, 8.0)), ("b", b, st.lognorm(0.5))):
            self.register_parameter(
                Parameter(name, prior)
                if given is None
                else Parameter(name, value=given, fixed=True)
            )

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, (c["a"] + c["b"] ** 2 + 0.0 * c["x"]) * u.Jy)


class BananaExact:
    """The banana by quadrature over ``b``, with ``a`` integrated in closed form."""

    data = 2.0 + np.random.default_rng(11).normal(0.0, SIGMA, GRID.size)
    mean, width = float(data.mean()), SIGMA / math.sqrt(GRID.size)
    #: The log-likelihood where ``a + b**2`` is the mean of the data.
    peak = float(st.norm(mean, SIGMA).logpdf(data).sum())
    b = np.exp(np.linspace(math.log(1e-3), math.log(40.0), 200001))

    @classmethod
    def problem(cls, **fixed: float) -> FittingProblem:
        return FittingProblem(Banana(**fixed), [Dataset(observed(cls.data), label="spec")], seed=1)

    @classmethod
    def given_b(cls, b: Any) -> Any:
        """The likelihood over its peak, averaged over the prior on ``a``."""
        centre = cls.mean - np.square(b)
        mass = ndtr((4.0 - centre) / cls.width) - ndtr((-4.0 - centre) / cls.width)
        return math.sqrt(2.0 * math.pi) * cls.width * mass / 8.0

    @classmethod
    def log_evidence(cls, **fixed: float) -> float:
        prior = st.lognorm(0.5).pdf(cls.b)
        if "b" in fixed:
            value = cls.given_b(fixed["b"])
        elif "a" in fixed:
            pull = (cls.mean - fixed["a"] - cls.b**2) / cls.width
            value = np.trapezoid(prior * np.exp(-0.5 * pull**2), cls.b)
        else:
            value = np.trapezoid(prior * cls.given_b(cls.b), cls.b)
        return cls.peak + math.log(value)

    @classmethod
    def draws(cls, rng: np.random.Generator, shape: tuple[int, ...]) -> np.ndarray:
        """Independent posterior draws of ``(a, b)``."""
        density = st.lognorm(0.5).pdf(cls.b) * cls.given_b(cls.b)
        steps = 0.5 * (density[1:] + density[:-1]) * np.diff(cls.b)
        cdf = np.concatenate([[0.0], np.cumsum(steps)])
        b = np.interp(rng.uniform(size=shape), cdf / cdf[-1], cls.b)
        centre = cls.mean - b**2
        low, high = (-4.0 - centre) / cls.width, (4.0 - centre) / cls.width
        a = st.truncnorm.rvs(low, high, loc=centre, scale=cls.width, random_state=rng)
        return np.stack([a, b], axis=-1)


def emitted(target: FittingProblem, theta: np.ndarray) -> Any:
    return emit(target, theta, [[target.evaluate(row) for row in chain] for chain in theta])


class TestSavageDickeyOnACurvedPosterior:
    @staticmethod
    def pulls(draws: int, seeds: int, **fixed: float) -> tuple[np.ndarray, list[list[str]]]:
        """(estimate - exact)/error for each seed, and what each estimate warned."""
        target, narrow = BananaExact.problem(), BananaExact.problem(**fixed)
        exact = BananaExact.log_evidence(**fixed) - BananaExact.log_evidence()
        pulls, warned = [], []
        for seed in range(seeds):
            theta = BananaExact.draws(np.random.default_rng(seed), (2, draws // 2))
            run = emitted(target, theta)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                result = savage_dickey(run, target, narrow)
            pulls.append((result.log_bayes_factor - exact) / result.log_bayes_factor_err)
            warned.append([str(w.message) for w in caught if w.category is ResultsWarning])
        return np.array(pulls), warned

    @pytest.mark.parametrize("b", [0.76, 0.98])
    def test_the_smooth_bulk_is_honest_and_quiet(self, b: float) -> None:
        pulls, warned = self.pulls(1000, 12, b=b)
        assert np.sqrt(np.mean(np.square(pulls))) < 1.8
        assert sum(map(bool, warned)) <= 2

    def test_a_cliff_warns(self) -> None:
        """The 99.5 per cent quantile of b, where the lower bound on a cuts the posterior.

        The error is several times too small here, whatever the number of draws,
        so what must hold is that the user is told. It is a warning and not a
        refusal by design: every run returns its ratio (a refusal would raise).
        """
        pulls, warned = self.pulls(4000, 6, b=2.401)
        assert len(warned) == 6 and np.all(np.isfinite(pulls))
        assert np.mean(pulls) < 0.0
        for messages in warned:
            assert any("one side" in m and "bridge_evidence" in m for m in messages)

    def test_a_steep_shoulder_warns_and_is_corrected(self) -> None:
        pulls, warned = self.pulls(1000, 12, a=1.836)
        assert np.sqrt(np.mean(np.square(pulls))) < 1.9
        for messages in warned:
            assert any("smoothing part" in m and "for longer" in m for m in messages)


class TestTheBridgeOnACurvedPosterior:
    @staticmethod
    def log_density(y: np.ndarray) -> np.ndarray:
        """The banana's posterior in the coordinates (logit a, log b), up to a constant."""
        a, b = -4.0 + 8.0 * expit(y[..., 0]), np.exp(y[..., 1])
        jacobian = -np.logaddexp(0.0, y[..., 0]) - np.logaddexp(0.0, -y[..., 0])
        pull = (BananaExact.mean - a - b**2) / BananaExact.width
        return -0.5 * pull**2 - 0.5 * (y[..., 1] / 0.5) ** 2 + jacobian

    def chains(self, seed: int, steps: int, step: float = 0.35, thin: int = 15) -> np.ndarray:
        """Four random-walk Metropolis chains of (a, b), started in the posterior."""
        rng = np.random.default_rng(seed)
        start = BananaExact.draws(rng, (4,))
        y = np.stack([logit((start[:, 0] + 4.0) / 8.0), np.log(start[:, 1])], axis=-1)
        density, kept = self.log_density(y), []
        for index in range(steps * thin):
            proposed = y + step * rng.standard_normal(y.shape)
            there = self.log_density(proposed)
            accept = np.log(rng.uniform(size=4)) < there - density
            y, density = np.where(accept[:, None], proposed, y), np.where(accept, there, density)
            if index % thin == thin - 1:
                kept.append(np.stack([-4.0 + 8.0 * expit(y[:, 0]), np.exp(y[:, 1])], axis=-1))
        return np.stack(kept, axis=1)

    def test_correlated_draws_give_an_honest_error(self) -> None:
        """Chains that mix, slowly. Stored at every step (thin=1) they do not all reach
        the far tail, and the error is too small: over 60 seeds, a root mean square
        pull of 2.0 and a mean of -0.9, against 1.1 and -0.3 here.
        """
        target, exact = BananaExact.problem(), BananaExact.log_evidence()
        pulls, worth = [], []
        for seed in range(6):
            run = emitted(target, self.chains(seed, 1000))
            result = bridge_evidence(run, target, rng=np.random.default_rng(100 + seed))
            worth.append(result.n_effective / result.n_posterior)
            pulls.append((result.log_evidence - exact) / result.log_evidence_err)
        assert np.median(worth) < 0.5
        assert np.sqrt(np.mean(np.square(pulls))) < 2.0

    def test_a_small_effective_sample_warns(self) -> None:
        """The same posterior and as many draws, from chains that hardly move and that do.

        Over 60 seeds the slow chains were worth 59 draws at most.
        """
        target = BananaExact.problem()

        def warned(theta: np.ndarray, seed: int) -> list[str]:
            run = emitted(target, theta)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                bridge_evidence(run, target, rng=np.random.default_rng(100 + seed))
            return [str(w.message) for w in caught if "independent ones" in str(w.message)]

        for seed in range(3):
            (message,) = warned(self.chains(seed, 300, thin=1), seed)
            assert message.startswith("ampere's bridge: its 600 posterior draws")
            assert "for longer or thin less" in message and "check_convergence" in message
            assert not warned(BananaExact.draws(np.random.default_rng(seed), (4, 300)), seed)


def nested_log_likelihood(target: FittingProblem) -> float:
    """The evidence of a model with nothing free, straight from the data."""
    c = {p.name: p.value for p in target.parameters}
    predicted = c["model.slope"] * GRID + c["model.offset"]
    return float(st.norm(predicted, SIGMA).logpdf(DATA).sum())


class TestModelAveraging:
    @pytest.fixture(scope="class")
    def predicted(self) -> dict[str, Any]:
        """Two models with their predictions, and exact evidences."""
        runs = {}
        for name, fixed in (("wide", {}), ("narrow", {"offset": 0.0})):
            target = problem(**fixed)
            run = exact_run(target, draws=800, **fixed)
            add_predictions(run, target, thin=1, channels=True)
            add_posterior_predictive(run, target, thin=1)
            runs[name] = with_evidence(run, conjugate(**fixed)[0], 0.01)
        return runs

    def test_the_mixture_matches_the_closed_form(self, predicted: Any) -> None:
        table = evidence_table(predicted)
        average = average_predictives(table, predicted, group="predictions")
        total = sum(average.counts.values())
        for name, p in table.probabilities.items():
            assert abs(average.counts[name] - total * p) <= 1.0
        design = np.stack([GRID, np.ones_like(GRID)], axis=1)
        _, m1, c1 = conjugate()
        _, m0, c0 = conjugate(offset=0.0)
        p1, p0 = table.probabilities["wide"], table.probabilities["narrow"]
        mean1, mean0 = design @ m1, GRID * m0[0]
        mean = p1 * mean1 + p0 * mean0
        within = p1 * np.einsum("ij,jk,ik->i", design, c1, design) + p0 * GRID**2 * c0[0, 0]
        variance = within + p1 * (mean1 - mean) ** 2 + p0 * (mean0 - mean) ** 2
        values = average.tree["predictions"]["spec"].values[0]
        assert np.all(np.abs(values.mean(axis=0) - mean) < 4.0 * np.sqrt(variance / total))
        assert np.allclose(values.var(axis=0) / variance, 1.0, atol=5.0 * math.sqrt(2.0 / total))

    def test_each_draw_names_its_model_and_comes_from_it(self, predicted: Any) -> None:
        average = average_predictives(evidence_table(predicted), predicted, group="predictions")
        group = average.tree["predictions"]
        for name in ("wide", "narrow"):
            stored = predicted[name]["predictions"]["spec"].values.reshape(-1, GRID.size)
            rows = group["spec"].values[0][group["model"].values == name]
            assert len(rows) == average.counts[name] > 0
            assert {row.tobytes() for row in rows} <= {row.tobytes() for row in stored}
        # The channel, on the model's own grid, is not averaged.
        assert set(group.data_vars) == {"spec"}

    def test_the_result_is_stored_and_plotted_as_a_run_is(
        self, predicted: Any, tmp_path: Any
    ) -> None:
        average = average_predictives(evidence_table(predicted), predicted, draws=2000)
        assert average.tree["posterior_predictive"].sizes["draw"] == 2000
        to_netcdf(average.tree, tmp_path / "average.nc")
        assert plot_posterior_predictive(from_netcdf(tmp_path / "average.nc")).axes

    def test_it_is_reproducible(self, predicted: Any) -> None:
        table = evidence_table(predicted)
        first, second = (average_predictives(table, predicted).tree for _ in range(2))
        assert first["posterior_predictive"].identical(second["posterior_predictive"])

    def test_refusals(self, predicted: Any, wide: Any) -> None:
        table = evidence_table(predicted)
        with pytest.raises(ResultsError, match="the table's models"):
            average_predictives(table, {"wide": predicted["wide"]})
        with pytest.raises(ResultsError, match="not over the problem"):
            average_predictives(table, {"wide": predicted["narrow"], "narrow": predicted["wide"]})
        with pytest.raises(ResultsError, match=r"add_posterior_predictive.*'wide'"):
            average_predictives(table, {**predicted, "wide": wide[1]})
        with pytest.warns(ResultsWarning, match="same problem"):
            twice = evidence_table({"a": predicted["wide"], "b": predicted["wide"]})
        with pytest.raises(ResultsError, match="count that model twice"):
            average_predictives(twice, {"a": predicted["wide"], "b": predicted["wide"]})
        with pytest.raises(ResultsError, match="group must be"):
            average_predictives(table, predicted, group="residuals")
