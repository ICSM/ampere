"""W8.6: evidences, Bayes factors and model averaging.

Everything here is held to the conjugate Gaussian linear model, whose evidence
and posterior are known in closed form. Agreement is asserted in units of the
estimator's own reported error, never against stored draws.
"""

from __future__ import annotations

import math
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum
from ampere.core.exceptions import ResultsError
from ampere.results import (
    EVIDENCE_METHODS,
    PLANNED_EVIDENCE_METHODS,
    Evidence,
    ResultsWarning,
    attach_evidence,
    emit,
    evidence_table,
    from_netcdf,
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


def conjugate(**fixed: float) -> tuple[float, np.ndarray, np.ndarray]:
    """The exact log-evidence, posterior mean and covariance of the free parameters."""
    columns = {"slope": GRID, "offset": np.ones_like(GRID)}
    free = [name for name in columns if name not in fixed]
    residual = DATA - sum((columns[name] * value for name, value in fixed.items()), np.zeros(20))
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
