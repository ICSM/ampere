"""W8.6's acceptance rows: three estimators of one Bayes factor on the M2 toy.

The two models are the M2 study's absorption-line model with its continuum slope
``B`` free, and the same with ``B`` held at its true value, on the undeviated
200-point spectrum with the standard likelihood. Nested sampling and bridge
sampling estimate each evidence; Savage-Dickey needs only the wider model's
draws. They must agree within their stated errors.

W8.24 adds a second pair, for a value on the edge of its prior: the same spectrum
without its second line, fitted with that line's depth ``d2`` free from zero upwards
and with ``d2`` fixed at zero.
"""

from __future__ import annotations

import math
from typing import Any

import astropy.units as u
import pytest

from ampere.core import Dataset, FittingProblem, Spectrum
from ampere.inference import DynestyEngine, EmceeEngine
from ampere.results import Evidence, bridge_evidence, evidence_table, savage_dickey
from examples.m2_misspecification import study
from examples.m2_misspecification.generators import generate
from examples.m2_misspecification.model import FLUX_UNIT, TRUTH, WAVELENGTH_UNIT, flux_at

pytestmark = pytest.mark.study

#: Agreement is asked for in units of the estimators' combined error. With four
#: comparisons of independent runs, 3.5 is passed by chance 499 times in 500.
WIDTHS = 3.5


def toy(second_line: bool = True, **fixed: float) -> FittingProblem:
    data = generate("none", size=200)
    observed = data.container()
    if not second_line:
        flux = flux_at(data.wavelength, **{**TRUTH, "d2": 0.0}) + data.observed - data.deviated
        observed = Spectrum(
            data.wavelength * WAVELENGTH_UNIT,
            flux * FLUX_UNIT,
            uncertainty=data.uncertainty * u.Unit(FLUX_UNIT),
        )
    return FittingProblem(
        study.model_for("reference", data.wavelength, **fixed),
        [Dataset(observed, likelihood=study.build_likelihood("standard"), label="spec")],
        seed=study.SEED,
    )


def fitted(second_line: bool, **fixed: float) -> dict[str, tuple[FittingProblem, Any, Any]]:
    """The problem, dynesty run and emcee run of the model with *fixed* free, and fixed."""
    out = {}
    for name, held in (("free", {}), ("fixed", fixed)):
        problem = toy(second_line, **held)
        nested = DynestyEngine(problem).run()
        chains = EmceeEngine(problem, walkers=20).run(900, burn_in=450)
        out[name] = (problem, nested, chains)
    return out


@pytest.fixture(scope="module")
def fits() -> dict[str, tuple[FittingProblem, Any, Any]]:
    """Each model's problem, dynesty run and emcee run (about 30 s in all)."""
    return fitted(True, B=3.0)


def agree(a: float, a_err: float, b: float, b_err: float) -> bool:
    return abs(a - b) < WIDTHS * math.hypot(a_err, b_err)


def test_bridge_sampling_agrees_with_dynesty(fits: Any) -> None:
    for problem, nested, chains in fits.values():
        reference = Evidence.from_run(nested)
        bridge = bridge_evidence(chains, problem)
        assert reference.method == "nested_sampling"
        assert bridge.log_evidence_err < 0.1
        assert agree(
            bridge.log_evidence,
            bridge.log_evidence_err,
            reference.log_evidence,
            reference.log_evidence_err,
        )


def test_the_three_estimators_give_one_bayes_factor(fits: Any) -> None:
    free, fixed = fits["free"], fits["fixed"]
    nested = evidence_table({"free": free[1], "fixed": fixed[1]}).bayes_factor("fixed", "free")
    bridge = evidence_table(
        {name: bridge_evidence(chains, problem) for name, (problem, _, chains) in fits.items()}
    ).bayes_factor("fixed", "free")
    # From the nested run's draws, which are far less correlated than the ensemble's.
    ratio = savage_dickey(free[1], free[0], fixed[0])
    assert ratio.fixed == {"model.B": 3.0}
    assert ratio.log_bayes_factor_err < 0.3
    results = {
        "nested_sampling": (nested.log_bayes_factor, nested.log_bayes_factor_err),
        "bridge": (bridge.log_bayes_factor, bridge.log_bayes_factor_err),
        "savage_dickey": (ratio.log_bayes_factor, ratio.log_bayes_factor_err),
    }
    for a, b in (
        ("nested_sampling", "bridge"),
        ("nested_sampling", "savage_dickey"),
        ("bridge", "savage_dickey"),
    ):
        assert agree(*results[a], *results[b]), results
    # The data were made with B = 3, and the wider prior on it costs evidence.
    assert bridge.log_bayes_factor > 0.0


def test_one_table_holds_all_three_methods(fits: Any) -> None:
    problem, nested, chains = fits["free"]
    ratio = savage_dickey(nested, problem, fits["fixed"][0])
    table = evidence_table(
        {"free": bridge_evidence(chains, problem), "fixed": ratio.evidence(nested)}
    )
    assert [e.method for e in table.evidences.values()] == ["bridge", "savage_dickey"]
    assert table.probabilities["fixed"] > 0.5


def test_a_component_that_may_not_be_there() -> None:
    """The second line's depth at zero, the edge of its prior (about 30 s)."""
    fits = fitted(False, d2=0.0)
    free, fixed = fits["free"], fits["fixed"]
    nested = evidence_table({"free": free[1], "fixed": fixed[1]}).bayes_factor("fixed", "free")
    bridge = evidence_table(
        {name: bridge_evidence(chains, problem) for name, (problem, _, chains) in fits.items()}
    ).bayes_factor("fixed", "free")
    results = [
        (nested.log_bayes_factor, nested.log_bayes_factor_err),
        (bridge.log_bayes_factor, bridge.log_bayes_factor_err),
    ]
    for run in free[1:]:
        ratio = savage_dickey(run, free[0], fixed[0])
        assert ratio.fixed == {"model.d2": 0.0}
        assert ratio.log_bayes_factor_err < 0.3
        here = (ratio.log_bayes_factor, ratio.log_bayes_factor_err)
        assert all(agree(*here, *other) for other in results), (here, results)
        results.append(here)
    assert agree(*results[0], *results[1]), results
    # There is no second line, and the prior on its depth costs evidence.
    assert bridge.log_bayes_factor > 0.0
