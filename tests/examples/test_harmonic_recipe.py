"""W8.23: the learnt-harmonic-mean recipe, as far as it goes without ``harmonic``.

The package is third-party, restricted to non-commercial use and in none of this
repository's environments, so the row that needs it is skipped here. Everything
up to the call into it is ampere's own, and is tested.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ampere.core.exceptions import ResultsError
from ampere.results import ResultsWarning, emit
from examples.harmonic_evidence import recipe
from examples.harmonic_evidence.problem import build_problem


def small_run(chains: int = 8, *, apart: float = 0.0) -> tuple[Any, Any]:
    """A run near the posterior; *apart* puts half of its chains somewhere else."""
    problem = build_problem()
    rng = np.random.default_rng(3)
    theta = rng.normal([2.0, 0.2], [0.05, 0.1], size=(chains, 60, 2))
    theta[::2, :, 1] += apart
    evaluations = [[problem.evaluate(row) for row in chain] for chain in theta]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ResultsWarning)
        return emit(problem, theta, evaluations), problem


def displayed_block() -> str:
    """What ``docs/source/compare.rst`` shows, by the markers its literalinclude names."""
    source = Path(recipe.__file__).read_text(encoding="utf-8")
    page = Path(recipe.__file__).parents[2] / "docs" / "source" / "compare.rst"
    text = page.read_text(encoding="utf-8")
    start, end = "# [recipe-start]", "# [recipe-end]"
    assert f":start-after: {start}" in text and f":end-before: {end}" in text
    return source.split(start)[1].split(end)[0]


def test_the_density_is_the_unconstrained_posteriors() -> None:
    run, problem = small_run()
    y, log_density = recipe.draws_and_density(run, problem)
    assert y.shape == (8, 60, 2) and log_density.shape == (8, 60)
    for index in ((0, 0), (3, 17), (7, 59)):
        np.testing.assert_allclose(
            log_density[index], problem.log_prob_unconstrained(y[index]), rtol=1e-12
        )
    # The slope is bounded, so leaving the Jacobian out would show.
    stats = run["sample_stats"]
    constrained = stats["log_prior"].values + stats["log_likelihood"].values
    assert np.all(np.abs(log_density - constrained) > 0.1)


def test_the_displayed_block_runs_on_its_own() -> None:
    names: dict[str, Any] = {}
    exec(compile(displayed_block(), "compare.rst", "exec"), names)
    run, problem = small_run()
    y, log_density = names["draws_and_density"](run, problem)
    expected = recipe.draws_and_density(run, problem)
    np.testing.assert_array_equal(y, expected[0])
    np.testing.assert_array_equal(log_density, expected[1])
    assert callable(names["learnt_harmonic_mean"]) and callable(names["fit"])


def test_refusals() -> None:
    run, problem = small_run()
    with pytest.raises(ResultsError, match="problem hashes differ"):
        recipe.draws_and_density(run, build_problem(widest=3.0))
    approximate = run.copy()
    approximate.attrs = {**run.attrs, "ampere_approximation": "vi"}
    with pytest.raises(ResultsError, match="from an approximation"):
        recipe.draws_and_density(approximate, problem)
    few, problem = small_run(chains=2)
    with pytest.raises(ResultsError, match=r"2 chain\(s\).*needs 8 or more"):
        recipe.draws_and_density(few, problem)


def test_chains_that_disagree_warn() -> None:
    run, problem = small_run(apart=2.0)
    with pytest.warns(ResultsWarning, match=r"harmonic recipe: Not converged.*R-hat"):
        recipe.draws_and_density(run, problem)
    run, problem = small_run()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResultsWarning)
        recipe.draws_and_density(run, problem)


def test_a_learnt_density_outside_the_posterior_is_seen() -> None:
    rng = np.random.default_rng(5)
    posterior = rng.standard_normal((8, 2000, 2))
    inside = 0.8 * rng.standard_normal((10_000, 2))
    strayed = inside.copy()
    strayed[:500] += 12.0
    assert recipe.share_outside(inside, posterior) < 0.002
    assert recipe.share_outside(strayed, posterior) == pytest.approx(0.05, abs=0.002)
    with pytest.warns(ResultsWarning, match=r"5\.00% of the learnt density"):
        recipe.warn_if_outside(0.05, 0.01)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResultsWarning)
        recipe.warn_if_outside(0.05, 0.1)


def test_the_whole_recipe() -> None:
    pytest.importorskip("harmonic", reason="needs the third-party package 'harmonic'")
    from ampere.results import bridge_evidence

    problem = build_problem()
    run = recipe.fit(problem)
    log_z, error = recipe.learnt_harmonic_mean(*recipe.draws_and_density(run, problem), epochs=15)
    bridge = bridge_evidence(run, problem)
    assert 0.0 < error < 0.1
    assert abs(log_z - bridge.log_evidence) < 5.0 * np.hypot(error, bridge.log_evidence_err)
