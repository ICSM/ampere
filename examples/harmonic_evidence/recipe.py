"""The evidence of an emcee run, by the learnt harmonic mean.

emcee samples a posterior and says nothing about its normalisation. The package
``harmonic`` recovers it from the draws alone: a normalising flow learns the shape
of the posterior from half of the chains, and the average of (flow density /
posterior density) over the other half is 1/Z. The model is not evaluated again.

``harmonic`` is not part of ampere and not a dependency of it. Its licence is
GPL-3 with a non-commercial-use condition; see "Comparing models" in ampere's
documentation. With it installed::

    python -m examples.harmonic_evidence.recipe
"""

from __future__ import annotations

# [recipe-start]
import math
import warnings
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from ampere.core import FittingProblem
from ampere.core.exceptions import ResultsError
from ampere.results import ResultsWarning, check_convergence, hash_of, problem_fingerprint

# harmonic takes its error from the scatter between the chains of the second half.
# With m of them that error is itself uncertain by about 1 / sqrt(2 (m - 1)): 40 per
# cent for the four that eight chains leave, and useless below that.
MIN_CHAINS = 8


def draws_and_density(run: Any, problem: FittingProblem) -> tuple[np.ndarray, np.ndarray]:
    """What ``harmonic`` needs: draws ``(chain, draw, dim)``, ln density ``(chain, draw)``.

    Both are in the *unconstrained* coordinates y, where a flow has no prior bound
    to spill over. The run stores theta and ln L(theta). The density of y is
    p(theta) L(theta) |dtheta/dy|, and ``lnprior_unconstrained`` is its first and
    last factors together. No model is evaluated.
    """
    if run.attrs.get("ampere_problem_hash") != hash_of(problem_fingerprint(problem)):
        raise ResultsError("this run is not over the problem given: their problem hashes differ")
    if run.attrs.get("ampere_approximation", "none") != "none":
        raise ResultsError("these draws are from an approximation, not from the posterior")
    log_likelihood = np.asarray(run["sample_stats"]["log_likelihood"].values, dtype=float)
    chains, draws = log_likelihood.shape
    if chains < MIN_CHAINS:
        raise ResultsError(
            f"this run has {chains} chain(s), and the learnt harmonic mean needs {MIN_CHAINS} or "
            f"more: half train the flow, and the error is the scatter between the rest. Run "
            f"emcee, or NUTS with chains={MIN_CHAINS} or more. A nested engine's run is stored "
            f"as one chain, and carries its own evidence."
        )
    verdict = check_convergence(run)
    if not verdict.passed:
        warnings.warn(
            f"ampere's harmonic recipe: {verdict} The evidence may be wrong by many times its "
            f"stated error.",
            ResultsWarning,
            stacklevel=2,
        )
    posterior = run["posterior"].dataset
    stored = {str(name): posterior[name].values for name in posterior.data_vars}
    y = np.empty((chains, draws, problem.free_size))
    log_density = np.empty((chains, draws))
    for index in np.ndindex(chains, draws):
        theta = problem.parameters.pack({name: values[index] for name, values in stored.items()})
        y[index] = problem.unconstrain(theta)
        log_density[index] = problem.parameters.lnprior_unconstrained(y[index])
    return y, log_density + log_likelihood


def share_outside(learnt: np.ndarray, inference: np.ndarray) -> float:
    """The share of the learnt density's own draws that lie away from every posterior draw.

    "Away" is further from the nearest draw than all but 1 in 1000 of the posterior's
    draws are from the nearest one of another chain. The average over the inference
    chains never sees that share, so it makes ln Z too high by about as much.
    """
    size = inference.shape[-1]
    scale = inference.reshape(-1, size).std(axis=0)
    posterior = cKDTree(inference[::2].reshape(-1, size) / scale)
    reach = np.quantile(posterior.query(inference[1::2].reshape(-1, size) / scale)[0], 0.999)
    finite = np.all(np.isfinite(learnt), axis=1)
    inside = posterior.query(learnt[finite] / scale)[0] <= reach
    return 1.0 - float(np.sum(inside)) / len(learnt)


def learnt_harmonic_mean(
    y: np.ndarray, log_density: np.ndarray, *, epochs: int = 50, seed: int = 1000
) -> tuple[float, float]:
    """ln Z and its one-sigma error, with the flow and temperature of ``harmonic``'s tutorial."""
    import harmonic as hm
    import jax

    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(log_density))):
        raise ResultsError("some draws have no finite density, or lie on the edge of a prior")
    # jax works in single precision unless told otherwise: keep the numbers small.
    level = log_density.max()
    chains = hm.Chains(y.shape[-1])
    chains.add_chains_3d(y, log_density - level)

    # The first half of the chains trains the flow, the second half gives the evidence.
    training, inference = hm.utils.split_data(chains, training_proportion=0.5)
    flow = hm.model.RQSplineModel(y.shape[-1], standardize=True, temperature=0.8)
    flow.fit(training.samples, epochs=epochs, key=jax.random.PRNGKey(seed))

    estimate = hm.Evidence(inference.nchains, flow)
    estimate.add_chains(inference)
    # The second number is ln(standard deviation of Z), not the error of ln Z.
    log_z, log_deviation = estimate.compute_ln_evidence()
    error = math.exp(log_deviation - log_z)

    learnt = np.asarray(flow.sample(10_000, jax.random.PRNGKey(seed + 1)), dtype=float)
    warn_if_outside(share_outside(learnt, y[training.nchains :]), error)
    return float(log_z) + level, error


def warn_if_outside(outside: float, error: float) -> None:
    """The check ``harmonic``'s tutorial makes by eye: is the learnt density in the posterior?"""
    if outside > max(error, 0.002):  # 0.001 is outside by construction
        warnings.warn(
            f"ampere's harmonic recipe: {outside:.2%} of the learnt density lies where the "
            f"second half of the chains has no draws, so ln Z may be too high by about "
            f"{outside:.2g} or more, against a stated error of {error:.2g}. Train for more "
            f"epochs, lower the temperature, or check that the chains have mixed.",
            ResultsWarning,
            stacklevel=3,
        )


def fit(problem: FittingProblem) -> Any:
    from ampere.inference import EmceeEngine

    # With NUTS the problem must be built on the jax or torch backend, and this line
    # becomes, say, NUTSEngine(problem).run(1000, warmup=500, chains=16).
    return EmceeEngine(problem, walkers=32).run(1500, burn_in=500)


# [recipe-end]


def main() -> None:
    from ampere.results import bridge_evidence

    from .problem import build_problem

    problem = build_problem()
    run = fit(problem)
    log_z, error = learnt_harmonic_mean(*draws_and_density(run, problem))
    print(f"learnt harmonic mean: ln Z = {log_z:.4f} +/- {error:.4f}")
    bridge = bridge_evidence(run, problem)
    print(
        f"bridge:               ln Z = {bridge.log_evidence:.4f} +/- {bridge.log_evidence_err:.4f}"
    )


if __name__ == "__main__":
    main()
