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

import math
from typing import Any

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import Dataset, FittingProblem, Model, Parameter, Spectrum

GRID = np.linspace(1.0, 3.0, 20)
SIGMA = 0.5


class Line(Model):
    """A straight line whose slope is bounded, so that the Jacobian matters."""

    def __init__(self) -> None:
        self.register_buffer("x", GRID, unit=u.um)
        self.register_parameter(Parameter("slope", st.uniform(0.0, 2.5)))
        self.register_parameter(Parameter("offset", st.norm(0.0, 1.0)))

    def evaluate(self, **values: Any) -> Spectrum:
        c = self.context(values)
        return Spectrum(c["x"] * u.um, (c["slope"] * c["x"] + c["offset"]) * u.Jy)


def build_problem(seed: int = 1) -> FittingProblem:
    noise = np.random.default_rng(20261228).normal(0.0, SIGMA, GRID.size)
    flux = 2.0 * GRID + 0.2 + noise
    observed = Spectrum(GRID * u.um, flux * u.Jy, uncertainty=np.full(GRID.size, SIGMA) * u.Jy)
    return FittingProblem(Line(), [Dataset(observed, label="spec")], seed=seed)


# [recipe-start]
def draws_and_density(run: Any, problem: FittingProblem) -> tuple[np.ndarray, np.ndarray]:
    """What ``harmonic`` needs: draws ``(chain, draw, dim)``, ln density ``(chain, draw)``.

    Both are in the *unconstrained* coordinates y, where a flow has no prior bound
    to spill over. The run stores theta and ln L(theta). The density of y is
    p(theta) L(theta) |dtheta/dy|, and ``lnprior_unconstrained`` is its first and
    last factors together. No model is evaluated.
    """
    if run.attrs.get("ampere_approximation", "none") != "none":
        raise ValueError("these draws are from an approximation, not from the posterior")
    posterior = run["posterior"].dataset
    log_likelihood = np.asarray(run["sample_stats"]["log_likelihood"].values, dtype=float)
    stored = {str(name): posterior[name].values for name in posterior.data_vars}
    chains, draws = log_likelihood.shape
    y = np.empty((chains, draws, problem.free_size))
    log_density = np.empty((chains, draws))
    for index in np.ndindex(chains, draws):
        theta = problem.parameters.pack({name: values[index] for name, values in stored.items()})
        y[index] = problem.unconstrain(theta)
        log_density[index] = problem.parameters.lnprior_unconstrained(y[index])
    return y, log_density + log_likelihood


def learnt_harmonic_mean(
    y: np.ndarray, log_density: np.ndarray, *, epochs: int = 15, seed: int = 1000
) -> tuple[float, float]:
    """ln Z and its one-sigma error, with the settings of ``harmonic``'s own tutorial."""
    import harmonic as hm
    import jax

    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(log_density))):
        raise ValueError("some draws have no finite density, or lie on the edge of a prior")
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
    return float(log_z) + level, math.exp(log_deviation - log_z)


def fit(problem: FittingProblem) -> Any:
    from ampere.inference import EmceeEngine

    # With NUTS the problem must be built on the jax or torch backend, and this line
    # becomes, say, NUTSEngine(problem).run(1000, warmup=500, chains=16). Ask for many
    # chains: harmonic takes its error from the scatter between those in the second half.
    return EmceeEngine(problem, walkers=32).run(1500, burn_in=500)


# [recipe-end]


def main() -> None:
    from ampere.results import bridge_evidence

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
