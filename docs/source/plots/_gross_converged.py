"""The gross case's numbers: the page's two IRS fits, run to convergence.

Not a figure script (the leading underscore keeps it out of the page). Every
number the page's gross case quotes about these fits is printed by this script,
which fits the same two problems as the figures (``_irs.py``) at budgets long
enough to converge. From the repository root::

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
        pixi run -e jax python docs/source/plots/_gross_converged.py --seed 1

The page's numbers are those of the defaults with ``--seed 1``, about ten
minutes on one core: the independent fit with emcee (32 walkers, 3000 steps of
which 1000 are burn-in, from ``optimise``), and the GP fit with NUTS on the
jax backend (4 chains of 4000 draws after 1000 warm-up, dense mass matrix,
target acceptance 0.9, started around ``optimise``'s mode). Checked against
``--seed 2`` and against ``--engine emcee`` (32 walkers, 12000 steps, 2000
burn-in; about half an hour), which needs no jax. ``--prior advised`` fits the
GP under the tighter prior of the page's worked example (half-normal scales
0.003 Jy and 3 um) with the same NUTS budget, about five minutes with
``--skip-independent``. The GP posterior has long
tails in ``norm`` and ``index``, so the page quotes medians and 16 to 84 per
cent intervals: the means and standard deviations are not stable between seeds.
The last digits of a sampled number depend on the machine.
"""

# ruff: noqa: E402

import argparse
import sys
import time

sys.path[:0] = [".", "docs/source/plots"]
import _irs
import numpy as np

from ampere.core import (
    GaussianFamily,
    GaussianProcessNoise,
    IndependentNoise,
    Likelihood,
    QuasisepGP,
)
from ampere.inference import EmceeEngine, NUTSEngine, optimise
from ampere.results import add_residuals, gp_localisation, residual_whiteness, summary


# Half-normal scales (GP amplitude in Jy, length scale in um): the gross case's
# prior, and the one the page's worked example advises.
PRIORS = {"permissive": _irs.WIDE, "advised": (0.003, 3.0)}


def fit(likelihood, seed, walkers, steps, burn_in):
    """One emcee run from the optimiser's mode, with its summary printed."""
    problem = _irs._problem(likelihood, seed=seed)
    engine = EmceeEngine(problem, walkers=walkers)
    optimum = optimise(problem)
    print(optimum)
    start = engine.initial_positions(walkers, around=optimum)
    began = time.perf_counter()
    tree = engine.run(steps, burn_in=burn_in, initial=start)
    print(
        f"emcee {walkers} walkers x {steps} steps ({burn_in} burn-in), seed {seed}: "
        f"{time.perf_counter() - began:.0f} s"
    )
    print(summary(tree, round_to="none").to_string())
    return tree, problem


def fit_gp_nuts(seed, chains, draws_, warmup, prior):
    """The GP problem composed from jax's pieces and sampled with NUTS."""
    import jax

    # ampere's likelihoods need float64 and leave the flag to the caller.
    jax.config.update("jax_enable_x64", True)
    from ampere.backends import jax as backend

    likelihood = Likelihood(
        GaussianFamily(),
        backend.GaussianProcessNoise(_irs._kernel(backend.Matern32, prior), backend.QuasisepGP()),
    )
    problem = _irs._problem(likelihood, seed=seed, backend=backend)
    # The start is the optimiser's mode, found on the reference backend's copy of
    # the problem: `optimise` on jax wants a Hessian, and celerite2's jax ops
    # have no batching rule.
    twin = _irs._problem(
        Likelihood(GaussianFamily(), GaussianProcessNoise(_irs._kernel(prior=prior), QuasisepGP())),
        seed=seed,
    )
    optimum = optimise(twin)
    print(optimum)
    start = EmceeEngine(twin, walkers=32).initial_positions(chains, around=optimum)
    began = time.perf_counter()
    tree = NUTSEngine(problem).run(
        draws=draws_,
        warmup=warmup,
        chains=chains,
        dense_mass=True,
        target_accept_prob=0.9,
        initial=start,
    )
    print(
        f"NUTS {chains} chains x {draws_} draws ({warmup} warm-up), seed {seed}: "
        f"{time.perf_counter() - began:.0f} s"
    )
    print({k: v for k, v in tree.attrs.items() if "diverg" in k or "depth" in k})
    print(summary(tree, round_to="none").to_string())
    return tree, problem


def draws(tree, name):
    return np.asarray(tree.posterior[name].values).ravel()


def report(tree):
    for name in tree.posterior.data_vars:
        x = draws(tree, name)
        low, median, high = np.quantile(x, [0.16, 0.5, 0.84])
        print(
            f"{name}: mean {x.mean():.5g} sd {x.std():.3g}; median {median:.5g} "
            f"[16 % {low:.5g}, 84 % {high:.5g}]; min {x.min():.5g} max {x.max():.5g}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--engine", choices=("nuts", "emcee"), default="nuts")
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--draws", type=int, default=4000)
    parser.add_argument("--warmup", type=int, default=1000)
    parser.add_argument("--prior", choices=tuple(PRIORS), default="permissive")
    parser.add_argument("--skip-independent", action="store_true", help="--seed 1 only")
    parser.add_argument("--walkers", type=int, default=32)
    parser.add_argument("--steps", type=int, default=12000)
    parser.add_argument("--burn-in", type=int, default=2000)
    args = parser.parse_args()
    if args.skip_independent and args.seed != 1:
        parser.error("--skip-independent reuses seed 1's independent fit: drop it for other seeds")
    wavelength, flux, error = _irs.spectrum()
    print(
        f"{wavelength.size} points, {wavelength.min():.2f} to {wavelength.max():.2f} um, "
        f"median flux {np.median(flux):.4f} Jy"
    )

    if args.skip_independent:
        args.independent_half_width = 0.0030  # `--seed 1`'s, for a repeat of the GP fit alone
    else:
        args.independent_half_width = independent(args, wavelength, flux, error)

    print(f"\n== GP, {args.prior} prior ==")
    gp_report(args, wavelength, flux)


def independent(args, wavelength, flux, error):
    print("\n== independent noise ==")
    tree, problem = fit(
        Likelihood(GaussianFamily(), IndependentNoise()), args.seed, args.walkers, 3000, 1000
    )
    report(tree)
    half_width = np.diff(np.quantile(draws(tree, "model.index"), [0.16, 0.84]))[0] / 2
    residuals = add_residuals(tree, problem)
    print(residual_whiteness(residuals))
    median = {name: np.median(draws(tree, name)) for name in tree.posterior.data_vars}
    standard = (flux - median["model.norm"] * wavelength ** median["model.index"]) / error
    print(f"standardised residuals at the median: {standard.min():.1f} to {standard.max():.1f}")
    return half_width


def gp_report(args, wavelength, flux):
    independent_half_width = args.independent_half_width
    prior = PRIORS[args.prior]
    if args.engine == "nuts":
        tree, problem = fit_gp_nuts(args.seed, args.chains, args.draws, args.warmup, prior)
    else:
        likelihood = Likelihood(
            GaussianFamily(), GaussianProcessNoise(_irs._kernel(prior=prior), QuasisepGP())
        )
        tree, problem = fit(likelihood, args.seed, args.walkers, args.steps, args.burn_in)
    report(tree)
    norm, index = draws(tree, "model.norm"), draws(tree, "model.index")
    amplitude = draws(tree, "irs.likelihood.amplitude")
    half_width = np.diff(np.quantile(index, [0.16, 0.84]))[0] / 2
    print(
        f"index 68 % half-width: {half_width:.3f}, {half_width / independent_half_width:.0f} "
        f"times the independent fit's"
    )
    print(f"correlation of log(norm) and index: {np.corrcoef(np.log(norm), index)[0, 1]:.3f}")
    print(f"amplitude / median flux, at the median: {np.median(amplitude) / np.median(flux):.2f}")
    print(f"amplitude / its prior's scale, at the median: {np.median(amplitude) / prior[0]:.1f}")
    # The tails. norm's prior is log-uniform from 1e-3 to 10 Jy, index's uniform
    # from -3 to 6.
    print(
        f"norm draws above 0.03 Jy: {np.mean(norm > 0.03):.4f}; index draws below 0: "
        f"{np.mean(index < 0):.4f}"
    )
    per_chain = np.mean(np.asarray(tree.posterior["model.index"].values) < 0, axis=1)
    print("index draws below 0, chain by chain:", " ".join(f"{x:.4f}" for x in per_chain[:8]))
    print(
        f"norm draws below 0.0015 Jy: {np.mean(norm < 1.5e-3):.4f}; below 0.002: "
        f"{np.mean(norm < 2e-3):.4f}"
    )

    localised = gp_localisation(tree, problem)["gp_localisation"]
    mean = np.asarray(localised["irs_mean"].values).reshape(-1, wavelength.size).mean(axis=0)
    for label, window in (
        ("below 9 um", wavelength < 9),
        ("9 to 13 um", (wavelength >= 9) & (wavelength < 13)),
        ("18 to 20 um", (wavelength >= 18) & (wavelength <= 20)),
        ("above 25 um", wavelength > 25),
    ):
        print(
            f"conditioned GP mean {label}: {mean[window].min():+.4f} to "
            f"{mean[window].max():+.4f} Jy"
        )
    print(
        f"conditioned GP mean: min {mean.min():+.4f} Jy at {wavelength[mean.argmin()]:.1f} um, "
        f"max {mean.max():+.4f} Jy at {wavelength[mean.argmax()]:.1f} um"
    )
    for at in (6.0, 7.6, 9.0, 10.0, 11.0, 12.0, 13.0, 15.0, 18.0, 20.0, 25.0, 30.0, 35.0):
        near = np.argmin(np.abs(wavelength - at))
        print(
            f"  at {wavelength[near]:5.2f} um: conditioned GP mean {mean[near]:+.4f} Jy, "
            f"data {flux[near]:.4f} Jy"
        )
    at = wavelength[mean.argmax()]
    near = np.argmin(np.abs(wavelength - at))
    print(f"at that maximum: data {flux[near]:.4f} Jy, GP share {mean.max() / flux[near]:.2f}")


if __name__ == "__main__":
    main()
