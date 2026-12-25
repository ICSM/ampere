#!/usr/bin/env python
"""
flexible_likelihood_rerun.py

Re-run of the Sect. 3.1 study (flexible_likelihood_comparison.py) for the
second referee report on RASTI-25-077.R1 (points 6, 7, 9, 20).

Same model, same data (seed 42), same sampler settings and moves as the
original. Two things change:

1. The start. The original drew every walker from the prior
   (guess='None'), which left one to four walkers of the standard-likelihood
   runs stuck at their starting points for the whole run. Here the physical
   parameters start in a small ball around the least-squares solution; the
   nuisance parameters are still drawn from their priors.

2. The hyperpriors of the flexible likelihood, as a grid of variants so that
   the effect of each prior scale is separated:

     A  length 0.003 um, amplitude 0.3   (the original priors)
     B  length 0.01  um, amplitude 0.3   (wider length scale)
     C  length 0.01  um, amplitude 25    (wider length scale and amplitude)
     D  length 0.003 um, amplitude 25    (wider amplitude alone)
     E  as D with covarianceTruncation = 0 (C and D are invalid; see VARIANTS)

   The amplitude multiplies the variance (cov = sigma_i sigma_j (delta_ij +
   w m_ij)), so w = 25 is a correlated component with an rms of five times
   the nominal noise.

Nothing in ./flexible_likelihood_comparison/ is touched; output goes to
./flexible_likelihood_rerun/<variant>/<scenario>_<likelihood>/.

Usage:
  python flexible_likelihood_rerun.py [nprocesses [variant ...]]
"""

import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import pickle
import multiprocessing as mp

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flexible_likelihood_comparison as orig  # noqa: E402
from flexible_likelihood_comparison import SimpleSpectralModel  # noqa: E402,F401

OUTPUT_DIR = os.path.join(HERE, "flexible_likelihood_rerun")

VARIANTS = {
    "A": dict(calUnc=1e-10, scaleLengthPrior=0.003, covWeightPrior=0.3),
    "B": dict(calUnc=1e-10, scaleLengthPrior=0.01, covWeightPrior=0.3),
    "C": dict(calUnc=1e-10, scaleLengthPrior=0.01, covWeightPrior=25.0),
    "D": dict(calUnc=1e-10, scaleLengthPrior=0.003, covWeightPrior=25.0),
    # C and D turned out to be invalid: the legacy kernel zeroes correlations
    # below covarianceTruncation (1e-3), which makes the covariance matrix
    # indefinite at large amplitude and long length scale (four negative
    # eigenvalues at w = 361, l = 0.0035 um; the sign check passes on an even
    # count), and the walkers ran away into an unbounded likelihood. E is D
    # with the truncation switched off, so the matrix is positive definite.
    "E": dict(
        calUnc=1e-10, scaleLengthPrior=0.003, covWeightPrior=25.0, covarianceTruncation=0.0
    ),
}
STANDARD = orig.GP_SETTINGS["standard"]

# Width of the starting ball for the physical parameters, as a fraction of
# each parameter's prior range (A, B, d1, d2 ranges 1, 17, 0.5, 0.5): well
# inside the narrowest posterior of the study.
BALL_FRACTION = 1e-4
PRIOR_LIMS = np.array([[0.5, 1.5], [-5.0, 12.0], [0.0, 0.5], [0.0, 0.5]])


def least_squares_start(wavelength, observed, uncertainty):
    """The plain chi-squared solution, started from the prior's centre."""
    model = SimpleSpectralModel(wavelength)

    def resid(p):
        return (model(*p)["spectrum"]["flux"] - observed) / uncertainty

    sol = least_squares(resid, PRIOR_LIMS.mean(axis=1), bounds=PRIOR_LIMS.T)
    return sol.x


def run_one(job):
    variant, scenario, likelihood, gp_kw, seed = job
    from ampere.data import Spectrum
    from ampere.infer.emceesearch import EmceeSearch

    run_name = f"{scenario}_{likelihood}"
    outdir = os.path.join(OUTPUT_DIR, variant, run_name)
    os.makedirs(outdir, exist_ok=True)
    os.chdir(outdir)  # the legacy logger and plots write to the cwd
    done = os.path.join(outdir, "chain.npz")
    if os.path.exists(done):
        return f"{variant}/{run_name}: already done"

    wavelength = orig.WAVELENGTH
    observed, uncertainty = orig.generate_observed_spectrum(
        wavelength, orig.TRUE_PARAMS, misspec_type=scenario
    )

    np.random.seed(seed)
    rng = np.random.default_rng(seed)

    model = SimpleSpectralModel(wavelength)
    spectrum = Spectrum(wavelength, observed, uncertainty, "um", "Jy", **gp_kw)
    spectrum.setResampler(resampleMethod="fast")

    optimizer = EmceeSearch(
        model=model,
        data=[spectrum],
        nwalkers=orig.NWALKERS,
        moves=orig.EMCEE_MOVES,
        vectorize=False,
        name=run_name,
        namestyle="short",
    )

    start = least_squares_start(wavelength, observed, uncertainty)
    ball = BALL_FRACTION * (PRIOR_LIMS[:, 1] - PRIOR_LIMS[:, 0])
    guess = []
    for _ in range(orig.NWALKERS):
        phys = start + ball * rng.standard_normal(orig.NPHYS)
        nuis = spectrum.prior_transform(rng.uniform(size=3))
        guess.append(np.concatenate([phys, nuis]))

    optimizer.optimise(
        nsamples=orig.NSAMPLES,
        burnin=orig.BURNIN,
        guess=guess,
        preopt=False,
        progress=False,
    )

    chain = optimizer.sampler.get_chain()  # (nsteps, nwalkers, ndim)
    lnprob = optimizer.sampler.get_log_prob()
    np.savez(
        done,
        chain=chain,
        lnprob=lnprob,
        acceptance=optimizer.sampler.acceptance_fraction,
        start=start,
        observed=observed,
        uncertainty=uncertainty,
        wavelength=wavelength,
        gp_kw=np.array(repr(gp_kw)),
        burnin=orig.BURNIN,
        seed=seed,
    )
    try:
        optimizer.postProcess()
    except Exception as exc:  # the diagnostics plots are not the product
        print(f"{variant}/{run_name}: postProcess failed: {exc!r}")
    try:
        with open(os.path.join(outdir, f"{run_name}.pkl"), "wb") as f:
            pickle.dump(optimizer, f)
    except Exception as exc:
        print(f"{variant}/{run_name}: pickle failed: {exc!r}")
    return f"{variant}/{run_name}: done"


def jobs():
    out = []
    seed = 20261202
    for scenario in orig.SCENARIOS:
        seed += 1
        out.append(("standard", scenario, "standard", STANDARD, seed))
    for variant, gp_kw in VARIANTS.items():
        for scenario in orig.SCENARIOS:
            seed += 1
            out.append((variant, scenario, "flexible", gp_kw, seed))
    return out


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    only = sys.argv[2:]  # optional: variant names to run
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    with mp.get_context("spawn").Pool(nproc) as pool:
        for msg in pool.imap_unordered(
            run_one, [j for j in jobs() if not only or j[0] in only]
        ):
            print(msg, flush=True)
    print("ALL DONE", flush=True)
