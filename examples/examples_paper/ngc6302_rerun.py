#!/usr/bin/env python
"""
ngc6302_rerun.py

A re-run of the paper's Sect. 3.6 (the mineralogy of NGC 6302) for the second
referee report on RASTI-25-077.R1, points 16 and 17: the December 2022 chain
has an effective sample size of 560 after 50 000 steps, and there is no
standard-likelihood fit to compare the flexible one with.

The problem is examples/NGC6302.py's, unchanged: the same model class
(imported from that script), the same resampled ISO spectrum with 5 %
uncertainties and 1 % added noise, the 25-120 micron range, calUnc = 1e-10,
the default kernel priors, 50 walkers with the DE and DE-snooker moves.

What differs:
* the walkers start in a ball round the 2022 posterior median (from
  examples/ampere_2022-12-19_10-33-51.log), not round the 2002 values, so the
  40 000-step burn-in is not needed;
* several independent chains are run, one process each, so that the effective
  sample size adds and a between-chain R-hat exists;
* the noise added to the spectrum is seeded (DATA_SEED), so every chain and
  both likelihoods see the same data.

Usage:  python ngc6302_rerun.py <flexible|standard> <chain index> <steps>
Output: ./ngc6302_rerun/<likelihood>_<k>/chain.npz
"""

import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.stats import halfnorm

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLES = os.path.dirname(HERE)
sys.path.insert(0, EXAMPLES)

OUTPUT_DIR = os.path.join(HERE, "ngc6302_rerun")
DATA_SEED = 20261207
NWALKERS = 50
# median and 68 % half-width of the 2022 posterior (the log's summary)
MEDIAN = np.array([-4.44527, -5.03878, -2.95189, -4.23599, -4.89447, -4.01175, -1.07680,
                   -5.49659, -5.57701, -3.70948, -3.72738, 36.13010, 57.03042, 105.19534,
                   122.69678])
WIDTH = np.array([0.18, 0.38, 0.19, 0.25, 0.35, 0.38, 0.13, 0.24, 0.27, 0.51, 0.25, 1.8, 1.7,
                  2.7, 3.2])
KERNEL = np.array([0.942, 0.873])  # amplitude, length (micron), flexible fit


def build_problem(standard):
    from astropy.io import ascii as io_ascii

    import NGC6302 as script
    from ampere.data import Spectrum

    wave1 = np.linspace(2.3603, 35.0603, 327)
    wave2 = np.linspace(1 / 196.6261, 1 / 35.1, 117)
    wavelengths = np.concatenate((wave1, 1 / wave2[::-1]))
    script.wavelengths = wavelengths  # the model's __call__ reads this module global
    cwd = os.getcwd()
    os.chdir(EXAMPLES)  # the model reads its opacity files relative to examples/
    try:
        model = script.SpectrumNGC6302(wavelengths)
        specdata = io_ascii.read(os.path.join(EXAMPLES, "NGC6302", "NGC6302_100.tab"), data_start=2)
    finally:
        os.chdir(cwd)
    lam = np.asarray(specdata[specdata.colnames[0]], dtype=float)
    flux = np.asarray(specdata[specdata.colnames[1]], dtype=float)
    rng = np.random.RandomState(DATA_SEED)
    spec = Spectrum(lam, flux + rng.randn(len(flux)) * 0.01 * flux, 0.05 * flux, "um", "Jy",
                    calUnc=1e-10)
    if standard:
        spec.covWeightPrior = halfnorm(loc=0.0, scale=1e-10)
        spec.scaleLengthPrior = halfnorm(loc=0.0, scale=1e-10)
    spec.setResampler(resampleMethod="fast")
    spec.selectWaves(low=25, up=120)
    return model, [spec]


def run(likelihood, k, nsteps):
    from emcee import moves

    from ampere.infer.emceesearch import EmceeSearch

    standard = likelihood == "standard"
    outdir = os.path.join(OUTPUT_DIR, f"{likelihood}_{k}")
    os.makedirs(outdir, exist_ok=True)
    model, dataset = build_problem(standard)
    os.chdir(outdir)
    np.random.seed(1000 + k)
    opt = EmceeSearch(model=model, data=dataset, nwalkers=NWALKERS,
                      moves=[(moves.DEMove(), 0.8), (moves.DESnookerMove(), 0.2)],
                      name=f"ngc6302_{likelihood}_{k}", namestyle="short")
    rng = np.random.default_rng(1000 + k)
    guess = []
    while len(guess) < NWALKERS:
        phys = MEDIAN + 0.3 * WIDTH * rng.standard_normal(15)
        if not (phys[12] > phys[11] and phys[14] > phys[13]):
            continue
        if standard:
            kern = np.abs(1e-10 * rng.standard_normal(2))
        else:
            kern = KERNEL * (1 + 0.01 * rng.standard_normal(2))
        cal = 10 ** (1e-10 * rng.standard_normal())  # its prior's own width
        guess.append(np.concatenate([phys, [cal], kern]))
    t0 = time.time()
    opt.optimise(nsamples=nsteps, burnin=0, guess=guess, preopt=False, progress=False)
    elapsed = time.time() - t0
    chain = opt.sampler.get_chain()
    np.savez_compressed(os.path.join(outdir, "chain.npz"), chain=chain,
                        lnprob=opt.sampler.get_log_prob(),
                        acceptance=opt.sampler.acceptance_fraction,
                        labels=np.array(opt.parLabels), seconds=elapsed)
    print(f"{likelihood}_{k}: {nsteps} steps of {NWALKERS} walkers in {elapsed:.0f} s "
          f"({elapsed / nsteps * 1e3:.0f} ms per step), acceptance "
          f"{opt.sampler.acceptance_fraction.mean():.3f}", flush=True)
    lp = opt.sampler.get_log_prob()
    print("  median lnprob, first and last tenth:", np.median(lp[: nsteps // 10]),
          np.median(lp[-nsteps // 10:]), flush=True)
    print(f"{likelihood}_{k}: done", flush=True)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
