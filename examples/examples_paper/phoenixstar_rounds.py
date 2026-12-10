#!/usr/bin/env python
"""
phoenixstar_rounds.py

A test for the second referee report on RASTI-25-077.R1, point 10: why are
four of the five spectroscopic estimates of Table 2 (Sect. 3.3) 2.7-4.5
posterior widths from their inputs, and does a second round of simulations
cure it?

The problem is phoenixstar.py's: a star (log L, Teff, log g, A_V, R_V) seen
through eight photometric bands (5 %) and a Gaia-RVS-like spectrum (R = 11000,
0.842-0.872 micron, 1 %), fitted with the legacy ``SBI_SNPE`` on the legacy
``Photometry`` and ``Spectrum`` objects with the same settings (calUnc =
0.0025, scaleLengthPrior = 0.01, 10 000 simulations).

ONE THING DIFFERS FROM THE PAPER'S RUN: the stellar spectra. phoenixstar.py
uses a Starfish emulator, and Starfish 0.4 does not import under numpy 2
(nptyping), so this script wraps the PHOENIX emulator of the v2 twin
(examples/phoenix_star/phoenix_emulator.npz, read with numpy alone) in a
legacy ``Model``. Same grid, same parameters, same truth; the inference code
is the reviewed version's. The numbers are therefore a diagnosis of the
method on this problem, not a replacement for Table 2.

Every run sees the SAME observed data (seed below). Modes:

  npe1_s<k>   one round, 10 000 simulations, training seed k   (the paper's set-up)
  npe2_s<k>   two rounds of 10 000 (``n_rounds=2``)
  npe1big_s<k> one round, 20 000 simulations (the two-round budget in one round)
  emcee       the legacy likelihood sampled with emcee from a ball start:
              the reference posterior for these data

A mode prefixed ``coarse-`` (``coarse-npe1_s1``, ``coarse-emcee``) repeats
phoenixstar.py's own construction of the data instead: the model lives on
that script's grid (10**linspace(-0.5, 1, 2000), R ~ 580, 21 points across
the RVS window, the high-resolution spectrum point-sampled onto it), the
observed spectrum is made from it with spectres (flux-conserving), and the
fit resamples the same model with numpy.interp (resampleMethod="fast"). The
data and the simulator then disagree at the truth before any noise is added.

Two rounds: the legacy ``optimise(n_rounds=2)`` raises under sbi 0.26 (the
proposal must be a copy of the density estimator), so ``npe2`` runs round 1
through the legacy method and round 2 here, with the legacy code's own steps
and that one deepcopy.

Output: ./phoenixstar_rounds/<mode>/result.npz (+ the legacy plots and log).

Usage:  python phoenixstar_rounds.py <mode> [<mode> ...]
"""

import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.stats import uniform

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, REPO)

import ampere  # noqa: E402
from ampere.models import Model  # noqa: E402
from examples.phoenix_star import emulator as twin  # noqa: E402

# PHOENIX_EMULATOR=paper selects the retrained emulator of
# phoenix_emulator_paper.py (the committed one loses its temperature
# dependence between its log g nodes, and the truth here is log g = 4.37);
# its results go to a separate directory.
PAPER_EMULATOR = os.environ.get("PHOENIX_EMULATOR") == "paper"
EMULATOR_FILE = os.path.join(HERE, "phoenix_emulator_paper.npz") if PAPER_EMULATOR else None
OUTPUT_DIR = os.path.join(HERE, "phoenixstar_rounds_fixed" if PAPER_EMULATOR else "phoenixstar_rounds")

DATA_SEED = 20261202
THETA_TRUE = np.array([np.log10(4.68), 6750.0, 4.37, 1.0, 3.2])
LABELS = ["log(L)", "T_eff", "log(g)", "A(V)", "R(V)"]
DISTANCE = 100.0  # pc
FILTERS = np.array(
    ["Gaia_BP", "Gaia_G", "Gaia_RP", "2MASS_J", "2MASS_H", "2MASS_Ks", "WISE_RSR_W1", "WISE_RSR_W2"]
)
PHOT_NOISE = 0.05
SPEC_NOISE = 0.01
NSIM = 10000
NPOST = 10000


class EmulatedStellarModel(Model):
    """phoenixstar.py's StarfishStellarModel on the v2 twin's PHOENIX emulator.

    Returns F_nu (Jy) on one monotonic grid: the SED segment (R ~ 200,
    extrapolated as lambda^-2 beyond 5.5 micron) with the RVS window replaced
    by the R = 11000 segment.
    """

    def __init__(
        self,
        distance=DISTANCE,
        lims=np.array([[-1, 1], [6000, 8000], [4, 5], [0, 3], [2.9, 4.0]]),
        coarse=False,
        **kwargs,
    ):
        self.coarse = coarse
        self.distance = distance
        self.parLabels = list(LABELS)
        self.npars = 5
        self.npars_ptform = 5
        self.lims = lims
        self.priors = [uniform(lim[0], lim[1] - lim[0]) for lim in lims]

        data = twin.load_emulator(EMULATOR_FILE) if EMULATOR_FILE else twin.load_emulator()
        rvs = np.asarray(data.segment_b, dtype=float)
        sed = np.geomspace(0.316, 10.0, 800)
        pad = 2e-4
        sed = sed[(sed < rvs[0] - pad) | (sed > rvs[-1] + pad)]
        self.ops = twin.NUMPY_OPS
        self.arrays = twin.emulator_arrays(self.ops, data)
        self.plan_sed = twin.channel_plan(data, "sed", sed)
        self.plan_rvs = twin.channel_plan(data, "rvs", rvs)
        self.parr_sed = twin.plan_arrays(self.ops, self.plan_sed)
        self.parr_rvs = twin.plan_arrays(self.ops, self.plan_rvs)
        wl = np.concatenate([sed, rvs])
        self.order = np.argsort(wl)
        self.fine_wavelength = wl[self.order]
        self.rvs_grid = rvs
        # phoenixstar.py's model grid, for the coarse construction
        self.coarse_grid = 10 ** np.linspace(-0.5, 1.0, 2000)
        self.wavelength = self.coarse_grid if coarse else self.fine_wavelength

    def __call__(self, logl, teff, logg, av, rv, **kwargs):
        shape = twin.log_shape(self.ops, self.arrays, teff, logg, 0.0)
        parts = [
            twin.star_log_flux(self.ops, plan, parr, shape, logl, self.distance, av, rv)
            for plan, parr in ((self.plan_sed, self.parr_sed), (self.plan_rvs, self.parr_rvs))
        ]
        flux = 10.0 ** np.concatenate(parts)[self.order]
        if self.coarse:  # point-sampled in log-log, as StarfishStellarModel does
            flux = 10.0 ** np.interp(
                np.log10(self.coarse_grid), np.log10(self.fine_wavelength), np.log10(flux)
            )
        return {"spectrum": {"wavelength": self.wavelength, "flux": flux}}

    def lnprior(self, theta, **kwargs):
        return np.sum([self.priors[i].logpdf(theta[i]) for i in range(len(theta))])

    def prior_transform(self, u, **kwargs):
        return np.array([self.priors[i].ppf(u[i]) for i in range(len(u))])


def build_problem(coarse=False, standard=False):
    """The model and the two legacy data objects, with the fixed observation."""
    from ampere.data import Photometry, Spectrum
    from ampere.utils.pyphot_compat import get_unit

    rng = np.random.default_rng(DATA_SEED)
    model = EmulatedStellarModel(coarse=coarse)
    res = model(*THETA_TRUE)
    wl, fnu = res["spectrum"]["wavelength"], res["spectrum"]["flux"]

    libname = os.path.join(os.path.dirname(ampere.__file__), "ampere_allfilters.hd5")
    # a placeholder object first, so that the synthetic photometry is computed
    # by exactly the code the likelihood and the simulator use
    photometry = Photometry(
        filterName=FILTERS, value=np.ones(len(FILTERS)), uncertainty=np.ones(len(FILTERS)),
        photunits="Jy", libName=libname,
    )
    photometry.reloadFilters(wl)
    flam = fnu / wl**2
    sed = np.array(
        [
            f.get_flux(wl * get_unit("micron"), flam * get_unit("flam"), axis=-1).value * lp**2
            for f, lp in zip(photometry.filters, photometry.wavelength)
        ]
    )
    photunc = PHOT_NOISE * sed
    sed_obs = sed + rng.standard_normal(len(sed)) * photunc
    photometry = Photometry(
        filterName=FILTERS, value=sed_obs, uncertainty=photunc, photunits="Jy", libName=libname
    )
    photometry.reloadFilters(wl)

    specwaves = model.rvs_grid
    if coarse:
        from spectres import spectres

        spec = spectres(specwaves, wl, fnu, verbose=False)  # phoenixstar.py line 228
    else:
        spec = np.interp(specwaves, wl, fnu)
    specunc = SPEC_NOISE * spec
    spec_obs = spec + rng.standard_normal(len(spec)) * specunc
    # standard: the correlated-noise priors shrunk to nothing, as the paper's
    # flexible_likelihood_comparison.py does; the calibration term is kept
    gp_kw = dict(scaleLengthPrior=1e-10, covWeightPrior=1e-10) if standard else dict(scaleLengthPrior=0.01)
    spectrum = Spectrum(specwaves, spec_obs, specunc, "um", "Jy", calUnc=0.0025, **gp_kw)
    spectrum.setResampler(resampleMethod="fast")
    return model, [photometry, spectrum]


def seed_everything(seed):
    """Seed numpy and torch, and make the legacy code's unseeded
    ``np.random.default_rng()`` calls draw from one seeded stream."""
    import torch

    np.random.seed(seed)
    torch.manual_seed(seed)
    shared = np.random.default_rng(seed)
    np.random.default_rng = lambda *a, **k: shared  # test-script reproducibility only


def run_npe(mode, outdir):
    import torch
    from ampere.infer.sbi import SBI_SNPE

    coarse = mode.startswith("coarse-")
    photonly = mode.startswith("phot-")  # the photometry-only column of Table 2
    standard = mode.startswith("std-")  # no correlated noise (referee point 8)
    kind, seedtag = mode.removeprefix("coarse-").removeprefix("phot-").removeprefix("std-").split("_s")
    seed = 1000 + int(seedtag)
    n_rounds = 2 if kind == "npe2" else 1
    nsim = 2 * NSIM if kind == "npe1big" else NSIM
    torch.set_num_threads(2)

    model, dataset = build_problem(coarse, standard)  # before seeding: the data seed is its own
    if photonly:
        dataset = dataset[:1]
    seed_everything(seed)
    opt = SBI_SNPE(model=model, data=dataset, name=mode, namestyle="short")
    opt.optimise(nsamples=nsim, nsamples_post=NPOST, n_rounds=1)
    if n_rounds > 1:
        import copy

        from sbi.inference.posteriors import DirectPosterior

        obs = []
        for d in dataset:
            obs.extend(d.value[d.mask])
        obs = torch.Tensor(obs)
        samples_round1 = np.asarray(opt.samples)
        thetas_round1 = np.asarray(opt.thetas)
        proposal = DirectPosterior(
            copy.deepcopy(opt.density_estimator), opt.prior, enable_transform=False
        )
        proposal.set_default_x(obs)
        thetas = proposal.sample((nsim,))
        sims = torch.Tensor(opt.simulate_vector(thetas.detach().numpy()))
        estimator = opt.sampler.append_simulations(thetas, sims, proposal=proposal).train()
        opt.posterior = DirectPosterior(estimator, opt.prior, enable_transform=False)
        opt.posterior.set_default_x(obs)
        opt.samples = opt.posterior.sample((NPOST,))
        opt.thetas = thetas

    out = dict(
        samples=np.asarray(opt.samples),
        labels=np.array(opt.parLabels),
        truth=THETA_TRUE,
        nsim=nsim,
        n_rounds=n_rounds,
        seed=seed,
    )
    if n_rounds > 1:
        # the first round's posterior at the same observation, and the proposals
        out["samples_round1"] = samples_round1
        out["thetas_round1"] = thetas_round1
        out["thetas_round2"] = np.asarray(opt.thetas)
    else:
        out["thetas_round1"] = np.asarray(opt.thetas)
    np.savez(os.path.join(outdir, "result.npz"), **out)
    try:
        opt.postProcess(logx=True, logy=True)
    except Exception as exc:
        print(f"{mode}: postProcess failed: {exc!r}", flush=True)


def run_npe_marginal(mode, outdir):
    """The nuisance parameters marginalised by simulation: the legacy sampler
    draws all eight parameters and the legacy simulator makes the observables
    (so the noise model, flexible or standard, is in the simulations), but the
    network is trained on the five physical parameters only. Legacy's
    SBI_SNPE cannot do this, so the training is done here with sbi directly
    (same NPE-C and default masked autoregressive flow)."""
    import torch
    from sbi.inference import NPE_C
    from sbi.utils import BoxUniform
    from ampere.infer.sbi import SBI_SNPE

    core = mode.removeprefix("marg-")
    standard = core.startswith("std-")
    seed = 1000 + int(core.split("_s")[1])
    torch.set_num_threads(2)
    model, dataset = build_problem(False, standard)
    seed_everything(seed)
    opt = SBI_SNPE(model=model, data=dataset, name=mode, namestyle="short")
    thetas = np.asarray(opt.sample(NSIM))
    sims = torch.Tensor(opt.simulate_vector(thetas))
    lims = torch.Tensor(model.lims)
    prior = BoxUniform(lims[:, 0], lims[:, 1])
    trainer = NPE_C(prior=prior, density_estimator="maf")
    estimator = trainer.append_simulations(torch.Tensor(thetas[:, :5]), sims).train()
    posterior = trainer.build_posterior(estimator)
    obs = []
    for d in dataset:
        obs.extend(d.value[d.mask])
    samples = posterior.sample((NPOST,), x=torch.Tensor(obs))
    np.savez(
        os.path.join(outdir, "result.npz"),
        samples=np.asarray(samples),
        labels=np.array(LABELS),
        truth=THETA_TRUE,
        nsim=NSIM,
        seed=seed,
    )


def run_emcee(mode, outdir):
    from emcee import moves
    from scipy.optimize import least_squares
    from ampere.infer.emceesearch import EmceeSearch

    model, dataset = build_problem(mode.startswith("coarse-"), mode.startswith("std-"))
    seed_everything(77)
    rng = np.random.default_rng()
    nwalkers, nsteps, burnin = 40, 3000, 1000
    opt = EmceeSearch(
        model=model,
        data=dataset,
        nwalkers=nwalkers,
        moves=[(moves.DEMove(), 0.8), (moves.DESnookerMove(), 0.2)],
        vectorize=False,
        name=mode,
        namestyle="short",
    )
    phot, spec = dataset

    def resid(p):
        r = model(*p)["spectrum"]
        ms = np.interp(spec.wavelength, r["wavelength"], r["flux"])
        return (ms - spec.value) / spec.uncertainty

    lims = model.lims
    sol = least_squares(resid, lims.mean(axis=1), bounds=lims.T, x_scale=lims[:, 1] - lims[:, 0])
    # one emcee stage from the least-squares point, refined by the sampler's own burn-in
    ball = 1e-3 * (lims[:, 1] - lims[:, 0])
    guess = []
    for _ in range(nwalkers):
        phys = np.clip(sol.x + ball * rng.standard_normal(5), lims[:, 0] + 1e-9, lims[:, 1] - 1e-9)
        nuis = spec.prior_transform(rng.uniform(size=3))
        guess.append(np.concatenate([phys, nuis]))
    opt.optimise(nsamples=nsteps, burnin=burnin, guess=guess, preopt=False, progress=False)
    chain = opt.sampler.get_chain()
    np.savez(
        os.path.join(outdir, "result.npz"),
        chain=chain,
        lnprob=opt.sampler.get_log_prob(),
        samples=chain[burnin:].reshape(-1, chain.shape[-1]),
        acceptance=opt.sampler.acceptance_fraction,
        labels=np.array(opt.parLabels),
        truth=THETA_TRUE,
        start=sol.x,
        burnin=burnin,
    )
    try:
        opt.postProcess()
    except Exception as exc:
        print(f"{mode}: postProcess failed: {exc!r}", flush=True)


def run(mode):
    outdir = os.path.join(OUTPUT_DIR, mode)
    os.makedirs(outdir, exist_ok=True)
    os.chdir(outdir)
    if os.path.exists(os.path.join(outdir, "result.npz")):
        print(f"{mode}: already done", flush=True)
        return
    if mode.startswith("marg-"):
        run_npe_marginal(mode, outdir)
    else:
        (run_emcee if mode.endswith("emcee") else run_npe)(mode, outdir)
    print(f"{mode}: done", flush=True)


if __name__ == "__main__":
    for mode in sys.argv[1:]:
        run(mode)
