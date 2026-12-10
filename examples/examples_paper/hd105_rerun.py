#!/usr/bin/env python
"""
hd105_rerun.py

A re-run of the paper's Sect. 3.4 (HD 105, a star with a debris disc) for the
second referee report on RASTI-25-077.R1 (points 2, 8, 13, 14, 19): the chain
of the August 2023 run was not kept, so the figures cannot be re-drawn, the
run cannot be archived, and there is no standard-likelihood fit to compare
with.

The problem is examples/star_disc.py's: a PHOENIX photosphere plus a modified
blackbody, fitted to the photometry of HD105_SED.vot and the Spitzer/IRS
spectrum with the legacy ``Photometry`` and ``Spectrum`` objects and the
legacy ``EmceeSearch``.

WHAT DIFFERS FROM examples/star_disc.py, and why:

* The photosphere. ``QuickSEDModel`` needs Starfish, which does not import
  under numpy 2. As in phoenixstar_rounds.py (Sect. 3.3), the PHOENIX
  emulator of the v2 twin, retrained by phoenix_emulator_paper.py (see that
  script for why), is wrapped in a legacy ``Model``; the dust term is
  ``QuickSEDModel.__call__``'s, transcribed (examples/star_disc/star_disc.py,
  ``dust_flux``).
* The inverse-square law. ``QuickSEDModel`` divides the star by 4 pi d^2
  although ``fbol_1l1p`` already carries the 4 pi, so its photosphere is 4 pi
  too faint for a given luminosity. Not reproduced here.
* The flux conversion. ``QuickSEDModel`` (and the twin emulator, which
  copied it) converts F_lambda per angstrom to Jy with 3.34e5 lambda^2; the
  factor is 3.34e4. With the 4 pi above, the legacy photosphere was
  10 / (4 pi) = 0.80 of the flux its luminosity implies, so a fitted
  luminosity was 1.26 times the true one. Corrected here.
* The priors are the ones the paper states (Sect. 3.4): L 1.0-1.4 L_sun,
  Teff 5500-6500 K, log g 4.0-5.0, [Fe/H] 0.0-0.5, T_dust 30-100 K,
  lambda_0 50-500 micron, beta 0-4, and log10 of the dust scale in au in
  -3..3 (the script's parameter). The script's own box was 0.7-1.3 L_sun,
  log g 4.1-4.9, [Fe/H] 0.01-0.1.
* The synthetic Gaia-RVS spectrum of the script (generated at the Marshall et
  al. 2018 parameters) is NOT fitted: it is simulated from the values the
  result is compared with.
* The budget is the paper's: 40 walkers, 10 000 steps, 4 000 discarded.

Modes:
  flexible   the IRS chunks with the default kernel priors (0.2, 0.1 micron)
             and calibration prior (sigma 0.01)
  standard   the kernel priors shrunk to 1e-10, the calibration prior kept
  smoke      a 200-step flexible run, to time it
A ``-nouvby`` suffix (``flexible-nouvby``) drops the four Stromgren points,
which were added to the table in October 2026 (PR #83) and which the 2023 run
never saw. A ``-corrected`` suffix replaces the optical rows by fluxes
re-derived from the catalogue magnitudes (see ``corrected_table``) and adds
Gaia DR3 G, BP and RP.

Output: ./hd105_rerun/<mode>/chain.npz (+ the legacy plots and log).

Usage:  python hd105_rerun.py <mode> [<mode> ...]
"""

import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.stats import halfnorm, uniform

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, REPO)

import ampere  # noqa: E402
from ampere.models import Model  # noqa: E402
from examples.phoenix_star import emulator as twin  # noqa: E402
from examples.star_disc.star_disc import dust_flux  # noqa: E402

OUTPUT_DIR = os.path.join(HERE, "hd105_rerun")
DATA_DIR = os.path.join(REPO, "examples", "star_disc")
PARALLAX = 25.7534  # mas, Gaia DR3 (examples/star_disc.py)
DISTANCE = 1000.0 / PARALLAX
LABELS = ["lstar", "tstar", "log_g", "[fe/h]", "Adust", "tdust", "lam0", "beta"]
LIMS = np.array(
    [
        [1.0, 1.4],
        [5500.0, 6500.0],
        [4.0, 5.0],
        [0.0, 0.5],
        [-3.0, 3.0],
        [30.0, 100.0],
        [50.0, 500.0],
        [0.0, 4.0],
    ]
)
MARSHALL = np.array([1.216, 6034.0, 4.478, 0.02, np.nan, 50.0, 100.0, 1.0])
SEED = 20261207
# the retrained emulator (phoenix_emulator_paper.py): the committed one loses its
# temperature dependence between its log g nodes
EMULATOR = os.path.join(HERE, "phoenix_emulator_paper.npz")
NWALKERS, NSTEPS, BURNIN = 40, 10000, 4000
if os.environ.get("HD105_LONG"):  # the final chains: five times the pilot's length
    NSTEPS, BURNIN = 50000, 5000
    OUTPUT_DIR = os.path.join(HERE, "hd105_rerun_long")


class EmulatedStarDisc(Model):
    """QuickSEDModel on the v2 twin's PHOENIX emulator: F_nu (Jy) on the
    script's grid, star (extrapolated as lambda^-2 beyond 5.5 micron) plus
    QuickSED's modified blackbody."""

    def __init__(self, lims=LIMS, distance=DISTANCE, **kwargs):
        self.wavelength = np.logspace(np.log10(0.31), np.log10(10000), 1000, endpoint=True)
        self.distance = distance
        self.parLabels = list(LABELS)
        self.npars = 8
        self.npars_ptform = 8
        self.lims = np.asarray(lims, dtype=float)
        self.priors = [uniform(lo, hi - lo) for lo, hi in self.lims]
        data = twin.load_emulator(EMULATOR)
        self.ops = twin.NUMPY_OPS
        self.arrays = twin.emulator_arrays(self.ops, data)
        self.plan = twin.channel_plan(data, "sed", self.wavelength, extinction=False)
        self.parr = twin.plan_arrays(self.ops, self.plan)

    def star(self, lstar, tstar, gstar, zstar):
        shape = twin.log_shape(self.ops, self.arrays, tstar, gstar, zstar)
        # FNU_CORRECTION: the twin emulator converts F_lambda (per angstrom)
        # to Jy with 3.34e5 lambda_A^2, the constant of the legacy scripts;
        # the conversion is 3.34e4 (lambda^2 / c in Jy), so its fluxes are ten
        # times too bright for a given luminosity. Checked on a 1 L_sun,
        # 5772 K star: bolometric flux 9.7 times L / (4 pi d^2) before the
        # correction.
        return 10.0 ** (
            np.asarray(
                twin.star_log_flux(self.ops, self.plan, self.parr, shape, np.log10(lstar), self.distance)
            )
            - 1.0
        )

    def dust(self, Adust, tdust, lam0, beta):
        return dust_flux(self.wavelength, Adust, tdust, lam0, beta, self.distance)

    def __call__(self, lstar, tstar, gstar, zstar, Adust, tdust, lam0, beta, **kwargs):
        # the legacy lnprob evaluates the likelihood even where the prior is
        # -inf, so proposals outside the box reach here: clip them (their
        # posterior is -inf whatever the model returns)
        lstar, tstar, gstar, zstar, Adust, tdust, lam0, beta = np.clip(
            [lstar, tstar, gstar, zstar, Adust, tdust, lam0, beta], self.lims[:, 0], self.lims[:, 1]
        )
        flux = self.star(lstar, tstar, gstar, zstar) + self.dust(Adust, tdust, lam0, beta)
        self.modelFlux = flux
        return {"spectrum": {"wavelength": self.wavelength, "flux": flux}}

    def lnprior(self, theta, **kwargs):
        theta = np.asarray(theta)[: self.npars]
        if np.all((self.lims[:, 0] < theta) & (theta < self.lims[:, 1])):
            return 0.0
        return -np.inf

    def prior_transform(self, u, **kwargs):
        return (self.lims[:, 1] - self.lims[:, 0]) * u + self.lims[:, 0]


# Optical photometry re-derived from the catalogue magnitudes (2026-12-07).
# Stromgren: Paunzen (2015), V = 7.509, b-y = 0.373, m1 = 0.178, c1 = 0.317.
# Johnson: Mermilliod et al. (1997) as quoted by Marshall et al. (2018),
# V = 7.513, B-V = 0.600. Gaia DR3 (source 4995853014646189696).
UVBY = dict(V=7.509, by=0.373, m1=0.178, c1=0.317)
VEGA_UVBY = dict(V=0.03, by=0.003, m1=0.157, c1=1.088)
JOHNSON = {"GROUND_JOHNSON_B": 8.113, "GROUND_JOHNSON_V": 7.513}
GAIA = {"Gaia_G": 7.395556, "Gaia_BP": 7.684234, "Gaia_RP": 6.9335046}
OPTICAL_FLOOR = 0.02  # fractional uncertainty adopted for the re-derived points


def uvby(V, by, m1, c1):
    y = V
    b = y + by
    v = b + m1 + by
    u = v + c1 + (v - b)
    return {"STROMGREN_U": u, "STROMGREN_V": v, "STROMGREN_B": b, "STROMGREN_Y": y}


def corrected_table(votable, libname, workdir):
    """HD105_SED.vot with its optical rows re-derived, written to *workdir*.

    The table's Stromgren fluxes were converted as if Vega had u = v = b = y
    = 0 (its u is 1.44), and its "Johnson" B and V are Tycho B_T and V_T
    fluxes. Here every magnitude m becomes F = F_Vega 10^(-0.4 (m - m_Vega))
    with the library filter's Vega flux; m_Vega is Vega's own uvby magnitude
    for the Stromgren bands and 0.03 for the others.
    """
    import pyphot
    from astropy.table import Table, vstack

    table = Table.read(votable, format="votable")
    names = np.array([str(n) for n in table["sed_filter"]])
    mags = {**uvby(**UVBY), **JOHNSON, **GAIA}
    vega = {**uvby(**VEGA_UVBY), **{k: 0.03 for k in list(JOHNSON) + list(GAIA)}}
    filters = pyphot.get_library(libname).load_filters(list(mags))
    keep = ~np.isin(names, list(mags))
    rows = Table(names=table.colnames, dtype=[table[c].dtype for c in table.colnames])
    for f in filters:
        flux = f.Vega_zero_Jy.value * 10 ** (-0.4 * (mags[f.name] - vega[f.name]))
        rows.add_row([f.name, flux, OPTICAL_FLOOR * flux])
        print(f"corrected photometry: {f.name:<18s} {flux:.4f} Jy", flush=True)
    out = vstack([rows, table[keep]])
    for c in table.colnames:
        out[c].unit = table[c].unit
    path = os.path.join(workdir, "HD105_SED_corrected.vot")
    out.write(path, format="votable", overwrite=True)
    return path


def build_problem(standard=False, stromgren=True, workdir=".", corrected=False):
    from ampere import data

    model = EmulatedStarDisc()
    libname = os.path.join(os.path.dirname(ampere.__file__), "ampere_allfilters.hd5")
    votable = os.path.join(DATA_DIR, "HD105_SED.vot")
    if not stromgren:  # the table as the 2023 run saw it: no uvby rows
        from astropy.table import Table

        table = Table.read(votable, format="votable")
        col = [c for c in table.colnames if "filter" in c.lower()][0]
        keep = np.array(["STROMGREN" not in str(name) for name in table[col]])
        votable = os.path.join(workdir, "HD105_SED_no_uvby.vot")
        table[keep].write(votable, format="votable", overwrite=True)
    if corrected:
        votable = corrected_table(votable, libname, workdir)
    photometry = data.Photometry.fromFile(votable, format="votable", libName=libname)
    # the reader has already dropped the two filters the library lacks (ALMA
    # band 6 and ATCA 9 mm, which the paper omits) but keeps a mask of the
    # original length, on which reloadFilters fails; the mask is all-true now
    photometry.filterMask = np.ones(len(photometry.filterName), dtype=bool)
    photometry.reloadFilters(model.wavelength)
    irs = data.Spectrum.fromFile(
        os.path.join(DATA_DIR, "cassis_yaaar_spcfw_5295616t.fits"),
        format="SPITZER-YAAAR",
        filetype="fits",
    )
    if standard:  # the kernel priors shrunk to nothing; the calibration prior kept
        for chunk in irs:
            chunk.covWeightPrior = halfnorm(loc=0.0, scale=1e-10)
            chunk.scaleLengthPrior = halfnorm(loc=0.0, scale=1e-10)
    return model, [photometry, *irs]


def seed_everything(seed):
    np.random.seed(seed)
    shared = np.random.default_rng(seed)
    np.random.default_rng = lambda *a, **k: shared  # test-script reproducibility only


def run(mode):
    from emcee import moves
    from scipy.optimize import minimize

    from ampere.infer.emceesearch import EmceeSearch

    outdir = os.path.join(OUTPUT_DIR, mode)
    os.makedirs(outdir, exist_ok=True)
    os.chdir(outdir)
    standard = mode.startswith("standard")
    nsteps, burnin = (200, 100) if mode.startswith("smoke") else (NSTEPS, BURNIN)
    model, dataset = build_problem(
        standard, not mode.endswith("-nouvby"), outdir, corrected=mode.endswith("-corrected")
    )
    seed_everything(SEED)
    rng = np.random.default_rng()
    opt = EmceeSearch(
        model=model,
        data=dataset,
        nwalkers=NWALKERS,
        moves=[(moves.DEMove(), 0.8), (moves.DESnookerMove(), 0.2)],
        vectorize=False,
        name="hd105_" + mode,
        namestyle="short",
    )
    spectra = dataset[1:]
    # nuisance start: calibration factor 1, the kernel at its prior's median
    nuis0 = np.concatenate(
        [[1.0, s.covWeightPrior.ppf(0.5), s.scaleLengthPrior.ppf(0.5)] for s in spectra]
    )
    start = np.array([1.2, 6000.0, 4.5, 0.05, 0.5, 50.0, 100.0, 1.0])
    width = LIMS[:, 1] - LIMS[:, 0]

    def neg(p):
        if not np.all((LIMS[:, 0] < p) & (p < LIMS[:, 1])):
            return 1e300
        return -opt.lnprob(np.concatenate([p, nuis0]))

    t0 = time.time()
    for _ in range(20):
        opt.lnprob(np.concatenate([start, nuis0]))
    print(f"{mode}: {(time.time() - t0) / 20 * 1e3:.1f} ms per posterior evaluation", flush=True)
    sol = minimize(neg, start, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-6, fatol=1e-6))
    print(f"{mode}: start point {np.round(sol.x, 4)}  lnprob {-sol.fun:.2f}", flush=True)
    guess = []
    for _ in range(NWALKERS):
        phys = np.clip(
            sol.x + 1e-3 * width * rng.standard_normal(8), LIMS[:, 0] + 1e-9, LIMS[:, 1] - 1e-9
        )
        nuis = np.concatenate([s.prior_transform(rng.uniform(size=3)) for s in spectra])
        guess.append(np.concatenate([phys, nuis]))
    t0 = time.time()
    opt.optimise(nsamples=nsteps, burnin=burnin, guess=guess, preopt=False, progress=False)
    elapsed = time.time() - t0
    chain = opt.sampler.get_chain()
    np.savez_compressed(
        os.path.join(outdir, "chain.npz"),
        chain=chain,
        lnprob=opt.sampler.get_log_prob(),
        acceptance=opt.sampler.acceptance_fraction,
        labels=np.array(opt.parLabels),
        start=sol.x,
        burnin=burnin,
        seconds=elapsed,
    )
    print(f"{mode}: {nsteps} steps in {elapsed:.0f} s, acceptance "
          f"{opt.sampler.acceptance_fraction.mean():.3f}", flush=True)
    flat = chain[burnin:].reshape(-1, chain.shape[-1])
    for lab, (lo, med, hi) in zip(opt.parLabels, np.percentile(flat, [16, 50, 84], axis=0).T):
        print(f"  {lab:<28s} {med:.5g}  -{med - lo:.3g} +{hi - med:.3g}", flush=True)
    if not mode.startswith("smoke"):
        try:
            opt.postProcess()
        except Exception as exc:
            print(f"{mode}: postProcess failed: {exc!r}", flush=True)
    print(f"{mode}: done", flush=True)


if __name__ == "__main__":
    for m in sys.argv[1:]:
        run(m)
