#!/usr/bin/env python
"""
flexible_likelihood_comparison.py

Demonstrates the behaviour of ampere's flexible likelihood under
controlled model misspecification, for the AMPERE paper revision.

This script:
  1. Defines a simple spectral model (ampere Model subclass)
  2. Generates synthetic observed spectra with four levels of
     misspecification (none, mild fringing, strong fringing,
     sharp unmodelled line)
  3. Fits each with both a "standard" likelihood (GP effectively
     disabled via tight priors) and a "flexible" likelihood
     (GP active with half-normal priors)
  4. Saves results to pickle and generates three comparison figures

Usage:
  python flexible_likelihood_comparison.py

Output:
  ./flexible_likelihood_comparison/
    ├── {scenario}_{likelihood}.pkl   (per-run pickles)
    ├── all_results.pkl               (combined results for plotting)
    ├── fig_spectra_residuals.pdf
    ├── fig_parameter_recovery.pdf
    └── fig_posteriors_1d.pdf

Notes:
  - Adjust GP_SETTINGS below if your version of ampere uses
    different keyword arguments for the GP hyperparameter priors.
  - The "standard" likelihood is achieved by setting GP priors
    to very small values; if ampere provides a flag to disable the
    GP entirely, that would be even cleaner.
  - MCMC settings (walkers, steps, burn-in) can be tuned in the
    MCMC CONFIGURATION section.
"""

import numpy as np
import os
import pickle
import matplotlib.pyplot as plt
from scipy.stats import uniform
from scipy.linalg import cho_factor, cho_solve
from emcee import moves

from ampere.models import Model
from ampere.data import Spectrum
from ampere.infer.emceesearch import EmceeSearch


# ============================================================
# CONFIGURATION
# ============================================================

# -- Output --
OUTPUT_DIR = './flexible_likelihood_comparison/'

# -- True model parameters --
TRUE_PARAMS = np.array([1.0, 3.0, 0.15, 0.10])
PARAM_NAMES = ['A', 'B', 'd1', 'd2']
PARAM_LABELS_LATEX = [r'$A$', r'$B$', r'$d_1$', r'$d_2$']
NPHYS = len(TRUE_PARAMS)

# -- Wavelength grid --
# Mimics a Gaia RVS-like range (842-872 nm)
N_WAVELENGTH = 200
WAVELENGTH = np.linspace(0.842, 0.872, N_WAVELENGTH)

# -- Noise --
NOISE_FRAC = 0.01  # 1% of true flux

# -- Random seed for reproducibility --
SEED = 42

# -- Misspecification scenarios --
SCENARIOS = {
    'none':          'No misspecification',
    'mild':          'Mild (smooth fringing)',
    'strong_smooth': 'Strong (smooth fringing)',
    'strong_sharp':  'Strong (sharp line)',
}

# -- GP / likelihood settings --
# "standard": GP effectively disabled (very tight priors)
# "flexible": GP active with weakly sparsity-inducing priors
#
# TODO: Check your version of ampere's Spectrum class for the
# complete set of GP configuration keywords. You may also have
# e.g. scaleFactorPrior or covAmplitudePrior. If so, set the
# standard case to a very small value and the flexible case to
# a physically motivated value.
GP_SETTINGS = {
    'standard': dict(
        calUnc=1e-10,
        scaleLengthPrior=1e-10,
        covWeightPrior=1e-10,
        # Add scaleFactorPrior=1e-10 here if available
    ),
    'flexible': dict(
        calUnc=1e-10,  # Use default calibration uncertainty if desired
        scaleLengthPrior=0.003,
        covWeightPrior=0.3,
        # Add scaleFactorPrior=0.05 here if available
    ),
}

# -- MCMC configuration --
NWALKERS = 40
NSAMPLES = 5000
BURNIN   = 2000
EMCEE_MOVES = [
    (moves.DEMove(), 0.8),
    (moves.DESnookerMove(), 0.2),
]


# ============================================================
# 1. MODEL DEFINITION
# ============================================================

class SimpleSpectralModel(Model):
    """
    A simple parametric spectral model: linear continuum with
    two Gaussian absorption lines.

    This is a toy model designed to demonstrate the flexible
    likelihood under controlled misspecification. It plays the
    same role as StarfishStellarModel in the stellar-parameters
    example, but with a simple analytic form.

    Parameters
    ----------
    A  : float
        Continuum amplitude at the reference wavelength.
    B  : float
        Continuum slope (flux per micron).
    d1 : float
        Fractional depth of absorption line 1 (at 849.8 nm).
    d2 : float
        Fractional depth of absorption line 2 (at 854.2 nm).
    """

    # Fixed line properties (not fitted)
    LINE1_CENTER = 0.8498   # micron
    LINE1_WIDTH  = 0.00035  # micron
    LINE2_CENTER = 0.8542   # micron
    LINE2_WIDTH  = 0.00030  # micron
    LAM_REF      = 0.857    # reference wavelength for continuum

    def __init__(self, wavelength,
                 lims=np.array([[0.5, 1.5],     # A
                                [-5.0, 12.0],   # B
                                [0.0, 0.5],     # d1
                                [0.0, 0.5]]),   # d2
                 **kwargs):
        self.wavelength = wavelength
        self.parLabels = ["A", "B", "d1", "d2"]
        self.npars = 4
        self.npars_ptform = 4
        self.priors = [uniform(lim[0], lim[1] - lim[0]) for lim in lims]

    def __call__(self, A, B, d1, d2):
        wl = self.wavelength
        continuum = A + B * (wl - self.LAM_REF)
        g1 = np.exp(-0.5 * ((wl - self.LINE1_CENTER) / self.LINE1_WIDTH)**2)
        g2 = np.exp(-0.5 * ((wl - self.LINE2_CENTER) / self.LINE2_WIDTH)**2)
        flux = continuum * (1.0 - d1 * g1 - d2 * g2)
        return {"spectrum": {"wavelength": wl, "flux": flux}}

    def lnprior(self, theta, **kwargs):
        return np.sum([self.priors[i].logpdf(theta[i])
                       for i in range(len(theta))])

    def prior_transform(self, u, **kwargs):
        return np.array([self.priors[i].ppf(u[i])
                         for i in range(len(u))])


# ============================================================
# 2. SYNTHETIC DATA GENERATION
# ============================================================

def generate_observed_spectrum(wavelength, true_params,
                                misspec_type='none',
                                noise_frac=NOISE_FRAC,
                                seed=SEED):
    """
    Generate a synthetic observed spectrum with controlled
    misspecification.

    The "true" spectrum is generated from the fitting model
    (SimpleSpectralModel) and then modified to introduce
    misspecification that the model cannot explain.

    Parameters
    ----------
    wavelength : array
        Wavelength grid in microns.
    true_params : array
        True values [A, B, d1, d2].
    misspec_type : str
        One of 'none', 'mild', 'strong_smooth', 'strong_sharp'.
    noise_frac : float
        Fractional noise level (relative to true flux).
    seed : int
        Random seed for reproducibility.

    Returns
    -------
    observed : array
        Observed flux values (with noise and misspecification).
    uncertainty : array
        Per-pixel 1-sigma uncertainties.
    """
    rng = np.random.default_rng(seed)

    # Generate the true spectrum from our fitting model
    A, B, d1, d2 = true_params
    model = SimpleSpectralModel(wavelength)
    true_flux = model(A, B, d1, d2)['spectrum']['flux']

    # Apply misspecification
    if misspec_type == 'none':
        full_flux = true_flux.copy()

    elif misspec_type == 'mild':
        # Weak quasi-periodic fringing (2.5% amplitude, ~0.003 um period)
        # Smooth and extended: the RBF kernel should capture this well
        fringe = 0.025 * np.sin(2 * np.pi * wavelength / 0.0028 + 0.5)
        full_flux = true_flux * (1.0 + fringe)

    elif misspec_type == 'strong_smooth':
        # Strong quasi-periodic fringing (7% amplitude)
        # Same character as mild but much larger amplitude
        fringe = 0.07 * np.sin(2 * np.pi * wavelength / 0.0028 + 0.5)
        full_flux = true_flux * (1.0 + fringe)

    elif misspec_type == 'strong_sharp':
        # Sharp unmodelled emission line at 863.0 nm
        # Narrow feature that the RBF kernel cannot capture well
        sharp = 0.12 * np.exp(-0.5 * ((wavelength - 0.8630) / 0.00035)**2)
        full_flux = true_flux * (1.0 + sharp)

    else:
        raise ValueError(f"Unknown misspecification type: {misspec_type}")

    # Add Gaussian noise
    uncertainty = noise_frac * np.abs(true_flux)
    observed = full_flux + rng.normal(0, uncertainty)

    return observed, uncertainty


# ============================================================
# 3. INFERENCE RUNNER
# ============================================================

def run_inference(wavelength, observed, uncertainty,
                  likelihood_type, scenario_key, output_dir):
    """
    Run ampere inference for one scenario + likelihood combination.

    Parameters
    ----------
    wavelength : array
        Wavelength grid.
    observed : array
        Observed flux.
    uncertainty : array
        Flux uncertainties.
    likelihood_type : str
        'standard' or 'flexible'.
    scenario_key : str
        Key into SCENARIOS dict (for naming output files).
    output_dir : str
        Directory to save results.

    Returns
    -------
    optimizer : EmceeSearch
        The fitted optimizer object (contains the sampler/chain).
    """
    # Create model
    model = SimpleSpectralModel(wavelength)

    # Create Spectrum data object with appropriate GP settings
    gp_kw = GP_SETTINGS[likelihood_type]
    spectrum = Spectrum(
        wavelength, observed, uncertainty,
        "um", "Jy",
        **gp_kw,
    )
    # Use fast resampling since model outputs on the same wavelength grid
    spectrum.setResampler(resampleMethod="fast")

    dataset = [spectrum]

    # Set up emcee
    run_name = f"{scenario_key}_{likelihood_type}"
    optimizer = EmceeSearch(
        model=model,
        data=dataset,
        nwalkers=NWALKERS,
        moves=EMCEE_MOVES,
        vectorize=False,
        name=run_name,
        namestyle="short",
    )

    # Run MCMC
    print(f"  [{likelihood_type:>8s}] {NWALKERS} walkers × {NSAMPLES} steps "
          f"(burn-in: {BURNIN})")
    optimizer.optimise(nsamples=NSAMPLES, burnin=BURNIN, guess='None')
    optimizer.postProcess()

    # Save the optimizer for later inspection
    pkl_path = os.path.join(output_dir, f"{run_name}.pkl")
    with open(pkl_path, 'wb') as f:
        pickle.dump(optimizer, f)
    print(f"  Saved → {pkl_path}")

    return optimizer


def extract_chain(optimizer, burnin=BURNIN):
    """
    Extract the post-burn-in MCMC chain from an EmceeSearch optimizer.

    Returns shape (n_samples, n_params) where n_params includes
    both physical and nuisance parameters.

    TODO: Adjust this function if your ampere version stores the
    chain differently. Common alternatives:
      - optimizer.sampler.get_chain(discard=burnin, flat=True)
      - optimizer.samples[burnin * nwalkers:]
      - optimizer.chain[:, burnin:, :].reshape(-1, ndim)
    """
    try:
        chain = optimizer.sampler.get_chain(discard=burnin, flat=True)
    except AttributeError:
        # Fallback: try the raw chain attribute
        raw = optimizer.sampler.chain  # shape (nwalkers, nsteps, ndim)
        chain = raw[:, burnin:, :].reshape(-1, raw.shape[-1])
    return chain


# ============================================================
# 4. PLOTTING
# ============================================================

def gp_predict(wavelength, residuals, noise, gp_amp, gp_len):
    """
    Compute GP predictive mean and standard deviation at the
    data points, for visualising the GP's explanation of the
    residuals.
    """
    dsq = (wavelength[:, None] - wavelength[None, :]) ** 2
    K = gp_amp**2 * np.exp(-0.5 * dsq / gp_len**2)
    C = K + np.diag(noise**2)
    L, low = cho_factor(C, lower=True)
    alpha = cho_solve((L, low), residuals)
    mu = K @ alpha
    v = cho_solve((L, low), K)
    var = np.diag(K) - np.sum(K * v, axis=0)
    return mu, np.sqrt(np.maximum(var, 0))


def make_figures(results, wavelength, output_dir):
    """
    Generate the three comparison figures.

    Parameters
    ----------
    results : dict
        Keyed by scenario, each value is a dict with keys:
        'observed', 'noise', 'chain_std', 'chain_flex'.
    wavelength : array
    output_dir : str
    """
    # ---- Colour scheme ----
    C_STD  = '#2166ac'  # blue  (standard likelihood)
    C_FLEX = "#ff1d38"  # red   (flexible likelihood)

    scenario_keys = list(SCENARIOS.keys())
    panel_labels  = ['(a)', '(b)', '(c)', '(d)']
    scenario_short = ['None', 'Mild\n(smooth)', 'Strong\n(smooth)',
                      'Strong\n(sharp)']

    model = SimpleSpectralModel(wavelength)

    # ========================================================
    # FIGURE 1: Spectra, fits, and residuals
    # ========================================================
    fig1, axes1 = plt.subplots(
        4, 2, figsize=(7, 9.5),
        sharey='col', sharex='col',
        gridspec_kw={'width_ratios': [1.2, 1],
                     'hspace': 0.08, 'wspace': 0.33})

    for row, key in enumerate(scenario_keys):
        r = results[key]
        obs, noi = r['observed'], r['noise']

        # Median physical-parameter estimates
        med_std  = np.median(r['chain_std'][:, :NPHYS], axis=0)
        med_flex = np.median(r['chain_flex'][:, :NPHYS], axis=0)
        fit_std  = model(*med_std)['spectrum']['flux']
        fit_flex = model(*med_flex)['spectrum']['flux']
        true_flux = model(*TRUE_PARAMS)['spectrum']['flux']

        # ---- Left: data + model fits ----
        ax = axes1[row, 0]
        ax.errorbar(wavelength, obs, yerr=noi, fmt='.', color='0.6',
                     ms=2.0, lw=0.7, alpha=0.8, zorder=1, rasterized=True)
        ax.plot(wavelength, true_flux, color='0.6', lw=1.7, ls='--',
                zorder=2, label='Truth')
        ax.plot(wavelength, fit_std, color=C_STD, lw=2.1, zorder=3,
                label='Standard')
        ax.plot(wavelength, fit_flex, color=C_FLEX, lw=1.0, ls='-',
                zorder=3, alpha=0.8, label='Flexible')
        ax.set_ylabel('Flux (arb.)')
        ax.text(0.02, 0.93,
                f'{panel_labels[row]} {SCENARIOS[key]}',
                transform=ax.transAxes, fontsize=7.5, fontweight='bold',
                va='top',
                bbox=dict(boxstyle='round,pad=0.3', fc='white',
                          ec='0.8', alpha=0.9))
        if row == 0:
            ax.legend(loc='upper right', framealpha=0.9, fontsize=7)
        if row < 3:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel(r'Wavelength ($\mu$m)')

        # ---- Right: residuals ----
        ax2 = axes1[row, 1]
        res_std  = obs - fit_std
        res_flex = obs - fit_flex

        ax2.axhline(0, color='0.7', lw=0.5)
        ax2.fill_between(wavelength, -noi, noi, color='0.7', alpha=0.5,
                          zorder=0,
                          label=(r'$\pm 1\sigma$ noise'
                                 if row == 0 else None))
        ax2.plot(wavelength, res_std, '.', color=C_STD, ms=2.3,
                  alpha=0.75, zorder=2, rasterized=True,
                  label='Standard' if row == 0 else None)
        ax2.plot(wavelength, res_flex, '.', color=C_FLEX, ms=2.3,
                  alpha=0.75, zorder=2, rasterized=True,
                  label='Flexible' if row == 0 else None)

        # GP prediction for the flexible case
        # The chain columns after the physical params are nuisance
        # params. The last two are typically cov_scale_factor and
        # cov_scale_length. Adjust the indices if your ampere
        # version orders them differently.
        chain_flex = r['chain_flex']
        if chain_flex.shape[1] > NPHYS and key != 'none':
            try:
                gp_amp_med = np.median(chain_flex[:, -2])
                gp_len_med = np.median(chain_flex[:, -1])
                gp_mu, gp_sd = gp_predict(wavelength, res_flex, noi,
                                           gp_amp_med, gp_len_med)
                ax2.fill_between(wavelength,
                                  gp_mu - gp_sd, gp_mu + gp_sd,
                                  color=C_FLEX, alpha=0.12, zorder=1)
                ax2.plot(wavelength, gp_mu, color=C_FLEX, lw=0.7,
                          alpha=0.6, zorder=1)
            except Exception as e:
                print(f"  Warning: GP prediction failed for {key}: {e}")

        ax2.set_ylabel('Residuals')
        if row == 0:
            ax2.legend(loc='upper right', framealpha=0.9, fontsize=6)
        if row < 3:
            ax2.tick_params(labelbottom=False)
        else:
            ax2.set_xlabel(r'Wavelength ($\mu$m)')

    path1 = os.path.join(output_dir, 'fig_spectra_residuals.pdf')
    fig1.savefig(path1, bbox_inches='tight', dpi=200)
    plt.close(fig1)
    print(f"Saved {path1}")

    # ========================================================
    # FIGURE 2: Parameter recovery (Figure 3 style)
    # ========================================================
    fig2, axes2 = plt.subplots(1, NPHYS, figsize=(7.5, 2.8),
                               sharey=False)
    xpos = np.arange(len(scenario_keys))
    off = 0.13

    for col in range(NPHYS):
        ax = axes2[col]
        truth = TRUE_PARAMS[col]

        for i, key in enumerate(scenario_keys):
            r = results[key]

            # Standard
            ss = r['chain_std'][:, col]
            ms = np.median(ss)
            ax.errorbar(
                i - off, ms,
                yerr=[[ms - np.percentile(ss, 16)],
                      [np.percentile(ss, 84) - ms]],
                fmt='o', color=C_STD, ms=4.5, capsize=2.5, lw=1.2,
                label=('Standard' if i == 0 and col == 0 else None),
                zorder=3)

            # Flexible
            sf = r['chain_flex'][:, col]
            mf = np.median(sf)
            ax.errorbar(
                i + off, mf,
                yerr=[[mf - np.percentile(sf, 16)],
                      [np.percentile(sf, 84) - mf]],
                fmt='s', color=C_FLEX, ms=4.5, capsize=2.5, lw=1.2,
                label=('Flexible' if i == 0 and col == 0 else None),
                zorder=3)

        ax.axhline(truth, color='0.4', ls='--', lw=0.8, zorder=1)
        ax.set_xticks(xpos)
        ax.set_xticklabels(scenario_short, fontsize=6.5)
        ax.set_title(PARAM_LABELS_LATEX[col], fontsize=11)
        ax.yaxis.grid(True, alpha=0.3, lw=0.5)
        ax.set_axisbelow(True)
        if col == 0:
            ax.legend(loc='best', framealpha=0.9, fontsize=7)

    fig2.tight_layout()
    path2 = os.path.join(output_dir, 'fig_parameter_recovery.pdf')
    fig2.savefig(path2, bbox_inches='tight', dpi=200)
    plt.close(fig2)
    print(f"Saved {path2}")

    # ========================================================
    # FIGURE 3: 1D posterior distributions
    # ========================================================
    fig3, axes3 = plt.subplots(4, NPHYS, figsize=(7.5, 7.5))

    for row, key in enumerate(scenario_keys):
        r = results[key]
        for col in range(NPHYS):
            ax = axes3[row, col]
            ss = r['chain_std'][:, col]
            sf = r['chain_flex'][:, col]
            allv = np.concatenate([ss, sf])
            bins = np.linspace(np.percentile(allv, 0.5),
                               np.percentile(allv, 99.5), 45)

            ax.hist(ss, bins=bins, density=True, alpha=0.45,
                    color=C_STD,
                    label=('Standard'
                           if row == 0 and col == 0 else None))
            ax.hist(sf, bins=bins, density=True, alpha=0.45,
                    color=C_FLEX,
                    label=('Flexible'
                           if row == 0 and col == 0 else None))
            ax.axvline(TRUE_PARAMS[col], color='0.3', ls='--', lw=0.8)

            if row == 0:
                ax.set_title(PARAM_LABELS_LATEX[col], fontsize=10)
            if col == 0:
                ax.set_ylabel(SCENARIOS[key], fontsize=6.5,
                              fontweight='bold')
            ax.set_yticks([])
            ax.tick_params(labelsize=6)
            if row < 3:
                ax.tick_params(labelbottom=False)
            if row == 0 and col == 0:
                ax.legend(fontsize=6, loc='upper left')

    fig3.tight_layout()
    path3 = os.path.join(output_dir, 'fig_posteriors_1d.pdf')
    fig3.savefig(path3, bbox_inches='tight', dpi=200)
    plt.close(fig3)
    print(f"Saved {path3}")


def print_summary(results):
    """Print a summary table of parameter recovery to stdout."""

    print("\n" + "=" * 105)
    print("PARAMETER RECOVERY SUMMARY")
    print("=" * 105)
    print(f"{'Scenario':<25} {'Par':<5} {'Truth':>8} "
          f"{'Standard':>24} {'Flexible':>24} "
          f"{'Std bias':>9} {'Flex bias':>9}")
    print("-" * 105)

    for key in SCENARIOS:
        r = results[key]
        for col in range(NPHYS):
            pn = PARAM_NAMES[col]
            tr = TRUE_PARAMS[col]
            ss = r['chain_std'][:, col]
            sf = r['chain_flex'][:, col]
            ms, mf = np.median(ss), np.median(sf)
            ls = ms - np.percentile(ss, 16)
            hs = np.percentile(ss, 84) - ms
            lf = mf - np.percentile(sf, 16)
            hf = np.percentile(sf, 84) - mf
            bs = (ms - tr) / tr * 100
            bf = (mf - tr) / tr * 100
            print(f"{SCENARIOS[key]:<25} {pn:<5} {tr:>8.4f}  "
                  f"{ms:>8.4f} +{hs:.4f} -{ls:.4f}   "
                  f"{mf:>8.4f} +{hf:.4f} -{lf:.4f}   "
                  f"{bs:>+7.2f}%  {bf:>+7.2f}%")
        print("-" * 105)

    # GP hyperparameter summary
    print("\nGP HYPERPARAMETER SUMMARY (flexible likelihood)")
    print("-" * 65)
    print(f"{'Scenario':<25} {'cov_scale_factor':>18} {'cov_scale_length':>18}")
    print("-" * 65)
    for key in SCENARIOS:
        r = results[key]
        cf = r['chain_flex']
        if cf.shape[1] > NPHYS:
            # Last two columns assumed to be GP hyperparameters
            ga = cf[:, -2]
            gl = cf[:, -1]
            print(f"{SCENARIOS[key]:<25} "
                  f"{np.median(ga):>8.5f} ± {np.std(ga):.5f}   "
                  f"{np.median(gl):>8.6f} ± {np.std(gl):.6f}")
        else:
            print(f"{SCENARIOS[key]:<25}   (no GP params in chain)")
    print()


# ============================================================
# 5. MAIN
# ============================================================

if __name__ == '__main__':

    rerun = False  # Set to False to skip inference and reload previous results
    if rerun:
        os.makedirs(OUTPUT_DIR, exist_ok=True)
        wavelength = WAVELENGTH

        results = {}

        for key, label in SCENARIOS.items():
            print(f"\n{'=' * 60}")
            print(f"  Scenario: {label}")
            print(f"{'=' * 60}")

            # Generate observed data ONCE per scenario
            observed, uncertainty = generate_observed_spectrum(
                wavelength, TRUE_PARAMS, misspec_type=key,
            )

            # ---- Standard likelihood ----
            print("\n  Standard likelihood:")
            opt_std = run_inference(
                wavelength, observed, uncertainty,
                likelihood_type='standard',
                scenario_key=key,
                output_dir=OUTPUT_DIR,
            )
            chain_std = extract_chain(opt_std, burnin=BURNIN)

            # ---- Flexible likelihood ----
            print("\n  Flexible likelihood:")
            opt_flex = run_inference(
                wavelength, observed, uncertainty,
                likelihood_type='flexible',
                scenario_key=key,
                output_dir=OUTPUT_DIR,
            )
            chain_flex = extract_chain(opt_flex, burnin=BURNIN)

            results[key] = {
                'label':      label,
                'observed':   observed,
                'noise':      uncertainty,
                'chain_std':  chain_std,
                'chain_flex': chain_flex,
            }

        # Save combined results for later re-plotting
        combined_path = os.path.join(OUTPUT_DIR, 'all_results.pkl')
        with open(combined_path, 'wb') as f:
            pickle.dump({
                'wavelength': wavelength,
                'results': results,
                'scenarios': SCENARIOS,
                'true_params': TRUE_PARAMS,
                'param_names': PARAM_NAMES,
            }, f)
        print(f"\nAll results saved → {combined_path}")
    else:
        # Reload previously saved results
        combined_path = os.path.join(OUTPUT_DIR, 'all_results.pkl')
        with open(combined_path, 'rb') as f:
            data = pickle.load(f)
        wavelength = data['wavelength']
        results = data['results']
        SCENARIOS = data['scenarios']
        TRUE_PARAMS = data['true_params']
        PARAM_NAMES = data['param_names']

    # Generate figures
    print("\nGenerating figures...")
    make_figures(results, wavelength, OUTPUT_DIR)

    # Print summary table
    print_summary(results)

    print(f"\nDone. All output in {OUTPUT_DIR}")
