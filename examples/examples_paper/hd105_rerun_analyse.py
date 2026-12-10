#!/usr/bin/env python
"""Summarise hd105_rerun/ and draw the figures of Sect. 3.4.

For every mode found: median and 68 % interval of each parameter, the
integrated autocorrelation time, the effective sample size, the acceptance
fraction and a split-chain R-hat; then, per mode, a corner plot of the eight
physical parameters (large fonts, referee point 19) and the posterior
predictive figure with the 16-84 % and 2.5-97.5 % envelopes of the model in
place of overplotted draws (referee point 14).

Usage: python hd105_rerun_analyse.py [mode ...]
Output: hd105_rerun/<mode>/hd105_<mode>_corner.pdf, ..._posteriorpredictive.pdf
"""

import contextlib
import io
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hd105_rerun as H  # noqa: E402

TEX = [r"$L_\star$ ($L_\odot$)", r"$T_\star$ (K)", r"$\log g$", r"[Fe/H]",
       r"$\log_{10} A_{\rm dust}$", r"$T_{\rm dust}$ (K)", r"$\lambda_0$ ($\mu$m)", r"$\beta$"]
MODES = ["flexible", "standard", "flexible-nouvby", "standard-nouvby"]


def load(mode):
    d = np.load(os.path.join(H.OUTPUT_DIR, mode, "chain.npz"))
    burn = int(d["burnin"])
    return d, d["chain"][burn:]


def rhat(chain):
    """Split-R-hat over walkers (each walker's two halves as chains)."""
    n = chain.shape[0] // 2
    parts = np.concatenate([chain[:n], chain[n : 2 * n]], axis=1)  # (n, 2W, d)
    w = parts.var(axis=0, ddof=1).mean(axis=0)
    b = n * parts.mean(axis=0).var(axis=0, ddof=1)
    return np.sqrt(((n - 1) / n * w + b / n) / w)


def summarise(mode):
    import emcee

    d, chain = load(mode)
    flat = chain.reshape(-1, chain.shape[-1])
    tau = emcee.autocorr.integrated_time(chain, quiet=True)
    lo, med, hi = np.percentile(flat, [16, 50, 84], axis=0)
    r = rhat(chain)
    print(f"\n=== {mode}: {chain.shape[0]} kept steps x {chain.shape[1]} walkers, "
          f"{float(d['seconds']) / 60:.0f} min, acceptance {d['acceptance'].mean():.3f}, "
          f"tau max {np.nanmax(tau):.0f}, ESS min {flat.shape[0] / np.nanmax(tau):.0f}")
    for i, lab in enumerate(d["labels"]):
        ref = f"  Marshall {H.MARSHALL[i]:g}" if i < 8 and np.isfinite(H.MARSHALL[i]) else ""
        edge = ""
        if i < 8 and min(med[i] - H.LIMS[i, 0], H.LIMS[i, 1] - med[i]) < 0.02 * np.ptp(H.LIMS[i]):
            edge = "  AT PRIOR EDGE"
        print(f"  {str(lab):<22s} {med[i]:10.5g} -{med[i] - lo[i]:<9.3g} +{hi[i] - med[i]:<9.3g}"
              f" tau {tau[i]:6.0f} Rhat {r[i]:.3f}{ref}{edge}")
    print(f"  dust scale (10^A)^2 = {10 ** (2 * med[4]):.3g} au^2")
    return d, chain, flat


def figures(mode, flat):
    import corner

    outdir = os.path.join(H.OUTPUT_DIR, mode)
    rng = np.random.default_rng(1)
    fig = corner.corner(flat[:, :8], labels=TEX, quantiles=[0.16, 0.5, 0.84], show_titles=True,
                        title_kwargs={"fontsize": 13}, label_kwargs={"fontsize": 16},
                        max_n_ticks=3, labelpad=0.12)
    for ax in fig.get_axes():
        ax.tick_params(labelsize=11)
    fig.savefig(os.path.join(outdir, f"hd105_{mode}_corner.pdf"), bbox_inches="tight")
    plt.close(fig)

    with contextlib.redirect_stdout(io.StringIO()):
        model, dataset = H.build_problem(mode.startswith("standard"),
                                         not mode.endswith("-nouvby"), outdir,
                                         corrected=mode.endswith("-corrected"))
    phot, spectra = dataset[0], dataset[1:]
    draws = flat[rng.integers(len(flat), size=1000)]
    wl = model.wavelength
    curves = np.array([model(*p[:8])["spectrum"]["flux"] for p in draws])
    q = np.percentile(curves, [2.5, 16, 50, 84, 97.5], axis=0)
    fig, ax = plt.subplots(figsize=(8, 5.2))
    ax.fill_between(wl, q[0], q[4], color="0.75", lw=0, label="Model, 95 % interval")
    ax.fill_between(wl, q[1], q[3], color="0.35", lw=0, label="Model, 68 % interval")
    for j, s in enumerate(spectra):
        cal = np.percentile(draws[:, 8 + 3 * j], [16, 50, 84])
        ax.fill_between(s.wavelength, cal[0] * s.value, cal[2] * s.value, color="c", alpha=0.6,
                        lw=0, label="IRS, calibration 68 % interval" if j == 0 else None)
        ax.plot(s.wavelength, s.value, color="C0", lw=0.8,
                label=r"$\it{Spitzer}$/IRS" if j == 0 else None)
    ax.errorbar(phot.wavelength, phot.value, yerr=phot.uncertainty, fmt="o", color="C3", ms=4,
                capsize=2, zorder=5, label="Photometry")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 600)
    ax.set_ylim(5e-3, 10)
    ax.set_xlabel(r"Wavelength ($\mu$m)", fontsize=13)
    ax.set_ylabel("Flux density (Jy)", fontsize=13)
    ax.legend(fontsize=9, loc="lower left")
    fig.savefig(os.path.join(outdir, f"hd105_{mode}_posteriorpredictive.pdf"), bbox_inches="tight")
    plt.close(fig)

    # how well the median model fits: chi2 on the photometry
    med = np.median(flat, axis=0)
    with contextlib.redirect_stdout(io.StringIO()):
        res = model(*med[:8])
    from ampere.utils.pyphot_compat import get_unit

    flam = res["spectrum"]["flux"] / wl**2
    print("  photometry, (obs - model) / sigma at the posterior median:")
    chi2 = 0.0
    for name, w, v, e, f in zip(phot.filterName, phot.wavelength, phot.value, phot.uncertainty,
                                phot.filters):
        m = f.get_flux(wl * get_unit("micron"), flam * get_unit("flam"), axis=-1).value
        m *= f.lpivot.to("micron").value ** 2
        chi2 += ((v - m) / e) ** 2
        print(f"    {str(name):<22s} {w:8.2f} um  {(v - m) / e:+7.1f}   obs/model {v / m:.3f}")
    print(f"  photometry chi2 = {chi2:.1f} for {len(phot.value)} points")


if __name__ == "__main__":
    for mode in sys.argv[1:] or MODES:
        if not os.path.exists(os.path.join(H.OUTPUT_DIR, mode, "chain.npz")):
            print(f"{mode}: no chain yet")
            continue
        _, _, flat = summarise(mode)
        figures(mode, flat)
