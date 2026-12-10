#!/usr/bin/env python
"""Figures 3-5 of the paper from the re-run of the Sect. 3.1 study.

Standard likelihood: flexible_likelihood_rerun/standard/ (ball start).
Flexible likelihood: variant E (amplitude prior scale 25, length prior scale
0.003 um, covarianceTruncation = 0).

Differences from the June figures (referee points 6, 7, 9):
  * the Gaussian-process curve in the residual panels is computed with the
    kernel that was fitted, K_ij = w sigma_i sigma_j exp(-d_ij^2 / 2 l^2),
    conditioned on the flexible fit's residuals, and its band is drawn dark
    enough to see;
  * the tick labels of the parameter-recovery figure no longer collide;
  * no stuck walkers, so the 1-D posteriors are unimodal.

Usage: python flexible_likelihood_rerun_figures.py [variant]
Output: flexible_likelihood_rerun/figures_<variant>/fig_*.pdf
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import cho_factor, cho_solve

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flexible_likelihood_comparison as orig  # noqa: E402

RERUN = os.path.join(HERE, "flexible_likelihood_rerun")
C_STD, C_FLEX = "#2166ac", "#d6182f"
NPHYS = orig.NPHYS
TRUTH = np.asarray(orig.TRUE_PARAMS)
KEYS = list(orig.SCENARIOS)
PANEL = ["(a)", "(b)", "(c)", "(d)"]
SHORT = ["None", "Mild", "Strong", "Sharp"]


def load(variant, scenario, likelihood):
    d = np.load(os.path.join(RERUN, variant, f"{scenario}_{likelihood}", "chain.npz"))
    chain = d["chain"][int(d["burnin"]) :]
    return dict(
        flat=chain.reshape(-1, chain.shape[-1]),
        observed=d["observed"],
        noise=d["uncertainty"],
        wavelength=d["wavelength"],
    )


def gp_predict(wavelength, residuals, noise, w, length):
    """Predictive mean and standard deviation of the correlated component at
    the data points, for the fitted kernel K = w sigma_i sigma_j m_ij."""
    dsq = (wavelength[:, None] - wavelength[None, :]) ** 2
    K = w * np.outer(noise, noise) * np.exp(-0.5 * dsq / length**2)
    C = K + np.diag(noise**2)
    cf = cho_factor(C, lower=True)
    mu = K @ cho_solve(cf, residuals)
    var = np.diag(K) - np.sum(K * cho_solve(cf, K), axis=0)
    return mu, np.sqrt(np.maximum(var, 0))


def main(variant):
    outdir = os.path.join(RERUN, f"figures_{variant}")
    os.makedirs(outdir, exist_ok=True)
    std = {k: load("standard", k, "standard") for k in KEYS}
    flex = {k: load(variant, k, "flexible") for k in KEYS}
    wl = std[KEYS[0]]["wavelength"]
    model = orig.SimpleSpectralModel(wl)
    true_flux = model(*TRUTH)["spectrum"]["flux"]

    # ---- Figure: spectra, fits and residuals ----
    fig, axes = plt.subplots(
        4, 2, figsize=(7, 9.5), sharex="col",
        gridspec_kw={"width_ratios": [1.2, 1], "hspace": 0.08, "wspace": 0.33},
    )
    for row, key in enumerate(KEYS):
        obs, noi = std[key]["observed"], std[key]["noise"]
        med_std = np.median(std[key]["flat"][:, :NPHYS], axis=0)
        med_flex = np.median(flex[key]["flat"][:, :NPHYS], axis=0)
        fit_std = model(*med_std)["spectrum"]["flux"]
        fit_flex = model(*med_flex)["spectrum"]["flux"]

        ax = axes[row, 0]
        ax.errorbar(wl, obs, yerr=noi, fmt=".", color="0.6", ms=2.0, lw=0.7, alpha=0.8,
                    zorder=1, rasterized=True)
        ax.plot(wl, true_flux, color="0.25", lw=1.2, ls=":", zorder=2, label="Truth")
        ax.plot(wl, fit_std, color=C_STD, lw=2.0, zorder=3, label="Standard")
        ax.plot(wl, fit_flex, color=C_FLEX, lw=1.1, zorder=4, label="Flexible")
        ax.set_ylabel("Flux (arb.)")
        ax.text(0.02, 0.93, f"{PANEL[row]} {orig.SCENARIOS[key]}", transform=ax.transAxes,
                fontsize=7.5, fontweight="bold", va="top",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.9))
        if row == 0:
            ax.legend(loc="upper right", framealpha=0.9, fontsize=7)

        ax2 = axes[row, 1]
        res_std, res_flex = obs - fit_std, obs - fit_flex
        w = np.median(flex[key]["flat"][:, -2])
        length = np.median(flex[key]["flat"][:, -1])
        mu, sd = gp_predict(wl, res_flex, noi, w, length)
        ax2.axhline(0, color="0.7", lw=0.5)
        ax2.fill_between(wl, -noi, noi, color="0.75", alpha=0.5, zorder=0,
                         label=r"$\pm 1\sigma$ noise" if row == 0 else None)
        ax2.fill_between(wl, mu - sd, mu + sd, color=C_FLEX, alpha=0.35, zorder=1, lw=0,
                         label="GP mean and $\\pm 1\\sigma$" if row == 0 else None)
        ax2.plot(wl, mu, color=C_FLEX, lw=1.2, zorder=4)
        ax2.plot(wl, res_std, ".", color=C_STD, ms=2.6, alpha=0.8, zorder=2, rasterized=True,
                 label="Standard" if row == 0 else None)
        ax2.plot(wl, res_flex, ".", color=C_FLEX, ms=2.6, alpha=0.8, zorder=3, rasterized=True,
                 label="Flexible" if row == 0 else None)
        ax2.set_ylabel("Residuals")
        if row == 0:
            ax2.legend(loc="upper right", framealpha=0.9, fontsize=6, ncol=2)
    for ax in axes[-1]:
        ax.set_xlabel(r"Wavelength ($\mu$m)")
    lo = min(a.get_ylim()[0] for a in axes[:, 1])
    hi = max(a.get_ylim()[1] for a in axes[:, 1])
    for a in axes[:, 1]:
        a.set_ylim(lo, hi)
    lo = min(a.get_ylim()[0] for a in axes[:, 0])
    hi = max(a.get_ylim()[1] for a in axes[:, 0])
    for a in axes[:, 0]:
        a.set_ylim(lo, hi)
    fig.savefig(os.path.join(outdir, "fig_spectra_residuals.pdf"), bbox_inches="tight", dpi=200)
    plt.close(fig)

    # ---- Figure: parameter recovery ----
    fig, axes = plt.subplots(1, NPHYS, figsize=(7.5, 2.9))
    off = 0.14
    for col, ax in enumerate(axes):
        for i, key in enumerate(KEYS):
            for chains, dx, fmt, colour, label in (
                (std, -off, "o", C_STD, "Standard"),
                (flex, off, "s", C_FLEX, "Flexible"),
            ):
                s = chains[key]["flat"][:, col]
                lo, med, hi = np.percentile(s, [16, 50, 84])
                ax.errorbar(i + dx, med, yerr=[[med - lo], [hi - med]], fmt=fmt, color=colour,
                            ms=4.5, capsize=2.5, lw=1.2, zorder=3,
                            label=label if i == 0 and col == 0 else None)
        ax.axhline(TRUTH[col], color="0.4", ls="--", lw=0.8, zorder=1)
        ax.set_xticks(np.arange(len(KEYS)))
        ax.set_xticklabels(SHORT, fontsize=7, rotation=35, ha="right", rotation_mode="anchor")
        ax.set_xlim(-0.5, len(KEYS) - 0.5)
        ax.set_title(orig.PARAM_LABELS_LATEX[col], fontsize=11)
        ax.tick_params(axis="y", labelsize=7)
        ax.yaxis.grid(True, alpha=0.3, lw=0.5)
        ax.set_axisbelow(True)
        if col == 0:
            ax.legend(loc="best", framealpha=0.9, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_parameter_recovery.pdf"), bbox_inches="tight", dpi=200)
    plt.close(fig)

    # ---- Figure: 1-D posteriors ----
    fig, axes = plt.subplots(4, NPHYS, figsize=(7.5, 7.5))
    for row, key in enumerate(KEYS):
        for col in range(NPHYS):
            ax = axes[row, col]
            ss, sf = std[key]["flat"][:, col], flex[key]["flat"][:, col]
            allv = np.concatenate([ss, sf, [TRUTH[col]]])
            bins = np.linspace(np.percentile(allv, 0.2), np.percentile(allv, 99.8), 60)
            ax.hist(ss, bins=bins, density=True, alpha=0.5, color=C_STD,
                    label="Standard" if row == 0 and col == 0 else None)
            ax.hist(sf, bins=bins, density=True, alpha=0.5, color=C_FLEX,
                    label="Flexible" if row == 0 and col == 0 else None)
            ax.axvline(TRUTH[col], color="0.2", ls="--", lw=0.9)
            if row == 0:
                ax.set_title(orig.PARAM_LABELS_LATEX[col], fontsize=10)
            if col == 0:
                ax.set_ylabel(f"{PANEL[row]} {orig.SCENARIOS[key]}", fontsize=6.5,
                              fontweight="bold")
            ax.set_yticks([])
            ax.tick_params(labelsize=6)
            if row == 0 and col == 0:
                ax.legend(fontsize=6, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_posteriors_1d.pdf"), bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("figures in", outdir)

    # numbers for the text
    for key in KEYS:
        for name, chains in (("standard", std), ("flexible", flex)):
            flat = chains[key]["flat"]
            lo, med, hi = np.percentile(flat[:, :NPHYS], [16, 50, 84], axis=0)
            pull = (med - TRUTH) / (0.5 * (hi - lo))
            extra = ""
            if name == "flexible":
                extra = "  w %.3g  l %.3g um" % tuple(np.median(flat[:, -2:], axis=0))
            print(f"{key:<14s}{name:<9s} med {np.round(med, 4)}  med/truth {np.round(med / TRUTH, 3)}"
                  f"  pull {np.round(pull, 1)}{extra}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "E")
