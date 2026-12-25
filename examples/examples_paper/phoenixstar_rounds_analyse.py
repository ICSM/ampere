#!/usr/bin/env python
"""Summarise phoenixstar_rounds/: every posterior against the truth and against
the emcee reference posterior of the same data.

Per run and parameter: median, 68 % half-width, the pull against the truth
((median - truth) / half-width), the shift against the reference in units of
the reference's half-width, and the ratio of the widths (run / reference).

Usage: python phoenixstar_rounds_analyse.py
"""

import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "phoenixstar_rounds")
NAMES = ["logL", "Teff", "logg", "AV", "RV", "cal", "w", "len"]


def summary(samples):
    lo, med, hi = np.percentile(samples, [16, 50, 84], axis=0)
    return med, 0.5 * (hi - lo)


def show(tag, samples, truth, ref=None):
    med, half = summary(samples)
    cells = []
    for i in range(5):
        cell = f"{NAMES[i]} {med[i]:.4g}±{half[i]:.2g} ({(med[i] - truth[i]) / half[i]:+.1f})"
        if ref is not None:
            cell += f" [{(med[i] - ref[0][i]) / ref[1][i]:+.1f}; x{half[i] / ref[1][i]:.2f}]"
        cells.append(cell)
    nuis = "  ".join(f"{NAMES[i]} {med[i]:.3g}±{half[i]:.2g}" for i in range(5, samples.shape[1]))
    print(f"{tag:<22s} " + "  ".join(cells))
    print(f"{'':<22s} {nuis}")


if __name__ == "__main__":
    ref = None
    path = os.path.join(OUT, "emcee", "result.npz")
    if os.path.exists(path):
        d = np.load(path)
        truth = d["truth"]
        ref = summary(d["samples"])
        chain = d["chain"][int(d["burnin"]) :]
        stuck = int(np.sum(np.all(chain.std(axis=0) == 0, axis=1)))
        try:
            import emcee

            tau = emcee.autocorr.integrated_time(chain, quiet=True)
        except Exception:
            tau = np.array([np.nan])
        print(
            f"emcee reference: {chain.shape[0]} steps x {chain.shape[1]} walkers after burn-in, "
            f"acceptance {d['acceptance'].mean():.2f}, stuck {stuck}, tau_max {np.nanmax(tau):.0f}"
        )
        show("emcee", d["samples"], truth)
    print("\ncell: median±half-width (pull vs truth) [shift vs emcee in emcee widths; width ratio]")
    for path in sorted(glob.glob(os.path.join(OUT, "npe*", "result.npz"))):
        d = np.load(path)
        tag = os.path.basename(os.path.dirname(path))
        truth = d["truth"]
        if "samples_round1" in d.files:
            show(tag + " round 1", d["samples_round1"], truth, ref)
        show(tag, d["samples"], truth, ref)
