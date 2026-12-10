#!/usr/bin/env python
"""Summarise flexible_likelihood_rerun/ beside the original June chains.

For every run: median, 68 % half-width and pull ((median - truth) / half-width)
of the four physical parameters, the mean, the number of walkers that never
moved after burn-in, the acceptance fraction, the integrated autocorrelation
time, and the kernel hyperparameters' posteriors.

Usage: python flexible_likelihood_rerun_analyse.py
"""

import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flexible_likelihood_comparison as orig  # noqa: E402
from flexible_likelihood_comparison import SimpleSpectralModel  # noqa: E402,F401

RERUN = os.path.join(HERE, "flexible_likelihood_rerun")
TRUTH = np.asarray(orig.TRUE_PARAMS)
NAMES = orig.PARAM_NAMES
SCEN = list(orig.SCENARIOS)


def stats(chain):
    """chain: (nsteps, nwalkers, ndim), post burn-in."""
    flat = chain.reshape(-1, chain.shape[-1])
    lo, med, hi = np.percentile(flat[:, :4], [16, 50, 84], axis=0)
    half = 0.5 * (hi - lo)
    lo95, hi95 = np.percentile(flat[:, :4], [2.5, 97.5], axis=0)
    stuck = int(np.sum(np.all(chain.std(axis=0) == 0, axis=1)))
    try:
        import emcee

        tau = emcee.autocorr.integrated_time(chain, quiet=True)
    except Exception:
        tau = np.full(chain.shape[-1], np.nan)
    return dict(
        med=med,
        half=half,
        pull=(med - TRUTH) / half,
        mean=flat[:, :4].mean(axis=0),
        in68=(lo <= TRUTH) & (TRUTH <= hi),
        in95=(lo95 <= TRUTH) & (TRUTH <= hi95),
        stuck=stuck,
        tau=tau,
        hyper=np.percentile(flat[:, 5:], [16, 50, 84], axis=0),
    )


def load_rerun(variant, scenario, likelihood):
    path = os.path.join(RERUN, variant, f"{scenario}_{likelihood}", "chain.npz")
    if not os.path.exists(path):
        return None
    d = np.load(path)
    s = stats(d["chain"][int(d["burnin"]) :])
    s["acc"] = float(d["acceptance"].mean())
    return s


def load_original():
    with open(os.path.join(HERE, "flexible_likelihood_comparison", "all_results.pkl"), "rb") as f:
        data = pickle.load(f)
    out = {}
    for key, r in data["results"].items():
        for lik, name in (("standard", "chain_std"), ("flexible", "chain_flex")):
            flat = r[name]
            chain = flat.reshape(-1, orig.NWALKERS, flat.shape[-1])
            s = stats(chain)
            s["acc"] = np.nan
            out[key, lik] = s
    return out


def line(tag, s):
    cells = "  ".join(
        f"{n}={s['med'][i]:.4f}±{s['half'][i]:.4f}({s['pull'][i]:+.1f})" for i, n in enumerate(NAMES)
    )
    hyp = s["hyper"]
    return (
        f"{tag:<34s} {cells}  | stuck {s['stuck']:2d} acc {s['acc']:.2f} "
        f"tau_max {np.nanmax(s['tau']):6.0f} | w {hyp[1, 0]:.3g} [{hyp[0, 0]:.3g},{hyp[2, 0]:.3g}] "
        f"l {hyp[1, 1]:.3g} [{hyp[0, 1]:.3g},{hyp[2, 1]:.3g}] | in68 {int(s['in68'].sum())}/4 "
        f"in95 {int(s['in95'].sum())}/4"
    )


if __name__ == "__main__":
    original = load_original()
    for scenario in SCEN:
        print(f"\n=== {scenario} ===")
        print(line("original standard (prior start)", original[scenario, "standard"]))
        s = load_rerun("standard", scenario, "standard")
        if s:
            print(line("rerun    standard (ball start)", s))
            print(
                "    means: original "
                + np.array2string(original[scenario, "standard"]["mean"], precision=4)
                + "  rerun "
                + np.array2string(s["mean"], precision=4)
            )
        print(line("original flexible l0.003 w0.3", original[scenario, "flexible"]))
        for variant, label in (
            ("A", "rerun A  flexible l0.003 w0.3"),
            ("B", "rerun B  flexible l0.01  w0.3"),
            ("D", "rerun D  flexible l0.003 w25"),
            ("C", "rerun C  flexible l0.01  w25"),
            ("E", "rerun E  l0.003 w25 no truncation"),
        ):
            s = load_rerun(variant, scenario, "flexible")
            if s:
                print(line(label, s))
