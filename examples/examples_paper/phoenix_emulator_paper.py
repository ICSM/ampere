#!/usr/bin/env python
"""
phoenix_emulator_paper.py

The PHOENIX emulator used by the paper's re-runs (phoenixstar_rounds.py for
Sect. 3.3, hd105_rerun.py for Sect. 3.4), retrained from the same cached
PHOENIX spectra and the same PCA as examples/phoenix_star/train_emulator.py,
with ONE change: the Gaussian processes' length scales in log g and [Fe/H]
are bounded below by the grid spacing on those axes.

Why. The committed emulator (examples/phoenix_star/phoenix_emulator.npz) lets
every length scale go down to 0.05 standardised units. The grid has three
log g nodes (4.0, 4.5, 5.0) and two [Fe/H] nodes, and for the first
component -- the one that carries the temperature -- the fitted log g length
scale is that lower bound, 0.02 dex. Away from a log g node that component
therefore falls back to the grid mean, and the spectral energy distribution
loses its temperature dependence: F_nu(0.44) / F_nu(2.2 micron) runs from
0.68 to 2.23 between 5500 and 7000 K at log g = 4.5, and from 1.21 to 1.25
at log g = 4.4. The training script's leave-one-out check holds out single
nodes, whose neighbours at the same log g remain, so it does not see this.

The check added here holds out the whole log g = 4.5 plane and predicts it
from the 4.0 and 5.0 planes.

Usage:  python phoenix_emulator_paper.py
Output: ./phoenix_emulator_paper.npz (the same layout as the committed file)
"""

import json
import os
import sys

import numpy as np
import scipy.optimize

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, REPO)

from examples.phoenix_star import train_emulator as T  # noqa: E402

OUTPUT = os.path.join(HERE, "phoenix_emulator_paper.npz")


def fit_gp(nodes, y, lower):
    """train_emulator.fit_gp with per-axis lower bounds on the length scales."""
    scale = float(np.std(y)) or 1.0
    m = y.shape[0]

    def unpack(theta):
        return np.exp(theta[:3]), float(np.exp(theta[3])), float(np.exp(theta[4]))

    def nll(theta):
        lengths, amp, jitter = unpack(theta)
        cov = T._kernel(nodes, nodes, lengths, amp) + amp**2 * jitter * np.eye(m)
        try:
            chol = np.linalg.cholesky(cov)
        except np.linalg.LinAlgError:
            return 1e25
        solved = np.linalg.solve(chol, y)
        return float(0.5 * solved @ solved + np.log(np.diag(chol)).sum())

    start = np.array([0.0, np.log(2 * lower[1]), np.log(2 * lower[2]), np.log(scale), np.log(1e-6)])
    bounds = [(np.log(lo), np.log(T.LENGTH_BOUNDS[1] * 4)) for lo in lower] + [
        (np.log(scale) - 5.0, np.log(scale) + 5.0),
        (np.log(T.JITTER_FLOOR), np.log(T.JITTER_CAP)),
    ]
    best = scipy.optimize.minimize(nll, start, method="L-BFGS-B", bounds=bounds)
    lengths, amp, jitter = unpack(best.x)
    cov = T._kernel(nodes, nodes, lengths, amp) + amp**2 * jitter * np.eye(m)
    return np.array([*lengths, amp, jitter]), np.linalg.solve(cov, y)


def fit_all(x, weights, lower):
    out = [fit_gp(x, weights[:, k], lower) for k in range(weights.shape[1])]
    return np.array([h for h, _ in out]), np.array([a for _, a in out]).T


def main():
    segment_b = T.rvs_grid()
    n_a = T.SEGMENT_A.size
    log_flux, names, version = T._download_and_reduce(segment_b)
    nodes = T.grid_nodes()
    k, mean, basis, weights, pca_errors = T.choose_components(log_flux, n_a)
    x, centre, spread = T._standardise(nodes)
    # lower bounds: the committed 0.05 on Teff; the node spacing on the others
    lower = np.array([T.LENGTH_BOUNDS[0], 0.5 / spread[1], 0.5 / spread[2]])
    print("length-scale lower bounds (standardised):", lower)
    hyper, alpha = fit_all(x, weights, lower)
    print("GP hyperparameters (l_teff, l_logg, l_feh, amplitude, jitter):")
    for row in hyper:
        print("  " + "  ".join(f"{v:.4g}" for v in row))

    emulated = mean + T.gp_mean(x, x, alpha, hyper) @ basis
    frac = 10.0 ** (emulated - log_flux) - 1.0
    node = dict(max=float(np.abs(frac).max()), rms_a=float(np.sqrt(np.mean(frac[:, :n_a] ** 2))),
                rms_b=float(np.sqrt(np.mean(frac[:, n_a:] ** 2))))
    print("at the nodes, against the true spectra:", node)

    # the log g = 4.5 plane predicted from the other two
    held = nodes[:, 1] == 4.5
    h_hyper, h_alpha = fit_all(x[~held], weights[~held], lower)
    pred = mean + T.gp_mean(x[held], x[~held], h_alpha, h_hyper) @ basis
    frac = 10.0 ** (pred - log_flux[held]) - 1.0
    plane = dict(max_a=float(np.abs(frac[:, :n_a]).max()), rms_a=float(np.sqrt(np.mean(frac[:, :n_a] ** 2))),
                 max_b=float(np.abs(frac[:, n_a:]).max()), rms_b=float(np.sqrt(np.mean(frac[:, n_a:] ** 2))))
    print("log g = 4.5 plane held out:", plane)
    # the same check for the committed hyperparameters' recipe (all bounds 0.05)
    c_hyper, c_alpha = T.fit_all(x[~held], weights[~held])
    pred = mean + T.gp_mean(x[held], x[~held], c_alpha, c_hyper) @ basis
    frac = 10.0 ** (pred - log_flux[held]) - 1.0
    print("  the committed recipe on the same check: max A %.3g rms A %.3g rms B %.3g" % (
        np.abs(frac[:, :n_a]).max(), np.sqrt(np.mean(frac[:, :n_a] ** 2)),
        np.sqrt(np.mean(frac[:, n_a:] ** 2))))

    stored = np.linspace(0, nodes.shape[0] - 1, T.STORED_NODES).astype(int)
    provenance = {
        "source": "PHOENIX-ACES-AGSS-COND-2011 HiRes (Husser et al. 2013), Göttingen",
        "phoenix_version": version, "files": names, "components": k,
        "pca_reconstruction": pca_errors, "node_reproduction": node,
        "logg_plane_held_out": plane, "length_lower_bounds": lower.tolist(),
        "script": "examples/examples_paper/phoenix_emulator_paper.py",
    }
    np.savez_compressed(OUTPUT, segment_a=T.SEGMENT_A, segment_b=segment_b, mean=mean, basis=basis,
                        nodes=x, input_centre=centre, input_spread=spread, alpha=alpha, hyper=hyper,
                        grid_parameters=nodes, stored_index=stored, stored_spectra=log_flux[stored],
                        provenance=np.array(json.dumps(provenance)))
    print("wrote", OUTPUT)


if __name__ == "__main__":
    main()
