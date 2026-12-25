#!/usr/bin/env python
"""Corner plot of one NPE run of phoenixstar_rounds.py (the paper's Fig. A1),
with large fonts (referee point 19), the input values and the 16/50/84 %
quantiles.

Usage: PHOENIX_EMULATOR=paper python phoenixstar_rounds_corner.py npe1_s3 out.png
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import corner
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import phoenixstar_rounds as P  # noqa: E402

LABELS = [r"$\log L$", r"$T_{\rm eff}$", r"$\log g$", r"$A_V$", r"$R_V$", "cal. factor",
          "cov scale\nfactor", "cov scale\nlength"]
d = np.load(os.path.join(P.OUTPUT_DIR, sys.argv[1], "result.npz"))
s = d["samples"]
truth = list(d["truth"]) + [None] * (s.shape[1] - 5)
fig = corner.corner(s, labels=LABELS[: s.shape[1]], truths=truth, quantiles=[0.16, 0.5, 0.84],
                    label_kwargs={"fontsize": 18}, max_n_ticks=3, labelpad=0.15)
for ax in fig.get_axes():
    ax.tick_params(labelsize=12)
fig.savefig(sys.argv[2], dpi=150, bbox_inches="tight")
c = np.corrcoef(s.T)
np.set_printoptions(precision=2, suppress=True)
print(c)
