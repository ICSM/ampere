"""How far a coarse spacing moves a fitted amplitude (``_quadrature.py``).

The dashed line is a hundredth of the posterior standard deviation.
"""

# ruff: noqa: E402

import sys

sys.path[:0] = [".", "docs/source/plots"]
import _quadrature as study
import numpy as np

figure, axes = study.panels(
    ("small", "large"), "shift of ln(amplitude)\n(posterior standard deviations)"
)
for axis, case in zip(axes, ("small", "large"), strict=True):
    steps = study.derived_step(case) * np.linspace(0.8, 7.0, 32)
    shift = study.outcome(case, steps)
    seen = shift > 1e-13
    axis.semilogy(steps[seen], shift[seen], color="#257de0", linewidth=2)
    axis.axhline(0.01, color=study.MUTED, linewidth=1.0, linestyle="--")
    axis.set_ylim(1e-14, 10.0)
    study.mark_the_range(axis, case, steps[-1])
