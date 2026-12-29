"""The quadrature's error against its spacing, beside the proved bound (``_quadrature.py``)."""

# ruff: noqa: E402

import sys

sys.path[:0] = [".", "docs/source/plots"]
import _quadrature as study
import numpy as np

figure, axes = study.panels(("small", "large"), "error of ln L (nats)")
for axis, case in zip(axes, ("small", "large"), strict=True):
    steps = study.derived_step(case) * np.linspace(0.8, 4.0, 65)
    found, bound = study.errors(case, steps)
    seen = found > 1e-13  # below it is rounding, not the quadrature
    axis.semilogy(steps, bound, color="#257de0", linewidth=2, label="proved bound")
    axis.semilogy(
        steps[seen], found[seen], color="#f47230", linewidth=2, linestyle="--", label="actual error"
    )
    axis.set_ylim(1e-14, 10.0)
    study.mark_the_range(axis, case, steps[-1])
axes[1].legend(loc="lower right", fontsize=9)
