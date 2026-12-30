"""The time of an evaluation against the spacing, from the page's tables (``_quadrature.py``)."""

# ruff: noqa: E402

import sys

sys.path[:0] = [".", "docs/source/plots"]
import _quadrature as study

figure, axes = study.panels(tuple(study.CASES), "time of one evaluation\n(relative to the default)")
for axis, case in zip(axes, study.CASES, strict=True):
    rows = study.read(case)
    steps = [float(row["step"]) for row in rows]
    for name, (colour, marker, label) in study.STYLES.items():
        times = [float(row[f"{name} (relative)"]) for row in rows]
        axis.plot(steps, times, color=colour, marker=marker, markersize=7, linewidth=2, label=label)
    axis.axvline(study.derived_step(case), color=study.MUTED, linewidth=1.0, linestyle=":")
    axis.set_ylim(0.0, 1.5)
axes[0].legend(loc="lower left", fontsize=9)
