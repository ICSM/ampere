"""W8.13: how the plots tell their series apart, on their own axes and a caller's."""

from __future__ import annotations

from typing import Any

import matplotlib
import numpy as np
import pytest
import xarray as xr

matplotlib.use("Agg")

from matplotlib import cycler
from matplotlib import pyplot as plt
from matplotlib.colors import to_hex

from ampere.core import AnomalyScore
from ampere.results import plot_anomaly_score, plot_coverage, plot_trace
from ampere.results._plotting import SERIES_COLOURS

GRID = np.linspace(1.0, 5.0, 30)
#: The number of series that stay distinct: six colours by five line styles.
PAIRS = 30


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def score(provenance: str, k: int = 1) -> AnomalyScore:
    return AnomalyScore(
        coordinates=GRID,
        values=np.abs(np.sin(k * GRID)),
        provenance=provenance,
        interpretation_notes="notes",
    )


def look(line: Any) -> tuple[str, Any]:
    """Colour and the exact dash pattern, so that two custom styles stay apart."""
    offset, dashes = line._unscaled_dash_pattern
    return to_hex(line.get_color()), None if dashes is None else (offset, tuple(dashes))


def patch_look(patch: Any) -> tuple[str, str]:
    return to_hex(patch.get_edgecolor()), str(patch.get_linestyle())


def chains_tree(chains: int, *, rejected_chain: int | None = None) -> xr.DataTree:
    values = np.random.default_rng(0).normal(size=(chains, 40))
    lp = -(values**2)
    if rejected_chain is not None:
        lp[rejected_chain] = -np.inf
    return xr.DataTree.from_dict(
        {
            "posterior": xr.Dataset({"m.a": (("chain", "draw"), values)}),
            "sample_stats": xr.Dataset({"lp": (("chain", "draw"), lp)}),
        }
    )


def coverage_group(parameters: int) -> xr.Dataset:
    levels = np.linspace(0.0, 1.0, 11)
    ranks = np.random.default_rng(1).integers(0, 50, (20, parameters))
    return xr.Dataset(
        {
            "ranks": (("simulation", "parameter"), ranks),
            "coverage": (("level", "parameter"), np.tile(levels[:, None], (1, parameters))),
        },
        coords={"parameter": [f"p{i}" for i in range(parameters)], "level": levels},
    )


class TestThirtySeriesAreDistinct:
    def test_trace_marginals(self) -> None:
        figure = plot_trace(chains_tree(PAIRS))
        patches = figure.axes[0].patches
        assert len({patch_look(patch) for patch in patches}) == PAIRS

    def test_coverage_curves(self) -> None:
        axes = plot_coverage(coverage_group(PAIRS))
        lines = [line for line in axes.get_lines() if line.get_label().startswith("p")]
        assert len({look(line) for line in lines}) == PAIRS

    @pytest.mark.parametrize("own_axes", [False, True])
    def test_anomaly_scores_on_one_axes(self, own_axes: bool) -> None:
        axes = plt.subplots()[1] if own_axes else None
        for index in range(PAIRS + 1):
            axes = plot_anomaly_score(score(f"q{index}"), ax=axes)
        looks = [look(line) for line in axes.get_lines()]
        assert len(set(looks[:PAIRS])) == PAIRS
        assert looks[PAIRS] == looks[0]
        fills = [to_hex(fill.get_facecolor()[0]) for fill in axes.collections]
        assert fills == [colour for colour, _ in looks]


class TestTrace:
    def test_the_lines_are_solid_and_share_their_marginal_colour_by_chain(self) -> None:
        figure = plot_trace(chains_tree(4, rejected_chain=1))
        marginal, trace = figure.axes[0], figure.axes[1]
        lines = trace.get_lines()
        assert {line.get_linestyle() for line in lines} == {"-"}
        assert [to_hex(line.get_color()) for line in lines] == [
            colour.lower() for colour in SERIES_COLOURS[:4]
        ]
        # Chain 1 has no histogram; chains 2 and 3 keep their own colours.
        assert [patch_look(patch)[0] for patch in marginal.patches] == [
            SERIES_COLOURS[chain].lower() for chain in (0, 2, 3)
        ]

    def test_a_given_colour_leaves_the_trace_solid(self) -> None:
        figure = plot_trace(chains_tree(3), color="red")
        lines = figure.axes[1].get_lines()
        assert {(line.get_color(), line.get_linestyle()) for line in lines} == {("red", "-")}


class TestACallersAxes:
    @pytest.mark.parametrize(
        "plot",
        [
            lambda ax: plot_anomaly_score(score("p"), ax=ax),
            lambda ax: plot_coverage(coverage_group(3), ax=ax),
        ],
        ids=["anomaly", "coverage"],
    )
    def test_later_lines_are_drawn_as_without_the_restyling(self, plot: Any) -> None:
        # A plain axes on which the same number of default-styled lines were
        # drawn is what the caller would have had before W8.13.
        _, ax = plt.subplots()
        plot(ax)
        consumed = sum(getattr(line, "_ampere_series", False) for line in ax.get_lines())
        _, plain = plt.subplots()
        for _ in range(consumed):
            plain.plot(GRID, GRID)
        for keywords in ({}, {"color": "red"}):
            assert look(ax.plot(GRID, GRID, **keywords)[0]) == look(
                plain.plot(GRID, GRID, **keywords)[0]
            )

    def test_a_cycle_the_caller_set_survives(self) -> None:
        _, ax = plt.subplots()
        ax.set_prop_cycle(cycler(color=["k", "r"]))
        plot_anomaly_score(score("p"), ax=ax)
        assert [ax.plot(GRID, GRID)[0].get_color() for _ in range(2)] == ["r", "k"]

    def test_clearing_the_axes_starts_the_series_again(self) -> None:
        _, ax = plt.subplots()
        plot_anomaly_score(score("p"), ax=ax)
        first = look(ax.get_lines()[0])
        ax.clear()
        plot_anomaly_score(score("p"), ax=ax)
        assert look(ax.get_lines()[0]) == first
