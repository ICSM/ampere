"""W8.33: ``component=`` applies to the complex datasets of a call, not to the real ones.

One call to each derived-group function covers a joint fit of visibilities and a
real dataset, and the readers follow the same rule for the real one.
"""

from __future__ import annotations

import json
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    ComplexGaussianFamily,
    Dataset,
    DatasetCollection,
    DenseGP,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    Instrument,
    Likelihood,
    Matern32,
    Model,
    ModelResult,
    Parameter,
    Spectrum,
    VisibilitySet,
)
from ampere.core.exceptions import ResultsError
from ampere.results import (
    DrawRecorder,
    add_posterior_predictive,
    add_predictions,
    add_residuals,
    average_predictives,
    base_label,
    evidence_table,
    from_netcdf,
    gp_localisation,
    gp_localisation_score,
    plot_gp_localisation,
    plot_posterior_predictive,
    plot_residuals,
    residual_whiteness,
    to_netcdf,
)

pytest.importorskip("arviz", reason="ampere.results needs arviz")

U = np.array([1.0, 2.0, -3.0])
V = np.array([3.0, -4.0, 1.5])
WAVE = np.array([1.0, 2.0, 3.0, 4.0])
FLUXES = (1.0, 1.3, 0.8)

ADDERS = {
    "posterior_predictive": add_posterior_predictive,
    "residuals": add_residuals,
    "predictions": add_predictions,
    "gp_localisation": gp_localisation,
}


class Both(Model):
    """One flux scaling a visibility channel and a spectrum."""

    def __init__(self, upper: float = 2.0) -> None:
        self.register_parameter(Parameter("flux", st.loguniform(0.5, upper)))

    def evaluate(self, **values: Any) -> ModelResult:
        flux = self.context(values)["flux"]
        return ModelResult(
            {
                "vis": VisibilitySet(
                    U, V, np.full(3, 2.2) * u.micron, flux * np.exp(0.5j) * np.ones(3)
                ),
                "sed": Spectrum(WAVE * u.micron, flux * WAVE * u.Jy),
            }
        )


def problem(real: str = "sed", *, upper: float = 2.0) -> FittingProblem:
    vis = VisibilitySet(
        U, V, np.full(3, 2.2) * u.micron, np.ones(3) + 0j, uncertainty=np.full(3, 0.1)
    )
    sed = Spectrum(WAVE * u.micron, 1.1 * WAVE * u.Jy, uncertainty=np.full(4, 0.1) * u.Jy)
    vis_noise = GaussianProcessNoise(Matern32(0.3, 1.0, axes=("u", "v")), solver=DenseGP())
    sed_noise = GaussianProcessNoise(Matern32(0.3, 1.0), solver=DenseGP())
    datasets = {
        "vis": Dataset(
            vis,
            Instrument([], channel="vis"),
            Likelihood(ComplexGaussianFamily(), vis_noise),
            label="vis",
        ),
        real: Dataset(
            sed,
            Instrument([], channel="sed"),
            Likelihood(GaussianFamily(), sed_noise),
            label=real,
        ),
    }
    return FittingProblem(Both(upper), DatasetCollection(datasets), seed=1)


def run(fitting: FittingProblem) -> Any:
    recorder = DrawRecorder(fitting)
    for flux in FLUXES:
        recorder.record({"model.flux": flux})
    return recorder.emit(engine="fixture")


def group_of(name: str, real: str, **kwargs: Any) -> Any:
    """The group from one call on a fresh problem, so random streams start alike."""
    fitting = problem(real)
    return ADDERS[name](run(fitting), fitting, **kwargs)[name]


@pytest.mark.parametrize("component", ["real", "imag", "abs", "phase"])
@pytest.mark.parametrize("name", list(ADDERS))
@pytest.mark.parametrize("real", ["sed", "sed_real"])
def test_one_call_stores_both_as_separate_calls_do(name: str, real: str, component: str) -> None:
    both = group_of(name, real, component=component)
    alone = [
        group_of(name, real, datasets=[real]),
        group_of(name, real, datasets=["vis"], component=component),
    ]
    stems = {
        stem
        for stem in (f"vis_{component}", real)
        for role in (("_mean", "_variance") if name == "gp_localisation" else ("",))
        if f"{stem}{role}" in both.data_vars
    }
    assert stems == {f"vis_{component}", real}
    assert sorted(both.data_vars) == sorted(v for group in alone for v in group.data_vars)
    for group in alone:
        for variable in group.data_vars:
            assert both[variable].dims == group[variable].dims, variable
            np.testing.assert_array_equal(both[variable].values, group[variable].values)
            assert both[variable].attrs == group[variable].attrs, variable


@pytest.mark.parametrize("name", list(ADDERS))
def test_a_complex_dataset_without_component_stays_refused(name: str) -> None:
    fitting = problem()
    with pytest.raises(ResultsError, match="dataset 'vis' is complex-valued"):
        ADDERS[name](run(fitting), fitting)


@pytest.mark.parametrize("name", list(ADDERS))
def test_component_with_no_complex_dataset_is_refused(name: str) -> None:
    fitting = problem()
    with pytest.raises(ResultsError, match="'sed' is real-valued; component= only applies"):
        ADDERS[name](run(fitting), fitting, datasets=["sed"], component="real")


@pytest.mark.parametrize("name", list(ADDERS))
def test_a_view_that_would_overwrite_a_real_dataset_is_refused(name: str) -> None:
    fitting = problem("vis_abs")
    with pytest.raises(ResultsError, match="would be stored as 'vis_abs'"):
        ADDERS[name](run(fitting), fitting, component="abs")


@pytest.mark.parametrize("name", list(ADDERS))
def test_base_label_recovers_both_labels(name: str, tmp_path: Any) -> None:
    fitting = problem("sed_real")
    tree = ADDERS[name](run(fitting), fitting, component="real")
    to_netcdf(tree, tmp_path / "run.nc")
    for group in (tree[name], from_netcdf(tmp_path / "run.nc")[name]):
        real = json.loads(group.attrs["ampere_uncomponented_datasets"])
        assert real == ["sed_real"]
        names = [str(v) for v in group.data_vars if str(v).startswith(("vis_real", "sed_real"))]
        if name == "gp_localisation":
            names = [v.rsplit("_", 1)[0] for v in names]
        assert {base_label(v, "real", real=real) for v in names} == {"vis", "sed_real"}


@pytest.mark.parametrize("name", list(ADDERS))
def test_a_call_over_one_kind_has_no_new_attribute(name: str) -> None:
    for kwargs in ({"datasets": ["sed"]}, {"datasets": ["vis"], "component": "real"}):
        assert "ampere_uncomponented_datasets" not in group_of(name, "sed", **kwargs).attrs


@pytest.mark.parametrize("real", ["sed", "sed_real"])
def test_the_plots_and_readers_draw_both(real: str) -> None:
    plt = pytest.importorskip("matplotlib.pyplot")
    fitting = problem(real)
    tree = run(fitting)
    for adder in ADDERS.values():
        adder(tree, fitting, component="real")
    # Named: with ``datasets=None`` a multi-axis kind's raw axes are listed as
    # datasets too, a fault older than this item and not specific to a mixed group.
    both = ["vis", real]
    with pytest.warns(UserWarning, match="Gaussian-process"):
        residuals = plot_residuals(tree, datasets=both, component="real", n_permutations=19)
    for figure in (
        plot_posterior_predictive(tree, datasets=both, component="real"),
        plot_gp_localisation(tree, datasets=both, component="real"),
        residuals,
    ):
        titles = " ".join(axis.get_title() + axis.get_ylabel() for axis in figure.axes)
        assert "vis" in titles and real in titles
        assert "vis_real" not in titles
    for label in ("vis", real):
        residual_whiteness(tree, dataset=label, component="real", n_permutations=19)
        score = gp_localisation_score(tree, dataset=label, component="real")
        assert np.asarray(score.values).shape == (3 if label == "vis" else 4,)
    plt.close("all")


@pytest.mark.parametrize("group", ["posterior_predictive", "predictions"])
def test_an_averaged_group_still_draws_both(group: str) -> None:
    plt = pytest.importorskip("matplotlib.pyplot")
    runs = {}
    for name, upper in (("narrow", 2.0), ("wide", 3.0)):
        fitting = problem("sed_real", upper=upper)
        tree = run(fitting)
        ADDERS[group](tree, fitting, component="real")
        tree.attrs.update(
            {
                "ampere_log_evidence": -1.0,
                "ampere_log_evidence_err": 0.1,
                "ampere_evidence_method": "nested_sampling",
            }
        )
        runs[name] = tree
    average = average_predictives(evidence_table(runs), runs, group=group)
    assert sorted(average.tree[group].data_vars)[:1] == ["sed_real"]
    attrs = average.tree[group].attrs
    assert json.loads(attrs["ampere_uncomponented_datasets"]) == ["sed_real"]
    if group == "posterior_predictive":
        figure = plot_posterior_predictive(
            average.tree, datasets=["vis", "sed_real"], component="real"
        )
        assert len(figure.axes) == 4
        plt.close(figure)
