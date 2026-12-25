"""W8.19: ``add_predictions``, the model's noise-free prediction per retained draw.

The two datasets are two channels of one model, one of them calibrated, with a
masked sample. The model's own grid is finer than either dataset's, so that the
channels and the predictions cannot be confused. The values are compared with a
direct ``Dataset.predict``, never with sampler draws' bytes.
"""

from __future__ import annotations

import subprocess
import sys
from typing import Any, ClassVar

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    ComplexGaussianFamily,
    Dataset,
    DatasetCollection,
    FittingProblem,
    Image,
    Instrument,
    Likelihood,
    Model,
    ModelResult,
    Parameter,
    Spectrum,
    Transformation,
    VisibilitySet,
)
from ampere.results import (
    PREDICTIONS_GROUP,
    DrawRecorder,
    ResultsError,
    ResultsWarning,
    add_posterior_predictive,
    add_predictions,
    add_residuals,
    plot_posterior_predictive,
    to_netcdf,
)

arviz = pytest.importorskip("arviz", reason="ampere.results needs ampere[arviz]")

FINE = np.linspace(1.0, 9.0, 33)
BLUE = FINE[[0, 4, 8]]
RED = FINE[[16, 24, 28, 32]]


class Curves(Model):
    """A power law on two channels, both on the fine grid.

    It raises for an index above zero when ``fails``, which is how a test gets a
    draw the forward model cannot complete.
    """

    def __init__(self, *, fails: bool = False) -> None:
        self.fails = fails
        self.register_buffer("grid", FINE, unit=u.micron)
        self.register_parameter(Parameter("index", st.norm(-1.0, 0.5)))
        self.register_parameter(Parameter("norm", st.loguniform(0.1, 10.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        ctx = self.context(values)
        if self.fails and ctx["index"] > 0:
            raise RuntimeError("the simulator crashed")
        flux = ctx["norm"] * ctx["grid"] ** ctx["index"] * u.Jy
        return ModelResult(
            {name: Spectrum(ctx["grid"] * u.micron, flux) for name in ("blue", "red")}
        )


class PickAndScale(Transformation):
    """Sample the fine channel at the data's wavelengths, times a calibration."""

    ACCEPTS: ClassVar[tuple[type, ...]] = (Spectrum,)

    def __init__(self, at: np.ndarray) -> None:
        super().__init__()
        self.at = np.asarray(at, dtype=float)
        self.register_parameter(Parameter("scale", st.lognorm(0.2)))

    def apply(self, samples: Spectrum, values: Any) -> Spectrum:
        wave = np.asarray(samples.axes[0].values, dtype=float)
        picked = np.interp(self.at, wave, np.asarray(samples.values, dtype=float))
        return Spectrum(self.at * u.micron, picked * self.context(values)["scale"] * samples.unit)

    def describe(self) -> dict[str, str]:
        return {"at": repr(self.at.tolist())}


def problem(*, fails: bool = False, masked: bool = True) -> FittingProblem:
    blue = Spectrum(
        BLUE * u.micron,
        [1.0, 0.5, 0.3] * u.Jy,
        uncertainty=[0.05] * 3 * u.Jy,
        mask=np.array([False, masked, False]),
    )
    red = Spectrum(RED * u.micron, [0.2, 0.15, 0.13, 0.11] * u.Jy, uncertainty=[0.01] * 4 * u.Jy)
    datasets = DatasetCollection(
        {
            "blue": Dataset(blue, Instrument([PickAndScale(BLUE)], channel="blue")),
            "red": Dataset(red, Instrument([PickAndScale(RED)], channel="red")),
        }
    )
    return FittingProblem(
        Curves(fails=fails), datasets, seed=20261224, simulator_failures=(RuntimeError,)
    )


def run(fitting: FittingProblem, points: list[dict[str, float]]) -> Any:
    recorder = DrawRecorder(fitting, chains=1)
    for point in points:
        recorder.record(point, chain=0)
    return recorder.emit(engine="emcee")


def point(index: float, norm: float) -> dict[str, float]:
    return {
        "model.index": index,
        "model.norm": norm,
        "blue.instrument.pick_and_scale.scale": 1.1,
        "red.instrument.pick_and_scale.scale": 0.9,
    }


POINTS = [point(-1.0, 1.0), point(-0.8, 1.5), point(-1.3, 0.7)]
MODEL_NAME = "model"


def direct(fitting: FittingProblem, values: dict[str, float]) -> dict[str, np.ndarray]:
    """``Dataset.predict`` on the model result, without the derived machinery."""
    result = fitting.models[MODEL_NAME].evaluate(
        index=values["model.index"], norm=values["model.norm"]
    )
    routed = fitting.mapping.distribute(values)
    return {
        label: np.asarray(fitting.datasets[label].predict(result, routed.get(label)).values)
        for label in fitting.datasets
    }


class TestAddPredictions:
    def test_each_draw_is_what_dataset_predict_gives(self) -> None:
        fitting = problem()
        group = add_predictions(run(fitting, POINTS), fitting)[PREDICTIONS_GROUP]
        assert set(group.data_vars) == {"blue", "red"}
        for draw, values in enumerate(POINTS):
            expected = direct(fitting, values)
            for label in ("blue", "red"):
                np.testing.assert_allclose(group[label].values[0, draw], expected[label])
        np.testing.assert_array_equal(group.coords["blue_spectral_axis"].values, BLUE)
        assert group["blue"].attrs["units"] == "Jy"
        assert group.coords["blue_spectral_axis"].attrs["units"] == "micron"

    def test_observed_minus_predictions_is_the_unstandardised_residual(self) -> None:
        fitting = problem()
        tree = add_predictions(run(fitting, POINTS), fitting)
        tree = add_residuals(tree, fitting, standardised=False)
        for label in ("blue", "red"):
            difference = tree["observed_data"][label].values - tree[PREDICTIONS_GROUP][label].values
            residuals = tree["residuals"][label].values
            kept = np.isfinite(residuals)
            np.testing.assert_allclose(difference[kept], residuals[kept])

    def test_a_masked_sample_is_carried_not_nan(self) -> None:
        fitting = problem()
        tree = add_predictions(run(fitting, POINTS), fitting)
        values = tree[PREDICTIONS_GROUP]["blue"].values
        assert np.all(np.isfinite(values))
        np.testing.assert_allclose(values[0, 0, 1], direct(fitting, POINTS[0])["blue"][1])
        assert np.isnan(add_residuals(tree, fitting)["residuals"]["blue"].values[0, 0, 1])

    def test_a_sample_the_model_masks_is_nan_and_does_not_blow_up_the_plot(self) -> None:
        pyplot = pytest.importorskip("matplotlib.pyplot")
        data = Spectrum([1.0, 2.0, 3.0] * u.micron, [1.0] * 3 * u.Jy, uncertainty=[0.1] * 3 * u.Jy)
        fitting = FittingProblem(
            Sentinel(), DatasetCollection({"d": Dataset(data, label="d")}), seed=1
        )
        tree = run(fitting, [{"model.level": 1.0 + 0.01 * i} for i in range(20)])
        tree = add_posterior_predictive(tree, fitting)
        without = plot_posterior_predictive(tree)
        tree = add_predictions(tree, fitting, channels=True)
        with_model = plot_posterior_predictive(tree)
        try:
            group = tree[PREDICTIONS_GROUP]
            (channel,) = [name for name in group.data_vars if name != "d"]
            for name in ("d", channel):
                assert np.all(np.isnan(group[name].values[..., 2]))
                assert np.all(np.isfinite(group[name].values[..., :2]))
            np.testing.assert_allclose(
                with_model.axes[0].get_ylim(), without.axes[0].get_ylim(), rtol=0.1
            )
        finally:
            pyplot.close("all")

    def test_a_failed_draw_is_a_nan_row(self) -> None:
        fitting = problem(fails=True)
        points = [point(-1.0, 1.0), point(0.5, 1.0), point(-1.3, 0.7)]
        group = add_predictions(run(fitting, points), fitting, channels=True)[PREDICTIONS_GROUP]
        assert group["draw"].size == 3
        for name in ("blue", "red", "model.blue"):
            assert np.all(np.isnan(group[name].values[0, 1]))
            assert np.all(np.isfinite(group[name].values[0, [0, 2]]))

    def test_no_evaluable_draw_leaves_the_channels_unknown(self) -> None:
        fitting = problem(fails=True)
        tree = run(fitting, [point(0.5, 1.0)])
        with pytest.raises(ResultsError, match="grids are unknown"):
            add_predictions(tree, fitting, channels=True)
        with pytest.warns(
            ResultsWarning, match=r"add_predictions: every retained draw failed"
        ) as w:
            group = add_predictions(tree, fitting)[PREDICTIONS_GROUP]
        assert len([x for x in w if issubclass(x.category, ResultsWarning)]) == 1
        assert "failure_counts" in str(w[0].message)
        assert np.all(np.isnan(group["red"].values))

    def test_channels_are_on_the_models_grid_not_the_datas(self) -> None:
        fitting = problem()
        group = add_predictions(run(fitting, POINTS), fitting, channels=True)[PREDICTIONS_GROUP]
        assert set(group.data_vars) == {"blue", "red", "model.blue", "model.red"}
        np.testing.assert_array_equal(group.coords["model.red_spectral_axis"].values, FINE)
        assert group.coords["model.red_spectral_axis"].attrs["units"] == "micron"
        assert group["model.red"].attrs["units"] == "Jy"
        # Before the instrument: no calibration scale, unlike the dataset's own.
        np.testing.assert_allclose(group["model.red"].values[0, 1], 1.5 * FINE**-0.8)

    def test_each_chain_holds_its_own_draws(self) -> None:
        fitting = problem()
        recorder = DrawRecorder(fitting, chains=2)
        chains = [POINTS[:2], [point(-0.5, 2.0), point(-1.6, 0.4)]]
        for chain, points in enumerate(chains):
            for values in points:
                recorder.record(values, chain=chain)
        tree = recorder.emit(engine="emcee")
        group = add_predictions(tree, fitting, channels=True)[PREDICTIONS_GROUP]
        for chain, points in enumerate(chains):
            for draw, values in enumerate(points):
                expected = fitting.predict(values)
                curve = values["model.norm"] * FINE ** values["model.index"]
                for label in ("blue", "red"):
                    np.testing.assert_allclose(
                        group[label].values[chain, draw], expected[label].values
                    )
                    np.testing.assert_allclose(group[f"model.{label}"].values[chain, draw], curve)

    def test_a_channel_grid_that_moves_between_draws_is_refused(self) -> None:
        data = Spectrum([1.0, 2.0, 3.0] * u.micron, [1.0] * 3 * u.Jy, uncertainty=[0.1] * 3 * u.Jy)
        fitting = FittingProblem(
            Wandering(),
            DatasetCollection({"d": Dataset(data, Instrument([], channel="data"), label="d")}),
            seed=1,
        )
        tree = run(fitting, [{"model.stretch": 1.0}, {"model.stretch": 1.5}])
        with pytest.raises(ResultsError, match="different grid"):
            add_predictions(tree, fitting, channels=True)

    def test_a_channel_unit_that_changes_is_converted_or_refused(self) -> None:
        data = Spectrum([1.0, 2.0, 3.0] * u.micron, [1.0] * 3 * u.Jy, uncertainty=[0.1] * 3 * u.Jy)

        def build(unit: u.UnitBase) -> FittingProblem:
            return FittingProblem(
                Switching(unit),
                DatasetCollection({"d": Dataset(data, Instrument([], channel="data"), label="d")}),
                seed=1,
            )

        points = [{"model.a": 0.8}, {"model.a": 1.4}]
        fitting = build(u.mJy)
        group = add_predictions(run(fitting, points), fitting, channels=True)[PREDICTIONS_GROUP]
        assert group["model.aux"].attrs["units"] == "Jy"
        np.testing.assert_allclose(group["model.aux"].values[0, 0], 1.0)
        np.testing.assert_allclose(group["model.aux"].values[0, 1], 1e-3)
        fitting = build(u.K)
        with pytest.raises(ResultsError, match=r"'model\.aux'.*cannot be converted"):
            add_predictions(run(fitting, points), fitting, channels=True)

    def test_datasets_and_thin_select_and_a_second_call_replaces(self) -> None:
        fitting = problem()
        tree = add_predictions(run(fitting, POINTS), fitting)
        tree = add_predictions(tree, fitting, datasets=["red"], thin=2)
        group = tree[PREDICTIONS_GROUP]
        assert set(group.data_vars) == {"red"}
        np.testing.assert_array_equal(group["draw"].values, [0, 2])

    def test_component_on_a_real_dataset_is_refused(self) -> None:
        fitting = problem()
        with pytest.raises(ResultsError, match="real-valued"):
            add_predictions(run(fitting, POINTS), fitting, component="abs")

    def test_a_different_problem_is_refused(self) -> None:
        with pytest.raises(ResultsError, match="different problem"):
            add_predictions(run(problem(), POINTS), problem(masked=False))

    def test_the_plot_gains_the_model_band_when_the_group_is_present(self) -> None:
        pyplot = pytest.importorskip("matplotlib.pyplot")
        fitting = problem()
        tree = add_posterior_predictive(run(fitting, POINTS), fitting)
        without = plot_posterior_predictive(tree, datasets=["red"])
        with_model = plot_posterior_predictive(add_predictions(tree, fitting), datasets=["red"])
        try:

            def labels(figure: Any) -> list[str]:
                return figure.axes[0].get_legend_handles_labels()[1]

            assert "68% of model" not in labels(without)
            assert "68% of model" in labels(with_model)
            (median,) = [
                line for line in with_model.axes[0].get_lines() if line.get_linestyle() == "--"
            ]
            stored = tree[PREDICTIONS_GROUP]["red"].values.reshape(-1, RED.size)
            np.testing.assert_allclose(median.get_ydata(), np.median(stored, axis=0))
        finally:
            pyplot.close("all")


class Sentinel(Model):
    """A level on three points, the last masked by the model and holding -999."""

    def __init__(self) -> None:
        self.register_parameter(Parameter("level", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        level = self.context(values)["level"]
        return ModelResult(
            Spectrum(
                [1.0, 2.0, 3.0] * u.micron,
                np.array([level, level, -999.0]) * u.Jy,
                mask=[False, False, True],
            )
        )


class Wandering(Model):
    """A fixed data channel and a second channel whose grid follows a parameter."""

    def __init__(self) -> None:
        self.register_parameter(Parameter("stretch", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        stretch = self.context(values)["stretch"]
        grid = np.array([1.0, 2.0, 3.0])
        return ModelResult(
            {
                "data": Spectrum(grid * u.micron, np.ones(3) * u.Jy),
                "aux": Spectrum(stretch * grid * u.micron, np.ones(3) * u.Jy),
            }
        )


class Switching(Model):
    """A second channel in Jy below a = 1 and in *unit* above it."""

    def __init__(self, unit: u.UnitBase) -> None:
        self.unit = unit
        self.register_parameter(Parameter("a", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        a = self.context(values)["a"]
        grid = np.array([1.0, 2.0, 3.0]) * u.micron
        return ModelResult(
            {
                "data": Spectrum(grid, a * np.ones(3) * u.Jy),
                "aux": Spectrum(grid, np.ones(3) * (u.Jy if a < 1 else self.unit)),
            }
        )


class PointSource(Model):
    """A flat complex visibility on two baselines."""

    def __init__(self) -> None:
        self.register_buffer("u", np.array([1.0, 2.0]))
        self.register_buffer("v", np.array([3.0, 4.0]))
        self.register_buffer("wave", np.array([2.2, 2.2]), unit=u.micron)
        self.register_parameter(Parameter("flux", st.loguniform(0.5, 2.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        ctx = self.context(values)
        return ModelResult(
            VisibilitySet(
                ctx["u"],
                ctx["v"],
                ctx["wave"] * u.micron,
                ctx["flux"] * np.exp(0.5j) * np.ones(2),
            )
        )


class TestComplexAndMultiAxis:
    def test_component_views_the_datasets_and_channels_are_split(self) -> None:
        data = VisibilitySet(
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([2.2, 2.2]) * u.micron,
            np.array([1 + 0j, 1 + 0j]),
            uncertainty=np.array([0.1, 0.1]),
        )
        fitting = FittingProblem(
            PointSource(),
            DatasetCollection(
                {"vis": Dataset(data, label="vis", likelihood=Likelihood(ComplexGaussianFamily()))}
            ),
            seed=1,
        )
        tree = run(fitting, [{"model.flux": 1.5}])
        with pytest.raises(ResultsError, match='"real", "imag", "abs" or "phase"'):
            add_predictions(tree, fitting)
        group = add_predictions(tree, fitting, component="phase", channels=True)[PREDICTIONS_GROUP]
        np.testing.assert_allclose(group["vis_phase"].values[0, 0], [0.5, 0.5])
        assert group["vis_phase"].attrs["units"] == "rad"
        channel = next(name for name in group.data_vars if name.endswith("_real"))
        stem = channel.removesuffix("_real")
        np.testing.assert_allclose(group[channel].values[0, 0], 1.5 * np.cos(0.5))
        np.testing.assert_allclose(group[f"{stem}_imag"].values[0, 0], 1.5 * np.sin(0.5))
        np.testing.assert_array_equal(group[f"{stem}_u"].values, [1.0, 2.0])
        np.testing.assert_array_equal(group["vis_u"].values, [1.0, 2.0])


@pytest.mark.parametrize(
    ("component", "view", "identity"),
    [
        ("real", np.real, True),
        ("imag", np.imag, True),
        ("abs", np.abs, False),
        ("phase", np.angle, False),
    ],
)
def test_each_view_and_where_the_residual_identity_holds(
    component: str, view: Any, identity: bool
) -> None:
    observed = np.array([1 + 0j, 1 + 0j])
    data = VisibilitySet(
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([2.2, 2.2]) * u.micron,
        observed,
        uncertainty=np.array([0.1, 0.1]),
    )
    fitting = FittingProblem(
        PointSource(),
        DatasetCollection(
            {"vis": Dataset(data, label="vis", likelihood=Likelihood(ComplexGaussianFamily()))}
        ),
        seed=1,
    )
    tree = add_predictions(run(fitting, [{"model.flux": 1.5}]), fitting, component=component)
    tree = add_residuals(tree, fitting, component=component, standardised=False)
    predicted = 1.5 * np.exp(0.5j) * np.ones(2)
    stored = tree[PREDICTIONS_GROUP][f"vis_{component}"].values[0, 0]
    np.testing.assert_allclose(stored, view(predicted))
    if identity:
        residual = tree["residuals"][f"vis_{component}"].values[0, 0]
        np.testing.assert_allclose(view(observed) - stored, residual)


class Plateau(Model):
    """A constant image on a 3 by 4 grid."""

    def __init__(self) -> None:
        self.register_parameter(Parameter("level", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        level = self.context(values)["level"]
        return ModelResult(
            Image(
                np.linspace(-1, 1, 3) * u.arcsec,
                np.linspace(-1, 1, 4) * u.arcsec,
                level * np.ones((3, 4)) * u.Jy,
            )
        )


class TestGriddedData:
    def test_an_image_keeps_its_two_axes(self) -> None:
        data = Image(
            np.linspace(-1, 1, 3) * u.arcsec,
            np.linspace(-1, 1, 4) * u.arcsec,
            np.ones((3, 4)) * u.Jy,
            uncertainty=np.ones((3, 4)) * u.Jy,
        )
        fitting = FittingProblem(
            Plateau(), DatasetCollection({"map": Dataset(data, label="map")}), seed=1
        )
        tree = run(fitting, [{"model.level": 1.5}])
        group = add_predictions(tree, fitting, channels=True)[PREDICTIONS_GROUP]
        assert group["map"].shape == (1, 1, 3, 4)
        np.testing.assert_allclose(group["map"].values, 1.5)
        (channel,) = [name for name in group.data_vars if name.startswith("model.")]
        assert group[channel].shape == (1, 1, 3, 4)


class TestTheFileAlone:
    def test_xarray_and_h5netcdf_read_it_without_ampere(self, tmp_path: Any) -> None:
        pytest.importorskip("h5netcdf")
        fitting = problem()
        path = tmp_path / "run.nc"
        to_netcdf(add_predictions(run(fitting, POINTS), fitting, channels=True), path)
        code = (
            "import sys, numpy, xarray\n"
            "tree = xarray.open_datatree(sys.argv[1], engine='h5netcdf')\n"
            "group = tree['predictions']\n"
            "assert numpy.isfinite(group['model.red'].values).all()\n"
            "print(group['model.red'].sizes['model.red_spectral_axis'], group['blue'].shape)\n"
            "assert not any(n == 'ampere' or n.startswith('ampere.') for n in sys.modules)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", code, str(path)], capture_output=True, text=True, check=True
        )
        assert result.stdout.strip() == "33 (1, 3, 3)"
