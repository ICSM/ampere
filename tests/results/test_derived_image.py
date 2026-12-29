"""W8.32: every derived group on an image that is not square, with a masked pixel.

The grid is 3 by 4, so that a transposed axis cannot pass, and every value is
compared with one computed here from numpy and scipy, never with sampler
draws' bytes.
"""

from __future__ import annotations

import re
import warnings
from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Cube,
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    Image,
    Instrument,
    Likelihood,
    Matern32,
    Model,
    ModelResult,
    Parameter,
    Spectrum,
)
from ampere.results import (
    DrawRecorder,
    ResultsError,
    add_pointwise_log_likelihood,
    add_posterior_predictive,
    add_predictions,
    add_residuals,
    gp_localisation,
    gp_localisation_score,
    plot_gp_localisation,
    plot_posterior_predictive,
    plot_residuals,
    residual_whiteness,
)

arviz = pytest.importorskip("arviz", reason="ampere.results needs ampere[arviz]")

X = np.array([-1.0, 0.0, 1.0])
Y = np.array([-1.5, -0.5, 0.5, 1.5])
SHAPE = (3, 4)
OBSERVED = np.linspace(0.5, 2.0, 12).reshape(SHAPE)
SIGMA = np.linspace(0.1, 0.4, 12).reshape(SHAPE)
MASK = np.zeros(SHAPE, dtype=bool)
MASK[1, 2] = True
LEVELS = (0.8, 1.0, 1.3)
AMPLITUDE, LENGTH = 0.2, 1.0


def predicted(level: float) -> np.ndarray:
    """The model, written out: no axis of it is symmetric."""
    return level * (1.0 + 0.1 * np.arange(12.0).reshape(SHAPE))


class Ramp(Model):
    def __init__(self) -> None:
        self.register_parameter(Parameter("level", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        level = self.context(values)["level"]
        return ModelResult(Image(X * u.arcsec, Y * u.arcsec, predicted(level) * u.Jy))


def problem(*, gp: bool = False) -> FittingProblem:
    data = Image(
        X * u.arcsec,
        Y * u.arcsec,
        OBSERVED * u.Jy,
        uncertainty=SIGMA * u.Jy,
        mask=MASK.copy(),
    )
    options: dict[str, Any] = {}
    if gp:
        kernel = Matern32(AMPLITUDE, LENGTH, axes=("x", "y"), length_scale_unit=u.arcsec)
        options["likelihood"] = Likelihood(GaussianFamily(), GaussianProcessNoise(kernel))
    return FittingProblem(
        Ramp(),
        DatasetCollection({"map": Dataset(data, label="map", **options)}),
        seed=20261228,
    )


def run(fitting: FittingProblem, levels: Any = LEVELS) -> Any:
    recorder = DrawRecorder(fitting, chains=1)
    for level in levels:
        recorder.record({"model.level": float(level)}, chain=0)
    return recorder.emit(engine="emcee")


def assert_image_layout(group: Any, name: str = "map") -> None:
    """``results.md`` §4: one dimension per axis, carrying the image's coordinates."""
    assert group[name].dims == ("chain", "draw", "map_x", "map_y")
    assert group[name].shape[2:] == SHAPE
    np.testing.assert_array_equal(group["map_x"].values, X)
    np.testing.assert_array_equal(group["map_y"].values, Y)


def hidden(values: np.ndarray) -> np.ndarray:
    """*values* with the masked pixel NaN."""
    return np.where(MASK, np.nan, values)


def covariance() -> np.ndarray:
    """The Matern-3/2 covariance of all twelve pixels, in ravelled order."""
    points = np.stack([axis.ravel() for axis in np.meshgrid(X, Y, indexing="ij")], axis=1)
    scaled = np.sqrt(3.0) * np.linalg.norm(points[:, None] - points[None], axis=-1) / LENGTH
    return AMPLITUDE**2 * (1.0 + scaled) * np.exp(-scaled)


def test_a_masked_image_can_be_scored() -> None:
    expected = st.norm.logpdf(OBSERVED, predicted(1.0), SIGMA)[~MASK].sum()
    assert problem().log_likelihood(np.array([1.0])) == pytest.approx(expected)


@pytest.mark.parametrize("standardised", [True, False])
def test_residuals(standardised: bool) -> None:
    fitting = problem()
    group = add_residuals(run(fitting), fitting, standardised=standardised)["residuals"]
    assert_image_layout(group)
    scale = SIGMA if standardised else 1.0
    for draw, level in enumerate(LEVELS):
        np.testing.assert_allclose(
            group["map"].values[0, draw], hidden((OBSERVED - predicted(level)) / scale)
        )


def test_posterior_predictive() -> None:
    fitting = problem()
    count = 3000
    tree = add_posterior_predictive(run(fitting, [1.0] * count), fitting, thin=1)
    group = tree["posterior_predictive"]
    assert_image_layout(group)
    replicates = group["map"].values[0]
    assert np.isnan(replicates[:, MASK]).all()
    seen = replicates[:, ~MASK]
    assert np.isfinite(seen).all()
    sigma = SIGMA[~MASK]
    # Five standard errors of a mean and of a variance over ``count`` draws.
    assert np.all(np.abs(seen.mean(axis=0) - predicted(1.0)[~MASK]) < 5 * sigma / np.sqrt(count))
    np.testing.assert_allclose(seen.var(axis=0), sigma**2, rtol=5 * np.sqrt(2 / count))


def test_predictions() -> None:
    fitting = problem()
    group = add_predictions(run(fitting), fitting)["predictions"]
    assert_image_layout(group)
    for draw, level in enumerate(LEVELS):
        # Masked on the observed side only, so the model's value is kept.
        np.testing.assert_allclose(group["map"].values[0, draw], predicted(level))


def test_gp_localisation() -> None:
    fitting = problem(gp=True)
    group = gp_localisation(run(fitting), fitting)["gp_localisation"]
    assert_image_layout(group, "map_mean")
    assert_image_layout(group, "map_variance")
    full = covariance()
    keep = ~MASK.ravel()
    noisy = full[np.ix_(keep, keep)] + np.diag(SIGMA.ravel()[keep] ** 2)
    gain = np.linalg.solve(noisy, full[keep]).T
    variance = np.diag(full - gain @ full[keep]).reshape(SHAPE)
    for draw, level in enumerate(LEVELS):
        mean = gain @ (OBSERVED - predicted(level)).ravel()[keep]
        np.testing.assert_allclose(
            group["map_mean"].values[0, draw], mean.reshape(SHAPE), rtol=1e-6
        )
        np.testing.assert_allclose(group["map_variance"].values[0, draw], variance, rtol=1e-6)


def test_pointwise_log_likelihood() -> None:
    fitting = problem()
    tree = add_pointwise_log_likelihood(run(fitting), fitting)
    group = tree["pointwise_log_likelihood"]
    assert_image_layout(group)
    for draw, level in enumerate(LEVELS):
        np.testing.assert_allclose(
            group["map"].values[0, draw],
            hidden(st.norm.logpdf(OBSERVED, predicted(level), SIGMA)),
        )


def test_pointwise_log_likelihood_with_a_gp() -> None:
    fitting = problem(gp=True)
    tree = add_pointwise_log_likelihood(run(fitting), fitting)
    group = tree["pointwise_log_likelihood"]
    assert_image_layout(group)
    keep = ~MASK.ravel()
    precision = np.linalg.inv(covariance()[np.ix_(keep, keep)] + np.diag(SIGMA.ravel()[keep] ** 2))
    for draw, level in enumerate(LEVELS):
        residual = (OBSERVED - predicted(level)).ravel()[keep]
        variance = 1.0 / np.diag(precision)
        expected = np.full(12, np.nan)
        expected[keep] = st.norm.logpdf((precision @ residual) * variance, 0.0, np.sqrt(variance))
        np.testing.assert_allclose(group["map"].values[0, draw], expected.reshape(SHAPE), rtol=1e-6)


# A mixed run: the image beside a spectrum, as a caller told to name one would have.
WAVE = np.linspace(1.0, 8.0, 8)


class RampAndLine(Model):
    def __init__(self) -> None:
        self.register_parameter(Parameter("level", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        level = self.context(values)["level"]
        return ModelResult(
            {
                "sky": Image(X * u.arcsec, Y * u.arcsec, predicted(level) * u.Jy),
                "line": Spectrum(WAVE * u.um, level * np.ones(8) * u.Jy),
            }
        )


def mixed(*, gp: bool = False) -> FittingProblem:
    image = Image(X * u.arcsec, Y * u.arcsec, OBSERVED * u.Jy, uncertainty=SIGMA * u.Jy, mask=MASK)
    spectrum = Spectrum(
        WAVE * u.um, (1.0 + 0.1 * np.sin(WAVE)) * u.Jy, uncertainty=np.full(8, 0.1) * u.Jy
    )
    datasets = {}
    for label, data, channel, axes in (
        ("map", image, "sky", ("x", "y")),
        ("spec", spectrum, "line", None),
    ):
        options: dict[str, Any] = {}
        if gp:
            kernel = (
                Matern32(AMPLITUDE, LENGTH, axes=axes, length_scale_unit=u.arcsec)
                if axes
                else Matern32(AMPLITUDE, LENGTH)
            )
            options["likelihood"] = Likelihood(GaussianFamily(), GaussianProcessNoise(kernel))
        instrument = Instrument([], channel=channel, input_kind=type(data))
        datasets[label] = Dataset(data, instrument, label=label, **options)
    return FittingProblem(RampAndLine(), DatasetCollection(datasets), seed=20261228)


ADDERS = {
    "posterior_predictive": add_posterior_predictive,
    "residuals": add_residuals,
    "gp_localisation": gp_localisation,
}
READERS = [
    (plot_posterior_predictive, "posterior_predictive", "map"),
    (plot_residuals, "residuals", "map"),
    (residual_whiteness, "residuals", "map"),
    (plot_gp_localisation, "gp_localisation", "map_mean"),
    (gp_localisation_score, "gp_localisation", "map_mean"),
]


def printed_line(message: str) -> str:
    """The drawing line exactly as the refusal prints it."""
    found = re.search(r"tree\[.*\.plot\([^()]*\)", message)
    assert found is not None, message
    return found.group(0)


def refusal_of(read: Callable[..., Any], tree: Any, **keywords: Any) -> str:
    with pytest.raises(ResultsError) as refusal:
        read(tree, **keywords)
    message = str(refusal.value)
    assert message.startswith("ampere cannot draw")
    return message


@pytest.mark.parametrize(("read", "group", "variable"), READERS)
def test_a_one_dimensional_reader_refuses_an_image_by_name(
    read: Callable[..., Any], group: str, variable: str
) -> None:
    plt = pytest.importorskip("matplotlib.pyplot")
    fitting = mixed(gp=group == "gp_localisation")
    tree = ADDERS[group](run(fitting), fitting)
    # These two take one dataset, and ask which when a run holds two.
    single = read in (residual_whiteness, gp_localisation_score)
    message = refusal_of(read, tree, **({"dataset": "map"} if single else {}))
    assert ("gp_localisation_caveat()" in message) == (group == "gp_localisation")

    # Following the message, part one: the line, verbatim.
    line = printed_line(message)
    assert line.startswith(f'tree["{group}"]["{variable}"]')
    plt.figure()
    mesh = eval(line, {"tree": tree})
    # The image's x runs across and its y up: a sky image the usual way round.
    assert mesh.axes.get_xlabel().startswith("map_x")
    assert mesh.axes.get_ylabel().startswith("map_y")
    median = tree[group][variable].median(("chain", "draw")).values
    np.testing.assert_allclose(np.ma.filled(mesh.get_array(), np.nan), median.T)

    # Part two: name the one-dimensional dataset, with the keyword it names.
    if single:
        assert "with dataset=..." in message
        read(tree, dataset="spec")
    else:
        assert "with datasets=[...]" in message
        read(tree, datasets=["spec"])
    plt.close("all")


def ramp(shape: tuple[int, ...]) -> np.ndarray:
    """Values that name their own position."""
    return 1.0 + 0.1 * np.arange(float(np.prod(shape))).reshape(shape)


def grid_of(shape: tuple[int, ...], flux: np.ndarray, **options: Any) -> Any:
    x, y = (np.arange(float(n)) * u.arcsec for n in shape[:2])
    if len(shape) == 2:
        return Image(x, y, flux * u.Jy, **options)
    return Cube(x, y, np.arange(1.0, shape[2] + 1.0) * u.um, flux * u.Jy, **options)


class Block(Model):
    def __init__(self, shape: tuple[int, ...]) -> None:
        self.shape = shape
        self.register_parameter(Parameter("level", st.norm(1.0, 1.0)))

    def evaluate(self, **values: Any) -> ModelResult:
        level = self.context(values)["level"]
        return ModelResult(grid_of(self.shape, level * ramp(self.shape)))


@pytest.mark.parametrize("shape", [(3, 4, 2), (1, 4), (4, 1)], ids=["cube", "1x4", "4x1"])
def test_the_printed_line_draws_other_grids(shape: tuple[int, ...]) -> None:
    plt = pytest.importorskip("matplotlib.pyplot")
    data = grid_of(shape, 2.0 * ramp(shape), uncertainty=np.full(shape, 0.1) * u.Jy)
    fitting = FittingProblem(
        Block(shape), DatasetCollection({"map": Dataset(data, label="map")}), seed=1
    )
    tree = add_residuals(run(fitting, [1.0]), fitting, standardised=False)
    plt.figure()
    drawn = eval(printed_line(refusal_of(plot_residuals, tree)), {"tree": tree})
    if len(shape) == 3:
        assert drawn.axes.get_xlabel().startswith("map_x")
        np.testing.assert_allclose(drawn.get_array(), ramp(shape)[:, :, 0].T)
    else:
        (curve,) = drawn  # one row of pixels is a line, not a map
        np.testing.assert_allclose(curve.get_ydata(), ramp(shape).ravel())
    plt.close("all")


def test_no_warning_sends_a_gp_image_to_a_plot_that_refuses_it() -> None:
    fitting = problem(gp=True)
    tree = add_residuals(run(fitting), fitting)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        refusal_of(plot_residuals, tree)
