"""W8.32: every derived group on an image that is not square, with a masked pixel.

The grid is 3 by 4, so that a transposed axis cannot pass, and every value is
compared with one computed here from numpy and scipy, never with sampler
draws' bytes.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    GaussianProcessNoise,
    Image,
    Likelihood,
    Matern32,
    Model,
    ModelResult,
    Parameter,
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


@pytest.mark.parametrize(
    ("read", "group", "variable"),
    [
        (plot_posterior_predictive, "posterior_predictive", "map"),
        (plot_residuals, "residuals", "map"),
        (residual_whiteness, "residuals", "map"),
        (plot_gp_localisation, "gp_localisation", "map_mean"),
        (gp_localisation_score, "gp_localisation", "map_mean"),
    ],
)
def test_a_one_dimensional_reader_refuses_an_image_by_name(
    read: Callable[[Any], Any], group: str, variable: str
) -> None:
    plt = pytest.importorskip("matplotlib.pyplot")
    fitting = problem(gp=group == "gp_localisation")
    tree = run(fitting)
    add = {
        "posterior_predictive": add_posterior_predictive,
        "residuals": add_residuals,
        "gp_localisation": gp_localisation,
    }[group]
    tree = add(tree, fitting)
    with pytest.raises(ResultsError) as refusal:
        read(tree)
    instead = f'tree["{group}"]["{variable}"].median(("chain", "draw")).plot()'
    assert str(refusal.value).startswith("ampere cannot draw")
    assert instead in str(refusal.value)
    # What the message says to do has to work.
    mesh = tree[group][variable].median(("chain", "draw")).plot()
    assert mesh.get_array().shape == SHAPE
    plt.close("all")
