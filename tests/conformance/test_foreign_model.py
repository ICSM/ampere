"""The foreign model (W8.0): a host callable inside each backend's own problem.

The subject is a numpy blackbody written here, wrapped by each fixture's
``ForeignModel`` and held to that backend's shipped ``BlackBody``:

* the flux and the composed density, native and contract surfaces (rows (a));
* the batched density, the callable vectorised or not (rows (b));
* every gradient-free engine the flags admit (rows (c));
* the refusals, by name, where no Jacobian was declared (rows (d));
* the declared Jacobians against the native gradient, and NUTS and VI through
  them (rows (e));
* what provenance records (rows (f)).

A fixture declaring no foreign model skips with that reason, and one with no
registered realisation skips the native rows. No row names a concrete backend.
"""

from __future__ import annotations

import importlib.util
import json
import warnings
from collections.abc import Mapping
from typing import Any

import astropy.constants as const
import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    ForeignOutput,
    Parameter,
    Spectrum,
    TransformationError,
    realise,
    registered_realisations,
)
from ampere.inference import (
    BlackjaxEngine,
    DynestyEngine,
    EmceeEngine,
    EngineError,
    NUTSEngine,
    VIEngine,
    ZeusEngine,
    optimise,
)
from ampere.inference._blackjax import supported_backends as blackjax_backends

from .composition import DatasetSpec, NoiseKind, build_likelihood
from .protocol import (
    ConformanceBackend,
    CovarianceSpec,
    ForeignPieces,
    KernelFamily,
    SolverKind,
    Tolerances,
)

GRID = np.geomspace(20.0, 400.0, 16)
REFERENCE = 250.0
TRUTH = {"temperature": 60.0, "scale": 2.0}
SIGMA = 0.05
#: Inside the priors, at three temperatures.
POINTS = (TRUTH, {"temperature": 35.0, "scale": 0.8}, {"temperature": 90.0, "scale": 3.5})
#: The explicit steps: kelvin, and Jy.
STEP = {"temperature": 1e-4, "scale": 1e-5}

_H_OVER_K = float((const.h / const.k_B).to_value(u.s * u.K))
_C = float(const.c.to_value(u.micron * u.Hz))


def _planck_shape(wavelength: Any, temperature: Any) -> Any:
    frequency = _C / wavelength
    return frequency**3 / np.expm1(_H_OVER_K * frequency / temperature)


def blackbody(wavelength: Any, temperature: float, scale: float) -> np.ndarray:
    """The shipped ``BlackBody``'s flux form, in numpy: Jy, normalised at 250 micron."""
    if temperature > 1e4:
        raise ArithmeticError("the table stops at 10,000 K")
    shape = _planck_shape(wavelength, temperature)
    return scale * shape / _planck_shape(REFERENCE, temperature)


def blackbody_stack(wavelength: Any, temperature: Any, scale: Any) -> np.ndarray:
    """:func:`blackbody` for ``(n,)`` values at once, ``(n, wavelength)`` out."""
    kelvin = np.asarray(temperature)[:, None]
    shape = _planck_shape(wavelength, kelvin) / _planck_shape(REFERENCE, kelvin)
    return np.asarray(scale)[:, None] * shape


def blackbody_jacobian(wavelength: Any, temperature: float, scale: float) -> Mapping[str, Any]:
    """The closed-form derivatives of :func:`blackbody`."""

    def slope(grid: Any) -> Any:  # d ln(1 / expm1(x)) / dT
        x = _H_OVER_K * _C / grid / temperature
        return x / temperature / -np.expm1(-x)

    flux = blackbody(wavelength, temperature, scale)
    return {
        "temperature": flux * (slope(wavelength) - slope(REFERENCE)),
        "scale": flux / scale,
    }


def priors() -> dict[str, Any]:
    return {"temperature": st.uniform(20.0, 80.0), "scale": st.uniform(0.1, 5.0)}


@pytest.fixture
def pieces(backend: ConformanceBackend) -> ForeignPieces:
    if not backend.capabilities.foreign:
        pytest.skip(f"the {backend.name!r} fixture declares no foreign model")
    return backend.foreign()


@pytest.fixture
def realised(backend: ConformanceBackend, pieces: ForeignPieces) -> ForeignPieces:
    """*pieces*, on a fixture with a native path."""
    if backend.name not in registered_realisations():
        pytest.skip(f"the {backend.name!r} backend registers no realisation (inference.md §10a)")
    return pieces


def foreign(pieces: ForeignPieces, fn: Any = blackbody, **kwargs: Any) -> Any:
    return pieces.foreign_model(
        fn,
        output=ForeignOutput(GRID),
        parameters=[
            Parameter("temperature", priors()["temperature"], unit=u.K),
            Parameter("scale", priors()["scale"], unit=u.Jy),
        ],
        **kwargs,
    )


def native(pieces: ForeignPieces) -> Any:
    return pieces.black_body(GRID, **priors())


def problem(backend: ConformanceBackend, model: Any, *, gp: bool = False) -> FittingProblem:
    rng = np.random.default_rng(20261224)
    observed = Spectrum(
        GRID * u.micron,
        (blackbody(GRID, **TRUTH) + rng.normal(0.0, SIGMA, GRID.size)) * u.Jy,
        uncertainty=np.full(GRID.size, SIGMA) * u.Jy,
    )
    spec = (
        DatasetSpec(
            noise=NoiseKind.GP,
            covariance=CovarianceSpec(family=KernelFamily.MATERN32),
            solver=SolverKind.DENSE,
        )
        if gp
        else DatasetSpec()
    )
    likelihood = build_likelihood(backend, spec, observed)
    return FittingProblem(model, [Dataset(observed, likelihood=likelihood)], seed=5)


def positions(target: FittingProblem, count: int = 5) -> np.ndarray:
    rng = np.random.default_rng(3)
    draws = [target.parameters.pack(target.sample_prior(rng)) for _ in range(count)]
    return np.stack([target.unconstrain(theta) for theta in draws])


# -- (a) the flux and the density -------------------------------------------


class TestAgainstTheNativeModel:
    @pytest.mark.parametrize("kwargs", [{}, {"vectorised": True}], ids=["scalar", "vectorised"])
    def test_the_flux(
        self,
        backend: ConformanceBackend,
        pieces: ForeignPieces,
        tolerances: Tolerances,
        kwargs: dict[str, Any],
    ) -> None:
        fn = blackbody_stack if kwargs else blackbody
        model, shipped = foreign(pieces, fn, **kwargs), native(pieces)
        for values in POINTS:
            expected = backend.to_numpy(shipped(**values).single().values)
            np.testing.assert_allclose(
                backend.to_numpy(model(**values).single().values), expected, rtol=tolerances.exact
            )
            np.testing.assert_allclose(
                backend.to_numpy(model.native_flux("default", values)),
                expected,
                rtol=tolerances.exact,
            )

    @pytest.mark.parametrize("gp", [False, True], ids=["independent", "gp"])
    def test_the_density_on_both_paths(
        self, backend: ConformanceBackend, realised: ForeignPieces, gp: bool
    ) -> None:
        mine = problem(backend, foreign(realised), gp=gp)
        theirs = problem(backend, native(realised), gp=gp)
        assert mine.backend == backend.name
        assert not mine.foreign_parts, "a ForeignModel is the backend's own piece"
        density = realise(mine)
        close = backend.capabilities.tolerances.cross_backend
        for y in positions(mine):
            expected = theirs.log_prob_unconstrained(y)
            assert mine.log_prob_unconstrained(y) == pytest.approx(expected, rel=close)
            assert float(density.log_prob_unconstrained(y)) == pytest.approx(expected, rel=close)


# -- (b) the batched density --------------------------------------------------


class TestTheBatchedDensity:
    @pytest.mark.parametrize("vectorised", [False, True])
    def test_a_stack_agrees_and_crosses_once(
        self, backend: ConformanceBackend, realised: ForeignPieces, vectorised: bool
    ) -> None:
        calls: list[int] = []

        def counted(wavelength: Any, temperature: Any, scale: Any) -> np.ndarray:
            calls.append(int(np.size(temperature)))
            fn = blackbody_stack if vectorised else blackbody
            return fn(wavelength, temperature, scale)

        model = foreign(realised, counted, vectorised=vectorised, version="counted")
        mine = problem(backend, model, gp=True)
        assert mine.batchable
        lowered: Any = realise(mine)
        stack = positions(mine, 6)
        expected = [
            problem(backend, native(realised), gp=True).log_prob_unconstrained(y) for y in stack
        ]
        calls.clear()
        found = backend.to_numpy(lowered.log_prob_unconstrained_batched(stack))
        np.testing.assert_allclose(
            found, expected, rtol=backend.capabilities.tolerances.cross_backend
        )
        # The callable is what the flag describes: one call, or one per row.
        assert calls == ([6] if vectorised else [1] * 6)


# -- (c) the gradient-free engines ---------------------------------------------


def _emcee(target: FittingProblem) -> Any:
    return EmceeEngine(target, walkers=12).run(300, burn_in=100)


def _zeus(target: FittingProblem) -> Any:
    return ZeusEngine(target, walkers=12).run(150, burn_in=50)


def _dynesty(target: FittingProblem) -> Any:
    return DynestyEngine(target, live_points=100).run()


ENGINES = {"emcee": _emcee, "zeus": _zeus, "dynesty": _dynesty}


@pytest.mark.parametrize("engine", sorted(ENGINES))
def test_every_gradient_free_engine_agrees(
    backend: ConformanceBackend, pieces: ForeignPieces, engine: str
) -> None:
    if engine == "zeus" and importlib.util.find_spec("zeus") is None:
        pytest.skip("zeus is not installed")
    runs = []
    for model in (foreign(pieces), native(pieces)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            runs.append(ENGINES[engine](problem(backend, model)))
    mine, theirs = runs
    # The native path wherever the backend has one: the flag is what admits it.
    assert mine.attrs["ampere_realised"] == int(backend.name in registered_realisations())
    for name in TRUTH:
        left = np.asarray(mine["posterior"][f"model.{name}"])
        right = np.asarray(theirs["posterior"][f"model.{name}"])
        assert abs(left.mean() - right.mean()) < 0.4 * right.std(), name
        assert left.std() == pytest.approx(right.std(), rel=0.35), name


# -- (d) the refusals ------------------------------------------------------------


def _needs_blackjax(backend: ConformanceBackend) -> None:
    if backend.name not in blackjax_backends():
        pytest.skip(f"blackjax does not run on the {backend.name!r} backend")
    if importlib.util.find_spec("blackjax") is None:
        pytest.skip("blackjax is not installed")


class TestWithoutAJacobian:
    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine, BlackjaxEngine])
    def test_the_gradient_engines_refuse(
        self, backend: ConformanceBackend, realised: ForeignPieces, engine: type
    ) -> None:
        if engine is BlackjaxEngine:
            _needs_blackjax(backend)
        target = problem(backend, foreign(realised))
        assert target.differentiable is False
        with pytest.raises(EngineError, match="ForeignModel"):
            engine(target)

    def test_a_gradient_taken_by_hand_is_refused(
        self, backend: ConformanceBackend, realised: ForeignPieces
    ) -> None:
        target = problem(backend, foreign(realised))
        with pytest.raises(TransformationError, match="no Jacobian was declared"):
            realised.gradient(realise(target).log_prob_unconstrained, positions(target, 1)[0])


# -- (e) the declared Jacobians ---------------------------------------------------

JACOBIANS: dict[str, tuple[dict[str, Any], float]] = {
    "finite-difference": ({"jacobian": "finite-difference", "step": STEP}, 1e-3),
    "user": ({"jacobian": blackbody_jacobian}, 1e-8),
}


@pytest.mark.parametrize("kind", sorted(JACOBIANS))
class TestWithAJacobian:
    def test_the_gradient(
        self, backend: ConformanceBackend, realised: ForeignPieces, kind: str
    ) -> None:
        kwargs, rtol = JACOBIANS[kind]
        mine = problem(backend, foreign(realised, **kwargs), gp=True)
        theirs = problem(backend, native(realised), gp=True)
        assert mine.differentiable is True
        for y in positions(mine):
            np.testing.assert_allclose(
                realised.gradient(realise(mine).log_prob_unconstrained, y),
                realised.gradient(realise(theirs).log_prob_unconstrained, y),
                rtol=rtol,
                atol=1e-6,
            )

    def test_nuts(self, backend: ConformanceBackend, realised: ForeignPieces, kind: str) -> None:
        target = problem(backend, foreign(realised, **JACOBIANS[kind][0]))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = NUTSEngine(target).run(draws=150, warmup=150, chains=1)
        for name, truth in TRUTH.items():
            draws = np.asarray(run["posterior"][f"model.{name}"])
            assert abs(draws.mean() - truth) < 5.0 * draws.std(), name

    def test_vi(self, backend: ConformanceBackend, realised: ForeignPieces, kind: str) -> None:
        target = problem(backend, foreign(realised, **JACOBIANS[kind][0]))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = VIEngine(target).run(draws=200, steps=600)
        assert np.all(np.isfinite(np.asarray(run["posterior"]["model.temperature"])))


def test_blackjax_runs_through_a_jacobian(
    backend: ConformanceBackend, realised: ForeignPieces
) -> None:
    _needs_blackjax(backend)
    target = problem(backend, foreign(realised, **JACOBIANS["user"][0]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        run = BlackjaxEngine(target).run(draws=1000)
    for name, truth in TRUTH.items():
        draws = np.asarray(run["posterior"][f"model.{name}"])
        assert abs(draws.mean() - truth) < 5.0 * draws.std(), name


def test_the_mode_and_its_covariance(backend: ConformanceBackend, realised: ForeignPieces) -> None:
    """``optimise`` differentiates it once and takes the Hessian by differences."""
    mine = optimise(
        problem(backend, foreign(realised, **JACOBIANS["finite-difference"][0])), method="map"
    )
    theirs = optimise(problem(backend, native(realised)), method="map")
    np.testing.assert_allclose(mine.unconstrained, theirs.unconstrained, atol=1e-3)
    np.testing.assert_allclose(mine.covariance, theirs.covariance, rtol=2e-2)


# -- (f) provenance ------------------------------------------------------------------


def test_provenance_names_the_callable(backend: ConformanceBackend, pieces: ForeignPieces) -> None:
    from ampere.results import provenance_attrs

    attrs = provenance_attrs(problem(backend, foreign(pieces)))
    recorded = json.loads(attrs["ampere_foreign_callables"])["model"]["foreign"]
    assert recorded["callable"].endswith("test_foreign_model.blackbody")
    assert len(recorded["source_hash"]) == 64
    assert recorded["gradient"] == "none"
    other = provenance_attrs(problem(backend, foreign(pieces, version="2")))
    assert other["ampere_model_hash"] != attrs["ampere_model_hash"]
    shipped = provenance_attrs(problem(backend, native(pieces)))
    assert "ampere_foreign_callables" not in shipped
