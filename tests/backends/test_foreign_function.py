"""The foreign function's crossing on each native backend (W8.0).

The conformance rows hold a whole foreign model to the native one; these pin
the primitive: nested maps, array arguments, an output shape of its own, and
which derivatives exist.
"""

from __future__ import annotations

import dataclasses
import importlib
import importlib.util
import pickle
import warnings
from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    ForeignDerivativeError,
    GaussianFamily,
    Likelihood,
    Parameter,
    Spectrum,
)
from ampere.inference import EngineError, NUTSEngine, VIEngine

GRID = np.array([1.0, 2.0, 4.0])


def surface(grid: Any, norm: float, coefficients: Any) -> Any:
    """``(grid, 2)`` out: a shape of its own, a scalar and an array in."""
    return norm * np.stack([grid * coefficients[0], grid**2 * coefficients[1] ** 2], axis=-1)


def fussy(grid: Any, norm: float) -> Any:
    if norm < 0:
        raise ArithmeticError("negative")
    return norm * grid


@dataclasses.dataclass(frozen=True)
class Namespace:
    name: str
    module: Any
    grad: Callable[..., Any]
    vmap: Callable[..., Any]
    asarray: Callable[[Any], Any]


@pytest.fixture(params=["jax", "torch"])
def native(request: pytest.FixtureRequest) -> Namespace:
    if importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    module = importlib.import_module(f"ampere.backends.{request.param}")
    if request.param == "jax":
        import jax

        module.configure_x64()
        return Namespace("jax", module, jax.grad, jax.vmap, jax.numpy.asarray)
    import torch

    return Namespace("torch", module, torch.func.grad, torch.func.vmap, torch.as_tensor)


def two_channel(native: Namespace, **kwargs: Any) -> Any:
    return native.module.ForeignFunction(
        surface, ["norm", "coefficients"], shape=(GRID.size, 2), **kwargs
    )


def test_a_nested_map_agrees_with_the_loop(native: Namespace) -> None:
    call = two_channel(native)
    grid = native.asarray(GRID)
    norms, rows = np.array([1.0, 2.0]), np.arange(1.0, 7.0).reshape(3, 2)
    inner = (
        native.vmap(lambda n, c: call(grid, {"norm": n, "coefficients": c}), in_dims=(None, 0))
        if native.name == "torch"
        else native.vmap(lambda n, c: call(grid, {"norm": n, "coefficients": c}), in_axes=(None, 0))
    )
    outer = (
        native.vmap(inner, in_dims=(0, None))
        if native.name == "torch"
        else native.vmap(inner, in_axes=(0, None))
    )
    found = np.asarray(outer(native.asarray(norms), native.asarray(rows)))
    expected = np.array([[surface(GRID, n, c) for c in rows] for n in norms])
    np.testing.assert_allclose(found, expected)


def test_the_gradient_under_a_map(native: Namespace) -> None:
    call = two_channel(native, jacobian="finite-difference", step=1e-6)
    grid = native.asarray(GRID)

    def total(c: Any) -> Any:
        return (call(grid, {"norm": 2.0, "coefficients": c}) ** 2).sum()

    rows = np.array([[1.0, 0.5], [0.3, 2.0]])
    found = np.asarray(native.vmap(native.grad(total))(native.asarray(rows)))
    # total = 4 (a^2 S2 + b^4 S4)
    expected = np.stack(
        [8.0 * rows[:, 0] * (GRID**2).sum(), 16.0 * rows[:, 1] ** 3 * (GRID**4).sum()], axis=-1
    )
    np.testing.assert_allclose(found, expected, rtol=1e-4)

    def shared(n: Any) -> Any:  # one value read by every row of a map
        stack = native.vmap(lambda c: call(grid, {"norm": n, "coefficients": c}))
        return stack(native.asarray(rows)).sum()

    slope = float(native.grad(shared)(native.asarray(np.array(2.0))))
    assert slope == pytest.approx(sum(surface(GRID, 1.0, c).sum() for c in rows), rel=1e-6)


def test_the_derivatives_that_do_not_exist_are_refused_by_name(native: Namespace) -> None:
    grid, norm = native.asarray(GRID), native.asarray(np.array(2.0))
    bare = native.module.ForeignFunction(fussy, ["norm"])
    sloped = native.module.ForeignFunction(fussy, ["norm"], jacobian="finite-difference", step=1e-6)
    assert (bare.DIFFERENTIABLE, sloped.DIFFERENTIABLE) == (False, True)

    def first(call: Any) -> Any:
        return lambda n: (call(grid, {"norm": n}) ** 2).sum()

    with pytest.raises(ForeignDerivativeError, match="no Jacobian was declared"):
        native.grad(first(bare))(norm)
    with pytest.raises(ForeignDerivativeError, match="Hessian"):
        native.grad(native.grad(first(sloped)))(norm)
    # The trap: a fitted redshift applied to the grid would lose its gradient.
    with pytest.raises(ForeignDerivativeError, match="with respect to its grid"):
        native.grad(lambda z: sloped(grid / (1 + z), {"norm": 2.0}).sum())(norm)


def test_the_native_part_carries_its_own_gradient(native: Namespace) -> None:
    """No Jacobian is needed where nothing foreign is being differentiated."""
    bare = native.module.ForeignFunction(fussy, ["norm"])
    grid = native.asarray(GRID)
    slope = native.grad(lambda m: (m * bare(grid, {"norm": 3.0})).sum())(
        native.asarray(np.array(1.0))
    )
    assert float(slope) == pytest.approx(3.0 * GRID.sum())


def test_failures(native: Namespace) -> None:
    grid = native.asarray(GRID)
    named = native.module.ForeignFunction(fussy, ["norm"], failures=(ArithmeticError,))
    stack = native.asarray(np.array([1.0, -1.0]))
    found = np.asarray(native.vmap(lambda n: named(grid, {"norm": n}))(stack))
    np.testing.assert_allclose(found[0], GRID)
    assert np.isnan(found[1]).all()
    with pytest.raises(ArithmeticError):
        native.module.ForeignFunction(fussy, ["norm"])(grid, {"norm": -1.0})


def test_it_pickles(native: Namespace) -> None:
    call = pickle.loads(pickle.dumps(two_channel(native)))
    found = call(native.asarray(GRID), {"norm": 1.0, "coefficients": np.array([1.0, 2.0])})
    np.testing.assert_allclose(np.asarray(found), surface(GRID, 1.0, np.array([1.0, 2.0])))


def scribbled(grid: Any, norm: float, offset: float) -> Any:
    """:func:`line`, by way of its own input array, as a Fortran routine may."""
    grid *= 2.0
    return norm * grid / 2.0 + offset


def line(grid: Any, norm: float, offset: float) -> Any:
    return norm * grid + offset


def scribbled_stack(grid: Any, norm: Any, offset: Any) -> Any:
    grid *= 2.0
    return norm[:, None] * grid / 2.0 + offset[:, None]


@pytest.mark.parametrize("vectorised", [False, True])
def test_a_routine_that_writes_to_its_grid(native: Namespace, vectorised: bool) -> None:
    grid = native.asarray(GRID)
    stack = native.asarray(np.array([1.0, 2.0, 3.0]))
    results = []
    for fn, kwargs in (
        (scribbled_stack if vectorised else scribbled, {"vectorised": vectorised}),
        (line, {}),
    ):
        call = native.module.ForeignFunction(
            fn, ["norm", "offset"], jacobian="finite-difference", step=1e-6, **kwargs
        )

        def total(pair: Any, call: Any = call) -> Any:
            return (call(grid, {"norm": pair[0], "offset": pair[1]}) ** 2).sum()

        pairs = native.asarray(np.array([[1.0, 0.5], [2.0, -0.5]]))
        results.append(
            [
                np.asarray(found)
                for found in (
                    call(grid, {"norm": 2.0, "offset": 0.5}),
                    native.vmap(lambda n, call=call: call(grid, {"norm": n, "offset": 0.5}))(stack),
                    native.grad(total)(pairs[0]),
                    native.vmap(native.grad(total))(pairs),
                )
            ]
        )
    for found, expected in zip(*results, strict=True):
        np.testing.assert_allclose(found, expected, rtol=1e-7)


def test_a_callable_that_reuses_its_output_buffer(native: Namespace) -> None:
    buffer = np.empty((2, GRID.size))

    def reused(grid: Any, norm: Any) -> Any:
        return np.multiply(norm[:, None], grid, out=buffer)

    call = native.module.ForeignFunction(
        reused, ["norm"], vectorised=True, jacobian="finite-difference", step=1e-6, version="t"
    )
    grid = native.asarray(GRID)
    batched = native.vmap(lambda n: call(grid, {"norm": n}))
    first = batched(native.asarray(np.array([1.0, 2.0])))
    batched(native.asarray(np.array([5.0, 6.0])))
    np.testing.assert_allclose(np.asarray(first), np.stack([GRID, 2.0 * GRID]))
    slope = native.vmap(native.grad(lambda n: call(grid, {"norm": n}).sum()))
    found = np.asarray(slope(native.asarray(np.array([1.0, 2.0]))))
    np.testing.assert_allclose(found, GRID.sum(), rtol=1e-6)


def test_an_integer_grid_does_not_truncate_the_arguments(native: Namespace) -> None:
    call = native.module.ForeignFunction(fussy, ["norm"])
    found = np.asarray(call(native.asarray(np.array([1, 2, 4])), {"norm": 0.5}))
    assert found.dtype == np.float64
    np.testing.assert_allclose(found, [0.5, 1.0, 2.0])


def shallow(grid: Any, norm: float) -> Any:
    return norm * grid**0.37


@pytest.mark.parametrize("step", [1e-3, 1e-5])
def test_a_float32_problem_keeps_the_difference_in_float64(step: float) -> None:
    """torch only: a jax problem is float64 throughout."""
    torch = pytest.importorskip("torch")
    module = importlib.import_module("ampere.backends.torch")
    call = module.ForeignFunction(shallow, ["norm"], jacobian="finite-difference", step=step)
    grid = torch.tensor(GRID, dtype=torch.float32)
    norm = torch.tensor(60.1, dtype=torch.float32, requires_grad=True)
    call(grid, {"norm": norm}).sum().backward()
    assert float(norm.grad) == pytest.approx((GRID**0.37).sum(), rel=1e-6)


def _held(native: Namespace, stated: bool | None = None, **kwargs: Any) -> FittingProblem:
    """A user's model holding a routine, whose author may have forgotten the flag."""

    class Holder(native.module.PortableModel):
        def __init__(self) -> None:
            super().__init__(GRID)
            self.register_parameter(Parameter("norm", st.uniform(0.0, 5.0)))
            self.routine = self.FOREIGN(fussy, ["norm"], **kwargs)
            if stated is not None:
                self.DIFFERENTIABLE = stated

        def _flux(self, grid: Any, context: Any) -> Any:
            return self.routine(grid, context)

    observed = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
    likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
    return FittingProblem(Holder(), [Dataset(observed, likelihood=likelihood)])


def test_a_model_holding_a_routine_without_a_jacobian_is_not_differentiable(
    native: Namespace,
) -> None:
    forgotten = _held(native)
    assert forgotten.differentiable is False
    for engine in (NUTSEngine, VIEngine):
        with pytest.raises(EngineError, match="Holder"):
            engine(forgotten)
    assert _held(native, jacobian="finite-difference", step=1e-6).differentiable is True
    # Its arguments may all be held fixed: that is declared, and not by the flag.
    assert _held(native, stated=True).differentiable is False
    assert _held(native, fixed_arguments=True).differentiable is True


def table(grid: Any, norm: float) -> Any:
    if not 0.0 <= norm <= 4.0:
        raise ValueError(f"norm={norm} is outside the table")
    return norm * grid


def test_a_step_out_of_the_support(native: Namespace) -> None:
    """At an upper bound a negative step stays inside; a positive one leaves it."""

    def slope(step: float) -> float:
        call = native.module.ForeignFunction(
            table, ["norm"], jacobian="finite-difference", step=step, failures=(ValueError,)
        )
        total = native.grad(lambda n: call(native.asarray(GRID), {"norm": n}).sum())
        return float(total(native.asarray(np.array(4.0))))

    assert slope(-1e-3) == pytest.approx(GRID.sum(), rel=1e-9)
    assert np.isnan(slope(1e-3))


def float32_inside(grid: Any, norm: float) -> Any:
    """A float64 result computed in float32, which a step of 1e-9 cannot move."""
    return (np.float32(norm) * grid.astype(np.float32)).astype(np.float64)


def far_off(grid: Any, norm: float) -> Any:
    return (norm - 1e12) * grid


def cliff(grid: Any, norm: float) -> Any:
    return norm * grid if norm < 0.8 else np.full(grid.shape, 1e308)


def edge(grid: Any, norm: float) -> Any:
    return norm * grid if norm < 0.8 else np.full(grid.shape, np.nan)


def _differenced(native: Namespace, fn: Any, step: float) -> Any:
    return native.module.ForeignFunction(fn, ["norm"], jacobian="finite-difference", step=step)


def _slope(native: Namespace, call: Any, at: float) -> float:
    total = native.grad(lambda n: call(native.asarray(GRID), {"norm": n}).sum())
    return float(total(native.asarray(np.array(at))))


def _raised(native: Namespace) -> Any:
    """What reaches the user: jax wraps a callback's exception in its own, torch does not."""
    if native.name == "torch":
        return ForeignDerivativeError
    import jax

    return (ForeignDerivativeError, jax.errors.JaxRuntimeError)


def _fit(native: Namespace, fn: Any, step: float, prior: Any, start: float) -> Any:
    """A short NUTS run from *start*, on data at ``norm = 1``."""
    model = native.module.ForeignModel(
        fn,
        output=GRID,
        parameters=[Parameter("norm", prior)],
        jacobian="finite-difference",
        step=step,
    )
    observed = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
    likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
    problem = FittingProblem(model, [Dataset(observed, likelihood=likelihood)], seed=1)
    initial = np.full((2, 1), start)
    return NUTSEngine(problem).run(draws=20, warmup=20, chains=2, initial=initial)


def _unresponsive(caught: Any) -> list[str]:
    return [str(w.message) for w in caught if "did not respond" in str(w.message)]


class TestAStepTheRoutineCannotUse:
    def test_a_silent_zero_warns_once(self, native: Namespace) -> None:
        call = _differenced(native, float32_inside, 1e-9)
        with pytest.warns(UserWarning, match="ampere: .*'norm'.*larger step=") as caught:
            assert _slope(native, call, 1.5) == 0.0
            assert _slope(native, call, 1.5) == 0.0
        assert len(_unresponsive(caught)) == 1

    def test_a_step_below_the_rounding_raises(self, native: Namespace) -> None:
        with pytest.raises(_raised(native), match=r"'norm': at 1000000000000\.0"):
            _slope(native, _differenced(native, far_off, 1e-5), 1e12)

    def test_a_non_finite_difference_raises(self, native: Namespace) -> None:
        with pytest.raises(_raised(native), match=r"not finite at 0\.6 with the step 0\.3"):
            _slope(native, _differenced(native, cliff, 0.3), 0.6)

    def test_a_routine_that_returns_nan_makes_the_slope_nan(self, native: Namespace) -> None:
        call = _differenced(native, edge, 0.3)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert np.isnan(_slope(native, call, 0.6))
            assert _slope(native, call, 0.4) == pytest.approx(GRID.sum())

    def test_nuts_warns_once_and_not_once_per_leapfrog_step(self, native: Namespace) -> None:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _fit(native, float32_inside, 1e-9, st.uniform(0.5, 1.0), 1.1)
        assert len(_unresponsive(caught)) == 1

    @pytest.mark.parametrize(
        ("fn", "step", "prior", "start", "match"),
        [
            (far_off, 1e-5, st.uniform(1e12, 5.0), 1e12 + 1.0, "larger step= for 'norm'"),
            # Sound at the start: the fault is met part way through a trajectory.
            # The cliff is inside the prior, which a ForeignModel's step does not leave (W8.21).
            (cliff, 0.3, st.uniform(0.0, 1.0), 0.2, "'norm' is not finite at 0"),
        ],
        ids=["lost", "not-finite"],
    )
    def test_nuts_stops_with_the_cause(
        self, native: Namespace, fn: Any, step: float, prior: Any, start: float, match: str
    ) -> None:
        """Not swallowed, and not a rejected step; the original message survives any wrapping."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(_raised(native), match=match) as caught:
                _fit(native, fn, step, prior, start)
        assert "ForeignFunction" in str(caught.value)
        assert "jacobian=" in str(caught.value)
