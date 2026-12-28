"""``executor=`` through each backend's crossing (W8.22), and beside W8.20's hold.

``tests/core/test_foreign_executor.py`` pins the host's half, which is one implementation.
These rows are a gradient's and a fit's view of it. The hold on a nested ``ForeignModel``
whose parameters are all fixed is taken on the thread that dispatches the calls, above the
pool, so it must refuse here exactly what it refuses without one.
"""

from __future__ import annotations

import importlib
import importlib.util
import random
import time
import warnings
from collections.abc import Callable, Iterator
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    ForeignCallLostError,
    GaussianFamily,
    Likelihood,
    Parameter,
    ProcessExecutor,
    Spectrum,
    ThreadExecutor,
    TransformationError,
)
from ampere.core.foreign_pool import map_rows
from ampere.inference import EmceeEngine, EngineError, NUTSEngine, VIEngine

GRID = np.array([1.0, 2.0, 4.0, 8.0])
NAMES = ["norm", "index"]
KINDS = ["finite-difference", "central-difference"]


def law(grid: Any, norm: float, index: float) -> Any:
    time.sleep(random.random() * 0.002)
    return norm * grid**index


def line(grid: Any, norm: float, index: float) -> Any:
    return norm * grid**index


def subnormal(grid: Any, norm: float, index: float) -> Any:
    """-720 or the floor, by whether the processor keeps numbers below 1e-308."""
    with np.errstate(divide="ignore"):
        return norm * np.maximum(np.log(np.exp(-720.0 * grid**0)), -1000.0) + index


def level(grid: Any, value: float) -> Any:
    return np.full(grid.shape, value)


def lost(grid: Any, norm: float, index: float) -> Any:
    if norm != 1.0:
        time.sleep(1.0)
    return norm * grid


@pytest.fixture(scope="module")
def processes() -> Iterator[ProcessExecutor]:
    with ProcessExecutor(2) as pool:
        yield pool


@pytest.fixture(params=["thread", "process"])
def executor(request: pytest.FixtureRequest) -> Any:
    return ThreadExecutor(2) if request.param == "thread" else request.getfixturevalue("processes")


def load(name: str) -> Any:
    if name == "reference":
        return importlib.import_module("ampere.core")
    if importlib.util.find_spec(name) is None:
        pytest.skip(f"needs ampere[{name}]")
    module = importlib.import_module(f"ampere.backends.{name}")
    if name == "jax":
        module.configure_x64()
    return module


@pytest.fixture(params=["reference", "jax", "torch"])
def backend(request: pytest.FixtureRequest) -> str:
    load(request.param)
    return request.param


@pytest.fixture(params=["jax", "torch"])
def native(request: pytest.FixtureRequest) -> str:
    load(request.param)
    return request.param


def value_and_slope(backend: str, fn: Any, theta: np.ndarray, **kwargs: Any) -> tuple[Any, Any]:
    """Of a batch of parameter sets, by the backend's own maps, compiled where it compiles."""
    call = load(backend).ForeignFunction(fn, NAMES, **kwargs)
    if backend == "reference":
        ranks, arrays = (1, 0, 0), (GRID[None], *theta.T)
        value = call.host_values(ranks, *arrays)
        return value, np.stack(call.host_jacobian(ranks, (True, True), value, *arrays), axis=-1)
    if backend == "jax":
        import jax

        points = jax.numpy.asarray(GRID)

        def one(row: Any) -> Any:
            return call(points, {"norm": row[0], "index": row[1]})

        rows = jax.numpy.asarray(theta)
        both = jax.jit(jax.vmap(one)), jax.jit(jax.vmap(jax.jacrev(one)))
        return np.asarray(both[0](rows)), np.asarray(both[1](rows))
    import torch

    points = torch.as_tensor(GRID)

    def one(row: Any) -> Any:
        return call(points, {"norm": row[0], "index": row[1]})

    rows = torch.as_tensor(theta)
    slope = torch.func.vmap(torch.func.jacrev(one))(rows)
    return torch.func.vmap(one)(rows).numpy(), slope.numpy()


class TestTheNumbers:
    @pytest.mark.parametrize("kind", KINDS)
    @pytest.mark.parametrize("count", [1, 3])
    def test_bit_for_bit_the_serial_loop_s(
        self, backend: str, executor: Any, kind: str, count: int
    ) -> None:
        theta = np.random.default_rng(1).uniform(0.5, 1.5, (count, 2))
        found, wanted = (
            value_and_slope(backend, law, theta, jacobian=kind, step=1e-5, executor=pool)
            for pool in (executor, None)
        )
        for one, other in zip(found, wanted, strict=True):
            assert np.isfinite(one).all()
            np.testing.assert_array_equal(one, other, strict=True)

    def test_the_processor_s_mode_goes_with_the_call(self, backend: str, executor: Any) -> None:
        """XLA flushes subnormals to zero in a callback; a worker process, left alone, does not."""
        theta = np.array([[1.0, 0.5], [2.0, 0.5]])
        found, wanted = (
            value_and_slope(backend, subnormal, theta, jacobian=KINDS[0], step=1e-3, executor=pool)
            for pool in (executor, None)
        )
        np.testing.assert_array_equal(found[0], wanted[0])
        np.testing.assert_array_equal(found[1], wanted[1])

    def test_a_lost_worker_stops_the_gradient(self, backend: str) -> None:
        with ProcessExecutor(2, timeout=0.3) as pool:
            with pytest.raises(raised(backend), match="gave no result for row 0 of 2"):
                value_and_slope(
                    backend,
                    lost,
                    np.array([[1.0, 0.5]]),
                    jacobian=KINDS[0],
                    step=1e-3,
                    failures=[Exception],
                    executor=pool,
                )


def raised(backend: str) -> Any:
    """What reaches the user: jax wraps a callback's exception, in one of two types."""
    if backend != "jax":
        return ForeignCallLostError
    import jax

    return (ForeignCallLostError, jax.errors.JaxRuntimeError, ValueError)


def refused(native: str) -> Any:
    if native != "jax":
        return TransformationError
    import jax

    return (TransformationError, jax.errors.JaxRuntimeError, ValueError)


def problem(model: Any, module: Any) -> FittingProblem:
    data = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(4, 0.1) * u.Jy)
    noise = Likelihood(GaussianFamily(), module.IndependentNoise())
    return FittingProblem(model, [Dataset(data, likelihood=noise)], seed=1)


def fitted(native: str, executor: Any) -> FittingProblem:
    module = load(native)
    parameters = [Parameter("norm", st.uniform(0.5, 1.0)), Parameter("index", st.norm(1.0, 0.3))]
    model = module.ForeignModel(
        line,
        output=GRID,
        parameters=parameters,
        jacobian=KINDS[1],
        step=1e-5,
        executor=executor,
    )
    return problem(model, module)


SHORT: dict[Any, dict[str, int]] = {
    NUTSEngine: {"draws": 8, "warmup": 8, "chains": 1},
    VIEngine: {"draws": 8, "steps": 8},
}


@pytest.mark.parametrize("engine", list(SHORT))
def test_a_fit_is_the_serial_fit(native: str, executor: Any, engine: Any) -> None:
    """The two runs are made here and now, so that nothing hangs on one machine's draws."""
    runs = []
    for pool in (executor, None):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            runs.append(engine(fitted(native, pool)).run(**SHORT[engine]))
    one, other = (run["posterior"].to_dataset() for run in runs)
    assert one.equals(other)


def cut(native: str, value: Any) -> Any:
    if native == "jax":
        import jax

        return jax.lax.stop_gradient(value)
    import torch

    return torch.as_tensor(value).detach()


def stacked(native: str, one: Callable[[Any], Any], values: list[Any]) -> Any:
    """*one* mapped over *values*, summed: one crossing, with a row for each."""
    if native == "jax":
        import jax

        return jax.vmap(one)(jax.numpy.stack([jax.numpy.asarray(v) for v in values])).sum(axis=0)
    import torch

    rows = [torch.as_tensor(v, dtype=torch.float64) for v in values]
    return torch.func.vmap(one)(torch.stack(rows)).sum(dim=0)


def nested(
    native: str, executor: Any, *, moving: bool, declared: bool, several: bool
) -> FittingProblem:
    """A native line over a routine that has no derivative, called with 0.5 or the free norm.

    It is a ``ForeignModel`` with every parameter fixed, which W8.20 holds, or a function
    declared ``fixed_arguments=True``. With *several* rows the call does reach the pool.
    """
    module = load(native)

    class Sum(module.PortableModel):
        def __init__(self) -> None:
            super().__init__(GRID)
            self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
            if declared:
                self.background = module.ForeignFunction(
                    level, ["value"], fixed_arguments=True, executor=executor
                )
            else:
                self.background = module.ForeignModel(
                    level,
                    output=GRID,
                    parameters=[Parameter("value", value=0.5, fixed=True)],
                    executor=executor,
                )

        def _flux(self, grid: Any, context: Any) -> Any:
            norm = context["norm"]
            routine = self.background if declared else self.background.foreign
            value = cut(native, norm) if moving else 0.5
            if several:
                rows = [0.5, value]
                return norm * grid + stacked(native, lambda v: routine(grid, {"value": v}), rows)
            return norm * grid + routine(grid, {"value": value})

    return problem(Sum(), module)


@pytest.mark.parametrize("engine", list(SHORT))
@pytest.mark.parametrize("several", [False, True], ids=["one row", "several rows"])
@pytest.mark.parametrize("declared", [False, True], ids=["ForeignModel", "fixed_arguments"])
class TestAHeldFunction:
    def test_one_that_does_not_move_runs(
        self,
        native: str,
        executor: Any,
        engine: Any,
        several: bool,
        declared: bool,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        pooled = []

        def counted(*args: Any) -> Any:
            pooled.append(args)
            return map_rows(*args)

        monkeypatch.setattr("ampere.core.foreign.map_rows", counted)
        target = nested(native, executor, moving=False, declared=declared, several=several)
        assert target.differentiable is True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            warnings.filterwarnings("error", message=".*was not called when the density")
            engine(target).run(**SHORT[engine])
        assert bool(pooled) is several

    def test_one_that_moves_and_is_cut_from_the_graph_is_refused(
        self, native: str, executor: Any, engine: Any, several: bool, declared: bool
    ) -> None:
        """Nothing else would show that its slope is missing."""
        said = "fixed_arguments=True" if declared else "to a ForeignModel whose param"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises((EngineError, *_tuple(refused(native))), match=said):
                # Where one call has a row that moves, composing the problem already refuses it.
                target = nested(native, executor, moving=True, declared=declared, several=several)
                assert target.differentiable is True
                engine(target).run(**SHORT[engine])


def _tuple(kinds: Any) -> tuple[Any, ...]:
    return kinds if isinstance(kinds, tuple) else (kinds,)


def test_a_call_that_the_hold_cannot_see_is_still_refused(native: str, executor: Any) -> None:
    """The piece's own thread, or its own compiled helper, and not the function's workers."""
    import concurrent.futures

    target = nested(native, executor, moving=True, declared=False, several=False)
    model = target.models["model"]
    foreign = model.background.foreign

    def call(grid: Any, value: Any) -> Any:
        return foreign(grid, {"value": value})

    if native == "jax":
        import jax

        hidden = jax.jit(call)
    else:

        def hidden(grid: Any, value: Any) -> Any:
            with concurrent.futures.ThreadPoolExecutor(1) as worker:
                return worker.submit(call, grid, value).result()

    kind = type(model)

    class Hidden(kind):
        def _flux(self, grid: Any, context: Any) -> Any:
            return context["norm"] * grid + hidden(grid, cut(native, context["norm"]))

    model.__class__ = Hidden
    fresh = problem(model, load(native))
    for engine in SHORT:
        with pytest.raises(EngineError, match="cannot be checked"):
            engine(fresh)


def test_a_gradient_free_fit(backend: str, executor: Any) -> None:
    """One evaluation is one row, or a stack of walkers; the chain is the serial one's."""
    module = load(backend)
    chains = []
    for pool in (executor, None):
        model = module.ForeignModel(
            line,
            output=GRID,
            parameters=[
                Parameter("norm", st.uniform(0.5, 1.0)),
                Parameter("index", st.norm(1.0, 0.3)),
            ],
            executor=pool,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = EmceeEngine(problem(model, module), walkers=8).run(4, initial="prior")
        chains.append(run["posterior"].to_dataset())
    assert chains[0].equals(chains[1])
