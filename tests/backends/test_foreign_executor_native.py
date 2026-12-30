"""``executor=`` through each backend's crossing (W8.22), and beside W8.20's hold.

``tests/core/test_foreign_executor.py`` pins the host's half, which is one implementation.
These rows are a gradient's and a fit's view of it. The hold on a nested ``ForeignModel``
whose parameters are all fixed is taken on the thread that dispatches the calls, above the
pool, so it must refuse here exactly what it refuses without one.
"""

from __future__ import annotations

import concurrent.futures
import importlib
import importlib.util
import json
import random
import threading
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
    foreign_pool,
    realise,
)
from ampere.core import ForeignFunction as CoreForeignFunction
from ampere.core import ForeignModel as CoreForeignModel
from ampere.core.foreign_pool import map_rows
from ampere.inference import EmceeEngine, EngineError, NUTSEngine, VIEngine

GRID = np.array([1.0, 2.0, 4.0, 8.0])
NAMES = ["norm", "index"]
KINDS = ["finite-difference", "central-difference"]


def law(grid: Any, norm: float, index: float) -> Any:
    time.sleep(random.random() * 0.002)
    return norm * grid**index


def square(grid: Any, value: float) -> Any:
    return np.full(grid.shape, value * value)


# What the routines below call. A worker process has its own, by importing this module.
INNER = CoreForeignModel(
    square, output=GRID, parameters=[Parameter("value", value=0.5, fixed=True)]
).foreign
DECLARED = CoreForeignFunction(square, ["value"], fixed_arguments=True)


def calls_constant(grid: Any, norm: float, aux: float) -> Any:
    return norm * grid + INNER(grid, {"value": 0.5})


def calls_norm(grid: Any, norm: float, aux: float) -> Any:
    return norm * grid + INNER(grid, {"value": norm})


def calls_aux(grid: Any, norm: float, aux: float) -> Any:
    return norm * grid + INNER(grid, {"value": aux})


def calls_aux_away(grid: Any, norm: float, aux: float) -> Any:
    """Nothing to be found at the reference values, where the norm is 1."""
    return norm * grid + (INNER(grid, {"value": aux}) if aux > 1.01 else 1.0)


def calls_declared(grid: Any, norm: float, aux: float) -> Any:
    return norm * grid + DECLARED(grid, {"value": 0.5})


def calls_plain(grid: Any, norm: float, aux: float) -> Any:
    """What the refusal advises: no wrapper inside, and what varies differentiated."""
    return norm * grid + square(grid, norm)


def slope_of(grid: Any, norm: float, aux: float) -> Any:
    return {"norm": grid.copy(), "aux": np.zeros(grid.shape)}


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

    def test_threads_that_were_there_before_take_the_mode_and_give_it_back(self) -> None:
        """One made during the callback is born with XLA's mode, and would show neither."""
        load("jax")

        def warm(barrier: threading.Barrier) -> float:
            barrier.wait(timeout=60)
            return float(np.exp(np.array([-720.0]))[0])

        theta = np.array([[1.0, 0.5], [2.0, 0.5]])
        options: dict[str, Any] = {"jacobian": KINDS[0], "step": 1e-3}
        wanted = value_and_slope("jax", subnormal, theta, **options)
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            barrier = threading.Barrier(2)
            before = list(pool.map(warm, [barrier, barrier]))
            found = value_and_slope("jax", subnormal, theta, executor=pool, **options)
            after = list(pool.map(warm, [barrier, barrier]))
        for one, other in zip(found, wanted, strict=True):
            np.testing.assert_array_equal(one, other)
        assert before == after
        assert min(after) > 0.0

    def test_a_mode_that_cannot_be_read_is_said_once(
        self, processes: Any, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        module = load("jax")
        monkeypatch.setattr(foreign_pool, "_processor_mode", lambda: None)
        monkeypatch.setattr(foreign_pool, "_SAID_UNKNOWN", [])
        rows = np.array([1.0, 1.5])
        for pool, warned in ((ThreadExecutor(2), 0), (processes, 1), (processes, 0)):
            call = module.ForeignFunction(level, ["value"], executor=pool)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                call.host_values((1, 0), GRID[None], rows)
            assert sum("below 1e-308" in str(w.message) for w in caught) == warned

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


def problem(model: Any, module: Any, **kwargs: Any) -> FittingProblem:
    data = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(4, 0.1) * u.Jy)
    noise = Likelihood(GaussianFamily(), module.IndependentNoise())
    return FittingProblem(model, [Dataset(data, likelihood=noise)], seed=1, **kwargs)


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
    # Only the record of the routine says that there was a pool.
    pooled, serial = (
        list(json.loads(run.attrs["ampere_foreign_callables"])["model"].values()) for run in runs
    )
    name = f"{type(executor).__module__}.{type(executor).__name__}"
    assert [one["executor"] for one in pooled] == [name]
    assert ["executor" in one for one in serial] == [False]
    for key in ("ampere_problem_hash", "ampere_model_hash", "ampere_spec_hash"):
        assert runs[0].attrs[key] == runs[1].attrs[key]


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


def calling(
    native: str,
    routine: Any,
    executor: Any,
    *,
    several: bool = False,
    jacobian: Any = None,
    **kw: Any,
) -> FittingProblem:
    """A model that is one foreign function, whose own body calls another.

    Its ``aux`` is the free norm cut from the graph, so nothing differentiates the outer
    function in it. With *several*, one evaluation has two rows.
    """
    module = load(native)
    slopes = {"jacobian": KINDS[0], "step": 1e-6} if jacobian is None else {"jacobian": jacobian}

    class Outer(module.PortableModel):
        def __init__(self) -> None:
            super().__init__(GRID)
            self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
            self.outer = module.ForeignFunction(
                routine, ["norm", "aux"], executor=executor, version="1", **slopes
            )

        def _flux(self, grid: Any, context: Any) -> Any:
            norm = context["norm"]
            aux = cut(native, norm)
            if several:
                scaled = stacked(
                    native, lambda s: self.outer(grid, {"norm": norm * s, "aux": aux}), [1.0, 1.0]
                )
                return 0.5 * scaled
            return self.outer(grid, {"norm": norm, "aux": aux})

    return problem(Outer(), module, **kw)


def gradients(native: str, density: Any, at: list[float], *, chains: bool) -> np.ndarray:
    """The gradient at each point, by one mapped (and compiled) call or by a call for each."""
    rows = np.array(at)[:, None]
    if native == "jax":
        import jax

        slope = jax.grad(lambda x: density(x))
        if chains:
            return np.asarray(jax.jit(jax.vmap(slope))(jax.numpy.asarray(rows)))[:, 0]
        return np.array([float(slope(jax.numpy.asarray(row))[0]) for row in rows])
    import torch

    slope = torch.func.grad(lambda x: density(x))
    if chains:
        return torch.func.vmap(slope)(torch.as_tensor(rows)).numpy()[:, 0]
    return np.array([float(slope(torch.as_tensor(row))[0]) for row in rows])


def differenced(target: FittingProblem, at: list[float]) -> np.ndarray:
    """The same, from the whole density, which nothing is cut from."""
    size = 1e-5
    return np.array(
        [
            (target.log_prob_unconstrained([x + size]) - target.log_prob_unconstrained([x - size]))
            / (2 * size)
            for x in at
        ]
    )


ROWS = {
    "one row": {"several": False, "chains": False},
    "several rows": {"several": True, "chains": False},
    "a batch of chains": {"several": False, "chains": True},
}
POINTS = [0.3, -0.2, 0.1]
INSIDE = r"square\(value\).* is called by the routine of .*calls_\w+\(norm, aux\).*executor="


@pytest.mark.parametrize("rows", list(ROWS))
@pytest.mark.parametrize("jacobian", [None, slope_of], ids=["differences", "own jacobian"])
class TestAHeldFunctionCalledByAPooledRoutine:
    """Nothing can hold it there, so it is refused by name, whatever the pool and the rows."""

    @pytest.mark.parametrize("routine", [calls_constant, calls_norm, calls_aux])
    def test_the_engines_refuse_it_when_they_are_built(
        self, native: str, executor: Any, routine: Any, jacobian: Any, rows: str
    ) -> None:
        several = ROWS[rows]["several"]
        target = calling(native, routine, executor, several=several, jacobian=jacobian)
        assert target.differentiable is True
        for engine in SHORT:
            with pytest.raises(EngineError, match=INSIDE) as caught:
                engine(target)
            assert "capabilities=" in str(caught.value)

    def test_one_met_only_away_from_the_reference_is_refused_there(
        self, native: str, executor: Any, jacobian: Any, rows: str
    ) -> None:
        """And under jax's jit, where the calls that make no use of a pool are not held."""
        several, chains = ROWS[rows]["several"], ROWS[rows]["chains"]
        target = calling(native, calls_aux_away, executor, several=several, jacobian=jacobian)
        density = NUTSEngine(target).density
        with pytest.raises(refused(native), match=INSIDE):
            gradients(native, density, POINTS, chains=chains)

    def test_without_the_executor_a_constant_is_right(
        self, native: str, jacobian: Any, rows: str
    ) -> None:
        several, chains = ROWS[rows]["several"], ROWS[rows]["chains"]
        target = calling(native, calls_constant, None, several=several, jacobian=jacobian)
        found = gradients(native, NUTSEngine(target).density, POINTS, chains=chains)
        np.testing.assert_allclose(found, differenced(target, POINTS), rtol=1e-4)


@pytest.mark.parametrize("rows", list(ROWS))
class TestTheWaysOutOfThat:
    def test_the_routine_itself_with_what_varies_differentiated(
        self, native: str, executor: Any, rows: str
    ) -> None:
        several, chains = ROWS[rows]["several"], ROWS[rows]["chains"]
        target = calling(native, calls_plain, executor, several=several)
        found = gradients(native, NUTSEngine(target).density, POINTS, chains=chains)
        np.testing.assert_allclose(found, differenced(target, POINTS), rtol=1e-4)

    def test_capabilities_given_by_hand(self, native: str, executor: Any, rows: str) -> None:
        several, chains = ROWS[rows]["several"], ROWS[rows]["chains"]
        given = calling(native, calls_plain, None).capabilities
        target = calling(native, calls_constant, executor, several=several, capabilities=given)
        found = gradients(native, NUTSEngine(target).density, POINTS, chains=chains)
        np.testing.assert_allclose(found, differenced(target, POINTS), rtol=1e-4)

    def test_no_gradient(self, native: str, executor: Any, rows: str) -> None:
        """The numbers are right whatever the inner function is called with."""
        target = calling(native, calls_aux, executor, several=ROWS[rows]["several"])
        plain = calling(native, calls_aux, None, several=ROWS[rows]["several"])
        realise(target, gradient=False)
        assert target.log_prob_unconstrained([0.3]) == plain.log_prob_unconstrained([0.3])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            EmceeEngine(target, walkers=8).run(3, initial="prior")


@pytest.mark.parametrize("several", [False, True], ids=["one row", "several rows"])
def test_a_declared_one_is_refused_as_soon_as_it_is_called(
    native: str, executor: Any, several: bool
) -> None:
    """A worker's record of its first call would outlast the problem, and refuse the next."""
    for _ in range(2):
        with pytest.raises(refused(native), match=INSIDE) as caught:
            calling(native, calls_declared, executor, several=several)
        assert "It was declared fixed_arguments=True" in str(caught.value)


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
