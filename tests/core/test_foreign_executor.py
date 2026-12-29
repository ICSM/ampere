"""A foreign function's rows over a pool (W8.22): ``executor=``.

Serial is the reference: every row here compares with it, to the bit. The routines are at
module scope because a worker process imports them by name.
"""

from __future__ import annotations

import concurrent.futures
import copy
import ctypes
import functools
import json
import multiprocessing
import os
import pathlib
import pickle
import random
import threading
import time
import warnings
from collections.abc import Iterator
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    ExecutionFailure,
    FittingProblem,
    ForeignCallLostError,
    ForeignFunction,
    ForeignModel,
    GaussianFamily,
    IndependentNoise,
    Likelihood,
    Parameter,
    ProcessExecutor,
    SerialExecutor,
    Spectrum,
    ThreadExecutor,
    TransformationError,
    check_jacobian,
)
from ampere.inference import EmceeEngine
from ampere.results import from_netcdf, summary, to_netcdf
from ampere.results.provenance import provenance_attrs, spec_hashes

GRID = np.linspace(0.7, 9.0, 7)
NAMES = ["norm", "index", "weights"]
STEPS = {"norm": 1e-5, "index": -1e-6, "weights": 1e-4}
KINDS = ["finite-difference", "central-difference"]


def law(grid: Any, norm: float, index: float, weights: Any) -> Any:
    """Finishes in any order, and writes to what it is given, as a Fortran routine may."""
    time.sleep(random.random() * 0.004)
    result = norm * grid**index * np.exp(-weights[0] / grid) + weights[1] * np.sin(grid)
    grid[:] = weights[:] = np.nan
    return result


def law_slope(grid: Any, norm: float, index: float, weights: Any) -> Any:
    time.sleep(random.random() * 0.004)
    term = norm * grid**index * np.exp(-weights[0] / grid)
    return {
        "norm": term / norm,
        "index": term * np.log(grid),
        "weights": np.stack([-term / grid, np.sin(grid)], axis=-1),
    }


def fussy(grid: Any, norm: float) -> Any:
    if norm > 2.0:
        raise ArithmeticError("beyond the table")
    return norm**2 * grid


class Awkward(Exception):
    """One that a pickle cannot bring back, which would take a pool's worker for dead."""

    def __init__(self, code: int, where: str) -> None:
        super().__init__(f"code {code} at {where}")


def awkward(grid: Any, norm: float) -> Any:
    if norm > 2.0:
        raise Awkward(7, "the edge")
    return norm * grid


def generates(grid: Any, norm: float) -> Any:
    """A mistake, a pair of brackets for square ones, that no pickle can carry."""
    return (norm * x for x in grid)


def generates_slope(grid: Any, norm: float) -> Any:
    return {"norm": generates(grid, 1.0)}


INNER = ForeignFunction(fussy, ["norm"], fixed_arguments=True, version="1")


def on_a_thread(grid: Any, norm: float) -> Any:
    """Calls a function that is to be held from a thread of the routine's own."""
    with concurrent.futures.ThreadPoolExecutor(1) as pool:
        return pool.submit(INNER, grid, {"norm": 1.0}).result()


def dies(grid: Any, norm: float) -> Any:
    if norm > 2.0:
        os._exit(3)
    return norm * grid


def hangs(grid: Any, norm: float) -> Any:
    if norm > 2.0:
        time.sleep(1.5)
    return norm * grid


def where(grid: Any, norm: float) -> Any:
    return np.full(grid.shape, float(os.getpid()))


def meets(grid: Any, norm: float, *, directory: str) -> Any:
    """Waits for another call to be under way: never, if the calls are made in turn."""
    here = pathlib.Path(directory)
    (here / f"{norm!r}").touch()
    until = time.monotonic() + 60.0
    while len(list(here.iterdir())) < 2:
        if time.monotonic() > until:
            raise RuntimeError("no other call came")
        time.sleep(0.005)
    return norm * grid


SCRATCH = np.empty(GRID.size)
HELD = threading.Lock()


def reuses(grid: Any, norm: float) -> Any:
    """Hands back the same memory every time."""
    with HELD:
        SCRATCH[:] = norm * grid
        return SCRATCH


def logarithm(grid: Any, norm: float) -> Any:
    return np.log(norm) * grid


@pytest.fixture(scope="module")
def processes() -> Iterator[ProcessExecutor]:
    with ProcessExecutor(2) as pool:
        yield pool


@pytest.fixture(params=["thread", "process", "concurrent.futures"])
def executor(request: pytest.FixtureRequest) -> Iterator[Any]:
    if request.param == "process":
        yield request.getfixturevalue("processes")
    elif request.param == "thread":
        yield ThreadExecutor(2)
    else:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            yield pool


def stack(count: int, *, mapped_grid: bool = False) -> tuple[Any, ...]:
    """*count* parameter sets, grid first, as a mapped density hands them over."""
    rng = np.random.default_rng(3)
    grid = GRID * rng.uniform(1, 2, (count, 1)) if mapped_grid else GRID[None]
    return (
        grid,
        rng.uniform(1, 2, count),
        rng.uniform(-1, 1, count),
        rng.uniform(0.1, 1, (count, 2)),
    )


RANKS = (1, 0, 0, 1)
ALL = (True, True, True)


def compare(executor: Any, *arrays: Any, active: Any = ALL, **kwargs: Any) -> None:
    ours, serial = (
        ForeignFunction(law, NAMES, executor=pool, **kwargs) for pool in (executor, None)
    )
    np.testing.assert_array_equal(
        ours.host_values(RANKS, *arrays), serial.host_values(RANKS, *arrays), strict=True
    )
    found, wanted = (call.host_jacobian(RANKS, active, None, *arrays) for call in (ours, serial))
    assert len(found) == len(wanted) == sum(active)
    for one, other in zip(found, wanted, strict=True):
        assert np.isfinite(one).all()
        np.testing.assert_array_equal(one, other, strict=True)


class TestTheNumbers:
    @pytest.mark.parametrize("kind", KINDS)
    def test_values_and_slopes_are_the_serial_loop_s(self, executor: Any, kind: str) -> None:
        single = (GRID, np.array(1.3), np.array(-0.4), np.array([0.2, 0.6]))
        compare(executor, *single, jacobian=kind, step=STEPS)
        compare(executor, *stack(3), jacobian=kind, step=STEPS)
        compare(executor, *stack(3), jacobian=kind, step=STEPS, active=(True, False, True))

    def test_a_mapped_grid(self, executor: Any) -> None:
        compare(executor, *stack(5, mapped_grid=True), jacobian=KINDS[0], step=STEPS)

    def test_a_jacobian_of_the_user_s(self, executor: Any) -> None:
        compare(executor, *stack(5), jacobian=law_slope)

    def test_memory_that_the_routine_reuses(self) -> None:
        call = ForeignFunction(reuses, ["norm"], executor=ThreadExecutor(1))
        rows = np.array([1.0, 2.0, 3.0])
        np.testing.assert_array_equal(
            call.host_values((1, 0), GRID[None], rows), rows[:, None] * GRID
        )

    def test_a_model_passes_it_on_and_its_steps_still_turn(self, executor: Any) -> None:
        """At the upper bound: a step beyond it would be refused by the routine."""
        found = []
        for pool in (executor, None):
            model = ForeignModel(
                fussy,
                output=GRID,
                parameters=[Parameter("norm", st.uniform(0.0, 2.0))],
                jacobian="central-difference",
                step=1e-3,
                executor=pool,
            )
            assert model.foreign.executor is pool
            at = np.array([2.0, 0.0, 1.0])
            found.append(model.foreign.host_jacobian((1, 0), (True,), None, GRID[None], at)[0])
        assert np.isfinite(found[0]).all()
        np.testing.assert_array_equal(*found)

    def test_check_jacobian(self, executor: Any) -> None:
        values = {"norm": 1.3, "index": -0.4, "weights": np.array([0.2, 0.6])}
        ours, serial = (
            check_jacobian(
                ForeignFunction(law, NAMES, jacobian=KINDS[1], step=1e-4, executor=pool),
                values,
                grid=GRID,
            )
            for pool in (executor, None)
        )
        assert ours == serial

    def test_numpy_s_error_handling_goes_with_the_call(self, executor: Any) -> None:
        """It belongs to a thread, so a worker has the default, which here is no failure."""
        call = ForeignFunction(
            logarithm, ["norm"], failures=[FloatingPointError], executor=executor
        )
        with np.errstate(divide="raise"):
            found = call.host_values((1, 0), GRID[None], np.array([1.0, 0.0]))
        assert np.isnan(found[1]).all()
        with np.errstate(divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("error")
            found = call.host_values((1, 0), GRID[None], np.array([1.0, 0.0]))
        assert np.isneginf(found[1]).all()


class TestWhereTheCallsAreMade:
    @pytest.mark.parametrize("kind", ["thread", "process"])
    def test_they_overlap(self, kind: str, processes: Any, tmp_path: pathlib.Path) -> None:
        routine = functools.partial(meets, directory=str(tmp_path))
        pool = processes if kind == "process" else ThreadExecutor(2)
        call = ForeignFunction(
            routine, ["norm"], jacobian=KINDS[1], step=1e-3, version="1", executor=pool
        )
        base = GRID * 1.5
        slope = call.host_jacobian((1, 0), (True,), base, GRID, np.array(1.5))[0]
        np.testing.assert_allclose(slope, GRID, rtol=1e-9)
        assert len(list(tmp_path.iterdir())) == 2

    def test_a_single_row_stays_here_and_several_do_not(self, processes: Any) -> None:
        call = ForeignFunction(where, ["norm"], executor=processes)
        assert set(call(GRID, {"norm": 1.0})) == {os.getpid()}
        assert os.getpid() not in call.host_values((1, 0), GRID[None], np.arange(4.0))

    def test_functions_that_share_a_process_executor_take_turns(self) -> None:
        """It replaces its pool under another caller's rows, when it needs a wider one."""
        under_way, most = [], []

        class Watched(ProcessExecutor):
            def map(self, fn: Any, items: Any, /) -> list[Any]:
                under_way.append(None)
                most.append(len(under_way))
                time.sleep(0.05)
                try:
                    return super().map(fn, items)
                finally:
                    under_way.pop()

        with Watched() as pool, concurrent.futures.ThreadPoolExecutor(3) as callers:
            jobs = [
                (
                    callers.submit(ForeignFunction(law, NAMES, executor=pool).host_values, *rows),
                    rows,
                )
                for rows in ((RANKS, *stack(count)) for count in (2, 3, 2))
            ]
            for job, rows in jobs:
                serial = ForeignFunction(law, NAMES).host_values(*rows)
                np.testing.assert_array_equal(job.result(), serial)
        assert most == [1, 1, 1]

    def test_off_by_default(self) -> None:
        assert ForeignFunction(fussy, ["norm"]).executor is None


class TestWhatFails:
    def test_a_declared_failure_costs_its_row(self, executor: Any) -> None:
        kwargs = {"jacobian": KINDS[0], "step": 1e-3, "failures": [ArithmeticError]}
        rows = np.array([1.0, 3.0, 1.9999, 0.5])
        found = []
        for pool in (executor, None):
            call = ForeignFunction(fussy, ["norm"], executor=pool, **kwargs)
            value = call.host_values((1, 0), GRID[None], rows)
            found.append((value, call.host_jacobian((1, 0), (True,), value, GRID[None], rows)[0]))
        for one, other in zip(*found, strict=True):
            np.testing.assert_array_equal(one, other)
        # The second fails, and of the third only the stepped point.
        assert np.isnan(found[0][0]).all(axis=1).tolist() == [False, True, False, False]
        assert np.isnan(found[0][1]).all(axis=1).tolist() == [False, True, True, False]

    def test_any_other_propagates(self, executor: Any) -> None:
        call = ForeignFunction(fussy, ["norm"], failures=[ValueError], executor=executor)
        with pytest.raises(ArithmeticError, match="beyond the table"):
            call.host_values((1, 0), GRID[None], np.array([1.0, 3.0, 1.0]))

    def test_one_that_does_not_pickle_is_still_named(self, processes: Any) -> None:
        call = ForeignFunction(awkward, ["norm"], executor=processes)
        with pytest.raises(TransformationError, match=r"raised Awkward in a worker.*code 7 at"):
            call.host_values((1, 0), GRID[None], np.array([1.0, 3.0]))
        declared = ForeignFunction(awkward, ["norm"], failures=[Awkward], executor=processes)
        found = declared.host_values((1, 0), GRID[None], np.array([1.0, 3.0]))
        assert np.isnan(found[1]).all()

    def test_what_cannot_be_sent_back_is_refused_as_in_series(self, processes: Any) -> None:
        rows = np.array([1.0, 1.5])
        for kwargs, wanted in (
            ({}, r"generates' returned shape \(\)"),
            ({"jacobian": generates_slope}, "Jacobian's entry for 'norm' is not made of numbers"),
            ({"jacobian": generates}, "foreign Jacobian.*returned a generator"),
        ):
            call = ForeignFunction(generates, ["norm"], executor=processes, **kwargs)
            with pytest.raises(TransformationError, match=wanted):
                if kwargs:
                    call.host_jacobian((1, 0), (True,), None, GRID[None], rows)
                else:
                    call.host_values((1, 0), GRID[None], rows)

    def test_an_output_that_breaks_the_declaration(self, executor: Any) -> None:
        call = ForeignFunction(fussy, ["norm"], shape=(2,), executor=executor)
        with pytest.raises(TransformationError, match="returned shape"):
            call.host_values((1, 0), GRID[None], np.array([1.0, 1.5]))

    @pytest.mark.parametrize("failures", [[], [Exception]], ids=["none", "every exception"])
    def test_a_worker_that_dies(self, failures: Any) -> None:
        """Beside a row that is fine, and never a NaN by way of ``failures=``."""
        with ProcessExecutor(2) as pool:
            call = ForeignFunction(
                dies, ["norm"], jacobian=KINDS[1], step=0.1, failures=failures, executor=pool
            )
            with pytest.raises(ForeignCallLostError, match=r"dies' gave no result for row 0 of 2"):
                call.host_jacobian((1, 0), (True,), GRID * 1.95, GRID, np.array(1.95))
            fine = call.host_jacobian((1, 0), (True,), GRID * 1.5, GRID, np.array(1.5))[0]
            np.testing.assert_allclose(fine, GRID)

    @pytest.mark.parametrize("kind", ["thread", "process"])
    def test_one_that_runs_out_of_time(self, kind: str) -> None:
        pool = (ProcessExecutor if kind == "process" else ThreadExecutor)(2, timeout=0.75)
        call = ForeignFunction(hangs, ["norm"], failures=[Exception], executor=pool)
        try:
            with pytest.raises(ForeignCallLostError, match=r"row [01] of 2.*timeout"):
                call.host_values((1, 0), GRID[None], np.array([1.0, 3.0]))
        finally:
            if isinstance(pool, ProcessExecutor):
                pool.shutdown()

    @pytest.mark.parametrize(
        "spoil",
        [
            lambda rows: rows[::-1],
            lambda rows: rows[:-1],
            lambda rows: [*rows, rows[0]],
            lambda rows: [None, *rows[1:]],
            lambda rows: [rows[0], ExecutionFailure("gone"), *rows[2:]],
            lambda rows: [0.0] * len(rows),
        ],
        ids=["out of order", "one short", "one more", "a None", "a failure", "numbers"],
    )
    def test_an_executor_that_does_not_keep_its_word(self, spoil: Any) -> None:
        class Careless:
            def map(self, fn: Any, items: Any) -> Any:
                return spoil([fn(item) for item in items])

        call = ForeignFunction(fussy, ["norm"], executor=Careless())
        with pytest.raises(ForeignCallLostError, match="fussy"):
            call.host_values((1, 0), GRID[None], np.array([0.5, 1.0, 1.5]))

    def test_a_pool_that_is_broken(self) -> None:
        context = multiprocessing.get_context("forkserver")
        with concurrent.futures.ProcessPoolExecutor(2, mp_context=context) as pool:
            call = ForeignFunction(dies, ["norm"], executor=pool)
            with pytest.raises(ForeignCallLostError, match="broke"):
                call.host_values((1, 0), GRID[None], np.array([1.0, 3.0]))


class TestWhatIsRefused:
    def test_a_vectorised_routine(self) -> None:
        with pytest.raises(TransformationError, match=r"fussy' has vectorised=True and an exec"):
            ForeignFunction(fussy, ["norm"], vectorised=True, executor=ThreadExecutor(2))

    @pytest.mark.parametrize("wrong", [4, "threads", ThreadExecutor])
    def test_something_that_is_not_an_executor(self, wrong: Any) -> None:
        with pytest.raises(TransformationError, match=r"executor= takes an instance"):
            ForeignFunction(fussy, ["norm"], executor=wrong)

    def test_what_does_not_pickle_is_named_when_it_is_built(self, processes: Any) -> None:
        def local(grid: Any, norm: float) -> Any:
            return norm * grid

        class Local(Exception):
            pass

        kernel: Any = ctypes.CDLL(None).cos
        kernel.restype = ctypes.c_double
        for fn, kwargs in (
            (local, {}),
            (kernel, {}),
            (fussy, {"jacobian": lambda grid, norm: {"norm": 2 * norm * grid}}),
            (fussy, {"failures": [Local]}),
        ):
            with pytest.raises(TransformationError, match="cannot be sent to the worker"):
                ForeignFunction(fn, ["norm"], version="1", executor=processes, **kwargs)
        # Threads need none of it, and an executor given later is asked the same.
        call = ForeignFunction(local, ["norm"], executor=ThreadExecutor(2), version="1")
        with pytest.raises(TransformationError, match="cannot be sent to the worker"):
            call.executor = processes

    def test_what_a_worker_cannot_load_is_named(
        self, processes: Any, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """As one typed in a notebook is: it pickles here, by a name no worker has."""

        def typed(grid: Any, norm: float) -> Any:
            return norm * grid

        typed.__qualname__ = "typed"
        monkeypatch.setitem(globals(), "typed", typed)
        call = ForeignFunction(typed, ["norm"], executor=processes, version="1")
        with pytest.raises(TransformationError, match="typed' could not be loaded in a worker"):
            call.host_values((1, 0), GRID[None], np.array([1.0, 3.0]))


def problem(executor: Any = None) -> FittingProblem:
    model = ForeignModel(
        fussy,
        output=GRID,
        parameters=[Parameter("norm", st.uniform(0.5, 1.4))],
        jacobian=KINDS[0],
        step=1e-4,
        executor=executor,
    )
    data = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(GRID.size, 0.1) * u.Jy)
    likelihood = Likelihood(GaussianFamily(), IndependentNoise())
    return FittingProblem(model, [Dataset(data, likelihood=likelihood)], seed=1)


def recorded(attrs: Any) -> dict[str, Any]:
    return json.loads(attrs["ampere_foreign_callables"])["model"]["foreign"]


def child(call: ForeignFunction, answers: Any) -> None:
    """What a forked worker of somebody else's pool does with a function it inherited."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        rows = np.array([1.0, 1.5])
        found = [call.host_values((1, 0), GRID[None], rows)[:, 0] for _ in range(2)]
        fresh = ForeignFunction(where, ["norm"], executor=call.executor)
        found.append(fresh.host_values((1, 0), GRID[None], rows)[:, 0])
    answers.put((os.getpid(), found, [str(w.message) for w in caught]))


class TestAnotherProcess:
    def test_a_worker_notes_what_the_routine_s_own_threads_call(self, processes: Any) -> None:
        call = ForeignFunction(on_a_thread, ["norm"], executor=processes)
        with pytest.raises(TransformationError, match=r"fussy\(norm\).*is called by the"):
            call.host_values((1, 0), GRID[None], np.array([1.0, 1.5]))

    @pytest.mark.parametrize("copied", [copy.copy, copy.deepcopy])
    def test_a_copy_leaves_it_behind_too(self, processes: Any, copied: Any) -> None:
        call = ForeignFunction(fussy, ["norm"], executor=processes)
        with pytest.warns(UserWarning, match="stays in the process"):
            assert copied(call).executor is None

    def test_a_pickle_leaves_the_executor_behind_and_says_so_once(self, processes: Any) -> None:
        call = ForeignFunction(fussy, ["norm"], executor=processes)
        with pytest.warns(UserWarning, match=r"executor= of the foreign function '.*fussy' stays"):
            sent = pickle.loads(pickle.dumps(call))
        assert sent.executor is None
        assert call.executor is processes
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            pickle.dumps(call)
            rows = np.array([1.0, 1.5])
            np.testing.assert_array_equal(
                sent.host_values((1, 0), GRID[None], rows),
                call.host_values((1, 0), GRID[None], rows),
            )

    @pytest.mark.parametrize("shared", [False, True], ids=["one each", "the same one"])
    def test_a_process_pool_round_the_problem(self, processes: Any, shared: bool) -> None:
        target = problem(processes)
        with ProcessExecutor(2) as other, pytest.warns(UserWarning, match="stays in the process"):
            outer = processes if shared else other
            batch = target.simulate_many(6, stream="s", observe=True, executor=outer)
        serial = problem().simulate_many(6, stream="s", observe=True)
        np.testing.assert_array_equal(
            batch.observations["default"].values, serial.observations["default"].values
        )
        # And the function's own executor still serves it here.
        rows = np.array([1.0, 1.5])
        found = target.models["model"].foreign.host_values((1, 0), GRID[None], rows)
        np.testing.assert_array_equal(found, rows[:, None] ** 2 * GRID)

    @pytest.mark.filterwarnings("ignore:.*multi-threaded.*fork:DeprecationWarning")
    @pytest.mark.filterwarnings("ignore:.*os.fork.*:RuntimeWarning")
    @pytest.mark.skipif(
        "fork" not in multiprocessing.get_all_start_methods(), reason="no fork on this platform"
    )
    def test_a_forked_child_does_not_wait_for_a_pool_it_does_not_have(self, processes: Any) -> None:
        """The pool is live here, and its threads are not copied: its answers never come."""
        call = ForeignFunction(where, ["norm"], executor=processes)
        call.host_values((1, 0), GRID[None], np.array([1.0, 1.5]))
        context = multiprocessing.get_context("fork")
        answers = context.Queue()
        worker = context.Process(target=child, args=(call, answers), daemon=True)
        worker.start()
        try:
            pid, found, said = answers.get(timeout=60)
        finally:
            worker.kill()
            worker.join()
        assert all((values == pid).all() for values in found)
        assert sum("stays in the process" in text for text in said) == 2  # one for each function


class TestTheRecord:
    def test_the_executor_is_not_in_what_is_hashed(self, executor: Any) -> None:
        plain, pooled = problem(), problem(executor)
        assert pooled.models["model"].foreign.describe() == plain.models["model"].foreign.describe()
        assert spec_hashes(pooled) == spec_hashes(plain)
        assert pooled.foreign_functions.keys() == plain.foreign_functions.keys()
        assert repr(pooled.models["model"].foreign) == repr(plain.models["model"].foreign)

    def test_nor_what_a_pool_has_been_given(self) -> None:
        """A pool shared with ``simulate_many`` keeps the problem that it was sent."""
        with ProcessExecutor(2) as pool, warnings.catch_warnings():
            warnings.simplefilter("ignore")
            target = problem(pool)
            before = provenance_attrs(target)
            target.simulate_many(2, executor=pool)
            assert provenance_attrs(target) == before

    def test_a_run_says_which_pool_it_had_and_no_hash_does(self, executor: Any) -> None:
        plain, pooled = (provenance_attrs(problem(pool)) for pool in (None, executor))
        serial, record = recorded(plain), recorded(pooled)
        wanted = {
            ThreadExecutor: {
                "executor": "ampere.core.simulate.ThreadExecutor",
                "executor_workers": 2,
            },
            ProcessExecutor: {
                "executor": "ampere.core.simulate.ProcessExecutor",
                "executor_workers": 2,
            },
            concurrent.futures.ThreadPoolExecutor: {
                "executor": "concurrent.futures.thread.ThreadPoolExecutor"
            },
        }[type(executor)]
        assert record == {**serial, **wanted}
        assert not {"executor", "executor_workers"} & serial.keys()
        differs = {key for key in plain if plain[key] != pooled[key]}
        assert plain.keys() == pooled.keys()
        assert differs == {"ampere_foreign_callables"}  # the hashes among the rest

    def test_a_number_of_workers_that_nobody_gave_is_not_made_up(self) -> None:
        found = recorded(provenance_attrs(problem(ThreadExecutor())))
        assert found["executor"].endswith(".ThreadExecutor")
        assert "executor_workers" not in found

    def test_what_a_pickle_left_behind_is_not_recorded(self, executor: Any) -> None:
        target = problem(executor)
        with pytest.warns(UserWarning, match="stays in the process"):
            sent = pickle.loads(pickle.dumps(target))
        assert provenance_attrs(sent) == provenance_attrs(problem())
        assert "executor" in recorded(provenance_attrs(target))

    def test_it_is_that_of_the_time_and_survives_a_file(self, tmp_path: pathlib.Path) -> None:
        """A run without the field, which is what was written before it, reads the same way."""
        runs = {}
        target = problem(ThreadExecutor(2))
        for name, pool in (("pooled", target.models["model"].foreign.executor), ("old", None)):
            target.models["model"].foreign.executor = pool
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                run = EmceeEngine(target, walkers=8).run(3, initial="prior")
            to_netcdf(run, tmp_path / f"{name}.nc")
            runs[name] = from_netcdf(tmp_path / f"{name}.nc")
            assert len(summary(runs[name])) > 0
        assert recorded(runs["pooled"].attrs)["executor"].endswith(".ThreadExecutor")
        assert "executor" not in recorded(runs["old"].attrs)
        for key in ("ampere_problem_hash", "ampere_model_hash", "ampere_spec_hash"):
            assert runs["pooled"].attrs[key] == runs["old"].attrs[key]

    def test_a_serial_executor_is_one_too(self) -> None:
        compare(SerialExecutor(), *stack(3), jacobian=KINDS[0], step=STEPS)
