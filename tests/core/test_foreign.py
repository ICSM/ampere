"""The foreign function's backend-neutral half (W8.0): declaration, host side, identity."""

from __future__ import annotations

import ctypes
import functools
import hashlib
import math
import pickle
import warnings
from concurrent.futures import ThreadPoolExecutor
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    FittingProblem,
    ForeignFunction,
    ForeignModel,
    ForeignOutput,
    Parameter,
    PortableModel,
    Spectrum,
    TransformationError,
    negotiate,
)
from ampere.core.foreign import ForeignDerivativeError, callable_identity, foreign_callables
from ampere.results.provenance import model_fingerprint

GRID = np.array([1.0, 2.0, 4.0])


def power(grid: Any, norm: float, index: float) -> Any:
    if norm < 0:
        raise ArithmeticError("negative norm")
    return norm * grid**index


def power_stack(grid: Any, norm: Any, index: Any) -> Any:
    if np.any(norm < 0):
        raise ArithmeticError("negative norm")
    return norm[:, None] * grid ** index[:, None]


def weights(grid: Any, coefficients: Any) -> Any:
    return np.polynomial.polynomial.polyval(grid, coefficients)


def double(grid: Any, norm: float) -> Any:
    return 2.0 * norm * grid


def single(grid: Any, norm: float) -> Any:
    return np.asarray(norm * grid, dtype=np.float32)


class TestTheDeclaration:
    def test_the_callable_must_accept_the_arguments(self) -> None:
        with pytest.raises(TransformationError, match="does not accept"):
            ForeignFunction(power, ["norm", "slope"])

    @pytest.mark.parametrize(
        ("kwargs", "match"),
        [
            ({"jacobian": "finite-difference"}, "explicit step"),
            ({"jacobian": "autodiff"}, "finite-difference"),
            ({"step": 0.1}, "belongs to"),
            ({"jacobian": "finite-difference", "step": 0.0}, "non-zero"),
            ({"jacobian": "finite-difference", "step": {"norm": 0.1}}, "step= names"),
            ({"dtype": "int64"}, "float64 or float32"),
        ],
    )
    def test_a_bad_declaration_is_refused(self, kwargs: dict[str, Any], match: str) -> None:
        with pytest.raises(TransformationError, match=match):
            ForeignFunction(power, ["norm", "index"], **kwargs)

    @pytest.mark.parametrize(
        ("fn", "match"),
        [
            (lambda grid, norm: norm * grid[:2], "returned shape"),
            (single, "returned dtype float32"),
            (lambda grid, norm: norm * grid * u.Jy, "Quantity"),
        ],
        ids=["shape", "dtype", "quantity"],
    )
    def test_an_output_that_breaks_the_declaration_is_refused(self, fn: Any, match: str) -> None:
        with pytest.raises(TransformationError, match=match):
            ForeignFunction(fn, ["norm"], version="t")(GRID, {"norm": 1.0})

    def test_a_declared_float32_is_promoted(self) -> None:
        found = ForeignFunction(single, ["norm"], dtype="float32")(GRID, {"norm": 2.0})
        assert found.dtype == np.float64
        np.testing.assert_allclose(found, 2.0 * GRID)

    def test_a_missing_value_is_named(self) -> None:
        with pytest.raises(TransformationError, match="index"):
            ForeignFunction(power, ["norm", "index"])(GRID, {"norm": 1.0})


class TestTheHostSide:
    """The convention both backends call it by: one leading axis per vmap, one long if unmapped."""

    @pytest.mark.parametrize("vectorised", [False, True])
    def test_batches_broadcast(self, vectorised: bool) -> None:
        call = ForeignFunction(
            power_stack if vectorised else power, ["norm", "index"], vectorised=vectorised
        )
        norm, index = np.array([[1.0], [2.0]]), np.array([[0.0, 1.0, 2.0]])
        found = call.host_values((1, 0, 0), GRID[None, None], norm, index)
        assert found.shape == (2, 3, 3)
        np.testing.assert_allclose(found, norm[..., None] * GRID ** index[..., None])

    @pytest.mark.parametrize("vectorised", [False, True])
    def test_a_mapped_grid(self, vectorised: bool) -> None:
        call = ForeignFunction(
            power_stack if vectorised else power, ["norm", "index"], vectorised=vectorised
        )
        grids = np.stack([GRID, 2.0 * GRID])
        found = call.host_values((1, 0, 0), grids, np.array([3.0]), np.array([1.0]))
        np.testing.assert_allclose(found, 3.0 * grids)

    @pytest.mark.parametrize("vectorised", [False, True])
    def test_one_declared_failure_costs_one_row(self, vectorised: bool) -> None:
        call = ForeignFunction(
            power_stack if vectorised else power,
            ["norm", "index"],
            vectorised=vectorised,
            failures=(ArithmeticError,),
        )
        norm = np.array([1.0, -1.0, 2.0])
        found = call.host_values((1, 0, 0), GRID[None], norm, np.array([1.0]))
        assert np.isnan(found[1]).all()
        np.testing.assert_allclose(found[[0, 2]], norm[[0, 2], None] * GRID)

    def test_an_undeclared_failure_propagates(self) -> None:
        with pytest.raises(ArithmeticError):
            ForeignFunction(power, ["norm", "index"])(GRID, {"norm": -1.0, "index": 1.0})

    @pytest.mark.parametrize("vectorised", [False, True])
    def test_finite_differences_cost_one_call_per_parameter(self, vectorised: bool) -> None:
        rows: list[int] = []

        def counted(grid: Any, norm: Any, index: Any) -> Any:
            rows.append(int(np.size(norm)))
            return (power_stack if vectorised else power)(grid, norm, index)

        call = ForeignFunction(
            counted,
            ["norm", "index"],
            jacobian="finite-difference",
            step=1e-6,
            vectorised=vectorised,
            version="t",
        )
        args = (GRID, np.array(2.0), np.array(0.5))
        base = call.host_values((1, 0, 0), *args)
        rows.clear()
        by_norm, by_index = call.host_jacobian((1, 0, 0), (True, True), base, *args)
        assert sum(rows) == 2
        np.testing.assert_allclose(by_norm, GRID**0.5, rtol=1e-5)
        np.testing.assert_allclose(by_index, base * np.log(GRID), rtol=1e-5, atol=1e-8)
        rows.clear()
        assert len(call.host_jacobian((1, 0, 0), (False, True), base, *args)) == 1
        assert sum(rows) == 1

    def test_an_array_argument(self) -> None:
        call = ForeignFunction(weights, ["coefficients"], jacobian="finite-difference", step=1e-6)
        args = (GRID, np.array([1.0, 2.0]))
        base = call.host_values((1, 1), *args)
        (slope,) = call.host_jacobian((1, 1), (True,), base, *args)
        np.testing.assert_allclose(slope, np.stack([GRID**0, GRID], axis=-1), rtol=1e-6)

    def test_a_malformed_user_jacobian_is_refused(self) -> None:
        def partial(grid: Any, norm: float, index: float) -> Any:
            return {"norm": grid[:2]}

        call = ForeignFunction(power, ["norm", "index"], jacobian=partial, version="t")
        args = (GRID, np.array(2.0), np.array(0.5))
        base = call.host_values((1, 0, 0), *args)
        with pytest.raises(TransformationError, match="has shape"):
            call.host_jacobian((1, 0, 0), (True, False), base, *args)
        with pytest.raises(TransformationError, match="no entry for 'index'"):
            call.host_jacobian((1, 0, 0), (False, True), base, *args)


class TestTheIdentity:
    def test_a_plain_function_is_quiet_and_hashed(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            identity = callable_identity(power)
        assert identity["callable"].endswith("test_foreign.power")
        assert identity["source_hash"] != callable_identity(weights)["source_hash"]

    @pytest.mark.parametrize(
        "fn",
        [math.sqrt, functools.partial(power, index=1.0), lambda grid: grid],
        ids=["compiled", "partial", "lambda"],
    )
    def test_an_incomplete_identity_warns_unless_versioned(self, fn: Any) -> None:
        with pytest.warns(UserWarning, match="ampere: the foreign callable.*version="):
            callable_identity(fn)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert callable_identity(fn, version="1.2")["version"] == "1.2"

    def test_a_model_holding_one_is_identified_by_it(self) -> None:
        class Holder(PortableModel):
            def __init__(self, fn: Any) -> None:
                super().__init__(GRID)
                self.pieces = {"line": self.FOREIGN(fn, ["norm"])}

            def _flux(self, grid: Any, context: Any) -> Any:
                return self.pieces["line"](grid, {"norm": 1.0})

        first, second = Holder(single), Holder(double)
        assert list(foreign_callables(first)) == ["pieces.line"]
        assert model_fingerprint(first)["foreign"] != model_fingerprint(second)["foreign"]


def foreign_model(**kwargs: Any) -> ForeignModel:
    output = kwargs.pop("output", ForeignOutput(GRID, channels=("blue", "red")))
    return ForeignModel(
        power,
        output=output,
        parameters=[Parameter("norm", st.uniform(0, 5)), Parameter("index", st.norm(0, 1))],
        **kwargs,
    )


class TestTheModel:
    def test_every_channel_is_emitted(self) -> None:
        result = foreign_model()(norm=2.0, index=1.0)
        assert list(result) == ["blue", "red"]
        np.testing.assert_allclose(result["red"].values, 2.0 * GRID)

    def test_the_reference_backend_never_claims_a_gradient(self) -> None:
        model = foreign_model(jacobian="finite-difference", step=1e-6)
        assert (model.DIFFERENTIABLE, model.foreign.gradient) == (False, "finite-difference")

    @pytest.mark.parametrize("fixed", [False, True])
    def test_negotiation(self, fixed: bool) -> None:
        from ampere.backends.reference import Resample
        from ampere.core import Instrument

        model = foreign_model(output=ForeignOutput(GRID, fixed_grid=fixed))
        model.compile_for(negotiate([Instrument([Resample([1.5, 3.0])])]))
        found = model(norm=1.0, index=0.0).single().spectral_axis.values
        assert np.array_equal(found, GRID) is fixed

    def test_a_problem_pickles_to_a_worker(self) -> None:
        observed = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
        problem = FittingProblem(foreign_model(output=GRID), [Dataset(observed)])
        theta = problem.parameters.pack({"model.norm": 1.1, "model.index": 0.9})
        clone = pickle.loads(pickle.dumps(problem))
        assert clone.log_prob(theta) == problem.log_prob(theta)


def scribbled(grid: Any, norm: Any, offset: Any) -> Any:
    """``norm * grid + offset``, by way of its own input array, as a Fortran routine may."""
    grid *= 2.0
    if np.any(norm < 0):
        raise ArithmeticError("negative norm")
    return norm * grid / 2.0 + offset


def scribbled_stack(grid: Any, norm: Any, offset: Any) -> Any:
    grid *= 2.0
    if np.any(norm < 0):
        raise ArithmeticError("negative norm")
    flux = norm[:, None] * grid / 2.0 + offset[:, None]
    norm *= 0.0
    return flux


def scribbled_slopes(grid: Any, norm: Any, offset: Any) -> Any:
    grid *= 2.0
    rows = np.shape(norm)
    return {"norm": np.broadcast_to(grid / 2.0, (*rows, 3)), "offset": np.ones((*rows, 3))}


class TestEveryCallHasItsOwnInputs:
    """A routine that writes to its arguments harms nobody else's evaluation."""

    @pytest.mark.parametrize("vectorised", [False, True])
    @pytest.mark.parametrize("supplied", [False, True])
    def test_the_values_and_both_jacobians(self, vectorised: bool, supplied: bool) -> None:
        call = ForeignFunction(
            scribbled_stack if vectorised else scribbled,
            ["norm", "offset"],
            jacobian=scribbled_slopes if supplied else "finite-difference",
            step=None if supplied else 1e-6,
            vectorised=vectorised,
        )
        norm, offset = np.array([1.0, 2.0, 3.0]), np.array([0.5])
        args = (GRID[None], norm, offset)
        base = call.host_values((1, 0, 0), *args)
        np.testing.assert_allclose(base, norm[:, None] * GRID + 0.5)
        by_norm, by_offset = call.host_jacobian((1, 0, 0), (True, True), base, *args)
        np.testing.assert_allclose(by_norm, np.tile(GRID, (3, 1)), rtol=1e-6)
        np.testing.assert_allclose(by_offset, np.ones((3, 3)), rtol=1e-6)

    def test_the_row_by_row_retry(self) -> None:
        call = ForeignFunction(
            scribbled_stack, ["norm", "offset"], vectorised=True, failures=(ArithmeticError,)
        )
        norm = np.array([1.0, -1.0, 2.0])
        found = call.host_values((1, 0, 0), GRID[None], norm, np.array([0.0]))
        assert np.isnan(found[1]).all()
        np.testing.assert_allclose(found[[0, 2]], norm[[0, 2], None] * GRID)


class TestTheIdentityOfACallableObject:
    @pytest.mark.parametrize(
        ("first", "second"),
        [
            (np.sin, np.cos),
            (ctypes.pythonapi.Py_IsInitialized, ctypes.pythonapi.Py_GetVersion),
            (functools.lru_cache(power), functools.lru_cache(weights)),
        ],
        ids=["ufunc", "ctypes", "lru_cache"],
    )
    def test_two_of_one_type_differ(self, first: Any, second: Any) -> None:
        assert callable_identity(first, version="1") != callable_identity(second, version="1")
        with pytest.warns(UserWarning, match="version="):
            callable_identity(first)

    def test_a_wrapper_is_followed_to_the_source_it_wraps(self) -> None:
        wrapped = callable_identity(functools.lru_cache(power), version="1")
        assert wrapped == callable_identity(power, version="1")


def test_a_user_jacobian_in_a_unit_is_refused() -> None:
    def slopes(grid: Any, norm: float) -> Any:
        return {"norm": grid * u.mJy}

    call = ForeignFunction(double, ["norm"], jacobian=slopes, version="t")
    args = (GRID, np.array(2.0))
    with pytest.raises(TransformationError, match="entry for 'norm' is a Quantity in mJy"):
        call.host_jacobian((1, 0), (True,), call.host_values((1, 0), *args), *args)


HIDDEN = {"single": single, "double": double}


def test_a_routine_the_walk_cannot_see_is_identified_by_a_buffer() -> None:
    """The documented limit (``lowering.md`` §8.1) and the documented way round it."""
    from ampere.backends.reference import BlackBody, CalibrationScale
    from ampere.core import Instrument
    from ampere.results import provenance_attrs

    class Routine(CalibrationScale):
        def __init__(self, name: str, version: float | None = None) -> None:
            super().__init__(1.0)
            self.compute = lambda grid: ForeignFunction(HIDDEN[name], ["norm"])(grid, {"norm": 1.0})
            if version is not None:
                self.register_buffer("routine_version", version)

    def hashes(step: Any) -> tuple[Any, Any]:
        observed = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
        model = BlackBody(GRID, temperature=st.uniform(50, 50), scale=st.uniform(0, 5))
        attrs = provenance_attrs(FittingProblem(model, [Dataset(observed, Instrument([step]))]))
        assert "ampere_foreign_callables" not in attrs
        return attrs["ampere_model_hash"], attrs["ampere_problem_hash"]

    assert hashes(Routine("single")) == hashes(Routine("double"))
    first, second = hashes(Routine("single", 1.0)), hashes(Routine("double", 2.0))
    assert first[0] != second[0]
    assert first[1] != second[1]


def float32_inside(grid: Any, norm: float) -> Any:
    """What a single-precision Fortran routine behind a float64 wrapper does."""
    inner = np.float32(norm) * grid.astype(np.float32) ** np.float32(0.37)
    return inner.astype(np.float64)


def times(grid: Any, norm: float) -> Any:
    return norm * grid


def saturated(grid: Any, norm: float) -> Any:
    return min(norm, 1.0) * grid


def jump(grid: Any, norm: float) -> Any:
    return np.full(grid.shape, 1.0 if norm > 0.0 else 0.0)


def differenced(fn: Any, step: float, **kwargs: Any) -> ForeignFunction:
    return ForeignFunction(fn, ["norm"], jacobian="finite-difference", step=step, **kwargs)


def slope(call: ForeignFunction, value: Any) -> np.ndarray:
    """``d output / d norm`` at *value*, or at each of a stack of them."""
    values = np.asarray(value, dtype=np.float64)
    grid = GRID.reshape((1,) * values.ndim + GRID.shape)
    return call.host_jacobian((1, 0), (True,), None, grid, values)[0]


class TestAStepTheRoutineCannotUse:
    """A finite difference that carries no information says so (W8.0)."""

    def test_float32_internals_warn_rather_than_give_a_silent_zero(self) -> None:
        call = differenced(float32_inside, 1e-6)
        with pytest.warns(UserWarning, match="ampere: .*float32_inside.*'norm'.*step") as caught:
            assert not slope(call, 60.0).any()
        text = str(caught[0].message)
        for part in ("does not depend on", "float32", "larger step=", "jacobian="):
            assert part in text

    def test_it_warns_once_per_parameter_per_function(self) -> None:
        def flat(grid: Any, norm: float, index: float) -> Any:
            return np.ones_like(grid)

        def gradient(call: ForeignFunction) -> None:
            call.host_jacobian((1, 0, 0), (True, True), None, GRID, 2.0, 3.0)

        for _ in range(2):  # a second function has its own say
            call = ForeignFunction(flat, ["norm", "index"], jacobian="finite-difference", step=1e-3)
            with pytest.warns(UserWarning, match="did not respond") as caught:
                gradient(call)
                gradient(call)
            assert ["'norm'" in str(w.message) for w in caught] == [True, False]
            assert ["'index'" in str(w.message) for w in caught] == [False, True]

    def test_one_flat_row_of_a_stack_and_one_flat_element_warn(self) -> None:
        with pytest.warns(UserWarning, match="did not respond"):
            found = slope(differenced(saturated, 1e-3), [0.5, 2.0])
        np.testing.assert_allclose(found[0], GRID)
        assert not found[1].any()

        def first_only(grid: Any, coefficients: Any) -> Any:
            return coefficients[0] * grid

        call = ForeignFunction(
            first_only, ["coefficients"], jacobian="finite-difference", step=1e-3
        )
        with pytest.warns(UserWarning, match=r"coefficients\[1\]"):
            call.host_jacobian((1, 1), (True,), None, GRID, np.array([1.0, 2.0]))

    def test_a_routine_that_responds_anywhere_does_not_warn(self) -> None:
        def one_point(grid: Any, norm: float) -> Any:
            return np.where(grid == GRID[0], norm, 1.0)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            np.testing.assert_allclose(slope(differenced(one_point, 1e-3), 2.0), [1.0, 0.0, 0.0])

    @pytest.mark.parametrize("value", [1e12, [1.0, 1e12]])
    def test_a_step_below_the_values_rounding_raises(self, value: Any) -> None:
        with pytest.raises(ForeignDerivativeError, match="larger step") as caught:
            slope(differenced(times, 1e-5), value)
        text = str(caught.value)
        assert "'norm'" in text and "1000000000000.0" in text and "1e-05" in text

    def test_a_non_finite_difference_of_finite_outputs_raises(self) -> None:
        """A step so small that the quotient overflows."""
        with pytest.raises(ForeignDerivativeError, match="not finite") as caught:
            slope(differenced(jump, 1e-310), 0.0)
        assert "'norm'" in str(caught.value) and "1e-310" in str(caught.value)

    @pytest.mark.parametrize("bad", [np.nan, np.inf])
    def test_a_routine_that_returns_a_non_finite_value_is_a_failed_point(self, bad: float) -> None:
        """As an exception in failures= is: that gradient is NaN, and nothing raises or warns."""

        def edge(grid: Any, norm: float) -> Any:
            return norm * grid if norm <= 4.0 else np.full(grid.shape, bad)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = slope(differenced(edge, 1e-3, version="t"), [1.0, 4.0, 5.0])
        np.testing.assert_allclose(found[0], GRID)
        assert np.isnan(found[1:]).all()

    def test_a_point_that_has_already_failed_is_not_blamed_on_the_step(self) -> None:
        """A diverging trajectory scores -inf; its step has nothing left to destroy."""

        def overflows(grid: Any, norm: float) -> Any:
            return np.full(grid.shape, np.inf) if norm > 1e6 else norm * grid

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = slope(differenced(overflows, 1e-3), [1e300, np.inf, np.nan])
        assert np.isnan(found).all()


class TestFixedArguments:
    """``fixed_arguments=True`` is a statement, and it is checked (W8.20)."""

    def test_the_first_call_s_arguments_are_the_only_ones(self) -> None:
        call = ForeignFunction(power, ["norm", "index"], fixed_arguments=True)
        first = call(GRID, {"norm": 2.0, "index": 1.0})
        np.testing.assert_array_equal(call(GRID, {"norm": 2.0, "index": 1.0}), first)
        # The grid is another matter: channels and predictions have their own.
        assert call(np.array([3.0]), {"norm": 2.0, "index": 1.0}).tolist() == [6.0]
        with pytest.raises(TransformationError, match=r"'index' changed: it was 1\.0 .*\[1\.5\]"):
            call(GRID, {"norm": 2.0, "index": 1.5})

    def test_rounding_is_not_a_change_and_anything_more_is(self) -> None:
        call = ForeignFunction(power, ["norm", "index"], fixed_arguments=True)
        call(GRID, {"norm": 0.3, "index": 1.0})
        call(GRID, {"norm": 0.1 + 0.2, "index": 1.0})
        call(GRID, {"norm": np.float32(0.3), "index": np.array(1)})
        with pytest.raises(TransformationError, match="'norm' changed"):
            call(GRID, {"norm": 0.3 * (1 + 1e-12), "index": 1.0})

    def test_the_first_call_s_precision_is_kept(self) -> None:
        call = ForeignFunction(times, ["norm"], fixed_arguments=True)
        call(GRID, {"norm": np.float32(0.1)})
        call(GRID, {"norm": 0.1})

    @pytest.mark.parametrize("first", [np.inf, -np.inf, np.nan, 1.0])
    def test_a_value_that_is_not_finite_is_compared_exactly(self, first: float) -> None:
        call = ForeignFunction(times, ["norm"], fixed_arguments=True)
        for _ in range(2):
            call(GRID, {"norm": first})
        for other in {np.inf, -np.inf, 2.0} - {first}:
            with pytest.raises(TransformationError, match="'norm' changed"):
                call(GRID, {"norm": other})

    def test_an_exact_zero_and_what_rounding_leaves_are_the_same(self) -> None:
        left_over = 1.0 - 0.9 - 0.1
        assert left_over != 0.0
        for first, second in [(0.0, left_over), (left_over, 0.0)]:
            call = ForeignFunction(times, ["norm"], fixed_arguments=True)
            call(GRID, {"norm": first})
            call(GRID, {"norm": second})
            with pytest.raises(TransformationError, match="'norm' changed"):
                call(GRID, {"norm": 1e-14})
        # Between two small numbers it does not help: an argument may be of that size.
        call = ForeignFunction(times, ["norm"], fixed_arguments=True)
        call(GRID, {"norm": 1e-20})
        with pytest.raises(TransformationError, match="'norm' changed"):
            call(GRID, {"norm": 2e-20})

    def test_grids_that_keep_changing_are_warned_about_once(self) -> None:
        call = ForeignFunction(times, ["norm"], fixed_arguments=True)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for n in range(64):
                for _ in range(2):
                    call(GRID + n, {"norm": 1.0})
        with pytest.warns(UserWarning, match="ampere: .*more than 64 different grids") as caught:
            for n in range(64, 200):
                call(GRID + n, {"norm": 1.0})
        assert len(caught) == 1
        assert "gradient" in str(caught[0].message)
        plain = ForeignFunction(times, ["norm"])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for n in range(200):
                plain(GRID + n, {"norm": 1.0})

    def test_a_grid_that_stays_the_same_is_digested_once(self, monkeypatch: Any) -> None:
        digested = []
        blake2b = hashlib.blake2b

        def counted(data: bytes, **kwargs: Any) -> Any:
            digested.append(len(data))
            return blake2b(data, **kwargs)

        call = ForeignFunction(times, ["norm"], fixed_arguments=True)
        monkeypatch.setattr("ampere.core.foreign.hashlib.blake2b", counted)
        for _ in range(5):
            call(GRID.copy(), {"norm": 1.0})
        assert len(digested) == 1
        grid = GRID.copy()
        call(grid, {"norm": 1.0})
        grid += 1.0  # the same object, and another grid
        call(grid, {"norm": 1.0})
        assert len(digested) == 2

    def test_the_last_grid_is_not_carried_by_a_pickle(self) -> None:
        call = ForeignFunction(power, ["norm", "index"], fixed_arguments=True)
        call(np.linspace(1.0, 2.0, 100_000), {"norm": 1.0, "index": 1.0})
        assert len(pickle.dumps(call)) < 10_000
        again = pickle.loads(pickle.dumps(call))
        again(GRID, {"norm": 1.0, "index": 1.0})

    def test_the_grids_may_arrive_on_several_threads(self) -> None:
        grids = [np.full(1000, float(n)) for n in range(200)]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for _ in range(20):
                call = ForeignFunction(times, ["norm"], fixed_arguments=True)
                with ThreadPoolExecutor(8) as pool:
                    list(pool.map(lambda grid, call=call: call(grid, {"norm": 1.0}), grids))
        assert sum("different grids" in str(w.message) for w in caught) == 20

    def test_an_array_is_compared_element_by_element_and_by_shape(self) -> None:
        call = ForeignFunction(weights, ["coefficients"], fixed_arguments=True)
        call(GRID, {"coefficients": np.array([1e12, 1.0])})
        for other in ([1e12, 1.001], [1e12, 1.0, 0.0]):
            with pytest.raises(TransformationError, match="'coefficients' changed"):
                call(GRID, {"coefficients": np.array(other)})

    def test_one_changed_row_of_a_stack_is_enough(self) -> None:
        call = ForeignFunction(single, ["norm"], dtype="float32", fixed_arguments=True)
        call.host_values((1, 0), GRID[None], np.array([2.0, 2.0]))
        with pytest.raises(TransformationError, match="'norm' changed"):
            call.host_values((1, 0), GRID[None], np.array([2.0, 3.0]))

    def test_the_first_values_travel_with_a_pickle(self) -> None:
        call = ForeignFunction(power, ["norm", "index"], fixed_arguments=True)
        call(GRID, {"norm": 2.0, "index": 1.0})
        with pytest.raises(TransformationError, match="'norm' changed"):
            pickle.loads(pickle.dumps(call))(GRID, {"norm": 3.0, "index": 1.0})

    def test_the_contract_path_raises_and_does_not_score_it_as_a_failure(self) -> None:
        class Holder(PortableModel):
            def __init__(self) -> None:
                super().__init__(GRID)
                self.register_parameter(Parameter("norm", st.uniform(0, 5)))
                self.line = self.FOREIGN(times, ["norm"], fixed_arguments=True)

            def _flux(self, grid: Any, context: Any) -> Any:
                return self.line(grid, context)

        observed = Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(3, 0.1) * u.Jy)
        problem = FittingProblem(Holder(), [Dataset(observed)])
        with pytest.raises(TransformationError, match="fixed_arguments=True"):
            problem.log_prob([4.9])

    def test_it_is_recorded_only_where_declared(self) -> None:
        plain = ForeignFunction(power, ["norm", "index"]).describe()
        fixed = ForeignFunction(power, ["norm", "index"], fixed_arguments=True).describe()
        assert "fixed_arguments" not in plain
        assert fixed == {**plain, "fixed_arguments": True}

    def test_a_jacobian_beside_it_is_refused(self) -> None:
        with pytest.raises(TransformationError, match="one or the other"):
            differenced(times, 1e-3, fixed_arguments=True)
