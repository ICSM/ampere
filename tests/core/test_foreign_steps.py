"""Steps, bounds and ``check_jacobian`` (W8.21): the host side, which every backend shares."""

from __future__ import annotations

import math
import pickle
import warnings
from typing import Any

import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Derived,
    ForeignDerivativeError,
    ForeignFunction,
    ForeignModel,
    HierarchicalPrior,
    Logit,
    Parameter,
    RelativeStep,
    TransformationError,
    check_jacobian,
)

GRID = np.array([1.0, 2.0, 4.0])


def root(grid: Any, a: float) -> Any:
    return math.sqrt(a) * grid


def cube(grid: Any, a: float) -> Any:
    return a**3 * grid


def flat(grid: Any, a: float) -> Any:
    return 0.0 * a + grid


def coefficients(grid: Any, a: Any) -> Any:
    return a[0] * grid + a[1] ** 2


def single_in(grid: Any, a: float) -> Any:
    """A float64 result from an argument kept in float32."""
    return float(np.float32(a)) * grid


def single_out(grid: Any, a: float) -> Any:
    """A float64 result computed in float32: a small step moves some outputs and not others."""
    return (a * grid**0.37).astype(np.float32).astype(np.float64)


def slope(call: ForeignFunction, *values: Any) -> np.ndarray:
    """d output / d the first argument, as a backend asks for it."""
    arrays = [np.asarray(value, dtype=np.float64) for value in values]
    active = (True, *(False for _ in arrays[1:]))
    ranks = (1, *(array.ndim for array in arrays))
    return call.host_jacobian(ranks, active, None, GRID, *arrays)[0]


def differenced(fn: Any, step: Any, kind: str = "finite-difference") -> ForeignFunction:
    return ForeignFunction(fn, ["a"], jacobian=kind, step=step)


class TestTheDifferences:
    @pytest.mark.parametrize("step", [1e-3, -1e-3, 0.1, 3e-7])
    @pytest.mark.parametrize("a", [0.3, 1.0, 17.7, -2.0])
    def test_a_forward_difference_is_bit_identical_to_the_plain_quotient(
        self, step: float, a: float
    ) -> None:
        expected = (cube(GRID, a + step) - cube(GRID, a)) / ((a + step) - a)
        assert np.array_equal(slope(differenced(cube, step), a), expected)
        inside = ForeignModel(
            cube,
            output=GRID,
            parameters=[Parameter("a", st.uniform(-100.0, 200.0))],
            jacobian="finite-difference",
            step=step,
        )
        assert np.array_equal(slope(inside.foreign, a), expected)

    def test_a_central_difference_has_no_first_order_error(self) -> None:
        step, a = 1e-3, 1.5
        forward = slope(differenced(cube, step), a)
        central = slope(differenced(cube, step, "central-difference"), a)
        np.testing.assert_allclose(forward - 3 * a**2 * GRID, 3 * a * step * GRID, rtol=1e-3)
        np.testing.assert_allclose(central - 3 * a**2 * GRID, step**2 * GRID, rtol=1e-2)

    @pytest.mark.parametrize(
        ("kind", "calls"), [("finite-difference", 3), ("central-difference", 5)]
    )
    def test_what_a_gradient_costs(self, kind: str, calls: int) -> None:
        seen = []

        def counted(grid: Any, a: Any) -> Any:
            seen.append(a)
            return coefficients(grid, a)

        call = ForeignFunction(counted, ["a"], jacobian=kind, step=1e-3, version="t")
        slope(call, np.array([1.0, 2.0]))  # the value, then each element
        assert len(seen) == calls

    def test_a_relative_step_follows_the_value(self) -> None:
        a = 1e-8
        expected = GRID / (2.0 * math.sqrt(a))
        absolute = slope(differenced(root, 1e-5), a)
        assert np.all(np.abs(absolute / expected - 1.0) > 0.9)  # the survey's 94 per cent
        forward = slope(differenced(root, RelativeStep(1e-4)), a)
        np.testing.assert_allclose(forward, expected, rtol=3e-5)
        central = slope(differenced(root, RelativeStep(1e-4), "central-difference"), a)
        np.testing.assert_allclose(central, expected, rtol=1e-8)

    def test_a_relative_step_at_zero(self) -> None:
        with pytest.raises(ForeignDerivativeError, match=r"'a': at 0\.0 .*smallest="):
            slope(differenced(cube, RelativeStep(1e-3)), 0.0)
        floored = differenced(cube, RelativeStep(1e-3, smallest=1e-6))
        np.testing.assert_allclose(slope(floored, 0.0), 1e-12 * GRID)

    def test_relative_and_absolute_steps_mix(self) -> None:
        def fn(grid: Any, a: float, b: float) -> Any:
            return a * b * grid

        steps = {"a": 1e-3, "b": RelativeStep(-1e-3)}
        call = ForeignFunction(
            fn, ["a", "b"], jacobian="finite-difference", step=steps, version="t"
        )
        found = call.host_jacobian(
            (1, 0, 0), (True, True), None, GRID, np.array(2.0), np.array(3.0)
        )
        np.testing.assert_allclose(found[0], 3.0 * GRID)
        np.testing.assert_allclose(found[1], 2.0 * GRID)

    def test_where_a_relative_step_calls(self) -> None:
        """Each argument's own value, each point's own value, and the sign as given."""
        seen: list[tuple[float, float]] = []

        def fn(grid: Any, a: float, b: float) -> Any:
            seen.append((a, b))
            return a * b * grid

        steps = {"a": RelativeStep(0.5), "b": RelativeStep(-0.25)}
        call = ForeignFunction(
            fn, ["a", "b"], jacobian="finite-difference", step=steps, version="t"
        )
        a, b = np.array([2.0, 16.0]), np.array([64.0, 4.0])
        call.host_jacobian((1, 0, 0), (True, True), None, np.stack([GRID, GRID]), a, b)
        assert set(seen) == {
            *((2.0, 64.0), (3.0, 64.0), (2.0, 48.0)),
            *((16.0, 4.0), (24.0, 4.0), (16.0, 3.0)),
        }

    def test_one_side_that_does_not_respond_is_not_flat(self) -> None:
        def corner(grid: Any, a: float) -> Any:
            return max(a - 1.0, 0.0) * grid

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = slope(differenced(corner, 1e-3, "central-difference"), 1.0)
        np.testing.assert_allclose(found, 0.5 * GRID)

    @pytest.mark.parametrize("fraction", [0.0, 1.0, -2.0, math.nan])
    def test_a_fraction_that_is_none_is_refused(self, fraction: float) -> None:
        with pytest.raises(TransformationError, match="fraction"):
            RelativeStep(fraction)

    def test_a_floor_that_is_none_is_refused(self) -> None:
        with pytest.raises(TransformationError, match="smallest="):
            RelativeStep(1e-3, smallest=-1.0)

    def test_a_central_difference_needs_a_step(self) -> None:
        with pytest.raises(TransformationError, match="'central-difference' needs an explicit"):
            ForeignFunction(cube, ["a"], jacobian="central-difference")

    def test_the_record(self) -> None:
        """New options are recorded where they are used, and nowhere else."""
        plain = differenced(cube, 1e-3).describe()
        assert "approximate_jacobian" not in plain
        assert plain["step"] == {"a": 1e-3}
        relative = differenced(cube, RelativeStep(1e-3), "central-difference").describe()
        assert relative["step"] == {"a": {"fraction": 1e-3, "smallest": 0.0}}
        assert relative["gradient"] == relative["jacobian"] == "central-difference"
        rough = ForeignFunction(
            cube, ["a"], jacobian="finite-difference", step=1e-3, approximate_jacobian=True
        )
        assert rough.describe() == {**plain, "approximate_jacobian": True}

    def test_an_approximation_of_nothing_is_refused(self) -> None:
        with pytest.raises(TransformationError, match="none was given"):
            ForeignFunction(cube, ["a"], approximate_jacobian=True)


def bounded(prior: Any, step: Any = 1e-2, kind: str = "finite-difference", **more: Any) -> Any:
    seen: list[float] = []

    def fn(grid: Any, a: float) -> Any:
        seen.append(a)
        return a**2 * grid

    model = ForeignModel(
        fn,
        output=GRID,
        parameters=[Parameter("a", prior, **more)],
        jacobian=kind,
        step=step,
        version="t",
    )
    return model, seen


class TestTheBounds:
    @pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
    @pytest.mark.parametrize("step", [1e-2, -1e-2, RelativeStep(1e-2, smallest=1e-2)])
    @pytest.mark.parametrize("a", [0.0, 0.004, 0.01, 2.0, 3.99, 3.996, 4.0])
    def test_no_call_leaves_the_prior(self, kind: str, step: Any, a: float) -> None:
        model, seen = bounded(st.uniform(0.0, 4.0), step, kind)
        found = slope(model.foreign, a)
        assert min(seen) >= 0.0
        assert max(seen) <= 4.0
        # The difference of a square is out by the step, and a parabola's is not.
        error = 0.041 if kind == "finite-difference" else 1e-10
        np.testing.assert_allclose(found, 2.0 * a * GRID, atol=error * GRID.max())

    @pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
    @pytest.mark.parametrize("a", [1.0, 1.003, 1.005, 1.01])
    def test_a_prior_narrower_than_the_step(self, kind: str, a: float) -> None:
        model, seen = bounded(st.uniform(1.0, 0.01), 0.5, kind)
        found = slope(model.foreign, a)
        assert min(seen) >= 1.0
        assert max(seen) <= 1.01
        np.testing.assert_allclose(found, 2.0 * a * GRID, rtol=1e-2)

    @pytest.mark.parametrize("kind", ["finite-difference", "central-difference"])
    def test_a_value_just_outside_a_prior_narrower_than_the_step(self, kind: str) -> None:
        for a in (np.nextafter(1.0, 0.0), np.nextafter(1.01, 2.0)):
            model, seen = bounded(st.uniform(1.0, 0.01), 0.5, kind)
            slope(model.foreign, float(a))
            assert min(seen) >= min(a, 1.0)
            assert max(seen) <= max(a, 1.01)

    def test_rounding_does_not_carry_a_point_past_a_bound(self) -> None:
        prior = st.uniform(0.1, 0.7)
        low, high = prior.support()
        model, seen = bounded(prior, 0.5, "central-difference")
        points = np.linspace(low, high, 2001)
        grids = np.broadcast_to(GRID, (points.size, 3))
        model.foreign.host_jacobian((1, 0), (True,), None, grids, points)
        assert min(seen) >= low
        assert max(seen) <= high

    def test_the_slope_depends_on_the_value_alone(self) -> None:
        """Whatever was asked before, and whatever is asked beside it: NUTS needs that."""
        model, _ = bounded(st.uniform(0.0, 4.0))
        points = np.random.default_rng(1).permutation(np.linspace(0.0, 4.0, 81))
        together = model.foreign.host_jacobian(
            (1, 0), (True,), None, np.broadcast_to(GRID, (81, 3)), points
        )[0]
        for point, row in list(zip(points, together, strict=True))[::-1]:
            assert np.array_equal(slope(model.foreign, point), row)

    def test_a_value_outside(self) -> None:
        """Rounded just past a bound: stepped inwards. Far past it, as if there were none."""
        model, seen = bounded(st.uniform(0.0, 4.0))
        slope(model.foreign, 4.0 + 1e-9)
        assert max(seen) == 4.0 + 1e-9
        seen.clear()
        slope(model.foreign, 5.0)
        assert seen == [5.0, 5.01]

    def test_a_bound_on_one_side(self) -> None:
        model, seen = bounded(st.halfnorm(0.0, 1.0), -1e-2)
        slope(model.foreign, 0.001)
        assert seen == [0.001, 0.011]
        model, seen = bounded(st.norm(0.0, 1.0), -1e-2)
        slope(model.foreign, 0.001)
        assert min(seen) < 0.0

    def test_an_array_with_bounds_of_its_own(self) -> None:
        def fn(grid: Any, a: Any) -> Any:
            assert 0.0 <= a[0] <= 1.0
            assert 0.0 <= a[1] <= 5.0
            return a[0] * grid + a[1]

        prior = st.uniform(0.0, np.array([1.0, 5.0]))
        parameter = Parameter("a", prior, shape=(2,), bijection=None)
        model = ForeignModel(
            fn,
            output=GRID,
            parameters=[parameter],
            jacobian="central-difference",
            step=1e-2,
            version="t",
        )
        found = slope(model.foreign, np.array([1.0, 5.0]))
        np.testing.assert_allclose(found, np.stack([GRID, np.ones(3)], axis=-1), atol=1e-10)

    def test_which_parameters_have_bounds(self) -> None:
        def fn(grid: Any, **values: Any) -> Any:
            return grid

        parameters = [
            Parameter("width", st.uniform(0.0, 2.0)),
            Parameter("free", st.norm(0.0, 1.0)),
            Parameter("held", value=3.0, fixed=True),
            Parameter("positive", HierarchicalPrior("halfnorm", {"scale": "width"})),
            Parameter("share", HierarchicalPrior("beta", {"a": "width"}, kwds={"b": 2.0})),
            Parameter(
                "moving",
                HierarchicalPrior("uniform", {"scale": "width"}),
                bijection=Logit(0.0, 10.0),
            ),
            Parameter("anywhere", HierarchicalPrior("norm", {"scale": "width"}, kwds={"loc": 0.0})),
            Parameter("twice", Derived("2 * width")),
        ]
        model = ForeignModel(
            fn,
            output=GRID,
            parameters=parameters,
            jacobian="finite-difference",
            step=1e-2,
            version="t",
        )
        ends = {name: tuple(map(float, pair)) for name, pair in model.foreign._bounds.items()}
        assert ends == {"width": (0.0, 2.0), "positive": (0.0, math.inf), "share": (0.0, 1.0)}

    def test_a_new_prior_brings_its_own_bounds(self) -> None:
        model, seen = bounded(st.uniform(0.0, 4.0))
        model.demote_parameter("a", value=1.0)
        model.promote_buffer("a", prior=st.uniform(0.0, 2.0))
        slope(model.foreign, 2.0)
        assert max(seen) == 2.0

    def test_they_travel_with_a_pickle(self) -> None:
        model = ForeignModel(
            cube,
            output=GRID,
            parameters=[Parameter("a", st.uniform(0.0, 4.0))],
            jacobian="finite-difference",
            step=1e-2,
        )
        again = pickle.loads(pickle.dumps(model))
        assert np.array_equal(slope(again.foreign, 4.0), slope(model.foreign, 4.0))


def wrong(grid: Any, a: float) -> dict[str, Any]:
    return {"a": 2.0 * a**2 * grid}


def right(grid: Any, a: float) -> dict[str, Any]:
    return {"a": 3.0 * a**2 * grid}


class TestCheckJacobian:
    def test_a_good_step_passes(self) -> None:
        for kind in ("finite-difference", "central-difference"):
            report = check_jacobian(differenced(cube, 1e-4, kind), {"a": 1.3}, grid=GRID)
            assert report.ok
            assert report.slopes[0].parameter == "a"

    @pytest.mark.parametrize("fn", [single_in, single_out])
    @pytest.mark.parametrize("scale", [0.4, 0.7, 1.1, 1.5, 2.3, 3.7])
    def test_a_step_near_float32_rounding_is_flagged(self, fn: Any, scale: float) -> None:
        """Some outputs move, some do not, no run would warn, and the slope is wrong."""
        a = 60.1
        call = differenced(fn, scale * float(np.spacing(np.float32(a))))
        report = check_jacobian(call, {"a": a}, grid=np.geomspace(1.0, 9.7, 24))
        assert [slope.verdict for slope in report.problems] in (["unstable"], ["zero"])

    def test_the_outputs_that_did_not_move_are_counted(self) -> None:
        a, grid = 60.1, np.geomspace(1.0, 9.7, 24)
        call = differenced(single_out, 1.1 * float(np.spacing(np.float32(a))))
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # a run would be silent, and so is the check
            found = call.host_jacobian((1, 0), (True,), None, grid, np.array(a))[0]
            (only,) = check_jacobian(call, {"a": a}, grid=grid).slopes
        assert 0 < np.sum(found == 0.0) < 24
        assert only.verdict == "unstable"
        assert 0 < only.unmoved < 24
        assert f"{only.unmoved} of 24 outputs" in only.message

    def test_a_flat_routine_is_flagged(self) -> None:
        report = check_jacobian(differenced(flat, 1e-3), {"a": 1.0}, grid=GRID)
        assert not report.ok
        assert report.slopes[0].verdict == "zero"
        assert "bit-identical" in report.slopes[0].message

    @pytest.mark.parametrize("own", [False, True], ids=["differenced", "user"])
    def test_a_zero_slope_of_outputs_that_respond(self, own: bool) -> None:
        def dip(grid: Any, a: float) -> Any:
            return (1.0 + a**2) * grid

        def dip_slope(grid: Any, a: float) -> Any:
            return {"a": 2.0 * a * grid}

        call = differenced(dip, 1e-3, "central-difference")
        if own:
            call = ForeignFunction(dip, ["a"], jacobian=dip_slope)
        step = 1e-3 if own else None
        (only,) = check_jacobian(call, {"a": 0.0}, grid=GRID, step=step).slopes
        assert only.verdict == "zero"
        assert "The outputs do respond" in only.message
        assert "bit-identical" not in only.message

    def test_an_output_that_barely_responds(self) -> None:
        """Its slope is lost in float32, the verdict is about the others, and it is named."""
        weight = np.array([1.0, 1.0, 2e-3])

        def fn(grid: Any, a: float) -> Any:
            return (grid * (1.0 + weight * (a - 1.3))).astype(np.float32).astype(np.float64)

        call = ForeignFunction(fn, ["a"], jacobian="finite-difference", step=1e-4, version="t")
        (only,) = check_jacobian(call, {"a": 1.3}, grid=GRID).slopes
        assert only.verdict == "ok"
        assert only.worst_output > 0.05 > only.disagreement
        assert "One output's own slope" in only.message

    def test_an_output_near_zero_hides_nothing(self) -> None:
        def fn(grid: Any, a: float) -> Any:
            return np.array([a - 1.0 + 1e-9, a, a])

        def jacobian(grid: Any, a: float) -> Any:
            return {"a": np.array([1.0, 1.0, 2.0])}

        call = ForeignFunction(fn, ["a"], jacobian=jacobian, version="t")
        (only,) = check_jacobian(call, {"a": 1.0}, grid=GRID, step=1e-3).slopes
        assert only.verdict == "disagrees"

    def test_the_second_step_scales_the_floor_too(self) -> None:
        def fn(grid: Any, a: float) -> Any:
            return (a + a**2) * grid

        call = differenced(fn, RelativeStep(1e-3, smallest=0.5))
        (only,) = check_jacobian(call, {"a": 0.0}, grid=GRID).slopes
        assert only.verdict == "unstable"

    def test_a_flat_check_does_not_use_up_the_warning(self) -> None:
        call = differenced(flat, 1e-3)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            check_jacobian(call, {"a": 1.0}, grid=GRID)
        with pytest.warns(UserWarning, match="did not respond"):
            slope(call, 1.0)

    def test_a_step_that_sees_the_curvature_is_flagged(self) -> None:
        (only,) = check_jacobian(differenced(cube, 0.5), {"a": 1.0}, grid=GRID).slopes
        assert only.verdict == "unstable"
        assert only.unmoved == 0

    def test_a_jacobian_of_the_users(self) -> None:
        good = ForeignFunction(cube, ["a"], jacobian=right)
        assert check_jacobian(good, {"a": 1.3}, grid=GRID, step=1e-4).ok
        (only,) = check_jacobian(
            ForeignFunction(cube, ["a"], jacobian=wrong), {"a": 1.3}, grid=GRID, step=1e-4
        ).slopes
        assert only.verdict == "disagrees"
        assert only.disagreement == pytest.approx(1.0 / 3.0, rel=1e-3)
        with pytest.raises(TransformationError, match="pass step="):
            check_jacobian(good, {"a": 1.3}, grid=GRID)

    def test_a_poor_reference_is_not_blamed_on_the_users_jacobian(self) -> None:
        call = ForeignFunction(cube, ["a"], jacobian=right)
        (only,) = check_jacobian(call, {"a": 1.0}, grid=GRID, step=0.9).slopes
        assert only.verdict == "unstable"

    def test_one_wrong_output_among_faint_ones(self) -> None:
        """Four decades below the brightest, where a comparison of raw slopes sees nothing."""
        scale = np.array([1.0, 1.0, 1e-4])

        def fn(grid: Any, a: float) -> Any:
            return a * scale

        def jacobian(grid: Any, a: float) -> Any:
            return {"a": scale * np.array([1.0, 1.0, -1.0])}

        call = ForeignFunction(fn, ["a"], jacobian=jacobian, version="t")
        assert (
            check_jacobian(call, {"a": 2.0}, grid=GRID, step=1e-3).slopes[0].verdict == "disagrees"
        )

    def test_each_element_of_an_array(self) -> None:
        call = differenced(coefficients, 1e-4)
        report = check_jacobian(call, {"a": np.array([1.0, 2.0])}, grid=GRID)
        assert [s.parameter for s in report.slopes] == ["a[0]", "a[1]"]
        assert report.ok
        assert "a[1] at 2: ok" in str(report)

    def test_what_cannot_be_judged(self) -> None:
        lost = check_jacobian(differenced(cube, 1e-20), {"a": 1.0}, grid=GRID)
        assert lost.slopes[0].verdict == "failed"
        assert "rounding" in lost.slopes[0].message

        def fails(grid: Any, a: float) -> Any:
            return np.full(grid.shape, np.nan)

        call = ForeignFunction(fails, ["a"], jacobian="finite-difference", step=1e-3, version="t")
        assert check_jacobian(call, {"a": 1.0}, grid=GRID).slopes[0].verdict == "failed"

    def test_a_model_fills_in_what_is_not_free(self) -> None:
        def fn(grid: Any, a: float, b: float, c: float) -> Any:
            return a * b * c * grid

        model = ForeignModel(
            fn,
            output=GRID,
            parameters=[
                Parameter("a", st.uniform(0.0, 4.0)),
                Parameter("b", value=2.0, fixed=True),
                Parameter("c", Derived("3 * a")),
            ],
            jacobian="finite-difference",
            step=1e-4,
            version="t",
        )
        report = check_jacobian(model, {"a": 4.0})
        assert [s.parameter for s in report.slopes] == ["a", "c"]
        assert report.ok

    def test_nothing_to_check(self) -> None:
        with pytest.raises(TransformationError, match="none to check"):
            check_jacobian(ForeignFunction(cube, ["a"]), {"a": 1.0}, grid=GRID)
        with pytest.raises(TransformationError, match="grid="):
            check_jacobian(differenced(cube, 1e-3), {"a": 1.0})
