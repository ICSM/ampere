"""The gradient flag of a problem whose steps, noise or helpers run a host callable (W8.20)."""

from __future__ import annotations

import concurrent.futures
import dataclasses
import functools
import importlib
import importlib.util
import warnings
from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

from ampere.core import (
    Dataset,
    DatasetCollection,
    Derived,
    FittingProblem,
    ForeignDerivativeError,
    ForeignFunction,
    GaussianFamily,
    Instrument,
    Likelihood,
    LoweringError,
    Parameter,
    RotationCoupling,
    Spectrum,
    TransformationError,
    foreign,
    realise,
)
from ampere.core import ForeignModel as CoreForeignModel
from ampere.inference import (
    BlackjaxEngine,
    EmceeEngine,
    EngineError,
    NumpyroEngine,
    NUTSEngine,
    VIEngine,
    optimise,
)

GRID = np.array([1.0, 2.0, 4.0, 8.0])
SLOPE = {"jacobian": "finite-difference", "step": 1e-6}
FREE = st.uniform(0.5, 1.0)


@dataclasses.dataclass(frozen=True)
class Native:
    name: str
    module: Any
    grad: Callable[..., Any]
    vmap: Callable[..., Any]
    jit: Callable[..., Any]
    asarray: Callable[[Any], Any]
    cut: Callable[[Any], Any]

    @property
    def raised(self) -> Any:
        """What reaches the user: jax wraps a callback's exception, in one of two types."""
        if self.name == "torch":
            return TransformationError
        import jax

        return (TransformationError, jax.errors.JaxRuntimeError, ValueError)


@pytest.fixture(params=["jax", "torch"])
def native(request: pytest.FixtureRequest) -> Native:
    if importlib.util.find_spec(request.param) is None:
        pytest.skip(f"needs ampere[{request.param}]")
    module = importlib.import_module(f"ampere.backends.{request.param}")
    if request.param == "jax":
        import jax

        module.configure_x64()
        cut = jax.lax.stop_gradient
        return Native("jax", module, jax.grad, jax.vmap, jax.jit, jax.numpy.asarray, cut)
    import torch

    def same(fn: Any) -> Any:
        return fn

    def cut(value: Any) -> Any:
        return torch.as_tensor(value).detach()

    return Native("torch", module, torch.func.grad, torch.func.vmap, same, torch.as_tensor, cut)


def level(grid: Any, value: float) -> Any:
    return np.full(grid.shape, value)


class Helper:
    """An object of the user's own, which declares nothing to anybody."""

    def __init__(self, routine: Any) -> None:
        self.routine = routine

    def __call__(self, grid: Any, value: Any) -> Any:
        return self.routine(grid, {"value": value})


def step(native: Native, scale: Any = FREE, *, cut: bool = False, **kwargs: Any) -> Any:
    """A calibration factor by way of a host callable, held in a helper object."""

    class Gain(native.module.CalibrationScale):
        def __init__(self) -> None:
            super().__init__(scale, label="gain")
            self.helper = Helper(native.module.ForeignFunction(level, ["value"], **kwargs))

        def apply_flux(self, flux: Any, grid: Any, values: Any) -> Any:
            value = self.context(values)["scale"]
            return flux * self.helper(grid, native.cut(value) if cut else value), grid

        def apply(self, samples: Any, values: Any) -> Any:
            factor = self.helper(samples.spectral_axis.values.copy(), self.context(values)["scale"])
            return samples.with_values(np.asarray(samples.values) * np.asarray(factor))

    return Gain()


def direct_step(native: Native, **kwargs: Any) -> Any:
    """The same routine as a direct attribute of the step."""
    built = step(native, **kwargs)
    built.routine = built.helper.routine
    return built


def noise(native: Native, **kwargs: Any) -> Any:
    """A fractional model uncertainty by way of a host callable."""

    class Fraction(native.module.FractionalModelNoise):
        def __init__(self) -> None:
            super().__init__(st.uniform(0.01, 0.5))
            self.routine = native.module.ForeignFunction(level, ["value"], **kwargs)

        def _added(self, values: Any, predicted: Any) -> Any:
            grid = native.asarray(GRID.copy())
            return self.routine(grid, {"value": self.context(values)["f"]}) * predicted

        def sigma_jax(
            self, observed: Any, retain: Any, values: Any, *, predicted: Any, base: Any = None
        ) -> Any:
            return (0.01 + self._added(values, predicted) ** 2) ** 0.5

        def sigma_tensor(self, base: Any, values: Any, *, predicted: Any) -> Any:
            return (base**2 + self._added(values, predicted) ** 2) ** 0.5

        def sigma(self, observed: Any, retain: Any, values: Any, *, predicted: Any = None) -> Any:
            added = np.asarray(self._added(values, native.asarray(np.array(predicted))))
            return np.sqrt(0.01 + added**2)

    return Fraction()


def observed() -> Spectrum:
    return Spectrum(GRID * u.um, GRID * u.Jy, uncertainty=np.full(4, 0.1) * u.Jy)


def line(native: Native) -> Any:
    return native.module.PowerLaw(GRID, norm=st.uniform(0.5, 1.0), index=st.norm(1.0, 0.3))


def problem(native: Native, *steps: Any, noise: Any = None, model: Any = None) -> FittingProblem:
    likelihood = Likelihood(GaussianFamily(), noise or native.module.IndependentNoise())
    return FittingProblem(
        model or line(native),
        [Dataset(observed(), Instrument(list(steps)), likelihood=likelihood)],
        seed=1,
    )


HOLDINGS: dict[str, tuple[Callable[..., FittingProblem], str]] = {
    "step": (
        lambda native, **kwargs: problem(native, direct_step(native, **kwargs)),
        "default.instrument.gain.routine",
    ),
    "helper on a step": (
        lambda native, **kwargs: problem(native, step(native, **kwargs)),
        "default.instrument.gain.helper.routine",
    ),
    "noise model": (
        lambda native, **kwargs: problem(native, noise=noise(native, **kwargs)),
        "default.likelihood.noise.routine",
    ),
}


def short_runs(target: FittingProblem) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nuts = NUTSEngine(target).run(draws=10, warmup=10, chains=1)
        vi = VIEngine(target).run(draws=10, steps=10)
    for run in (nuts, vi):
        for name in target.parameters.free_names:
            assert np.isfinite(np.asarray(run["posterior"][name])).all()


@pytest.mark.parametrize("where", sorted(HOLDINGS))
class TestWhereverItIsHeld:
    def test_without_a_jacobian_the_gradient_engines_refuse_by_name(
        self, native: Native, where: str
    ) -> None:
        build, path = HOLDINGS[where]
        target = build(native)
        assert target.differentiable is False
        for engine in (NUTSEngine, VIEngine):
            with pytest.raises(EngineError) as caught:
                engine(target)
            assert path in str(caught.value)
            assert f"{__name__}.level" in str(caught.value)
            assert "jacobian=" in str(caught.value)
        with pytest.raises(EngineError, match="level"):
            optimise(target, method="map")

    def test_with_one_they_accept_and_run(self, native: Native, where: str) -> None:
        target = HOLDINGS[where][0](native, **SLOPE)
        assert target.differentiable is True
        assert target.underivable_functions == {}
        short_runs(target)

    def test_the_core_class_has_no_gradient_here_whatever_it_declares(
        self, native: Native, where: str
    ) -> None:
        """``ampere.core.ForeignFunction`` runs in numpy: in a native piece it cuts the graph."""
        target = HOLDINGS[where][0](native, **SLOPE)
        holder = target.datasets["default"]
        part = holder.likelihood.noise if where == "noise model" else holder.instrument.steps[0]
        part.routine = ForeignFunction(level, ["value"], **SLOPE)  # type: ignore[attr-defined]
        again = FittingProblem(target.models["model"], [holder], validate=False)
        assert again.differentiable is False


def test_the_gradient_through_a_step_is_the_native_step_s(native: Native) -> None:
    mine = realise(problem(native, step(native, **SLOPE)))
    theirs = realise(problem(native, native.module.CalibrationScale(FREE, label="gain")))
    point = native.asarray(np.array([0.3, -0.2, 0.4]))
    np.testing.assert_allclose(
        np.asarray(native.grad(mine.log_prob_unconstrained)(point)),
        np.asarray(native.grad(theirs.log_prob_unconstrained)(point)),
        rtol=1e-4,
    )


@pytest.mark.parametrize("where", ["kernel", "family", "joint noise group"])
def test_the_pieces_with_no_flag_of_their_own_are_asked_too(native: Native, where: str) -> None:
    routine = native.module.ForeignFunction(level, ["value"])
    kernel = native.module.Matern32(1.0, st.uniform(0.5, 4.0))
    family = GaussianFamily()
    solver = native.module.DenseGP()
    if where != "joint noise group":
        gp = native.module.GaussianProcessNoise(kernel, solver)
        datasets: Any = [Dataset(observed(), likelihood=Likelihood(family, gp))]
    else:
        joint = native.module.JointGaussianProcessNoise(
            kernel, solver, datasets=("a", "b"), coupling=RotationCoupling(0.5, -1.0, -1.0)
        )
        plain = native.module.IndependentNoise
        members = [
            Dataset(observed(), likelihood=Likelihood(GaussianFamily(), plain()), label=label)
            for label in "ab"
        ]
        datasets = DatasetCollection(members, joint={"group": joint})
    assert FittingProblem(line(native), datasets).differentiable is True
    held = {"kernel": kernel, "family": family}.get(where, kernel)
    object.__setattr__(held, "helper", Helper(routine))
    target = FittingProblem(line(native), datasets)
    assert target.differentiable is False
    with pytest.raises(EngineError, match=r"helper\.routine"):
        NUTSEngine(target)


# -- the arguments are all held fixed --------------------------------------------------


class TestFixedArguments:
    def test_declared_and_true(self, native: Native) -> None:
        assert problem(native, step(native, 1.1)).differentiable is False
        target = problem(native, step(native, 1.1, fixed_arguments=True))
        assert target.differentiable is True
        short_runs(target)

    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine])
    @pytest.mark.parametrize("cut", [False, True], ids=["differentiated", "cut from the graph"])
    def test_declared_and_false_stops_the_run(self, native: Native, engine: Any, cut: bool) -> None:
        """Cut from the graph, nothing asks for the derivative: only the check can tell."""
        target = problem(native, step(native, FREE, cut=cut, fixed_arguments=True))
        assert target.differentiable is True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(native.raised, match="fixed_arguments=True") as caught:
                short = {"draws": 10, "steps" if engine is VIEngine else "warmup": 10}
                engine(target).run(**short)
        assert "level" in str(caught.value)

    def test_a_gradient_free_run_stops_too(self, native: Native) -> None:
        """Its density would be right, but the declaration is wrong, and the next engine's fit."""
        target = problem(native, step(native, FREE, fixed_arguments=True))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(native.raised, match="fixed_arguments=True"):
                EmceeEngine(target, walkers=8).run(5, initial="prior")

    def test_the_check_holds_inside_a_compiled_and_a_mapped_call(self, native: Native) -> None:
        call = native.module.ForeignFunction(level, ["value"], fixed_arguments=True)
        grid = native.asarray(GRID.copy())
        compiled = native.jit(lambda value: call(grid, {"value": value}))
        for _ in range(2):
            np.testing.assert_allclose(np.asarray(compiled(native.asarray(1.5))), 1.5)
        with pytest.raises(native.raised, match=r"'value' changed: it was 1\.5"):
            np.asarray(compiled(native.asarray(1.6)))
        mapped = native.vmap(lambda value: call(grid, {"value": value}))
        np.testing.assert_allclose(np.asarray(mapped(native.asarray(np.full(3, 1.5)))), 1.5)
        with pytest.raises(native.raised, match="'value' changed"):
            np.asarray(mapped(native.asarray(np.array([1.5, 1.5, 1.6]))))

    def test_a_grid_that_moves_with_a_parameter_raises_and_is_not_a_silent_zero(
        self, native: Native
    ) -> None:
        call = native.module.ForeignFunction(level, ["value"], fixed_arguments=True)
        grid = native.asarray(GRID.copy())
        shifted = native.grad(lambda z: call(grid * (1.0 + z), {"value": 1.5}).sum())
        with pytest.raises(ForeignDerivativeError, match="with respect to its grid"):
            shifted(native.asarray(0.5))

    def test_a_foreign_model_works_it_out(self, native: Native) -> None:
        def built(*parameters: Parameter) -> FittingProblem:
            model = native.module.ForeignModel(level, output=GRID, parameters=list(parameters))
            free = native.module.CalibrationScale(FREE, label="gain")
            return problem(native, free, model=model)

        assert built(Parameter("value", st.uniform(0, 5))).differentiable is False
        target = built(Parameter("value", value=4.0, fixed=True))
        assert target.differentiable is True
        assert target.models["model"].DIFFERENTIABLE is True
        short_runs(target)

    def test_a_foreign_model_freed_after_it_was_built_is_asked_again(self, native: Native) -> None:
        model = native.module.ForeignModel(
            level, output=GRID, parameters=[Parameter("value", value=4.0, fixed=True)]
        )
        model.demote_parameter("value")
        assert problem(native, model=model).differentiable is True
        model.promote_buffer("value", prior=st.uniform(0, 5))
        assert problem(native, model=model).differentiable is False


# -- a ForeignModel that is a part of another piece ------------------------------------------


def composite(native: Native, *parameters: Parameter, how: str = "own value", **kwargs: Any) -> Any:
    """A native line over a background that is a ``ForeignModel``.

    *how* says what the outer model passes for the inner one's argument: its own
    fixed value, or the outer model's free parameter, whole or cut from the graph.
    """

    class Sum(native.module.PortableModel):
        def __init__(self) -> None:
            super().__init__(GRID)
            self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
            self.background = native.module.ForeignModel(
                level, output=GRID, parameters=list(parameters), **kwargs
            )

        def _flux(self, grid: Any, context: Any) -> Any:
            norm = context["norm"]
            value = {"own value": 0.5, "free": norm, "cut": native.cut(norm)}[how]
            return norm * grid + self.background.foreign(grid, {"value": value})

    return Sum()


FIXED = Parameter("value", value=0.5, fixed=True)
#: A place the walk does not look.
BLIND: dict[str, Any] = {}


def raised_by(native: Native) -> tuple[Any, ...]:
    return native.raised if isinstance(native.raised, tuple) else (native.raised,)


def summed(native: Native, background: Callable[..., Any]) -> Any:
    """A native line over *background*``(model, grid, norm)``; the model holds one all fixed."""

    class Sum(native.module.PortableModel):
        def __init__(self) -> None:
            super().__init__(GRID)
            self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
            self.background = native.module.ForeignModel(level, output=GRID, parameters=[FIXED])

        def _flux(self, grid: Any, context: Any) -> Any:
            return context["norm"] * grid + background(self, grid, context["norm"])

    return Sum()


def elsewhere(native: Native, *, moving: bool, directly: bool = False, routine: Any = None) -> Any:
    """One whose routine is called where no mark of the evaluation's reaches it.

    On jax by a helper that is compiled, and first traced when the problem is composed;
    on torch by a worker thread.
    """

    def call(grid: Any, value: Any) -> Any:
        return (routine or model.background.foreign)(grid, {"value": value})

    compiled = native.jit(call)

    def background(model: Any, grid: Any, norm: Any) -> Any:
        value = native.cut(norm) if moving else native.asarray(0.5)
        beside = call(grid, 0.5) if directly else 0.0
        if native.name == "jax":
            return beside + compiled(grid, value)
        with concurrent.futures.ThreadPoolExecutor(1) as worker:
            return beside + worker.submit(call, grid, value).result()

    model = summed(native, background)
    if routine is not None:
        model.background = routine
    return model


class TestAForeignModelInsideAnother:
    def test_with_every_parameter_fixed_it_is_accepted_and_runs(self, native: Native) -> None:
        target = problem(native, model=composite(native, FIXED))
        assert target.models["model"].background.DIFFERENTIABLE is True
        assert target.differentiable is True
        short_runs(target)

    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine])
    def test_one_called_with_other_values_stops_the_run(self, native: Native, engine: Any) -> None:
        """Its parameters say fixed; the piece round it passes something that varies."""
        target = problem(native, model=composite(native, FIXED, how="cut"))
        assert target.differentiable is True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(native.raised, match="to a ForeignModel whose param"):
                short = {"draws": 10, "steps" if engine is VIEngine else "warmup": 10}
                engine(target).run(**short)

    def test_the_refusal_s_advice_can_be_followed(self, native: Native) -> None:
        free = Parameter("value", st.uniform(0, 1))
        target = problem(native, model=composite(native, free))
        assert target.differentiable is False
        with pytest.raises(EngineError) as caught:
            NUTSEngine(target)
        assert "model.background.foreign" in str(caught.value)
        assert "fixed=True on every Parameter of a ForeignModel" in str(caught.value)
        assert problem(native, model=composite(native, FIXED)).differentiable is True
        assert problem(native, model=composite(native, free, **SLOPE)).differentiable is True

    @pytest.mark.parametrize("how", ["free", "cut"])
    def test_a_gradient_free_fit_is_not_held(self, native: Native, how: str) -> None:
        """No derivative can be missing from a fit that asks for none."""
        target = problem(native, model=composite(native, FIXED, how=how))
        plain = [target.log_prob([norm]) for norm in (0.6, 0.9, 1.2)]
        assert np.isfinite(plain).all()
        assert len(set(plain)) == 3
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = EmceeEngine(target, walkers=8).run(5, initial="prior")
            assert optimise(target, method="scipy", starts=1).route == "scipy"
        assert run.attrs["ampere_realised"], "it would otherwise not go through realise at all"

    @pytest.mark.parametrize("gradient", [True, False])
    def test_a_realisation_is_held_unless_no_gradient_is_wanted(
        self, native: Native, gradient: bool
    ) -> None:
        target = problem(native, model=composite(native, FIXED, how="cut"))
        density = realise(target, gradient=gradient).log_prob_unconstrained
        density(native.asarray(np.zeros(1)))  # the reference values
        if gradient:
            with pytest.raises(native.raised, match="has no derivative"):
                density(native.asarray(np.ones(1)))
        else:
            assert np.isfinite(float(density(native.asarray(np.ones(1)))))

    def test_nor_where_capabilities_were_given_by_hand(self, native: Native) -> None:
        model = composite(native, FIXED, how="cut")
        given = problem(native).capabilities
        likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
        data = Dataset(observed(), likelihood=likelihood)
        target = FittingProblem(model, [data], seed=1, capabilities=given)
        density = NUTSEngine(target).density
        assert np.isfinite(float(density(native.asarray(np.ones(1)))))

    def test_a_density_of_the_caller_s_own_is_held_too(self, native: Native) -> None:
        target = problem(native, model=composite(native, FIXED, how="cut"))
        own = native.module.lower_problem(target).log_prob_unconstrained
        for engine in (NUTSEngine, VIEngine):
            density = engine(target, density=own).density
            density(native.asarray(np.zeros(1)))
            with pytest.raises(native.raised, match="has no derivative"):
                density(native.asarray(np.ones(1)))
        assert np.isfinite(float(own(native.asarray(np.ones(1)))))

    def test_another_problem_does_not_let_it_go(self, native: Native) -> None:
        """The check belongs to the engine that asks for the gradient."""
        model = composite(native, FIXED, how="cut")
        target = problem(native, model=model)
        engine = NUTSEngine(target)
        other = problem(native, direct_step(native), model=model)
        assert other.differentiable is False
        other.log_prob(other.sample_prior())
        for held in (engine, NUTSEngine(target)):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with pytest.raises(native.raised, match="has no derivative"):
                    held.run(draws=10, warmup=10, chains=1)

    def test_one_may_serve_two_pieces_with_a_constant_each(self, native: Native) -> None:
        inner = native.module.ForeignModel(level, output=GRID, parameters=[FIXED])

        class Sum(native.module.PortableModel):
            def __init__(self, *constants: float) -> None:
                super().__init__(GRID)
                self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
                self.constants, self.background = constants, inner

            def _flux(self, grid: Any, context: Any) -> Any:
                flux = context["norm"] * grid
                for constant in self.constants:
                    flux = flux + self.background.foreign(grid, {"value": constant})
                return flux

        first, second = problem(native, model=Sum(0.2)), problem(native, model=Sum(0.4, 0.1))
        before = first.log_prob([1.0])
        assert second.log_prob([1.0]) != before
        assert first.log_prob([1.0]) == before
        likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
        both = FittingProblem(
            {"a": Sum(0.2), "b": Sum(0.4)},
            [Dataset(observed(), label=f"{m}_data", model=m, likelihood=likelihood) for m in "ab"],
            seed=1,
        )
        for target in (first, second, both):
            assert target.differentiable is True
            short_runs(target)
        first.models["model"].constants = (0.3,)  # another fit of the same problem object
        short_runs(first)

    def test_a_stack_of_constants_is_not_a_change(self, native: Native) -> None:
        """The first evaluation says what may be passed, and one call may pass several."""
        stack = native.asarray(np.array([0.1, 0.2, 0.3]))

        class Layers(native.module.PortableModel):
            def __init__(self, *, moving: bool) -> None:
                super().__init__(GRID)
                self.register_parameter(Parameter("norm", st.uniform(0.5, 1.0)))
                self.moving = moving
                self.layer = native.module.ForeignModel(level, output=GRID, parameters=[FIXED])

            def _flux(self, grid: Any, context: Any) -> Any:
                norm = context["norm"]
                values = stack * native.cut(norm) if self.moving else stack
                layers = native.vmap(lambda value: self.layer.foreign(grid, {"value": value}))
                return norm * grid + layers(values).sum(0)

        short_runs(problem(native, model=Layers(moving=False)))
        moving = problem(native, model=Layers(moving=True))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(native.raised, match="has no derivative"):
                NUTSEngine(moving).run(draws=10, warmup=10, chains=1)

    def test_a_sampler_without_gradients_on_the_native_path_is_not_held(
        self, native: Native
    ) -> None:
        if native.name != "jax":
            pytest.skip("numpyro is a jax library")
        target = problem(native, model=composite(native, FIXED, how="cut"))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = NumpyroEngine(target, method="sa").run(draws=20, warmup=20, chains=1)
        assert np.isfinite(np.asarray(run["posterior"]["model.norm"])).all()
        assert NumpyroEngine(target, method="barker").realisation.held_arguments is not None

    @pytest.mark.parametrize("cut", [True, False], ids=["moving", "constant"])
    def test_a_call_that_cannot_be_held_is_refused_before_the_fit(
        self, native: Native, cut: bool
    ) -> None:
        """A helper compiled beforehand keeps its trace; another thread has no mark of its own.

        Nothing can tell a constant from a moving value there, so both are refused.
        """
        target = problem(native, model=elsewhere(native, moving=cut))
        assert target.differentiable is True
        for engine in (NUTSEngine, VIEngine):
            with pytest.raises(EngineError, match="cannot be checked") as caught:
                engine(target)
            said = str(caught.value)
            assert "model.background.foreign" in said
            assert "compiled with jit" in said
            assert "another thread" in said
            assert "capabilities=" in said
            assert "prior family" not in said
        with pytest.raises((EngineError, LoweringError), match="cannot be checked"):
            optimise(target, method="map")
        assert np.isfinite(target.log_prob([1.0]))
        realise(target, gradient=False)

    def test_beside_a_call_that_is_held_too(self, native: Native) -> None:
        model = elsewhere(native, moving=True, directly=True)
        with pytest.raises(EngineError, match="cannot be checked"):
            NUTSEngine(problem(native, model=model))

    def test_the_refusal_can_be_lifted_in_the_ways_it_names(self, native: Native) -> None:
        constant = elsewhere(native, moving=False)
        given = problem(native).capabilities
        likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
        data = Dataset(observed(), likelihood=likelihood)
        NUTSEngine(FittingProblem(constant, [data], seed=1, capabilities=given))

        checked = native.module.ForeignFunction(level, ["value"], fixed_arguments=True)
        NUTSEngine(problem(native, model=elsewhere(native, moving=False, routine=checked)))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            moving = elsewhere(native, moving=True, routine=checked)
            with pytest.raises((EngineError, *raised_by(native)), match="'value' changed"):
                NUTSEngine(problem(native, model=moving)).run(draws=10, warmup=10, chains=1)

    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine, BlackjaxEngine])
    def test_a_density_compiled_and_traced_beforehand(self, native: Native, engine: Any) -> None:
        if native.name != "jax":
            pytest.skip("torch keeps no trace")
        if engine is BlackjaxEngine:
            pytest.importorskip("blackjax")
        gain = native.module.CalibrationScale(FREE, label="gain")
        target = problem(native, gain, model=composite(native, FIXED, how="cut"))
        density = native.jit(native.module.lower_problem(target).log_prob_unconstrained)
        density(native.asarray(np.zeros(2)))
        with pytest.raises(EngineError, match="cannot be checked"):
            engine(target, density=density)

    def test_one_never_called_is_warned_about(self, native: Native) -> None:
        """A model may keep several and use one, so this is not a refusal; nor is it silent."""
        spare = composite(native, FIXED)
        spare.spare = native.module.ForeignModel(level, output=GRID, parameters=[FIXED])
        with pytest.warns(UserWarning, match="was not called when the density") as caught:
            NUTSEngine(problem(native, model=spare))
        said = [str(w.message) for w in caught if "was not called" in str(w.message)]
        assert len(said) == 1
        assert "model.spare.foreign" in said[0]
        assert "model.background.foreign" not in said[0]

    def test_constants_in_a_loop_are_refused_with_a_way_out(self, native: Native) -> None:
        """``lax.scan`` repeats one call; a Python branch changes their order. Nothing moves."""
        if native.name == "jax":
            import jax

            def background(model: Any, grid: Any, norm: Any) -> Any:
                def add(total: Any, value: Any) -> Any:
                    return total + model.background.foreign(grid, {"value": value}), 0.0

                constants = native.asarray(np.array([0.1, 0.2, 0.3]))
                return jax.lax.scan(add, native.asarray(np.zeros(4)), constants)[0]
        else:

            def background(model: Any, grid: Any, norm: Any) -> Any:
                order = (0.2, 0.3) if float(native.cut(norm)) > 1.0 else (0.3, 0.2)
                first, second = (model.background.foreign(grid, {"value": v}) for v in order)
                return first + second

        target = problem(native, model=summed(native, background))
        if native.name == "jax":
            with pytest.raises(EngineError) as caught:
                NUTSEngine(target)
            assert "Traceback" not in str(caught.value)
            assert "prior family" not in str(caught.value)
        else:
            density = NUTSEngine(target).density
            with pytest.raises(TransformationError) as caught:
                for at in (-1.0, 1.0):
                    density(native.asarray(np.full(1, at)))
        said = str(caught.value)
        assert "vmap" in said
        assert "capabilities=" in said

    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine, BlackjaxEngine])
    def test_a_supplied_density_is_evaluated_at_the_reference_first(
        self, native: Native, engine: Any
    ) -> None:
        """So the first gradient is not the one that the arguments are held to."""
        if engine is BlackjaxEngine:
            pytest.importorskip("blackjax")
            if native.name != "jax":
                pytest.skip("blackjax is a jax library")
        gain = native.module.CalibrationScale(FREE, label="gain")
        target = problem(native, gain, model=composite(native, FIXED, how="cut"))
        lowered = native.module.lower_problem(target).log_prob_unconstrained
        density = engine(target, density=lowered).density
        with pytest.raises(native.raised, match="has no derivative"):
            density(native.asarray(np.ones(2)))
        with pytest.raises(EngineError, match="disagrees with the problem"):
            engine(target, density=lambda y: lowered(y) + 1.0)

    @pytest.mark.parametrize("supplied", [False, True])
    def test_one_the_walk_cannot_see_is_refused_in_words_of_its_own(
        self, native: Native, supplied: bool
    ) -> None:
        routines = {"level": native.module.ForeignFunction(level, ["value"])}

        def background(model: Any, grid: Any, norm: Any) -> Any:
            return BLIND["level"](grid, {"value": native.cut(norm)})

        BLIND.update(routines)
        model = summed(native, background)
        del model.background
        target = problem(native, model=model)
        assert target.differentiable is True, "the walk does not see it"
        assert target.foreign_functions == {}
        own = native.module.lower_problem(target).log_prob_unconstrained if supplied else None
        for engine in (NUTSEngine, VIEngine):
            density = engine(target, density=own).density
            with pytest.raises(native.raised, match="was not found in any of its pieces") as caught:
                density(native.asarray(np.ones(1)))
            assert "belongs to a ForeignModel" not in str(caught.value)

    def test_engines_built_at_the_same_time_do_not_refuse_each_other(self, native: Native) -> None:
        target = problem(native, model=composite(native, FIXED))
        own = native.module.lower_problem(target).log_prob_unconstrained
        with concurrent.futures.ThreadPoolExecutor(4) as workers:
            built = list(workers.map(lambda _: NUTSEngine(target), range(40)))
            built += workers.map(lambda _: NUTSEngine(target, density=own), range(8))
        assert len(built) == 48
        assert foreign._WATCHES == []

    def test_no_watch_outlives_a_refusal(self, native: Native) -> None:
        with pytest.raises(EngineError, match="cannot be checked"):
            NUTSEngine(problem(native, model=elsewhere(native, moving=True)))
        assert foreign._WATCHES == []

    @pytest.mark.parametrize("moving", [False, True])
    def test_a_reference_model_inside_a_native_piece_is_held(
        self, native: Native, moving: bool
    ) -> None:
        """Its calls run in numpy, and the native piece converts what they return."""
        if moving and native.name == "jax":
            pytest.skip("a traced value cannot be converted to numpy")
        inner = CoreForeignModel(level, output=GRID, parameters=[FIXED])

        def background(model: Any, grid: Any, norm: Any) -> Any:
            value = float(native.cut(norm)) if moving else 0.5
            return native.asarray(np.asarray(model.background.foreign(GRID, {"value": value})))

        model = summed(native, background)
        model.background = inner
        if not moving:
            short_runs(problem(native, model=model))
            return
        density = NUTSEngine(problem(native, model=model)).density
        with pytest.raises(TransformationError, match="belongs to a ForeignModel"):
            density(native.asarray(np.ones(1)))

    def test_one_with_a_derivative_may_be_called_from_anywhere(self, native: Native) -> None:
        model = elsewhere(native, moving=False)
        model.background = native.module.ForeignModel(
            level, output=GRID, parameters=[FIXED], **SLOPE
        )
        target = problem(native, model=model)
        assert target.functions_held_fixed == {}
        NUTSEngine(target)

    @pytest.mark.parametrize("engine", [NUTSEngine, VIEngine, BlackjaxEngine])
    def test_a_supplied_density_is_given_the_backend_s_own_array(
        self, native: Native, engine: Any
    ) -> None:
        if engine is BlackjaxEngine:
            pytest.importorskip("blackjax")
            if native.name != "jax":
                pytest.skip("blackjax is a jax library")
        target = problem(native, native.module.CalibrationScale(FREE, label="gain"))
        lowered = native.module.lower_problem(target).log_prob_unconstrained
        kinds = []

        def density(y: Any) -> Any:
            kinds.append(type(y))
            return lowered(y)

        engine(target, density=density)
        assert kinds == [type(native.asarray(np.zeros(2)))]

    @pytest.mark.parametrize("kind", ["checkpoint", "scan"])
    def test_a_trace_that_jax_keeps_is_refused_and_a_fresh_one_runs(
        self, native: Native, kind: str
    ) -> None:
        """The user compiled nothing, so the refusal has to name this cause too."""
        if native.name != "jax":
            pytest.skip("torch keeps no trace")
        import jax

        def made(model: Any) -> Any:
            def call(grid: Any) -> Any:
                return model.background.foreign(grid, {"value": 0.2})

            if kind == "checkpoint":
                return jax.checkpoint(call)
            zeros, steps = native.asarray(np.zeros(4)), native.asarray(np.arange(3))
            body = lambda total, _: (total + call(native.asarray(GRID)), 0.0)  # noqa: E731
            return lambda grid: jax.lax.scan(body, zeros, steps)[0]

        kept: list[Any] = []

        def stored(model: Any, grid: Any, norm: Any) -> Any:
            if not kept:
                kept.append(made(model))
            return kept[0](grid)

        with pytest.raises(EngineError, match="cannot be checked") as caught:
            NUTSEngine(problem(native, model=summed(native, stored)))
        assert f"jax.{kind}" in str(caught.value).replace("lax.", "jax.")
        short_runs(problem(native, model=summed(native, lambda m, grid, _: made(m)(grid))))

    def test_a_branch_not_taken_at_the_reference(self, native: Native) -> None:
        """Traced in the evaluation it counts as called; one jax kept does not, and is named."""
        if native.name != "jax":
            pytest.skip("torch runs one branch and traces neither")
        import jax

        def background(model: Any, grid: Any, norm: Any, on: Any = None) -> Any:
            fresh = lambda g: model.background.foreign(g, {"value": 0.5})  # noqa: E731
            return jax.lax.cond(norm > 1.02, on or fresh, lambda g: 0 * g, grid)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            NUTSEngine(problem(native, model=summed(native, background)))

        def on(grid: Any) -> Any:
            return model.background.foreign(grid, {"value": 0.5})

        model = summed(native, functools.partial(background, on=on))
        with pytest.warns(UserWarning, match=r"another process.* lax\.cond that is stored"):
            NUTSEngine(problem(native, model=model))

    @pytest.mark.parametrize("fixed", [True, False])
    def test_a_derived_parameter_varies_if_what_it_is_made_of_does(
        self, native: Native, fixed: bool
    ) -> None:
        """``base`` is not itself an argument, so only the derived one can tell."""
        base = (
            Parameter("base", value=0.7, fixed=True)
            if fixed
            else Parameter("base", st.uniform(0.5, 1.0))
        )

        class Derives(native.module.ForeignModel):
            def register_parameter(self, parameter: Parameter) -> None:
                super().register_parameter(base)
                super().register_parameter(parameter)

        model = Derives(level, output=GRID, parameters=[Parameter("value", Derived("2 * base"))])
        assert model.DIFFERENTIABLE is fixed
        target = problem(native, native.module.CalibrationScale(FREE, label="gain"), model=model)
        assert target.differentiable is fixed
        assert bool(target.underivable_functions) is not fixed


# -- what the flag does not count, and what it asks again ---------------------------------------


def holder(native: Native, **members: Any) -> Any:
    kind = type("Holder", (native.module.CalibrationScale,), members)
    return kind(FREE, label="gain")


def test_a_default_that_was_replaced_does_not_refuse_the_problem(native: Native) -> None:
    bare = native.module.ForeignFunction(level, ["value"])
    sloped = native.module.ForeignFunction(level, ["value"], **SLOPE)
    base = type(holder(native, routine=bare))
    assert problem(native, base(FREE, label="gain")).differentiable is False
    for replacement in (sloped, None):
        assert problem(
            native, type("Child", (base,), {"routine": replacement})(FREE)
        ).differentiable
        own = base(FREE, label="gain")
        own.routine = replacement
        assert problem(native, own).differentiable is True


def test_an_override_under_a_decorator_does_not_hide_what_it_calls(native: Native) -> None:
    def logged(method: Any) -> Any:
        @functools.wraps(method)
        def inner(*args: Any) -> Any:
            return method(*args)

        return inner

    bare = native.module.ForeignFunction(level, ["value"])

    class Base(native.module.CalibrationScale):
        def apply_flux(self, flux: Any, grid: Any, values: Any) -> Any:
            return flux * bare(grid, {"value": 1.0}), grid

    class Logged(Base):
        @logged
        def apply_flux(self, flux: Any, grid: Any, values: Any) -> Any:
            return super().apply_flux(flux, grid, values)

    target = problem(native, Logged(FREE, label="gain"))
    assert target.differentiable is False
    assert list(target.underivable_functions) == ["default.instrument.gain.apply_flux.bare"]


def test_a_registry_or_a_project_does_not_spread_the_flag(native: Native) -> None:
    clean = holder(native, made=[])
    other = type(clean)(FREE, label="gain")
    clean.project = type("Project", (), {"__init__": lambda self: None})()
    clean.project.steps = [clean, other]
    type(clean).made.extend([clean, other])
    other.routine = native.module.ForeignFunction(level, ["value"])
    assert problem(native, clean).differentiable is True
    assert problem(native, other).differentiable is False


class TestARoutineBuiltLater:
    @staticmethod
    def memoised(native: Native, **kwargs: Any) -> Any:
        class Memo(native.module.CalibrationScale):
            routine: Any = None

            def _made(self) -> None:
                if self.routine is None:
                    self.routine = native.module.ForeignFunction(level, ["value"], **kwargs)

            def apply(self, samples: Any, values: Any) -> Any:
                self._made()
                return super().apply(samples, values)

        return Memo(FREE, label="gain")

    def test_the_engines_ask_again(self, native: Native) -> None:
        target = problem(native, self.memoised(native))
        assert target.differentiable is True, "the walk at composition came before the evaluation"
        for engine in (NUTSEngine, VIEngine):
            with pytest.raises(EngineError, match=r"default\.instrument\.gain\.routine"):
                engine(target)
        with pytest.raises(EngineError, match=r"gain\.routine"):
            optimise(target, method="map")
        assert optimise(target, starts=1).route == "scipy"

    def test_and_accept_one_with_a_derivative(self, native: Native) -> None:
        NUTSEngine(problem(native, self.memoised(native, **SLOPE)))

    def test_capabilities_given_by_hand_still_overrule_it(self, native: Native) -> None:
        built = problem(native)
        likelihood = Likelihood(GaussianFamily(), native.module.IndependentNoise())
        data = Dataset(observed(), Instrument([self.memoised(native)]), likelihood=likelihood)
        NUTSEngine(FittingProblem(line(native), [data], seed=1, capabilities=built.capabilities))


def test_the_caller_s_own_precision_sets_the_tolerance(native: Native) -> None:
    """Both backends cast to float64 on the way in, which hides where a value came from."""
    grid = native.asarray(GRID.copy())
    single = native.asarray(np.array(0.1, dtype=np.float32))
    for first, second in [(0.1, single), (single, 0.1)]:
        call = native.module.ForeignFunction(level, ["value"], fixed_arguments=True)
        call(grid, {"value": first})
        native.jit(lambda value, call=call: call(grid, {"value": value}))(second)
    call = native.module.ForeignFunction(level, ["value"], fixed_arguments=True)
    call(grid, {"value": 0.1})
    with pytest.raises(TransformationError, match="'value' changed"):
        call(grid, {"value": float(np.float32(0.1))})
    call(grid, {"value": single})
    with pytest.raises(TransformationError, match="'value' changed"):
        call(grid, {"value": float(np.float32(0.1))})


def test_a_moving_grid_that_was_cut_from_the_graph_warns(native: Native) -> None:
    """The one gradient that ``fixed_arguments=True`` can lose without an error."""

    class Shift(native.module.CalibrationScale):
        def __init__(self) -> None:
            super().__init__(FREE, label="gain")
            self.routine = native.module.ForeignFunction(
                lambda grid, value: value * grid, ["value"], version="1", fixed_arguments=True
            )

        def apply_flux(self, flux: Any, grid: Any, values: Any) -> Any:
            moved = native.cut(grid * self.context(values)["scale"])
            return flux * self.routine(moved, {"value": 1.0}), grid

        def apply(self, samples: Any, values: Any) -> Any:
            moved = native.asarray(samples.spectral_axis.values * self.context(values)["scale"])
            factor = np.asarray(self.routine(moved, {"value": 1.0}))
            return samples.with_values(np.asarray(samples.values) * factor)

    engine = NUTSEngine(problem(native, Shift()))
    with pytest.warns(UserWarning, match="more than 64 different grids") as caught:
        engine.run(draws=20, warmup=20, chains=1)
    assert len([w for w in caught if "different grids" in str(w.message)]) == 1
