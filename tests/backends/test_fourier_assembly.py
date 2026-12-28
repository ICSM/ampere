"""``EquispacedFourierGP``'s two assemblies against each other, on every backend (W8.37).

The non-uniform FFT replaces the direct sums from ten thousand points up; the
sums stay as its oracle, and these rows are where the two meet: the value, the
gradient **and the Hessian** (a transform whose second derivative was silently
zero passed every value and gradient row when the libraries were compared), in one,
two and three axes; the quantities that are Fourier sums *evaluated at points*,
the conditional moments, the leave-one-out terms and the latent draw; a batch
against the loop; and the two regimes in which a transform's tolerance could
show, a high signal-to-noise ratio and points far outside the data.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

THETA = np.array([0.7, 1.3, 1.0])
COUNTS: dict[int, Any] = {1: 33, 2: (9, 7), 3: (5, 3, 7)}


@dataclasses.dataclass(frozen=True)
class Native:
    """One backend: its solver, its kernel, and derivatives of a density over theta."""

    name: str
    solver: Any
    kernel: Any
    #: ``(solver, data, theta)``: the native log p, and its derivatives.
    value: Callable[..., float]
    gradient: Callable[..., np.ndarray] | None = None
    hessian: Callable[..., np.ndarray] | None = None
    #: The gradient again, by the forward mode alone, where the backend has a public one.
    forward: Callable[..., np.ndarray] | None = None
    #: ``(solver, data, thetas)``: values and gradients of a stack under ``vmap``.
    batch: Callable[..., tuple[np.ndarray, np.ndarray]] | None = None


def _arguments(theta: Any) -> dict[str, Any]:
    return {"amplitude": theta[0], "length_scale": theta[1]}


def _reference() -> Native:
    from ampere.core import EquispacedFourierGP, Matern32

    def value(solver: Any, data: Any, theta: Any) -> float:
        points, residual, sigma = data
        return solver.log_marginal_likelihood(
            Matern32(1.0, 1.0), points, residual, (sigma * theta[2]) ** 2, _arguments(theta)
        )

    return Native("reference", EquispacedFourierGP, Matern32, value)


def _jax() -> Native:
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp

    from ampere.backends.jax import EquispacedFourierGP, Matern32, configure_x64

    configure_x64()

    def density(solver: Any, data: Any) -> Callable[[Any], Any]:
        points, residual, sigma = data
        return lambda theta: solver.log_marginal_likelihood_jax(
            Matern32(1.0, 1.0),
            points,
            residual,
            (jnp.asarray(sigma) * theta[2]) ** 2,
            _arguments(theta),
        )

    def batch(solver: Any, data: Any, stack: Any) -> tuple[np.ndarray, np.ndarray]:
        mapped = jax.jit(jax.vmap(jax.value_and_grad(density(solver, data))))
        values, gradients = mapped(jnp.asarray(stack))
        return np.asarray(values), np.asarray(gradients)

    return Native(
        "jax",
        EquispacedFourierGP,
        Matern32,
        lambda s, d, t: float(density(s, d)(jnp.asarray(t))),
        lambda s, d, t: np.asarray(jax.jit(jax.grad(density(s, d)))(jnp.asarray(t))),
        lambda s, d, t: np.asarray(jax.jit(jax.hessian(density(s, d)))(jnp.asarray(t))),
        lambda s, d, t: np.asarray(jax.jacfwd(density(s, d))(jnp.asarray(t))),
        batch,
    )


def _torch() -> Native:
    torch = pytest.importorskip("torch")

    from ampere.backends.torch import EquispacedFourierGP, Matern32

    def density(solver: Any, data: Any) -> Callable[[Any], Any]:
        points, residual, sigma = data
        return lambda theta: solver.log_marginal_likelihood_native(
            Matern32(1.0, 1.0),
            points,
            torch.as_tensor(residual),
            (torch.as_tensor(sigma) * theta[2]) ** 2,
            _arguments(theta),
        )

    def gradient(solver: Any, data: Any, theta: Any) -> np.ndarray:
        leaf = torch.tensor(theta, requires_grad=True)
        return torch.autograd.grad(density(solver, data)(leaf), leaf)[0].numpy()

    def batch(solver: Any, data: Any, stack: Any) -> tuple[np.ndarray, np.ndarray]:
        leaf = torch.tensor(stack, requires_grad=True)
        values = torch.func.vmap(density(solver, data))(leaf)
        (gradients,) = torch.autograd.grad(values.sum(), leaf)
        return values.detach().numpy(), gradients.numpy()

    return Native(
        "torch",
        EquispacedFourierGP,
        Matern32,
        lambda s, d, t: float(density(s, d)(torch.as_tensor(t))),
        gradient,
        # The call ampere.inference's optimisers make.
        lambda s, d, t: torch.autograd.functional.hessian(
            density(s, d), torch.as_tensor(t)
        ).numpy(),
        lambda s, d, t: torch.func.jacfwd(density(s, d))(torch.as_tensor(t)).numpy(),
        batch,
    )


@pytest.fixture(params=[_reference, _torch, _jax], ids=["reference", "torch", "jax"])
def native(request: pytest.FixtureRequest) -> Native:
    made = request.param()
    if made.name == "jax":
        pytest.importorskip("jax_finufft", reason="jax-finufft has no wheel for this platform")
    return made


@pytest.fixture
def differentiable(native: Native) -> Native:
    if native.gradient is None:
        pytest.skip("the reference path has no derivatives")
    return native


def _data(axes: int, noise: float = 0.2, size: int = 150) -> tuple[np.ndarray, ...]:
    rng = np.random.default_rng(20261228 + axes)
    points = rng.uniform(-1.0, 3.0, (size, axes))
    sigma = noise * rng.uniform(0.6, 1.5, size)
    return points, np.sin(points.sum(axis=1)) + sigma * rng.normal(size=size), sigma


def _pair(native: Native, axes: int, **settings: Any) -> tuple[Any, Any]:
    return tuple(
        native.solver(basis_size=COUNTS[axes], assembly=assembly, **settings)
        for assembly in ("direct", "nufft")
    )


@pytest.mark.parametrize("axes", [1, 2, 3])
def test_the_value_agrees(native: Native, axes: int) -> None:
    direct, transform = _pair(native, axes, jitter=0.05)
    data = _data(axes)
    assert native.value(transform, data, THETA) == pytest.approx(
        native.value(direct, data, THETA), abs=1e-9
    )


@pytest.mark.parametrize("axes", [1, 2, 3])
def test_the_gradient_and_the_hessian_agree(differentiable: Native, axes: int) -> None:
    direct, transform = _pair(differentiable, axes)
    data = _data(axes)
    for derivative in (differentiable.gradient, differentiable.hessian):
        expected = derivative(direct, data, THETA)
        # The third row and column are the noise scale's, which reach the transform.
        assert np.all(np.abs(expected[-1]) > 1e-2)
        assert derivative(transform, data, THETA) == pytest.approx(
            expected, abs=1e-9 * np.abs(expected).max()
        )


@dataclasses.dataclass(frozen=True)
class Truth:
    """log p at :data:`THETA` with its derivatives, computed in 50 digits."""

    counts: tuple[int, ...]
    size: int
    width: float
    value: float
    gradient: tuple[float, ...]
    hessian: tuple[tuple[float, ...], ...]


# At a signal-to-noise ratio of 1e4. The recipe: mpmath at mp.dps = 50, from the
# doubles _truth_data returns. The complex form of the same grid model,
# M = I + W^1/2 F^H D^-1 F W^1/2 with W the spectral weights of a Matern-3/2 kernel
# written out in mpmath and F's columns powers of exp(-i h (x - c)); then
# r'D^-1 r - |L^-1 b|^2 + log|M| + log|D| + N log(2 pi), over minus two, with L from
# mpmath.cholesky; central differences at a step of 1e-10, whose own error is 1e-20.
TRUTHS = {
    1: Truth(
        (33,),
        1500,
        10.0,
        11425.658867321237146,
        (-10.09091121009233, 10.192448896782045, 45.76589158069475),
        (
            (-58.695321597002895, 17.43947298519453, 0.33298702434216204),
            (17.43947298519453, -14.28298593198991, 0.27415398496230103),
            (0.33298702434216204, 0.27415398496230103, -3087.812235452438),
        ),
    ),
    2: Truth(
        (13, 11),
        600,
        2.0,
        4031.968656360021317981,
        (-112.7018429420823, 91.1654263843704, 31.845725723320722),
        (
            (16.051739542724423, 73.61010877630298, -2.3571096650919765),
            (73.61010877630298, -110.37472579101377, 1.2015063314633703),
            (-2.3571096650919765, 1.2015063314633703, -1063.4287058363955),
        ),
    ),
}


def _truth_data(axes: int) -> tuple[np.ndarray, ...]:
    truth = TRUTHS[axes]
    rng = np.random.default_rng(11 + truth.size)
    points = rng.uniform(0.0, truth.width, (truth.size, axes))
    points = np.sort(points, axis=0) if axes == 1 else points
    sigma = 1e-4 * rng.uniform(0.6, 1.5, truth.size)
    noise = sigma * rng.normal(size=truth.size)
    return points, np.sin(1.3 * points.sum(axis=1)) + noise, sigma


@pytest.mark.parametrize("assembly", ["direct", "nufft"])
@pytest.mark.parametrize("axes", [1, 2])
def test_a_high_signal_to_noise_ratio_against_the_truth(
    native: Native, axes: int, assembly: str
) -> None:
    """Ten thousand to one: the value and **every** derivative against 50 digits.

    jax's gradient and Hessian had no correct digit here until W8.37, on either
    path, in either mode, with the value right to 1e-4. Two paths of one backend
    compared at a thousand to one could not see it.
    """
    truth, data = TRUTHS[axes], _truth_data(axes)
    solver = native.solver(basis_size=truth.counts, assembly=assembly)
    assert native.value(solver, data, THETA) == pytest.approx(truth.value, abs=2e-3)
    gradient, hessian = np.array(truth.gradient), np.array(truth.hessian)
    if native.gradient is not None:
        assert native.gradient(solver, data, THETA) == pytest.approx(
            gradient, abs=2e-4 * np.abs(gradient).max()
        )
    if native.hessian is not None:
        # Entry by entry, since they span four decades. The worst seen is 1e-3 on jax and
        # 6e-3 on torch, where it moves with the thread count.
        assert native.hessian(solver, data, THETA) == pytest.approx(hessian, rel=2e-2)


@pytest.mark.parametrize("assembly", ["direct", "nufft"])
@pytest.mark.parametrize("axes", [1, 2])
def test_the_forward_mode_against_the_truth(
    differentiable: Native, axes: int, assembly: str, request: pytest.FixtureRequest
) -> None:
    """The gradient by ``jacfwd``. ampere itself takes torch's by the reverse mode only."""
    if differentiable.name == "torch":
        reason = "torch's forward rule for cholesky and solve_triangular has jax's old fault"
        request.applymarker(pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason))
    truth, data = TRUTHS[axes], _truth_data(axes)
    solver = differentiable.solver(basis_size=truth.counts, assembly=assembly)
    gradient = np.array(truth.gradient)
    assert differentiable.forward(solver, data, THETA) == pytest.approx(
        gradient, abs=2e-4 * np.abs(gradient).max()
    )


@pytest.mark.parametrize("axes", [1, 2])
def test_a_high_signal_to_noise_ratio_leaves_the_conditionals(native: Native, axes: int) -> None:
    """A thousand to one, where every precision is a million, and the paths still agree."""
    direct, transform = _pair(native, axes)
    points, residual, sigma = _data(axes, noise=1e-3, size=1500)
    call = (native.kernel(1.0, 1.0), points, residual, sigma**2, _arguments(THETA))
    # Against leave-one-out terms that run to hundreds here.
    assert transform.conditional_loo(*call) == pytest.approx(
        direct.conditional_loo(*call), abs=1e-4
    )
    assert transform.condition(*call).mean == pytest.approx(direct.condition(*call).mean, abs=1e-7)


@pytest.mark.parametrize("axes", [1, 2, 3])
@pytest.mark.parametrize("columns", [None, 2])
def test_the_quantities_at_points_agree(native: Native, axes: int, columns: int | None) -> None:
    """Conditional moments on and off the data, leave-one-out terms, latent draws."""
    direct, transform = _pair(native, axes, jitter=0.03)
    points, residual, sigma = _data(axes)
    if columns is not None:
        residual = np.stack([residual, residual[::-1]], axis=-1)
    call = (native.kernel(1.0, 1.0), points, residual, sigma**2, _arguments(THETA))
    rng = np.random.default_rng(5)
    inside = rng.uniform(-1.0, 3.0, (40, axes))
    # Beyond the box the represented process is periodic, on both paths alike.
    outside = np.concatenate([inside[:10] + 40.0, inside[:10] - 3000.0])
    for at in (None, inside, outside):
        expected, got = direct.condition(*call, at=at), transform.condition(*call, at=at)
        assert got.mean.shape == expected.mean.shape
        assert got.mean == pytest.approx(expected.mean, abs=1e-9)
        assert got.variance == pytest.approx(expected.variance, abs=1e-9)
        assert np.all(got.variance >= 0.0)
    assert transform.conditional_loo(*call) == pytest.approx(
        direct.conditional_loo(*call), abs=1e-9
    )
    members = direct.latent_size(call[0], points.shape[0])
    whitened = rng.normal(size=members if columns is None else (members, columns))
    draws = [
        np.asarray(solver.latent_transform(call[0], points, whitened, call[4]))
        for solver in (direct, transform)
    ]
    assert draws[1].shape == draws[0].shape
    assert draws[1] == pytest.approx(draws[0], abs=1e-9)


@pytest.mark.parametrize("axes", [1, 2])
def test_a_batch_is_the_loop(differentiable: Native, axes: int) -> None:
    """Under ``vmap`` the strengths differ and the points do not: one call, many rows."""
    _, transform = _pair(differentiable, axes)
    data = _data(axes)
    stack = np.array([THETA, [0.5, 0.9, 1.2], [1.1, 2.0, 0.8], [0.9, 1.0, 1.7]])
    values, gradients = differentiable.batch(transform, data, stack)
    assert values == pytest.approx(
        [differentiable.value(transform, data, row) for row in stack], rel=1e-11
    )
    looped = np.array([differentiable.gradient(transform, data, row) for row in stack])
    assert gradients == pytest.approx(looped, abs=1e-9 * np.abs(looped).max())


def test_the_latent_draw_carries_its_gradient(differentiable: Native) -> None:
    """A type 2 inside a likelihood: the latent formulation's path, both assemblies."""
    kernel, (points, _, _) = differentiable.kernel(1.0, 1.0), _data(2)
    whitened = np.random.default_rng(6).normal(size=63)
    weights = np.random.default_rng(7).normal(size=points.shape[0])
    found = []
    for solver in _pair(differentiable, 2):
        if differentiable.name == "jax":
            import jax

            def total(theta: Any, solver: Any = solver) -> Any:
                drawn = solver.latent_transform_jax(kernel, points, whitened, _arguments(theta))
                return (drawn * weights).sum()

            found.append(np.asarray(jax.grad(total)(THETA))[:2])
        else:
            import torch

            leaf = torch.tensor(THETA, requires_grad=True)
            drawn = solver.latent_transform_native(kernel, points, whitened, _arguments(leaf))
            (gradient,) = torch.autograd.grad((drawn * torch.as_tensor(weights)).sum(), leaf)
            found.append(gradient.numpy()[:2])
    assert np.all(np.abs(found[0]) > 1e-3)
    assert found[1] == pytest.approx(found[0], rel=1e-9)


def test_the_automatic_rule_reaches_the_transform_at_its_threshold(
    native: Native, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The default takes the sums one point below the size, and the transform at it."""
    monkeypatch.setattr("ampere.core._nufft.ASSEMBLY_THRESHOLD", 150)
    solver = native.solver(basis_size=33)
    assert solver.assembly == "auto"
    direct, transform = _pair(native, 1)
    whole = _data(1)
    fewer = tuple(array[:-1] for array in whole)
    assert native.value(solver, whole, THETA) == native.value(transform, whole, THETA)
    assert native.value(solver, fewer, THETA) == native.value(direct, fewer, THETA)
    assert solver.provenance_at(150)["assembly_used"] == "nufft"
    assert solver.provenance_at(149)["assembly_used"] == "direct"


class TestTorchWrapper:
    """The two autograd functions by themselves, against finite differences."""

    @pytest.fixture(autouse=True)
    def _torch(self) -> None:
        pytest.importorskip("torch")

    @pytest.mark.parametrize("shape", [(7,), (5, 3), (3, 5, 3)], ids=str)
    def test_both_types_pass_gradcheck_twice_and_forwards(self, shape: tuple[int, ...]) -> None:
        import torch

        from ampere.backends.torch._nufft import _Type1, _Type2

        rng = np.random.default_rng(len(shape))
        points = torch.as_tensor(rng.uniform(-1.5, 1.5, (len(shape), 6)))
        strengths = torch.as_tensor(rng.normal(size=6) + 1j * rng.normal(size=6))
        modes = torch.as_tensor(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        for function, block in ((_Type1, strengths), (_Type2, modes)):
            block.requires_grad_(True)

            def squared(value: Any, function: Any = function) -> Any:
                transformed = function.apply(points, value, shape, 1)
                return (transformed * transformed.conj()).real  # so the second is not zero

            assert torch.autograd.gradcheck(squared, (block,), check_forward_ad=True)
            assert torch.autograd.gradgradcheck(squared, (block,))

    def test_a_float32_solve_still_sums_in_float64(self) -> None:
        """The library refuses this tolerance in single precision, and rightly."""
        import torch

        from ampere.backends.torch import EquispacedFourierGP, Matern32

        points, residual, sigma = _data(1)
        solver = EquispacedFourierGP(basis_size=33, assembly="nufft")
        reduced = solver.configured(dtype=torch.float32)
        assert reduced.assembly == "nufft", "configured() keeps the assembly"
        call = (Matern32(1.0, 1.0), points, residual, sigma**2, _arguments(THETA))
        assert reduced.log_marginal_likelihood(*call) == pytest.approx(
            solver.log_marginal_likelihood(*call), abs=0.05
        )
        assert reduced.condition(*call).mean == pytest.approx(
            solver.condition(*call).mean, abs=1e-3
        )

    def test_a_batch_over_the_points_is_refused(self) -> None:
        import torch

        from ampere.backends.torch._nufft import _Type1
        from ampere.core.exceptions import LikelihoodError

        strengths = torch.ones(4, dtype=torch.complex128)
        with pytest.raises(LikelihoodError, match="not over the coordinates"):
            torch.func.vmap(lambda points: _Type1.apply(points, strengths, (5,), 1))(
                torch.zeros(3, 1, 4, dtype=torch.float64)
            )


def test_a_variance_the_transform_returns_below_zero_is_clipped(
    native: Native, monkeypatch: pytest.MonkeyPatch
) -> None:
    """It is a sum of squares, but the transform knows it to a tolerance only.

    No data set tried here went below zero by itself (signal-to-noise ratios up to 1e6,
    with and without a gap), so the last step is pushed there.
    """
    from ampere.core import efgp

    def lowered(evaluate: Callable[..., Any]) -> Callable[..., Any]:
        return lambda *arguments: evaluate(*arguments) - 10.0

    if native.name == "reference":
        monkeypatch.setattr(efgp, "real_type2", lowered(efgp.real_type2))
    elif native.name == "torch":
        from ampere.backends.torch._nufft import TorchTransforms as Transforms
    else:
        from ampere.backends.jax._nufft import JaxTransforms as Transforms
    if native.name != "reference":
        monkeypatch.setattr(Transforms, "evaluate", lowered(Transforms.evaluate))
    points, residual, sigma = _data(1)
    solver = native.solver(basis_size=COUNTS[1], assembly="nufft")
    call = (native.kernel(1.0, 1.0), points, residual, sigma**2, _arguments(THETA))
    found = solver.condition(*call)
    assert np.all(np.asarray(found.mean) < -5.0)  # the push reached the solver
    assert np.array_equal(np.asarray(found.variance), np.zeros(len(points)))


def test_the_representation_shows_a_chosen_assembly(native: Native) -> None:
    assert "assembly" not in repr(native.solver(basis_size=9))
    assert repr(native.solver(basis_size=9, assembly="direct")) == (
        "EquispacedFourierGP(basis_size=(9,), boundary_factor=2.0, jitter=0.0, assembly='direct')"
    )


def test_the_threads_are_set_in_one_place(native: Native, monkeypatch: pytest.MonkeyPatch) -> None:
    """Every backend reads ``ampere.core._nufft.THREADS`` when it calls, not at import."""
    from ampere.core import _nufft

    asked: list[int] = []
    if native.name == "jax":
        import jax_finufft as module

        name = "nufft1"
    else:
        import finufft as module

        name = "nufft1d1"
    original = getattr(module, name)

    def recorded(*arguments: Any, **options: Any) -> Any:
        asked.append(options["opts"].nthreads if "opts" in options else options["nthreads"])
        return original(*arguments, **options)

    monkeypatch.setattr(module, name, recorded)
    monkeypatch.setattr(_nufft, "THREADS", 2)
    native.value(native.solver(basis_size=COUNTS[1], assembly="nufft"), _data(1), THETA)
    assert asked and set(asked) == {2}


class TestTheTorchWrapperRefusesWhatItWouldGetWrong:
    """Its private surface: the solver passes none of these."""

    @pytest.fixture
    def call(self) -> tuple[Any, ...]:
        torch = pytest.importorskip("torch")
        points = torch.linspace(-2.0, 2.0, 20, dtype=torch.float64)[None, :]
        return torch, points, torch.ones(20, dtype=torch.complex128)

    def test_a_precision_that_is_not_double(self, call: tuple[Any, ...]) -> None:
        from ampere.backends.torch._nufft import _Type1, _Type2
        from ampere.core.exceptions import LikelihoodError

        torch, points, strengths = call
        with pytest.raises(LikelihoodError, match=r"points in torch.float64.*float32"):
            _Type1.apply(points.float(), strengths, (5,), 1)
        with pytest.raises(LikelihoodError, match=r"strengths in torch.complex128.*float64"):
            _Type1.apply(points, strengths.real.clone().requires_grad_(), (5,), 1)
        with pytest.raises(LikelihoodError, match=r"modes in torch.complex128.*complex64"):
            _Type2.apply(points, torch.ones(5, dtype=torch.complex64), (5,), 1)

    def test_a_derivative_in_the_points(self, call: tuple[Any, ...]) -> None:
        from ampere.backends.torch._nufft import _Type1
        from ampere.core.exceptions import LikelihoodError

        torch, points, strengths = call

        def density(where: Any) -> Any:
            return _Type1.apply(where, strengths, (5,), 1).abs().sum()

        leaf = points.clone().requires_grad_()
        for attempt in (
            lambda: torch.func.grad(density)(points),
            lambda: torch.func.jvp(density, (points,), (points,)),
            lambda: torch.autograd.grad(density(leaf), leaf),
        ):
            with pytest.raises(LikelihoodError, match="not differentiable in its points"):
                attempt()
