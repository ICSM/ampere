"""``EquispacedFourierGP``'s transform on an accelerator against the CPU's direct sums (W8.37).

Skipped without an accelerator, and by name without a CUDA build of the library
(``scripts/cluster/nufft_gpu.sh``). What the conformance battery and
``tests/backends/test_fourier_assembly.py`` hold on a CPU has to be asked again
here, because the library is another one: the value, the gradient and the Hessian,
the quantities evaluated at points, and whether two runs give the same bits, which
is printed and not asserted.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

THETA = np.array([0.5, 1.0, 1.0])
COUNTS: dict[int, Any] = {1: 65, 2: (25, 25)}


def _data(axes: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(20261228)
    points = rng.uniform(-2.0, 2.0, (20_000, axes))
    sigma = 0.1 * rng.uniform(0.7, 1.4, points.shape[0])
    return points, np.sin(points.sum(axis=1)) + sigma * rng.normal(size=sigma.size), sigma


def _values(theta: Any) -> dict[str, Any]:
    return {"amplitude": theta[0], "length_scale": theta[1]}


def _jax(axes: int) -> tuple[Any, Any, Callable[[], tuple[np.ndarray, ...]]]:
    jax = pytest.importorskip("jax")
    platforms = [device.platform for device in jax.devices() if device.platform != "cpu"]
    if not platforms:
        pytest.skip("no jax accelerator in this process")
    from ampere.backends.jax import EquispacedFourierGP, Matern32, configure_x64

    configure_x64()
    kernel = Matern32(1.0, 1.0, device=platforms[0])
    solver = EquispacedFourierGP(COUNTS[axes], assembly="nufft", device=platforms[0])
    points, residual, sigma = _data(axes)
    place = lambda array: jax.device_put(array, jax.devices(platforms[0])[0])  # noqa: E731
    residual, sigma = place(residual), place(sigma)

    def density(theta: Any) -> Any:
        return solver.log_marginal_likelihood_jax(
            kernel, points, residual, (sigma * theta[2]) ** 2, _values(theta)
        )

    calls = [jax.jit(density), jax.jit(jax.grad(density)), jax.jit(jax.hessian(density))]
    return solver, kernel, lambda: tuple(np.asarray(call(place(THETA))) for call in calls)


def _torch(axes: int) -> tuple[Any, Any, Callable[[], tuple[np.ndarray, ...]]]:
    torch = pytest.importorskip("torch")
    if not torch.cuda.is_available():
        pytest.skip("no torch accelerator in this process")
    from ampere.backends.torch import EquispacedFourierGP, Matern32

    kernel = Matern32(1.0, 1.0, device="cuda")
    solver = EquispacedFourierGP(COUNTS[axes], assembly="nufft").configured(device="cuda")
    points, *rest = _data(axes)
    residual, sigma = (torch.as_tensor(array, device="cuda") for array in rest)

    def density(theta: Any) -> Any:
        return solver.log_marginal_likelihood_native(
            kernel, points, residual, (sigma * theta[2]) ** 2, _values(theta)
        )

    def derivatives() -> tuple[np.ndarray, ...]:
        theta = torch.tensor(THETA, device="cuda", requires_grad=True)
        value = density(theta)
        (gradient,) = torch.autograd.grad(value, theta)
        hessian = torch.autograd.functional.hessian(density, theta.detach())
        return tuple(part.detach().cpu().numpy() for part in (value, gradient, hessian))

    return solver, kernel, derivatives


@pytest.mark.parametrize("axes", [1, 2])
@pytest.mark.parametrize("build", [_jax, _torch], ids=["jax", "torch"])
def test_the_transform_on_the_device_is_the_cpus_direct_sum(
    build: Callable[[int], Any], axes: int, capsys: pytest.CaptureFixture[str]
) -> None:
    from ampere.core import EquispacedFourierGP, Matern32

    solver, kernel, derivatives = build(axes)
    config = solver.provenance_config()
    if config["transform_version"] is None:
        pytest.skip(f"no {config['transform_library']} for this device")
    core, reference = EquispacedFourierGP(COUNTS[axes], assembly="direct"), Matern32(1.0, 1.0)
    points, residual, sigma = _data(axes)

    def exact(theta: np.ndarray) -> float:
        return core.log_marginal_likelihood(
            reference, points, residual, (sigma * theta[2]) ** 2, _values(theta)
        )

    first, second = derivatives(), derivatives()
    steps = 1e-5 * np.eye(3)
    differences = np.array([(exact(THETA + s) - exact(THETA - s)) / 2e-5 for s in steps])
    call = (points, residual, sigma**2, _values(THETA))
    got, expected = solver.condition(kernel, *call), core.condition(reference, *call)
    terms = solver.conditional_loo(kernel, *call), core.conditional_loo(reference, *call)
    with capsys.disabled():
        print(
            f"\n{config['transform_library']} {config['transform_version']}, {axes} axes: "
            f"|d log p| {abs(first[0] - exact(THETA)):.2g} nats, "
            f"mean {np.abs(got.mean - expected.mean).max():.2g}, "
            f"variance {np.abs(got.variance - expected.variance).max():.2g}, "
            f"leave-one-out {np.abs(terms[0] - terms[1]).max():.2g}; "
            f"two runs differ by {max(np.abs(a - b).max() for a, b in zip(first, second)):.2g}"  # noqa: B905
        )
    assert first[0] == pytest.approx(exact(THETA), abs=1e-5)
    assert first[1] == pytest.approx(differences, rel=1e-4)
    assert np.abs(first[2] - first[2].T).max() < 1e-6 * np.abs(first[2]).max()
    assert np.all(np.abs(first[2][-1]) > 1e-3), "the noise scale's row, which a lost graph zeroes"
    assert got.mean == pytest.approx(expected.mean, abs=1e-7)
    assert got.variance == pytest.approx(expected.variance, abs=1e-7)
    assert terms[0] == pytest.approx(terms[1], abs=1e-6)
