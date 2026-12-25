"""GPU smoke tests for ``ampere.backends.torch``: the API, not the arithmetic.

What this module is for, and what it deliberately is not
--------------------------------------------------------
W2.4 slice 3 item 2, ruled 2026-09-08. These rows prove that a whole ampere
problem can be **composed, realised, differentiated and sampled on a GPU** —
that the ``device=`` keyword reaches every tensor, that
:func:`~ampere.core.declared_capabilities` composes a problem whose parts all
say ``"cuda"``, and that nothing in the realised path materialises a CPU
constant halfway through and dies on a device mismatch. That is an **API**
claim, and it is the one that can only be made by running the code.

It is *not* a numerical claim. Peter's ruling: the CPU/GPU parity of torch's
own linear algebra is torch's to guarantee, not ampere's to re-measure, so
these rows assert that the numbers are finite, that the gradient is non-zero
and that the sampler produces the draws it was asked for — and leave "the same
answer to 1e-9" to the CPU conformance battery, which runs everywhere.

**CI stays CPU-only.** Every row here skips without
:func:`torch.cuda.is_available`, and the environment ampere's gates run in
installs the CPU wheel (W2.11), so the module is *collected and skipped* on the
development machine and on CI alike. That is deliberate: a GPU suite that
cannot even be imported without a GPU rots silently, and one that is collected
every time cannot.

Running them
------------
On a machine with a CUDA build of torch::

    pytest tests/gpu

``tests/gpu`` is not in the ``test-all`` pixi task, for the same reason
``tests/scaling`` is not: it is a suite whose whole point is a resource the
gate does not have.
"""

from __future__ import annotations

import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest
import scipy.stats as st

torch = pytest.importorskip("torch", reason="the torch backend is an optional extra")

from ampere.backends.torch import (  # noqa: E402  (after the importorskip, deliberately)
    CalibrationScale,
    DenseGP,
    GaussianProcessNoise,
    IndependentNoise,
    Matern32,
    PowerLaw,
    Resample,
    TorchParameterSpace,
    lower_problem,
)
from ampere.core import (  # noqa: E402
    ClosurePhases,
    ComplexGaussianFamily,
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    Spectrum,
    Tie,
    VisibilitySet,
    VonMisesFamily,
    realise,
)

#: The one device string every part of every problem here is built with. A
#: bare ``"cuda"`` rather than ``"cuda:0"``, and the two are *different*
#: declarations (see ``ampere.backends.torch._config``), so this constant is
#: what keeps the parts of one problem agreeing.
DEVICE = "cuda"

pytestmark = pytest.mark.skipif(
    not torch.cuda.is_available(),
    reason="no CUDA device (the gate's torch is the CPU wheel, W2.11); CI stays CPU-only",
)

REFERENCE_WAVELENGTH = 1.0
FINE = np.geomspace(1.0, 10.0, 24)
COARSE = np.geomspace(1.2, 8.0, 9)
TRUTH = {"norm": 2.0, "index": -1.2}
SEED = 20260908


def _power_law(grid: np.ndarray, norm: float, index: float) -> np.ndarray:
    return norm * (grid / REFERENCE_WAVELENGTH) ** index


def _noisy(grid: np.ndarray, sigma: float, seed: int) -> Spectrum:
    """One observed spectrum. Ordinary numpy: the *data* never move to a GPU.

    A container is backend-neutral (``results_schema.md``), and the realisation
    is what puts its values on a device — once, at composition. So the data are
    built here exactly as they are in ``tests/inference/test_nuts.py``.
    """
    rng = np.random.default_rng(seed)
    values = _power_law(grid, TRUTH["norm"], TRUTH["index"])
    return Spectrum(
        grid * u.micron,
        (values + rng.normal(0.0, sigma, values.size)) * u.Jy,
        uncertainty=np.full(values.size, sigma) * u.Jy,
    )


BLUE_DATA = _noisy(FINE, 0.08, seed=11)
RED_DATA = _noisy(COARSE, 0.05, seed=13)


def _start(problem: FittingProblem) -> torch.Tensor:
    """The problem's own reference point, unconstrained, as a device tensor.

    The prior median rather than the unconstrained origin. They are not the
    same point for a ``loguniform`` hyperparameter — ``default_bijection_for``
    gives it ``Log(lower=0)``, whose origin is the constrained value 1.0 and
    may sit outside the prior's support (W2.5 slice 2's carried finding) — and
    a row asserting the density is *finite* has to start somewhere it is.
    """
    return torch.as_tensor(
        problem.unconstrain(problem.reference_values), dtype=torch.float64, device=DEVICE
    )


def joint_problem(device: str = DEVICE) -> FittingProblem:
    """``inference.md`` §15's toy joint problem, composed on *device*.

    The same declaration ``tests/inference/test_nuts.py`` builds on the CPU —
    one power law on two channels, two different instrument chains, the
    calibration factors tied — with ``device=`` threaded through every piece.
    Threaded rather than defaulted, because ``architecture.md`` §5 forbids
    ampere detecting a device: if any one of these five keywords were dropped
    the problem would declare two devices and
    :func:`~ampere.core.declared_capabilities` would refuse it, which is the
    behaviour :class:`TestTheDeviceRuleComposes` pins.
    """
    model = PowerLaw(
        FINE,
        norm=st.lognorm(0.4, scale=2.0),
        index=st.norm(-1.2, 0.3),
        reference_wavelength=REFERENCE_WAVELENGTH,
        channels=("blue", "red"),
        device=device,
    )
    return FittingProblem(
        model,
        DatasetCollection(
            {
                "blue": Dataset(
                    BLUE_DATA,
                    Instrument(
                        [CalibrationScale(st.lognorm(0.05), label="calibration", device=device)],
                        channel="blue",
                    ),
                    Likelihood(GaussianFamily(), IndependentNoise(device=device)),
                ),
                "red": Dataset(
                    RED_DATA,
                    Instrument(
                        [
                            Resample(COARSE, device=device),
                            CalibrationScale(st.lognorm(0.05), label="calibration", device=device),
                        ],
                        channel="red",
                    ),
                    Likelihood(GaussianFamily(), IndependentNoise(device=device)),
                ),
            }
        ),
        ties=[
            Tie(
                "calibration",
                ("blue.instrument.calibration.scale", "red.instrument.calibration.scale"),
            )
        ],
        seed=SEED,
    )


def gp_problem(device: str = DEVICE) -> FittingProblem:
    """One dataset under a dense-GP noise model, every piece on *device*.

    The GP is the case worth a separate row: it is the one that reaches a
    Cholesky, it is where ``architecture.md`` §5's float64-on-the-GPU policy
    actually costs something, and it is the composition with the most pieces
    to get onto one device — a kernel, a solver and a noise model, each taking
    the keyword separately.
    """
    return FittingProblem(
        PowerLaw(
            FINE,
            norm=st.lognorm(0.4, scale=2.0),
            index=st.norm(-1.2, 0.3),
            reference_wavelength=REFERENCE_WAVELENGTH,
            device=device,
        ),
        [
            Dataset(
                BLUE_DATA,
                likelihood=Likelihood(
                    GaussianFamily(),
                    GaussianProcessNoise(
                        Matern32(st.loguniform(0.01, 1.0), st.loguniform(0.2, 5.0), device=device),
                        DenseGP().configured(device=device),
                        device=device,
                    ),
                ),
            )
        ],
        seed=SEED,
    )


class TestTheDeviceRuleComposes:
    """``declared_capabilities``' device rule, on a machine that has two devices."""

    def test_every_part_declares_the_device_it_was_built_on(self) -> None:
        problem = joint_problem()
        assert problem.device == DEVICE
        parts = (*problem.models.values(), *problem.datasets.capability_parts)
        assert {str(part.DEVICE) for part in parts} == {DEVICE}

    def test_a_gp_problems_kernel_solver_and_noise_agree(self) -> None:
        problem = gp_problem()
        assert problem.device == DEVICE
        noise = problem.datasets["default"].likelihood.noise
        assert noise.DEVICE == DEVICE
        assert noise.kernel.DEVICE == DEVICE
        assert noise.solver.DEVICE == DEVICE
        assert noise.solver.provenance_config()["device"] == DEVICE

    def test_a_cpu_part_in_a_gpu_problem_is_refused_at_composition(self) -> None:
        """The whole reason the flag is per-instance: the mistake is loud.

        A model on the GPU beside a CPU calibration step is a configuration
        error that would otherwise surface as a torch device mismatch inside
        the first evaluation — or, worse, not at all, since torch broadcasts a
        CPU *scalar* against a CUDA tensor without complaint.
        """
        from ampere.core.exceptions import DatasetError

        with pytest.raises(DatasetError, match="different devices"):
            FittingProblem(
                PowerLaw(FINE, norm=st.lognorm(0.4, scale=2.0), index=-1.2, device=DEVICE),
                [
                    Dataset(
                        BLUE_DATA,
                        Instrument([CalibrationScale(st.lognorm(0.05), label="calibration")]),
                        Likelihood(GaussianFamily(), IndependentNoise(device=DEVICE)),
                    )
                ],
                seed=SEED,
            )


class TestTheRealisedDensityRunsOnTheGpu:
    """Compose, realise, evaluate, differentiate — all on the device."""

    def test_the_realisation_reports_the_device_and_lives_there(self) -> None:
        lowered = lower_problem(joint_problem())
        assert str(lowered.device) == DEVICE
        for dataset in lowered._datasets:
            assert dataset.observed_values.device.type == "cuda"
            assert dataset.observed_coordinates.device.type == "cuda"

    @pytest.mark.parametrize("build", [joint_problem, gp_problem], ids=["joint", "gp"])
    def test_the_density_is_finite_and_on_the_device(self, build: Any) -> None:
        problem = build()
        lowered = realise(problem)
        value = lowered.log_prob_unconstrained(_start(problem))
        assert value.device.type == "cuda"
        assert torch.isfinite(value)

    @pytest.mark.parametrize("build", [joint_problem, gp_problem], ids=["joint", "gp"])
    def test_the_gradient_exists_and_is_not_zero(self, build: Any) -> None:
        """The claim ``DIFFERENTIABLE = True`` makes, taken on the GPU.

        Non-zero rather than merely finite: a gradient that is exactly zero in
        every coordinate is what a graph cut at a device boundary produces, and
        it is the failure this row exists to catch.
        """
        problem = build()
        lowered = realise(problem)
        y = _start(problem).requires_grad_(True)
        lowered.log_prob_unconstrained(y).backward()
        assert y.grad is not None
        assert y.grad.device.type == "cuda"
        assert torch.all(torch.isfinite(y.grad))
        assert float(torch.max(torch.abs(y.grad))) > 0.0

    def test_a_stack_is_evaluated_in_one_vmap_call(self) -> None:
        """W2.4 slice 2's batched surface, on the device slice 3 added."""
        problem = joint_problem()
        lowered = realise(problem)
        stack = _start(problem).reshape(1, -1).repeat(4, 1)
        batched = lowered.log_prob_unconstrained_batched(stack)
        assert batched.shape == (4,)
        assert batched.device.type == "cuda"
        one_at_a_time = torch.stack([lowered.log_prob_unconstrained(row) for row in stack])
        assert torch.allclose(batched, one_at_a_time)


class TestThePriorDrawOnTheGpu:
    """``lowering.md`` §9's two routes, on a device that has its own generator.

    Both were CPU-only by accident until W2.4 slice 3. Route (2) asked
    ``torch.rand`` for a draw on this space's device with a **CPU** generator,
    which torch refuses outright ("Expected a 'cuda' device type for
    generator"); route (1) forked ``devices=[]``, which saves and restores the
    CPU generator and nothing else, so a CUDA draw would have left the
    process's global CUDA stream advanced behind the caller's back.

    Nothing in the gate could see either: ``FittingProblem.sample_prior`` goes
    through ``ampere.core``'s numpy path, so this backend surface is reached
    only by ``tests/conformance/test_parameters.py`` — on the CPU, where both
    bugs are invisible. These are the rows that would have caught them.
    """

    def test_a_prior_draw_succeeds_and_is_reproducible(self) -> None:
        problem = joint_problem()
        space = TorchParameterSpace(problem.parameters, device=DEVICE)
        first = space.sample(SEED)
        second = space.sample(SEED)
        assert set(first) == set(problem.parameters.names)
        for name, value in first.items():
            assert np.all(np.isfinite(value))
            assert np.array_equal(value, second[name])

    def test_it_gives_the_same_stream_as_the_cpu(self) -> None:
        """The promise ``rng.seed_for`` makes, kept across devices.

        "``(seed, label)`` gives the same stream in this process, the next one,
        and on another machine" — so the uniforms are drawn on the CPU and
        moved, rather than from a CUDA generator seeded the same way, which
        would produce a different stream and quietly make a GPU run
        irreproducible on a CPU.
        """
        problem = joint_problem()
        on_gpu = TorchParameterSpace(problem.parameters, device=DEVICE).sample(SEED)
        on_cpu = TorchParameterSpace(problem.parameters, device="cpu").sample(SEED)
        for name, value in on_cpu.items():
            assert np.allclose(on_gpu[name], value)

    def test_the_global_cuda_stream_is_left_where_it_was(self) -> None:
        """Route (1)'s fork must cover the device it actually draws on."""
        problem = joint_problem()
        space = TorchParameterSpace(problem.parameters, device=DEVICE)
        before = torch.cuda.get_rng_state()
        space.sample(SEED)
        assert torch.equal(torch.cuda.get_rng_state(), before)


class TestNutsDraws:
    """A handful of draws, through the registered realisation, on the GPU.

    Deliberately a *handful*: the ruling is that these rows prove the API
    works, so the budget is the smallest one that exercises warmup, the mass
    matrix and the emission of a run. Recovering a posterior is
    ``tests/inference/test_nuts.py``'s job and it does it on the CPU.
    """

    def test_it_produces_the_draws_it_was_asked_for(self) -> None:
        from ampere.inference import NUTSEngine

        problem = joint_problem()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            run = NUTSEngine(problem).run(draws=10, warmup=10, chains=1)
        assert run.attrs["ampere_backend"] == "torch"
        assert bool(run.attrs["ampere_realised"]) is True
        posterior = run["posterior"].ds
        assert posterior.sizes["draw"] == 10
        assert posterior.sizes["chain"] == 1
        for name in problem.parameters.free_names:
            assert np.all(np.isfinite(np.asarray(posterior[name].values)))


class TestChunkSharding:
    """W3.1 slice 2's multi-device hook, at the API level.

    Peter's addendum of 2026-09-09 asks for the sharding API to be designed,
    documented and smoke-tested here, with the full exercise left to the GPU
    item. On this backend "multi-device" means a ``torch.distributed`` process
    group, which a single pytest process has not got and which ampere
    deliberately does not launch — so what these rows can prove without a
    ``torchrun`` harness is the pair of statements that matter most: the
    degenerate case really does run on the accelerator, and the distributed
    case **refuses by name** rather than hanging in a collective.

    The value claim — that splitting a chunk across ranks does not change the
    answer — belongs to the GPU item, run under ``torchrun``, and it is
    asserted for jax's ``pmap`` route in ``test_jax_gpu.py`` where a single
    process can hold several devices.
    """

    def theta(self, problem: FittingProblem, draws: int = 8) -> np.ndarray:
        rng = np.random.default_rng(20260909)
        return np.stack(
            [
                problem.prior_transform(row)
                for row in rng.uniform(0.05, 0.95, (draws, problem.free_size))
            ]
        )

    def test_the_single_device_sharder_runs_on_the_accelerator(self) -> None:
        from ampere.backends.torch import SingleDeviceSharder

        problem = gp_problem()
        lowered = lower_problem(problem)
        theta = self.theta(problem)
        alone = lowered.simulate_batched(theta, sharder=SingleDeviceSharder(DEVICE))
        plain = lowered.simulate_batched(theta)
        for label, values in plain.predicted.items():
            assert np.allclose(values, alone.predicted[label], rtol=0.0, atol=1e-9)

    def test_the_devices_torch_reports_are_the_ones_it_would_use(self) -> None:
        from ampere.backends.torch import available_devices

        assert len(available_devices()) == torch.cuda.device_count()

    def test_the_distributed_sharder_refuses_without_a_process_group(self) -> None:
        """A refusal naming the remedy, never a collective that hangs."""
        from ampere.backends.torch import DistributedSharder
        from ampere.core.exceptions import LoweringError

        if torch.distributed.is_available() and torch.distributed.is_initialized():
            pytest.skip("this process is already in a torch.distributed group")
        with pytest.raises(LoweringError, match="process group"):
            DistributedSharder()


# ---------------------------------------------------------------------------
# The Phase 4 modality's placement (W4.3)
# ---------------------------------------------------------------------------

#: A two-baseline, one-triangle array, inline and tiny. Self-contained on
#: purpose: the *arithmetic* of the interferometric twins is held to the
#: reference backend on the CPU by ``tests/backends/test_native_interferometry.py``
#: and by the conformance battery, so what is left for a GPU row is the
#: **placement** — and a placement row should not also carry a synthetic source,
#: a negotiated grid and a noise realisation it cannot check.
_UV = np.array([1.0e7, -1.6e7, 0.6e7])
_VV = np.array([0.4e7, 1.2e7, -1.6e7])
_WAVES = np.full(3, 2.2)
_FIELD_OF_VIEW = 40.0


def _visibilities() -> VisibilitySet:
    """Three baselines with a real error bar apiece."""
    return VisibilitySet(
        _UV,
        _VV,
        _WAVES * u.micron,
        np.array([0.9 + 0.1j, 0.6 - 0.2j, 0.8 + 0.05j]) * u.Jy,
        uncertainty=np.full(3, 0.02) * u.Jy,
    )


def _closure_phases() -> ClosurePhases:
    """One triangle, whose third baseline is the negated sum of the stored two."""
    return ClosurePhases(
        _UV[:1],
        _VV[:1],
        _UV[1:2],
        _VV[1:2],
        _WAVES[:1] * u.micron,
        np.array([-0.4]) * u.rad,
        uncertainty=np.full(1, 0.05) * u.rad,
    )


def interferometric_problem(device: str = DEVICE) -> FittingProblem:
    """Visibilities and closure phases from one sky, every piece on *device*."""
    from ampere.backends.torch import interferometry as itf

    visibility = _visibilities()
    phase = _closure_phases()
    model = itf.Binary.on_field(
        _FIELD_OF_VIEW * u.mas,
        8,
        channels="sky",
        separation=st.uniform(6.0, 14.0),
        position_angle=0.7,
        flux_ratio=st.uniform(0.1, 0.7),
        flux=1.7,
        component_fwhm=2.0,
        device=device,
    )
    return FittingProblem(
        model,
        [
            Dataset(
                visibility,
                Instrument(
                    [
                        itf.FourierSample.from_observed(
                            visibility, field_of_view=_FIELD_OF_VIEW * u.mas, device=device
                        )
                    ],
                    channel="sky",
                    label="vis",
                ),
                Likelihood(ComplexGaussianFamily(), IndependentNoise(device=device)),
                label="vis",
            ),
            Dataset(
                phase,
                Instrument(
                    [
                        itf.FourierSample.from_observed(
                            phase, field_of_view=_FIELD_OF_VIEW * u.mas, device=device
                        ),
                        itf.ClosurePhase(device=device),
                    ],
                    channel="sky",
                    label="t3",
                ),
                Likelihood(VonMisesFamily(), IndependentNoise(device=device)),
                label="t3",
            ),
        ],
        seed=SEED,
    )


class TestTheInterferometricTwinsComposeOnTheDevice:
    """``declared_capabilities``' device rule, for Phase 4's proof modality.

    The reason this row exists is :class:`TestTheDeviceRuleComposes`'s: a Fourier
    step built on the CPU beside a sky model on the GPU is a configuration error
    torch would otherwise surface as a device mismatch inside the first
    contraction — or not at all, since it broadcasts a CPU scalar against a CUDA
    tensor without complaint.
    """

    def test_every_interferometric_part_declares_the_device(self) -> None:
        problem = interferometric_problem()
        assert problem.device == DEVICE
        parts = (*problem.models.values(), *problem.datasets.capability_parts)
        assert {str(part.DEVICE) for part in parts} == {DEVICE}

    def test_the_realised_density_and_its_gradient_live_on_the_device(self) -> None:
        """A DFT of a model image, contracted and differentiated on the accelerator."""
        problem = interferometric_problem()
        lowered = lower_problem(problem)
        theta = _start(problem).clone().requires_grad_(True)
        value = lowered.log_prob_unconstrained(theta)
        assert value.device.type == torch.device(DEVICE).type
        assert bool(torch.isfinite(value))
        value.backward()
        assert theta.grad is not None
        assert theta.grad.device.type == torch.device(DEVICE).type
        assert bool(torch.isfinite(theta.grad).all())

    def test_a_cpu_step_in_a_device_problem_is_refused_at_composition(self) -> None:
        """Per-instance placement, so the mistake is loud rather than silent."""
        from ampere.backends.torch import interferometry as itf
        from ampere.core.exceptions import DatasetError

        visibility = _visibilities()
        with pytest.raises(DatasetError, match="different devices"):
            FittingProblem(
                itf.Binary.on_field(
                    _FIELD_OF_VIEW * u.mas,
                    8,
                    channels="sky",
                    separation=st.uniform(6.0, 14.0),
                    position_angle=0.7,
                    flux_ratio=st.uniform(0.1, 0.7),
                    flux=1.7,
                    component_fwhm=2.0,
                    device=DEVICE,
                ),
                [
                    Dataset(
                        visibility,
                        Instrument(
                            [
                                itf.FourierSample.from_observed(
                                    visibility, field_of_view=_FIELD_OF_VIEW * u.mas
                                )
                            ],
                            channel="sky",
                            label="vis",
                        ),
                        Likelihood(ComplexGaussianFamily(), IndependentNoise(device=DEVICE)),
                        label="vis",
                    )
                ],
                seed=SEED,
            )


def test_a_foreign_model_composes_with_a_gp_on_the_device() -> None:
    """W8.0: the callable runs on the host, the Gaussian process on the device."""
    from ampere.backends.torch import ForeignModel
    from ampere.core import Parameter

    def power_law(wavelength: Any, norm: float, index: float) -> Any:
        assert isinstance(wavelength, np.ndarray)
        return norm * (wavelength / REFERENCE_WAVELENGTH) ** index

    donor = gp_problem()
    problem = FittingProblem(
        ForeignModel(
            power_law,
            output=FINE,
            parameters=[
                Parameter("norm", st.lognorm(0.4, scale=2.0)),
                Parameter("index", st.norm(-1.2, 0.3)),
            ],
            jacobian="finite-difference",
            step=1e-6,
            device=DEVICE,
        ),
        [donor.datasets["default"]],
        seed=SEED,
    )
    gradients = []
    for each in (problem, donor):
        y = _start(donor).requires_grad_(True)
        value = lower_problem(each).log_prob_unconstrained(y)
        assert value.device.type == "cuda"
        value.backward()
        assert y.grad is not None
        gradients.append(y.grad)
    assert torch.allclose(gradients[0], gradients[1], rtol=1e-3, atol=1e-6)
