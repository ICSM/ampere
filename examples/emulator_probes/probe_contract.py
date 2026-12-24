"""Contract probe 1: the PHOENIX prototype expressed under the sketched contract.

``python -m examples.emulator_probes.probe_contract --backend reference`` (the
``dev`` environment) or ``--backend torch`` / ``--backend jax`` (their own).

Four checks, each printed with its numbers and asserted:

1. **The bare emulator.** :class:`.contract.EmulatedModel` built from the
   committed ``phoenix_emulator.npz`` gives the two channels of
   :class:`examples.phoenix_star.emulator.PhoenixEmulator` on their native
   grids.
2. **The problem.** The twin's problem (:func:`examples.phoenix_star.
   phoenix_star.build_problem`) rebuilt around
   :class:`.contract.EmulatedPhoenixStar` -- the emulator as a stage inside a
   hand-written model -- has the same free parameters and the same
   ``log_prob`` at the truth and at prior draws.
3. **Negotiation.** The stand-alone :class:`.contract.EmulatedModel` adopts a
   coarser negotiated grid by interpolation, and refuses a resolving power
   above its native one and a grid beyond its range, by name.
4. **Staleness.** The prototype's model hash does not move when the emulator
   file's weights do (its arrays are attributes, not buffers); the sketch's
   does.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

import astropy.units as u
import numpy as np

from ampere.core import (
    AxisRequirement,
    ChannelRequirements,
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Likelihood,
    Spectrum,
)
from ampere.core.exceptions import CompositionError
from ampere.results.provenance import model_hash
from examples.phoenix_star import generators
from examples.phoenix_star import phoenix_star as twin
from examples.phoenix_star.emulator import EMULATOR_FILE, load_emulator

from .contract import EmulatedModel, EmulatedPhoenixStar, EmulatorArtefact, native_twin

RTOL = 1e-10


def emulated_problem(
    backend: str, *, path: Path = EMULATOR_FILE, **kwargs: object
) -> FittingProblem:
    """:func:`examples.phoenix_star.phoenix_star.build_problem` around the sketch's star."""
    twin.backend_module(backend)
    model = native_twin(EmulatedPhoenixStar, backend)(path=path, **kwargs)
    return _problem(model, backend)


def prototype_problem(backend: str, *, path: Path = EMULATOR_FILE) -> FittingProblem:
    """The twin's own problem, with the emulator file named."""
    return _problem(twin.star_class(backend)(path=path), backend)


def _problem(model: object, backend: str) -> FittingProblem:
    catalogue, rvs = twin.build_instruments(backend)
    photometry, spectrum = generators.synthetic_data(
        twin.build_model("reference"), *twin.build_instruments("reference")
    )
    noise = twin.noise_module(backend)
    datasets = DatasetCollection(
        {
            "catalogue": Dataset(
                photometry,
                catalogue,
                likelihood=Likelihood(GaussianFamily(), noise.IndependentNoise()),
            ),
            "rvs": Dataset(spectrum, rvs, likelihood=twin._rvs_likelihood(backend, gp=True)),
        }
    )
    return FittingProblem(model, datasets, seed=generators.SEED)


def check_bare(backend: str) -> None:
    data = load_emulator()
    artefact = EmulatorArtefact.from_phoenix(data)
    if backend == "reference":
        from examples.phoenix_star.emulator import PhoenixEmulator
    elif backend == "torch":
        from examples.phoenix_star.emulator_torch import PhoenixEmulator
    else:
        from examples.phoenix_star.emulator_jax import PhoenixEmulator
    theta = {"teff": 6100.0, "logg": 4.4, "feh": 0.3}
    expected = PhoenixEmulator()(**theta)
    got = native_twin(EmulatedModel, backend)(artefact)(**theta)
    for channel in ("sed", "rvs"):
        worst = float(np.max(np.abs(got[channel].values / expected[channel].values - 1.0)))
        print(f"1. bare emulator, channel {channel}: max relative difference {worst:.3g}")
        assert worst < RTOL
    print(
        "   artefact: inputs",
        artefact.inputs,
        "box",
        artefact.box.tolist(),
        "components",
        artefact.components,
        "native R",
        {c.name: round(c.native_resolving_power, 1) for c in artefact.channels},
    )


def check_problem(backend: str) -> None:
    ours, theirs = emulated_problem(backend), prototype_problem(backend)
    assert ours.parameters.free_names == theirs.parameters.free_names
    assert (ours.backend, ours.differentiable) == (theirs.backend, theirs.differentiable)
    print(
        f"2. problem on {ours.backend}: differentiable {ours.differentiable}, "
        f"free parameters {ours.parameters.free_names}"
    )
    truth = {
        **twin.QUALIFIED_TRUTH,
        "rvs.instrument.calibration_scale.scale": 1.0,
        "rvs.likelihood.amplitude": 1e-4,
        "rvs.likelihood.length_scale": 5e-3,
    }
    a, b = float(ours.log_prob(truth)), float(theirs.log_prob(truth))
    print(f"   log_prob at the truth: sketch {a:.10f}, prototype {b:.10f}, difference {a - b:.3g}")
    assert np.isfinite(a) and abs(a - b) <= 1e-8 * abs(b)
    rng = np.random.default_rng(20261224)
    worst = 0.0
    for _ in range(8):
        draw = theirs.sample_prior(rng)
        a_draw, b_draw = float(ours.log_prob(draw)), float(theirs.log_prob(draw))
        assert np.isfinite(b_draw)
        worst = max(worst, abs(a_draw - b_draw) / abs(b_draw))
    print(f"   log_prob at 8 prior draws: worst relative difference {worst:.3g}")
    assert worst <= 1e-8
    with_error = emulated_problem(backend, error="coefficients")
    names = with_error.parameters.free_names
    zero = {**truth, **{name: 0.0 for name in names if name.startswith("model.e")}}
    c = float(with_error.log_prob(zero))
    prior = -0.5 * np.log(2 * np.pi) * sum(n.startswith("model.e") for n in names)
    print(
        f"   with error='coefficients': {len(names)} free parameters; log_prob at zero "
        f"coefficients, less their prior, {c - prior:.10f}"
    )
    assert abs((c - prior) - a) <= 1e-8 * abs(a)
    one = {**zero, "model.e00": 1.0}
    print(f"   and with the first coefficient at one: {float(with_error.log_prob(one)):.6f}")
    if backend == "jax":
        import jax

        model = with_error.model
        plain = {**generators.TRUTH, **{name: 0.0 for name in model.error_names}}
        slope = jax.grad(lambda e: model.flux("rvs", {**plain, "e00": e}).sum())(0.0)
        print(f"   d(sum of the rvs channel)/d(e00) by jax.grad: {float(slope):.6g}")
        assert np.isfinite(float(slope)) and float(slope) != 0.0


def check_negotiation() -> None:
    artefact = EmulatorArtefact.from_phoenix(load_emulator())
    model = EmulatedModel(artefact)
    native = model(teff=6100.0, logg=4.4, feh=0.3)["sed"]

    def ask(low: float, high: float, power: float) -> dict[str, ChannelRequirements]:
        axis = AxisRequirement(
            "spectral_axis", intervals=(low, high) * u.um, min_resolving_power=power, source="probe"
        )
        return {"sed": ChannelRequirements("sed", Spectrum, {"spectral_axis": axis})}

    compiled = EmulatedModel(artefact).compile_for(ask(0.5, 2.0, 30.0))
    coarse = compiled(teff=6100.0, logg=4.4, feh=0.3)["sed"]
    resampled = np.interp(
        np.log10(coarse.spectral_axis.values),
        np.log10(native.spectral_axis.values),
        np.log10(native.values),
    )
    worst = float(np.max(np.abs(np.log10(coarse.values) - resampled)))
    print(
        f"3. negotiation: R = 30 over 0.5-2 micron adopted, {coarse.values.size} points "
        f"(native {native.values.size}); against numpy's interpolation {worst:.3g} dex"
    )
    assert worst < 1e-12
    for low, high, power, what in (
        (0.5, 2.0, 5000.0, "resolving power"),
        (0.5, 9.0, 30.0, "trained on"),
    ):
        try:
            EmulatedModel(artefact).compile_for(ask(low, high, power))
        except CompositionError as error:
            print(f"   refused: {error}")
            assert what in str(error)
        else:
            raise AssertionError("a request the emulator cannot honour was accepted")


def check_staleness() -> None:
    with tempfile.TemporaryDirectory() as folder:
        other = Path(folder) / "perturbed.npz"
        with np.load(EMULATOR_FILE) as data:
            arrays = {name: np.asarray(data[name]) for name in data.files}
        arrays["alpha"] = arrays["alpha"] * 1.01
        np.savez_compressed(other, **arrays)
        prototype = (
            model_hash(prototype_problem("reference")),
            model_hash(prototype_problem("reference", path=other)),
        )
        sketch = (
            model_hash(emulated_problem("reference")),
            model_hash(emulated_problem("reference", path=other)),
        )
    print(
        f"4. staleness: weights perturbed by 1 %. prototype's model hash "
        f"{'UNCHANGED' if prototype[0] == prototype[1] else 'changed'} "
        f"({prototype[0][:12]} / {prototype[1][:12]}); sketch's "
        f"{'unchanged' if sketch[0] == sketch[1] else 'changed'} "
        f"({sketch[0][:12]} / {sketch[1][:12]})"
    )
    assert sketch[0] != sketch[1]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--backend", default="reference", choices=list(twin.BACKENDS))
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    if args.backend == "torch":
        import torch

        torch.set_num_threads(1)
    twin.backend_module(args.backend)
    check_bare(args.backend)
    check_problem(args.backend)
    if args.backend == "reference":
        check_negotiation()
        check_staleness()
    print(f"probe 1 passed on {args.backend}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
