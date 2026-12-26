"""Contract probe 2: a ``results.md`` section 11 training set into ``train_emulator``.

``python -m examples.emulator_probes.probe_training_set`` (the ``dev``
environment; about a minute).

The simulator is the PHOENIX prototype's bare emulator
(:class:`examples.phoenix_star.emulator.PhoenixEmulator`: three parameters, two
channels on their native grids), which stands in for an expensive code. The
probe:

1. composes a problem around it with two datasets, one of them carrying an
   instrument parameter and one a noise parameter, so that the bank's
   ``theta`` holds parameters the emulator must **not** take as inputs;
2. draws a budget with ``simulate_many``, in two halves, writes the first with
   :func:`ampere.results.write_training_set` and grows it with
   :func:`ampere.results.append_training_set`, and reads it back;
3. checks the round trip by value (θ, both channels, the grids, the hashes);
4. hands the read-back set to :func:`.contract.train_emulator` and gets an
   :class:`.contract.EmulatorArtefact` whose provenance carries the set's spec
   hash, and wraps it as a :class:`.contract.EmulatedModel`;
5. checks the trained model against the simulator at fresh draws;
6. shows the two refusals the memo relies on: a set on another grid cannot be
   appended (``results.md`` section 11), and two sets with different spec hashes
   are not trained together.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.backends.reference import CalibrationScale, FractionalModelNoise, Resample
from ampere.core import (
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Instrument,
    Likelihood,
    Spectrum,
)
from ampere.core.exceptions import ResultsError
from ampere.results import append_training_set, read_training_set, write_training_set
from examples.phoenix_star.emulator import PhoenixEmulator, load_emulator

from .contract import EmulatedModel, EmulatorArtefact, train_emulator, training_arrays

SEED = 20261224


def simulator_problem(*, sed_grid: np.ndarray | None = None, seed: int = SEED) -> FittingProblem:
    """The bare emulator as the "simulator", observed on its own two grids.

    With *sed_grid* the simulator is the sketch's :class:`.contract.EmulatedModel`
    of the same file, which adopts a negotiated grid: the ``"sed"`` channel then
    comes out on *sed_grid*, which is how a bank on another grid arises.
    """
    if sed_grid is None:
        model: PhoenixEmulator | EmulatedModel = PhoenixEmulator()
    else:
        model = EmulatedModel(EmulatorArtefact.from_phoenix(load_emulator()))
    reference = model(teff=6500.0, logg=4.5, feh=0.25)

    def observed(channel: str, grid: np.ndarray | None = None) -> Spectrum:
        container = reference[channel]
        wavelength = container.spectral_axis.values if grid is None else grid
        values = np.interp(wavelength, container.spectral_axis.values, container.values)
        return Spectrum(
            wavelength * u.um, values * container.unit, uncertainty=0.01 * values * container.unit
        )

    datasets = DatasetCollection(
        {
            "sed": Dataset(
                observed("sed", sed_grid),
                Instrument(
                    [] if sed_grid is None else [Resample(sed_grid)], channel="sed", label="sed"
                ),
                likelihood=Likelihood(
                    GaussianFamily(), FractionalModelNoise(st.halfnorm(scale=0.05))
                ),
            ),
            "rvs": Dataset(
                observed("rvs"),
                Instrument(
                    [CalibrationScale(st.lognorm(0.0025, scale=1.0))], channel="rvs", label="rvs"
                ),
            ),
        }
    )
    return FittingProblem(model, datasets, seed=seed)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--budget", type=int, default=120)
    parser.add_argument("--fresh", type=int, default=20)
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    problem = simulator_problem()
    print(f"1. the bank's problem: free parameters {problem.parameters.free_names}")
    half = args.budget // 2
    first = problem.simulate_many(half, observe=True, stream="bank-a")
    second = problem.simulate_many(args.budget - half, observe=True, stream="bank-b")
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "bank.nc"
        write_training_set(path, first, problem)
        append_training_set(path, second, problem)
        size = path.stat().st_size
        bank = read_training_set(path)

        print(
            f"2. written and appended: {len(bank)} samples, {int(bank.failed.sum())} failed, "
            f"channels {bank.channels}, observed {bank.observed}, {size / 1e6:.2f} MB"
        )
        print(f"   theta holds {sorted(bank.theta)}")
        simulations = list(first) + list(second)
        worst = 0.0
        for index in (0, half - 1, half, len(bank) - 1):
            original = simulations[index].results["model"]
            for channel in ("sed", "rvs"):
                back = bank.result(index)[channel]
                assert np.array_equal(
                    back.spectral_axis.values, original[channel].spectral_axis.values
                )
                worst = max(worst, float(np.max(np.abs(back.values - original[channel].values))))
        print(
            f"3. round trip at four samples, both channels: worst absolute difference {worst:.3g}"
        )
        assert worst == 0.0
        from ampere.results.provenance import model_hash

        assert bank.spec_hash and bank.attrs["ampere_model_hash"] == model_hash(problem)
        print(
            f"   spec hash {bank.spec_hash[:16]}, model hash {bank.attrs['ampere_model_hash'][:16]}"
        )

        inputs, theta, values, _, spec_hash = training_arrays([bank])
        print(
            f"4. what train_emulator consumes: inputs {inputs}, theta {theta.shape}, "
            + ", ".join(f"{name} {array.shape}" for name, array in values.items())
        )
        assert inputs == ("feh", "logg", "teff") and spec_hash == bank.spec_hash
        started = time.perf_counter()
        artefact = train_emulator([bank])
        elapsed = time.perf_counter() - started
        print(
            f"   trained in {elapsed:.1f} s: {artefact.components} components, architecture "
            f"{dict(artefact.architecture)}, provenance spec hash "
            f"{artefact.provenance['training_spec_hash'][:16]}, fingerprint "
            f"{artefact.fingerprint()[:16]}"
        )
        assert artefact.provenance["training_spec_hash"] == bank.spec_hash

        emulated = EmulatedModel(artefact)
        simulator = PhoenixEmulator()
        rng = np.random.default_rng(SEED + 1)
        fractional: dict[str, list[np.ndarray]] = {"sed": [], "rvs": []}
        for _ in range(args.fresh):
            point = {
                "teff": rng.uniform(5200.0, 7800.0),
                "logg": rng.uniform(4.1, 4.9),
                "feh": rng.uniform(0.05, 0.45),
            }
            truth, guess = simulator(**point), emulated(**point)
            for channel in fractional:
                fractional[channel].append(guess[channel].values / truth[channel].values - 1.0)
        for channel, rows in fractional.items():
            stacked = np.array(rows)
            print(
                f"5. emulator of the emulator, channel {channel}, {args.fresh} fresh draws: rms "
                f"{np.sqrt(np.mean(stacked**2)):.3g}, max {np.max(np.abs(stacked)):.3g} "
                f"(fractional)"
            )
            assert np.sqrt(np.mean(stacked**2)) < 0.02

        other = simulator_problem(sed_grid=np.geomspace(0.35, 5.0, 200))
        try:
            append_training_set(path, other.simulate_many(4, stream="bank-c"), other)
        except ResultsError as error:
            print(f"6. refused, a batch on another grid appended: {str(error)[:150]}...")
        else:
            raise AssertionError("a batch on another grid was appended")
        other_path = Path(folder) / "other.nc"
        write_training_set(other_path, other.simulate_many(4, stream="bank-c"), other)
        other_bank = read_training_set(other_path)
        same_spec = other_bank.spec_hash == bank.spec_hash
        same_model = other_bank.attrs["ampere_model_hash"] == bank.attrs["ampere_model_hash"]
        print(
            f"   the other grid as a set of its own: written; spec hash "
            f"{'the same' if same_spec else 'different'}, model hash "
            f"{'the same' if same_model else 'different'}"
        )
        try:
            training_arrays([bank, other_bank])
        except ValueError as error:
            print(f"   refused by the sketch, the two trained together: {error}")
        else:
            raise AssertionError("two sets on different grids were stacked")
    print("probe 2 passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
