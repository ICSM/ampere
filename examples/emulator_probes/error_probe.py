"""The error-model probe of W8.3 (design-intake memo D2, option A).

The repaired PHOENIX twin's emulator is retrained -- the PCA basis and the GPs
both -- without some of its nodes, the held-out *true* PHOENIX spectra are
observed through the twin's two instruments, and each is fitted with the
retrained emulator under four error models. The truths are known, so the
probe reports rms z and coverage; PHOENIX has no truth between nodes, so there
is no exact-model fit to measure a shift from (that is W8.4's study).

Two hold-outs (:data:`HOLDOUTS`):

``logg45``
    The whole log g = 4.5 plane (52 nodes). The objects are 32 of the 48
    held-out nodes with Teff strictly inside 5000-8000 K.
``teff-alternate``
    Every other Teff node (5100, 5300, ..., 6900, 7200, 7600 and 8000 K), all
    three log g planes kept; 8000 K is held out but never an object. Only 24
    held-out nodes have Teff strictly inside 5000-8000 K *and* log g = 4.5, so
    the objects are those 24 and 8 drawn from the 48 at log g = 4.0 and 5.0,
    which sit on the bound of the ``U(4, 5)`` prior; the summary reports all
    32 and the 24 apart.

Four error models (:data:`ERROR_MODELS`):

``none``
    ``IndependentNoise`` on both datasets.
``fractional``
    ``FractionalModelNoise(f)`` on both datasets, ``f ~ halfnorm(0.05)`` each.
``gp``
    A ``GaussianProcessNoise`` (Matern-3/2, dense) on each dataset, the
    amplitude prior scaled to the object's own flux.
``coefficients``
    The GP head's predictive covariance over the PCA weights carried as shared
    coefficients: one ``norm(0, 1)`` parameter per basis component on the
    *model* (:class:`.contract.EmulatedPhoenixStar`), ``IndependentNoise`` on
    both datasets.

A fifth, ``coefficients-scaled`` (:data:`EXTRA_MODELS`), is outside the item's
four and outside the default run: the same coefficients with one fitted
amplitude on the head's standard deviations.

The probe builds its own problem: ``feh`` is held at each object's true node
value and the Teff prior is the grid's ``U(5000, 8000)``. Each object's
luminosity and extinction truths are drawn from their priors with a recorded
seed (:data:`OBJECT_SEED`). The default engine is emcee on the reference
backend, started at an eight-start optimiser's mode (:func:`_start` says why
not the single-start default), and every fit records
:func:`ampere.results.check_convergence`'s verdict. Unconverged fits are
reported, never dropped.

``--engine nuts`` (the memo's D15) fits the same objects, the same data and
the same priors with :class:`ampere.inference.NUTSEngine` instead, on the jax
backend: the sketch's classes are the same arithmetic on another array
namespace (:func:`.contract.native_twin`), and numpyro reports the tree sizes
a cost estimate needs, which the engine's pyro route does not. The chains start
from the ensemble route's own positions. Its records sit beside the
ensemble's under names of their own (``00_none_nuts.json``), and
``summarise`` tabulates the two engines apart.

Commands (the ``dev`` environment; outputs go to ``--output``, by default
``~/.cache/ampere-emulator-probes``, outside the repository)::

    python -m examples.emulator_probes.error_probe train
    python -m examples.emulator_probes.error_probe fit --holdout logg45 --object 0 --model none
    python -m examples.emulator_probes.error_probe run --lock /tmp/ampere-gate.lock
    python -m examples.emulator_probes.error_probe summarise

and with NUTS, in the ``jax`` environment::

    python -m examples.emulator_probes.error_probe fit --engine nuts \\
        --holdout logg45 --object 0 --model none

``train`` reads the 157 PHOENIX files from the astropy cache and refuses to
start if any is missing: it never downloads.
"""

from __future__ import annotations

import argparse
import contextlib
import datetime
import fcntl
import importlib.util
import json
import os
import subprocess
import sys
import time
import traceback
from collections.abc import Callable, Iterator, Mapping
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import scipy.stats as st

from ampere.core import (
    DTYPE,
    Dataset,
    DatasetCollection,
    FittingProblem,
    GaussianFamily,
    Likelihood,
    ModelResult,
)
from examples.phoenix_star import generators
from examples.phoenix_star import phoenix_star as twin
from examples.phoenix_star import train_emulator as trainer
from examples.phoenix_star.emulator import load_emulator, star_log_flux
from examples.phoenix_star.phoenix_star import PhoenixStar

from .contract import EmulatedPhoenixStar, EmulatorArtefact, EmulatorStage, native_twin

__all__ = [
    "ENGINES",
    "ERROR_MODELS",
    "HOLDOUTS",
    "OBJECTS_PER_HOLDOUT",
    "OBJECT_SEED",
    "OUTPUT",
    "VERDICT_PARAMETERS",
    "build_problem",
    "fit_one",
    "held_out",
    "main",
    "objects",
    "retrain",
    "summarise",
]

OUTPUT = Path.home() / ".cache" / "ampere-emulator-probes"
HOLDOUTS = ("logg45", "teff-alternate")
ERROR_MODELS = ("none", "fractional", "gp", "coefficients")
#: Outside the item's four and outside the default run: the shared
#: coefficients with one fitted amplitude on the head's standard deviations.
EXTRA_MODELS = ("coefficients-scaled",)
#: The engines, and the backend each one's problem is composed on.
ENGINES = {"emcee": "reference", "nuts": "jax"}
OBJECTS_PER_HOLDOUT = 32
#: The recorded seed: objects, their luminosity and extinction truths, their noise.
OBJECT_SEED = 20261224
#: The fitted model parameters; the first three are the verdict's.
PARAMETERS = ("teff", "log_luminosity", "a_v", "r_v", "logg")
VERDICT_PARAMETERS = ("teff", "log_luminosity", "a_v")
#: The nodes the memo's section 4.4 found the head worst at; section 4.5 reads
#: every verdict with and without the objects there.
COOL_EDGE = 5100.0
TEFF_PRIOR = st.uniform(5000.0, 3000.0)
FRACTION_PRIOR_SCALE = 0.05
#: The GP components' priors: amplitude as a fraction of the dataset's median
#: flux, length scale in micron.
GP_PRIORS = {"catalogue": (0.05, 1.0), "rvs": (0.01, 0.01)}
#: Steps per walker when ``--steps`` is not given, by error model; half are
#: discarded. Set from the smoke test: 3000 left the six-parameter ``none``
#: fit at R-hat 1.10 and the sixteen-parameter ``coefficients`` fit at 1.2-1.4.
DEFAULT_STEPS = {
    "none": 6000,
    "fractional": 6000,
    "gp": 6000,
    "coefficients": 12000,
    "coefficients-scaled": 12000,
}
#: NUTS's budget when the command line gives none: warm-up and kept draws per
#: chain, chains, and the engine's own doubling limit and acceptance target.
NUTS_DEFAULTS: dict[str, Any] = {
    "warmup": 500,
    "draws": 500,
    "chains": 4,
    "max_tree_depth": 10,
    "target_accept": 0.8,
    "dense_mass": False,
}
#: Starts of the optimiser that places the walkers (:func:`_start`).
STARTS = 8
#: The coefficients' starting ball, in their prior's standard deviations: the
#: data hold them far tighter than the prior does.
COEFFICIENT_BALL = 0.02


# -- training -----------------------------------------------------------------


def reduced_grid(output: Path) -> tuple[np.ndarray, np.ndarray]:
    """``(nodes (156, 3), log_flux (156, 969))`` from the astropy cache, cached in *output*."""
    path = output / "phoenix_reduced.npz"
    if path.exists():
        with np.load(path) as data:
            return np.asarray(data["nodes"]), np.asarray(data["log_flux"])
    from astropy.utils.data import is_url_in_cache

    nodes = trainer.grid_nodes()
    urls = [trainer.WAVE_URL] + [trainer.spectrum_url(*node) for node in nodes]
    missing = [url for url in urls if not is_url_in_cache(url)]
    if missing:
        raise SystemExit(
            f"{len(missing)} of the {len(urls)} PHOENIX files are not in the astropy cache "
            f"(first: {missing[0]}). This probe never downloads; run "
            f"`python -m examples.phoenix_star.train_emulator` once to fetch them."
        )
    log_flux, _, _ = trainer._download_and_reduce(trainer.rvs_grid())
    output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, nodes=nodes, log_flux=log_flux)
    return nodes, log_flux


def held_out(holdout: str, nodes: np.ndarray) -> np.ndarray:
    """The boolean mask of the nodes *holdout* removes from training."""
    if holdout == "logg45":
        return nodes[:, 1] == trainer.HELD_OUT_LOGG
    if holdout == "teff-alternate":
        return np.isin(nodes[:, 0], np.asarray(trainer.TEFF[1::2], dtype=float))
    raise ValueError(f"unknown hold-out {holdout!r}; the two are {HOLDOUTS}")


def floors(kept: np.ndarray, spread: np.ndarray) -> np.ndarray:
    """The repaired recipe's length-scale floors, for the nodes actually kept.

    :func:`examples.phoenix_star.train_emulator.length_lower_bounds` reads the
    full grid's spacing; with the log g = 4.5 plane removed the spacing on
    that axis is 1.0, not 0.5, and the recipe ("the grid spacing") is applied
    to the grid the emulator is given.
    """
    spacing = [float(np.diff(np.unique(kept[:, axis])).min()) for axis in (1, 2)]
    return np.array([trainer.LENGTH_BOUNDS[0], spacing[0] / spread[1], spacing[1] / spread[2]])


def retrain(holdout: str, output: Path) -> dict[str, Any]:
    """Retrain basis and GPs without *holdout*'s nodes; write the file and its diagnostics.

    Writes ``emulator_<holdout>.npz`` in the committed file's layout (so
    :func:`examples.phoenix_star.emulator.load_emulator` reads it),
    ``heldout_<holdout>.npz`` (the held-out nodes and their true spectra) and
    ``training_<holdout>.json`` (the diagnostics returned).
    """
    nodes, log_flux = reduced_grid(output)
    held = held_out(holdout, nodes)
    kept_nodes, kept_flux = nodes[~held], log_flux[~held]
    n_a = trainer.SEGMENT_A.size
    components, mean, basis, weights, pca_errors = trainer.choose_components(kept_flux, n_a)
    x, centre, spread = trainer._standardise(kept_nodes)
    lower = floors(kept_nodes, spread)
    hyper, alpha = trainer.fit_all(x, weights, lower)
    provenance = {
        "source": "PHOENIX-ACES-AGSS-COND-2011 HiRes (Husser et al. 2013), Göttingen",
        "holdout": holdout,
        "held_out_nodes": int(held.sum()),
        "training_nodes": int((~held).sum()),
        "components": int(components),
        "pca_reconstruction": pca_errors,
        "length_lower_bounds": lower.tolist(),
        "date": datetime.date.today().isoformat(),
        "script": "python -m examples.emulator_probes.error_probe train",
    }
    stored = np.linspace(0, kept_nodes.shape[0] - 1, trainer.STORED_NODES).astype(int)
    path = output / f"emulator_{holdout}.npz"
    np.savez_compressed(
        path,
        segment_a=trainer.SEGMENT_A,
        segment_b=trainer.rvs_grid(),
        mean=mean,
        basis=basis,
        nodes=x,
        input_centre=centre,
        input_spread=spread,
        alpha=alpha,
        hyper=hyper,
        grid_parameters=kept_nodes,
        stored_index=stored,
        stored_spectra=kept_flux[stored],
        provenance=np.array(json.dumps(provenance)),
    )
    np.savez_compressed(
        output / f"heldout_{holdout}.npz", nodes=nodes[held], log_flux=log_flux[held]
    )
    load_emulator.cache_clear()
    stage = EmulatorStage(
        EmulatorArtefact.from_phoenix(load_emulator(path)), twin.NUMPY_OPS, variance=True
    )
    predicted, in_span, total, z_scores = [], [], [], []
    for node, truth in zip(nodes[held], log_flux[held], strict=True):
        guess = np.asarray(stage.transformed(list(node)))
        residual = truth - guess
        weight_error = (truth - mean) @ basis.T - np.asarray(stage.weights(list(node)))
        in_span.append(float(np.sum((weight_error @ basis) ** 2)))
        total.append(float(np.sum(residual**2)))
        z_scores.append(weight_error / np.asarray(stage.weight_deviation(list(node))))
        predicted.append(10.0**-residual - 1.0)
    frac, z = np.array(predicted), np.array(z_scores)
    share = np.array(in_span) / np.array(total)
    diagnostics = {
        **provenance,
        "hyper": hyper.tolist(),
        "held_out_error": {
            "max_a": float(np.abs(frac[:, :n_a]).max()),
            "rms_a": float(np.sqrt(np.mean(frac[:, :n_a] ** 2))),
            "max_b": float(np.abs(frac[:, n_a:]).max()),
            "rms_b": float(np.sqrt(np.mean(frac[:, n_a:] ** 2))),
        },
        "residual_variance_in_basis_span": {
            "median": float(np.median(share)),
            "min": float(np.min(share)),
            "pooled": float(np.sum(in_span) / np.sum(total)),
        },
        "weight_z_rms_per_component": np.sqrt(np.mean(z**2, axis=0)).tolist(),
        "weight_z_rms": float(np.sqrt(np.mean(z**2))),
    }
    (output / f"training_{holdout}.json").write_text(json.dumps(diagnostics, indent=1))
    return diagnostics


# -- the objects -----------------------------------------------------------------


def objects(holdout: str, output: Path) -> list[dict[str, Any]]:
    """The 32 objects of *holdout*: a held-out node, drawn truths and a noise seed each.

    Deterministic in :data:`OBJECT_SEED`. The candidates are the held-out
    nodes with Teff strictly inside the grid's range. Those at log g = 4.5,
    the centre of the ``U(4, 5)`` prior, come first: ``logg45`` has 48, of
    which 32 are drawn; ``teff-alternate`` has only 24, so all are taken and
    8 more are drawn from the 48 at log g = 4.0 and 5.0. Kept in grid order.
    """
    with np.load(output / f"heldout_{holdout}.npz") as data:
        nodes = np.asarray(data["nodes"])
    rng = np.random.default_rng([OBJECT_SEED, HOLDOUTS.index(holdout)])
    candidates = np.flatnonzero((nodes[:, 0] > 5000.0) & (nodes[:, 0] < 8000.0))
    central = candidates[nodes[candidates, 1] == trainer.HELD_OUT_LOGG]
    if central.size >= OBJECTS_PER_HOLDOUT:
        chosen = np.sort(rng.choice(central, size=OBJECTS_PER_HOLDOUT, replace=False))
    else:
        # Too few at the centre of the log g prior: take them all, and fill up
        # from the nodes on its bounds.
        others = np.setdiff1d(candidates, central)
        extra = rng.choice(others, size=OBJECTS_PER_HOLDOUT - central.size, replace=False)
        chosen = np.sort(np.concatenate([central, extra]))
    drawn = []
    for index, row in enumerate(chosen):
        teff, logg, feh = (float(v) for v in nodes[row])
        drawn.append(
            {
                "index": index,
                "row": int(row),
                "feh": feh,
                "candidates": int(candidates.size),
                "seed": int(rng.integers(2**31)),
                "truth": {
                    "teff": teff,
                    "logg": logg,
                    "log_luminosity": float(twin.PRIORS["log_luminosity"].rvs(random_state=rng)),
                    "a_v": float(twin.PRIORS["a_v"].rvs(random_state=rng)),
                    "r_v": float(twin.PRIORS["r_v"].rvs(random_state=rng)),
                },
            }
        )
    return drawn


class TrueStar(PhoenixStar):
    """The twin's star with a held-out node's *true* PHOENIX shape in place of the emulator.

    The shape is the reduced spectrum on the emulator's two native segments,
    so the observation carries no error from the native sampling: the probe
    tests the basis and the head, not the grid.
    """

    def __init__(self, shape: np.ndarray, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        self.true_shape = np.asarray(shape, dtype=DTYPE)

    def evaluate(self, **values: Any) -> ModelResult:
        ctx = self.context(values)
        emitted = {}
        for channel in self.CHANNELS:
            log_flux = star_log_flux(
                self.OPS,
                self.plans[channel],
                self.plan_arrays[channel],
                self.true_shape,
                ctx["log_luminosity"],
                ctx["distance"],
                ctx["a_v"],
                ctx["r_v"],
            )
            emitted[channel] = self.templates[channel].with_values(
                np.asarray(10.0**log_flux, dtype=DTYPE)
            )
        return ModelResult(emitted)


def _gp(label: str, observed: Any, backend: str) -> Any:
    module = twin.noise_module(backend)
    amplitude, length = GP_PRIORS[label]
    kernel = module.Matern32(
        st.halfnorm(scale=amplitude * float(np.median(np.abs(observed.values)))),
        st.halfnorm(scale=length),
        amplitude_unit=u.Jy,
        length_scale_unit=u.um,
        axes=("spectral_axis",),
    )
    return module.GaussianProcessNoise(kernel, module.DenseGP())


def build_problem(
    holdout: str, index: int, model: str, output: Path, *, backend: str = "reference"
) -> FittingProblem:
    """The probe's problem for one object under one error model, composed on *backend*.

    The observation is always made on the reference backend, so every backend
    fits the same numbers.
    """
    if model not in ERROR_MODELS + EXTRA_MODELS:
        raise ValueError(f"unknown error model {model!r}; the four are {ERROR_MODELS}")
    target = objects(holdout, output)[index]
    path = output / f"emulator_{holdout}.npz"
    with np.load(output / f"heldout_{holdout}.npz") as data:
        shape = np.asarray(data["log_flux"])[target["row"]]
    photometry, spectrum = generators.synthetic_data(
        TrueStar(shape, path=path, feh=target["feh"]),
        *twin.build_instruments("reference"),
        truth=target["truth"],
        seed=target["seed"],
    )
    carried = model.startswith("coefficients")
    star: Any = native_twin(EmulatedPhoenixStar if carried else PhoenixStar, backend)
    extra = {"error": model} if carried else {}
    fitted = star(path=path, teff=TEFF_PRIOR, feh=target["feh"], **extra)
    catalogue, rvs = twin.build_instruments(backend)

    def noise(label: str, observed: Any) -> Any:
        if model == "fractional":
            return twin.backend_module(backend).FractionalModelNoise(
                st.halfnorm(scale=FRACTION_PRIOR_SCALE)
            )
        if model == "gp":
            return _gp(label, observed, backend)
        return twin.noise_module(backend).IndependentNoise()

    datasets = DatasetCollection(
        {
            "catalogue": Dataset(
                photometry,
                catalogue,
                likelihood=Likelihood(GaussianFamily(), noise("catalogue", photometry)),
            ),
            "rvs": Dataset(
                spectrum, rvs, likelihood=Likelihood(GaussianFamily(), noise("rvs", spectrum))
            ),
        }
    )
    return FittingProblem(fitted, datasets, seed=target["seed"])


# -- one fit ---------------------------------------------------------------------


def _revision() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).resolve().parent,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _start(
    problem: FittingProblem, engine: Any, holdout: str, index: int, model: str, output: Path
) -> tuple[np.ndarray, str]:
    """Where the walkers start: an eight-start optimum, never the single-start default.

    The ensemble's default start is one scipy start from one prior draw
    (W7.12). On the sixteen-dimensional ``coefficients`` problem the smoke test
    saw it stop 2360 log units below the mode, at 7494 K for a 5100 K star with
    coefficients of twenty standard deviations, and the walkers stayed there.
    So: ``optimise(problem, starts=8)`` for the three models without
    coefficients, and for the coefficient models the eight-start optimum of the
    same object's ``none`` problem with the coefficients in a small ball about
    zero -- the order a user would work in, and one that needs no truth.

    The positions are built here and passed as an array. A supplied
    :class:`~ampere.results.Optimum` is a plain ball, and a mode on a bound
    collapses the ball in that coordinate; an ensemble with almost no spread
    in a coordinate barely moves in it (the smoke test's R_V sat within 0.1 of
    its bound for 3000 steps). A coordinate
    :func:`ampere.inference.saturated_bounds` names starts from the prior
    instead, as the engine's own default (mixed) start does.
    """
    from ampere.inference import EmceeEngine, optimise, saturated_bounds

    carried = model.startswith("coefficients")
    plain = build_problem(holdout, index, "none", output) if carried else problem
    optimum = optimise(plain, method="scipy", starts=STARTS)
    count = engine.walkers
    base = np.asarray(EmceeEngine(plain, walkers=count).initial_positions(count, around=optimum))
    rng = np.random.default_rng([OBJECT_SEED, HOLDOUTS.index(holdout), index, 1])
    column = {name: base[:, i] for i, name in enumerate(plain.parameters.free_names)}
    saturated = set(saturated_bounds(plain, optimum.unconstrained))
    from_prior = []
    for name, values in column.items():
        if name in saturated or np.ptp(values) < 1e-9 * (1.0 + abs(float(values.mean()))):
            column[name] = np.array([float(plain.sample_prior(rng)[name]) for _ in range(count)])
            from_prior.append(name)
    positions = np.empty((count, problem.free_size))
    for i, name in enumerate(problem.parameters.free_names):
        if name in column:
            positions[:, i] = column[name]
        elif name == "model.error_scale":
            positions[:, i] = np.exp(COEFFICIENT_BALL * rng.standard_normal(count))
        else:
            positions[:, i] = COEFFICIENT_BALL * rng.standard_normal(count)
    how = f"optimise(starts={STARTS})"
    if carried:
        how = f"the none problem's {how}, coefficients in a ball of {COEFFICIENT_BALL} about zero"
    if from_prior:
        how += f"; from the prior (mode on a bound): {', '.join(from_prior)}"
    return positions, how


def result_path(output: Path, holdout: str, index: int, model: str, engine: str = "emcee") -> Path:
    """One record per fit; the default engine's keep the names they always had."""
    suffix = "" if engine == "emcee" else f"_{engine}"
    return output / "fits" / holdout / f"{index:02d}_{model}{suffix}.json"


def _counted(density: Callable[[Any], Any]) -> tuple[Callable[[Any], Any], Callable[[], int]]:
    """*density* with a tally of its evaluations, warm-up included.

    numpyro reports the tree sizes of the kept draws only, and the warm-up is
    most of a short fit's cost. Inside the sampler every evaluation is a
    value-and-gradient, so the tally is the number of gradients.
    """
    import jax

    tally = [0]

    def bump() -> None:
        tally[0] += 1

    def counted(y: Any) -> Any:
        jax.debug.callback(bump)
        return density(y)

    def total() -> int:
        jax.effects_barrier()
        return tally[0]

    return counted, total


def _run_emcee(
    holdout: str, index: int, model: str, output: Path, settings: Mapping[str, Any]
) -> tuple[FittingProblem, Any, dict[str, Any]]:
    """The ensemble route: the problem, the run, and what the record says of the engine."""
    from ampere.inference import EmceeEngine

    problem = build_problem(holdout, index, model, output)
    walkers = settings["walkers"]
    engine = EmceeEngine(problem, **({} if walkers is None else {"walkers": walkers}))
    initial, how = _start(problem, engine, holdout, index, model, output)
    run = engine.run(settings["steps"], burn_in=settings["burn_in"], initial=initial)
    return problem, run, {"start": how, "walkers": int(run["posterior"].dataset.sizes["chain"])}


def _run_nuts(
    holdout: str, index: int, model: str, output: Path, settings: Mapping[str, Any]
) -> tuple[FittingProblem, Any, dict[str, Any]]:
    """The NUTS route: the same start, then numpyro's NUTS on the jax problem."""
    from ampere.inference import EmceeEngine, NUTSEngine

    clock = time.perf_counter()
    chains, limit = settings["chains"], settings["max_tree_depth"]
    # The start is found on the reference problem, exactly as the ensemble's
    # is, and the chains take the first of its walkers' positions.
    reference = build_problem(holdout, index, model, output)
    positions, how = _start(reference, EmceeEngine(reference), holdout, index, model, output)
    if chains > len(positions):
        raise ValueError(f"at most {len(positions)} chains for this problem, not {chains}")
    start_seconds = time.perf_counter() - clock

    clock = time.perf_counter()
    problem = build_problem(holdout, index, model, output, backend=ENGINES["nuts"])
    if problem.parameters.free_names != reference.parameters.free_names:
        raise RuntimeError("the two backends' problems order their parameters differently")
    engine = NUTSEngine(problem)
    engine.density, evaluations = _counted(engine.density)
    run = engine.run(
        settings["draws"],
        warmup=settings["warmup"],
        chains=chains,
        max_tree_depth=limit,
        target_accept_prob=settings["target_accept"],
        dense_mass=settings["dense_mass"],
        initial=positions[:chains],
    )
    seconds = time.perf_counter() - clock
    extra = engine.sampler.get_extra_fields(group_by_chain=True)
    leapfrogs = np.asarray(extra["num_steps"])
    depth = np.ceil(np.log2(leapfrogs + 1.0))
    gradients = evaluations()
    return (
        problem,
        run,
        {
            "start": f"{how}; the first {chains} of the ensemble's positions",
            "chains": chains,
            "nuts": {
                "divergences": int(np.sum(np.asarray(extra["diverging"]))),
                "step_size": np.asarray(extra["adapt_state.step_size"])[:, -1].tolist(),
                "mean_accept_prob": float(np.mean(np.asarray(extra["accept_prob"]))),
                "tree_depth_median": float(np.median(depth)),
                "tree_depth_max": int(depth.max()),
                "draws_at_depth_limit": int(np.sum(depth >= limit)),
                "gradient_evaluations": gradients,
                "gradient_evaluations_kept_draws": int(leapfrogs.sum()),
                "start_seconds": round(start_seconds, 1),
                "sampling_seconds": round(seconds, 1),
            },
        },
    )


def fit_one(
    holdout: str,
    index: int,
    model: str,
    output: Path,
    *,
    engine: str = "emcee",
    steps: int | None = None,
    burn_in: int | None = None,
    walkers: int | None = None,
    **nuts: Any,
) -> dict[str, Any]:
    """Fit one object under one error model with *engine* and write its JSON record.

    *steps*, *burn_in* and *walkers* are the ensemble's; *nuts* takes the keys
    of :data:`NUTS_DEFAULTS`, which fill in whatever is left out or ``None``.
    """
    from ampere.results import check_convergence

    if engine not in ENGINES:
        raise ValueError(f"unknown engine {engine!r}; the two are {tuple(ENGINES)}")
    unknown = sorted(set(nuts) - set(NUTS_DEFAULTS))
    if unknown:
        raise TypeError(f"unknown NUTS settings {unknown}; they are {sorted(NUTS_DEFAULTS)}")
    settings: dict[str, Any]
    if engine == "nuts":
        given = {name: value for name, value in nuts.items() if value is not None}
        settings = recorded = {**NUTS_DEFAULTS, **given}
    else:
        steps = DEFAULT_STEPS[model] if steps is None else steps
        burn_in = steps // 2 if burn_in is None else burn_in
        recorded = {"steps": steps, "burn_in": burn_in}
        settings = {**recorded, "walkers": walkers}

    target = objects(holdout, output)[index]
    record: dict[str, Any] = {
        "holdout": holdout,
        "object": index,
        "model": model,
        "truth": {**target["truth"], "feh": target["feh"]},
        "object_seed": OBJECT_SEED,
        "noise_seed": target["seed"],
        "engine": engine,
        "backend": ENGINES[engine],
        **recorded,
        "revision": _revision(),
        "started": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
    }
    started = time.perf_counter()
    try:
        route = _run_nuts if engine == "nuts" else _run_emcee
        problem, run, details = route(holdout, index, model, output, settings)
        record.update(details)
        posterior = run["posterior"].dataset
        verdict = check_convergence(run)
        record.update(
            {
                "status": "ok",
                "free_parameters": list(problem.parameters.free_names),
                "start_kind": str(run.attrs.get("ampere_start_kind", "")),
                "converged": bool(verdict.applicable and verdict.passed),
                "verdict": str(verdict),
                "failing": {k: list(v) for k, v in verdict.failing.items()},
                "posterior": {},
            }
        )
        for name in PARAMETERS:
            draws = np.asarray(posterior[f"model.{name}"], dtype=float).ravel()
            truth = float(target["truth"][name])
            low95, low68, median, high68, high95 = np.percentile(draws, [2.5, 16, 50, 84, 97.5])
            record["posterior"][name] = {
                "truth": truth,
                "mean": float(draws.mean()),
                "sd": float(draws.std()),
                "median": float(median),
                "interval68": [float(low68), float(high68)],
                "interval95": [float(low95), float(high95)],
                "z": float((draws.mean() - truth) / draws.std()),
                "covered68": bool(low68 <= truth <= high68),
                "covered95": bool(low95 <= truth <= high95),
            }
        record["nuisance"] = {
            name: [float(np.mean(posterior[name])), float(np.std(posterior[name]))]
            for name in posterior.data_vars
            if not name.startswith("model.") or name.startswith("model.e")
        }
    except Exception:
        record.update({"status": "failed", "error": traceback.format_exc()})
    record["wall_seconds"] = round(time.perf_counter() - started, 1)
    path = result_path(output, holdout, index, model, engine)
    path.parent.mkdir(parents=True, exist_ok=True)
    scratch = path.with_suffix(".json.part")
    scratch.write_text(json.dumps(record, indent=1))
    os.replace(scratch, path)
    return record


def _budget(args: argparse.Namespace) -> dict[str, Any]:
    """The command line's engine and its budget, as :func:`fit_one` takes them."""
    names = NUTS_DEFAULTS if args.engine == "nuts" else ("steps", "burn_in", "walkers")
    return {"engine": args.engine, **{name: getattr(args, name) for name in names}}


# -- the driver --------------------------------------------------------------------


@contextlib.contextmanager
def _locked(lock: Path | None) -> Iterator[None]:
    """Hold an exclusive ``flock`` on *lock* (the machine's gate lock) for one fit."""
    if lock is None:
        yield
        return
    with open(lock, "a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def run_all(args: argparse.Namespace) -> int:
    """Every fit not yet on disk, one at a time, in object order."""
    todo = [
        (holdout, index, model)
        for index in args.objects
        for holdout in args.holdouts
        for model in args.models
    ]
    done = 0
    for holdout, index, model in todo:
        path = result_path(args.output, holdout, index, model, args.engine)
        if path.exists():
            previous = json.loads(path.read_text())
            if previous.get("status") == "ok" or not args.retry_failed:
                continue
        if args.limit is not None and done >= args.limit:
            break
        with _locked(args.lock):
            record = fit_one(holdout, index, model, args.output, **_budget(args))
        done += 1
        print(_line(record), flush=True)
    remaining = sum(
        not result_path(args.output, holdout, index, model, args.engine).exists()
        for holdout, index, model in todo
    )
    print(f"{done} fit(s) run now; {remaining} of {len(todo)} still to run.", flush=True)
    return 0


def _line(record: Mapping[str, Any]) -> str:
    head = f"{record['holdout']} object {record['object']:02d} {record['model']:12s}"
    if record["status"] != "ok":
        return f"{head} FAILED after {record['wall_seconds']} s: {record['error'].splitlines()[-1]}"
    zs = "  ".join(f"z({name}) {record['posterior'][name]['z']:+.2f}" for name in PARAMETERS)
    state = "converged" if record["converged"] else "NOT CONVERGED"
    line = f"{head} {record['wall_seconds']:7.1f} s  {state:13s}  {zs}"
    if "nuts" in record:
        nuts = record["nuts"]
        line += (
            f"  [nuts: {nuts['divergences']} divergences, "
            f"{nuts['gradient_evaluations']} gradients in {nuts['sampling_seconds']} s]"
        )
    return line


# -- the summary --------------------------------------------------------------------


def _records(output: Path) -> list[dict[str, Any]]:
    return [json.loads(path.read_text()) for path in sorted((output / "fits").glob("*/*.json"))]


def _table(rows: list[dict[str, Any]], baseline: Mapping[int, dict[str, Any]]) -> list[str]:
    cells = [f"{len(rows)}", f"{sum(r['converged'] for r in rows)}"]
    for name in PARAMETERS:
        z = np.array([r["posterior"][name]["z"] for r in rows])
        covered68 = np.mean([r["posterior"][name]["covered68"] for r in rows])
        covered95 = np.mean([r["posterior"][name]["covered95"] for r in rows])
        widths = [
            r["posterior"][name]["sd"] / baseline[r["object"]]["posterior"][name]["sd"]
            for r in rows
            if r["object"] in baseline
        ]
        ratio = f"{np.median(widths):.2f}" if widths else "n/a"
        cells.append(
            f"{np.sqrt(np.mean(z**2)):.2f} / {np.mean(z):+.2f} / {100 * covered68:.0f} % / "
            f"{100 * covered95:.0f} % / {ratio}"
        )
    return cells


def _band(n: int) -> float:
    """Half the memo's section 4.5 band on rms z over *n* converged fits: two standard errors."""
    return 2.0 / float(np.sqrt(2 * n))


def _failed_tests(rows: list[dict[str, Any]]) -> dict[str, tuple[float, bool]]:
    """Each verdict parameter's rms z over the converged *rows*, and whether it is out of band."""
    converged = [r for r in rows if r["converged"]]
    tests = {}
    for name in VERDICT_PARAMETERS if converged else ():
        rms = float(np.sqrt(np.mean([r["posterior"][name]["z"] ** 2 for r in converged])))
        tests[name] = (rms, abs(rms - 1.0) > _band(len(converged)))
    return tests


def _split(rows: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    """*rows* with and without the objects at 5100 K (the memo's section 4.5)."""
    return {
        "with the 5100 K objects": rows,
        "without the 5100 K objects": [r for r in rows if r["truth"]["teff"] != COOL_EDGE],
    }


def _verdicts(holdout: str, here: list[dict[str, Any]]) -> list[str]:
    """Section 4.5's reading of one hold-out, given twice: with and without 5100 K."""
    lines: list[str] = []
    calls: dict[str, list[str]] = {}
    for title, subset in _split(here).items():
        lines += [
            "",
            f"**{holdout} -- verdict, {title}**",
            "",
            "| Error model | fits | converged | band | "
            + " | ".join(VERDICT_PARAMETERS)
            + " | verdict |",
            "| --- | --- | --- | --- |" + " --- |" * (len(VERDICT_PARAMETERS) + 1),
        ]
        for model in ERROR_MODELS + EXTRA_MODELS:
            if not any(r["model"] == model for r in here):
                continue
            rows = [r for r in subset if r["model"] == model]
            n = sum(r["converged"] for r in rows)
            tests = _failed_tests(rows)
            if tests:
                half, failed = _band(n), sum(out for _, out in tests.values())
                band = f"{max(0.0, 1.0 - half):.2f}-{1.0 + half:.2f}"
                cells = [f"{rms:.2f} {'out' if out else 'in'}" for rms, out in tests.values()]
                call = f"{failed} of {len(tests)} out" if failed else "calibrated"
            else:
                band, cells, call = "n/a", ["n/a"] * len(VERDICT_PARAMETERS), "no converged fit"
            calls.setdefault(model, []).append(call)
            lines.append(
                f"| `{model}` | {len(rows)} | {n} | {band} | {' | '.join(cells)} | {call} |"
            )
    resting = [
        f"`{m}`" for m, (w, wo) in calls.items() if (w == "calibrated") != (wo == "calibrated")
    ]
    lines += ["", f"Verdicts resting on the 5100 K objects: {', '.join(resting) or 'none'}."]
    return lines


def _failures_per_route(good: list[dict[str, Any]]) -> list[str]:
    """The number of failed tests per error model over both hold-outs, with and without 5100 K."""
    most = len(VERDICT_PARAMETERS) * len(HOLDOUTS)
    lines = [
        "",
        (
            f"**Failed tests per error model.** A route faces {most} (three parameters, two "
            f"hold-outs) at two standard errors each, so a calibrated one fails at least one about "
            f"{100 * (1 - 0.9545**most):.0f} % of the time, were they independent."
        ),
        "",
        "| Error model | " + " | ".join(_split([])) + " |",
        "| --- | --- | --- |",
    ]
    for model in ERROR_MODELS + EXTRA_MODELS:
        rows = [r for r in good if r["model"] == model]
        if not rows:
            continue
        cells = []
        for subset in _split(rows).values():
            tests = [
                out
                for holdout in HOLDOUTS
                for _, out in _failed_tests([r for r in subset if r["holdout"] == holdout]).values()
            ]
            cells.append(f"{sum(tests)} of {len(tests)}")
        lines.append(f"| `{model}` | " + " | ".join(cells) + " |")
    return lines


def summarise(output: Path) -> str:
    """The memo's tables, in Markdown, from whatever fits are on disk, one engine at a time."""
    records = _records(output)
    legend = (
        "Each cell of a table of fits: rms z / mean z / 68 % coverage / 95 % coverage / median "
        "posterior width over the same object's width under `none` with the same engine. Each "
        "verdict: rms z over the n converged fits, inside or outside 1 +/- 2/sqrt(2n)."
    )
    lines = [legend]
    for engine in ENGINES:
        chosen = [r for r in records if r["engine"] == engine]
        if chosen or engine == "emcee":
            lines += ["", *_summarise_engine(engine, chosen)]
    return "\n".join(lines)


def _summarise_engine(engine: str, records: list[dict[str, Any]]) -> list[str]:
    models = ERROR_MODELS + EXTRA_MODELS
    budget = len(HOLDOUTS) * OBJECTS_PER_HOLDOUT * len(models)
    failures = sum(r["status"] != "ok" for r in records)
    lines = [
        f"## {engine}",
        "",
        (
            f"Fits on disk: {len(records)} of {budget}, all {len(models)} error models counted "
            f"({failures} failed)."
        ),
    ]
    good = [r for r in records if r["status"] == "ok"]
    for holdout in HOLDOUTS:
        here = [r for r in good if r["holdout"] == holdout]
        if not here:
            continue
        baseline = {r["object"]: r for r in here if r["model"] == "none"}
        subsets = {"all fits": here, "converged fits only": [r for r in here if r["converged"]]}
        if holdout == "teff-alternate":
            subsets["all fits, objects at log g = 4.5 only"] = [
                r for r in here if r["truth"]["logg"] == 4.5
            ]
        for name, chosen in subsets.items():
            for title, subset in _split(chosen).items():
                if not subset:
                    continue
                lines += [
                    "",
                    f"**{holdout} -- {name}, {title}**",
                    "",
                    "| Error model | fits | converged | " + " | ".join(PARAMETERS) + " |",
                    "| --- | --- | --- |" + " --- |" * len(PARAMETERS),
                ]
                for model in models:
                    rows = [r for r in subset if r["model"] == model]
                    if rows:
                        lines.append(f"| `{model}` | " + " | ".join(_table(rows, baseline)) + " |")
        lines += _verdicts(holdout, here)
        walls = [r["wall_seconds"] for r in here]
        median, hours = np.median(walls), np.sum(walls) / 3600
        lines += ["", f"Wall time per fit, {holdout}: median {median:.0f} s, total {hours:.2f} h."]
    if good:
        lines += _failures_per_route(good)
    sampled = [r for r in good if "nuts" in r]
    if sampled:
        lines += [
            "",
            (
                "| Fit | wall time (start) | gradients | divergences | step size | "
                "tree depth, median (max) | draws at the depth limit |"
            ),
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
        for r in sampled:
            nuts = r["nuts"]
            lines.append(
                f"| {r['holdout']} object {r['object']:02d} `{r['model']}` | "
                f"{r['wall_seconds']:.0f} s ({nuts['start_seconds']:.0f} s) | "
                f"{nuts['gradient_evaluations']} | {nuts['divergences']} | "
                f"{np.mean(nuts['step_size']):.3g} | "
                f"{nuts['tree_depth_median']:.0f} ({nuts['tree_depth_max']}) | "
                f"{nuts['draws_at_depth_limit']} of {r['chains'] * r['draws']} |"
            )
    unconverged = [r for r in good if not r["converged"]]
    lines += ["", f"**Unconverged fits ({len(unconverged)}), reported and not dropped:**", ""]
    lines += [
        f"- {r['holdout']} object {r['object']:02d} `{r['model']}`: {r['verdict']}"
        for r in unconverged
    ] or ["- none"]
    failed = [r for r in records if r["status"] != "ok"]
    if failed:
        lines += ["", f"**Failed fits ({len(failed)}):**", ""]
        lines += [
            f"- {r['holdout']} object {r['object']:02d} `{r['model']}`: "
            f"{r['error'].splitlines()[-1]}"
            for r in failed
        ]
    return lines


# -- the command line ---------------------------------------------------------------


def _object_range(text: str) -> list[int]:
    chosen: list[int] = []
    for part in text.split(","):
        low, _, high = part.partition("-")
        chosen.extend(range(int(low), int(high or low) + 1))
    return chosen


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output", type=Path, default=OUTPUT)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("train", help="retrain both hold-outs' emulators (no download)")
    commands.add_parser("summarise", help="the table, from the fits on disk")
    for name in ("fit", "run"):
        sub = commands.add_parser(name)
        sub.add_argument("--engine", default="emcee", choices=list(ENGINES))
        ensemble = sub.add_argument_group("--engine emcee")
        ensemble.add_argument("--steps", type=int, help="default: by error model")
        ensemble.add_argument("--burn-in", type=int, help="default: half the steps")
        ensemble.add_argument("--walkers", type=int)
        nuts = sub.add_argument_group("--engine nuts (the jax environment)")
        nuts.add_argument("--warmup", type=int, help="per chain")
        nuts.add_argument("--draws", type=int, help="kept draws per chain")
        nuts.add_argument("--chains", type=int)
        nuts.add_argument("--max-tree-depth", type=int)
        nuts.add_argument("--target-accept", type=float)
        nuts.add_argument("--dense-mass", action="store_true", default=None)
        sub.add_argument("--lock", type=Path, default=None, help="flock this file per fit")
        if name == "fit":
            sub.add_argument("--holdout", required=True, choices=HOLDOUTS)
            sub.add_argument("--object", type=int, required=True)
            sub.add_argument("--model", required=True, choices=ERROR_MODELS + EXTRA_MODELS)
        else:
            sub.add_argument("--holdouts", nargs="+", default=list(HOLDOUTS), choices=HOLDOUTS)
            sub.add_argument(
                "--models",
                nargs="+",
                default=list(ERROR_MODELS),
                choices=ERROR_MODELS + EXTRA_MODELS,
            )
            sub.add_argument(
                "--objects", type=_object_range, default=list(range(OBJECTS_PER_HOLDOUT))
            )
            sub.add_argument("--limit", type=int, default=None, help="at most this many fits now")
            sub.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    if args.command in ("fit", "run"):
        other = ("steps", "burn_in", "walkers") if args.engine == "nuts" else NUTS_DEFAULTS
        stray = [f"--{name.replace('_', '-')}" for name in other if getattr(args, name) is not None]
        if stray:
            parser.error(f"--engine {args.engine} does not take {', '.join(stray)}")
        if args.engine == "nuts" and importlib.util.find_spec("jax") is None:
            parser.error("--engine nuts needs jax: run it with `pixi run --frozen -e jax`")
    args.output.mkdir(parents=True, exist_ok=True)
    if args.command == "train":
        for holdout in HOLDOUTS:
            report = retrain(holdout, args.output)
            (args.output / f"objects_{holdout}.json").write_text(
                json.dumps(objects(holdout, args.output), indent=1)
            )
            error, span = report["held_out_error"], report["residual_variance_in_basis_span"]
            per_component = " ".join(f"{v:.2f}" for v in report["weight_z_rms_per_component"])
            print(
                f"{holdout}: {report['training_nodes']} training and {report['held_out_nodes']} "
                f"held-out nodes, {report['components']} components, length-scale floors "
                + ", ".join(f"{v:.3g}" for v in report["length_lower_bounds"])
            )
            print(
                f"  held-out fractional error: A rms {error['rms_a']:.4f} max "
                f"{error['max_a']:.4f}; B rms {error['rms_b']:.4f} max {error['max_b']:.4f}"
            )
            print(
                f"  held-out residual variance inside the basis: pooled {span['pooled']:.3f}, "
                f"median node {span['median']:.3f}, lowest node {span['min']:.3f}"
            )
            print(
                f"  weight errors over the head's predictive sigma: rms "
                f"{report['weight_z_rms']:.2f}; per component {per_component}"
            )
        return 0
    if args.command == "summarise":
        print(summarise(args.output))
        return 0
    if args.command == "fit":
        with _locked(args.lock):
            record = fit_one(args.holdout, args.object, args.model, args.output, **_budget(args))
        print(_line(record))
        if record["status"] != "ok":
            print(record["error"])
        return 0 if record["status"] == "ok" else 1
    return run_all(args)


if __name__ == "__main__":
    raise SystemExit(main())
