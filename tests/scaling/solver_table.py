"""The solver-by-device table: every GP solver, timed at every size, one process each.

**W8.7.** ``docs/source/solvers.rst``'s "Which solver, by data shape and device"
is decided by a measured table, and this is what measures it. The same cells run
on either device:

* on an accelerator through ``tests/gpu/test_solver_table.py`` (``pixi run -e gpu
  gpu``, which ``scripts/cluster/run.sh`` submits), and
* on the CPU through ``tests/scaling/test_solver_table.py`` (``pixi run -e jax
  scaling``), or directly, which is how a size is chosen by hand::

      pixi run --frozen -e jax python tests/scaling/solver_table.py \\
          --backend jax --device cpu --max-gb 3

What a cell is
--------------
One solver, one data shape and one size, in **a process of its own**, so that its
peak memory is its own and one cell that runs out of memory costs no other. Each
times the value, and the value with its gradient, of the native log marginal
likelihood: once for a single parameter vector and once for a batch of 32 under
``vmap``. jax cells are jitted with compilation reported apart; torch is eager.

The parameters are the kernel's amplitude and length scale **and a noise scale**.
The third matters: with the uncertainties fixed, the sums over the data that build
a reduced-rank solver's normal matrix are the same for every member of a batch,
and the table would report a special case as the method's speed.

``EquispacedFourierGP`` is timed on **each of its two assemblies** (W8.37), forced by
name: the direct sums and the non-uniform FFT. The crossover between their columns is
what its automatic rule is set from.

The two shapes are held at a fixed extent while N grows, which is a finer
sampling of one object, so one basis size serves every N: a **spectrum** eight
length scales long (64 Hilbert-space members, 65 Fourier grid points) and a square
**image** four across (24 and 25 per axis). A process with more structure needs
proportionally more, and pays for it.

A cell that cannot run says why in place of a number — out of memory, over the
caller's memory or time limit, not batchable, no such solver on that device — and
nothing here asserts a wall-clock time.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import resource
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path
from typing import Any

import numpy as np

BATCH = 32
SIZES: tuple[int, ...] = (1_000, 10_000, 100_000, 1_000_000)
#: The exact dense solver stops here: 10^5 points would need 80 GB for K alone.
DENSE_LIMIT = 10_000
#: ``celerite2`` is the compiled O(N) solve, CPU only; ``scan`` jax's own.
SOLVERS: dict[str, tuple[str, ...]] = {
    "jax": ("dense", "celerite2", "scan", "hsgp", "efgp"),
    "torch": ("dense", "celerite2", "hsgp", "efgp"),
}
SHAPES: tuple[str, ...] = ("spectrum", "image")
#: ``efgp``'s two; every other solver has one way to be computed, and an empty name.
ASSEMBLIES: tuple[str, ...] = ("direct", "nufft")

THETA = np.array([0.5, 1.0, 1.0])
SIGMA = 0.1


@dataclasses.dataclass(frozen=True)
class Cell:
    """One process's work."""

    backend: str
    device: str
    shape: str
    solver: str
    size: int
    assembly: str = ""

    @property
    def points(self) -> int:
        """The samples *size* comes to: an image has a whole number of pixels a side."""
        return self.size if self.shape == "spectrum" else round(math.sqrt(self.size)) ** 2

    @property
    def label(self) -> str:
        name = "-".join(filter(None, (self.solver, self.assembly)))
        return f"{self.backend}-{self.shape}-{name}-{self.size}"


def cells(
    backend: str,
    device: str,
    *,
    sizes: Sequence[int] = SIZES,
    shapes: Sequence[str] = SHAPES,
    solvers: Sequence[str] | None = None,
    assemblies: Sequence[str] = ASSEMBLIES,
) -> list[Cell]:
    """Every cell that means something for *backend* on *device*."""
    found = []
    for shape in shapes:
        for solver in SOLVERS[backend] if solvers is None else solvers:
            if solver in {"celerite2", "scan"} and shape != "spectrum":
                continue  # one ordered axis or nothing
            if solver == "celerite2" and device != "cpu":
                continue  # compiled for the CPU alone
            for size in sizes:
                if solver == "dense" and size > DENSE_LIMIT:
                    continue
                for assembly in assemblies if solver == "efgp" else ("",):
                    found.append(Cell(backend, device, shape, solver, size, assembly))
    return found


# ---------------------------------------------------------------------------
# The parent: one process per cell, watched
# ---------------------------------------------------------------------------


def _resident_gb(pid: int) -> float:
    try:
        for line in Path(f"/proc/{pid}/status").read_text().splitlines():
            if line.startswith("VmRSS:"):
                return float(line.split()[1]) / 1024.0**2
    except (OSError, ValueError):
        pass
    return 0.0


def run_cell(
    cell: Cell, *, repeats: int = 5, max_gb: float | None = None, timeout: float = 1800.0
) -> list[dict[str, Any]]:
    """Run *cell* in its own process: one record per batch size it got to.

    The child writes a record as soon as it has one, so a batch that dies does
    not take the single evaluation's numbers with it. *max_gb* bounds the
    child's resident memory, which is what a shared machine needs and what a
    limit on address space cannot give under jax or CUDA.
    """
    command = [sys.executable, str(Path(__file__).resolve()), "--child"]
    command += [json.dumps(dataclasses.asdict(cell)), "--repeats", str(repeats)]
    # Several processes take turns on one accelerator, so none may claim it all.
    environment = {**os.environ, "XLA_PYTHON_CLIENT_PREALLOCATE": "false"}
    if cell.backend == "jax" and cell.device == "cpu":
        # jaxlib calls scipy's OpenBLAS, whose threads cost more than they do on
        # matrices of m rows: the gradient of a batch of 32 is thirty times slower
        # with twelve of them than with one. Set the variable to time it otherwise.
        environment.setdefault("OPENBLAS_NUM_THREADS", "1")
    child = subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=environment
    )
    started = time.monotonic()
    killed = ""
    while child.poll() is None:
        if max_gb is not None and _resident_gb(child.pid) > max_gb:
            killed = f"over {max_gb:g} GB"
        elif time.monotonic() - started > timeout:
            killed = f"over {timeout:g} s"
        if killed:
            child.kill()
            break
        time.sleep(0.05)
    output, errors = child.communicate()
    records = [json.loads(line[7:]) for line in output.splitlines() if line.startswith("RECORD ")]
    seen = {record["batch"] for record in records}
    if killed or child.returncode != 0:
        exhausted = child.returncode in {-9, 137} or _is_exhaustion(errors)
        reason = killed or ("out of memory" if exhausted else "failed")
        for batch in (1, BATCH):
            if batch not in seen:
                record = {**dataclasses.asdict(cell), "points": cell.points, "batch": batch}
                records.append({**record, "status": reason, "stderr": errors[-2000:]})
    return records


def _is_exhaustion(text: str) -> bool:
    lowered = text.lower()
    return any(
        phrase in lowered
        for phrase in ("resource_exhausted", "out of memory", "can't allocate memory", "bad_alloc")
    )


def render(records: Iterable[dict[str, Any]]) -> str:
    """The table, as GitHub-flavoured markdown, for pasting into the memo."""
    columns = ("shape", "solver", "assembly", "N", "batch", "value (ms)", "value + gradient (ms)")
    columns += ("compile (s)", "peak host RSS (MB)")
    rows = [f"| {' | '.join(columns)} |", "|" + "---|" * len(columns)]
    header = ""
    for record in records:
        lead = (
            f"| {record['shape']} | {record['backend']} {record['solver']} | "
            f"{record['assembly'] or '—'} | "
            f"{record['points']} | {record['batch']} |"
        )
        if record["status"] != "ok":
            rows.append(f"{lead} {record['status']} | | | |")
            continue
        header = header or f"{record['device_name']}; {record['versions']}"
        if record.get("library") and record["library"] not in header:
            header += f"; {record['library']}"
        compiled = record["compile_s"]
        rows.append(
            f"{lead} {_spread(record['value_ms'])} | {_spread(record['gradient_ms'])} | "
            f"{'—' if compiled is None else format(compiled, '.1f')} | {record['peak_mb']:.0f} |"
        )
    note = "best (median) of the repeats"
    return "\n".join([f"{header or 'nothing measured'}; {note}", "", *rows])


def _spread(times: Sequence[float]) -> str:
    return f"{min(times):.3g} ({float(np.median(times)):.3g})"


# ---------------------------------------------------------------------------
# The child: one cell
# ---------------------------------------------------------------------------


def problem(shape: str, size: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(coordinates, residual, variance)``, in units of the length scale."""
    rng = np.random.default_rng(20261227)
    if shape == "spectrum":
        points = np.sort(rng.uniform(0.0, 8.0, size))[:, None]
        structure = 0.5 * np.sin(2.0 * points[:, 0])
    else:
        side = np.linspace(-2.0, 2.0, round(math.sqrt(size)))
        points = np.stack([axis.ravel() for axis in np.meshgrid(side, side)], axis=-1)
        structure = 0.5 * np.cos(2.0 * points[:, 0]) * np.sin(1.5 * points[:, 1])
    sigma = SIGMA * rng.uniform(0.7, 1.4, points.shape[0])
    return points, structure + sigma * rng.normal(size=points.shape[0]), sigma**2


def _solver(module: Any, cell: Cell) -> Any:
    flat = cell.shape == "spectrum"
    if cell.solver == "dense":
        return module.DenseGP
    if cell.solver == "hsgp":
        return lambda **where: module.HilbertSpaceGP(basis_size=64 if flat else (24, 24), **where)
    if cell.solver == "efgp":
        return lambda **where: module.EquispacedFourierGP(
            basis_size=65 if flat else (25, 25), assembly=cell.assembly, **where
        )
    if cell.backend == "torch":
        return module.QuasisepGP
    return lambda **where: module.QuasisepGP(provider=cell.solver, **where)


def _library(solver: Any, cell: Cell) -> tuple[str, str]:
    """The transform library *cell* runs on, and why it cannot where it cannot."""
    if cell.assembly != "nufft":
        return "", ""
    config = solver.provenance_config()
    name, version = config["transform_library"], config["transform_version"]
    return f"{name} {version}", "" if version else f"no {name} for {cell.device}"


def _timed(call: Callable[[], Any], repeats: int) -> tuple[list[float], Any]:
    times, result = [], None
    for _ in range(repeats):
        started = time.perf_counter()
        result = call()
        times.append(1e3 * (time.perf_counter() - started))
    return times, result


def _emit(cell: Cell, batch: int, **fields: Any) -> None:
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    record = {**dataclasses.asdict(cell), "points": cell.points, "batch": batch, **fields}
    record["peak_mb"] = peak
    print("RECORD " + json.dumps(record), flush=True)


def _stack(batch: int) -> np.ndarray:
    """*batch* parameter vectors, the first of them :data:`THETA` itself."""
    spread = np.random.default_rng(7).uniform(0.9, 1.1, (batch, THETA.size))
    spread[0] = 1.0
    return THETA * spread


def _child_jax(cell: Cell, repeats: int) -> None:
    import jax

    import ampere.backends.jax as module

    module.configure_x64()
    import jax.numpy as jnp

    where = {} if cell.device == "cpu" else {"device": cell.device}
    points, residual, variance = problem(cell.shape, cell.size)
    kernel = module.Matern32(THETA[0], THETA[1], **where)
    solver = _solver(module, cell)(**where)
    device = jax.devices(cell.device)[0]
    constants = [jax.device_put(jnp.asarray(array), device) for array in (residual, variance)]

    def density(theta: Any) -> Any:
        values = {"amplitude": theta[0], "length_scale": theta[1]}
        return solver.log_marginal_likelihood_jax(
            kernel, points, constants[0], constants[1] * theta[2], values
        )

    library, missing = _library(solver, cell)
    about = {
        "library": library,
        "device_name": getattr(device, "device_kind", str(device)),
        "versions": f"jax {jax.__version__}, {device.client.platform_version.splitlines()[0]}",
    }
    for batch in (1, BATCH):
        if missing or (batch > 1 and not solver.BATCHABLE):
            _emit(cell, batch, status=missing or "not batchable", **about)
            continue
        both: Any = jax.value_and_grad(density)
        theta = jax.device_put(jnp.asarray(_stack(batch) if batch > 1 else THETA), device)
        value_of = jax.jit(jax.vmap(density) if batch > 1 else density)
        both_of = jax.jit(jax.vmap(both) if batch > 1 else both)
        started = time.perf_counter()
        jax.block_until_ready((value_of(theta), both_of(theta)))
        warm = time.perf_counter() - started
        value_ms, value = _timed(lambda: jax.block_until_ready(value_of(theta)), repeats)  # noqa: B023
        gradient_ms, (_, gradient) = _timed(
            lambda: jax.block_until_ready(both_of(theta)),  # noqa: B023
            repeats,
        )
        _emit(
            cell,
            batch,
            status="ok",
            value_ms=value_ms,
            gradient_ms=gradient_ms,
            compile_s=max(0.0, warm - (min(value_ms) + min(gradient_ms)) / 1e3),
            value=float(jnp.ravel(value)[0]),
            finite=bool(jnp.all(jnp.isfinite(value)) and jnp.all(jnp.isfinite(gradient))),
            **about,
        )


def _child_torch(cell: Cell, repeats: int) -> None:
    import torch

    import ampere.backends.torch as module

    device = torch.device(cell.device)
    accelerated = device.type != "cpu"
    points, residual, variance = (
        torch.as_tensor(array, dtype=torch.float64, device=device)
        for array in problem(cell.shape, cell.size)
    )
    kernel = module.Matern32(THETA[0], THETA[1])
    solver = _solver(module, cell)()
    if accelerated:
        kernel = module.Matern32(THETA[0], THETA[1], device=device)
        solver = solver.configured(device=device)

    def density(theta: Any) -> Any:
        values = {"amplitude": theta[0], "length_scale": theta[1]}
        return solver.log_marginal_likelihood_native(
            kernel, points, residual, variance * theta[2], values
        )

    def settled(result: Any) -> Any:
        if accelerated:
            torch.cuda.synchronize(device)
        return result

    library, missing = _library(solver, cell)
    about = {
        "library": library,
        "device_name": torch.cuda.get_device_name(device) if accelerated else "cpu",
        "versions": f"torch {torch.__version__}, CUDA {torch.version.cuda}",
        "compile_s": None,
    }
    for batch in (1, BATCH):
        if missing or (batch > 1 and not solver.BATCHABLE):
            _emit(cell, batch, status=missing or "not batchable", **about)
            continue
        call = torch.func.vmap(density) if batch > 1 else density
        start = torch.as_tensor(_stack(batch) if batch > 1 else THETA, device=device)

        def value_of(call: Any = call, start: Any = start) -> Any:
            with torch.no_grad():
                return settled(call(start))

        def both_of(call: Any = call, start: Any = start) -> Any:
            theta = start.clone().requires_grad_(True)
            value = call(theta)
            (gradient,) = torch.autograd.grad(value.sum(), theta)
            return settled((value.detach(), gradient))

        value_of(), both_of()
        value_ms, value = _timed(value_of, repeats)
        gradient_ms, (_, gradient) = _timed(both_of, repeats)
        _emit(
            cell,
            batch,
            status="ok",
            value_ms=value_ms,
            gradient_ms=gradient_ms,
            value=float(value.reshape(-1)[0]),
            finite=bool(torch.isfinite(value).all() and torch.isfinite(gradient).all()),
            **about,
        )


def main(arguments: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--child", help=argparse.SUPPRESS)
    parser.add_argument("--backend", choices=sorted(SOLVERS), default="jax")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--sizes", type=int, nargs="+", default=list(SIZES))
    parser.add_argument("--shapes", choices=SHAPES, nargs="+", default=list(SHAPES))
    names = list(dict.fromkeys(name for solvers in SOLVERS.values() for name in solvers))
    parser.add_argument("--solvers", choices=names, nargs="+")
    parser.add_argument("--assemblies", choices=ASSEMBLIES, nargs="+", default=list(ASSEMBLIES))
    parser.add_argument("--json", type=Path, help="also append every record to this file")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--max-gb", type=float)
    parser.add_argument("--timeout", type=float, default=1800.0)
    options = parser.parse_args(arguments)
    if options.child is not None:
        cell = Cell(**json.loads(options.child))
        (_child_jax if cell.backend == "jax" else _child_torch)(cell, options.repeats)
        return 0
    records: list[dict[str, Any]] = []
    for cell in cells(
        options.backend,
        options.device,
        sizes=options.sizes,
        shapes=options.shapes,
        solvers=options.solvers,
        assemblies=options.assemblies,
    ):
        print(f"... {cell.label}", file=sys.stderr, flush=True)
        found = run_cell(
            cell, repeats=options.repeats, max_gb=options.max_gb, timeout=options.timeout
        )
        for record in found:
            if record["status"] == "failed":
                print(record["stderr"], file=sys.stderr, flush=True)
        records.extend(found)
        if options.json is not None:
            with options.json.open("a") as lines:
                lines.writelines(json.dumps(record) + "\n" for record in found)
    print(render(records))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
