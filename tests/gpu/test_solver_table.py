"""The solver-by-device table's accelerator column — skipped without an accelerator.

**W8.7.** ``tests/scaling/solver_table.py`` says what is timed and how; these rows
run its cells on this machine's accelerator, one process per cell, and print the
table at the end for ``docs/design/performance_memo.md``. The cluster command is
in that memo's section and in ``docs/development.md``, "The GPU rows on the
cluster". ``EquispacedFourierGP``'s non-uniform FFT rows (W8.37) also need the CUDA
libraries ``scripts/cluster/nufft_gpu.sh`` installs, and skip by name without them.

No row asserts a time. What each asserts is that its cell ran and that the value
and the gradient came back finite; a cell the device has no memory for is a
result, recorded as such, provided it is one whose arrays can be that large.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

_TABLE = Path(__file__).resolve().parents[1] / "scaling" / "solver_table.py"
_SPEC = importlib.util.spec_from_file_location("ampere_solver_table", _TABLE)
assert _SPEC is not None and _SPEC.loader is not None
solver_table = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = solver_table
_SPEC.loader.exec_module(solver_table)

#: The largest arrays a cell may legitimately fail to fit: a batch of anything,
#: or one evaluation whose ``N x m`` or ``N x N`` blocks run to tens of gigabytes.
MAY_EXHAUST_SINGLE = {("dense", 10_000), ("hsgp", 1_000_000), ("efgp", 1_000_000)}


def _device(backend: str) -> str | None:
    """The accelerator *backend* reports, or ``None``. Asked, never assumed."""
    if backend == "jax":
        jax = pytest.importorskip("jax")
        platforms = [device.platform for device in jax.devices() if device.platform != "cpu"]
        return platforms[0] if platforms else None
    torch = pytest.importorskip("torch")
    return "cuda" if torch.cuda.is_available() else None


@pytest.fixture(scope="module")
def table(request: pytest.FixtureRequest) -> Iterator[list[dict[str, Any]]]:
    """Every record of this run, printed past pytest's capture when the module ends."""
    records: list[dict[str, Any]] = []
    yield records
    reporter = request.config.pluginmanager.getplugin("terminalreporter")
    for backend in ("jax", "torch"):
        found = [record for record in records if record["backend"] == backend]
        if found and reporter is not None:
            reporter.write_line("")
            reporter.write_line(solver_table.render(found))


CELLS = [
    cell for backend in ("jax", "torch") for cell in solver_table.cells(backend, "accelerator")
]


@pytest.mark.parametrize("cell", CELLS, ids=lambda cell: cell.label)
def test_a_cell_of_the_solver_table(cell: Any, table: list[dict[str, Any]]) -> None:
    device = _device(cell.backend)
    if device is None:
        pytest.skip(f"no {cell.backend} accelerator in this process")
    placed = dataclasses.replace(cell, device=device)
    records = solver_table.run_cell(placed, repeats=3, timeout=900.0)
    table.extend(records)
    missing = [record["status"] for record in records if record["status"].startswith("no ")]
    if missing:  # cufinufft, or a CUDA build of jax-finufft: scripts/cluster/nufft_gpu.sh
        pytest.skip(missing[0])
    assert {record["batch"] for record in records} == {1, solver_table.BATCH}
    for record in records:
        single = record["batch"] == 1
        if record["status"] == "ok":
            assert record["finite"], record
        elif record["status"] == "not batchable":
            assert not single, record
        else:
            assert record["status"] != "failed", record["stderr"]
            assert (
                not single
                or (cell.solver, cell.size) in MAY_EXHAUST_SINGLE
                or (record["status"].startswith("over"))
            ), record
