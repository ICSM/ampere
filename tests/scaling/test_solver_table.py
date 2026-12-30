"""The solver-by-device table's CPU column, at the sizes a shared machine carries.

**W8.7.** ``pixi run -e jax scaling`` (or ``-e torch``) prints it.
``solver_table.py`` beside this file says what a cell is; the sizes above
:data:`SIZES` are reached by running that file directly. No time is asserted:
each row holds that the solvers it compares computed **one** number, which is the
condition for comparing their speed at all.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

_TABLE = Path(__file__).resolve().with_name("solver_table.py")
_SPEC = importlib.util.spec_from_file_location("ampere_solver_table", _TABLE)
assert _SPEC is not None and _SPEC.loader is not None
solver_table = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = solver_table
_SPEC.loader.exec_module(solver_table)

SIZES = (1_000, 10_000)
#: Resident memory one cell may reach before it is stopped and recorded so.
MAX_GB = 3.0
#: What the table's basis leaves out, in nats per sample. A truncated basis costs a
#: fixed amount *per sample*, so the bound scales with N; it is half as large again
#: as the measurement (Matérn-3/2: 0.0023 on the spectrum, 0.0066 on the image) and
#: says the table's cells are the ones ``solvers.rst`` describes, not that they are
#: accurate. Accuracy is the conformance battery's claim.
NATS_PER_SAMPLE = {"spectrum": 0.0035, "image": 0.01}


def test_a_solver_the_table_does_not_know_is_refused(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit):
        solver_table.main(["--solvers", "fourier"])
    assert "invalid choice" in capsys.readouterr().err


@pytest.mark.parametrize("shape", solver_table.SHAPES)
@pytest.mark.parametrize("backend", ["jax", "torch"])
def test_every_solver_times_the_same_number(
    backend: str, shape: str, capsys: pytest.CaptureFixture[str]
) -> None:
    pytest.importorskip(backend)
    records: list[dict[str, Any]] = []
    for cell in solver_table.cells(backend, "cpu", sizes=SIZES, shapes=(shape,)):
        records.extend(solver_table.run_cell(cell, repeats=3, max_gb=MAX_GB))
    with capsys.disabled():
        print("\n" + solver_table.render(records))
    failed = [record for record in records if record["status"] == "failed"]
    assert not failed, failed[0]["stderr"]
    for size in SIZES:
        measured = [r for r in records if r["size"] == size and r["status"] == "ok"]
        assert measured and all(record["finite"] for record in measured)
        values = {(r["solver"], r["assembly"]): r["value"] for r in measured if r["batch"] == 1}
        exact = [value for (name, _), value in values.items() if name not in {"hsgp", "efgp"}]
        # The two assemblies are one solver: no basis comes between them (W8.37).
        assemblies = [value for (name, _), value in values.items() if name == "efgp"]
        assert len(assemblies) == 2 and abs(assemblies[0] - assemblies[1]) < 1e-6, values
        for value in values.values():
            assert not exact or abs(value - exact[0]) < NATS_PER_SAMPLE[shape] * size, values
        assert max(exact, default=0.0) - min(exact, default=0.0) < 1e-6 * size, values
