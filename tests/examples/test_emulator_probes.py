"""``examples/emulator_probes/error_probe.py``: the NUTS route and the summariser (W8.3).

The probe's real inputs are retrained from about 950 MB of cached PHOENIX
spectra, which no test machine has. The fixture stands the committed emulator
in for the retrained one and its own predictions for the held-out spectra, so
these rows test the machinery and say nothing about an error model.
"""

from __future__ import annotations

import importlib.util
import json
import pathlib
import shutil
from typing import Any

import numpy as np
import pytest

from ampere.core import NumpyOps
from examples.emulator_probes import error_probe as probe
from examples.phoenix_star import emulator
from examples.phoenix_star import train_emulator as trainer

needs_jax = pytest.mark.skipif(importlib.util.find_spec("jax") is None, reason="needs ampere[jax]")


@pytest.fixture
def output(tmp_path: pathlib.Path) -> pathlib.Path:
    """An ``--output`` directory as ``train`` leaves it, for the ``logg45`` hold-out."""
    nodes = trainer.grid_nodes()
    nodes = nodes[probe.held_out("logg45", nodes)]
    ops = NumpyOps()
    arrays = emulator.emulator_arrays(ops, emulator.load_emulator())
    spectra = np.array([emulator.log_shape(ops, arrays, *node) for node in nodes])
    shutil.copy(emulator.EMULATOR_FILE, tmp_path / "emulator_logg45.npz")
    np.savez(tmp_path / "heldout_logg45.npz", nodes=nodes, log_flux=spectra)
    return tmp_path


@needs_jax
def test_the_nuts_route_writes_a_record_the_summariser_reads(
    output: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(probe, "STARTS", 1)
    budget = ["--warmup", "4", "--draws", "4", "--chains", "2", "--max-tree-depth", "3"]
    fit = ["fit", "--engine", "nuts", "--holdout", "logg45", "--object", "3"]
    code = probe.main(["--output", str(output), *fit, "--model", "coefficients", *budget])
    path = probe.result_path(output, "logg45", 3, "coefficients", "nuts")
    record = json.loads(path.read_text())
    assert code == 0, record.get("error")
    assert (record["engine"], record["backend"]) == ("nuts", "jax")
    assert (record["warmup"], record["draws"], record["chains"]) == (4, 4, 2)
    assert len(record["free_parameters"]) == 6 + 10
    assert set(record["posterior"]) == set(probe.PARAMETERS)
    nuts = record["nuts"]
    assert len(nuts["step_size"]) == 2
    assert 1 <= nuts["tree_depth_max"] <= 3
    # The tally sees the warm-up too, which the sampler's own tree sizes do not.
    assert nuts["gradient_evaluations"] > nuts["gradient_evaluations_kept_draws"] >= 8
    # The ensemble's record of the same fit would be another file.
    assert not probe.result_path(output, "logg45", 3, "coefficients").exists()
    assert "## nuts" in probe.summarise(output)


def test_an_engine_refuses_the_others_budget(
    output: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    fit = ["--output", str(output), "fit", "--holdout", "logg45", "--object", "0"]
    with pytest.raises(SystemExit):
        probe.main([*fit, "--model", "none", "--warmup", "10"])
    assert "--engine emcee does not take --warmup" in capsys.readouterr().err


def _record(index: int, teff: float, z: float, **changes: Any) -> dict[str, Any]:
    posterior = {
        name: {"z": z, "sd": 1.0, "covered68": abs(z) < 1, "covered95": abs(z) < 2}
        for name in probe.PARAMETERS
    }
    return {
        "holdout": "teff-alternate",
        "object": index,
        "model": "none",
        "engine": "emcee",
        "status": "ok",
        "converged": True,
        "verdict": "",
        "wall_seconds": 1.0,
        "truth": {"teff": teff, "logg": 4.5},
        "posterior": posterior,
        **changes,
    }


def test_the_summary_gives_every_verdict_with_and_without_5100_k(tmp_path: pathlib.Path) -> None:
    # Eight converged fits: two bad ones at 5100 K, six good ones elsewhere; and
    # one unconverged fit that must be counted and not read.
    records = [_record(i, 5100.0, 9.0) for i in (0, 1)]
    records += [_record(i, 5900.0, 1.0) for i in range(2, 8)]
    records += [_record(8, 6100.0, 50.0, converged=False)]
    folder = tmp_path / "fits" / "teff-alternate"
    folder.mkdir(parents=True)
    for record in records:
        (folder / f"{record['object']:02d}_none.json").write_text(json.dumps(record))
    text = probe.summarise(tmp_path)

    def verdict(title: str) -> str:
        table = text.split(f"**teff-alternate -- verdict, {title}**")[1]
        return next(line for line in table.splitlines() if line.startswith("| `none`"))

    # sqrt((2 * 81 + 6) / 8) = 4.58; the band is 1 +/- 2/sqrt(2n): 0.5 at n = 8,
    # 0.58 at n = 6.
    assert verdict("with the 5100 K objects") == (
        "| `none` | 9 | 8 | 0.50-1.50 | 4.58 out | 4.58 out | 4.58 out | 3 of 3 out |"
    )
    assert verdict("without the 5100 K objects") == (
        "| `none` | 7 | 6 | 0.42-1.58 | 1.00 in | 1.00 in | 1.00 in | calibrated |"
    )
    assert "Verdicts resting on the 5100 K objects: `none`." in text
    assert "| `none` | 3 of 3 | 0 of 3 |" in text
