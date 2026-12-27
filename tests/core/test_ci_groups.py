"""CI's divided ``backends`` group still runs every row somewhere.

``pyproject.toml``'s ``test-group-backends`` is one task in dev, jax and
nested. On torch it is two cells (``-nuts`` and ``-rest``), and the ``sbi``
cell runs only the rows that need the ``sbi`` extra (``--sbi-rows``). Each
division could lose a row silently; these tests are what would notice.
"""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _task(name: str) -> list[str]:
    tasks = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["pixi"][
        "tasks"
    ]
    command = tasks[name]
    assert isinstance(command, str)
    words = command.split()
    assert words[0] == "pytest"
    return words[1:]


def test_the_two_torch_cells_partition_the_backends_group() -> None:
    """``-rest`` ignores exactly the files ``-nuts`` names; together they are the group."""
    whole = _task("test-group-backends")
    nuts = _task("test-group-backends-nuts")
    rest = _task("test-group-backends-rest")
    ignored = [word.removeprefix("--ignore=") for word in rest if word.startswith("--ignore=")]
    assert [word for word in rest if not word.startswith("--ignore=")] == whole
    assert "tests/conformance" in nuts
    named = [word for word in nuts if word != "tests/conformance"]
    assert sorted(named) == sorted(ignored)
    assert named
    for name in named:
        assert (ROOT / name).is_file(), name
        assert any(name.startswith(f"{directory}/") for directory in whole), name


def test_the_sbi_cell_selects_from_the_whole_group() -> None:
    """``-sbi`` is the group's own paths behind ``--sbi-rows``, nothing narrower."""
    assert _task("test-group-backends-sbi") == ["--sbi-rows", *_task("test-group-backends")]


def test_no_row_of_the_group_decides_its_sbi_skip_inside_a_test() -> None:
    """``--sbi-rows`` reads ``skipif`` markers; an ``importorskip`` row would be dropped unseen."""
    pattern = re.compile(r"""importorskip\(\s*["']sbi\b""")
    offenders = [
        path.relative_to(ROOT).as_posix()
        for directory in _task("test-group-backends")
        for path in sorted((ROOT / directory).rglob("*.py"))
        if pattern.search(path.read_text(encoding="utf-8"))
    ]
    assert not offenders, (
        "use a skipif marker whose reason names the 'sbi' extra (each file's needs_sbi): "
        + ", ".join(offenders)
    )


def test_every_file_of_the_group_that_names_the_extra_marks_its_rows() -> None:
    """A file that asks whether ``sbi`` is installed spells its skip as ``--sbi-rows`` reads it."""
    asks = re.compile(r"""find_spec\(\s*["']sbi["']""")
    marks = re.compile(r"reason=[^\n]*sbi", re.IGNORECASE)
    offenders = []
    for directory in _task("test-group-backends"):
        for path in sorted((ROOT / directory).rglob("test_*.py")):
            text = path.read_text(encoding="utf-8")
            if asks.search(text) and not ("skipif(" in text and marks.search(text)):
                offenders.append(path.relative_to(ROOT).as_posix())
    assert not offenders, ", ".join(offenders)
