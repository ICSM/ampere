"""The CI path filter never classes a file that a test reads as prose.

``.github/scripts/path_filters.py`` decides which CI jobs do real work. Its one
dangerous mistake is to skip the suites for a change they would have caught, so
the rows here pin the two documentation buckets and what a push may skip.
"""

from __future__ import annotations

import ast
import importlib.util
import subprocess
import tomllib
from collections.abc import Iterator
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / ".github" / "scripts" / "path_filters.py"

HANDOFF = "docs/development.md"
PAGE = "docs/source/sbi.rst"
CODE = "ampere/core/foreign.py"


@pytest.fixture(scope="module")
def filters() -> ModuleType:
    if not SCRIPT.is_file():
        pytest.skip("not a repository checkout")
    spec = importlib.util.spec_from_file_location("path_filters", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    ("path", "bucket"),
    [
        (HANDOFF, "PROSE"),
        ("WORK_ITEMS.md", "PROSE"),
        ("docs/design/lowering.md", "PROSE"),
        ("docs/design/modalities/interferometry.md", "PROSE"),
        (PAGE, "SITE"),
        ("docs/source/notebooks/quickstart.ipynb", "SITE"),
        # Executed as doctests, metadata, code, or simply not on the list.
        ("docs/design/contracts/parameters.md", "DOCS"),
        ("docs/design/walkthroughs/persona_a.py", "DOCS"),
        ("docs/a_new_page.md", "DOCS"),
        ("README.md", "DOCS"),
        ("NEW.md", "DOCS"),
        ("tests/core/notes.md", "CORE"),
        (".github/workflows/ci.yml", "CORE"),
        (CODE, "CORE"),
        ("CITATION.cff", "OTHER"),
        ("something_new", "OTHER"),
    ],
)
def test_classification(filters: ModuleType, path: str, bucket: str) -> None:
    assert filters.classify(path) == bucket


@pytest.mark.parametrize("push", [True, False])
def test_what_a_documentation_change_runs(filters: ModuleType, push: bool) -> None:
    assert not any(filters.decide([HANDOFF, "WORK_ITEMS.md"], push=push).values())
    page = filters.decide([HANDOFF, PAGE], push=push)
    assert {flag for flag, on in page.items() if on} == {"run_docs", "run_doctests"}


@pytest.mark.parametrize(
    "other",
    [CODE, "README.md", "docs/design/contracts/parameters.md", "ampere/backends/jax/gp.py"],
)
def test_a_push_with_anything_else_in_it_runs_everything(filters: ModuleType, other: str) -> None:
    assert all(filters.decide([HANDOFF, PAGE, other], push=True).values())


@pytest.mark.parametrize("paths", [None, []])
def test_no_diff_runs_everything(filters: ModuleType, paths: list[str] | None) -> None:
    assert all(filters.decide(paths, push=True).values())
    assert all(filters.decide(paths).values())


def test_a_file_moved_out_of_the_package_is_still_a_code_change(
    filters: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def git(*args: str) -> str:
        identity = ("-c", "user.name=t", "-c", "user.email=t@example.invalid")
        command = ["git", *identity, "-c", "commit.gpgsign=false", *args]
        return subprocess.run(command, check=True, capture_output=True, text=True).stdout.strip()

    monkeypatch.chdir(tmp_path)
    git("init", "-q")
    source = tmp_path / CODE
    source.parent.mkdir(parents=True)
    source.write_text("x = 1\n" * 50)
    git("add", ".")
    git("commit", "-qm", "one")
    before = git("rev-parse", "HEAD")
    (tmp_path / "docs" / "design").mkdir(parents=True)
    git("mv", CODE, "docs/design/foreign.md")
    git("commit", "-qm", "two")
    paths = filters.git_diff_paths(before, "HEAD")
    assert set(paths) == {CODE, "docs/design/foreign.md"}
    assert filters.is_ancestor(before, "HEAD")
    assert not filters.is_ancestor("0" * 40, "HEAD")


def _string_literals(directory: Path) -> Iterator[tuple[Path, str]]:
    for path in sorted(directory.rglob("*.py")):
        if path == Path(__file__).resolve():
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                yield path, node.value


def test_no_test_or_example_names_a_prose_file(filters: ModuleType) -> None:
    """A path a test opens is spelled as a string literal; none may be prose.

    Docstrings, comments and messages mention these files freely, so only a
    literal that *is* the file's name (or a path ending in it) counts.
    """
    prose = {Path(p).name for p in filters._PROSE_EXACT} | {
        p.name
        for p in (ROOT / "docs" / "design").rglob("*.md")
        if filters.classify(p.relative_to(ROOT).as_posix()) == "PROSE"
    }
    # docs/design has README.md files, but so do directories a test may read.
    prose -= {"README.md"}
    offenders = [
        f"{path.relative_to(ROOT)}: {value}"
        for directory in ("tests", "examples")
        for path, value in _string_literals(ROOT / directory)
        if value.rsplit("/", 1)[-1] in prose
    ]
    assert not offenders, "\n".join(offenders)


def test_only_the_core_group_reads_the_documentation(filters: ModuleType) -> None:
    """A change under docs/source runs the `core` group's tests and no others."""
    tasks = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    core = tasks["tool"]["pixi"]["tasks"]["test-group-core"].split()[1:]
    readers = {
        path.relative_to(ROOT).as_posix()
        for path, value in _string_literals(ROOT / "tests")
        if value == "docs" or (value.startswith("docs/") and not any(c.isspace() for c in value))
    }
    assert "tests/core/test_spec_doctests.py" in readers
    outside = {path for path in readers if not path.startswith(tuple(f"{d}/" for d in core))}
    assert not outside
