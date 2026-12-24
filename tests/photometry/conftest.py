"""The photometry suite never touches the network or the user's cache.

Two exceptions: the live row, which has its own marker, and
:func:`svo_snapshot`, which downloads the pinned filters if the vendored
snapshot is ever removed (``tests/data/README.md``).
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import pytest

from ampere.photometry import FilterLibrary, UnknownFilterError, library

DATA = Path(__file__).resolve().parents[1] / "data"
VENDORED = DATA / "svo"


def snapshot_names() -> list[str]:
    """The filters pinned: the list's (corrected), 2MASS and WISE."""
    with (DATA / "filters.csv").open(newline="") as handle:
        listed = [row[1] for row in csv.reader(handle) if not row[1].startswith("ALMA/")]
    listed = [name.replace("WFI.FPrism", "WFI.Prism") for name in listed]
    listed = [name.replace("WFI.FGrism", "WFI.Grism") for name in listed]
    listed += [f"2MASS/2MASS.{band}" for band in ("J", "H", "Ks")]
    return listed + [f"WISE/WISE.W{n}" for n in range(1, 5)]


def svo_snapshot() -> Path:
    """The vendored snapshot, or a downloaded one; skips the module when offline."""
    if VENDORED.is_dir():
        return VENDORED
    root = Path(os.environ.get("AMPERE_TEST_DATA", Path.home() / ".cache" / "ampere-test-data"))
    try:
        FilterLibrary(cache=root / "svo").fetch(*snapshot_names())
    except UnknownFilterError as exc:
        pytest.skip(
            f"no tests/data/svo, and the SVO could not supply it: {exc}", allow_module_level=True
        )
    return root / "svo"


@pytest.fixture(autouse=True)
def isolated(
    request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    if request.node.get_closest_marker("svo_live"):
        return

    def refuse(url: str, **kwargs: object) -> bytes:
        raise AssertionError(f"a test reached for the network: {url}")

    monkeypatch.setattr(library, "_download", refuse)
