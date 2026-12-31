"""W8.23: the comparison page shows the recipe by the markers the recipe carries.

Here, not beside the recipe's own tests, because a change under ``docs/source``
runs the ``core`` group and no other (``tests/core/test_path_filters.py``).
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MARKERS = ("# [recipe-start]", "# [recipe-end]")


def test_the_page_includes_the_recipe_between_its_markers() -> None:
    page = (ROOT / "docs" / "source" / "compare.rst").read_text(encoding="utf-8")
    recipe = (ROOT / "examples" / "harmonic_evidence" / "recipe.py").read_text(encoding="utf-8")
    assert ".. literalinclude:: ../../examples/harmonic_evidence/recipe.py" in page
    assert f":start-after: {MARKERS[0]}" in page and f":end-before: {MARKERS[1]}" in page
    for marker in MARKERS:
        assert recipe.count(marker) == 1
