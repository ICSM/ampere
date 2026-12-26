"""``ampere.photometry``: the front door's exports, and ``import ampere`` untouched (W8.5)."""

from __future__ import annotations

import os
import subprocess
import sys

import ampere.backends.reference as reference
import ampere.core as core
import ampere.photometry as photometry
from ampere.photometry import catalogue, library

#: Where each re-export is defined; the door re-exports, it does not redefine.
HOMES = {
    "PhotometricPoints": core,
    "Censoring": core,
    "GaussianFamily": core,
    "StudentTFamily": core,
    "CauchyFamily": core,
    "PoissonFamily": core,
    "CalibrationScale": reference,
    "SyntheticPhotometry": reference,
    "ALMA_BANDS": library,
    "Filter": library,
    "FilterError": library,
    "FilterLibrary": library,
    "TopHat": library,
    "UnknownFilterError": library,
    "from_windows": library,
    "VIZIER_FILTERS": catalogue,
    "CataloguePhotometry": catalogue,
    "PhotometryError": catalogue,
    "query_vizier_sed": catalogue,
    "read_photometry": catalogue,
}


def test_the_exports_are_the_list_and_the_same_objects() -> None:
    assert sorted(photometry.__all__) == sorted(HOMES)
    for name, home in HOMES.items():
        assert getattr(photometry, name) is getattr(home, name), name


def test_import_ampere_does_not_import_the_door() -> None:
    probe = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys\n"
                "import ampere\n"
                "print(sorted(m for m in sys.modules\n"
                "    if m.startswith(('ampere.photometry', 'ampere.legacy', 'pyphot'))))\n"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert probe.stdout.strip() == "[]"


def test_the_library_and_the_reader_need_no_pyphot(tmp_path) -> None:
    """The v2 path, the bundled file included, runs where pyphot cannot be imported."""
    probe = subprocess.run(
        [
            sys.executable,
            "-W",
            "ignore",
            "-c",
            (
                "import sys\n"
                "sys.modules['pyphot'] = None\n"
                "import numpy as np\n"
                "from ampere.photometry import SyntheticPhotometry\n"
                "step = SyntheticPhotometry.from_library(['2MASS_J', 'ALMA/ALMA.B6'],\n"
                "    np.geomspace(1.0, 2000.0, 3000))\n"
                "print(step.detectors, [m for m in sys.modules if m.startswith('ampere.legacy')])\n"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "XDG_CACHE_HOME": str(tmp_path)},
    )
    assert probe.stdout.strip() == "('photon', 'energy') []"
