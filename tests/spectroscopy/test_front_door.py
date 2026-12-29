"""``ampere.spectroscopy``: the front door's exports, and ``import ampere`` untouched (W7.3)."""

from __future__ import annotations

import subprocess
import sys

import ampere.backends.reference as reference
import ampere.core as core
import ampere.spectroscopy as spectroscopy
from ampere.spectroscopy import cassis, jwst, specutils_adapter

#: Where each re-export is defined; the door re-exports, it does not redefine.
HOMES = {
    "Spectrum": core,
    "PhotometricPoints": core,
    "LineFluxes": core,
    "GaussianFamily": core,
    "StudentTFamily": core,
    "CauchyFamily": core,
    "PoissonFamily": core,
    "Resample": reference,
    "LSFConvolution": reference,
    "CalibrationScale": reference,
    "SyntheticPhotometry": reference,
    "LineIntegration": reference,
    "read_jwst": jwst,
    "JWSTError": jwst,
    "read_cassis": cassis,
    "CASSISError": cassis,
    "from_specutils": specutils_adapter,
    "SpecutilsError": specutils_adapter,
}


def test_the_exports_are_the_list_and_the_same_objects() -> None:
    assert sorted(spectroscopy.__all__) == sorted(HOMES)
    for name, home in HOMES.items():
        assert getattr(spectroscopy, name) is getattr(home, name), name


def test_the_interferometric_families_and_the_noise_models_stay_out() -> None:
    for name in ("ComplexGaussianFamily", "RiceFamily", "VonMisesFamily", "GaussianProcessNoise"):
        assert not hasattr(spectroscopy, name), name


def test_import_ampere_does_not_import_the_door() -> None:
    probe = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys\n"
                "import ampere\n"
                "print(sorted(m for m in sys.modules if m.startswith('ampere.spectroscopy')))\n"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert probe.stdout.strip() == "[]"


def test_without_specutils_the_door_imports_and_the_adapter_names_the_extra() -> None:
    probe = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys\n"
                "sys.modules['specutils'] = None\n"
                "from ampere.core import OptionalDependencyError\n"
                "from ampere.spectroscopy import from_specutils, read_jwst\n"
                "try:\n"
                "    from_specutils(object())\n"
                "except OptionalDependencyError as error:\n"
                "    print(error.package, error.extra)\n"
                "    print(error)\n"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert probe.stdout.splitlines()[0] == "specutils specutils"
    assert 'pip install "ampere-astro[specutils]"' in probe.stdout


def test_import_of_the_door_does_not_import_specutils() -> None:
    probe = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys\n"
                "import ampere.spectroscopy\n"
                "extra = ('specutils', 'asdf', 'gwcs', 'ndcube')\n"
                "print([name for name in extra if name in sys.modules])\n"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert probe.stdout.strip() == "[]"
