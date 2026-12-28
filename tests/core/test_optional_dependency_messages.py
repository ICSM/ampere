"""The message of every ``OptionalDependencyError`` the package raises, verbatim (**W8.34**).
    'sbi.torch': 'simulation-based inference with SBIEngine requires the optional dependency \'torch\', which is not installed.\nInstall ampere\'s "sbi" extra: pip install "ampere-astro[sbi]"',
    'sbi.inference': 'simulation-based inference with SBIEngine requires the optional dependency \'sbi.inference\', which is not installed.\nInstall ampere\'s "sbi" extra: pip install "ampere-astro[sbi]"',

Recorded on the code as it stood before W8.34 added ``install_command``, so that
the addition is shown, not asserted, to leave every existing message
byte-identical. There are 16 constructor calls, in ``ampere`` and
``examples``, and a row per route that reaches one. Each row drives the call
site itself, with the import it
guards made to fail, rather than a copy of its arguments. The exception is
``numpyro``'s: ``NumpyroEngine._require`` is given the arguments
``__init__`` gives it, because reaching them through the constructor needs a
jax problem (``tests/inference/test_numpyro.py`` does that in the jax
environment).
"""

# The expected messages are verbatim, one literal per site.
# ruff: noqa: E501

from __future__ import annotations

import copy
import pickle
import sys
import types
from collections.abc import Callable

import pytest

from ampere.core.exceptions import OptionalDependencyError
from ampere.core.parameter import ParameterSet
from ampere.inference._blackjax import BlackjaxEngine
from ampere.inference._nested import NautilusEngine, UltranestEngine
from ampere.inference._numpyro import NumpyroEngine
from ampere.inference._sbi import _require_sbi
from ampere.inference._zeus import _require_zeus
from ampere.results import _plotting, calibration, diagnostics, emission, population, training
from examples.rhmf_trial.trial import require_rhmf

_ENGINE = "running the numpyro engine (ampere.inference.NumpyroEngine)"
_NESTED_NOTE = (
    " (no ampere extra provides this; numpyro's wrapper takes jaxns 2.x, and "
    "tensorflow-probability matching your jax)"
)
_NESTED_COMMAND = 'pip install "jaxns<3" tfp-nightly'


def _raised(call: Callable[[], object]) -> OptionalDependencyError:
    with pytest.raises(OptionalDependencyError) as raised:
        call()
    return raised.value


class _NoEngine:
    """A tree whose netCDF write fails as xarray's does without a backend."""

    def to_netcdf(self, target: str, engine: str | None = None) -> None:
        raise ValueError("no netCDF engine is installed")


def _netcdf_read_failure() -> None:
    raise emission._netcdf_dependency_error(ValueError("no netCDF engine is installed"))


def _sbi_without(blocked: str) -> Callable[[], object]:
    """``_require_sbi`` with *blocked* failing and the imports before it stubbed."""

    def call() -> object:
        with pytest.MonkeyPatch.context() as patch:
            sbi = types.ModuleType("sbi")
            sbi.__path__ = []
            inference = types.ModuleType("sbi.inference")
            sbi.inference = inference  # pyrefly: ignore[missing-attribute]
            patch.setitem(sys.modules, "sbi", sbi)
            patch.setitem(sys.modules, "sbi.inference", inference)
            patch.setitem(sys.modules, blocked, None)
            return _require_sbi()

    return call


def _numpyro_nested(module: str, package: str | None) -> Callable[[], object]:
    return lambda: NumpyroEngine._require(
        module, None, package=package, note=_NESTED_NOTE, command=_NESTED_COMMAND
    )


#: site -> (the module whose import fails, the call that reaches the site).
SITES: dict[str, tuple[str | None, Callable[[], object]]] = {
    "training.xarray": ("xarray", training._require_xarray),
    "training.write": (None, lambda: training._write(_NoEngine(), "x.nc", engine=None)),
    "plotting.matplotlib": ("matplotlib.pyplot", _plotting.require_matplotlib),
    "plotting.corner": ("corner", _plotting.require_corner),
    "calibration.xarray": ("xarray", calibration._require_xarray),
    "diagnostics.xarray": ("xarray", diagnostics._require_xarray),
    "population.arviz": ("arviz", population._require_arviz),
    "emission.arviz": ("arviz", emission._require_arviz),
    "emission.netcdf": (None, _netcdf_read_failure),
    "parameter.paramax": (None, lambda: ParameterSet.as_paramax(None)),  # pyrefly: ignore
    "sbi": ("sbi", _require_sbi),
    "sbi.torch": (None, _sbi_without("torch")),
    "sbi.inference": (None, _sbi_without("sbi.inference")),
    "zeus": ("zeus", _require_zeus),
    "nautilus": ("nautilus", NautilusEngine._require),
    "ultranest": ("ultranest", UltranestEngine._require),
    "blackjax": ("blackjax", BlackjaxEngine._require),
    "numpyro": ("numpyro", lambda: NumpyroEngine._require("numpyro", "jax")),
    "numpyro.nested": (
        "numpyro.contrib.nested_sampling",
        _numpyro_nested("numpyro.contrib.nested_sampling", "jaxns"),
    ),
    "numpyro.jaxns": ("jaxns", _numpyro_nested("jaxns", None)),
    "rhmf_trial": ("robusta_hmf", require_rhmf),
}

EXPECTED: dict[str, str] = {
    "training.xarray": "reading or writing a training set (results.md §11's layer 2 is netCDF, through xarray's DataTree). xarray arrives with arviz, which is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'xarray', which is not installed.\nInstall it with: pip install xarray",
    "training.write": "writing a training set as netCDF (results.md §11). h5netcdf is a base dependency of ampere, so this environment is incomplete requires the optional dependency 'h5netcdf', which is not installed.\nInstall it with: pip install h5netcdf",
    "plotting.matplotlib": "drawing a diagnostic plot (ampere.results is where all plotting lives, DEVELOPMENT_PLAN.md §4.6). matplotlib is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'matplotlib', which is not installed.\nInstall it with: pip install matplotlib",
    "plotting.corner": "drawing the pairwise marginal grid (ampere.results.plot_corner). corner is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'corner', which is not installed.\nInstall it with: pip install corner",
    "calibration.xarray": "assembling a calibration result (ampere.results.calibration returns an xarray.Dataset). xarray arrives with arviz, which is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'xarray', which is not installed.\nInstall it with: pip install xarray",
    "diagnostics.xarray": "assembling a coupling matrix summary (ampere.results.diagnostics builds an xarray.Dataset before handing it to arviz.summary). xarray arrives with arviz, which is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'xarray', which is not installed.\nInstall it with: pip install xarray",
    "population.arviz": "building a population-hyperparameter run's xarray.DataTree (ampere.results.population, W5.13). arviz is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'arviz', which is not installed.\nInstall it with: pip install arviz",
    "emission.arviz": "emitting a run's results (ampere.results uses ArviZ's DataTree as the single results format, DEVELOPMENT_PLAN.md §4.6). arviz is a base dependency of ampere, so this environment is incomplete rather than merely missing an extra requires the optional dependency 'arviz', which is not installed.\nInstall it with: pip install arviz",
    "emission.netcdf": "reading or writing a run as netCDF (any of h5netcdf+h5py or netCDF4 will do; arviz itself does not require one). h5netcdf is a base dependency of ampere, so this environment is incomplete requires the optional dependency 'h5netcdf', which is not installed.\nInstall it with: pip install h5netcdf",
    "parameter.paramax": "lowering a ParameterSet to a paramax pytree (ampere.backends.jax's job, not ampere.core's — see docs/design/contracts/parameters.md) requires the optional dependency 'paramax', which is not installed.\nInstall ampere's \"jax\" extra: pip install \"ampere-astro[jax]\"",
    "sbi": 'simulation-based inference with SBIEngine requires the optional dependency \'sbi\', which is not installed.\nInstall ampere\'s "sbi" extra: pip install "ampere-astro[sbi]"',
    "zeus": 'running the zeus ensemble slice sampler (ampere.inference.ZeusEngine) requires the optional dependency \'zeus\', which is not installed.\nInstall ampere\'s "zeus" extra: pip install "ampere-astro[zeus]"',
    "nautilus": 'running the nautilus nested sampler (ampere.inference.NautilusEngine) requires the optional dependency \'nautilus\', which is not installed.\nInstall ampere\'s "nautilus" extra: pip install "ampere-astro[nautilus]"',
    "ultranest": 'running the ultranest nested sampler (ampere.inference.UltranestEngine) requires the optional dependency \'ultranest\', which is not installed.\nInstall ampere\'s "ultranest" extra: pip install "ampere-astro[ultranest]"',
    "blackjax": 'running the blackjax engine (ampere.inference.BlackjaxEngine) requires the optional dependency \'blackjax\', which is not installed.\nInstall ampere\'s "blackjax" extra: pip install "ampere-astro[blackjax]"',
    "numpyro": 'running the numpyro engine (ampere.inference.NumpyroEngine) requires the optional dependency \'numpyro\', which is not installed.\nInstall ampere\'s "jax" extra: pip install "ampere-astro[jax]"',
    "numpyro.nested": "running the numpyro engine (ampere.inference.NumpyroEngine) (no ampere extra provides this; numpyro's wrapper takes jaxns 2.x, and tensorflow-probability matching your jax) requires the optional dependency 'jaxns', which is not installed.\nInstall it with: pip install \"jaxns<3\" tfp-nightly",
    "numpyro.jaxns": "running the numpyro engine (ampere.inference.NumpyroEngine) (no ampere extra provides this; numpyro's wrapper takes jaxns 2.x, and tensorflow-probability matching your jax) requires the optional dependency 'jaxns', which is not installed.\nInstall it with: pip install \"jaxns<3\" tfp-nightly",
    "rhmf_trial": 'running the RHMF exploratory trial requires the optional dependency \'robusta_hmf\', which is not installed.\nInstall ampere\'s "rhmf" extra: pip install "ampere-astro[rhmf]"',
}


def test_every_site_is_recorded() -> None:
    assert set(EXPECTED) == set(SITES)


@pytest.mark.parametrize("name", list(SITES))
def test_message_is_unchanged(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    module, call = SITES[name]
    if module is not None:
        # None in sys.modules is Python's spelling of "this import fails".
        monkeypatch.setitem(sys.modules, module, None)
    assert str(_raised(call)) == EXPECTED[name]


@pytest.mark.parametrize("name", ["numpyro.nested", "numpyro.jaxns"])
def test_nested_carries_its_command(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    module, call = SITES[name]
    assert module is not None
    monkeypatch.setitem(sys.modules, module, None)
    error = _raised(call)
    assert error.install_command == _NESTED_COMMAND
    assert error.extra is None
    assert isinstance(error.__cause__, ImportError)


def test_no_command_is_none() -> None:
    assert OptionalDependencyError("zeus", extra="zeus").install_command is None


@pytest.mark.parametrize("extra", [None, "jax"])
def test_an_empty_command_is_no_command(extra: str | None) -> None:
    error = OptionalDependencyError("jaxns", extra=extra, install_command="")
    assert str(error) == str(OptionalDependencyError("jaxns", extra=extra))


def test_an_extra_and_a_command_are_both_printed() -> None:
    error = OptionalDependencyError(
        "jaxns", extra="jax", context="sampling", install_command="pip install jaxns==2.6"
    )
    assert str(error) == (
        "sampling requires the optional dependency 'jaxns', which is not installed."
        '\nInstall ampere\'s "jax" extra: pip install "ampere-astro[jax]"'
        "\nOr install it with: pip install jaxns==2.6"
    )
    assert (error.extra, error.install_command) == ("jax", "pip install jaxns==2.6")


def _pickled(error: OptionalDependencyError) -> OptionalDependencyError:
    return pickle.loads(pickle.dumps(error))


def _rebuilt(error: OptionalDependencyError) -> OptionalDependencyError:
    return type(error)(*error.args)


@pytest.mark.parametrize(
    "remake",
    [_pickled, copy.copy, copy.deepcopy, _rebuilt],
    ids=["pickle", "copy", "deepcopy", "args"],
)
@pytest.mark.parametrize("command", [None, _NESTED_COMMAND])
@pytest.mark.parametrize("extra", [None, "jax"])
def test_the_exception_survives(
    remake: Callable[[OptionalDependencyError], OptionalDependencyError],
    extra: str | None,
    command: str | None,
) -> None:
    error = OptionalDependencyError("jaxns", extra, "sampling", command)
    again = remake(error)
    assert type(again) is OptionalDependencyError
    assert again is not error
    assert str(again) == str(error)
    assert again.msg == error.msg
    assert again.args == error.args == ("jaxns", extra, "sampling", command)
    assert (again.package, again.extra, again.context, again.install_command) == (
        "jaxns",
        extra,
        "sampling",
        command,
    )
