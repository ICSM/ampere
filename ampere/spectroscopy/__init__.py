"""Spectroscopy in ampere: the observable's front door (W7.3).

One import for everything a fit to spectra and photometry needs on the
reference (numpy) path: the two container kinds, the likelihood families they
are scored with, the reference backend's instrument steps, the readers that
fill a ``Spectrum`` from a JWST pipeline product or a CASSIS *Spitzer*/IRS
file, and the adapter that takes a specutils spectrum (every format specutils
reads)::

    from ampere.spectroscopy import (
        from_specutils, read_cassis, read_jwst, Spectrum, LSFConvolution, Resample,
        GaussianFamily,
    )

**What this package is.** The front-door pattern of ``ampere.interferometry``
(W6.12, the placement memo's option D, ``docs/design/phase4_placement_memo.md``
§2.2 to 2.4) applied to spectroscopy: a user-facing home *layered over* the
placement that the contracts fix, not a place code moves to. The kinds and the
families stay in :mod:`ampere.core`, where every backend reads them; the steps
stay in each backend, under the backend rule (one name per backend, a native
problem composed entirely from one backend's pieces). What is defined here and
nowhere else are the readers, :func:`read_jwst` (:mod:`ampere.spectroscopy.jwst`)
and :func:`read_cassis` (:mod:`ampere.spectroscopy.cassis`), and the adapter
:func:`from_specutils` (:mod:`ampere.spectroscopy.specutils_adapter`), whose
specutils dependency is imported only when it is called.

**What is re-exported, and what is not.** The kinds :class:`~ampere.core.Spectrum`,
:class:`~ampere.core.PhotometricPoints` and :class:`~ampere.core.LineFluxes`
(W7.9); the four families a flux is scored
with (:class:`~ampere.core.GaussianFamily`, :class:`~ampere.core.StudentTFamily`,
:class:`~ampere.core.CauchyFamily`, :class:`~ampere.core.PoissonFamily` — the
complex, Rice and von Mises families are interferometric and live behind
``ampere.interferometry``); the reference steps that act on a spectrum
(:class:`~ampere.backends.reference.Resample`,
:class:`~ampere.backends.reference.LSFConvolution`,
:class:`~ampere.backends.reference.CalibrationScale`,
:class:`~ampere.backends.reference.SyntheticPhotometry`,
:class:`~ampere.backends.reference.LineIntegration`); and the readers with
their errors. A fit to a table of line fluxes rather than a spectrum is the
:doc:`line_fluxes` tutorial. The noise models (``IndependentNoise``,
``GaussianProcessNoise``) and the kernels are not, following the
interferometry door's line: they belong to every observable alike, and a fit
imports them from :mod:`ampere.core`. Nor are the source models: a spectral
model is the user's choice of physics, not part of the observable.

**Torch and jax users** compose from their own backend's pieces, as before.
Nothing native is re-exported here, because a reference step in a torch
problem is refused at composition, and a front door that offered one would be
offering a refusal. The ``Spectrum`` :func:`read_jwst` returns is
backend-neutral and feeds any backend's steps unchanged.

``import ampere`` imports none of this; the package is imported on its own.
"""

from __future__ import annotations

from ampere.backends.reference import (
    CalibrationScale,
    LineIntegration,
    LSFConvolution,
    Resample,
    SyntheticPhotometry,
)
from ampere.core import (
    CauchyFamily,
    GaussianFamily,
    LineFluxes,
    PhotometricPoints,
    PoissonFamily,
    Spectrum,
    StudentTFamily,
)

from .cassis import CASSISError, read_cassis
from .jwst import JWSTError, read_jwst
from .specutils_adapter import SpecutilsError, from_specutils

__all__ = [
    "CASSISError",
    "CalibrationScale",
    "CauchyFamily",
    "GaussianFamily",
    "JWSTError",
    "LSFConvolution",
    "LineFluxes",
    "LineIntegration",
    "PhotometricPoints",
    "PoissonFamily",
    "Resample",
    "Spectrum",
    "SpecutilsError",
    "StudentTFamily",
    "SyntheticPhotometry",
    "from_specutils",
    "read_cassis",
    "read_jwst",
]
