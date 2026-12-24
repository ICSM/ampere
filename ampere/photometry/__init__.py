"""Photometry in ampere: the observable's front door (W8.5).

One import for everything a fit to broadband photometry needs on the reference
(numpy) path: the container kind and the censoring declaration for its limits,
the likelihood families it is scored with, the reference backend's instrument
step, the filter library, and the reader that fills a ``PhotometricPoints`` from
a table::

    from ampere.photometry import (
        FilterLibrary, SyntheticPhotometry, read_photometry,
    )

**What this package is.** The front-door pattern of ``ampere.interferometry``
(W6.12) and ``ampere.spectroscopy`` (W7.3): a user-facing home layered over the
placement the contracts fix, not a place code moves to. The kind, the families
and :class:`~ampere.core.Censoring` stay in :mod:`ampere.core` and the step in each
backend. What is defined here and nowhere else is the filter library
(:mod:`ampere.photometry.library`) and the reader
(:mod:`ampere.photometry.catalogue`).

**Torch and jax users** compose from their own backend's
``SyntheticPhotometry``, whose ``from_library`` takes the same
:class:`~ampere.photometry.FilterLibrary`; the reader's output and the library are
backend-neutral. The noise models and the kernels belong to every observable
and are imported from :mod:`ampere.core`.

``import ampere`` imports none of this; the package is imported on its own.
"""

from __future__ import annotations

from ampere.backends.reference import CalibrationScale, SyntheticPhotometry
from ampere.core import (
    CauchyFamily,
    Censoring,
    GaussianFamily,
    PhotometricPoints,
    PoissonFamily,
    StudentTFamily,
)

from .catalogue import (
    VIZIER_FILTERS,
    CataloguePhotometry,
    PhotometryError,
    query_vizier_sed,
    read_photometry,
)
from .library import (
    ALMA_BANDS,
    Filter,
    FilterError,
    FilterLibrary,
    TopHat,
    UnknownFilterError,
    from_windows,
)

__all__ = [
    "ALMA_BANDS",
    "VIZIER_FILTERS",
    "CalibrationScale",
    "CataloguePhotometry",
    "CauchyFamily",
    "Censoring",
    "Filter",
    "FilterError",
    "FilterLibrary",
    "GaussianFamily",
    "PhotometricPoints",
    "PhotometryError",
    "PoissonFamily",
    "StudentTFamily",
    "SyntheticPhotometry",
    "TopHat",
    "UnknownFilterError",
    "from_windows",
    "query_vizier_sed",
    "read_photometry",
]
