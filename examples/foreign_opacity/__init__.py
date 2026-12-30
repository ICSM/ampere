"""A Fortran-style opacity routine inside a native dust model (W8.0).

The worked example of "Your own routine in a native problem"
(``docs/source/advanced.rst``). :mod:`.opacity` stands in for the user's
compiled routine and its :mod:`ctypes` wrapper; :mod:`.model` is the dust model
around it, written once against :class:`ampere.core.PortableModel`, with
one-line twins in :mod:`.model_jax` and :mod:`.model_torch`; :mod:`.fit`
composes and fits it, and :mod:`.surrogate` does so on a slope fitted beforehand
(W8.21).
"""

from __future__ import annotations

from .model import OpacityDust
from .opacity import grain_opacity

__all__ = ["OpacityDust", "grain_opacity"]
