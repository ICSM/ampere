"""The user's routine: a grain-size quadrature with a Fortran calling convention.

:func:`kappa_` is what ``ctypes.CDLL("libopacity.so").kappa_`` would be: a
subroutine taking every argument **by reference** and writing its answer into a
buffer the caller supplies. It is numpy here so that the example needs no
compiler; nothing in the wrapper below it, or in the model, would change for
the compiled one.
"""

from __future__ import annotations

import ctypes
from typing import Any

import numpy as np

__all__ = ["grain_opacity", "kappa_"]

_DOUBLE = ctypes.POINTER(ctypes.c_double)

#: Grain density, g / cm^3; the smallest grain, micron; the emissivity index
#: of a grain small compared with the wavelength.
_DENSITY, _SMALLEST, _INDEX = 3.0, 0.01, 1.8
_NODES = 200


def kappa_(n: Any, wavelength: Any, largest: Any, kappa: Any) -> None:
    """``SUBROUTINE KAPPA(N, WAVELENGTH, LARGEST, KAPPA)``: absorption opacity, cm^2 / g.

    A power-law size distribution, ``n(a) ~ a**-3.5`` up to LARGEST (micron),
    of grains whose absorption efficiency is ``x**1.8 / (1 + x**1.8)`` in the
    size parameter ``x = 2 pi a / lambda``.
    """
    count = n[0]
    grid = np.ctypeslib.as_array(wavelength, shape=(count,))
    out = np.ctypeslib.as_array(kappa, shape=(count,))
    size = np.geomspace(_SMALLEST, largest[0], _NODES)
    for i in range(count):  # the loop a Fortran routine would have
        x = (2.0 * np.pi * size / grid[i]) ** _INDEX
        area = np.trapezoid(x / (1.0 + x) * size**-1.5, size)
        volume = np.trapezoid(size**-0.5, size)
        out[i] = 0.75 / _DENSITY * area / volume * 1.0e4  # 1 / micron to 1 / cm


def grain_opacity(wavelength: np.ndarray, log_size: float) -> np.ndarray:
    """:func:`kappa_` with ampere's calling convention: the wrapper a user writes.

    ``fn(grid, **values)``: float64 micron in, a Python float per scalar
    parameter by keyword, a float64 array of the grid's shape out.
    """
    grid = np.ascontiguousarray(wavelength, dtype=np.float64)
    kappa = np.empty(grid.size, dtype=np.float64)
    kappa_(
        ctypes.pointer(ctypes.c_int(grid.size)),
        grid.ctypes.data_as(_DOUBLE),
        ctypes.pointer(ctypes.c_double(10.0**log_size)),
        kappa.ctypes.data_as(_DOUBLE),
    )
    return kappa
