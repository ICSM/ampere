"""Optically thin dust whose opacity comes from someone else's routine."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

import astropy.constants as const
import astropy.units as u
import scipy.stats as st

from ampere.core import Parameter, PortableModel

from .opacity import grain_opacity

__all__ = ["OpacityDust"]

_TWO_H_OVER_C2 = float((2.0 * const.h / const.c**2).to_value(u.J * u.s**3 / u.m**2)) / 1.0e-26
_H_OVER_K = float((const.h / const.k_B).to_value(u.s * u.K))
_C = float(const.c.to_value(u.micron * u.Hz))
_EARTH_AT_A_PARSEC = float((const.M_earth / const.pc**2).to_value(u.g / u.cm**2))


class OpacityDust(PortableModel):
    """``F_nu = M kappa(lambda; a_max) B_nu(T) / d**2``, in Jy.

    ``temperature`` (K) and ``log_mass`` (Earth masses) enter through this
    class's own arithmetic, which each backend differentiates itself.
    ``log_size`` (the largest grain, micron) enters only through the foreign
    opacity routine, so its derivative is the one that needs a declaration:
    by default forward differences with a step of 1e-4 dex, one extra call of
    the routine per gradient. ``jacobian=None`` declares that there is none, and a
    callable supplies it (:mod:`.surrogate` fits one).
    """

    def __init__(
        self,
        wavelength: Any,
        *,
        distance: float = 20.0,
        channels: str | Sequence[str] = "sed",
        jacobian: Any = "finite-difference",
        approximate_jacobian: bool = False,
    ) -> None:
        super().__init__(wavelength, channels=channels)
        self.register_buffer("distance", distance, unit=u.pc)
        self.register_parameter(Parameter("temperature", st.uniform(20.0, 130.0), unit=u.K))
        self.register_parameter(Parameter("log_mass", st.uniform(-4.0, 4.0)))
        self.register_parameter(Parameter("log_size", st.uniform(0.0, 4.0)))
        self.opacity = self.FOREIGN(
            grain_opacity,
            ["log_size"],
            jacobian=jacobian,
            step=1e-4 if isinstance(jacobian, str) else None,
            approximate_jacobian=approximate_jacobian,
            version="kappa-1.0",  # the library's, which the wrapper's source cannot show
        )
        # A model is differentiable when every piece of it is.
        self.DIFFERENTIABLE = self.opacity.DIFFERENTIABLE

    def _flux(self, grid: Any, context: Mapping[str, Any]) -> Any:
        frequency = _C / grid
        planck = (
            _TWO_H_OVER_C2
            * frequency**3
            / (self.ops.exp(_H_OVER_K * frequency / context["temperature"]) - 1.0)
        )
        mass = self.ops.exp(math.log(10.0) * context["log_mass"])
        column = _EARTH_AT_A_PARSEC * mass / context["distance"] ** 2
        return column * self.opacity(grid, context) * planck
