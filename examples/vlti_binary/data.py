"""The two stars: their files, the published answer, and the paper's conventions.

**Conventions**, read in the paper (Gallenne et al. 2019, arXiv:1910.03393,
§2 and Table 1). ``(Delta alpha, Delta delta)`` is the "relative astrometric
position of the secondary component", in mas: the secondary's offset from the
primary, positive to the east and to the north. The paper never says "positive
east" in a sentence; it follows from the error ellipse's position angle, "measured
from north through east", which its equations pair with ``Delta alpha`` through the
sine, and the closure phases confirm it. The flux ratio ``f`` is the secondary's
flux over the primary's, in per cent. The offsets were fitted by CANDID to the
squared visibilities and the closure phases together, with the two stars'
limb-darkened diameters held fixed; the errors come from bootstrapping, with 0.35 per cent
"quadratically added" for PIONIER's wavelength calibration. **The printed axes
cannot all contain that term**: 0.35 per cent of the separation is 0.0048 mas for KW
Hya, whose printed axes are 0.008 and 0.003, and 0.016 mas for NN Del, whose axes are
0.008 and 0.017. One axis of each is too small, which is one reason the comparison
here uses a tolerance in mas and not a number of the paper's sigmas.

:class:`~ampere.backends.reference.Binary` uses the same conventions: its
position angle is east of north, from the component it calls the primary to the
other, and its ``flux_ratio`` is the second over the first.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any

import numpy as np

from ampere.interferometry import read_oifits

__all__ = ["DATA", "STARS", "TOLERANCE", "Star", "read"]

DATA = Path(__file__).resolve().parents[2] / "tests" / "data"

#: How far, in mas, a fitted offset may lie from the published one. Ruled by the
#: project's owner on 2026-12-30, before any fit, for both stars.
TOLERANCE = 0.02


@dataclasses.dataclass(frozen=True)
class Star:
    """One binary on one night: the files and Gallenne et al.'s Table 1 row."""

    name: str
    files: tuple[str, ...]
    #: Heliocentric Julian date of the published epoch.
    hjd: float
    #: The secondary's offset east and north of the primary, mas.
    east: float
    north: float
    #: Secondary flux over primary flux, and its uncertainty.
    flux_ratio: float
    flux_ratio_error: float
    #: The limb-darkened diameters the paper holds fixed, mas: primary, secondary. Used
    #: here as uniform discs' (``study.equivalent_width``).
    diameters: tuple[float, float]

    @property
    def separation(self) -> float:
        return float(np.hypot(self.east, self.north))

    @property
    def position_angle(self) -> float:
        """Radians east of north."""
        return float(np.arctan2(self.east, self.north))


STARS: dict[str, Star] = {
    "KW Hya": Star(
        name="KW Hya",
        files=("pionier_kw_hya_1.fits", "pionier_kw_hya_2.fits"),
        hjd=2457482.575,
        east=1.332,
        north=0.365,
        flux_ratio=0.460,
        flux_ratio_error=0.002,
        diameters=(0.228, 0.159),
    ),
    "NN Del": Star(
        name="NN Del",
        files=("pionier_nn_del_1.fits", "pionier_nn_del_2.fits"),
        hjd=2458016.615,
        east=0.113,
        north=4.637,
        flux_ratio=0.590,
        flux_ratio_error=0.004,
        diameters=(0.115, 0.084),
    ),
}


def read(star: Star) -> dict[str, Any]:
    """The star's containers by dataset label: ``vis2_1``, ``t3_1``, ``vis2_2``, ``t3_2``."""
    observed: dict[str, Any] = {}
    for number, name in enumerate(star.files, start=1):
        contents = read_oifits(DATA / name)
        observed[f"vis2_{number}"] = contents.squared_visibilities
        observed[f"t3_{number}"] = contents.closure_phases
    return observed
