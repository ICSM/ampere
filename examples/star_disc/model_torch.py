""":class:`~examples.star_disc.star_disc.StarDisc` in ``torch``: the same arithmetic.

Imported only when a torch problem is built (:func:`.star_disc.disc_class`), so
``import examples.star_disc`` never needs torch. Nothing is re-declared: the
parameters, the buffers and the two channels are the reference class's, and the
arithmetic is the very same methods run on
:data:`examples.phoenix_star.emulator_torch.TORCH_OPS`.
"""

from __future__ import annotations

from typing import ClassVar

from ampere.backends.torch import BACKEND
from ampere.core import ArrayOps
from examples.phoenix_star.emulator_torch import TORCH_OPS

from . import star_disc as _reference

__all__ = ["StarDisc"]


class StarDisc(_reference.StarDisc):
    """:class:`examples.star_disc.star_disc.StarDisc` on torch."""

    OPS: ClassVar[ArrayOps] = TORCH_OPS
    DIFFERENTIABLE: ClassVar[bool] = True
    BATCHABLE: ClassVar[bool] = False
    DEVICE: ClassVar[str] = "cpu"
    BACKEND: ClassVar[str] = BACKEND
