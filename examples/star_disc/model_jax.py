""":class:`~examples.star_disc.star_disc.StarDisc` in ``jax``: the mirror of :mod:`.model_torch`.

Float64 is required: the constructor calls
:func:`ampere.backends.jax.require_x64`, and
:func:`examples.phoenix_star.phoenix_star.backend_module` configures it before
any jax work.
"""

from __future__ import annotations

from typing import Any, ClassVar

from ampere.backends.jax import BACKEND, require_x64
from ampere.core import ArrayOps
from examples.phoenix_star.emulator_jax import JAX_OPS

from . import star_disc as _reference

__all__ = ["StarDisc"]


class StarDisc(_reference.StarDisc):
    """:class:`examples.star_disc.star_disc.StarDisc` on jax."""

    OPS: ClassVar[ArrayOps] = JAX_OPS
    DIFFERENTIABLE: ClassVar[bool] = True
    BATCHABLE: ClassVar[bool] = False
    DEVICE: ClassVar[str] = "cpu"
    BACKEND: ClassVar[str] = BACKEND

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        require_x64(f"a jax {type(self).__name__}")
        super().__init__(*args, **kwargs)
