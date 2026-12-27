"""The jax twin of :class:`.model.OpacityDust`: one line; call
:func:`ampere.backends.jax.configure_x64` before building it."""

from __future__ import annotations

import ampere.backends.jax

from .model import OpacityDust

__all__ = ["JaxOpacityDust"]


class JaxOpacityDust(ampere.backends.jax.PortableModel, OpacityDust):
    """:class:`examples.foreign_opacity.model.OpacityDust` on jax."""
