"""The torch twin of :class:`.model.OpacityDust`: one line; torch's
:class:`torch.autograd.Function` carries the call to the host."""

from __future__ import annotations

import ampere.backends.torch

from .model import OpacityDust

__all__ = ["TorchOpacityDust"]


class TorchOpacityDust(ampere.backends.torch.PortableModel, OpacityDust):
    """:class:`examples.foreign_opacity.model.OpacityDust` on torch."""
