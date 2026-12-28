"""Settings the accelerator rows need before jax is first imported.

The solver-table rows run each measurement in a process of its own while this one
is alive. jax's default is to claim three quarters of the device's memory at its
first use, which would leave those processes the rest.
"""

from __future__ import annotations

import os

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
