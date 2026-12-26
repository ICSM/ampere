ampere.backends.jax
===================

Rung 2 of the capability ladder, beside torch: numpyro distributions,
equinox pytrees, gradients, ``jit``, and a per-instance device.

Requires the ``jax`` extra (:doc:`install`)::

    pip install ampere-astro[jax]

**float64 is a policy here, and you must turn it on yourself.** jax's
``jax_enable_x64`` is process-global state addressed to the application
author rather than to a library, so ampere never flips it for you; every
model, instrument step, kernel, solver and lowered parameter set in this
package raises at construction if the flag is off. Call
:func:`~ampere.backends.jax.configure_x64` before any jax work.

A model of your own runs here through
:class:`~ampere.backends.jax.PortableModel`, the twin base of
:class:`ampere.core.PortableModel`, whose ``_flux`` is written against
:class:`~ampere.backends.jax.JaxOps` (the jax :class:`~ampere.core.ArrayOps`);
see :doc:`notebooks/portable_model`.
A routine that cannot be written that way (compiled code, say) is wrapped in
:class:`~ampere.backends.jax.ForeignModel`; see :doc:`advanced`.

.. note::

   This page is built in an environment that does not have jax installed,
   with ``jax``, ``numpyro`` and ``equinox`` mocked (see
   ``docs/source/conf.py``). The signatures and the prose are the real ones;
   runtime-computed defaults are not. Build with ``pixi run -e jax docs`` to
   render the page against the real library.

.. automodule:: ampere.backends.jax
   :members:
   :imported-members:
   :undoc-members:
   :show-inheritance:
   :exclude-members: LoweringFallbackWarning, Product, Sum, WarpedKernel

``LoweringFallbackWarning`` is re-exported here for the import path a jax user
reaches for, but it is one shared class across the backends and is documented
once, as :class:`ampere.core.LoweringFallbackWarning`. ``Product``, ``Sum``
and ``WarpedKernel`` are the same story, one level down: they are
``ampere.core.kernels``' own composite/wrapping kernels, re-exported here for
the import path, and documented once as :class:`ampere.core.kernels.Product`,
:class:`ampere.core.kernels.Sum` and :class:`ampere.core.kernels.WarpedKernel`.

Constants
---------

Re-exported from ``ampere.backends.jax``; shown under the modules that define
them. ``PRECISIONS`` is rendered from mocked ``jax`` objects here, so its
displayed value is a placeholder — see the note above.

.. autodata:: ampere.backends.jax.models.COORDINATE_UNIT
.. autodata:: ampere.backends.jax.models.FLUX_UNIT
.. autodata:: ampere.backends.jax.gp.PRECISIONS

.. automodule:: ampere.backends.jax.sharding
   :members:
   :undoc-members:
   :show-inheritance:
