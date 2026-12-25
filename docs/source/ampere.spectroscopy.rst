ampere.spectroscopy
===================

The observable's front door: the spectral and photometric kinds and their
families, the reference backend's instrument steps, and the JWST and CASSIS
readers, in one import. :ref:`photometry-spectra-jwst` and
:ref:`photometry-spectra-cassis` in :doc:`photometry_spectra` are the guides. ``read_cassis`` masks on ``status``,
``flag2`` and ``flag3`` by default; ``flag1``, a caution on a corrected sample, is
kept unless asked for.

.. automodule:: ampere.spectroscopy
   :no-members:

The readers
-----------

.. automodule:: ampere.spectroscopy.jwst
   :members:

.. automodule:: ampere.spectroscopy.cassis
   :members:
