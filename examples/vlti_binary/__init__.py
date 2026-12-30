"""Two real binaries from the VLTI, fitted from their OIFITS files (W8.36).

KW Hya and NN Del are eclipsing binaries that PIONIER, the four-telescope
H-band combiner of the VLTI, resolved into two stars. Gallenne et al. (2019,
A&A 632, A31; arXiv:1910.03393) published the companion's offset and flux ratio
for each night. The calibrated files of one night per star are public in the ESO
archive and vendored in ``tests/data``, so this package asks the question a
synthetic study cannot: does ampere, given a file that somebody else's pipeline
wrote, find the companion where somebody else's software found it?

* :mod:`.data` reads the four files with
  :func:`~ampere.interferometry.read_oifits` and holds the published numbers;
* :mod:`.study` composes one :class:`~ampere.backends.reference.Binary` with a
  star's four datasets, on any backend, under any of three noise models, finds
  the companion on a grid, samples, and compares;
* ``python -m examples.vlti_binary`` prints the comparison.

The tolerance (0.02 mas on the offset) was fixed before anything was fitted.
"""
