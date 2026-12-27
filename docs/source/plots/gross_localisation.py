"""The gross case's GP localisation: the same power law with the permissive kernel prior.

Reproduces ``gp_localisation`` + ``plot_gp_localisation`` on the
``gp-wide/optimiser`` fit of ``docs/design/walkthroughs/persona_b2.py`` (the
memo ran ``gp-wide/prior`` through the plot), at the docs budget
(``_irs.DOC_WALKERS`` x ``_irs.DOC_STEPS``), with ``gp_localisation`` over draws
thinned by ``_irs.THIN``. A chain that short has not converged; the conditioned
mean it draws (negative below 10 um, a small rise near 12 um, a peak near
20 um) agrees in shape with the converged run of ``_gross_converged.py``, which
is where the page's numbers come from.
"""

# ruff: noqa: E402

import sys

sys.path[:0] = [".", "docs/source/plots"]
import _irs

from ampere.results import plot_gp_localisation

localisation, _tree, _problem = _irs.gp_wide()
plot_gp_localisation(localisation)
