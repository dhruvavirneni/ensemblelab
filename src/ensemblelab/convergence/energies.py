"""Deprecated: import from :mod:`ensemblelab.analysis.energies` instead.

This module only re-exports the analysis implementation so existing
``ensemblelab.convergence.energies`` imports keep working. It is deprecated and
will be removed in 0.4.0.
"""

from ensemblelab.analysis.energies import analyze_energies

__all__ = ["analyze_energies"]
