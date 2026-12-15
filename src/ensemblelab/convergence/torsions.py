"""Deprecated: import from :mod:`ensemblelab.analysis.torsions` instead.

This module only re-exports the analysis implementation so existing
``ensemblelab.convergence.torsions`` imports keep working. It is deprecated and
will be removed in 0.5.0.
"""

from ensemblelab.analysis.torsions import analyze_torsions

__all__ = ["analyze_torsions"]
