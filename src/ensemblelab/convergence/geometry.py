"""Deprecated: import from :mod:`ensemblelab.analysis.geometry` instead.

This module only re-exports the analysis implementation so existing
``ensemblelab.convergence.geometry`` imports keep working. It is deprecated and
will be removed in 0.4.0.
"""

from ensemblelab.analysis.geometry import analyze_geometry

__all__ = ["analyze_geometry"]
