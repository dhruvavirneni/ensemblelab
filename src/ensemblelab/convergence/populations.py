"""Deprecated: import from :mod:`ensemblelab.analysis.populations` instead.

This module only re-exports the analysis implementation so existing
``ensemblelab.convergence.populations`` imports keep working. It is deprecated and
will be removed in 0.4.0.
"""

from ensemblelab.analysis.populations import analyze_populations

__all__ = ["analyze_populations"]
