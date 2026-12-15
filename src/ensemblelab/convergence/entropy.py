"""Deprecated: import from :mod:`ensemblelab.analysis.ensemble_entropy` instead.

This module only re-exports the analysis implementation so existing
``ensemblelab.convergence.entropy`` imports keep working. It is deprecated and
will be removed in 0.4.0.
"""

from ensemblelab.analysis.ensemble_entropy import analyze_entropy

__all__ = ["analyze_entropy"]
