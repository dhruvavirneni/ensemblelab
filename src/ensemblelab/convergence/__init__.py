"""Sampling-convergence machinery for conformational ensembles.

Metrics that describe a conformer or an ensemble (energies, populations,
entropy, geometry, torsions) live in :mod:`ensemblelab.analysis`. This package
holds only the code that is about sample size: drawing subsets of a conformer
pool, evaluating ensemble metrics on each subset, and building
metric-versus-N tables.

- :mod:`ensemblelab.convergence.sampling`: the subsampling study engine
  (requires pandas).

The ``energies``, ``populations``, ``geometry``, ``entropy`` and ``torsions``
submodules are deprecated re-exports of :mod:`ensemblelab.analysis` and will be
removed in 0.5.0. Submodules are not imported here, so importing this package
does not require pandas.
"""
