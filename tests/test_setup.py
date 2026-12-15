"""setup() with its default filters (regression: it used to raise TypeError)."""

import pytest

from ensemblelab import MMFFOptimizer
from ensemblelab.generators import setup


def test_setup_without_filters_or_target_returns_all_optimized_conformers():
    ensemble = setup("CCCO", 5, optimizers=[MMFFOptimizer()])

    assert len(ensemble.conformers) == 5
    assert all(conformer.energy is not None for conformer in ensemble.conformers)
    assert [entry["process"] for entry in ensemble.metadata["history"]] == [
        "generation",
        "optimization",
    ]


def test_setup_target_conformers_keeps_lowest_energies():
    full = setup("CCCCO", 8, optimizers=[MMFFOptimizer()])
    ensemble = setup("CCCCO", 8, optimizers=[MMFFOptimizer()], target_conformers=3)

    lowest = sorted(conformer.energy for conformer in full.conformers)[:3]
    assert len(ensemble.conformers) == 3
    assert sorted(conformer.energy for conformer in ensemble.conformers) == lowest
    assert ensemble.metadata["history"][-1]["top_n"] == 3


def test_setup_with_all_defaults_runs():
    pytest.importorskip("tblite")

    ensemble = setup("CCO", 3, target_conformers=2)

    assert len(ensemble.conformers) == 2
