"""The deprecated ``ensemblelab.convergence`` metric modules still re-export analysis."""

import importlib

import pytest

from ensemblelab.analysis.energies import analyze_energies
from ensemblelab.analysis.ensemble_entropy import analyze_entropy
from ensemblelab.analysis.geometry import analyze_geometry
from ensemblelab.analysis.populations import analyze_populations
from ensemblelab.analysis.torsions import analyze_torsions


@pytest.mark.parametrize(
	("module", "name", "implementation"),
	[
		("energies", "analyze_energies", analyze_energies),
		("populations", "analyze_populations", analyze_populations),
		("entropy", "analyze_entropy", analyze_entropy),
		("geometry", "analyze_geometry", analyze_geometry),
		("torsions", "analyze_torsions", analyze_torsions),
	],
)
def test_deprecated_convergence_module_reexports_analysis(module, name, implementation):
	shim = importlib.import_module(f"ensemblelab.convergence.{module}")

	assert getattr(shim, name) is implementation
	assert shim.__all__ == [name]
	assert "deprecated" in shim.__doc__.lower()
	assert "0.5.0" in shim.__doc__


def test_convergence_package_import_does_not_require_sampling_dependencies():
	package = importlib.import_module("ensemblelab.convergence")

	assert "sampling" in package.__doc__
