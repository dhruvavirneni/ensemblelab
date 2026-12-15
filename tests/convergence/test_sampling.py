"""Tests for the subsampling convergence study engine."""

import pickle
from pathlib import Path

import numpy as np
import pytest

pd = pytest.importorskip("pandas")

from ensemblelab.analysis.geometry import analyze_geometry, asphericity, eccentricity
from ensemblelab.convergence.sampling import (
	DEFAULT_CONFORMER_DESCRIPTORS,
	conformer_table,
	load_or_build_pool,
	pool_cache_path,
	subsample_study,
	subset_metrics,
)
from ensemblelab.generators import generate
from ensemblelab.optimizers import MMFFOptimizer

EXPERIMENTS = Path(__file__).resolve().parents[2] / "experiments"
STUDY_DIR = EXPERIMENTS / "sampling_convergence"
CACHE_DIR = STUDY_DIR / "convergence"
REFERENCE_CSV = STUDY_DIR / "results" / "convergence_study.csv"
# Molecules in the order the notebook runs them (RUN) to produce the reference CSV.
STUDY_MOLECULES = {
	"n-octanol": "CCCCCCCCO",
	"benzoic acid": "OC(=O)c1ccccc1",
	"decanol": "CCCCCCCCCCO",
}
STUDY_SETTINGS = {
	"sample_sizes": [5, 10, 25, 50, 100, 250, 500],
	"n_draws": 10,
	"seed": 0,
	"temperature": 298.15,
	"window": 3.0,
	"dedup_cutoff": 0.5,
}
METRICS = [
	"radius_of_gyration",
	"asphericity",
	"eccentricity",
	"max_distance",
	"lowest_energy_rel",
	"top_population",
	"n_effective",
	"n_within_3kcal",
]


@pytest.fixture(scope="module")
def butane_pool():
	return MMFFOptimizer().optimize(generate("CCCC", n_confs=8))


def test_conformer_table_default_columns_and_values(butane_pool):
	table = conformer_table(butane_pool)

	assert list(table.columns) == ["energy", *DEFAULT_CONFORMER_DESCRIPTORS]
	assert list(table.index) == [conformer.id for conformer in butane_pool.conformers]
	assert table["energy"].tolist() == [c.energy for c in butane_pool.conformers]
	geometry_rows = analyze_geometry(butane_pool)["conformers"]
	assert table["radius_of_gyration"].tolist() == [
		row["radius_of_gyration_A"] for row in geometry_rows
	]


def test_conformer_table_accepts_custom_descriptors(butane_pool):
	table = conformer_table(
		butane_pool,
		{"n_atoms": lambda molecule, conformer: float(len(conformer.atoms))},
	)

	assert list(table.columns) == ["energy", "n_atoms"]
	assert (table["n_atoms"] == butane_pool.molecule.GetNumAtoms()).all()


@pytest.mark.parametrize("name", ["energy", "id"])
def test_conformer_table_rejects_reserved_names(butane_pool, name):
	with pytest.raises(ValueError, match="reserved"):
		conformer_table(butane_pool, {name: lambda molecule, conformer: 0.0})


def test_subset_metrics_keys_and_full_pool_values(butane_pool):
	table = conformer_table(butane_pool)
	ids = [conformer.id for conformer in butane_pool.conformers]
	e_ref = table["energy"].min()

	metrics = subset_metrics(butane_pool, table, ids, e_ref)

	assert list(metrics) == METRICS
	assert metrics["lowest_energy_rel"] == 0.0
	assert 0.0 < metrics["top_population"] <= 1.0
	assert 1.0 <= metrics["n_effective"] <= len(ids)
	assert 1 <= metrics["n_within_3kcal"] <= len(ids)
	assert isinstance(metrics["n_within_3kcal"], int)


def test_subset_metrics_rejects_unknown_ids(butane_pool):
	table = conformer_table(butane_pool)
	with pytest.raises(ValueError, match="not in pool"):
		subset_metrics(butane_pool, table, [10_000], 0.0)


def test_subsample_study_shape_and_reproducibility(butane_pool):
	table = conformer_table(butane_pool)
	n_pool = len(butane_pool.conformers)

	result = subsample_study("butane", butane_pool, table, sample_sizes=[2, 4, 100], n_draws=3, seed=7)
	again = subsample_study("butane", butane_pool, table, sample_sizes=[2, 4, 100], n_draws=3, seed=7)

	assert list(result.columns) == ["molecule", "N", "draw", "metric", "value"]
	assert set(result["molecule"]) == {"butane"}
	# Sizes >= pool size are replaced by one draw on the full pool.
	assert sorted(set(result["N"])) == [2, 4, n_pool]
	draws = result.groupby("N")["draw"].nunique().to_dict()
	assert draws == {2: 3, 4: 3, n_pool: 1}
	assert len(result) == (3 + 3 + 1) * len(METRICS)
	pd.testing.assert_frame_equal(result, again)


def test_load_or_build_pool_builds_then_reuses_cache(tmp_path):
	pool = load_or_build_pool("ethanol test", "CCO", 3, [MMFFOptimizer()], tmp_path)
	path = pool_cache_path("ethanol test", "OCC", 3, [MMFFOptimizer()], tmp_path)

	assert path.exists()
	assert path.name.startswith("ethanol_test_3_MMFF_")
	assert path.name.endswith("_seed42.pkl")
	assert len(pool.conformers) == 3
	cached = load_or_build_pool("ethanol test", "CCO", 3, [MMFFOptimizer()], tmp_path)
	assert [c.energy for c in cached.conformers] == [c.energy for c in pool.conformers]


def test_cached_pool_rdkit_coordinates_equal_ase_positions(tmp_path):
	"""A pickle round-trip followed by load restores float64 RDKit coordinates from ASE.

	RDKit's default pickle stores conformer coordinates as float32; the loaded
	pool must not depend on that, so fresh and cached pools give identical
	RDKit-coordinate descriptors.
	"""
	fresh = load_or_build_pool("butanol", "CCCCO", 4, [MMFFOptimizer()], tmp_path)
	cached = load_or_build_pool("butanol", "CCCCO", 4, [MMFFOptimizer()], tmp_path)

	assert cached is not fresh
	for conformer in cached.conformers:
		rdkit_positions = cached.molecule.GetConformer(conformer.id).GetPositions()
		assert rdkit_positions.dtype == np.float64
		assert np.array_equal(rdkit_positions, conformer.atoms.positions)
	for fresh_conformer, cached_conformer in zip(fresh.conformers, cached.conformers):
		assert np.array_equal(fresh_conformer.atoms.positions, cached_conformer.atoms.positions)
		assert asphericity(fresh.molecule, fresh_conformer) == asphericity(cached.molecule, cached_conformer)
		assert eccentricity(fresh.molecule, fresh_conformer) == eccentricity(cached.molecule, cached_conformer)


def test_cache_key_depends_on_canonical_smiles(tmp_path):
	optimizers = [MMFFOptimizer()]
	ethanol = pool_cache_path("x", "CCO", 3, optimizers, tmp_path)

	assert pool_cache_path("x", "OCC", 3, optimizers, tmp_path) == ethanol
	assert pool_cache_path("x", "CCCO", 3, optimizers, tmp_path) != ethanol
	with pytest.raises(ValueError, match="Could not parse SMILES"):
		pool_cache_path("x", "not a smiles", 3, optimizers, tmp_path)


def test_cached_pool_with_mismatched_smiles_is_rejected(tmp_path):
	pool = load_or_build_pool("x", "CCO", 2, [MMFFOptimizer()], tmp_path)
	pool.metadata["canonical_smiles"] = "CCCO"
	pool_cache_path("x", "CCO", 2, [MMFFOptimizer()], tmp_path).write_bytes(pickle.dumps(pool))

	with pytest.raises(ValueError, match="was built from"):
		load_or_build_pool("x", "CCO", 2, [MMFFOptimizer()], tmp_path)


def test_committed_pool_caches_use_the_current_key():
	# The pools are committed to the repository: a missing file is a broken
	# path or a moved file, not an optional dependency, so fail rather than skip.
	assert CACHE_DIR.is_dir(), f"committed convergence pools not found in {CACHE_DIR}"
	for name, smiles in STUDY_MOLECULES.items():
		assert pool_cache_path(name, smiles, 500, [MMFFOptimizer()], CACHE_DIR).exists()


@pytest.mark.slow
def test_subsample_study_reproduces_committed_results():
	"""The library engine reproduces the committed results row for row (about 8 minutes)."""
	assert REFERENCE_CSV.is_file(), f"committed reference CSV not found: {REFERENCE_CSV}"
	for name, smiles in STUDY_MOLECULES.items():
		path = pool_cache_path(name, smiles, 500, [MMFFOptimizer()], CACHE_DIR)
		assert path.is_file(), f"committed convergence pool not found: {path}"

	frames = []
	for name, smiles in STUDY_MOLECULES.items():
		pool = load_or_build_pool(name, smiles, 500, [MMFFOptimizer()], CACHE_DIR)
		table = conformer_table(pool)
		frames.append(subsample_study(name, pool, table, **STUDY_SETTINGS))
	actual = pd.concat(frames, ignore_index=True)
	expected = pd.read_csv(REFERENCE_CSV, float_precision="round_trip")

	assert list(actual.columns) == list(expected.columns)
	assert len(actual) == len(expected)
	for column in ["molecule", "metric"]:
		assert actual[column].tolist() == expected[column].tolist()
	for column in ["N", "draw"]:
		assert actual[column].astype(int).tolist() == expected[column].astype(int).tolist()
	actual_values = actual["value"].astype(float).to_numpy()
	expected_values = expected["value"].astype(float).to_numpy()
	assert not np.isnan(expected_values).any()
	close = np.isclose(actual_values, expected_values, rtol=1e-10, atol=0.0)
	mismatches = actual.loc[~close].assign(expected=expected_values[~close])
	assert close.all(), f"{(~close).sum()} values differ:\n{mismatches.to_string()}"
