"""Tests for the subsampling convergence study engine."""

import pytest

pd = pytest.importorskip("pandas")

from ensemblelab.analysis.geometry import analyze_geometry
from ensemblelab.convergence.sampling import (
	DEFAULT_CONFORMER_DESCRIPTORS,
	conformer_table,
	load_or_build_pool,
	subsample_study,
	subset_metrics,
)
from ensemblelab.generators import generate
from ensemblelab.optimizers import MMFFOptimizer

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
	path = tmp_path / "ethanol_test_3_MMFF.pkl"

	assert path.exists()
	assert len(pool.conformers) == 3
	cached = load_or_build_pool("ethanol test", "CCO", 3, [MMFFOptimizer()], tmp_path)
	assert [c.energy for c in cached.conformers] == [c.energy for c in pool.conformers]

