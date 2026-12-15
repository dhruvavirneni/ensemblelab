"""Subsampling study engine: ensemble metrics versus number of conformers N.

The study starts from one optimized conformer pool, draws random subsets of
increasing size, and recomputes ensemble metrics on every subset. Results are
returned as a long table with one row per (molecule, N, draw, metric).

Workflow::

	pool = load_or_build_pool(name, smiles, pool_size=500,
	                          optimizers=[MMFFOptimizer()], cache_dir=cache)
	table = conformer_table(pool)
	results = subsample_study(name, pool, table)

The largest N is the full pool. It is a reference for apparent convergence
relative to that pool, not ground truth: states missing from the pool are also
missing from every subset.

This module only produces metric-versus-N data. Turning curves into
convergence sizes (criteria, tolerances) is deliberately not done here.

Requires pandas (``pip install "ensemblelab[study]"``).
"""

from __future__ import annotations

import hashlib
import pickle
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

try:
	import pandas as pd
except ImportError as exc:  # pragma: no cover - depends on the environment
	raise ImportError(
		"ensemblelab.convergence.sampling requires pandas. "
		'Install it with `pip install "ensemblelab[study]"` (or `pip install pandas`).'
	) from exc
from rdkit import Chem

from ensemblelab.analysis.geometry import (
	asphericity,
	eccentricity,
	max_distance,
	radius_of_gyration,
)
from ensemblelab.analysis.populations import DEFAULT_TEMPERATURE_K, analyze_populations
from ensemblelab.filters import RMSDFilter
from ensemblelab.generators import (
	GENERATION_RANDOM_SEED,
	Conformer,
	Ensemble,
	generate,
	sync_rdkit_from_atoms,
)
from ensemblelab.io import to_dataframe

ConformerDescriptor = Callable[[Chem.Mol, Conformer], float]
"""A per-conformer observable: ``(molecule, conformer) -> float``."""

DEFAULT_SAMPLE_SIZES: tuple[int, ...] = (5, 10, 25, 50, 100, 250, 500)
DEFAULT_N_DRAWS = 10
DEFAULT_SEED = 0
DEFAULT_ENERGY_WINDOW_KCAL_MOL = 3.0
DEFAULT_DEDUP_CUTOFF_A = 0.5

DEFAULT_CONFORMER_DESCRIPTORS: Mapping[str, ConformerDescriptor] = {
	"radius_of_gyration": radius_of_gyration,
	"asphericity": asphericity,
	"eccentricity": eccentricity,
	"max_distance": max_distance,
}
"""Per-conformer shape descriptors used by the convergence study, in column order.

``radius_of_gyration`` (angstrom) and ``max_distance`` (angstrom) read ASE
coordinates; ``asphericity`` and ``eccentricity`` (dimensionless) read the
RDKit conformer with the same ID. See :mod:`ensemblelab.analysis.geometry`.
"""

_RESERVED_COLUMNS = frozenset({"id", "energy"})


def _canonical_smiles(smiles: str) -> str:
	molecule = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles else None
	if molecule is None:
		raise ValueError(f"Could not parse SMILES: {smiles!r}")
	return Chem.MolToSmiles(molecule, canonical=True)


def pool_cache_path(
	name: str,
	smiles: str,
	pool_size: int,
	optimizers: Sequence[Any],
	cache_dir: str | Path,
) -> Path:
	"""Cache file used by :func:`load_or_build_pool` for these settings.

	``{cache_dir}/{name}_{pool_size}_{methods}_{smiles_hash}_seed{seed}.pkl``:
	spaces in ``name`` become ``_``, ``methods`` joins the optimizers'
	``method`` names with ``_``, ``smiles_hash`` is the first 8 hex digits of
	the SHA-256 of the RDKit canonical SMILES, and ``seed`` is the ETKDG seed
	used by :func:`~ensemblelab.generators.generate`. For example
	``n-octanol_500_MMFF_6c1788a2_seed42.pkl``.
	"""
	tag = "_".join(optimizer.method for optimizer in optimizers)
	digest = hashlib.sha256(_canonical_smiles(smiles).encode("utf-8")).hexdigest()[:8]
	filename = f"{name.replace(' ', '_')}_{pool_size}_{tag}_{digest}_seed{GENERATION_RANDOM_SEED}.pkl"
	return Path(cache_dir) / filename


def load_or_build_pool(
	name: str,
	smiles: str,
	pool_size: int,
	optimizers: Sequence[Any],
	cache_dir: str | Path,
) -> Ensemble:
	"""Return an optimized conformer pool, generating it once and caching it.

	The cache file is :func:`pool_cache_path`, keyed by name, pool size,
	optimizer methods, canonical SMILES (hashed) and generation seed. If the
	file exists it is unpickled; otherwise
	``generate(smiles, n_confs=pool_size)`` is optimized with
	``HierarchicalOptimizer(optimizers)`` and pickled to that path.

	After unpickling, every pool conformer's RDKit coordinates are rewritten
	from its ASE ``Atoms`` with :func:`~ensemblelab.generators.sync_rdkit_from_atoms`.
	ASE positions are the source of truth: RDKit's default pickle format stores
	conformer coordinates as float32, while ASE keeps float64, so without this
	step descriptors that read RDKit coordinates (asphericity, eccentricity)
	would differ slightly (about 1e-8) between a fresh and a cached pool.

	Notes
	-----
	The cache key does not include optimizer settings other than ``method``
	(for example force-field variant or solvent); delete the file to force a
	rebuild after changing them. Unpickling runs arbitrary code, so only load
	cache files you created.

	Raises
	------
	ValueError
		If ``smiles`` cannot be parsed, or a cached pool's recorded canonical
		SMILES does not match ``smiles``.
	"""
	from ensemblelab.optimizers import HierarchicalOptimizer

	path = pool_cache_path(name, smiles, pool_size, optimizers, cache_dir)
	if path.exists():
		pool = pickle.loads(path.read_bytes())
		recorded = pool.metadata.get("canonical_smiles")
		if recorded is not None and _canonical_smiles(recorded) != _canonical_smiles(smiles):
			raise ValueError(
				f"cached pool {path.name} was built from {recorded!r}, not {smiles!r}."
			)
		for conformer in pool.conformers:
			sync_rdkit_from_atoms(pool.molecule, conformer.id, conformer.atoms)
		return pool
	pool = HierarchicalOptimizer(optimizers).optimize(generate(smiles, n_confs=pool_size))
	path.parent.mkdir(parents=True, exist_ok=True)
	path.write_bytes(pickle.dumps(pool))
	return pool


def conformer_table(
	pool: Ensemble,
	descriptors: Mapping[str, ConformerDescriptor] | None = None,
) -> pd.DataFrame:
	"""Per-conformer energy and descriptor values for a whole pool.

	Parameters
	----------
	pool
		Optimized ensemble. Every conformer is evaluated, in pool order.
	descriptors
		Mapping of column name to a callable ``(molecule, conformer) -> float``,
		called as ``descriptor(pool.molecule, conformer)``. Defaults to
		:data:`DEFAULT_CONFORMER_DESCRIPTORS`. New per-conformer observables
		plug in here without changes to the rest of the engine.

	Returns
	-------
	pandas.DataFrame
		Indexed by conformer ``id``, with an ``energy`` column (kcal/mol;
		missing energies become NaN) followed by one column per descriptor, in
		mapping order. Exceptions raised by a descriptor propagate.

	Notes
	-----
	Built from :func:`ensemblelab.io.to_dataframe`, so a finite energy that is
	not in kcal/mol raises ``ValueError``, and descriptor names may not
	collide with its columns (``conformer_id``, ``energy``, ``relative_energy``,
	``population``, ``optimization_method``, ``optimization_converged``) or
	with ``id``.
	"""
	if descriptors is None:
		descriptors = DEFAULT_CONFORMER_DESCRIPTORS
	reserved = _RESERVED_COLUMNS.intersection(descriptors)
	if reserved:
		raise ValueError(f"descriptor names {sorted(reserved)} are reserved.")

	frame = to_dataframe(pool, descriptors=descriptors)
	table = frame.set_index("conformer_id")[["energy", *descriptors]]
	table.index.name = "id"
	return table


def subset_metrics(
	pool: Ensemble,
	table: pd.DataFrame,
	subset_ids: Sequence[int],
	e_ref: float,
	temperature: float = DEFAULT_TEMPERATURE_K,
	window: float = DEFAULT_ENERGY_WINDOW_KCAL_MOL,
	dedup_cutoff: float = DEFAULT_DEDUP_CUTOFF_A,
) -> dict[str, float]:
	"""Ensemble metrics for one subset of a pool.

	Order of operations:

	1. Wrap the subset (in ``subset_ids`` order) as an ``Ensemble`` sharing the
	   pool's molecule.
	2. Deduplicate with ``RMSDFilter(cutoff=dedup_cutoff, heavy_atoms_only=True)``
	   (lowest-energy representative kept).
	3. Compute Boltzmann populations of the deduplicated subset at
	   ``temperature`` with :func:`analyze_populations`, relative to the
	   subset's own minimum energy.
	4. Report population-weighted averages and summary metrics.

	Parameters
	----------
	pool
		Source ensemble; ``subset_ids`` must be IDs of its conformers.
	table
		Output of :func:`conformer_table` for ``pool``. Every column other than
		``energy`` is reported as a population-weighted average.
	subset_ids
		Conformer IDs in the subset.
	e_ref
		Reference energy (kcal/mol), normally the pool minimum.
	temperature
		Kelvin, default 298.15 K.
	window
		Energy window in kcal/mol for the ``n_within_3kcal`` count.
	dedup_cutoff
		Heavy-atom best-fit RMSD cutoff in angstroms for deduplication.

	Returns
	-------
	dict
		One entry per descriptor column (population-weighted average), then
		``lowest_energy_rel`` (lowest energy among deduplicated conformers
		minus ``e_ref``, kcal/mol), ``top_population``, ``n_effective``
		(conformer-level effective ensemble size) and ``n_within_3kcal``
		(deduplicated conformers with relative energy ``<= window``). The
		``n_within_3kcal`` name is kept for compatibility with existing results
		and does not change with ``window``.

	Notes
	-----
	Weighted averages use pandas sums, which skip NaN descriptor values.
	"""
	conformers_by_id = {conformer.id: conformer for conformer in pool.conformers}
	missing = [conformer_id for conformer_id in subset_ids if conformer_id not in conformers_by_id]
	if missing:
		raise ValueError(f"subset_ids not in pool: {missing}")
	subset = [conformers_by_id[conformer_id] for conformer_id in subset_ids]

	sub = replace(pool, conformers=tuple(subset))
	dedup = RMSDFilter(cutoff=dedup_cutoff, heavy_atoms_only=True).apply(sub)
	pops = analyze_populations(dedup, temperature)
	p = pd.Series({r["conformer_id"]: r["population"] for r in pops["conformers"]})
	rel = pd.Series({r["conformer_id"]: r["relative_energy"] for r in pops["conformers"]})
	d = table.loc[p.index]
	out = {m: float((p * d[m]).sum()) for m in table.columns if m != "energy"}
	out["lowest_energy_rel"] = d["energy"].min() - e_ref
	out["top_population"] = pops["summary"]["max_population"]
	out["n_effective"] = pops["summary"]["effective_ensemble_size"]
	out["n_within_3kcal"] = int((rel <= window).sum())
	return out


def subsample_study(
	name: str,
	pool: Ensemble,
	table: pd.DataFrame,
	sample_sizes: Sequence[int] = DEFAULT_SAMPLE_SIZES,
	n_draws: int = DEFAULT_N_DRAWS,
	seed: int = DEFAULT_SEED,
	*,
	temperature: float = DEFAULT_TEMPERATURE_K,
	window: float = DEFAULT_ENERGY_WINDOW_KCAL_MOL,
	dedup_cutoff: float = DEFAULT_DEDUP_CUTOFF_A,
) -> pd.DataFrame:
	"""Compute :func:`subset_metrics` on random subsets of increasing size.

	Sample sizes are the entries of ``sample_sizes`` smaller than the pool,
	followed by the pool size itself, which is always included. Each smaller
	N gets ``n_draws`` subsets; the full pool is evaluated once (draw 0).
	Subsets are drawn without replacement from
	``np.random.default_rng(seed)`` in N order, then sorted by pool position,
	so results are reproducible for a given pool, settings and seed.
	``e_ref`` is the minimum energy in ``table``.

	Returns
	-------
	pandas.DataFrame
		Long table with columns ``molecule``, ``N``, ``draw``, ``metric`` and
		``value``.
	"""
	e_ref = table["energy"].min()
	n_pool = len(pool.conformers)
	sizes = [n for n in sample_sizes if n < n_pool] + [n_pool]
	rng = np.random.default_rng(seed)
	rows = []
	for n in sizes:
		for draw in range(1 if n == n_pool else n_draws):
			idx = np.sort(rng.choice(n_pool, size=n, replace=False))
			subset_ids = [pool.conformers[i].id for i in idx]
			metrics = subset_metrics(
				pool,
				table,
				subset_ids,
				e_ref,
				temperature=temperature,
				window=window,
				dedup_cutoff=dedup_cutoff,
			)
			for metric, value in metrics.items():
				rows.append({"molecule": name, "N": n, "draw": draw, "metric": metric, "value": value})
	return pd.DataFrame(rows)


__all__ = [
	"DEFAULT_CONFORMER_DESCRIPTORS",
	"DEFAULT_DEDUP_CUTOFF_A",
	"DEFAULT_ENERGY_WINDOW_KCAL_MOL",
	"DEFAULT_N_DRAWS",
	"DEFAULT_SAMPLE_SIZES",
	"DEFAULT_SEED",
	"ConformerDescriptor",
	"conformer_table",
	"load_or_build_pool",
	"pool_cache_path",
	"subsample_study",
	"subset_metrics",
]
