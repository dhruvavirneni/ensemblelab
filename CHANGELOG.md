# Changelog

All notable changes to EnsembleLab are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[semantic versioning](https://semver.org/).

## [Unreleased]

### Added

- **Convergence study engine:** `ensemblelab.convergence.sampling`, moved out of
  the pilot notebook: `load_or_build_pool`, `conformer_table` (pluggable
  per-conformer descriptors), `subset_metrics`, and `subsample_study`. Former
  notebook globals (temperature, energy window, seed, sample sizes, draws,
  RMSD deduplication cutoff) are explicit arguments with the same defaults.
  It is bit-identical to the notebook functions it replaces. Requires pandas.
  A slow regression test reproduces the committed
  `experiments/data/results/convergence_study.csv`.
- Per-conformer geometry functions `radius_of_gyration`, `asphericity`,
  `eccentricity`, and `max_distance` in `ensemblelab.analysis.geometry`.
- `study` extra (`pip install -e ".[study]"`) for pandas; pandas is also in
  `dev`, so the engine tests run in CI. CI skips `slow`-marked tests
  (`pytest -m "not slow"`); run them locally with `pytest -m slow`.
- `GENERATION_RANDOM_SEED` in `ensemblelab.generators` (the ETKDG seed, 42,
  previously a literal; behaviour unchanged).

### Fixed

- **Cached pool precision:** RDKit's default pickle stores conformer
  coordinates as float32, so cached pools had RDKit coordinates up to about
  2e-7 Å away from their float64 ASE positions. `load_or_build_pool` now
  restores RDKit coordinates from ASE after unpickling.
  `experiments/data/results/convergence_study.csv` was regenerated from the
  committed pools: 122 n-octanol asphericity/eccentricity values changed by
  at most 6e-9 (see `docs/RESEARCH_LOG.md`, Entry 5).

### Changed

- **Package layout:** every conformer/ensemble metric now lives in
  `ensemblelab.analysis` (`analysis.geometry.analyze_geometry`,
  `analysis.ensemble_entropy.analyze_entropy`, `analysis.torsions.analyze_torsions`,
  alongside `analysis.energies` and `analysis.populations`).
  `ensemblelab.convergence` holds only sampling-convergence machinery. Results
  are unchanged.
- **Radius of gyration on invalid coordinates:** the new per-conformer
  `analysis.geometry.radius_of_gyration` raises `ValueError` where
  `analyze_geometry` reports the conformer as invalid (`None`). Previously the
  study notebook took that `None` (NaN), and pandas' weighted sums silently
  skipped it; the engine now fails loudly instead. Results on valid pools are
  unchanged.
- **Pool cache key:** `load_or_build_pool` cache files are now named
  `{name}_{pool_size}_{methods}_{smiles_hash}_seed{seed}.pkl` (see
  `pool_cache_path`), and a cached pool whose recorded SMILES does not match
  raises `ValueError`. The three committed pools in
  `experiments/data/processed/convergence/` were renamed to the new key
  (their recorded seed, 42, and canonical SMILES were checked); older cache
  files with the previous names are no longer found and would be rebuilt.

### Deprecated

- `ensemblelab.convergence.energies`, `.populations`, `.entropy`, `.geometry`,
  and `.torsions` are re-exports of the `analysis` functions and will be
  removed in 0.4.0.

### Removed

- The empty `ensemblelab.convergence.properties` module and the unused
  `ensemblelab.analysis.descriptors` stub.

## [0.2.0] - 2026-11-24

### Added

- **Ions:** `Ensemble.charge` and `Ensemble.multiplicity`, computed from the
  RDKit molecule. Charged SMILES (e.g. `CC(=O)[O-]`, `CCC[NH3+]`) are recorded
  in generation metadata and history, shown by `Ensemble.show()`, and used as
  the default charge/multiplicity by GFN2-xTB and ORCA. Every optimizer history
  entry, including MMFF/UFF, now records `charge`.

### Changed

- `generate()` raises `ValueError` for multi-fragment SMILES (salts, metal
  adducts such as `CC(=O)O.[Na+]`), whose ETKDG conformers place fragments at
  arbitrary distances.

[0.2.0]: https://github.com/dhruvavirneni/ensemblelab/releases/tag/v0.2.0

## [0.1.0] - 2026-11-17

First tagged release. The API is still pre-1.0 and may change.

### Added

- **Data model:** `Conformer` and `Ensemble` objects that hold an RDKit `Mol`
  alongside per-conformer ASE `Atoms`, energies in kcal/mol, optimization
  method and convergence status, and a provenance history. Optimizers and
  filters return a new `Ensemble` with RDKit and ASE coordinates kept in sync
  (`sync_rdkit_from_atoms`, `sync_atoms_from_rdkit` for manual edits).
- **Generation:** `generate()` embeds conformers from SMILES with RDKit ETKDGv3
  (fixed seed); `setup()` runs generation, optimization, and filtering in one call.
- **Optimization:** `MMFFOptimizer`, `UFFOptimizer`, `GFN2xTBOptimizer` (optional
  `tblite` backend, with implicit solvent), `ORCAOptimizer` (external ORCA
  executable), and `HierarchicalOptimizer` for multi-stage workflows, plus the
  functional `optimize()` / `hierarchical_optimize()` helpers. Optional backends
  are imported only when used.
- **Filtering:** `EnergyFilter`, `PopulationFilter` (Boltzmann population),
  `RMSDFilter` (optional heavy-atom selection, keeps the lowest-energy
  representative, records duplicate mapping), and `CompositeFilter`.
- **Analysis:** pairwise `rmsd`, `rmsd_matrix`, and `rmsd_heatmap`; RMSD basin
  clustering with basin entropy and `plot_basin_analysis`; heavy-atom torsion
  detection and torsion angles.
- **Convergence metrics** (computable on any subset of an ensemble's conformers):
  energies and relative energies, Boltzmann populations and effective ensemble
  size, conformer- and cluster-level entropy, radius of gyration and SASA, and
  torsional statistics (circular statistics and discrete state bins).
- **Display:** `Ensemble.show()` and `Conformer.show()` text summaries, conformer
  and metadata tables, and an initial (untested) 3D `view()` helper.
- **Packaging:** optional extras `xtb`, `plot`, `notebooks`, `dev`, and `orca`;
  a conda `environment.yml`; pytest suite and GitHub Actions CI.
- **Convergence study:** subsampling experiment (n-octanol, MMFF) with figures and writeup in experiments/sampling_convergence/docs/convergence_results.md

### Not yet included

- Conformer property metrics (dipole moments, intramolecular hydrogen bonds).
- Descriptors and utility modules (in progress).

[0.1.0]: https://github.com/dhruvavirneni/ensemblelab/releases/tag/v0.1.0
