# Changelog

All notable changes to EnsembleLab are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[semantic versioning](https://semver.org/).

## [Unreleased]

## [0.3.0] - 2026-12-15

### Added

- **Ensemble I/O** (`ensemblelab.io`, with `from_mol`, `read_sdf`,
  `to_dataframe`, and `write_sdf` also exported at the top level; see
  `docs/io.md`):
  - `from_mol` / `Ensemble.from_mol`: build an ensemble from an RDKit Mol that
    already has 3D conformers (e.g. from CREST or OMEGA). Conformer IDs are
    kept and the input Mol is not modified. With `energy_prop`, per-conformer
    energies are read from a conformer property and converted to kcal/mol from
    kcal/mol, kJ/mol, hartree, or eV (`energy_unit`; factors from CODATA 2022
    and exact SI values in `ENERGY_UNITS`). An optional `method=` (e.g.
    `"crest/gfn2"`) is stored as each conformer's `optimization_method`
    (default `"imported"`). Raises `ValueError` for hydrogens without
    coordinates (never added silently; the message suggests
    `Chem.AddHs(mol, addCoords=True)`), multi-fragment input, no 3D
    conformers or any 2D-flagged conformer, a conformer missing the energy
    property or holding a non-numeric value, an unsupported unit, or a
    `smiles=` that does not match the molecule.
  - `to_dataframe` / `Ensemble.to_dataframe`: one row per conformer with
    `conformer_id`, `energy`, `relative_energy`, Boltzmann `population` (at
    `temperature`), `optimization_method`, and `optimization_converged`, plus
    optional per-conformer descriptor columns (`(molecule, conformer) -> float`
    callables). Missing energies give NaN energies and populations. Requires
    pandas, imported only when called.
  - `read_sdf` / `write_sdf`: read a multi-record SDF of one molecule's
    conformers into an ensemble (every record must match the first in atoms,
    charges, and connectivity; unreadable or mismatched records raise
    `ValueError` with their index), and write one record per conformer from
    the ASE coordinates with `conformer_id`, `energy_kcal_mol`,
    `relative_energy_kcal_mol`, `population`, and `optimization_method`
    properties (omitted when there is no value). SDF stores four decimal
    places, so coordinates round-trip to about 1e-4 Å; energies and conformer
    IDs round-trip exactly.
  - Imported ensembles record a `process: "import"` history entry (source,
    source path or method, conformer count, energy property, original energy
    unit) and the same metadata keys as `generate()`; `show(history=True)`
    displays the new fields.
- **PyPI release workflow** (`.github/workflows/release.yml`, steps in
  `RELEASING.md`): pushing a `v*` tag checks that the tag matches the version
  in `pyproject.toml`, builds the sdist and wheel, checks them with
  `twine check --strict`, smoke-tests the wheel in a clean virtual
  environment, and uploads to TestPyPI. The same files then go to PyPI after a
  required reviewer approves the `pypi` environment. Uploads use Trusted
  Publishing (OIDC), so no API tokens are stored. A manual run uploads to
  TestPyPI only, and pull requests that touch packaging build and check
  without uploading.
- **Convergence study engine:** `ensemblelab.convergence.sampling`, moved out of
  the pilot notebook: `load_or_build_pool`, `conformer_table` (pluggable
  per-conformer descriptors), `subset_metrics`, and `subsample_study`. Former
  notebook globals (temperature, energy window, seed, sample sizes, draws,
  RMSD deduplication cutoff) are explicit arguments with the same defaults.
  It is bit-identical to the notebook functions it replaces. Requires pandas.
  A slow regression test reproduces the committed
  `experiments/sampling_convergence/results/convergence_study.csv`.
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
  `experiments/sampling_convergence/results/convergence_study.csv` was
  regenerated from the committed pools: 122 n-octanol asphericity/eccentricity values changed by
  at most 6e-9 (see `docs/RESEARCH_LOG.md`, Entry 5).
- **`setup()` default filter:** any `setup()` call without `filters=` raised
  `TypeError`, because the default filter was built as
  `PopulationFilter(target_conformers=...)`, an argument `PopulationFilter`
  does not take. Without `filters=`, `target_conformers` now keeps the N
  lowest-energy conformers (`EnergyFilter(top_n=N)`); with neither, the
  optimized ensemble is returned unfiltered. `tests/test_setup.py` covers the
  defaults.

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
  raises `ValueError`. The three committed pools (now in
  `experiments/sampling_convergence/convergence/`) were renamed to the new key
  (their recorded seed, 42, and canonical SMILES were checked); older cache
  files with the previous names are no longer found and would be rebuilt.
- `convergence.sampling.conformer_table` builds on `to_dataframe`. Results
  are unchanged; the convergence regression test still passes. Because of
  this, a finite energy that is not in kcal/mol now raises `ValueError`, and
  descriptor names may not repeat a `to_dataframe` column.

### Deprecated

- `ensemblelab.convergence.energies`, `.populations`, `.entropy`, `.geometry`,
  and `.torsions` are re-exports of the `analysis` functions and will be
  removed in 0.5.0.

### Removed

- The empty `ensemblelab.convergence.properties` module and the unused
  `ensemblelab.analysis.descriptors` stub.

[0.3.0]: https://github.com/dhruvavirneni/ensemblelab/releases/tag/v0.3.0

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
