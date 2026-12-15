# Roadmap

## Releases

| Version | Status | Scope |
|---|---|---|
| v0.1.0 | released 2026-11-17 | Data model, generation, MMFF/UFF/xTB/ORCA optimizers, filters, analysis |
| v0.2.0 | released 2026-11-24 | Ion support (charge, multiplicity) |
| v0.3.0 | planned | Ensemble I/O: `from_mol`, `to_dataframe`, `read_sdf`, `write_sdf`. See `docs/prd/v0.3.0-io.md` |
| v0.4.0 | planned | CCS: projection-approximation CCS per conformer and Boltzmann-weighted per ensemble; CCS as a convergence observable |

## Research track

1. CCS convergence study (after v0.4.0)
 - add CCS to the convergence study
 - PFAS pilot against the Baker lab N2 CCS library; MMFF94 vs GFN2-xTB ensembles
 - separate sampling error from method error (MobCal-MPI 2.0 on a subset)
 - preprint (target late spring 2027)

2. ML
 - generate datasets with SMILES and N90 labels per observable for tens to hundreds of molecules
 - baseline: rotatable bonds and a GEOM-style conformer count; models must beat both
