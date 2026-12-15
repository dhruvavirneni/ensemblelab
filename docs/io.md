# Import and export

`ensemblelab.io` brings existing 3D conformers into an `Ensemble` and gets per-conformer results back out. Use it when conformers come from another tool (CREST, OMEGA, your own pipeline), or when results need to go to pandas or another program. The four functions are also importable from `ensemblelab` directly.

| Function | Direction | Notes |
| --- | --- | --- |
| `from_mol(mol, ...)` / `Ensemble.from_mol(mol, ...)` | RDKit `Mol` → `Ensemble` | one molecule, existing 3D conformers |
| `read_sdf(path, ...)` | SDF file → `Ensemble` | one molecule per file, one record per conformer |
| `to_dataframe(ensemble, ...)` / `ensemble.to_dataframe(...)` | `Ensemble` → pandas `DataFrame` | needs pandas |
| `write_sdf(ensemble, path, ...)` | `Ensemble` → SDF file | one record per conformer |

## Bring your own conformers

```python
from rdkit import Chem
from ensemblelab import Ensemble, read_sdf

# An RDKit molecule with explicit hydrogens and 3D conformers whose
# conformers carry an energy property in hartree:
ens = Ensemble.from_mol(mol, energy_prop="energy", energy_unit="hartree", method="crest/gfn2")

# Or an SDF file with one record per conformer and an SD property per record:
ens = read_sdf("crest_conformers.sdf", energy_prop="energy", energy_unit="hartree")
ens.show(history=True)
```

### Rules for imported molecules

- **3D conformers only.** `mol` needs at least one conformer, and every conformer must be flagged 3D. Otherwise `ValueError("mol has no 3D conformers ...")`. Conformers keep their RDKit conformer IDs.
- **Explicit hydrogens are required.** If any atom has hydrogens without coordinates (implicit Hs, or explicit H counts such as `[nH]` that are not H atoms in the graph), import fails with a `ValueError`. Energies, populations and shape descriptors depend on hydrogen positions, so EnsembleLab never adds them silently. If you accept generated positions, call `Chem.AddHs(mol, addCoords=True)` yourself first; when reading SDF yourself, use `removeHs=False`. Molecules that genuinely have no hydrogens (for example CF4) import normally.
- **One connected molecule.** Multi-fragment input (salts, adducts, complexes) raises `ValueError`, the same rule as `generate()`.
- **The input is never modified.** Import works on `Chem.Mol(mol)`.
- **Coordinates:** each conformer's ASE `Atoms` holds float64 copies of the RDKit coordinates, so the two representations are identical after import.
- **SMILES:** `smiles=` is stored on the ensemble if given and must describe `mol` (compared without stereochemistry); otherwise the canonical heavy-atom SMILES of `mol` is used. Charge and multiplicity are computed from `mol` (`Ensemble.charge`, `Ensemble.multiplicity`).

### Energies and units

`energy_prop` names a conformer property (`Chem.Conformer.GetProp`) for `from_mol`, or an SD property for `read_sdf`. Values are converted from `energy_unit` and stored in kcal/mol, the unit every EnsembleLab analysis uses. Without `energy_prop`, energies stay `None`, as in an unoptimized ensemble.

| `energy_unit` | factor to kcal/mol | source |
| --- | --- | --- |
| `"kcal/mol"` | 1 | |
| `"kJ/mol"` | 1/4.184 = 0.2390057361376673 | thermochemical calorie (exact) |
| `"hartree"` | 627.5094740628974 | CODATA 2022 Hartree energy × Avogadro constant |
| `"eV"` | 23.06054783061903 | exact SI 2019 electronvolt × Avogadro constant |

An unsupported unit, a conformer without the property, or a non-numeric or non-finite value raises `ValueError` naming the conformer. Imported conformers get `energy_unit="kcal/mol"`, `optimization_method=method` (default `"imported"`), and `optimization_converged=None`, because convergence of an external calculation is unknown. Energies are comparable only if they come from one method and one charge state.

### Reading SDF files

`read_sdf` reads every record with `Chem.SDMolSupplier(path, removeHs=False)`. All records must be the same molecule as the first: same atom count, element and formal-charge order, and connectivity. Bond orders are not compared, so different Kekulé forms are accepted. Otherwise a `ValueError` names the first mismatched record. An unreadable record raises `ValueError` with its 0-based index.

Each record's SD properties are copied to its conformer. Conformer IDs come from an integer `conformer_id` property when every record has a unique one (as `write_sdf` writes); otherwise they are the 0-based record indices.

## Get results out

```python
from ensemblelab.analysis.geometry import radius_of_gyration
from ensemblelab import write_sdf

df = ens.to_dataframe(temperature=298.15, descriptors={"rg_A": radius_of_gyration})
write_sdf(ens, "analyzed.sdf")
```

### `to_dataframe`

One row per conformer, in `ensemble.conformers` order, with a plain `RangeIndex`. Columns:

| column | meaning |
| --- | --- |
| `conformer_id` | RDKit conformer ID |
| `energy` | kcal/mol |
| `relative_energy` | kcal/mol above the lowest valid energy |
| `population` | Boltzmann population at `temperature` (K), from `analysis.populations.analyze_populations` |
| `optimization_method`, `optimization_converged` | as stored on each conformer |
| one per `descriptors` entry | `descriptors` maps a column name to a callable `(molecule, conformer) -> float` |

Missing or non-finite energies give NaN in `energy`, `relative_energy` and `population`, and are excluded from normalization. Descriptor names may not repeat a fixed column. Populations assume equal degeneracy and come from the stored energies only (see `docs/convergence.md`). `to_dataframe` needs pandas: `pip install pandas`, which the `study` and `notebooks` extras include. `ensemblelab.convergence.sampling.conformer_table` is built on it.

### `write_sdf`

One record per conformer, with coordinates taken from each conformer's ASE `Atoms` and explicit hydrogens written. SD properties: `conformer_id`, and when available `energy_kcal_mol`, `relative_energy_kcal_mol`, `population` (at `temperature`, default 298.15 K) and `optimization_method`. Properties without a value, such as energies of an unoptimized ensemble, are omitted, not written as placeholders. Numbers are written at full float precision.

**Precision:** SDF (V2000) stores coordinates with 4 decimal places, so coordinates round-trip to about 1e-4 Å (`ensemblelab.io.SDF_COORDINATE_PRECISION_A`). Energies written with `write_sdf` round-trip exactly.

## Provenance

An imported ensemble's `metadata["history"]` holds one entry in the same format as generation, optimizer, and filter entries. Keys without a value are left out:

```python
{
    "process": "import",
    "method": "rdkit.Mol",              # or "sdf"
    "source_path": "confs.sdf",         # read_sdf only
    "source_method": "crest/gfn2",      # if method= was given
    "n_input_conformers": 120,
    "energy_prop": "energy",            # if given
    "input_energy_unit": "hartree",     # if energies imported
    "energy_unit": "kcal/mol",          # if energies imported
    "charge": 0,
    "multiplicity": 1,
    "rdkit_version": "...",
}
```

Ensemble-level metadata uses the same keys as `generate()`: `n_conformers`, `optimization_status` (`"external"` when energies are imported, else `"unoptimized"`), `energy_status` (`"imported"` or `"uncomputed"`), `energy_unit`, `rdkit_version`, `canonical_smiles`, `charge`, `multiplicity`, and `history`. `ens.show(history=True)` displays the source path, source method, energy property, and input unit.

## Not supported yet

CREST `.xyz` ensembles (they need a SMILES and an atom-order check), multi-molecule SDF files, and adding missing hydrogens or repairing geometry.
