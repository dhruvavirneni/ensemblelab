"""Tests for ensemble import/export (ensemblelab.io) and the Ensemble wrappers."""

import math

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from ensemblelab import Ensemble, MMFFOptimizer, generate
from ensemblelab.io import ENERGY_UNITS, from_mol, read_sdf, to_dataframe, write_sdf

HARTREE_KCAL_MOL = 627.5094740628974


@pytest.fixture(scope="module")
def butanol():
    return MMFFOptimizer().optimize(generate("CCCCO", n_confs=6))


def _embedded(smiles, n_confs=3, add_hs=True):
    molecule = Chem.MolFromSmiles(smiles)
    if add_hs:
        molecule = Chem.AddHs(molecule)
    params = AllChem.ETKDGv3()
    params.randomSeed = 7
    AllChem.EmbedMultipleConfs(molecule, numConfs=n_confs, params=params)
    return molecule


def _with_energies(molecule, values, name="E"):
    for conformer, value in zip(molecule.GetConformers(), values):
        conformer.SetProp(name, str(value))
    return molecule


# ---------------------------------------------------------------- from_mol


def test_io_functions_are_exported_at_top_level():
    import ensemblelab
    from ensemblelab import io

    for name in ("from_mol", "read_sdf", "to_dataframe", "write_sdf"):
        assert getattr(ensemblelab, name) is getattr(io, name)
        assert name in ensemblelab.__all__


def test_from_mol_round_trip_keeps_coordinates_ids_and_charge(butanol):
    imported = from_mol(butanol.get_mol())

    assert imported.conformer_ids == butanol.conformer_ids
    assert imported.charge == butanol.charge
    assert imported.multiplicity == butanol.multiplicity
    assert imported.smiles == butanol.metadata["canonical_smiles"]
    for original, conformer in zip(butanol.conformers, imported.conformers):
        assert np.array_equal(conformer.atoms.positions, original.atoms.positions)
        assert conformer.atoms.positions.dtype == np.float64
        rdkit_positions = imported.molecule.GetConformer(conformer.id).GetPositions()
        assert np.array_equal(rdkit_positions, conformer.atoms.positions)
        assert conformer.get_mol() is imported.molecule
        assert conformer.energy is None
        assert conformer.optimization_method is None


def test_ensemble_from_mol_wrapper_matches_function(butanol):
    imported = Ensemble.from_mol(butanol.get_mol(), smiles="CCCCO")

    assert isinstance(imported, Ensemble)
    assert imported.smiles == "CCCCO"
    assert imported.conformer_ids == butanol.conformer_ids


def test_from_mol_keeps_non_contiguous_conformer_ids():
    molecule = _embedded("CCO", n_confs=3)
    for new_id, conformer in zip((5, 11, 2), molecule.GetConformers()):
        conformer.SetId(new_id)

    assert from_mol(molecule).conformer_ids == (5, 11, 2)


def test_from_mol_does_not_mutate_input(butanol):
    molecule = Chem.Mol(butanol.get_mol())
    _with_energies(molecule, [-1.0] * molecule.GetNumConformers())
    before = [Chem.MolToMolBlock(molecule, confId=c.GetId()) for c in molecule.GetConformers()]
    props_before = [c.GetPropsAsDict() for c in molecule.GetConformers()]

    imported = from_mol(molecule, energy_prop="E", energy_unit="hartree")
    imported.conformers[0].atoms.positions[0, 0] += 1.0

    assert imported.molecule is not molecule
    assert [Chem.MolToMolBlock(molecule, confId=c.GetId()) for c in molecule.GetConformers()] == before
    assert [c.GetPropsAsDict() for c in molecule.GetConformers()] == props_before


def test_from_mol_without_explicit_hydrogens_raises_with_hint(butanol):
    heavy_only = Chem.RemoveHs(butanol.get_mol())
    assert heavy_only.GetNumConformers() == butanol.get_mol().GetNumConformers()

    with pytest.raises(ValueError, match=r"Chem\.AddHs\(mol, addCoords=True\)"):
        from_mol(heavy_only)


def test_from_mol_accepts_molecule_without_hydrogens():
    tetrafluoromethane = _embedded("FC(F)(F)F", n_confs=1)

    imported = from_mol(tetrafluoromethane)

    assert imported.molecule.GetNumAtoms() == 5


def test_from_mol_with_hydrogens_added_with_coordinates_is_accepted():
    heavy = _embedded("CCO", n_confs=2, add_hs=False)

    imported = from_mol(Chem.AddHs(heavy, addCoords=True))

    assert imported.molecule.GetNumAtoms() == 9


def test_from_mol_rejects_multiple_fragments():
    with pytest.raises(ValueError, match="2 disconnected fragments"):
        from_mol(_embedded("CC(=O)[O-].[Na+]", n_confs=1))


def test_from_mol_requires_3d_conformers():
    with pytest.raises(ValueError, match="mol has no 3D conformers"):
        from_mol(Chem.AddHs(Chem.MolFromSmiles("CCO")))

    flat = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.Compute2DCoords(flat)
    with pytest.raises(ValueError, match="mol has no 3D conformers"):
        from_mol(flat)


def test_from_mol_rejects_non_mol():
    with pytest.raises(TypeError, match="Chem.Mol"):
        from_mol("CCO")


@pytest.mark.parametrize(
    ("unit", "value", "expected"),
    [
        ("kcal/mol", -2.5, -2.5),
        ("hartree", -1.0, -HARTREE_KCAL_MOL),
        ("kJ/mol", 4.184, 1.0),
        ("eV", 1.0, 23.06054783061903),
    ],
)
def test_from_mol_converts_energies_to_kcal_mol(unit, value, expected):
    molecule = _with_energies(_embedded("CCO", n_confs=2), [value, value])

    imported = from_mol(molecule, energy_prop="E", energy_unit=unit)

    for conformer in imported.conformers:
        assert conformer.energy == pytest.approx(expected, rel=1e-12)
        assert conformer.energy_unit == "kcal/mol"
        assert conformer.optimization_method == "imported"
        assert conformer.optimization_converged is None
    assert imported.metadata["energy_status"] == "imported"
    assert imported.metadata["optimization_status"] == "external"
    assert imported.metadata["energy_unit"] == "kcal/mol"


def test_energy_unit_constants_match_codata():
    assert ENERGY_UNITS["hartree"] == pytest.approx(627.509474, rel=1e-9)
    assert ENERGY_UNITS["eV"] == pytest.approx(23.0605478, rel=1e-8)
    assert ENERGY_UNITS["kJ/mol"] == 1 / 4.184


def test_from_mol_method_argument_is_recorded():
    molecule = _with_energies(_embedded("CCO", n_confs=2), [0.0, 1.0])

    imported = from_mol(molecule, energy_prop="E", method="crest/gfn2")

    assert {c.optimization_method for c in imported.conformers} == {"crest/gfn2"}
    assert imported.metadata["history"][-1]["source_method"] == "crest/gfn2"


def test_from_mol_rejects_unknown_energy_unit():
    molecule = _with_energies(_embedded("CCO", n_confs=1), [0.0])

    with pytest.raises(ValueError, match="supported units are 'kcal/mol', 'kJ/mol', 'hartree', 'eV'"):
        from_mol(molecule, energy_prop="E", energy_unit="kcal")


def test_from_mol_missing_energy_property_names_conformer():
    molecule = _embedded("CCO", n_confs=3)
    conformers = list(molecule.GetConformers())
    conformers[0].SetProp("E", "0.0")
    conformers[2].SetProp("E", "0.5")

    with pytest.raises(ValueError, match=f"conformer {conformers[1].GetId()} has no 'E' property"):
        from_mol(molecule, energy_prop="E")


@pytest.mark.parametrize("raw", ["abc", "nan", "inf"])
def test_from_mol_rejects_non_numeric_or_non_finite_energy(raw):
    molecule = _with_energies(_embedded("CCO", n_confs=1), [raw])

    with pytest.raises(ValueError, match="conformer 0 property 'E'"):
        from_mol(molecule, energy_prop="E")


def test_from_mol_smiles_must_describe_mol(butanol):
    with pytest.raises(ValueError, match="does not describe mol"):
        from_mol(butanol.get_mol(), smiles="CCCO")
    with pytest.raises(ValueError, match="Could not parse SMILES"):
        from_mol(butanol.get_mol(), smiles="not a smiles")


def test_from_mol_charge_comes_from_molecule():
    acetate = from_mol(_embedded("CC(=O)[O-]", n_confs=2))

    assert acetate.charge == -1
    assert acetate.metadata["charge"] == -1
    assert acetate.metadata["history"][-1]["charge"] == -1


def test_from_mol_history_and_metadata_match_generate_format(butanol, capsys):
    molecule = _with_energies(Chem.Mol(butanol.get_mol()), [-1.0] * 6)

    imported = from_mol(molecule, energy_prop="E", energy_unit="hartree")

    entry = imported.metadata["history"][-1]
    assert entry["process"] == "import"
    assert entry["method"] == "rdkit.Mol"
    assert entry["n_input_conformers"] == 6
    assert entry["energy_prop"] == "E"
    assert entry["input_energy_unit"] == "hartree"
    assert entry["energy_unit"] == "kcal/mol"
    assert entry["multiplicity"] == 1
    assert "rdkit_version" in entry
    assert "source_path" not in entry
    assert set(imported.metadata) == set(generate("CCO", n_confs=1).metadata)

    imported.show(history=True)
    output = capsys.readouterr().out
    assert "1. import" in output
    assert "Energy property: E" in output
    assert "Input energy unit: hartree" in output


def test_from_mol_without_energies_is_unoptimized(butanol):
    imported = from_mol(butanol.get_mol())

    assert imported.metadata["energy_status"] == "uncomputed"
    assert imported.metadata["optimization_status"] == "unoptimized"
    assert imported.metadata["energy_unit"] is None
    assert "energy_prop" not in imported.metadata["history"][-1]


# ------------------------------------------------------------ to_dataframe


def test_to_dataframe_columns_populations_and_energies(butanol):
    pytest.importorskip("pandas")

    frame = butanol.to_dataframe()

    assert list(frame.columns) == [
        "conformer_id",
        "energy",
        "relative_energy",
        "population",
        "optimization_method",
        "optimization_converged",
    ]
    assert list(frame.index) == list(range(len(butanol.conformers)))
    assert frame["conformer_id"].tolist() == list(butanol.conformer_ids)
    assert frame["energy"].tolist() == [c.energy for c in butanol.conformers]
    assert math.isclose(frame["population"].sum(), 1.0, rel_tol=1e-12)
    assert frame["relative_energy"].min() == 0.0
    assert set(frame["optimization_method"]) == {"MMFF"}


def test_to_dataframe_unoptimized_gives_nan(butanol):
    pytest.importorskip("pandas")

    frame = to_dataframe(generate("CCO", n_confs=3))

    assert frame["energy"].isna().all()
    assert frame["relative_energy"].isna().all()
    assert frame["population"].isna().all()
    assert frame["energy"].dtype == float


def test_to_dataframe_temperature_changes_populations(butanol):
    pytest.importorskip("pandas")

    cold = to_dataframe(butanol, temperature=100.0)["population"]
    hot = to_dataframe(butanol, temperature=1000.0)["population"]

    assert cold.max() > hot.max()


def test_to_dataframe_descriptor_columns(butanol):
    pytest.importorskip("pandas")

    frame = to_dataframe(
        butanol,
        descriptors={"n_atoms": lambda molecule, conformer: float(len(conformer.atoms))},
    )

    assert frame.columns[-1] == "n_atoms"
    assert (frame["n_atoms"] == butanol.molecule.GetNumAtoms()).all()
    with pytest.raises(ValueError, match="reserved"):
        to_dataframe(butanol, descriptors={"population": lambda m, c: 0.0})


# ----------------------------------------------------------------- SDF I/O


def test_sdf_round_trip_preserves_coordinates_energies_and_ids(butanol, tmp_path):
    path = tmp_path / "butanol.sdf"

    write_sdf(butanol, path)
    restored = read_sdf(path, energy_prop="energy_kcal_mol")

    assert restored.conformer_ids == butanol.conformer_ids
    assert restored.charge == butanol.charge
    for original, conformer in zip(butanol.conformers, restored.conformers):
        assert np.abs(conformer.atoms.positions - original.atoms.positions).max() <= 1e-4
        assert conformer.energy == original.energy
    entry = restored.metadata["history"][-1]
    assert entry["method"] == "sdf"
    assert entry["source_path"] == str(path)


def test_write_sdf_properties(butanol, tmp_path):
    path = tmp_path / "butanol.sdf"
    write_sdf(butanol, path)

    records = list(Chem.SDMolSupplier(str(path), removeHs=False))
    populations = [float(record.GetProp("population")) for record in records]

    assert len(records) == len(butanol.conformers)
    assert records[0].GetNumAtoms() == butanol.molecule.GetNumAtoms()
    assert math.isclose(sum(populations), 1.0, rel_tol=1e-9)
    assert min(float(r.GetProp("relative_energy_kcal_mol")) for r in records) == 0.0
    assert {r.GetProp("optimization_method") for r in records} == {"MMFF"}


def test_write_sdf_unoptimized_omits_energy_properties(tmp_path):
    path = tmp_path / "ethanol.sdf"
    write_sdf(generate("CCO", n_confs=2), path)

    record = next(iter(Chem.SDMolSupplier(str(path), removeHs=False)))

    assert record.HasProp("conformer_id")
    for name in ("energy_kcal_mol", "relative_energy_kcal_mol", "population", "optimization_method"):
        assert not record.HasProp(name)


def test_read_sdf_without_conformer_ids_uses_record_order(tmp_path):
    path = tmp_path / "plain.sdf"
    molecule = _with_energies(_embedded("CCO", n_confs=3), [0.1, 0.2, 0.3], name="energy")
    writer = Chem.SDWriter(str(path))
    for conformer in molecule.GetConformers():
        record = Chem.Mol(molecule, confId=conformer.GetId())
        record.SetProp("energy", conformer.GetProp("energy"))
        writer.write(record)
    writer.close()

    restored = read_sdf(path, energy_prop="energy", energy_unit="kJ/mol")

    assert restored.conformer_ids == (0, 1, 2)
    assert [c.energy for c in restored.conformers] == pytest.approx([v / 4.184 for v in (0.1, 0.2, 0.3)])


def test_read_sdf_rejects_different_molecules(butanol, tmp_path):
    path = tmp_path / "mixed.sdf"
    writer = Chem.SDWriter(str(path))
    writer.write(butanol.get_mol(), confId=butanol.conformer_ids[0])
    writer.write(_embedded("CCO", n_confs=1))
    writer.close()

    with pytest.raises(ValueError, match="record 1 is a different molecule"):
        read_sdf(path)


def test_read_sdf_unreadable_record_names_index(butanol, tmp_path):
    path = tmp_path / "broken.sdf"
    write_sdf(butanol, path)
    path.write_text(path.read_text() + "garbage\n  not a molfile\n\n$$$$\n")

    with pytest.raises(ValueError, match=f"record {len(butanol.conformers)} could not be read"):
        read_sdf(path)


def test_read_sdf_without_hydrogens_raises_hint(butanol, tmp_path):
    path = tmp_path / "heavy.sdf"
    heavy = Chem.RemoveHs(butanol.get_mol())
    writer = Chem.SDWriter(str(path))
    for conformer in heavy.GetConformers():
        writer.write(heavy, confId=conformer.GetId())
    writer.close()

    with pytest.raises(ValueError, match="addCoords=True"):
        read_sdf(path)


def test_read_sdf_empty_and_missing_files(tmp_path):
    empty = tmp_path / "empty.sdf"
    empty.write_text("")

    with pytest.raises(ValueError, match="no records"):
        read_sdf(empty)
    with pytest.raises(FileNotFoundError):
        read_sdf(tmp_path / "absent.sdf")
