"""Ensemble import and export: RDKit molecules, SDF files, and pandas tables.

Bring existing 3D conformers in with :func:`from_mol` or :func:`read_sdf`, and
get results out with :func:`to_dataframe` or :func:`write_sdf`.
``Ensemble.from_mol`` and ``Ensemble.to_dataframe`` are thin wrappers around
the functions here.

Energies are always stored in kcal/mol; :data:`ENERGY_UNITS` lists the units
accepted on import and their conversion factors. Imported ensembles carry a
``process="import"`` history entry and the same ensemble-level metadata keys
as :func:`~ensemblelab.generators.generate`.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
from ase import Atoms
from rdkit import Chem, rdBase

from .analysis.populations import DEFAULT_TEMPERATURE_K, analyze_populations
from .generators import Conformer, Ensemble, sync_rdkit_from_atoms

if TYPE_CHECKING:
    import pandas as pd

_AVOGADRO = 6.02214076e23  # 1/mol, exact (SI 2019)
_JOULES_PER_KCAL = 4184.0  # thermochemical calorie, exact
_HARTREE_J = 4.3597447222060e-18  # CODATA 2022
_ELECTRONVOLT_J = 1.602176634e-19  # exact (SI 2019)

ENERGY_UNITS: dict[str, float] = {
    "kcal/mol": 1.0,
    "kJ/mol": 1000.0 / _JOULES_PER_KCAL,
    "hartree": _HARTREE_J * _AVOGADRO / _JOULES_PER_KCAL,
    "eV": _ELECTRONVOLT_J * _AVOGADRO / _JOULES_PER_KCAL,
}
"""Multiply an energy in the key's unit by the value to get kcal/mol.

The factors are derived from the exact SI 2019 values of the Avogadro constant
and the electronvolt, the CODATA 2022 Hartree energy, and the thermochemical
calorie (4.184 J): hartree = 627.5094740628974, eV = 23.06054783061903.
"""

ConformerDescriptor = Callable[[Chem.Mol, Conformer], float]
"""A per-conformer observable: ``(molecule, conformer) -> float``."""

DATAFRAME_COLUMNS = (
    "conformer_id",
    "energy",
    "relative_energy",
    "population",
    "optimization_method",
    "optimization_converged",
)
"""Fixed columns of :func:`to_dataframe`, before any descriptor columns."""

SDF_COORDINATE_PRECISION_A = 1e-4
"""SDF (V2000) stores coordinates with 4 decimal places, in angstroms."""


def _energy_factor(energy_unit: str) -> float:
    if energy_unit not in ENERGY_UNITS:
        raise ValueError(
            f"Unsupported energy_unit {energy_unit!r}; supported units are "
            f"{', '.join(repr(unit) for unit in ENERGY_UNITS)}."
        )
    return ENERGY_UNITS[energy_unit]


def _check_hydrogens(molecule: Chem.Mol) -> None:
    """Raise if any atom carries hydrogens that have no coordinates.

    Hydrogens without coordinates are implicit Hs and explicit H counts (for
    example ``[nH]``) that are not H atoms in the graph. A molecule that
    genuinely has no hydrogens (for example CF4) passes.
    """
    missing = sum(atom.GetTotalNumHs(includeNeighbors=False) for atom in molecule.GetAtoms())
    if missing:
        raise ValueError(
            f"mol is missing coordinates for {missing} hydrogen atom(s): conformer "
            "geometries must include explicit hydrogens, because energies, "
            "populations and shape descriptors depend on them. EnsembleLab never "
            "adds them silently. If you accept generated hydrogen positions, call "
            "Chem.AddHs(mol, addCoords=True) first; otherwise read the file with "
            "hydrogens kept (for example SDMolSupplier(..., removeHs=False))."
        )


def _read_energy(conformer: Chem.Conformer, energy_prop: str, factor: float) -> float:
    conformer_id = conformer.GetId()
    if not conformer.HasProp(energy_prop):
        raise ValueError(
            f"conformer {conformer_id} has no {energy_prop!r} property."
        )
    raw = conformer.GetProp(energy_prop)
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(
            f"conformer {conformer_id} property {energy_prop!r} is not a number: {raw!r}."
        ) from exc
    if not math.isfinite(value):
        raise ValueError(
            f"conformer {conformer_id} property {energy_prop!r} is not finite: {raw!r}."
        )
    return value * factor


def _import_mol(
    mol: Chem.Mol,
    *,
    energy_prop: str | None,
    energy_unit: str,
    smiles: str | None,
    method: str | None,
    import_method: str,
    source_path: str | None,
) -> Ensemble:
    """Shared implementation of :func:`from_mol` and :func:`read_sdf`."""
    if not isinstance(mol, Chem.Mol):
        raise TypeError(f"mol must be an RDKit Chem.Mol, not {type(mol).__name__}.")
    factor = _energy_factor(energy_unit)
    if method is not None and (not isinstance(method, str) or not method.strip()):
        raise ValueError("method must be a non-empty string or None.")

    molecule = Chem.Mol(mol)
    if molecule.GetNumAtoms() == 0:
        raise ValueError("mol has no atoms.")
    rdkit_conformers = list(molecule.GetConformers())
    if not rdkit_conformers:
        raise ValueError(
            "mol has no 3D conformers: from_mol imports existing 3D geometries. "
            "Use generate() or Ensemble.from_smiles() to embed new conformers."
        )
    not_3d = [conformer.GetId() for conformer in rdkit_conformers if not conformer.Is3D()]
    if not_3d:
        raise ValueError(
            f"mol has no 3D conformers for conformer IDs {not_3d}: they are flagged "
            "2D. from_mol imports 3D geometries only."
        )

    n_fragments = len(Chem.GetMolFrags(molecule))
    if n_fragments > 1:
        raise ValueError(
            f"mol contains {n_fragments} disconnected fragments. from_mol supports a "
            "single connected molecule only: conformers of salts, metal adducts "
            "(e.g. [M+Na]+), or complexes do not describe one molecule's "
            "conformational ensemble. Supply the charged species on its own."
        )
    molecule.UpdatePropertyCache(strict=False)
    _check_hydrogens(molecule)

    canonical_smiles = Chem.MolToSmiles(Chem.RemoveHs(molecule), canonical=True)
    if smiles is not None:
        supplied = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles.strip() else None
        if supplied is None:
            raise ValueError(f"Could not parse SMILES: {smiles!r}")
        # Compare without stereo: stereo perceived from 3D coordinates may be
        # more specific than the SMILES the user supplies.
        if Chem.MolToSmiles(supplied, isomericSmiles=False) != Chem.MolToSmiles(
            Chem.RemoveHs(molecule), isomericSmiles=False
        ):
            raise ValueError(
                f"smiles {smiles!r} does not describe mol ({canonical_smiles!r})."
            )

    imported_energy = energy_prop is not None
    symbols = tuple(atom.GetSymbol() for atom in molecule.GetAtoms())
    conformers = []
    for rdkit_conformer in rdkit_conformers:
        energy = (
            _read_energy(rdkit_conformer, energy_prop, factor) if imported_energy else None
        )
        conformers.append(
            Conformer(
                id=int(rdkit_conformer.GetId()),
                atoms=Atoms(
                    symbols=symbols,
                    positions=np.asarray(rdkit_conformer.GetPositions(), dtype=float).copy(),
                ),
                energy=energy,
                energy_unit="kcal/mol" if imported_energy else None,
                optimization_method=(method or "imported") if imported_energy else None,
                optimization_converged=None,
                _molecule=molecule,
            )
        )

    ensemble = Ensemble(
        smiles=smiles if smiles is not None else canonical_smiles,
        molecule=molecule,
        conformers=tuple(conformers),
        metadata={},
    )
    history: dict[str, Any] = {
        "process": "import",
        "method": import_method,
        "source_path": source_path,
        "source_method": method,
        "n_input_conformers": len(conformers),
        "energy_prop": energy_prop,
        "input_energy_unit": energy_unit if imported_energy else None,
        "energy_unit": "kcal/mol" if imported_energy else None,
        "charge": ensemble.charge,
        "multiplicity": ensemble.multiplicity,
        "rdkit_version": rdBase.rdkitVersion,
    }
    ensemble.metadata.update(
        {
            "n_conformers": len(conformers),
            "optimization_status": "external" if imported_energy else "unoptimized",
            "energy_status": "imported" if imported_energy else "uncomputed",
            "energy_unit": "kcal/mol" if imported_energy else None,
            "rdkit_version": rdBase.rdkitVersion,
            "canonical_smiles": canonical_smiles,
            "charge": ensemble.charge,
            "multiplicity": ensemble.multiplicity,
            "history": [{key: value for key, value in history.items() if value is not None}],
        }
    )
    return ensemble


def from_mol(
    mol: Chem.Mol,
    *,
    energy_prop: str | None = None,
    energy_unit: str = "kcal/mol",
    smiles: str | None = None,
    method: str | None = None,
) -> Ensemble:
    """Create an ensemble from an RDKit molecule that already has 3D conformers.

    Parameters
    ----------
    mol
        One connected molecule with explicit hydrogens and at least one 3D
        conformer. It is copied and never modified. Every conformer is
        imported and keeps its RDKit conformer ID.
    energy_prop
        Name of a conformer property holding each conformer's energy (read with
        ``Chem.Conformer.GetProp``). If ``None``, energies stay ``None``, as in
        an unoptimized ensemble.
    energy_unit
        Unit of the ``energy_prop`` values, one of :data:`ENERGY_UNITS`.
        Energies are converted to and stored in kcal/mol.
    smiles
        SMILES to store on the ensemble. It must describe ``mol`` (compared
        without stereochemistry). Defaults to the canonical heavy-atom SMILES
        of ``mol``.
    method
        Optional name of the method that produced the energies, for example
        ``"crest/gfn2"``. Stored as each conformer's ``optimization_method``
        when energies are imported (default ``"imported"``) and recorded in the
        history entry as ``source_method``.

    Returns
    -------
    Ensemble
        ASE coordinates are float64 copies of the RDKit coordinates, so the two
        representations are identical. Charge and multiplicity are computed
        from ``mol``. ``metadata["history"]`` holds one ``process="import"``
        entry; ``optimization_converged`` is ``None`` because convergence of an
        external calculation is unknown.

    Raises
    ------
    ValueError
        If ``mol`` has no 3D conformers (or any 2D-flagged conformer), more
        than one fragment, hydrogens without coordinates, an unsupported
        ``energy_unit``, a conformer missing ``energy_prop`` or holding a
        non-numeric or non-finite value, or a ``smiles`` that does not match.
    """
    return _import_mol(
        mol,
        energy_prop=energy_prop,
        energy_unit=energy_unit,
        smiles=smiles,
        method=method,
        import_method="rdkit.Mol",
        source_path=None,
    )


def _same_molecule(reference: Chem.Mol, record: Chem.Mol) -> bool:
    if record.GetNumAtoms() != reference.GetNumAtoms():
        return False
    if [(atom.GetAtomicNum(), atom.GetFormalCharge()) for atom in record.GetAtoms()] != [
        (atom.GetAtomicNum(), atom.GetFormalCharge()) for atom in reference.GetAtoms()
    ]:
        return False

    def bonds(molecule: Chem.Mol) -> set[tuple[int, int]]:
        return {
            tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
            for bond in molecule.GetBonds()
        }

    return bonds(record) == bonds(reference)


def read_sdf(
    path: str | Path,
    *,
    energy_prop: str | None = None,
    energy_unit: str = "kcal/mol",
    smiles: str | None = None,
    method: str | None = None,
) -> Ensemble:
    """Read an SDF file of conformers of one molecule into an ensemble.

    Records are read with ``Chem.SDMolSupplier(path, removeHs=False)``. Every
    record must be the same molecule as the first: same atom count, element
    and formal-charge order, and connectivity (bond orders are not compared,
    so different Kekule forms are accepted). Records become the conformers of
    one molecule, and each record's SD properties are copied to its conformer,
    so ``energy_prop`` names an SD property. Then :func:`from_mol` rules apply.

    Conformer IDs are taken from an integer ``conformer_id`` property when
    every record has one and they are unique (as written by
    :func:`write_sdf`); otherwise they are the 0-based record indices.

    Raises
    ------
    ValueError
        If the file has no records, a record cannot be parsed (the message
        names its 0-based index), or a record is a different molecule; plus
        every error of :func:`from_mol`.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"SDF file not found: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"{path}: no records found.")
    try:
        supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    except OSError as exc:
        raise ValueError(f"{path}: could not be opened as an SDF file: {exc}") from exc
    records: list[Chem.Mol] = []
    for index, record in enumerate(supplier):
        if record is None:
            raise ValueError(f"{path}: record {index} could not be read.")
        if record.GetNumConformers() != 1:
            raise ValueError(f"{path}: record {index} has no coordinates.")
        if records and not _same_molecule(records[0], record):
            raise ValueError(
                f"{path}: record {index} is a different molecule from record 0 "
                "(atom count, element/charge order, or connectivity differ). "
                "read_sdf reads one molecule per file."
            )
        records.append(record)
    if not records:
        raise ValueError(f"{path}: no records found.")

    ids: list[int] = list(range(len(records)))
    if all(record.HasProp("conformer_id") for record in records):
        try:
            recorded_ids = [int(record.GetProp("conformer_id")) for record in records]
        except ValueError:
            recorded_ids = []
        if recorded_ids and len(set(recorded_ids)) == len(recorded_ids):
            ids = recorded_ids

    combined = Chem.Mol(records[0])
    combined.RemoveAllConformers()
    for name in list(combined.GetPropNames()):
        combined.ClearProp(name)
    for conformer_id, record in zip(ids, records):
        conformer = Chem.Conformer(record.GetConformer())
        conformer.SetId(conformer_id)
        for name in record.GetPropNames():
            conformer.SetProp(name, record.GetProp(name))
        combined.AddConformer(conformer, assignId=False)

    return _import_mol(
        combined,
        energy_prop=energy_prop,
        energy_unit=energy_unit,
        smiles=smiles,
        method=method,
        import_method="sdf",
        source_path=str(path),
    )


def _require_pandas():
    try:
        import pandas
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            "to_dataframe requires pandas. Install it with `pip install pandas` "
            '(included in the "study" and "notebooks" extras).'
        ) from exc
    return pandas


def to_dataframe(
    ensemble: Ensemble,
    *,
    temperature: float = DEFAULT_TEMPERATURE_K,
    descriptors: Mapping[str, ConformerDescriptor] | None = None,
) -> pd.DataFrame:
    """Per-conformer results as a pandas DataFrame, one row per conformer.

    Parameters
    ----------
    ensemble
        Source ensemble; rows follow ``ensemble.conformers`` order.
    temperature
        Kelvin, for Boltzmann populations (default 298.15 K).
    descriptors
        Optional mapping of column name to a callable
        ``(molecule, conformer) -> float``, called as
        ``descriptor(ensemble.molecule, conformer)`` row by row. The same
        interface as :mod:`ensemblelab.convergence.sampling`; see
        :mod:`ensemblelab.analysis.geometry` for ready-made descriptors.

    Returns
    -------
    pandas.DataFrame
        RangeIndex, then columns :data:`DATAFRAME_COLUMNS`: ``conformer_id``,
        ``energy`` (kcal/mol), ``relative_energy`` (kcal/mol, relative to the
        lowest valid energy), ``population`` (Boltzmann, from
        :func:`~ensemblelab.analysis.populations.analyze_populations`),
        ``optimization_method``, ``optimization_converged``; then one column
        per descriptor, in mapping order. Missing or non-finite energies give
        NaN in the three energy columns and are excluded from normalization.

    Raises
    ------
    ValueError
        If a descriptor name collides with a fixed column, the temperature is
        invalid, or a finite energy is not in kcal/mol. Exceptions raised by a
        descriptor propagate.
    """
    pd = _require_pandas()
    descriptors = {} if descriptors is None else dict(descriptors)
    reserved = set(DATAFRAME_COLUMNS).intersection(descriptors)
    if reserved:
        raise ValueError(f"descriptor names {sorted(reserved)} are reserved.")

    populations = analyze_populations(ensemble, temperature)["conformers"]
    rows = []
    for conformer, record in zip(ensemble.conformers, populations):
        row: dict[str, Any] = {
            "conformer_id": conformer.id,
            "energy": record["energy"] if record["energy_valid"] else None,
            "relative_energy": record["relative_energy"],
            "population": record["population"],
            "optimization_method": conformer.optimization_method,
            "optimization_converged": conformer.optimization_converged,
        }
        for name, descriptor in descriptors.items():
            row[name] = descriptor(ensemble.molecule, conformer)
        rows.append(row)

    frame = pd.DataFrame(rows, columns=[*DATAFRAME_COLUMNS, *descriptors])
    for column in ("energy", "relative_energy", "population"):
        frame[column] = frame[column].astype(float)
    return frame


def write_sdf(
    ensemble: Ensemble,
    path: str | Path,
    *,
    temperature: float = DEFAULT_TEMPERATURE_K,
) -> None:
    """Write one SDF record per conformer, with results as SD properties.

    Coordinates are taken from each conformer's ASE ``Atoms`` (the source of
    truth) and written with explicit hydrogens. SDF stores 4 decimal places,
    so coordinates round-trip to about 1e-4 angstrom
    (:data:`SDF_COORDINATE_PRECISION_A`); numeric properties are written with
    full float precision.

    Properties per record: ``conformer_id``, and when available
    ``energy_kcal_mol``, ``relative_energy_kcal_mol``, ``population``
    (Boltzmann at ``temperature``) and ``optimization_method``. Properties
    without a value (for example energies of an unoptimized ensemble) are
    omitted rather than written as placeholders. :func:`read_sdf` reads the
    file back, restoring conformer IDs from ``conformer_id``.
    """
    populations = analyze_populations(ensemble, temperature)["conformers"]
    writer = Chem.SDWriter(str(path))
    try:
        for conformer, record in zip(ensemble.conformers, populations):
            molecule = Chem.Mol(ensemble.molecule, confId=conformer.id)
            sync_rdkit_from_atoms(molecule, conformer.id, conformer.atoms)
            molecule.SetProp("_Name", f"{ensemble.smiles} conformer {conformer.id}")
            molecule.SetProp("conformer_id", str(conformer.id))
            values = {
                "energy_kcal_mol": record["energy"] if record["energy_valid"] else None,
                "relative_energy_kcal_mol": record["relative_energy"],
                "population": record["population"],
            }
            for name, value in values.items():
                if value is not None:
                    molecule.SetProp(name, repr(float(value)))
            if conformer.optimization_method is not None:
                molecule.SetProp("optimization_method", conformer.optimization_method)
            writer.write(molecule)
    finally:
        writer.close()


__all__ = [
    "DATAFRAME_COLUMNS",
    "ENERGY_UNITS",
    "SDF_COORDINATE_PRECISION_A",
    "ConformerDescriptor",
    "from_mol",
    "read_sdf",
    "to_dataframe",
    "write_sdf",
]
