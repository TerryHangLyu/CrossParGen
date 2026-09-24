from __future__ import annotations

import argparse
from pathlib import Path

from rdkit import Chem
from rdkit.Geometry import Point3D


def read_xyz(path: Path) -> tuple[list[str], list[tuple[float, float, float]]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atom_count = int(lines[0].strip())
    elements: list[str] = []
    coordinates: list[tuple[float, float, float]] = []
    for raw in lines[2 : 2 + atom_count]:
        fields = raw.split()
        elements.append(fields[0])
        coordinates.append(tuple(float(value) for value in fields[1:4]))
    if len(coordinates) != atom_count:
        raise ValueError(f"Expected {atom_count} XYZ atoms, found {len(coordinates)}.")
    return elements, coordinates


def write_charged_mol_from_smiles_and_xyz(
    *, smiles: str, xyz: Path, output: Path
) -> None:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles}")
    molecule = Chem.AddHs(molecule)
    elements, coordinates = read_xyz(xyz)
    observed = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    if observed != elements:
        raise ValueError(
            "SMILES/RDKit atom order differs from XYZ order: "
            f"expected={observed}, observed={elements}"
        )
    conformer = Chem.Conformer(molecule.GetNumAtoms())
    for index, (x, y, z) in enumerate(coordinates):
        conformer.SetAtomPosition(index, Point3D(x, y, z))
    molecule.RemoveAllConformers()
    molecule.AddConformer(conformer, assignId=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    Chem.MolToMolFile(molecule, str(output), kekulize=True)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Combine a charged SMILES graph with an ORCA XYZ for LigParGen input."
    )
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--xyz", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_charged_mol_from_smiles_and_xyz(
        smiles=args.smiles, xyz=args.xyz, output=args.output
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
