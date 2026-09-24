#!/usr/bin/env python3
"""Generate deterministic alkane test molecules for the direct-BOSS audit."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Geometry import Point3D


def interaction_counts(mol: Chem.Mol) -> dict[str, int]:
    neighbors = {
        atom.GetIdx(): [neighbor.GetIdx() for neighbor in atom.GetNeighbors()]
        for atom in mol.GetAtoms()
    }
    angles = sum(len(items) * (len(items) - 1) // 2 for items in neighbors.values())
    propers: set[tuple[int, int, int, int]] = set()
    for bond in mol.GetBonds():
        j, k = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        for i in neighbors[j]:
            if i == k:
                continue
            for l in neighbors[k]:
                if l == j:
                    continue
                quartet = (i, j, k, l)
                propers.add(min(quartet, quartet[::-1]))
    return {
        "atoms": mol.GetNumAtoms(),
        "bonds": mol.GetNumBonds(),
        "angles": angles,
        "proper_paths": len(propers),
        "expected_chemical_impropers": 0,
    }


def build_alkane(carbons: int) -> Chem.Mol:
    heavy = Chem.MolFromSmiles("C" * carbons)
    conformer = Chem.Conformer(carbons)
    # An extended zig-zag avoids overflowing BOSS's fixed nonbonded pair list
    # merely because an artificially compact starting structure was supplied.
    for index in range(carbons):
        conformer.SetAtomPosition(index, Point3D(1.27 * index, 0.45 * (index % 2), 0.0))
    heavy.AddConformer(conformer)
    mol = Chem.AddHs(heavy, addCoords=True)
    mol.SetProp("_Name", f"n-alkane-C{carbons}")
    return mol


def write_case(root: Path, name: str, carbons: int) -> dict[str, object]:
    case_dir = root / name
    case_dir.mkdir(parents=True, exist_ok=True)
    mol = build_alkane(carbons)
    mol_path = case_dir / f"{name}.mol"
    pdb_path = case_dir / f"{name}.pdb"
    Chem.MolToMolFile(mol, str(mol_path), kekulize=True)
    Chem.MolToPDBFile(mol, str(pdb_path))
    elements = Counter(atom.GetSymbol() for atom in mol.GetAtoms())
    metadata: dict[str, object] = {
        "name": name,
        "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "elements": dict(sorted(elements.items())),
        "single_covalently_connected_molecule": len(Chem.GetMolFrags(mol)) == 1,
        **interaction_counts(mol),
        "mol_file": str(mol_path.resolve()),
        "pdb_file": str(pdb_path.resolve()),
    }
    (case_dir / "molecule_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return metadata


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "control_lt200": write_case(args.out_dir, "n_decane_control", 10),
        "target_gt200": write_case(args.out_dir, "n_octacontane_gt200", 80),
    }
    (args.out_dir / "test_molecule_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
