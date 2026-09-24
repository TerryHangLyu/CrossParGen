#!/usr/bin/env python3
"""Compare LigParGen+BOSS and direct-BOSS parameters for one pyridinium."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Any, Iterable

import networkx as nx
from rdkit import Chem

from crosspargen.boss_backend import (
    map_boss_atoms_to_molecule,
    parse_boss_parameters,
)


ROOT = Path(__file__).resolve().parent / "ligpargen_vs_direct_pyridinium_20260916"
LIG_DIR = ROOT / "ligpargen_n_butylpyridinium"
DIRECT_DIR = (
    Path(__file__).resolve().parent
    / "ns_improper_validation_20260916"
    / "direct_n_butylpyridinium"
)


def canonical(values: Iterable[int]) -> tuple[int, ...]:
    values = tuple(values)
    reverse = tuple(reversed(values))
    return min(values, reverse)


def parse_itp(path: Path) -> dict[str, Any]:
    sections: dict[str, list[list[str]]] = {
        "atomtypes": [],
        "atoms": [],
        "bonds": [],
        "angles": [],
        "propers": [],
        "impropers": [],
        "pairs": [],
    }
    section = ""
    dihedral_block = 0
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line.startswith("[") and line.endswith("]"):
            name = line.strip("[] ").lower()
            if name == "dihedrals":
                dihedral_block += 1
                section = "propers" if dihedral_block == 1 else "impropers"
            else:
                section = name
            continue
        line = line.split(";", 1)[0].strip()
        if line and section in sections:
            sections[section].append(line.split())

    atomtypes = {
        row[0]: {
            "class": row[1],
            "sigma_nm": float(row[5]),
            "epsilon_kj_mol": float(row[6]),
        }
        for row in sections["atomtypes"]
    }
    atoms = {
        int(row[0]): {
            "type": row[1],
            "class": atomtypes[row[1]]["class"],
            "sigma_nm": atomtypes[row[1]]["sigma_nm"],
            "epsilon_kj_mol": atomtypes[row[1]]["epsilon_kj_mol"],
            "charge": float(row[6]),
        }
        for row in sections["atoms"]
    }
    return {
        "atoms": atoms,
        "bonds": [
            {"atoms": (int(row[0]), int(row[1])), "parameters": tuple(map(float, row[3:5]))}
            for row in sections["bonds"]
        ],
        "angles": [
            {"atoms": tuple(map(int, row[:3])), "parameters": tuple(map(float, row[4:6]))}
            for row in sections["angles"]
        ],
        "propers": [
            {"atoms": tuple(map(int, row[:4])), "parameters": tuple(map(float, row[5:11]))}
            for row in sections["propers"]
        ],
        "impropers": [
            {"atoms": tuple(map(int, row[:4])), "parameters": tuple(map(float, row[5:8]))}
            for row in sections["impropers"]
        ],
        "pairs": [tuple(map(int, row[:2])) for row in sections["pairs"]],
    }


def graph(molecule: Chem.Mol) -> nx.Graph:
    result = nx.Graph()
    for atom in molecule.GetAtoms():
        result.add_node(atom.GetIdx(), element=atom.GetSymbol())
    result.add_edges_from(
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in molecule.GetBonds()
    )
    return result


def close_tuple(
    left: Iterable[float], right: Iterable[float], tolerance: float = 5.01e-4
) -> bool:
    left = tuple(left)
    right = tuple(right)
    return len(left) == len(right) and all(
        abs(a - b) <= tolerance for a, b in zip(left, right)
    )


def interaction_map(
    rows: list[dict[str, Any]],
    *,
    mapping: dict[int, int] | None = None,
    improper: bool = False,
) -> dict[tuple[int, ...], tuple[float, ...]]:
    result = {}
    for row in rows:
        atoms = tuple(row["atoms"])
        if mapping is not None:
            atoms = tuple(mapping[value] + 1 for value in atoms)
        if improper:
            center = atoms[1]
            key = (center, *sorted(value for offset, value in enumerate(atoms) if offset != 1))
        else:
            key = canonical(atoms)
        result[key] = tuple(row["parameters"])
    return result


def compare_maps(
    direct: dict[tuple[int, ...], tuple[float, ...]],
    ligpargen: dict[tuple[int, ...], tuple[float, ...]],
) -> dict[str, Any]:
    shared = sorted(set(direct) & set(ligpargen))
    mismatches = [
        {"atoms": list(key), "direct": direct[key], "ligpargen": ligpargen[key]}
        for key in shared
        if not close_tuple(direct[key], ligpargen[key])
    ]
    return {
        "direct_count": len(direct),
        "ligpargen_count": len(ligpargen),
        "shared_count": len(shared),
        "direct_only": [list(key) for key in sorted(set(direct) - set(ligpargen))],
        "ligpargen_only": [list(key) for key in sorted(set(ligpargen) - set(direct))],
        "value_mismatches": mismatches,
        "identical": not mismatches and set(direct) == set(ligpargen),
    }


def main() -> int:
    direct_molecule = Chem.MolFromMolFile(
        str(DIRECT_DIR / "input.mol"), removeHs=False, sanitize=True
    )
    if direct_molecule is None:
        raise RuntimeError("Could not parse the saved direct-BOSS input molecule")
    boss_to_source, _ = map_boss_atoms_to_molecule(
        direct_molecule, DIRECT_DIR / "zmat_order.pdb"
    )
    direct = parse_boss_parameters(
        direct_molecule,
        zmat_path=DIRECT_DIR / "ZMAT",
        typeqlj_path=DIRECT_DIR / "typeqlj.out",
        sum_path=DIRECT_DIR / "sum",
        out_path=DIRECT_DIR / "out",
        boss_to_source=boss_to_source,
        target_charge=1,
    )
    ligpargen = parse_itp(LIG_DIR / "n_butylpyridinium.gmx.itp")
    lig_molecule = Chem.MolFromPDBFile(
        str(LIG_DIR / "n_butylpyridinium-debug.pdb"),
        removeHs=False,
        sanitize=False,
        proximityBonding=False,
    )
    if lig_molecule is None:
        raise RuntimeError("Could not parse LigParGen debug PDB")
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        graph(direct_molecule),
        graph(lig_molecule),
        node_match=lambda left, right: left["element"] == right["element"],
    )
    atomtypes = {row["index"]: row for row in direct["atoms"]}
    direct_types = {row["type"]: row for row in direct["atomtypes"]}
    candidates = []
    for mapping in matcher.isomorphisms_iter():
        score = sum(
            atomtypes[source]["class"] == ligpargen["atoms"][target + 1]["class"]
            for source, target in mapping.items()
        )
        candidates.append((score, mapping))
    if not candidates:
        raise RuntimeError("The LigParGen and direct-BOSS molecular graphs are not isomorphic")
    best_score, mapping = max(candidates, key=lambda item: item[0])

    atom_rows = []
    for source, target_zero in sorted(mapping.items()):
        target = target_zero + 1
        direct_atom = atomtypes[source]
        direct_type = direct_types[direct_atom["type"]]
        lig_atom = ligpargen["atoms"][target]
        atom_rows.append(
            {
                "direct_atom": source,
                "ligpargen_atom": target,
                "element": direct_atom["element"],
                "direct_class": direct_atom["class"],
                "ligpargen_class": lig_atom["class"],
                "class_equal": direct_atom["class"] == lig_atom["class"],
                "direct_sigma_nm": direct_type["sigma_nm"],
                "ligpargen_sigma_nm": lig_atom["sigma_nm"],
                "sigma_equal": abs(direct_type["sigma_nm"] - lig_atom["sigma_nm"]) <= 1e-8,
                "direct_epsilon_kj_mol": direct_type["epsilon_kj_mol"],
                "ligpargen_epsilon_kj_mol": lig_atom["epsilon_kj_mol"],
                "epsilon_equal": abs(direct_type["epsilon_kj_mol"] - lig_atom["epsilon_kj_mol"]) <= 1e-8,
            }
        )

    comparisons = {
        "bonds": compare_maps(
            interaction_map(direct["bond_terms"], mapping=mapping),
            interaction_map(ligpargen["bonds"]),
        ),
        "angles": compare_maps(
            interaction_map(direct["angles"], mapping=mapping),
            interaction_map(ligpargen["angles"]),
        ),
        "propers": compare_maps(
            interaction_map(direct["propers"], mapping=mapping),
            interaction_map(ligpargen["propers"]),
        ),
    }
    direct_impropers = interaction_map(
        direct["impropers"], mapping=mapping, improper=True
    )
    lig_impropers = interaction_map(ligpargen["impropers"], improper=True)
    zero_lig_impropers = {
        key: values
        for key, values in lig_impropers.items()
        if abs(values[1]) <= 1e-12
    }
    active_lig_impropers = {
        key: values
        for key, values in lig_impropers.items()
        if abs(values[1]) > 1e-12
    }
    comparisons["active_impropers"] = compare_maps(
        direct_impropers, active_lig_impropers
    )
    direct_pairs = {
        tuple(sorted((mapping[left] + 1, mapping[right] + 1)))
        for left, right in direct["pairs"]
    }
    lig_pairs = {tuple(sorted(pair)) for pair in ligpargen["pairs"]}

    report = {
        "molecule": "N-butylpyridinium",
        "smiles": "CCCC[n+]1ccccc1",
        "comparison_policy": (
            "compare graph-mapped classes and numerical parameters; ignore local type IDs "
            "and charges; use 5.01e-4 tolerance for LigParGen GROMACS serialization rounding"
        ),
        "graph_isomorphism_count": len(candidates),
        "best_atom_class_match": {"matched": best_score, "total": len(mapping)},
        "atoms": {
            "count": len(atom_rows),
            "class_mismatches": [row for row in atom_rows if not row["class_equal"]],
            "lj_mismatches": [
                row
                for row in atom_rows
                if not row["sigma_equal"] or not row["epsilon_equal"]
            ],
            "rows": atom_rows,
        },
        "interactions": comparisons,
        "ligpargen_zero_impropers": [
            {"atoms": list(key), "parameters": values}
            for key, values in sorted(zero_lig_impropers.items())
        ],
        "pairs": {
            "direct_count": len(direct_pairs),
            "ligpargen_count": len(lig_pairs),
            "identical": direct_pairs == lig_pairs,
            "direct_only": [list(key) for key in sorted(direct_pairs - lig_pairs)],
            "ligpargen_only": [list(key) for key in sorted(lig_pairs - direct_pairs)],
        },
    }
    report["all_force_constants_identical"] = (
        not report["atoms"]["class_mismatches"]
        and not report["atoms"]["lj_mismatches"]
        and all(row["identical"] for row in comparisons.values())
        and report["pairs"]["identical"]
        and len(zero_lig_impropers) == 1
    )
    output = ROOT / "comparison.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "all_force_constants_identical": report["all_force_constants_identical"],
                "atom_class_mismatches": len(report["atoms"]["class_mismatches"]),
                "lj_mismatches": len(report["atoms"]["lj_mismatches"]),
                "interactions": comparisons,
                "ligpargen_zero_improper_count": len(zero_lig_impropers),
                "pairs": report["pairs"],
                "output": str(output),
            },
            indent=2,
        )
    )
    return 0 if report["all_force_constants_identical"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
