from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any, Iterable

import networkx as nx
from rdkit import Chem

from .audit import utc_timestamp, write_json
from .qforce_constrained_dihedral import parse_gromacs_rb_rows, resolve_gromacs_rb


def _sections(path: Path) -> dict[str, list[list[str]]]:
    sections: dict[str, list[list[str]]] = {}
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip().lower()
            sections.setdefault(section, [])
            continue
        if section:
            sections[section].append(stripped.split())
    return sections


def parse_ligpargen_itp(path: Path) -> dict[str, Any]:
    sections = _sections(path)
    defaults = None
    if sections.get("defaults"):
        row = sections["defaults"][0]
        defaults = {
            "nbfunc": int(row[0]),
            "combination_rule": int(row[1]),
            "generate_pairs": row[2].lower(),
            "fudge_lj": float(row[3]),
            "fudge_qq": float(row[4]),
        }
    atomtypes = []
    for row in sections.get("atomtypes", []):
        if len(row) < 7:
            raise ValueError(f"Malformed LigParGen atomtype row: {row}")
        atomtypes.append(
            {
                "type": row[0],
                "class": row[1],
                "mass": float(row[2]),
                "charge": float(row[3]),
                "particle_type": row[4],
                "sigma_nm": float(row[5]),
                "epsilon_kj_mol": float(row[6]),
            }
        )
    type_classes = {row["type"]: row["class"] for row in atomtypes}
    atoms = []
    for row in sections.get("atoms", []):
        atom_name = row[4]
        element_match = re.match(r"([A-Z][a-z]?)", atom_name)
        if element_match is None:
            raise ValueError(f"Cannot infer element from LigParGen atom name {atom_name!r}.")
        atoms.append(
            {
                "index": int(row[0]) - 1,
                "type": row[1],
                "class": type_classes[row[1]],
                "name": atom_name,
                "element": element_match.group(1),
                "charge": float(row[6]),
            }
        )
    bond_terms = [
        {
            "atoms": (int(row[0]) - 1, int(row[1]) - 1),
            "function": int(row[2]),
            "parameters": tuple(float(value) for value in row[3:]),
        }
        for row in sections.get("bonds", [])
    ]
    bonds = [term["atoms"] for term in bond_terms]
    angles = [
        {
            "atoms": tuple(int(value) - 1 for value in row[:3]),
            "function": int(row[3]),
            "parameters": tuple(float(value) for value in row[4:]),
        }
        for row in sections.get("angles", [])
    ]
    propers = []
    impropers = []
    # LigParGen emits two [ dihedrals ] sections; function identifies the kind.
    for row in sections.get("dihedrals", []):
        function = int(row[4])
        record = {
            "atoms": tuple(int(value) - 1 for value in row[:4]),
            "function": function,
            "parameters": tuple(float(value) for value in row[5:]),
        }
        if function == 3:
            propers.append(record)
        else:
            impropers.append(record)
    pairs = [tuple(int(value) - 1 for value in row[:2]) for row in sections.get("pairs", [])]
    return {
        "defaults": defaults,
        "atomtypes": atomtypes,
        "atoms": atoms,
        "bonds": bonds,
        "bond_terms": bond_terms,
        "angles": angles,
        "propers": propers,
        "impropers": impropers,
        "pairs": pairs,
    }


def _heavy_graph(elements: list[str], bonds: Iterable[tuple[int, int]]) -> nx.Graph:
    graph = nx.Graph()
    adjacency: dict[int, set[int]] = {index: set() for index in range(len(elements))}
    for left, right in bonds:
        adjacency[left].add(right)
        adjacency[right].add(left)
    for index, element in enumerate(elements):
        if element == "H":
            continue
        graph.add_node(
            index,
            element=element,
            heavy_degree=sum(elements[neighbor] != "H" for neighbor in adjacency[index]),
            hydrogen_count=sum(elements[neighbor] == "H" for neighbor in adjacency[index]),
        )
    for left, right in bonds:
        if elements[left] != "H" and elements[right] != "H":
            graph.add_edge(left, right)
    return graph


def map_ligpargen_to_molecule(
    molecule: Chem.Mol, parsed: dict[str, Any]
) -> dict[int, int]:
    rd_elements = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    rd_bonds = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in molecule.GetBonds()
    ]
    lig_elements = [atom["element"] for atom in parsed["atoms"]]
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        _heavy_graph(rd_elements, rd_bonds),
        _heavy_graph(lig_elements, parsed["bonds"]),
        node_match=lambda left, right: left == right,
    )
    try:
        rd_to_lig = next(matcher.isomorphisms_iter())
    except StopIteration as exc:
        raise ValueError("LigParGen and RDKit heavy-atom graphs are not isomorphic.") from exc

    rd_adjacency = {index: set() for index in range(len(rd_elements))}
    lig_adjacency = {index: set() for index in range(len(lig_elements))}
    for left, right in rd_bonds:
        rd_adjacency[left].add(right)
        rd_adjacency[right].add(left)
    for left, right in parsed["bonds"]:
        lig_adjacency[left].add(right)
        lig_adjacency[right].add(left)
    for rd_heavy, lig_heavy in list(rd_to_lig.items()):
        rd_hydrogens = sorted(
            index for index in rd_adjacency[rd_heavy] if rd_elements[index] == "H"
        )
        lig_hydrogens = sorted(
            index for index in lig_adjacency[lig_heavy] if lig_elements[index] == "H"
        )
        if len(rd_hydrogens) != len(lig_hydrogens):
            raise ValueError("Hydrogen counts differ after heavy-atom graph mapping.")
        rd_to_lig.update(zip(rd_hydrogens, lig_hydrogens))
    if len(rd_to_lig) != molecule.GetNumAtoms():
        raise ValueError("LigParGen/RDKit graph mapping did not cover every atom.")
    return {lig: rd for rd, lig in rd_to_lig.items()}


def map_ligpargen_to_rdkit(smiles: str, parsed: dict[str, Any]) -> dict[int, int]:
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return map_ligpargen_to_molecule(molecule, parsed)


def _read_xpoly_classes(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    rows.sort(key=lambda row: int(row["atom_index_zero_based"]))
    return rows


def _canonical_pair(values: Iterable[int]) -> tuple[int, int]:
    left, right = tuple(int(value) for value in values)
    return min(left, right), max(left, right)


def build_audit(
    *,
    smiles: str,
    ligpargen_itp: Path,
    ligpargen_log: Path,
    typed_atoms: Path,
    gromacs_ffbonded: Path,
    target_central_bonds: list[tuple[int, int]],
    user_net_charge: int | None = None,
) -> dict[str, Any]:
    parsed = parse_ligpargen_itp(ligpargen_itp)
    lig_to_rd = map_ligpargen_to_rdkit(smiles, parsed)
    xpoly_rows = _read_xpoly_classes(typed_atoms)
    if len(xpoly_rows) != len(parsed["atoms"]):
        raise ValueError("CrossParGen and LigParGen atom counts differ.")
    rb_rows = parse_gromacs_rb_rows(gromacs_ffbonded)
    target_centers = {_canonical_pair(values) for values in target_central_bonds}

    atom_map = []
    lig_class_by_rd: dict[int, str] = {}
    for atom in parsed["atoms"]:
        rd_index = lig_to_rd[atom["index"]]
        CrossParGen = xpoly_rows[rd_index]
        lig_class_by_rd[rd_index] = atom["class"]
        atom_map.append(
            {
                "ligpargen_index_zero_based": atom["index"],
                "rdkit_xpoly_index_zero_based": rd_index,
                "element": atom["element"],
                "ligpargen_name": atom["name"],
                "ligpargen_type": atom["type"],
                "ligpargen_bonded_class": atom["class"],
                "xpoly_type": CrossParGen["active_type"],
                "xpoly_bonded_class": CrossParGen["gromacs_bonded_class"],
            }
        )
    atom_map.sort(key=lambda row: row["rdkit_xpoly_index_zero_based"])

    torsions = []
    for term in parsed["propers"]:
        rd_atoms = tuple(lig_to_rd[index] for index in term["atoms"])
        center = _canonical_pair(rd_atoms[1:3])
        if center not in target_centers:
            continue
        lig_classes = tuple(parsed["atoms"][index]["class"] for index in term["atoms"])
        xpoly_classes = tuple(
            xpoly_rows[index]["gromacs_bonded_class"] for index in rd_atoms
        )
        native, candidates = resolve_gromacs_rb(xpoly_classes, rb_rows)
        native_delta = (
            max(
                abs(float(left) - float(right))
                for left, right in zip(native.coefficients, term["parameters"])
            )
            if native
            else None
        )
        torsions.append(
            {
                "ligpargen_atoms_zero_based": list(term["atoms"]),
                "xpoly_atoms_zero_based": list(rd_atoms),
                "central_bond_xpoly_zero_based": list(center),
                "ligpargen_classes": " ".join(lig_classes),
                "xpoly_classes": " ".join(xpoly_classes),
                "ligpargen_rb_kj_mol": list(term["parameters"]),
                "native_gromacs_selected_line": native.line_number if native else None,
                "native_gromacs_pattern": " ".join(native.classes) if native else None,
                "native_gromacs_rb_kj_mol": list(native.coefficients) if native else None,
                "native_gromacs_max_abs_delta_kj_mol": native_delta,
                "native_gromacs_candidate_lines": [row.line_number for row in candidates],
                "parameter_source": (
                    "native_gromacs_parameter"
                    if native_delta is not None and native_delta <= 1.0e-3
                    else "ligpargen_boss_candidate"
                ),
            }
        )

    pairs = []
    hoco_pairs = []
    for lig_pair in parsed["pairs"]:
        rd_pair = _canonical_pair(lig_to_rd[index] for index in lig_pair)
        classes = tuple(xpoly_rows[index]["gromacs_bonded_class"] for index in rd_pair)
        record = {
            "ligpargen_atoms_zero_based": list(lig_pair),
            "xpoly_atoms_zero_based": list(rd_pair),
            "xpoly_classes": " ".join(classes),
        }
        pairs.append(record)
        if set(classes) == {"HO", "OS"}:
            hoco_pairs.append(record)

    log_text = ligpargen_log.read_text(encoding="utf-8", errors="ignore")
    warnings = [line.strip() for line in log_text.splitlines() if "WARNING" in line]
    charge_sum = sum(float(atom["charge"]) for atom in parsed["atoms"])
    expected_charge = float(user_net_charge) if user_net_charge is not None else charge_sum
    return {
        "phase": "ligpargen_junction_parameter_audit",
        "created_at": utc_timestamp(),
        "accepted_for_direct_installation": False,
        "smiles": smiles,
        "sources": {
            "ligpargen_itp": str(ligpargen_itp.resolve()),
            "ligpargen_log": str(ligpargen_log.resolve()),
            "xpoly_typed_atoms": str(typed_atoms.resolve()),
            "gromacs_ffbonded": str(gromacs_ffbonded.resolve()),
        },
        "ligpargen_charge_sum": charge_sum,
        "ligpargen_warnings": warnings,
        "charge_assignment": {
            "source": (
                "user_explicit_net_charge"
                if user_net_charge is not None
                else "not_recorded_by_audit_caller"
            ),
            "user_net_charge": user_net_charge,
            "note": (
                "LigParGen's internal auto-detection message is informational when the "
                "user explicitly supplies the authoritative molecular charge."
            ),
        },
        "atom_map": atom_map,
        "target_central_bonds_xpoly_zero_based": [list(values) for values in sorted(target_centers)],
        "target_torsion_occurrences": torsions,
        "pairs_14": pairs,
        "hoco_14_pairs": hoco_pairs,
        "checks": {
            "atom_graph_isomorphic": True,
            "charge_sum_matches_expected_charge": abs(charge_sum - expected_charge) <= 1.0e-6,
            "all_target_centers_have_torsions": all(
                any(tuple(term["central_bond_xpoly_zero_based"]) == center for term in torsions)
                for center in target_centers
            ),
            "ligpargen_contains_hoco_14_pair": bool(hoco_pairs),
            "qm_profile_validation_required": True,
        },
        "decision": (
            "LigParGen/BOSS values are independent OPLS-AA candidates only. Preserve CrossParGen RESP "
            "charges and require QM-profile validation before installing any bonded term or pair policy."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit LigParGen junction torsions and 1-4 pairs.")
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--ligpargen-itp", type=Path, required=True)
    parser.add_argument("--ligpargen-log", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--gromacs-ffbonded", type=Path, required=True)
    parser.add_argument(
        "--target-central-bond", nargs=2, type=int, action="append", required=True,
        metavar=("ATOM_I", "ATOM_J"), help="Zero-based CrossParGen/RDKit atom indices.",
    )
    parser.add_argument(
        "--user-net-charge",
        type=int,
        help="Authoritative integer molecular charge explicitly supplied to LigParGen.",
    )
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = build_audit(
        smiles=args.smiles,
        ligpargen_itp=args.ligpargen_itp,
        ligpargen_log=args.ligpargen_log,
        typed_atoms=args.typed_atoms,
        gromacs_ffbonded=args.gromacs_ffbonded,
        target_central_bonds=[tuple(values) for values in args.target_central_bond],
        user_net_charge=args.user_net_charge,
    )
    write_json(args.out_json, audit)
    print(json.dumps(audit["checks"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
