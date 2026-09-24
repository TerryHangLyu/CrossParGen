from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any, Iterable

from rdkit import Chem

from .audit import utc_timestamp, write_json
from .gromacs_qm_torsion_fit import _pairs14, _propers


def _canonical_quartet(values: Iterable[int]) -> tuple[int, int, int, int]:
    quartet = tuple(int(value) for value in values)
    if len(quartet) != 4:
        raise ValueError("A proper occurrence must contain four atom indices.")
    return min(quartet, tuple(reversed(quartet)))


def _canonical_pair(values: Iterable[int]) -> tuple[int, int]:
    left, right = tuple(int(value) for value in values)
    return min(left, right), max(left, right)


def parse_acpype_opls_itp(path: Path) -> dict[str, Any]:
    atoms: list[dict[str, Any]] = []
    pairs: list[tuple[int, int]] = []
    periodic: dict[tuple[int, int, int, int], list[tuple[float, float, int]]] = {}
    section = ""
    proper_block = False
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.strip()
        if stripped.startswith("[ dihedrals ]"):
            section = "dihedrals"
            proper_block = "improper" not in stripped.lower()
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip().lower()
            proper_block = False
            continue
        pieces = raw.split(";", 1)
        data = pieces[0].strip()
        comment = pieces[1].strip() if len(pieces) == 2 else ""
        if not data:
            continue
        fields = data.split()
        if section == "atoms" and len(fields) >= 8:
            atoms.append(
                {
                    "index_zero_based": int(fields[0]) - 1,
                    "type": fields[1],
                    "name": fields[4],
                    "charge": float(fields[6]),
                    "mass": float(fields[7]),
                }
            )
        elif section == "pairs" and len(fields) >= 3:
            pairs.append(_canonical_pair((int(fields[0]) - 1, int(fields[1]) - 1)))
        elif section == "dihedrals" and proper_block and len(fields) >= 5:
            if int(fields[4]) != 9:
                continue
            key = _canonical_quartet(int(value) - 1 for value in fields[:4])
            parameter_fields = fields[5:8]
            if len(parameter_fields) < 3:
                parameter_fields = comment.split()[:3]
            if len(parameter_fields) < 3:
                raise ValueError(
                    f"ACPYPE proper has no explicit or annotated parameters: {raw}"
                )
            periodic.setdefault(key, []).append(
                (
                    float(parameter_fields[0]),
                    float(parameter_fields[1]),
                    int(parameter_fields[2]),
                )
            )
    return {"atoms": atoms, "pairs": sorted(set(pairs)), "periodic": periodic}


def build_acpype_opls_candidate_audit(
    *,
    smiles: str,
    acpype_itp: Path,
    typed_atoms: Path,
    target_central_bonds: list[tuple[int, int]],
) -> dict[str, Any]:
    parsed = parse_acpype_opls_itp(acpype_itp)
    with typed_atoms.open(encoding="utf-8", newline="") as handle:
        typed = sorted(
            csv.DictReader(handle), key=lambda row: int(row["atom_index_zero_based"])
        )
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if molecule.GetNumAtoms() != len(parsed["atoms"]) or len(typed) != len(parsed["atoms"]):
        raise ValueError("ACPYPE, RDKit, and CrossParGen atom counts differ.")
    expected_names = [row.get("atom_name") or f"{row['element']}{index + 1}" for index, row in enumerate(typed)]
    observed_names = [row["name"] for row in parsed["atoms"]]
    target_centers = {_canonical_pair(values) for values in target_central_bonds}
    expected_occurrences = {
        _canonical_quartet(quartet)
        for quartet in _propers(molecule)
        if _canonical_pair(quartet[1:3]) in target_centers
    }
    candidate_occurrences = []
    for quartet, terms in sorted(parsed["periodic"].items()):
        if _canonical_pair(quartet[1:3]) not in target_centers:
            continue
        candidate_occurrences.append(
            {
                "xpoly_atoms_zero_based": list(quartet),
                "central_bond_xpoly_zero_based": list(_canonical_pair(quartet[1:3])),
                "periodic_terms": [
                    {
                        "phase_degrees": phase,
                        "force_constant_kj_mol": force,
                        "multiplicity": multiplicity,
                    }
                    for phase, force, multiplicity in terms
                ],
                "parameter_source": "acpype_experimental_gaff2_to_opls_candidate",
            }
        )
    observed_occurrences = {
        tuple(row["xpoly_atoms_zero_based"]) for row in candidate_occurrences
    }
    graph_pairs = {_canonical_pair(values) for values in _pairs14(molecule)}
    acpype_pairs = set(parsed["pairs"])
    unresolved_types = [
        {"atom_index_zero_based": row["index_zero_based"], "atom_name": row["name"]}
        for row in parsed["atoms"]
        if row["type"] == "opls_x"
    ]
    checks = {
        "atom_names_match_xpoly_order": observed_names == expected_names,
        "all_target_occurrences_have_periodic_terms": expected_occurrences == observed_occurrences,
        "pairs_match_graph_derived_1_4_set": acpype_pairs == graph_pairs,
        "no_unresolved_acpype_opls_atom_types": not unresolved_types,
    }
    return {
        "phase": "acpype_experimental_opls_candidate_audit",
        "created_at": utc_timestamp(),
        "accepted_for_direct_installation": False,
        "smiles": smiles,
        "source": str(acpype_itp.resolve()),
        "parameter_source": "ACPYPE experimental GAFF2-to-OPLS conversion",
        "target_central_bonds_xpoly_zero_based": [list(values) for values in sorted(target_centers)],
        "periodic_candidate_occurrences": candidate_occurrences,
        "expected_target_occurrence_count": len(expected_occurrences),
        "observed_target_occurrence_count": len(observed_occurrences),
        "unresolved_opls_atom_types": unresolved_types,
        "charge_sum_in_acpype_output": sum(row["charge"] for row in parsed["atoms"]),
        "pairs_only_in_acpype": [list(values) for values in sorted(acpype_pairs - graph_pairs)],
        "pairs_missing_from_acpype": [list(values) for values in sorted(graph_pairs - acpype_pairs)],
        "checks": checks,
        "qm_profile_validation_required": True,
        "decision": (
            "Use only the explicit target periodic terms as candidates while retaining "
            "CrossParGen RESP charges, atom types, nonbonded terms, and graph-derived 1-4 pairs."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit an ACPYPE experimental OPLS candidate.")
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--acpype-itp", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--target-central-bond", nargs=2, type=int, action="append", required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = build_acpype_opls_candidate_audit(
        smiles=args.smiles,
        acpype_itp=args.acpype_itp,
        typed_atoms=args.typed_atoms,
        target_central_bonds=[tuple(values) for values in args.target_central_bond],
    )
    write_json(args.out_json, audit)
    print(json.dumps(audit["checks"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
