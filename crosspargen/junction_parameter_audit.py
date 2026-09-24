from __future__ import annotations

import argparse
import csv
import json
from collections import deque
from pathlib import Path
from typing import Any, Iterable

from .audit import utc_timestamp, write_json
from .bonded_parameter_resolution import canonical_types
from .clp_ionic_parameter_layer import (
    ANGLES,
    BONDS,
    FOURIER_DIHEDRALS,
    PYRIDINIUM_SOURCE_DOI,
    SOURCE_DOI,
)


PROVENANCE = {
    "native_oplsaa",
    "native_clp",
    "chemically_equivalent_analogue",
    "qm_fitted",
    "qm_fitting_required",
}


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _parse_topology(path: Path) -> dict[str, Any]:
    section = ""
    atoms: dict[int, dict[str, Any]] = {}
    interactions: dict[str, list[dict[str, Any]]] = {
        "bonds": [], "pairs": [], "angles": [], "propers": [], "impropers": []
    }
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8", errors="ignore").splitlines(), start=1
    ):
        stripped = raw.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip().lower()
            continue
        body = raw.split(";", 1)[0].strip()
        if not body or body.startswith("#"):
            continue
        fields = body.split()
        try:
            if section == "atoms" and len(fields) >= 8:
                atom_id = int(fields[0])
                atoms[atom_id] = {
                    "atom_id": atom_id,
                    "atom_type": fields[1],
                    "residue_number": int(fields[2]),
                    "residue_name": fields[3],
                    "atom_name": fields[4],
                    "charge": float(fields[6]),
                    "mass": float(fields[7]),
                    "topology_line": line_number,
                }
            elif section == "bonds" and len(fields) >= 3:
                interactions["bonds"].append(
                    {"atoms": [int(fields[0]), int(fields[1])], "function": int(fields[2]),
                     "raw_parameters": fields[3:], "topology_line": line_number}
                )
            elif section == "pairs" and len(fields) >= 3:
                interactions["pairs"].append(
                    {"atoms": [int(fields[0]), int(fields[1])], "function": int(fields[2]),
                     "raw_parameters": fields[3:], "topology_line": line_number}
                )
            elif section == "angles" and len(fields) >= 4:
                interactions["angles"].append(
                    {"atoms": [int(value) for value in fields[:3]], "function": int(fields[3]),
                     "raw_parameters": fields[4:], "topology_line": line_number}
                )
            elif section == "dihedrals" and len(fields) >= 5:
                row = {
                    "atoms": [int(value) for value in fields[:4]],
                    "function": int(fields[4]),
                    "raw_parameters": fields[5:],
                    "topology_line": line_number,
                }
                is_improper = any("improper" in value.lower() for value in fields[5:])
                interactions["impropers" if is_improper else "propers"].append(row)
        except ValueError:
            continue
    return {"atoms": atoms, **interactions}


def _type_classes(path: Path) -> dict[str, str]:
    classes: dict[str, str] = {}
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        body = raw.split(";", 1)[0].strip()
        if body.startswith("[") and body.endswith("]"):
            section = body.strip("[]").strip().lower()
            continue
        if section == "atomtypes" and body:
            fields = body.split()
            if len(fields) >= 2:
                classes[fields[0]] = fields[1]
    return classes


def _graph(bonds: Iterable[dict[str, Any]]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for row in bonds:
        left, right = row["atoms"]
        graph.setdefault(left, set()).add(right)
        graph.setdefault(right, set()).add(left)
    return graph


def _distances(graph: dict[int, set[int]], starts: Iterable[int]) -> dict[int, int]:
    result: dict[int, int] = {}
    queue: deque[int] = deque()
    for atom_id in starts:
        result[atom_id] = 0
        queue.append(atom_id)
    while queue:
        current = queue.popleft()
        for neighbor in graph.get(current, set()):
            if neighbor not in result:
                result[neighbor] = result[current] + 1
                queue.append(neighbor)
    return result


def _single_source_distances(graph: dict[int, set[int]], start: int) -> dict[int, int]:
    return _distances(graph, [start])


def _defaults(path: Path) -> dict[str, Any]:
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        body = raw.split(";", 1)[0].strip()
        if body.startswith("[") and body.endswith("]"):
            section = body.strip("[]").strip().lower()
            continue
        if section == "defaults" and body:
            fields = body.split()
            if len(fields) >= 5:
                return {
                    "nbfunc": int(fields[0]),
                    "combination_rule": int(fields[1]),
                    "generate_pairs": fields[2],
                    "fudge_lj": float(fields[3]),
                    "fudge_qq": float(fields[4]),
                    "raw": body,
                }
    raise ValueError(f"No [ defaults ] row found in {path}")


def _accepted_qm_classes(angle_audit: Path | None, torsion_audits: list[Path]) -> set[tuple[str, tuple[str, ...]]]:
    accepted: set[tuple[str, tuple[str, ...]]] = set()
    if angle_audit and angle_audit.exists():
        data = json.loads(angle_audit.read_text(encoding="utf-8"))
        if data.get("accepted"):
            accepted.add(("angle", canonical_types("CO CT XINA".split())))
    for path in torsion_audits:
        if not path.exists():
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        if not data.get("accepted"):
            continue
        for value in data.get("target_class_tuples", []):
            accepted.add(("proper", canonical_types(str(value).split())))
    return accepted


def _source_for_interaction(
    kind: str,
    classes: tuple[str, ...],
    missing: set[tuple[str, tuple[str, ...]]],
    accepted_qm: set[tuple[str, tuple[str, ...]]],
) -> tuple[str, str]:
    canonical = canonical_types(classes)
    key = (kind, canonical)
    if kind == "improper":
        return "native_oplsaa", "GROMACS improper macro; CrossParGen graph-generated assignment"
    if key in accepted_qm:
        return "qm_fitted", "accepted reduced-model QM scan and fit"
    if key in missing:
        return "qm_fitting_required", "active grompp missing class; no accepted fit yet"
    clp_rows: set[tuple[str, tuple[str, ...]]] = {
        ("bond", canonical_types(row[:2])) for row in BONDS
    } | {
        ("angle", canonical_types(row[:3])) for row in ANGLES
    } | {
        ("proper", canonical_types(row[:4])) for row in FOURIER_DIHEDRALS
    }
    if key in clp_rows:
        doi = PYRIDINIUM_SOURCE_DOI if "XPYN" in classes else SOURCE_DOI
        return "native_clp", f"CL&P {doi} exact bonded-class row"
    if any(value.startswith("XI") for value in classes):
        return "qm_fitting_required", "mixed CL&P/OPLS junction class without exact accepted source"
    return "native_oplsaa", "resolved by generated GROMACS OPLS-AA parameter set"


def _row_for_interaction(
    kind: str,
    row: dict[str, Any],
    atoms: dict[int, dict[str, Any]],
    classes_by_type: dict[str, str],
    distance: dict[int, int],
    special_edges: set[frozenset[int]],
    missing: set[tuple[str, tuple[str, ...]]],
    accepted_qm: set[tuple[str, tuple[str, ...]]],
) -> dict[str, Any]:
    atom_ids = row["atoms"]
    classes = tuple(classes_by_type[atoms[index]["atom_type"]] for index in atom_ids)
    source, detail = _source_for_interaction(kind, classes, missing, accepted_qm)
    edges = {frozenset((atom_ids[index], atom_ids[index + 1])) for index in range(len(atom_ids) - 1)}
    return {
        "topology_line": row["topology_line"],
        "atom_ids": " ".join(map(str, atom_ids)),
        "atom_labels": " | ".join(
            f"{atoms[index]['residue_name']}:{atoms[index]['atom_name']}" for index in atom_ids
        ),
        "atom_types": " ".join(atoms[index]["atom_type"] for index in atom_ids),
        "bonded_classes": " ".join(classes),
        "canonical_bonded_classes": " ".join(canonical_types(classes)),
        "function": row["function"],
        "raw_parameters": " ".join(row["raw_parameters"]),
        "minimum_graph_distance_to_junction": min(distance[index] for index in atom_ids),
        "maximum_graph_distance_to_junction": max(distance[index] for index in atom_ids),
        "crosses_special_bond": bool(edges & special_edges),
        "parameter_source": source,
        "parameter_source_detail": detail,
    }


def build_junction_parameter_audit(
    topology: Path,
    ffnonbonded: Path,
    forcefield_itp: Path,
    specbond_check_csv: Path,
    missing_parameter_audit: Path,
    out_dir: Path,
    radius: int = 4,
    angle_qm_audit: Path | None = None,
    torsion_qm_audits: list[Path] | None = None,
) -> dict[str, Any]:
    parsed = _parse_topology(topology)
    atoms = parsed["atoms"]
    classes_by_type = _type_classes(ffnonbonded)
    specbonds = [row for row in _read_csv(specbond_check_csv) if row.get("bond_written") == "True"]
    special_edges = {
        frozenset((int(row["topology_polymer_atom_id"]), int(row["topology_linker_atom_id"])))
        for row in specbonds
    }
    anchors = sorted({value for edge in special_edges for value in edge})
    graph = _graph(parsed["bonds"])
    distance = _distances(graph, anchors)
    local_atoms = {atom_id for atom_id, value in distance.items() if value <= radius}

    missing_data = json.loads(missing_parameter_audit.read_text(encoding="utf-8"))
    kind_names = {"Angle": "angle", "Ryckaert-Bell.": "proper", "Periodic": "proper", "Bond": "bond"}
    missing = {
        (
            kind_names[str(row["interaction"])],
            canonical_types(str(row["canonical_bonded_type_tuple"]).split()),
        )
        for row in missing_data.get("canonical_missing_parameters", [])
    }
    accepted_qm = _accepted_qm_classes(angle_qm_audit, torsion_qm_audits or [])

    atom_rows: list[dict[str, Any]] = []
    for atom_id in sorted(local_atoms):
        atom = atoms[atom_id]
        atom_type = atom["atom_type"]
        type_source = "native_clp" if atom_type.startswith("xpoly_clp_") else "native_oplsaa"
        charge_model = (
            "branch_state_003_resp_whole_reacted_model"
            if atom["residue_name"].startswith("B") or atom["residue_name"] == "XLK"
            else "cu_state_constrained_resp"
        )
        atom_rows.append(
            {
                **atom,
                "bonded_class": classes_by_type[atom_type],
                "graph_distance_to_junction": distance[atom_id],
                "atom_type_parameter_source": type_source,
                "charge_parameter_source": "qm_fitted",
                "charge_model": charge_model,
            }
        )

    output_rows: dict[str, list[dict[str, Any]]] = {}
    for plural, kind in (("bonds", "bond"), ("angles", "angle"), ("propers", "proper"), ("impropers", "improper")):
        rows = []
        for row in parsed[plural]:
            if all(index in local_atoms for index in row["atoms"]):
                rows.append(
                    _row_for_interaction(
                        kind, row, atoms, classes_by_type, distance, special_edges,
                        missing, accepted_qm,
                    )
                )
        output_rows[plural] = rows

    pair_rows: list[dict[str, Any]] = []
    edge_list = [tuple(edge) for edge in special_edges]
    distance_cache: dict[int, dict[int, int]] = {}
    for row in parsed["pairs"]:
        left, right = row["atoms"]
        if left not in local_atoms or right not in local_atoms:
            continue
        distance_cache.setdefault(left, _single_source_distances(graph, left))
        shortest = distance_cache[left].get(right)
        crosses = False
        for first, second in edge_list:
            d_left = distance_cache[left]
            d_second = distance_cache.setdefault(second, _single_source_distances(graph, second))
            d_first = distance_cache.setdefault(first, _single_source_distances(graph, first))
            if shortest is not None and (
                d_left.get(first, 10**9) + 1 + d_second.get(right, 10**9) == shortest
                or d_left.get(second, 10**9) + 1 + d_first.get(right, 10**9) == shortest
            ):
                crosses = True
                break
        pair_rows.append(
            {
                "topology_line": row["topology_line"],
                "atom_ids": f"{left} {right}",
                "atom_labels": f"{atoms[left]['residue_name']}:{atoms[left]['atom_name']} | {atoms[right]['residue_name']}:{atoms[right]['atom_name']}",
                "atom_types": f"{atoms[left]['atom_type']} {atoms[right]['atom_type']}",
                "function": row["function"],
                "crosses_special_bond": crosses,
                "parameter_source": "native_oplsaa",
                "parameter_source_detail": "generated under the unified GROMACS [ defaults ] 1-4 convention",
            }
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    files = {
        "atoms": out_dir / "junction_atoms_and_charges.csv",
        "bonds": out_dir / "junction_bonds.csv",
        "angles": out_dir / "junction_angles.csv",
        "propers": out_dir / "junction_propers.csv",
        "impropers": out_dir / "junction_impropers.csv",
        "pairs": out_dir / "junction_14_pairs.csv",
    }
    _write_csv(files["atoms"], atom_rows)
    for name in ("bonds", "angles", "propers", "impropers"):
        _write_csv(files[name], output_rows[name])
    _write_csv(files["pairs"], pair_rows)

    all_interactions = sum(output_rows.values(), [])
    unresolved = [row for row in all_interactions if row["parameter_source"] == "qm_fitting_required"]
    source_counts: dict[str, int] = {}
    for row in all_interactions:
        source = str(row["parameter_source"])
        source_counts[source] = source_counts.get(source, 0) + 1
    defaults = _defaults(forcefield_itp)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "oplsaa_clp_reacted_junction_parameter_audit",
        "topology": str(topology),
        "junction_radius_bonds": radius,
        "special_bonds": [sorted(edge) for edge in special_edges],
        "local_atom_count": len(atom_rows),
        "interaction_counts": {name: len(rows) for name, rows in output_rows.items()},
        "local_14_pair_count": len(pair_rows),
        "junction_crossing_14_pair_count": sum(bool(row["crosses_special_bond"]) for row in pair_rows),
        "parameter_source_counts": source_counts,
        "unresolved_interaction_count": len(unresolved),
        "unresolved_canonical_classes": sorted(
            {row["canonical_bonded_classes"] for row in unresolved}
        ),
        "charge_policy": "whole reacted-model constrained RESP for B*/XLK; constrained CU-state RESP for adjacent ordinary residues; no implicit 0.8 scaling",
        "defaults": defaults,
        "outputs": {name: str(path) for name, path in files.items()},
        "allowed_provenance_classes": sorted(PROVENANCE),
        "all_atoms_classified": all(
            row["atom_type_parameter_source"] in PROVENANCE
            and row["charge_parameter_source"] in PROVENANCE
            for row in atom_rows
        ),
        "all_interactions_classified": all(
            row["parameter_source"] in PROVENANCE for row in all_interactions
        ),
        "accepted": len(unresolved) == 0,
    }
    write_json(out_dir / "junction_parameter_audit.json", audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit a real reacted OPLS-AA/CL&P junction.")
    parser.add_argument("--topology", type=Path, required=True)
    parser.add_argument("--ffnonbonded", type=Path, required=True)
    parser.add_argument("--forcefield-itp", type=Path, required=True)
    parser.add_argument("--specbond-check-csv", type=Path, required=True)
    parser.add_argument("--missing-parameter-audit", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--radius", type=int, default=4)
    parser.add_argument("--angle-qm-audit", type=Path)
    parser.add_argument("--torsion-qm-audit", type=Path, action="append", default=[])
    args = parser.parse_args()
    audit = build_junction_parameter_audit(
        topology=args.topology,
        ffnonbonded=args.ffnonbonded,
        forcefield_itp=args.forcefield_itp,
        specbond_check_csv=args.specbond_check_csv,
        missing_parameter_audit=args.missing_parameter_audit,
        out_dir=args.out_dir,
        radius=args.radius,
        angle_qm_audit=args.angle_qm_audit,
        torsion_qm_audits=args.torsion_qm_audit,
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
