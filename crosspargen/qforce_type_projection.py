from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


def _gromacs_type_classes(path: Path) -> dict[str, str]:
    classes: dict[str, str] = {}
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if section == "atomtypes" and line:
            fields = line.split()
            if len(fields) >= 2:
                classes[fields[0]] = fields[1]
    return classes


def project_foyer_types_for_qforce(
    foyer_types_csv: Path,
    ffnonbonded: Path,
    out_csv: Path,
) -> dict[str, Any]:
    with foyer_types_csv.open(newline="", encoding="utf-8") as handle:
        input_rows = list(csv.DictReader(handle))
    classes = _gromacs_type_classes(ffnonbonded)
    rows: list[dict[str, Any]] = []
    missing: list[str] = []
    for expected_index, row in enumerate(input_rows):
        index = int(row["idx"])
        atom_type = str(row["type"])
        bonded_class = classes.get(atom_type)
        if bonded_class is None:
            missing.append(atom_type)
        rows.append(
            {
                "atom_index_zero_based": index,
                "atom_name": row["name"],
                "atomic_number": int(row["atomic_number"]),
                "active_type": atom_type,
                "gromacs_bonded_class": bonded_class or "",
                "sequential_input_order": index == expected_index,
            }
        )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else [])
        if rows:
            writer.writeheader()
            writer.writerows(rows)
    checks = {
        "nonempty_atom_table": bool(rows),
        "sequential_atom_order": all(row["sequential_input_order"] for row in rows),
        "all_types_have_exact_gromacs_rows": not missing,
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "qforce_foyer_to_gromacs_type_projection",
        "foyer_types_csv": str(foyer_types_csv),
        "ffnonbonded": str(ffnonbonded),
        "out_csv": str(out_csv),
        "atom_count": len(rows),
        "missing_gromacs_atom_types": sorted(set(missing)),
        "checks": checks,
        "accepted": all(checks.values()),
    }


def project_ordered_types_for_qforce(
    ordered_types: Path,
    xyz: Path,
    ffnonbonded: Path,
    out_csv: Path,
) -> dict[str, Any]:
    from rdkit.Chem import GetPeriodicTable

    atom_types = [
        line.strip().split()[0]
        for line in ordered_types.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith(("#", ";"))
    ]
    xyz_lines = xyz.read_text(encoding="utf-8").splitlines()
    atom_count = int(xyz_lines[0].strip())
    atom_rows = [line.split() for line in xyz_lines[2 : 2 + atom_count]]
    classes = _gromacs_type_classes(ffnonbonded)
    periodic_table = GetPeriodicTable()
    rows: list[dict[str, Any]] = []
    missing: list[str] = []
    for index, (atom_type, atom_row) in enumerate(zip(atom_types, atom_rows)):
        bonded_class = classes.get(atom_type)
        if bonded_class is None:
            missing.append(atom_type)
        symbol = atom_row[0]
        rows.append(
            {
                "atom_index_zero_based": index,
                "atom_name": f"{symbol}{index + 1}",
                "atomic_number": int(periodic_table.GetAtomicNumber(symbol)),
                "active_type": atom_type,
                "gromacs_bonded_class": bonded_class or "",
                "sequential_input_order": True,
            }
        )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else [])
        if rows:
            writer.writeheader()
            writer.writerows(rows)
    checks = {
        "xyz_atom_rows_exact": len(atom_rows) == atom_count,
        "ordered_type_count_matches_xyz": len(atom_types) == atom_count,
        "output_row_count_matches_xyz": len(rows) == atom_count,
        "all_types_have_exact_gromacs_rows": not missing,
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "qforce_ordered_type_to_gromacs_class_projection",
        "ordered_types": str(ordered_types),
        "xyz": str(xyz),
        "ffnonbonded": str(ffnonbonded),
        "out_csv": str(out_csv),
        "atom_count": atom_count,
        "missing_gromacs_atom_types": sorted(set(missing)),
        "checks": checks,
        "accepted": all(checks.values()),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Project Foyer types to exact GROMACS rows for a Q-Force probe."
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--foyer-types-csv", type=Path)
    source.add_argument("--ordered-types", type=Path)
    parser.add_argument("--xyz", type=Path)
    parser.add_argument("--ffnonbonded", type=Path, required=True)
    parser.add_argument("--out-csv", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    if args.ordered_types is not None:
        if args.xyz is None:
            parser.error("--xyz is required with --ordered-types")
        audit = project_ordered_types_for_qforce(
            args.ordered_types, args.xyz, args.ffnonbonded, args.out_csv
        )
    else:
        audit = project_foyer_types_for_qforce(
            args.foyer_types_csv, args.ffnonbonded, args.out_csv
        )
    write_json(args.out_json, audit)
    print(json.dumps({"accepted": audit["accepted"], "atom_count": audit["atom_count"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
