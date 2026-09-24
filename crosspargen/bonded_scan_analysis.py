from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


HARTREE_TO_KJ_MOL = 2625.4996394799


def parse_orca_relaxed_scan(
    output: Path,
    *,
    expected_steps: int | None = None,
    expected_kind: str | None = None,
) -> dict[str, Any]:
    text = output.read_text(encoding="utf-8", errors="ignore")
    step_pattern = re.compile(
        r"RELAXED SURFACE SCAN STEP\s+(\d+).*?"
        r"(Dihedral|Angle)\s*\(([^)]+)\)\s*:\s*(-?\d+(?:\.\d+)?)",
        flags=re.DOTALL,
    )
    matches = list(step_pattern.finditer(text))
    rows: list[dict[str, Any]] = []
    for index, match in enumerate(matches):
        end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        block = text[match.start() : end]
        energies = [
            float(value)
            for value in re.findall(
                r"FINAL SINGLE POINT ENERGY\s+(-?\d+(?:\.\d+)?)", block
            )
        ]
        rows.append(
            {
                "step": int(match.group(1)),
                "coordinate_kind": match.group(2).lower(),
                "atom_indices_zero_based": [
                    int(value.strip()) for value in match.group(3).split(",")
                ],
                "target_value_degrees": float(match.group(4)),
                "energy_hartree": energies[-1] if energies else None,
                "energy_evaluation_count": len(energies),
                "optimization_converged": (
                    "THE OPTIMIZATION HAS CONVERGED" in block
                    and "THE OPTIMIZATION DID NOT CONVERGE" not in block
                ),
            }
        )
    complete_rows = [row for row in rows if row["energy_hartree"] is not None]
    minimum = min(
        (float(row["energy_hartree"]) for row in complete_rows), default=None
    )
    for row in rows:
        row["relative_qm_energy_kj_mol"] = (
            (float(row["energy_hartree"]) - minimum) * HARTREE_TO_KJ_MOL
            if minimum is not None and row["energy_hartree"] is not None
            else None
        )
    normal = "ORCA TERMINATED NORMALLY" in text
    step_numbers = [int(row["step"]) for row in rows]
    sequential_steps = step_numbers == list(range(1, len(rows) + 1))
    target_values = [float(row["target_value_degrees"]) for row in rows]
    unique_targets = len(set(target_values)) == len(target_values)
    coordinate_kinds = {str(row["coordinate_kind"]) for row in rows}
    atom_quartets = {
        tuple(int(value) for value in row["atom_indices_zero_based"])
        for row in rows
    }
    expected_step_count_met = expected_steps is None or len(rows) == expected_steps
    expected_kind_met = expected_kind is None or coordinate_kinds == {expected_kind}
    return {
        "created_at": utc_timestamp(),
        "phase": "orca_relaxed_scan_analysis",
        "output": str(output),
        "terminated_normally": normal,
        "step_count": len(rows),
        "completed_energy_count": len(complete_rows),
        "converged_step_count": sum(row["optimization_converged"] for row in rows),
        "minimum_energy_hartree": minimum,
        "expected_step_count": expected_steps,
        "expected_step_count_met": expected_step_count_met,
        "expected_coordinate_kind": expected_kind,
        "expected_coordinate_kind_met": expected_kind_met,
        "sequential_step_numbers": sequential_steps,
        "unique_target_values": unique_targets,
        "consistent_scanned_atoms": len(atom_quartets) == 1,
        "steps": rows,
        "accepted": bool(rows)
        and normal
        and len(complete_rows) == len(rows)
        and all(row["optimization_converged"] for row in rows)
        and expected_step_count_met
        and expected_kind_met
        and sequential_steps
        and unique_targets
        and len(atom_quartets) == 1,
    }


def write_scan_analysis(audit: dict[str, Any], out_json: Path, out_csv: Path) -> None:
    write_json(out_json, audit)
    fields = [
        "step",
        "coordinate_kind",
        "atom_indices_zero_based",
        "target_value_degrees",
        "energy_hartree",
        "relative_qm_energy_kj_mol",
        "energy_evaluation_count",
        "optimization_converged",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in audit["steps"]:
            output_row = dict(row)
            output_row["atom_indices_zero_based"] = " ".join(
                map(str, row["atom_indices_zero_based"])
            )
            writer.writerow({field: output_row.get(field, "") for field in fields})


def main() -> int:
    parser = argparse.ArgumentParser(description="Parse and audit an ORCA relaxed scan.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-csv", type=Path, required=True)
    parser.add_argument("--expected-steps", type=int)
    parser.add_argument("--expected-kind", choices=("dihedral", "angle"))
    args = parser.parse_args()
    audit = parse_orca_relaxed_scan(
        args.output,
        expected_steps=args.expected_steps,
        expected_kind=args.expected_kind,
    )
    write_scan_analysis(audit, args.out_json, args.out_csv)
    print(json.dumps({"accepted": audit["accepted"], "step_count": audit["step_count"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
