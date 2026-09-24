from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any, Iterable

from .audit import utc_timestamp, write_json
from .bonded_scan_analysis import HARTREE_TO_KJ_MOL, parse_orca_relaxed_scan


def _expected_grid(start: float, stop: float, steps: int) -> list[float]:
    if steps < 2:
        raise ValueError("A scan grid requires at least two points.")
    increment = (stop - start) / (steps - 1)
    return [start + index * increment for index in range(steps)]


def stitch_orca_relaxed_scans(
    outputs: Iterable[Path],
    *,
    expected_kind: str,
    expected_targets: list[float],
    tolerance_degrees: float = 1e-5,
) -> dict[str, Any]:
    segments = [parse_orca_relaxed_scan(path) for path in outputs]
    candidates: list[dict[str, Any]] = []
    for segment_index, segment in enumerate(segments):
        for row in segment["steps"]:
            if row["energy_hartree"] is None or not row["optimization_converged"]:
                continue
            candidates.append(
                {
                    **row,
                    "source_segment": segment_index,
                    "source_output": segment["output"],
                    "source_terminated_normally": segment["terminated_normally"],
                }
            )

    stitched: list[dict[str, Any]] = []
    ambiguous_targets: list[float] = []
    missing_targets: list[float] = []
    for logical_step, target in enumerate(expected_targets, start=1):
        matches = [
            row
            for row in candidates
            if abs(float(row["target_value_degrees"]) - target) <= tolerance_degrees
        ]
        if not matches:
            missing_targets.append(target)
            continue
        if len(matches) > 1:
            ambiguous_targets.append(target)
            continue
        stitched.append({**matches[0], "logical_step": logical_step})

    unexpected_targets = [
        float(row["target_value_degrees"])
        for row in candidates
        if not any(
            abs(float(row["target_value_degrees"]) - target) <= tolerance_degrees
            for target in expected_targets
        )
    ]
    kinds = {str(row["coordinate_kind"]) for row in stitched}
    scanned_atoms = {
        tuple(int(value) for value in row["atom_indices_zero_based"])
        for row in stitched
    }
    minimum = min(
        (float(row["energy_hartree"]) for row in stitched), default=None
    )
    for row in stitched:
        row["relative_qm_energy_kj_mol"] = (
            (float(row["energy_hartree"]) - minimum) * HARTREE_TO_KJ_MOL
            if minimum is not None
            else None
        )

    checks = {
        "all_expected_targets_present": not missing_targets,
        "no_ambiguous_completed_targets": not ambiguous_targets,
        "no_unexpected_completed_targets": not unexpected_targets,
        "expected_coordinate_kind": kinds == {expected_kind},
        "consistent_scanned_atoms": len(scanned_atoms) == 1,
        "at_least_one_normally_terminated_segment": any(
            segment["terminated_normally"] for segment in segments
        ),
        "stitched_step_count_exact": len(stitched) == len(expected_targets),
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "orca_relaxed_scan_stitch_audit",
        "expected_coordinate_kind": expected_kind,
        "expected_targets_degrees": expected_targets,
        "tolerance_degrees": tolerance_degrees,
        "segments": [
            {
                "output": segment["output"],
                "terminated_normally": segment["terminated_normally"],
                "reported_step_count": segment["step_count"],
                "converged_step_count": segment["converged_step_count"],
            }
            for segment in segments
        ],
        "recovered_from_abnormal_segment": any(
            not segment["terminated_normally"] for segment in segments
        ),
        "missing_targets_degrees": missing_targets,
        "ambiguous_targets_degrees": ambiguous_targets,
        "unexpected_targets_degrees": unexpected_targets,
        "minimum_energy_hartree": minimum,
        "steps": stitched,
        "checks": checks,
        "accepted": all(checks.values()),
    }


def _read_single_xyz(path: Path) -> tuple[list[str], list[list[float]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0].strip())
    records = [line.split() for line in lines[2 : 2 + count]]
    if len(records) != count:
        raise ValueError(f"Truncated XYZ file: {path}")
    return (
        [row[0] for row in records],
        [[float(value) for value in row[1:4]] for row in records],
    )


def write_stitched_scan(
    audit: dict[str, Any],
    out_json: Path,
    out_csv: Path,
    out_allxyz: Path | None = None,
    out_energy_dat: Path | None = None,
) -> None:
    fields = [
        "logical_step",
        "coordinate_kind",
        "atom_indices_zero_based",
        "target_value_degrees",
        "energy_hartree",
        "relative_qm_energy_kj_mol",
        "source_output",
        "source_terminated_normally",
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
    if (out_allxyz is None) != (out_energy_dat is None):
        raise ValueError("Both materialized scan output paths must be provided together.")
    if out_allxyz is not None and out_energy_dat is not None:
        xyz_blocks: list[str] = []
        element_orders: list[list[str]] = []
        source_geometries: list[str] = []
        for row in audit["steps"]:
            source_output = Path(str(row["source_output"]))
            source_xyz = source_output.with_suffix(f".{int(row['step']):03d}.xyz")
            elements, coordinates = _read_single_xyz(source_xyz)
            element_orders.append(elements)
            source_geometries.append(str(source_xyz))
            block = [
                str(len(elements)),
                f"CrossParGen stitched accepted scan step {row['logical_step']}",
            ]
            block.extend(
                f"{element:2s} {xyz[0]: .10f} {xyz[1]: .10f} {xyz[2]: .10f}"
                for element, xyz in zip(elements, coordinates)
            )
            xyz_blocks.append("\n".join(block))
        out_allxyz.parent.mkdir(parents=True, exist_ok=True)
        out_allxyz.write_text("\n>\n".join(xyz_blocks) + "\n", encoding="utf-8")
        out_energy_dat.write_text(
            "\n".join(
                f"{float(row['target_value_degrees']): .10f} "
                f"{float(row['energy_hartree']): .12f}"
                for row in audit["steps"]
            )
            + "\n",
            encoding="utf-8",
        )
        audit["materialized_outputs"] = {
            "allxyz": str(out_allxyz),
            "energy_dat": str(out_energy_dat),
            "source_geometries": source_geometries,
        }
        audit["checks"].update(
            {
                "all_source_geometries_present": len(source_geometries)
                == len(audit["steps"]),
                "materialized_element_order_consistent": bool(element_orders)
                and all(order == element_orders[0] for order in element_orders),
                "materialized_frame_count_exact": len(xyz_blocks)
                == len(audit["steps"]),
            }
        )
        audit["accepted"] = all(audit["checks"].values())
    write_json(out_json, audit)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit and stitch an interrupted ORCA relaxed scan."
    )
    parser.add_argument("--output", type=Path, action="append", required=True)
    parser.add_argument("--expected-kind", choices=("dihedral", "angle"), required=True)
    parser.add_argument("--start", type=float, required=True)
    parser.add_argument("--stop", type=float, required=True)
    parser.add_argument("--steps", type=int, required=True)
    parser.add_argument("--tolerance-degrees", type=float, default=1e-5)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-csv", type=Path, required=True)
    parser.add_argument("--out-allxyz", type=Path)
    parser.add_argument("--out-energy-dat", type=Path)
    args = parser.parse_args()
    audit = stitch_orca_relaxed_scans(
        args.output,
        expected_kind=args.expected_kind,
        expected_targets=_expected_grid(args.start, args.stop, args.steps),
        tolerance_degrees=args.tolerance_degrees,
    )
    write_stitched_scan(
        audit,
        args.out_json,
        args.out_csv,
        args.out_allxyz,
        args.out_energy_dat,
    )
    print(json.dumps({"accepted": audit["accepted"], "step_count": len(audit["steps"])}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
