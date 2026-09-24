from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from .audit import utc_timestamp, write_json


def _read_xyz_frames(path: Path) -> list[tuple[list[str], np.ndarray]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    frames: list[tuple[list[str], np.ndarray]] = []
    cursor = 0
    while cursor < len(lines):
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
        if cursor >= len(lines):
            break
        count = int(lines[cursor].strip())
        records = [line.split() for line in lines[cursor + 2 : cursor + 2 + count]]
        if len(records) != count:
            raise ValueError(f"Truncated XYZ frame in {path}")
        frames.append(
            (
                [row[0] for row in records],
                np.asarray([[float(value) for value in row[1:4]] for row in records]),
            )
        )
        cursor += count + 2
        if cursor < len(lines) and lines[cursor].strip() == ">":
            cursor += 1
    return frames


def _scan_indices(path: Path) -> list[int]:
    text = path.read_text(encoding="utf-8")
    match = re.search(r"^D\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*=", text, re.M)
    if not match:
        raise ValueError(f"No ORCA dihedral scan declaration in {path}")
    return [int(value) for value in match.groups()]


def _mapping_by_geometry(
    source_elements: list[str],
    source_coordinates: np.ndarray,
    target_elements: list[str],
    target_coordinates: np.ndarray,
) -> tuple[list[int], float]:
    if sorted(source_elements) != sorted(target_elements):
        raise ValueError("Source and target element multisets differ.")
    cost = np.linalg.norm(
        target_coordinates[:, None, :] - source_coordinates[None, :, :], axis=2
    )
    for target, target_element in enumerate(target_elements):
        for source, source_element in enumerate(source_elements):
            if target_element != source_element:
                cost[target, source] = 1e9
    target_indices, source_indices = linear_sum_assignment(cost)
    mapping = [-1] * len(target_elements)
    for target, source in zip(target_indices, source_indices):
        mapping[int(target)] = int(source)
    maximum_error = max(float(cost[target, source]) for target, source in enumerate(mapping))
    return mapping, maximum_error


def _dihedral_degrees(coordinates: np.ndarray, indices: list[int]) -> float:
    p0, p1, p2, p3 = (coordinates[index] for index in indices)
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def _read_energies(path: Path) -> list[float]:
    return [
        float(line.split()[1])
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _read_classes(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        return [str(row["gromacs_bonded_class"]) for row in csv.DictReader(handle)]


def bridge_scan_to_qforce_fragment(
    *,
    accepted_scan_audit: Path,
    source_reference_xyz: Path,
    source_allxyz: Path,
    source_energy_dat: Path,
    source_typed_atoms: Path,
    source_scan_indices: list[int],
    fragment_coords_xyz: Path,
    fragment_input: Path,
    parser_charge_file: Path,
    output_dir: Path,
    fragment_id: str,
    expected_class_tuple: list[str],
    expected_steps: int = 12,
    mapping_tolerance_angstrom: float = 1e-3,
) -> dict[str, Any]:
    source_audit = json.loads(accepted_scan_audit.read_text(encoding="utf-8"))
    reference_frames = _read_xyz_frames(source_reference_xyz)
    fragment_frames = _read_xyz_frames(fragment_coords_xyz)
    scan_frames = _read_xyz_frames(source_allxyz)
    if len(reference_frames) != 1 or len(fragment_frames) != 1:
        raise ValueError("Reference and fragment coordinate files must each contain one frame.")
    source_elements, source_reference = reference_frames[0]
    fragment_elements, fragment_reference = fragment_frames[0]
    fragment_to_source, max_error = _mapping_by_geometry(
        source_elements, source_reference, fragment_elements, fragment_reference
    )
    fragment_scan_indices = _scan_indices(fragment_input)
    mapped_fragment_scan = [fragment_to_source[index] for index in fragment_scan_indices]
    source_classes = _read_classes(source_typed_atoms)
    source_class_tuple = [source_classes[index] for index in source_scan_indices]
    energies = _read_energies(source_energy_dat)

    reordered_frames: list[np.ndarray] = []
    qforce_angles: list[float] = []
    element_order_consistent = True
    for elements, coordinates in scan_frames:
        element_order_consistent &= elements == source_elements
        reordered = coordinates[fragment_to_source]
        reordered_frames.append(reordered)
        qforce_angles.append(_dihedral_degrees(reordered, fragment_scan_indices))

    output_dir.mkdir(parents=True, exist_ok=True)
    output_allxyz = output_dir / f"{fragment_id}_scan.allxyz"
    blocks: list[str] = []
    for index, coordinates in enumerate(reordered_frames, start=1):
        lines = [
            str(len(fragment_elements)),
            f"CrossParGen audited Q-Force scan bridge frame {index}",
        ]
        lines.extend(
            f"{element:2s} {xyz[0]: .10f} {xyz[1]: .10f} {xyz[2]: .10f}"
            for element, xyz in zip(fragment_elements, coordinates)
        )
        blocks.append("\n".join(lines))
    output_allxyz.write_text("\n>\n".join(blocks) + "\n", encoding="utf-8")
    output_dat = output_dir / f"{fragment_id}_scan.relaxscanact.dat"
    output_dat.write_text(
        "\n".join(
            f"{angle: .10f} {energy: .12f}"
            for angle, energy in zip(qforce_angles, energies)
        )
        + "\n",
        encoding="utf-8",
    )
    output_log = output_dir / f"{fragment_id}.out"
    output_log.write_text(
        "CrossParGen audited adapter for an independently accepted ORCA relaxed scan.\n",
        encoding="utf-8",
    )
    output_charge = output_dir / f"{fragment_id}_charge.pc_chelpg"
    shutil.copy2(parser_charge_file, output_charge)

    source_central = set(source_scan_indices[1:3])
    mapped_central = set(mapped_fragment_scan[1:3])
    checks = {
        "source_scan_audit_accepted": bool(source_audit.get("accepted")),
        "reference_atom_counts_match": len(source_elements) == len(fragment_elements),
        "mapping_is_bijective": sorted(fragment_to_source)
        == list(range(len(source_elements))),
        "mapping_error_within_tolerance": max_error <= mapping_tolerance_angstrom,
        "source_frame_count_exact": len(scan_frames) == expected_steps,
        "source_energy_count_exact": len(energies) == expected_steps,
        "source_frame_element_order_consistent": element_order_consistent,
        "source_class_tuple_exact": source_class_tuple == expected_class_tuple,
        "central_bond_exact": source_central == mapped_central,
        "output_frame_count_exact": len(_read_xyz_frames(output_allxyz)) == expected_steps,
        "output_angle_energy_count_exact": len(_read_energies(output_dat))
        == expected_steps,
        "all_values_finite": bool(
            np.all(np.isfinite(qforce_angles)) and np.all(np.isfinite(energies))
        ),
        "charge_bridge_file_present": output_charge.is_file()
        and output_charge.stat().st_size > 0,
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "accepted_orca_scan_to_qforce_fragment_bridge",
        "fragment_id": fragment_id,
        "accepted_scan_audit": str(accepted_scan_audit),
        "source_reference_xyz": str(source_reference_xyz),
        "source_allxyz": str(source_allxyz),
        "source_energy_dat": str(source_energy_dat),
        "source_scan_indices_zero_based": source_scan_indices,
        "source_class_tuple": source_class_tuple,
        "fragment_scan_indices_zero_based": fragment_scan_indices,
        "fragment_scan_mapped_to_source": mapped_fragment_scan,
        "fragment_to_source_atom_mapping": fragment_to_source,
        "maximum_mapping_error_angstrom": max_error,
        "qforce_angles_degrees": qforce_angles,
        "energies_hartree": energies,
        "outputs": {
            "scan_allxyz": str(output_allxyz),
            "scan_relaxscanact": str(output_dat),
            "adapter_log": str(output_log),
            "charge_file": str(output_charge),
        },
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": (
            "Coordinates and QM energies are reordered, not recalculated or fitted. "
            "Parameter acceptance requires a subsequent Q-Force fit audit."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Bridge an accepted full-model ORCA scan into Q-Force fragment order."
    )
    parser.add_argument("--accepted-scan-audit", type=Path, required=True)
    parser.add_argument("--source-reference-xyz", type=Path, required=True)
    parser.add_argument("--source-allxyz", type=Path, required=True)
    parser.add_argument("--source-energy-dat", type=Path, required=True)
    parser.add_argument("--source-typed-atoms", type=Path, required=True)
    parser.add_argument("--source-scan-indices", nargs=4, type=int, required=True)
    parser.add_argument("--fragment-coords-xyz", type=Path, required=True)
    parser.add_argument("--fragment-input", type=Path, required=True)
    parser.add_argument("--parser-charge-file", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--fragment-id", required=True)
    parser.add_argument("--expected-class-tuple", nargs=4, required=True)
    parser.add_argument("--expected-steps", type=int, default=12)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = bridge_scan_to_qforce_fragment(
        accepted_scan_audit=args.accepted_scan_audit,
        source_reference_xyz=args.source_reference_xyz,
        source_allxyz=args.source_allxyz,
        source_energy_dat=args.source_energy_dat,
        source_typed_atoms=args.source_typed_atoms,
        source_scan_indices=args.source_scan_indices,
        fragment_coords_xyz=args.fragment_coords_xyz,
        fragment_input=args.fragment_input,
        parser_charge_file=args.parser_charge_file,
        output_dir=args.output_dir,
        fragment_id=args.fragment_id,
        expected_class_tuple=args.expected_class_tuple,
        expected_steps=args.expected_steps,
    )
    write_json(args.out_json, audit)
    print(json.dumps({"accepted": audit["accepted"], "fragment_id": audit["fragment_id"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
