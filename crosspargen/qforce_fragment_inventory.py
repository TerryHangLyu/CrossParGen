from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .qforce_scan_bridge import (
    _mapping_by_geometry,
    _read_classes,
    _read_xyz_frames,
    _scan_indices,
)


def inventory_qforce_fragments(
    *,
    source_reference_xyz: Path,
    source_typed_atoms: Path,
    fragment_input_dir: Path,
    fragment_library: Path,
    mapping_tolerance_angstrom: float = 1e-3,
) -> dict[str, Any]:
    source_frames = _read_xyz_frames(source_reference_xyz)
    if len(source_frames) != 1:
        raise ValueError("Source reference XYZ must contain exactly one frame.")
    source_elements, source_coordinates = source_frames[0]
    classes = _read_classes(source_typed_atoms)
    records: list[dict[str, Any]] = []
    for fragment_input in sorted(fragment_input_dir.glob("*.inp")):
        fragment_id = fragment_input.stem
        fragment_hash, index_text = fragment_id.rsplit("~", 1)
        fragment_coords = fragment_library / fragment_hash / f"coords_{int(index_text)}.xyz"
        fragment_frames = _read_xyz_frames(fragment_coords)
        if len(fragment_frames) != 1:
            raise ValueError(f"Fragment coordinates must contain one frame: {fragment_coords}")
        fragment_elements, fragment_coordinates = fragment_frames[0]
        mapping, error = _mapping_by_geometry(
            source_elements,
            source_coordinates,
            fragment_elements,
            fragment_coordinates,
        )
        fragment_quartet = _scan_indices(fragment_input)
        source_quartet = [mapping[index] for index in fragment_quartet]
        class_tuple = [classes[index] for index in source_quartet]
        records.append(
            {
                "fragment_id": fragment_id,
                "fragment_input": str(fragment_input),
                "fragment_coords": str(fragment_coords),
                "fragment_scan_indices_zero_based": fragment_quartet,
                "source_scan_indices_zero_based": source_quartet,
                "source_central_bond_zero_based": sorted(source_quartet[1:3]),
                "source_class_tuple": " ".join(class_tuple),
                "maximum_mapping_error_angstrom": error,
                "mapping_is_bijective": sorted(mapping) == list(range(len(mapping))),
                "mapping_within_tolerance": error <= mapping_tolerance_angstrom,
            }
        )
    checks = {
        "fragment_inventory_nonempty": bool(records),
        "all_mappings_bijective": all(row["mapping_is_bijective"] for row in records),
        "all_mappings_within_tolerance": all(
            row["mapping_within_tolerance"] for row in records
        ),
        "source_class_count_matches_atoms": len(classes) == len(source_elements),
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "qforce_fragment_to_source_inventory",
        "source_reference_xyz": str(source_reference_xyz),
        "source_typed_atoms": str(source_typed_atoms),
        "fragment_input_dir": str(fragment_input_dir),
        "fragment_library": str(fragment_library),
        "fragment_count": len(records),
        "records": records,
        "checks": checks,
        "accepted": all(checks.values()),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Map Q-Force fragment scans back to source atom indices and classes."
    )
    parser.add_argument("--source-reference-xyz", type=Path, required=True)
    parser.add_argument("--source-typed-atoms", type=Path, required=True)
    parser.add_argument("--fragment-input-dir", type=Path, required=True)
    parser.add_argument("--fragment-library", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-csv", type=Path, required=True)
    args = parser.parse_args()
    audit = inventory_qforce_fragments(
        source_reference_xyz=args.source_reference_xyz,
        source_typed_atoms=args.source_typed_atoms,
        fragment_input_dir=args.fragment_input_dir,
        fragment_library=args.fragment_library,
    )
    write_json(args.out_json, audit)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "fragment_id",
        "source_scan_indices_zero_based",
        "source_central_bond_zero_based",
        "source_class_tuple",
        "maximum_mapping_error_angstrom",
    ]
    with args.out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in audit["records"]:
            output = dict(row)
            for field in ("source_scan_indices_zero_based", "source_central_bond_zero_based"):
                output[field] = " ".join(map(str, row[field]))
            writer.writerow({field: output[field] for field in fields})
    print(json.dumps({"accepted": audit["accepted"], "fragment_count": len(audit["records"])}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
