from __future__ import annotations

from pathlib import Path
from typing import Any

from .audit import read_csv_rows, read_json, write_json


def _boolish_text(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def audit_fragment_replacement_outputs(
    *,
    insertion_csv: Path,
    endpoint_csv: Path,
    out_structure: Path,
    expected_fragment_count: int,
    expected_endpoint_count: int,
    out_json: Path,
    build_audit_json: Path | None = None,
) -> dict[str, Any]:
    insertion_rows = read_csv_rows(insertion_csv) if insertion_csv.exists() else []
    endpoint_rows = read_csv_rows(endpoint_csv) if endpoint_csv.exists() else []
    endpoint_pass_failures = [
        row
        for row in endpoint_rows
        if "pass_threshold" in row and not _boolish_text(row.get("pass_threshold"))
    ]
    unique_fragments = sorted(
        {
            (
                row.get("crosslink_id")
                or row.get("xlink_resseq")
                or row.get("new_resseq")
                or ""
            )
            for row in insertion_rows
        }
    )
    unique_fragments = [item for item in unique_fragments if item]
    build_audit = read_json(build_audit_json) if build_audit_json and build_audit_json.exists() else {}
    inserted_from_build = build_audit.get("inserted_fragment_count")
    endpoint_from_build = build_audit.get("endpoint_row_count")
    issues = build_audit.get("issues") or []

    fragment_count_candidates = [
        count
        for count in (inserted_from_build, len(unique_fragments))
        if isinstance(count, int)
    ]
    fragment_count = inserted_from_build if isinstance(inserted_from_build, int) else len(unique_fragments)
    endpoint_count = endpoint_from_build if isinstance(endpoint_from_build, int) else len(insertion_rows)

    checks = {
        "insertion_csv_exists": insertion_csv.exists(),
        "endpoint_csv_exists": endpoint_csv.exists(),
        "out_structure_exists": out_structure.exists(),
        "insertion_endpoint_rows_match": len(insertion_rows) == expected_endpoint_count,
        "endpoint_rows_match": len(endpoint_rows) == expected_endpoint_count,
        "fragment_count_match": fragment_count == expected_fragment_count,
        "all_endpoint_distances_pass_threshold": not endpoint_pass_failures,
        "build_audit_has_no_issues": not issues,
    }
    audit = {
        "insertion_csv": str(insertion_csv),
        "endpoint_csv": str(endpoint_csv),
        "out_structure": str(out_structure),
        "build_audit_json": str(build_audit_json) if build_audit_json else None,
        "expected_fragment_count": expected_fragment_count,
        "expected_endpoint_count": expected_endpoint_count,
        "insertion_row_count": len(insertion_rows),
        "endpoint_row_count": len(endpoint_rows),
        "unique_fragment_count": len(unique_fragments),
        "inserted_fragment_count": fragment_count,
        "fragment_count_candidates": fragment_count_candidates,
        "endpoint_failures": endpoint_pass_failures[:20],
        "build_issues": issues[:20],
        "checks": checks,
        "passed": all(checks.values()),
    }
    write_json(out_json, audit)
    return audit
