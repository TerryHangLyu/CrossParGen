from __future__ import annotations

import hashlib
import csv
import shutil
from dataclasses import dataclass
from pathlib import Path

from .audit import utc_timestamp, write_csv_rows, write_json
from .references import ReferencePaths


@dataclass(frozen=True)
class SnapshotItem:
    label: str
    source: Path
    destination_name: str
    required: bool = True


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def reference_snapshot_items(refs: ReferencePaths) -> list[SnapshotItem]:
    return [
        SnapshotItem("goal_template", refs.project_root / "goal_20260713_1.md", "goal_20260713_1.md"),
        SnapshotItem("ps_dvb_success_audit", refs.ps_dvb / "ps_dvb_spacing4_success_audit_20260714.md", "ps_dvb_success_audit.md"),
        SnapshotItem("ps_dvb_build_manifest", refs.ps_dvb / "ps_dvb_build_manifest_spacing4.json", "ps_dvb_build_manifest_spacing4.json"),
        SnapshotItem("ps_dvb_coordinate_build_audit", refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_crosslinked_pdb_build_audit.json", "ps_dvb_crosslinked_pdb_build_audit.json"),
        SnapshotItem("ps_dvb_specbond_check", refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_specbond_written_check.json", "ps_dvb_specbond_written_check.json"),
        SnapshotItem("ps_dvb_cleanup_audit", refs.ps_dvb / "ps_dvb_spacing4_emtol100_localrunner_cleanup_audit.json", "ps_dvb_cleanup_audit.json"),
        SnapshotItem("regression_success_audit", refs.regression_20260702 / "regression_success_audit.md", "regression_20260702_success_audit.md"),
        SnapshotItem("regression_run_summary", refs.regression_20260702 / "sample_01" / "regression_run_summary.json", "regression_20260702_run_summary.json"),
        SnapshotItem("regression_cleanup_summary", refs.regression_20260702 / "sample_01" / "generalized_cleanup_conda_lmp_summary.json", "regression_20260702_cleanup_summary.json"),
        SnapshotItem("cleanup50_summary", refs.cleanup_50 / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50.csv", "cleanup50_summary_all50.csv"),
        SnapshotItem("cleanup50_audit", refs.cleanup_50 / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50_audit.md", "cleanup50_audit.md"),
        SnapshotItem("chem_input_final_audit", refs.chem_input / "final_audit.md", "chem_input_final_audit.md"),
        SnapshotItem("chem_input_resp_summary", refs.chem_input / "resp_validation_summary.csv", "chem_input_resp_validation_summary.csv"),
        SnapshotItem("pe_foyer_final_audit", refs.pe_foyer / "final_audit.md", "pe_foyer_final_audit.md"),
    ]


def create_reference_snapshot(refs: ReferencePaths, out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    missing = []
    for item in reference_snapshot_items(refs):
        row = {
            "label": item.label,
            "source": str(item.source),
            "destination": "",
            "exists": item.source.exists(),
            "required": item.required,
            "sha256": "",
            "size_bytes": "",
        }
        if item.source.exists():
            dst = out_dir / item.destination_name
            shutil.copy2(item.source, dst)
            row["destination"] = str(dst)
            row["sha256"] = sha256_file(dst)
            row["size_bytes"] = str(dst.stat().st_size)
        elif item.required:
            missing.append(str(item.source))
        rows.append(row)

    csv_path = out_dir / "reference_snapshot_manifest.csv"
    write_csv_rows(csv_path, rows, fieldnames=["label", "source", "destination", "exists", "required", "sha256", "size_bytes"])
    audit = {
        "created_at": utc_timestamp(),
        "project_root": str(refs.project_root),
        "snapshot_dir": str(out_dir),
        "manifest_csv": str(csv_path),
        "item_count": len(rows),
        "missing_required": missing,
        "passed": not missing,
    }
    write_json(out_dir / "reference_snapshot_audit.json", audit)
    return audit


def verify_reference_snapshot(snapshot_dir: Path, out_dir: Path) -> dict:
    manifest = snapshot_dir / "reference_snapshot_manifest.csv"
    rows = []
    with manifest.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle):
            source_path = Path(source["source"])
            baseline = source["sha256"]
            current = sha256_file(source_path) if source_path.is_file() else ""
            rows.append(
                {
                    **source,
                    "current_sha256": current,
                    "unchanged": str(bool(baseline and current == baseline)).lower(),
                }
            )
    out_dir.mkdir(parents=True, exist_ok=True)
    output_csv = out_dir / "protected_reference_hash_check.csv"
    write_csv_rows(
        output_csv,
        rows,
        fieldnames=list(rows[0]) if rows else [],
    )
    failed = [row["source"] for row in rows if row["unchanged"] != "true"]
    audit = {
        "created_at": utc_timestamp(),
        "snapshot_manifest": str(manifest),
        "checked_count": len(rows),
        "changed_or_missing": failed,
        "csv": str(output_csv),
        "passed": bool(rows) and not failed,
    }
    write_json(out_dir / "protected_reference_hash_check.json", audit)
    return audit
