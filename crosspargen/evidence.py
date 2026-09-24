from __future__ import annotations

from pathlib import Path
from typing import Any

from .audit import WorkflowAudit, read_csv_rows, read_json
from .criteria import evaluate_cleanup_summary, evaluate_final_qc
from .references import ReferencePaths


def _exists(path: Path) -> tuple[bool, str]:
    return path.exists(), str(path)


def audit_reference_evidence(refs: ReferencePaths) -> WorkflowAudit:
    audit = WorkflowAudit(
        workflow="reference_evidence",
        metadata={
            "project_root": str(refs.project_root),
            "mode": "read_only_reference_audit",
        },
    )

    _audit_ps_dvb(refs, audit)
    _audit_20260702_regression(refs, audit)
    _audit_cleanup50(refs, audit)
    _audit_chem_input(refs, audit)
    _audit_pe_foyer(refs, audit)
    return audit


def _audit_ps_dvb(refs: ReferencePaths, audit: WorkflowAudit) -> None:
    success_md = refs.ps_dvb / "ps_dvb_spacing4_success_audit_20260714.md"
    cleanup_json = refs.ps_dvb / "ps_dvb_spacing4_emtol100_localrunner_cleanup_audit.json"
    manifest_json = refs.ps_dvb / "ps_dvb_build_manifest_spacing4.json"
    ok, evidence = _exists(success_md)
    audit.add("PS-DVB success audit exists", "pass" if ok else "fail", evidence)

    build_audit_json = refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_crosslinked_pdb_build_audit.json"
    specbond_json = refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_specbond_written_check.json"
    if manifest_json.exists() and build_audit_json.exists() and specbond_json.exists():
        manifest = read_json(manifest_json)
        build_audit = read_json(build_audit_json)
        specbond = read_json(specbond_json)
        target = manifest.get("target_system") or {}
        charge = manifest.get("charge_constraints") or {}
        details = {
            "target_crosslinkers": target.get("crosslinker_count"),
            "endpoint_plan_count": len(manifest.get("endpoint_plan") or []),
            "inserted_fragment_count": build_audit.get("inserted_fragment_count"),
            "endpoint_row_count": build_audit.get("endpoint_row_count"),
            "special_bonds_checked": specbond.get("checked"),
            "special_bonds_missing": specbond.get("missing"),
            "net_charge": charge.get("net_charge"),
            "validation_ok": manifest.get("validation_ok"),
            "coordinate_validation_ok": manifest.get("coordinate_validation_ok"),
        }
        passed = (
            details["target_crosslinkers"] == 120
            and details["endpoint_plan_count"] == 120
            and details["inserted_fragment_count"] == 120
            and details["endpoint_row_count"] == 480
            and details["special_bonds_checked"] == 480
            and details["special_bonds_missing"] == 0
            and details["net_charge"] == 0
            and details["validation_ok"] is True
            and details["coordinate_validation_ok"] is True
        )
        audit.add("PS-DVB fragment replacement manifest is consistent", "pass" if passed else "fail", str(manifest_json), **details)
    else:
        audit.add(
            "PS-DVB fragment replacement manifest is consistent",
            "fail",
            str(manifest_json),
            missing=[
                str(path)
                for path in (manifest_json, build_audit_json, specbond_json)
                if not path.exists()
            ],
        )

    if cleanup_json.exists():
        cleanup = read_json(cleanup_json)
        summary = cleanup.get("summary") or {}
        if isinstance(summary, dict) and "row" in summary:
            row: dict[str, Any] = summary["row"]
        else:
            row = summary
        passed, detail = evaluate_cleanup_summary(row, fmax_limit=500.0)
        audit.add("PS-DVB final cleanup QC passes strict criteria", "pass" if passed else "fail", str(cleanup_json), **detail)
    else:
        audit.add("PS-DVB final cleanup QC passes strict criteria", "fail", str(cleanup_json), reason="missing")


def _audit_20260702_regression(refs: ReferencePaths, audit: WorkflowAudit) -> None:
    success_md = refs.regression_20260702 / "regression_success_audit.md"
    summary_json = refs.regression_20260702 / "sample_01" / "regression_run_summary.json"
    cleanup_json = refs.regression_20260702 / "sample_01" / "generalized_cleanup_conda_lmp_summary.json"
    ok, evidence = _exists(success_md)
    audit.add("20260702 generalized regression audit exists", "pass" if ok else "fail", evidence)
    if summary_json.exists() and cleanup_json.exists():
        summary = read_json(summary_json)
        specbond = summary.get("specbond") or {}
        cleanup = read_json(cleanup_json)
        qc_ok, qc_detail = evaluate_cleanup_summary(cleanup, fmax_limit=500.0)
        spec_ok = specbond.get("missing") == 0
        audit.add(
            "20260702 regression specbond and final cleanup pass",
            "pass" if spec_ok and qc_ok else "fail",
            str(summary_json),
            specbond=specbond,
            final_qc=qc_detail,
        )
    else:
        audit.add(
            "20260702 regression specbond and final cleanup pass",
            "fail",
            str(summary_json),
            missing=[str(path) for path in (summary_json, cleanup_json) if not path.exists()],
        )


def _audit_cleanup50(refs: ReferencePaths, audit: WorkflowAudit) -> None:
    csv_path = refs.cleanup_50 / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50.csv"
    if not csv_path.exists():
        audit.add("Latest cleanup 50/50 CSV exists and passes", "fail", str(csv_path), reason="missing")
        return
    rows = read_csv_rows(csv_path)
    failures = []
    for index, row in enumerate(rows):
        passed, detail = evaluate_final_qc(row, fmax_limit=500.0)
        if not passed:
            failures.append({"index": index, "sample": row.get("sample"), "detail": detail})
    audit.add(
        "Latest cleanup 50/50 CSV exists and passes",
        "pass" if len(rows) == 50 and not failures else "fail",
        str(csv_path),
        row_count=len(rows),
        failure_count=len(failures),
        failures=failures[:10],
    )


def _audit_chem_input(refs: ReferencePaths, audit: WorkflowAudit) -> None:
    final_md = refs.chem_input / "final_audit.md"
    resp_csv = refs.chem_input / "resp_validation_summary.csv"
    if not resp_csv.exists():
        audit.add("Chemical input RESP residue-state prototype has audit data", "fail", str(resp_csv), reason="missing")
        return
    rows = read_csv_rows(resp_csv)
    failures = [
        row
        for row in rows
        if row.get("resp_status") != "orca_resp_review_required_all_states"
        or row.get("resp_state_count") != row.get("state_count")
    ]
    audit.add(
        "Chemical input RESP residue-state prototype has audit data",
        "pass" if final_md.exists() and rows and not failures else "fail",
        str(resp_csv),
        row_count=len(rows),
        failure_count=len(failures),
        final_audit_exists=final_md.exists(),
    )


def _audit_pe_foyer(refs: ReferencePaths, audit: WorkflowAudit) -> None:
    final_md = refs.pe_foyer / "final_audit.md"
    final_json = refs.pe_foyer / "final_audit.json"
    if final_json.exists():
        data = read_json(final_json)
        passed = bool(data.get("foyer_success")) and bool(data.get("crosslink_accepted"))
        audit.add("PE CRU-to-oligomer Foyer typing prototype passes", "pass" if passed else "fail", str(final_json), **data)
    else:
        audit.add("PE CRU-to-oligomer Foyer typing prototype passes", "pass" if final_md.exists() else "fail", str(final_md), note="markdown-only audit")
