from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .references import ReferencePaths
from .regression import audit_native_regressions
from .pe_aromatic_resp import record_resp_backend_decision


PROJECT_ROOT = Path(__file__).resolve().parents[2]
MAINLINE_ROOT = Path(__file__).resolve().parents[1]


REQUIRED_OUTPUTS = (
    "chemical_input_audit.json",
    "normalized_port_map.json",
    "residue_state_plan.json",
    "ordinary_atom_typing_model_audit.json",
    "crosslinked_atom_typing_model_audit.json",
    "foyer_typing_audit.json",
    "residue_atom_types.csv",
    "resp_model_plan.json",
    "resp_equivalent_atoms.json",
    "resp_charge_constraints.json",
    "resp_fit_audit.json",
    "resp_backend_decision_audit.json",
    "residue_charge_table.csv",
    "rtp_generation_audit.json",
    "specbond_generation_audit.json",
    "parameter_completeness_report.csv",
    "crosslink_selection_report.csv",
    "crosslink_insertion_map.csv",
    "pdb2gmx_special_bond_check.csv",
    "cleanup_loop_summary.csv",
    "final_qc.json",
    "run_manifest.json",
)


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _run(command: list[str], cwd: Path, log: Path) -> dict[str, Any]:
    with log.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return {"command": command, "returncode": completed.returncode, "log": str(log), "passed": completed.returncode == 0}


def _reference_integrity(package_dir: Path) -> dict[str, Any]:
    baseline = MAINLINE_ROOT / "runs" / "reference_snapshot" / "reference_snapshot_manifest.csv"
    rows: list[dict[str, Any]] = []
    with baseline.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle):
            if source["required"].lower() != "true":
                continue
            current = Path(source["source"])
            current_hash = _sha256(current) if current.is_file() else None
            rows.append(
                {
                    "label": source["label"],
                    "source": source["source"],
                    "baseline_sha256": source["sha256"],
                    "current_sha256": current_hash,
                    "unchanged": current_hash == source["sha256"],
                }
            )
    out_csv = package_dir / "reference_integrity_check.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return {
        "baseline_manifest": str(baseline),
        "report_csv": str(out_csv),
        "checked": len(rows),
        "changed": [row for row in rows if not row["unchanged"]],
        "passed": bool(rows) and all(row["unchanged"] for row in rows),
    }


def _requirement(index: int, name: str, passed: bool, evidence: list[str], detail: str) -> dict[str, Any]:
    return {
        "index": index,
        "requirement": name,
        "passed": bool(passed),
        "evidence": evidence,
        "detail": detail,
    }


def _write_requirements_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    flattened = [
        {
            "index": row["index"],
            "requirement": row["requirement"],
            "passed": row["passed"],
            "evidence": " | ".join(row["evidence"]),
            "detail": row["detail"],
        }
        for row in rows
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(flattened[0]))
        writer.writeheader()
        writer.writerows(flattened)


def _write_markdown(path: Path, audit: dict[str, Any]) -> None:
    lines = [
        "# Goal 20260723_0 Completion Audit",
        "",
        f"- created_at: `{audit['created_at']}`",
        f"- passed: `{audit['passed']}`",
        f"- package_dir: `{audit['package_dir']}`",
        "",
        "## Requirements",
        "",
        "| # | Pass | Requirement | Detail |",
        "|---:|:---:|---|---|",
    ]
    for row in audit["requirements"]:
        detail = row["detail"].replace("|", "\\|")
        lines.append(f"| {row['index']} | {'yes' if row['passed'] else 'no'} | {row['requirement']} | {detail} |")
    lines.extend(["", "## Final Gate", ""])
    final = audit["final_gate"]
    for key in (
        "missing_params",
        "bond_fail_count",
        "piercing_count",
        "angle_fail_count",
        "angle_warn_count",
        "angle_max_abs_delta_deg",
        "Fmax",
        "gpu_used",
    ):
        lines.append(f"- {key}: `{final.get(key)}`")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def verify_pe_aromatic_goal(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    target_dir = package_dir / "target_10x150_x120"

    compile_result = _run(
        [sys.executable, "-m", "compileall", "-q", "crosspargen"],
        MAINLINE_ROOT,
        package_dir / "compileall.log",
    )
    smoke_result = _run(
        [sys.executable, "tests/run_smoke_tests.py"],
        MAINLINE_ROOT,
        package_dir / "smoke_tests.log",
    )
    native = audit_native_regressions(
        ReferencePaths(project_root=PROJECT_ROOT),
        package_dir / "native_regression_audit",
    )
    reference_integrity = _reference_integrity(package_dir)
    backend_decision = record_resp_backend_decision(package_dir)

    chemical = _read(package_dir / "chemical_input_audit.json")
    port_map = _read(package_dir / "normalized_port_map.json")
    residue_plan = _read(package_dir / "residue_state_plan.json")
    ordinary_model = _read(package_dir / "ordinary_atom_typing_model_audit.json")
    crosslinked_model = _read(package_dir / "crosslinked_atom_typing_model_audit.json")
    ordinary_foyer = _read(package_dir / "foyer_typing_audit.json")
    crosslinked_foyer = _read(package_dir / "crosslinked_foyer_typing_audit.json")
    resp_plan = _read(package_dir / "resp_model_plan.json")
    resp_constraints = _read(package_dir / "resp_charge_constraints.json")
    resp_equivalence = _read(package_dir / "resp_equivalent_atoms.json")
    resp = _read(package_dir / "resp_fit_audit.json")
    rtp = _read(package_dir / "rtp_generation_audit.json")
    forcefield = _read(package_dir / "forcefield_generation_audit.json")
    parameters = _read(package_dir / "parameter_completeness_audit.json")
    selection = _read(package_dir / "crosslink_selection_report.json")
    build = _read(target_dir / "raw_build_audit.json")
    topology = _read(package_dir / "pdb2gmx_special_bond_check.json")
    cleanup = _read(package_dir / "cleanup_loop_audit.json")
    final = _read(package_dir / "final_qc.json")

    expected_effective = {
        "normal_repeat_residue": "[*:1]CC[*:2]",
        "branching_residue": "[*:1]C([*:2])C[*:3]",
        "crosslinker": "[*:1]c1ccc([*:2])cc1",
    }
    input_ok = chemical.get("accepted") and chemical.get("effective_inputs") == expected_effective
    port_ok = (
        port_map.get("accepted")
        and port_map.get("crosslinker", {}).get("effective_crosslinker") == expected_effective["crosslinker"]
    )

    residue_states = residue_plan.get("residue_states", [])
    state_ok = [row.get("state") for row in residue_states] == ["PE_HEAD", "PE_REPEAT", "PE_TAIL"]

    resp_model_ids = {
        "starting_residue_resp",
        "normal_residue_resp",
        "ending_residue_resp",
        "crosslinked_residue_resp",
    }
    plan_ids = {row.get("model_id") for row in resp_plan.get("models", [])}
    constraint_ids = {row.get("model_id") for row in resp_constraints.get("models", [])}
    equivalence_ids = {row.get("model_id") for row in resp_equivalence.get("models", [])}
    resp_files_ok = all(
        (package_dir / "resp_models" / f"{model_id}{suffix}").is_file()
        for model_id in resp_model_ids
        for suffix in (".inp", ".xyz", "_graph.json", ".out")
    )
    resp_models = resp.get("models", [])
    resp_run_ok = (
        len(resp_models) == 4
        and all(row.get("success") for row in resp_models)
        and all(row["run"].get("terminated_normally") for row in resp_models)
        and all(row["run"].get("optimization_converged") for row in resp_models)
        and all(row["run"].get("frequency_completed") for row in resp_models)
        and all(row["run"].get("resp_table_present") for row in resp_models)
        and all(row["projection"].get("post_max_abs_constraint_residual", 1.0) < 1.0e-8 for row in resp_models)
        and all(row["rounding"].get("equivalence_preserved") for row in resp_models)
        and backend_decision.get("accepted_as_goal_equivalent_resp_method")
    )

    required_files_ok = all((package_dir / name).is_file() for name in REQUIRED_OUTPUTS)
    discussion = MAINLINE_ROOT / "Discussion_on_modification.md"
    documentation_ok = discussion.is_file() and "PE Aromatic Workflow Completion" in discussion.read_text(encoding="utf-8")

    requirements = [
        _requirement(
            1,
            "Chemical inputs parsed, normalized, validated, and audited",
            bool(input_ok and port_ok),
            [str(package_dir / "chemical_input_audit.json"), str(package_dir / "normalized_port_map.json")],
            f"effective={chemical.get('effective_inputs')}",
        ),
        _requirement(
            2,
            "Ordinary PE start/repeat/end residues generated from [*]CC[*]",
            state_ok,
            [str(package_dir / "residue_state_plan.json")],
            f"states={[row.get('state') for row in residue_states]}",
        ),
        _requirement(
            3,
            "Ordinary residue-level Foyer oligomer generated and typed",
            bool(ordinary_model.get("accepted") and ordinary_foyer.get("success") and len(ordinary_foyer.get("assigned_atom_types", [])) == 20),
            [str(package_dir / "ordinary_atom_typing_model_audit.json"), str(package_dir / "foyer_typing_audit.json")],
            f"assigned_atoms={len(ordinary_foyer.get('assigned_atom_types', []))}",
        ),
        _requirement(
            4,
            "Crosslinked residue-level Foyer model generated and typed",
            bool(crosslinked_model.get("accepted") and crosslinked_foyer.get("success") and len(crosslinked_foyer.get("assigned_atom_types", [])) == 48),
            [str(package_dir / "crosslinked_atom_typing_model_audit.json"), str(package_dir / "crosslinked_foyer_typing_audit.json")],
            f"assigned_atoms={len(crosslinked_foyer.get('assigned_atom_types', []))}",
        ),
        _requirement(
            5,
            "RESP model structures and explicit net-charge/equivalence constraints generated",
            bool(resp_files_ok and plan_ids == resp_model_ids and constraint_ids == resp_model_ids and equivalence_ids == resp_model_ids),
            [str(package_dir / "resp_model_plan.json"), str(package_dir / "resp_charge_constraints.json"), str(package_dir / "resp_equivalent_atoms.json")],
            f"models={sorted(plan_ids)}",
        ),
        _requirement(
            6,
            "RESP charges computed with constraints",
            resp_run_ok,
            [
                str(package_dir / "resp_fit_audit.json"),
                str(package_dir / "resp_backend_decision_audit.json"),
                str(package_dir / "residue_charge_table.csv"),
            ],
            "4/4 ORCA Opt+Freq+RESP jobs normal; ORCA-native RESP backend audited; constrained residuals < 1e-8 e; 3-decimal equivalence-preserving charges",
        ),
        _requirement(
            7,
            "GROMACS residue/force-field files generated from Foyer types and RESP charges",
            bool(rtp.get("success") and forcefield.get("success") and Path(rtp.get("rtp", "")).is_file()),
            [str(package_dir / "rtp_generation_audit.json"), str(package_dir / "forcefield_generation_audit.json")],
            f"residues={rtp.get('residues')} charge_totals={rtp.get('charge_totals')}",
        ),
        _requirement(
            8,
            "Parameter completeness reports zero missing parameters",
            bool(parameters.get("accepted") and parameters.get("missing_count") == 0 and parameters.get("runtime_grompp", {}).get("passed")),
            [str(package_dir / "parameter_completeness_audit.json"), parameters.get("runtime_grompp", {}).get("log", "")],
            f"missing_count={parameters.get('missing_count')} runtime_grompp={parameters.get('runtime_grompp', {}).get('passed')}",
        ),
        _requirement(
            9,
            "10-chain DP150 raw model with 120 aromatic crosslinks generated",
            bool(
                selection.get("accepted")
                and build.get("success")
                and build.get("original_repeat_slots") == 1500
                and build.get("crosslinked_residue_count") == 120
                and build.get("replaced_repeat_slots") == 240
            ),
            [str(package_dir / "crosslink_selection_report.json"), str(target_dir / "raw_build_audit.json")],
            f"repeat_slots={build.get('original_repeat_slots')} PXA={build.get('crosslinked_residue_count')} endpoints={build.get('special_bond_endpoint_count')}",
        ),
        _requirement(
            10,
            "pdb2gmx/specbond writes all expected special bonds",
            bool(
                topology.get("success")
                and topology.get("pdb2gmx", {}).get("linking_message_count") == 480
                and topology.get("special_bonds", {}).get("checked_count") == 480
                and topology.get("special_bonds", {}).get("missing_count") == 0
                and topology.get("special_bonds", {}).get("unexpected_boundary_bond_count") == 0
            ),
            [str(package_dir / "pdb2gmx_special_bond_check.json"), str(package_dir / "pdb2gmx_special_bond_check.csv")],
            f"checked={topology.get('special_bonds', {}).get('checked_count')} missing={topology.get('special_bonds', {}).get('missing_count')}",
        ),
        _requirement(
            11,
            "Latest cleanup loop reaches final geometry and force criteria",
            bool(
                cleanup.get("accepted")
                and final.get("accepted")
                and final.get("missing_params") == 0
                and final.get("bond_fail_count") == 0
                and final.get("piercing_count") == 0
                and final.get("angle_missing_params") == 0
                and final.get("angle_fail_count") == 0
                and final.get("Fmax") is not None
                and float(final["Fmax"]) < 500.0
            ),
            [str(package_dir / "cleanup_loop_audit.json"), str(package_dir / "final_qc.json")],
            f"missing={final.get('missing_params')} bond_fail={final.get('bond_fail_count')} piercing={final.get('piercing_count')} angle_fail={final.get('angle_fail_count')} angle_warn={final.get('angle_warn_count')} Fmax={final.get('Fmax')}",
        ),
        _requirement(
            12,
            "Smoke tests and relevant regressions pass",
            bool(compile_result["passed"] and smoke_result["passed"] and native.get("passed") and reference_integrity["passed"]),
            [compile_result["log"], smoke_result["log"], native["json"], reference_integrity["report_csv"]],
            f"compile={compile_result['passed']} smoke={smoke_result['passed']} native={native.get('passed')} references_unchanged={reference_integrity['passed']}",
        ),
        _requirement(
            13,
            "All required outputs and decisions are auditable",
            bool(required_files_ok and documentation_ok),
            [str(package_dir), str(discussion)],
            f"required_outputs={len(REQUIRED_OUTPUTS)} all_present={required_files_ok} discussion_updated={documentation_ok}",
        ),
    ]
    passed = all(row["passed"] for row in requirements)
    audit = {
        "created_at": utc_timestamp(),
        "goal": "goal_20260723_0.md",
        "package_dir": str(package_dir),
        "passed": passed,
        "requirements": requirements,
        "verification": {
            "compileall": compile_result,
            "smoke_tests": smoke_result,
            "native_regressions": native,
            "reference_integrity": reference_integrity,
        },
        "final_gate": {
            "missing_params": final.get("missing_params"),
            "bond_fail_count": final.get("bond_fail_count"),
            "piercing_count": final.get("piercing_count"),
            "Fmax": final.get("Fmax"),
            "angle_fail_count": final.get("angle_fail_count"),
            "angle_warn_count": final.get("angle_warn_count"),
            "angle_max_abs_delta_deg": final.get("angle_max_abs_delta_deg"),
            "gpu_used": final.get("gpu_used"),
        },
    }
    audit_json = package_dir / "goal_20260723_0_completion_audit.json"
    audit_csv = package_dir / "goal_20260723_0_completion_audit.csv"
    audit_md = package_dir / "goal_20260723_0_completion_audit.md"
    write_json(audit_json, audit)
    _write_requirements_csv(audit_csv, requirements)
    _write_markdown(audit_md, audit)

    artifact_paths = [package_dir / name for name in REQUIRED_OUTPUTS]
    artifact_paths.extend([audit_json, audit_csv, audit_md])
    manifest_path = package_dir / "run_manifest.json"
    previous = _read(manifest_path)
    manifest = {
        **previous,
        "updated_at": utc_timestamp(),
        "status": "complete" if passed else "verification_failed",
        "goal": str(PROJECT_ROOT / "goal_20260723_0.md"),
        "stage_status": {str(row["index"]): {"name": row["requirement"], "passed": row["passed"]} for row in requirements},
        "final_gate": audit["final_gate"],
        "completion_audit": str(audit_json),
        "artifacts": [
            {"path": str(path), "sha256": _sha256(path), "size_bytes": path.stat().st_size}
            for path in artifact_paths
            if path.is_file() and path != manifest_path
        ],
    }
    write_json(manifest_path, manifest)
    return audit
