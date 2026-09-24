from __future__ import annotations

from pathlib import Path
from typing import Any

from .audit import read_json, write_csv_rows, write_json
from .cleanup import evaluate_cleanup_file
from .replacement import audit_fragment_replacement_outputs
from .references import ReferencePaths
from .topology import endpoints_from_mapping_json, endpoints_from_pairs, write_special_bond_check


def _row(requirement: str, passed: bool, evidence: Path | str, **detail: Any) -> dict[str, Any]:
    return {
        "requirement": requirement,
        "passed": passed,
        "evidence": str(evidence),
        "detail": detail,
    }


def _flatten_detail(detail: dict[str, Any]) -> str:
    chunks = []
    for key, value in detail.items():
        if isinstance(value, (dict, list)):
            chunks.append(f"{key}={value!r}")
        else:
            chunks.append(f"{key}={value}")
    return "; ".join(chunks)


def audit_charge_constraints(refs: ReferencePaths) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []

    ps_charge_path = refs.ps_dvb / "inputs" / "ps_dvb_charge_constraints.json"
    ps_rtp_audit_path = refs.ps_dvb / "ps_dvb_rtp_charge_audit.json"
    if ps_charge_path.exists() and ps_rtp_audit_path.exists():
        charge = read_json(ps_charge_path)
        rtp = read_json(ps_rtp_audit_path)
        pdv = (rtp.get("residue_charge_summaries") or {}).get("PDV") or {}
        passed = (
            charge.get("net_charge") == 0
            and (charge.get("expected_residue_net_charges") or {}).get("PDV") == 0
            and rtp.get("error_count") == 0
            and abs(float(pdv.get("charge_sum", 999.0))) < 0.001
        )
        rows.append(
            _row(
                "PS-DVB RESP/RTP charge constraint is explicit and internally consistent",
                passed,
                ps_rtp_audit_path,
                net_charge=charge.get("net_charge"),
                expected_pdv_charge=(charge.get("expected_residue_net_charges") or {}).get("PDV"),
                pdv_rtp_charge_sum=pdv.get("charge_sum"),
                rtp_error_count=rtp.get("error_count"),
            )
        )
    else:
        rows.append(
            _row(
                "PS-DVB RESP/RTP charge constraint is explicit and internally consistent",
                False,
                ps_charge_path,
                missing=[str(path) for path in (ps_charge_path, ps_rtp_audit_path) if not path.exists()],
            )
        )

    reg_config_path = refs.regression_20260702 / "regression_config.json"
    input_copy_path = refs.regression_20260702 / "sample_01" / "input_copy_audit.json"
    if reg_config_path.exists() and input_copy_path.exists():
        config = read_json(reg_config_path)
        copied = read_json(input_copy_path)
        net_charge = (config.get("crosslinked_fragment") or {}).get("net_charge")
        passed = net_charge == 2 and copied.get("fragment_net_charge") == 2
        rows.append(
            _row(
                "20260702 crosslinked fragment net charge is explicitly +2",
                passed,
                reg_config_path,
                config_net_charge=net_charge,
                copied_fragment_net_charge=copied.get("fragment_net_charge"),
            )
        )
    else:
        rows.append(
            _row(
                "20260702 crosslinked fragment net charge is explicitly +2",
                False,
                reg_config_path,
                missing=[str(path) for path in (reg_config_path, input_copy_path) if not path.exists()],
            )
        )

    return rows


def audit_native_regressions(refs: ReferencePaths, out_dir: Path) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []

    ps_replacement_json = out_dir / "ps_dvb_fragment_replacement_audit.json"
    ps_replacement = audit_fragment_replacement_outputs(
        insertion_csv=refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_insertion_map.csv",
        endpoint_csv=refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_endpoint_mapping.csv",
        out_structure=refs.ps_dvb / "work_ps_dvb_spacing4" / "out_ps_dvb_crosslinked.pdb",
        expected_fragment_count=120,
        expected_endpoint_count=480,
        out_json=ps_replacement_json,
        build_audit_json=refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_crosslinked_pdb_build_audit.json",
    )
    rows.append(
        _row(
            "PS-DVB fragment replacement output audit passes",
            bool(ps_replacement["passed"]),
            ps_replacement_json,
            inserted_fragment_count=ps_replacement["inserted_fragment_count"],
            endpoint_row_count=ps_replacement["endpoint_row_count"],
        )
    )

    ps_specbond_json = out_dir / "ps_dvb_specbond_check.json"
    ps_specbond = write_special_bond_check(
        top_path=refs.ps_dvb / "work_ps_dvb_spacing4" / "topol.top",
        insertion_csv=refs.ps_dvb / "work_ps_dvb_spacing4" / "ps_dvb_insertion_map.csv",
        endpoints=endpoints_from_mapping_json(refs.ps_dvb / "inputs" / "ps_dvb_fragment_mapping.json"),
        out_csv=out_dir / "ps_dvb_specbond_check.csv",
        summary_json=ps_specbond_json,
    )
    rows.append(
        _row(
            "PS-DVB topology contains all expected special bonds",
            ps_specbond["passed"],
            ps_specbond_json,
            checked=ps_specbond["checked"],
            missing=ps_specbond["missing"],
        )
    )

    ps_cleanup_json = out_dir / "ps_dvb_cleanup_qc.json"
    ps_cleanup = evaluate_cleanup_file(
        refs.ps_dvb / "ps_dvb_spacing4_emtol100_localrunner_cleanup_audit.json",
        ps_cleanup_json,
    )
    rows.append(_row("PS-DVB final cleanup QC is clean", bool(ps_cleanup["passed"]), ps_cleanup_json, qc=ps_cleanup))

    reg_replacement_json = out_dir / "regression_20260702_fragment_replacement_audit.json"
    reg_replacement = audit_fragment_replacement_outputs(
        insertion_csv=refs.regression_20260702 / "sample_01" / "insertion_map.csv",
        endpoint_csv=refs.regression_20260702 / "sample_01" / "endpoint_mapping.csv",
        out_structure=refs.regression_20260702 / "sample_01" / "conf.gro",
        expected_fragment_count=120,
        expected_endpoint_count=480,
        out_json=reg_replacement_json,
    )
    rows.append(
        _row(
            "20260702 fragment replacement output audit passes",
            bool(reg_replacement["passed"]),
            reg_replacement_json,
            inserted_fragment_count=reg_replacement["inserted_fragment_count"],
            endpoint_row_count=reg_replacement["endpoint_row_count"],
        )
    )

    reg_specbond_json = out_dir / "regression_20260702_specbond_check.json"
    reg_specbond = write_special_bond_check(
        top_path=refs.regression_20260702 / "sample_01" / "topol.top",
        insertion_csv=refs.regression_20260702 / "sample_01" / "insertion_map.csv",
        endpoints=endpoints_from_pairs(["C01:C0Y", "C02:C0X", "C03:C0Y", "C04:C0X"]),
        out_csv=out_dir / "regression_20260702_specbond_check.csv",
        summary_json=reg_specbond_json,
    )
    rows.append(
        _row(
            "20260702 topology contains all expected special bonds",
            reg_specbond["passed"],
            reg_specbond_json,
            checked=reg_specbond["checked"],
            missing=reg_specbond["missing"],
        )
    )

    reg_cleanup_json = out_dir / "regression_20260702_cleanup_qc.json"
    reg_cleanup = evaluate_cleanup_file(
        refs.regression_20260702 / "sample_01" / "generalized_cleanup_conda_lmp_summary.json",
        reg_cleanup_json,
    )
    rows.append(_row("20260702 final cleanup QC is clean", bool(reg_cleanup["passed"]), reg_cleanup_json, qc=reg_cleanup))

    cleanup50_json = out_dir / "cleanup50_qc.json"
    cleanup50 = evaluate_cleanup_file(
        refs.cleanup_50 / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50.csv",
        cleanup50_json,
    )
    rows.append(_row("Latest cleanup workflow preserves 50/50 accepted samples", bool(cleanup50["passed"]), cleanup50_json, qc=cleanup50))

    rows.extend(audit_charge_constraints(refs))

    table_rows = [
        {
            "requirement": row["requirement"],
            "passed": row["passed"],
            "evidence": row["evidence"],
            "detail": _flatten_detail(row["detail"]),
        }
        for row in rows
    ]
    csv_path = out_dir / "native_regression_audit.csv"
    write_csv_rows(csv_path, table_rows, fieldnames=["requirement", "passed", "evidence", "detail"])
    audit = {
        "workflow": "crosspargen_native_regression_audit",
        "out_dir": str(out_dir),
        "csv": str(csv_path),
        "requirements": rows,
        "passed": all(bool(row["passed"]) for row in rows),
    }
    json_path = out_dir / "native_regression_audit.json"
    write_json(json_path, audit)
    audit["json"] = str(json_path)
    return audit
