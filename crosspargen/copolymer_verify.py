from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


REQUIRED_OUTPUTS = (
    "run_manifest.json",
    "chemical_input_audit.json",
    "normalized_chemical_input.json",
    "residue_state_plan.json",
    "ordinary_foyer_typing_audit.json",
    "crosslinked_foyer_typing_audit.json",
    "resp_model_plan.json",
    "resp_equivalent_atoms.json",
    "resp_charge_constraints.json",
    "orca_execution_audit.json",
    "resp_backend_decision_audit.json",
    "resp_fit_audit.json",
    "residue_charge_table.csv",
    "charge_rounding_audit.json",
    "rtp_generation_audit.json",
    "improper_generation_audit.json",
    "specbond_generation_audit.json",
    "parameter_completeness_report.csv",
    "minimal_topology_test_audit.json",
    "packing_audit.json",
    "crosslink_selection_report.csv",
    "crosslink_insertion_map.csv",
    "raw_structure_audit.json",
    "pdb2gmx_special_bond_check.csv",
    "topology_augmentation_audit.json",
    "grompp_parameter_gate.json",
    "cleanup_loop_summary.csv",
    "cleanup_loop_audit.json",
    "final_qc.json",
    "regression_audit.json",
    "environment_audit.json",
)


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def verify_copolymer_goal(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    requirements: list[dict[str, Any]] = []

    def add(index: int, title: str, passed: bool, evidence: list[str], detail: str) -> None:
        requirements.append(
            {
                "index": index,
                "title": title,
                "passed": bool(passed),
                "evidence": evidence,
                "detail": detail,
            }
        )

    normalized = _read(package_dir / "normalized_chemical_input.json")
    chemical = _read(package_dir / "chemical_input_audit.json")
    observed_cu = [row["input"] for row in normalized["ordered_CU"]]
    exact_cu = [
        "[*]C(c1ccccc1)C[*]",
        "[*]CC[*]",
        "[*]C(O)C[*]",
    ]
    add(
        1,
        "Exact CLI chemical input is accepted and normalized",
        chemical.get("accepted")
        and observed_cu == exact_cu
        and normalized.get("branching_index") == 2
        and normalized["branching_residue"]["input"] == "[*]C[*]C[*]"
        and normalized["crosslinker"]["input"]
        == "[*]OC(=O)c1ccc(cc1)C(=O)O[*]",
        [
            str(package_dir / "chemical_input_audit.json"),
            str(package_dir / "normalized_chemical_input.json"),
        ],
        f"CU={observed_cu} branching_index={normalized.get('branching_index')}",
    )

    rtp = _read(package_dir / "rtp_generation_audit.json")
    add(
        2,
        "Five whole-CRU residue states have the required atom inventories",
        rtp.get("success")
        and rtp.get("atom_counts")
        == {"CRS": 30, "CRN": 29, "CRE": 30, "CRB": 27, "XLK": 16},
        [str(package_dir / "rtp_generation_audit.json")],
        f"atom_counts={rtp.get('atom_counts')}",
    )

    ordinary = _read(package_dir / "ordinary_foyer_typing_audit.json")
    crosslinked = _read(package_dir / "crosslinked_foyer_typing_audit.json")
    add(
        3,
        "Complete-context ordinary and crosslinked Foyer typing passes",
        ordinary.get("success")
        and crosslinked.get("success")
        and len(ordinary.get("assigned_atom_types", [])) == 89
        and len(crosslinked.get("assigned_atom_types", [])) == 190,
        [
            str(package_dir / "ordinary_foyer_typing_audit.json"),
            str(package_dir / "crosslinked_foyer_typing_audit.json"),
        ],
        (
            f"ordinary={len(ordinary.get('assigned_atom_types', []))} "
            f"crosslinked={len(crosslinked.get('assigned_atom_types', []))}"
        ),
    )

    orca = _read(package_dir / "orca_execution_audit.json")
    add(
        4,
        "All four real ORCA optimization/frequency/RESP jobs pass",
        orca.get("all_optimized_frequency_resp_complete")
        and orca.get("normal_termination_count") == 4,
        [str(package_dir / "orca_execution_audit.json")],
        (
            f"models={orca.get('model_count')} "
            f"normal={orca.get('normal_termination_count')}"
        ),
    )

    resp = _read(package_dir / "resp_fit_audit.json")
    backend = _read(package_dir / "resp_backend_decision_audit.json")
    add(
        5,
        "RESP net-charge and graph-equivalence constraints pass",
        resp.get("success")
        and backend.get("accepted")
        and float(backend.get("maximum_post_constraint_residual_e", 1.0)) < 1.0e-8,
        [
            str(package_dir / "resp_fit_audit.json"),
            str(package_dir / "resp_backend_decision_audit.json"),
            str(package_dir / "resp_equivalent_atoms.json"),
        ],
        f"max_residual={backend.get('maximum_post_constraint_residual_e')}",
    )

    rounding = _read(package_dir / "charge_rounding_audit.json")
    add(
        6,
        "Three-decimal RTP charge rounding preserves exact totals",
        rounding.get("accepted"),
        [
            str(package_dir / "charge_rounding_audit.json"),
            str(package_dir / "residue_charge_table.csv"),
        ],
        f"models={len(rounding.get('models', []))}",
    )

    forcefield = _read(package_dir / "forcefield_generation_audit.json")
    rtp_text = Path(rtp["rtp"]).read_text(encoding="utf-8", errors="replace")
    add(
        7,
        "Production RTP/specbond files contain fitted data and no placeholders",
        forcefield.get("success")
        and "placeholder" not in rtp_text.lower()
        and "[ CRS ]" in rtp_text
        and "[ XLK ]" in rtp_text,
        [
            str(package_dir / "forcefield_generation_audit.json"),
            rtp["rtp"],
        ],
        f"forcefield_success={forcefield.get('success')}",
    )

    provenance = _read(package_dir / "active_bonded_parameter_provenance.json")
    add(
        8,
        "Active bonded interactions have typed force-field provenance",
        provenance.get("accepted")
        and provenance.get("active_interaction_count", 0) > 0,
        [
            str(package_dir / "active_bonded_parameter_provenance.json"),
            str(package_dir / "active_bonded_parameter_provenance.csv"),
            str(package_dir / "merged_residue_forcefield_table.csv"),
        ],
        (
            f"unique={provenance.get('unique_typed_interaction_count')} "
            f"active={provenance.get('active_interaction_count')}"
        ),
    )

    parameters = _read(package_dir / "parameter_completeness_audit.json")
    add(
        9,
        "Parameter completeness has zero missing or ambiguous interactions",
        parameters.get("accepted")
        and parameters.get("missing_count") == 0
        and provenance.get("ambiguous_parameter_match_count") == 0,
        [
            str(package_dir / "parameter_completeness_audit.json"),
            str(package_dir / "parameter_completeness_report.csv"),
        ],
        (
            f"missing={parameters.get('missing_count')} "
            f"ambiguous={provenance.get('ambiguous_parameter_match_count')}"
        ),
    )

    minimal = _read(package_dir / "minimal_topology_test_audit.json")
    add(
        10,
        "Real minimal two-segment/one-linker pdb2gmx and grompp test passes",
        minimal.get("success")
        and minimal.get("special_bonds", {}).get("checked_count") == 2
        and minimal.get("chemistry_and_inventory", {}).get("passed"),
        [str(package_dir / "minimal_topology_test_audit.json")],
        (
            f"bonds={minimal.get('special_bonds', {}).get('checked_count')} "
            f"grompp={minimal.get('runtime_parameter_check', {}).get('passed')}"
        ),
    )

    raw = _read(package_dir / "raw_structure_audit.json")
    add(
        11,
        "Target inventory is exactly 10 chains x 50 CRUs with 200 branches and 100 linkers",
        raw.get("success")
        and raw.get("polymer_chain_count") == 10
        and raw.get("crus_per_chain") == 50
        and raw.get("residue_counts")
        == {"CRS": 10, "CRN": 280, "CRE": 10, "CRB": 200, "XLK": 100},
        [str(package_dir / "raw_structure_audit.json")],
        f"residue_counts={raw.get('residue_counts')}",
    )

    add(
        12,
        "Crosslink selection is balanced, interchain, unique, and network-connecting",
        raw.get("chain_graph_connected")
        and set(raw.get("selected_endpoints_per_chain", {}).values()) == {20}
        and raw.get("special_bond_endpoint_count") == 200,
        [
            str(package_dir / "packing_audit.json"),
            str(package_dir / "crosslink_selection_report.csv"),
        ],
        (
            f"connected={raw.get('chain_graph_connected')} "
            f"per_chain={raw.get('selected_endpoints_per_chain')}"
        ),
    )

    topology = _read(package_dir / "copolymer_topology_audit.json")
    special = topology.get("target", {}).get("special_bonds", {})
    add(
        13,
        "pdb2gmx creates exactly 200 of 200 expected special bonds",
        special.get("passed")
        and special.get("checked_count") == 200
        and special.get("missing_count") == 0
        and special.get("unexpected_boundary_bond_count") == 0,
        [
            str(package_dir / "copolymer_topology_audit.json"),
            str(package_dir / "pdb2gmx_special_bond_check.csv"),
        ],
        (
            f"checked={special.get('checked_count')} "
            f"missing={special.get('missing_count')}"
        ),
    )

    target_top = topology.get("target", {})
    add(
        14,
        "Production grompp succeeds with consistent topology and coordinate counts",
        target_top.get("runtime_parameter_check", {}).get("passed")
        and target_top.get("chemistry_and_inventory", {}).get("atom_counts_match"),
        [
            str(package_dir / "grompp_parameter_gate.json"),
            str(package_dir / "copolymer_topology_audit.json"),
        ],
        (
            f"grompp={target_top.get('runtime_parameter_check', {}).get('passed')} "
            f"atoms={target_top.get('chemistry_and_inventory', {}).get('topology_atom_count')}"
        ),
    )

    cleanup = _read(package_dir / "cleanup_loop_audit.json")
    add(
        15,
        "Validated cleanup controller runs on the actual target",
        bool(cleanup.get("em_attempts"))
        and cleanup.get("final_em_gro")
        and cleanup.get("start_gro") == "conf.gro",
        [str(package_dir / "cleanup_loop_audit.json")],
        (
            f"repair_rounds={len(cleanup.get('repair_attempts', []))} "
            f"em_attempts={len(cleanup.get('em_attempts', []))}"
        ),
    )

    final = _read(package_dir / "final_qc.json")
    add(
        16,
        "Final post-EM structure passes force and all structural QC gates",
        final.get("accepted")
        and final.get("missing_params") == 0
        and final.get("bond_fail_count") == 0
        and final.get("piercing_count") == 0
        and final.get("angle_missing_params") == 0
        and final.get("angle_fail_count") == 0
        and final.get("planarity_failure_count") == 0
        and float(final.get("Fmax", 1.0e9)) < 500.0,
        [str(package_dir / "final_qc.json"), str(final.get("final_structure", ""))],
        (
            f"bond={final.get('bond_fail_count')} piercing={final.get('piercing_count')} "
            f"angle={final.get('angle_fail_count')} "
            f"planarity={final.get('planarity_failure_count')} Fmax={final.get('Fmax')}"
        ),
    )

    regression = _read(package_dir / "regression_audit.json")
    add(
        17,
        "Mainline smoke and protected-workflow regressions pass",
        regression.get("passed"),
        [str(package_dir / "regression_audit.json")],
        (
            f"smoke={regression.get('smoke_tests', {}).get('passed')} "
            f"hashes={regression.get('protected_reference_hashes', {}).get('passed')}"
        ),
    )

    missing_outputs = [
        str(package_dir / name)
        for name in REQUIRED_OUTPUTS
        if not (package_dir / name).is_file()
    ]
    prior_passed = all(row["passed"] for row in requirements)
    add(
        18,
        "Completion audit maps every criterion to direct evidence",
        prior_passed and not missing_outputs,
        [str(package_dir / name) for name in REQUIRED_OUTPUTS],
        f"missing_required_outputs={missing_outputs}",
    )

    passed = all(row["passed"] for row in requirements)
    audit = {
        "created_at": utc_timestamp(),
        "goal": "goal_20260724_0.md",
        "package_dir": str(package_dir),
        "requirement_count": len(requirements),
        "requirements": requirements,
        "missing_required_outputs": missing_outputs,
        "passed": passed,
    }
    json_path = package_dir / "goal_20260724_0_completion_audit.json"
    csv_path = package_dir / "goal_20260724_0_completion_audit.csv"
    md_path = package_dir / "goal_20260724_0_completion_audit.md"
    write_json(json_path, audit)
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("index", "title", "passed", "detail", "evidence"),
        )
        writer.writeheader()
        for row in requirements:
            writer.writerow({**row, "evidence": " | ".join(row["evidence"])})
    lines = [
        "# Goal 20260724_0 Completion Audit",
        "",
        f"Overall passed: `{str(passed).lower()}`",
        "",
        "| # | Passed | Requirement | Detail |",
        "|---:|:---:|---|---|",
    ]
    for row in requirements:
        detail = str(row["detail"]).replace("|", "\\|").replace("\n", " ")
        lines.append(
            f"| {row['index']} | {'yes' if row['passed'] else 'no'} | "
            f"{row['title']} | {detail} |"
        )
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return audit
