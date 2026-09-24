#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Any

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.topology import audit_network_connectivity


SYSTEMS = ("181", "271", "361")


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _gromacs_version(log_path: Path) -> str | None:
    if not log_path.is_file():
        return None
    match = re.search(
        r"^GROMACS version:\s*(\S+)",
        log_path.read_text(encoding="utf-8", errors="replace"),
        re.MULTILINE,
    )
    return match.group(1) if match else None


def _annealing_wall_seconds(formal_dir: Path) -> float:
    total = 0.0
    for path in sorted(formal_dir.glob("formal_annealing_segment*_mdrun.stdout")):
        text = path.read_text(encoding="utf-8", errors="replace")
        matches = re.findall(
            r"Time:\s+[0-9.]+\s+([0-9.]+)\s+[0-9.]+", text
        )
        if matches:
            total += float(matches[-1])
    return total


def _required_artifacts(
    system_dir: Path, package_dir: Path, candidate_index: int
) -> list[Path]:
    forcefield_dirs = sorted((package_dir / "generated_forcefield").glob("*.ff"))
    forcefield = forcefield_dirs[0] if forcefield_dirs else package_dir / "MISSING.ff"
    return [
        system_dir / "target_system.json",
        system_dir / "candidate_set_pareto_selection.json",
        package_dir / "chemical_input_audit.json",
        package_dir / "cu_state_resp_fit_audit.json",
        package_dir
        / "cru_neighborhood_typing/ordinary_cru_neighborhood_foyer_typing_audit.json",
        package_dir / "cu_state_projected_atom_types_audit.json",
        package_dir
        / "generated_forcefield/cu_state_gromacs_forcefield_package_audit.json",
        forcefield / "aminoacids.rtp",
        forcefield / "aminoacids.hdb",
        forcefield / "specbond.dat",
        package_dir / "uncrosslinked_dry_build_audit.json",
        package_dir / "first_dry_relaxation_audit.json",
        package_dir
        / f"pinned_v5_selector/candidate_{candidate_index:02d}/selector_audit.json",
        package_dir / "system181_full_raw_build_audit.json",
        package_dir / "neutral_final_validation_audit.json",
        package_dir / "make_dry_style_cleanup/lammps_stage_audit.json",
        package_dir / "cleanup_loop_audit.json",
        package_dir / "formal_annealing_audit.json",
        package_dir / "dry2d_completion_audit.json",
        system_dir / "make_membrane_crosslinked/selected_dry_crosslinked_membrane.gro",
        system_dir / "make_membrane_crosslinked/topol.top",
    ]


def _system_row(system_dir: Path, system: str) -> tuple[dict[str, Any], dict[str, Any]]:
    selection = _read(system_dir / "candidate_set_pareto_selection.json")
    candidate_index = int(selection["selected_candidate_index"])
    package_dir = Path(selection["selected_package_dir"])
    completion = _read(package_dir / "dry2d_completion_audit.json")
    target = _read(system_dir / "target_system.json")
    selected_dir = system_dir / "make_membrane_crosslinked"
    final_gro = selected_dir / "selected_dry_crosslinked_membrane.gro"
    final_top = selected_dir / "topol.top"
    connectivity = audit_network_connectivity(final_top, final_gro)
    write_json(system_dir / "final_network_connectivity_audit.json", connectivity)

    required = _required_artifacts(system_dir, package_dir, candidate_index)
    missing = [str(path) for path in required if not path.is_file()]
    manifest = {
        "created_at": utc_timestamp(),
        "system": system,
        "selected_candidate_index": candidate_index,
        "selected_package_dir": str(package_dir),
        "artifacts": [
            {
                "path": str(path),
                "exists": path.is_file(),
                "sha256": _sha256(path) if path.is_file() else None,
            }
            for path in required
        ],
        "missing": missing,
        "complete": not missing,
    }
    write_json(system_dir / "required_output_manifest.json", manifest)

    metrics = completion["candidate_final_selection"]["selected_metrics"]
    acceptance = completion["post_annealing_dry_qc"]["acceptance"]
    topology = completion["topology"]
    counterions = completion["counterions"]
    resp = _read(package_dir / "cu_state_resp_fit_audit.json")
    typing = _read(
        package_dir
        / "cru_neighborhood_typing/ordinary_cru_neighborhood_foyer_typing_audit.json"
    )
    forcefield = _read(
        package_dir
        / "generated_forcefield/cu_state_gromacs_forcefield_package_audit.json"
    )
    lammps = _read(package_dir / "make_dry_style_cleanup/lammps_stage_audit.json")
    formal_dir = package_dir / "formal_annealing"
    gromacs_log = formal_dir / "formal_post_em.log"
    row = {
        "system": system,
        "accepted": bool(
            selection.get("accepted")
            and completion.get("accepted")
            and connectivity.get("accepted")
            and not missing
        ),
        "selected_candidate_index": candidate_index,
        "chemistry_fingerprint": target["chemistry_fingerprint"],
        "target_fingerprint": target["target_fingerprint"],
        "chains": target["chains"],
        "cus_per_chain": target["cus_per_chain"],
        "eligible_sites": target["eligible_sites_total"],
        "crosslinks": int(float(metrics["n_crosslinkers"])),
        "special_bonds_checked": topology["specbond_check"]["checked"],
        "special_bonds_missing": topology["specbond_check"]["missing"],
        "cross_special_bond_improper_failures": topology[
            "cross_special_bond_improper_augmentation"
        ]["failure_count"],
        "expected_vs_written_improper_accepted": topology[
            "improper_expected_vs_written"
        ]["accepted"],
        "counterions": counterions["counterion_count"],
        "neutral_charge_e": counterions["effective_total_charge_e"],
        "resp_success": resp["success"],
        "resp_production_ready": resp["production_ready"],
        "resp_missing_successful_models": len(resp["missing_successful_models"]),
        "resp_max_constraint_residual_e": resp[
            "maximum_post_constraint_residual_e"
        ],
        "foyer_typing_success": typing["success"],
        "foyer_version": typing["foyer_version"],
        "gromacs_forcefield_package_success": forcefield["success"],
        "gromacs_forcefield_production_ready": forcefield["production_ready"],
        "foyer_gromacs_type_mapping_accepted": forcefield[
            "foyer_gromacs_type_mapping_accepted"
        ],
        "atoms": int(float(metrics["atoms"])),
        "box_x_nm": float(metrics["box_x"]),
        "box_y_nm": float(metrics["box_y"]),
        "box_z_nm": float(metrics["box_z"]),
        "fmax_kj_mol_nm": acceptance["Fmax"],
        "missing_params": acceptance["missing_params"],
        "bond_fail_count": acceptance["bond_fail_count"],
        "angle_fail_count": acceptance["angle_fail_count"],
        "piercing_count": acceptance["piercing_count"],
        "complete_ring_planarity_fail_count": acceptance[
            "wrapped_production_ring_planarity_fail_count"
        ],
        "local_substituent_planarity_warning_count": acceptance[
            "planarity_failure_count"
        ],
        "z_crossing_bond_count": acceptance[
            "wrapped_production_z_crossing_bond_count"
        ],
        "out_of_box_atom_count": acceptance[
            "wrapped_production_out_of_box_atom_count"
        ],
        "chain_endpoint_cv": float(metrics["chain_endpoint_cv"]),
        "chain_pair_coverage": int(float(metrics["chain_pair_coverage"])),
        "min_partner_degree": int(float(metrics["min_partner_degree"])),
        "chain_pair_max": int(float(metrics["chain_pair_max"])),
        "xl_xy5_cv": float(metrics["xl_xy5_cv"]),
        "xl_z10_cv": float(metrics["xl_z10_cv"]),
        "thickness_cv": float(metrics["thickness_cv"]),
        "inplane_ratio": float(metrics["inplane_ratio"]),
        "non_chloride_component_count": connectivity["component_count"],
        "largest_component_fraction": connectivity["largest_component_fraction"],
        "wrong_xlk_external_bond_count": len(
            connectivity["crosslinkers_with_wrong_external_bond_count"]
        ),
        "gromacs_version": _gromacs_version(gromacs_log),
        "formal_annealing_simulated_ns": completion["formal_annealing"][
            "total_time_ns"
        ],
        "formal_annealing_wall_seconds": round(
            _annealing_wall_seconds(formal_dir), 3
        ),
        "lammps_version": lammps.get("engine_health", {}).get("lammps_version"),
        "lammps_wall_time": lammps.get("engine_health", {}).get(
            "total_wall_time"
        ),
        "final_gro": str(final_gro),
        "final_gro_sha256": _sha256(final_gro),
        "final_topology": str(final_top),
        "final_topology_sha256": _sha256(final_top),
        "required_output_manifest_complete": not missing,
    }
    return row, manifest


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Write the final 181/271/361 imidazole-series goal audit"
    )
    parser.add_argument("--run-root", type=Path, required=True)
    args = parser.parse_args()
    run_root = args.run_root.resolve()
    comparison_dir = run_root / "comparison"
    comparison_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    manifests: dict[str, Any] = {}
    for system in SYSTEMS:
        row, manifest = _system_row(run_root / f"system{system}", system)
        rows.append(row)
        manifests[system] = manifest

    csv_path = comparison_dir / "imidazole_181_271_361_comparison.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    json_path = comparison_dir / "imidazole_181_271_361_comparison.json"
    json_path.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")

    accepted = all(row["accepted"] for row in rows)
    completion = {
        "created_at": utc_timestamp(),
        "goal": "goal_20260821_0.md",
        "accepted": accepted,
        "systems": {row["system"]: row for row in rows},
        "required_output_manifests": manifests,
        "comparison_csv": str(csv_path),
        "comparison_json": str(json_path),
        "remaining_failures": [row["system"] for row in rows if not row["accepted"]],
    }
    audit_json = comparison_dir / "GOAL_COMPLETION_AUDIT.json"
    write_json(audit_json, completion)

    table_rows = "\n".join(
        "| {system} | {selected_candidate_index} | {accepted} | {fmax_kj_mol_nm:.3f} "
        "| {xl_xy5_cv:.4f} | {xl_z10_cv:.4f} | {thickness_cv:.4f} "
        "| {non_chloride_component_count} |".format(**row)
        for row in rows
    )
    audit_md = comparison_dir / "GOAL_COMPLETION_AUDIT.md"
    audit_md.write_text(
        "# Goal 20260821_0 Completion Audit\n\n"
        f"Accepted: **{accepted}**\n\n"
        "| System | Candidate | Accepted | Fmax | xy CV | z CV | Thickness CV | Components |\n"
        "|---|---:|---|---:|---:|---:|---:|---:|\n"
        f"{table_rows}\n\n"
        "All component counts exclude chloride ions. Detailed chemistry, topology, "
        "geometry, engine, runtime, checksum, and provenance fields are stored in "
        "`GOAL_COMPLETION_AUDIT.json` and the comparison files.\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "accepted": accepted,
                "csv": str(csv_path),
                "json": str(json_path),
                "audit": str(audit_json),
            },
            indent=2,
        )
    )
    if not accepted:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
