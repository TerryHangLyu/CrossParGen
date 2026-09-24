#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Any


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _row(
    system: str,
    selector_path: Path,
    topology_path: Path,
    cleanup_dir: Path,
) -> dict[str, Any]:
    selector = _read(selector_path)
    topology = _read(topology_path)
    lammps = _read(cleanup_dir / "lammps_stage_audit.json")
    final = _read(cleanup_dir / "final_2D_cleanup_audit.json")
    connectivity = _read(cleanup_dir / "final_network_connectivity_audit.json")
    qc = final["final_qc"]
    membrane = final["membrane_geometry_qc"]
    health = lammps.get("engine_health", {})
    engine_path = Path(lammps.get("engine_log", ""))
    engine_text = (
        engine_path.read_text(encoding="utf-8", errors="replace")
        if engine_path.is_file()
        else ""
    )
    if not health:
        wall_times = re.findall(r"Total wall time:\s*(\S+)", engine_text)
        dangerous = [
            int(value)
            for value in re.findall(r"Dangerous builds\s*=\s*(\d+)", engine_text)
        ]
        health = {
            "total_wall_time": wall_times[-1] if wall_times else None,
            "dangerous_builds_total": sum(dangerous),
        }
    if not health.get("lammps_version"):
        version_match = re.search(r"^LAMMPS \((.+)\)$", engine_text, re.MULTILINE)
        health["lammps_version"] = version_match.group(1) if version_match else None
    polymer_charge = topology.get("polymer_network_charge_decimal_e")
    neutral_charge = topology.get("neutralized_total_charge_decimal_e")
    exact_decimal_charge = bool(topology.get("exact_decimal_charge_gate"))
    if polymer_charge is None:
        legacy_charge = topology.get("charged_topology_gate", {}).get("total_charge_e")
        polymer_charge = f"{float(legacy_charge):.3f}" if legacy_charge is not None else None
    if neutral_charge is None:
        legacy_neutral = topology.get("neutralized_total_charge_e")
        neutral_charge = f"{float(legacy_neutral):.3f}" if legacy_neutral is not None else None
    final_gro = cleanup_dir / "final_2D_em.gro"
    return {
        "system": system,
        "accepted": bool(
            selector.get("accepted")
            and topology.get("success")
            and lammps.get("success")
            and final.get("success")
            and connectivity.get("accepted")
        ),
        "crosslinks": selector.get("selected_link_count"),
        "chain_endpoint_cv": selector.get("chain_endpoint_cv"),
        "chain_pair_coverage": selector.get("chain_pair_coverage"),
        "min_partner_degree": selector.get("min_partner_degree"),
        "chain_pair_max": selector.get("chain_pair_max"),
        "special_bonds": topology.get("required_special_bonds"),
        "polymer_charge_e": polymer_charge,
        "chloride_count": topology.get("counterion_count"),
        "neutral_charge_e": neutral_charge,
        "charge_audit_mode": (
            "exact_decimal" if exact_decimal_charge else "legacy_float_topology_gate"
        ),
        "neutralized_missing_params": topology.get("neutralized_missing_params"),
        "lammps_wall_time": health.get("total_wall_time"),
        "lammps_version": health.get("lammps_version"),
        "lammps_restart_interval_steps": lammps.get("restart_policy", {}).get(
            "interval_steps"
        ),
        "lammps_dangerous_builds": health.get("dangerous_builds_total"),
        "fmax_kj_mol_nm": final.get("maximum_force_kj_mol_nm"),
        "missing_bond_params": qc.get("bond", {}).get("missing_param_count"),
        "missing_angle_params": qc.get("angle", {}).get("missing_params"),
        "bond_fail_count": qc.get("bond", {}).get("fail_count"),
        "angle_fail_count": qc.get("angle", {}).get("fail_count"),
        "piercing_count": qc.get("detect", {}).get("piercing_count"),
        "local_improper_warning_count": qc.get("planarity", {}).get("failure_count"),
        "complete_ring_planarity_fail_count": membrane.get("ring_planarity_fail_count"),
        "z_crossing_bond_count": membrane.get("z_crossing_bond_count"),
        "out_of_box_atom_count": membrane.get("out_of_box_atom_count"),
        "non_chloride_component_count": connectivity.get("component_count"),
        "largest_component_fraction": connectivity.get("largest_component_fraction"),
        "isolated_non_chloride_atoms": connectivity.get("isolated_atom_count"),
        "wrong_xlk_external_bond_count": len(
            connectivity.get("crosslinkers_with_wrong_external_bond_count", [])
        ),
        "final_gro_sha256": _sha256(final_gro),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare accepted 181/271/361 dry-2D runs")
    parser.add_argument("--project-dir", type=Path, default=Path.cwd())
    parser.add_argument("--run-root", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    run_root = args.run_root.resolve()
    rows = [
        _row(
            "181",
            project / "runs/system181_v5_generalized_20260820/selector_seed_1009179/selector_audit.json",
            project / "runs/system181_v5_generalized_20260820/package/generalized_topology_gate_audit.json",
            project / "runs/system181_make_dry_cleanup_20260820/formal",
        ),
        *[
            _row(
                system,
                run_root / f"system{system}/selector_seed_1009179/selector_audit.json",
                run_root
                / f"system{system}/crosslink_package_production/generalized_topology_gate_audit.json",
                run_root / f"system{system}/cleanup",
            )
            for system in ("271", "361")
        ],
    ]
    comparison = run_root / "comparison"
    comparison.mkdir(parents=True, exist_ok=True)
    csv_path = comparison / "system181_271_361_comparison.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    json_path = comparison / "system181_271_361_comparison.json"
    json_path.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    success = all(row["accepted"] for row in rows)
    print(json.dumps({"success": success, "csv": str(csv_path), "json": str(json_path)}, indent=2))
    if not success:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
