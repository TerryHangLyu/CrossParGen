#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path
from typing import Any

from crosspargen.audit import utc_timestamp, write_json


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Materialize the stable output names required by goal_20260820_0"
    )
    parser.add_argument("--system-dir", type=Path, required=True)
    args = parser.parse_args()
    system_dir = args.system_dir.resolve()
    projection_path = system_dir / "chemistry/chemistry_registry_projection_audit.json"
    projection = _read(projection_path)
    write_json(system_dir / "normalized_chemical_input.json", projection["target_input"])

    copy_map = {
        "chemistry/chemistry_registry_projection_audit.json": "chemistry_reuse_or_generation_audit.json",
        "uncrosslinked_build/ordered_template_audit.json": "polyconf_template_audit.json",
        "uncrosslinked_build/polyconf_dry_build_audit.json": "uncrosslinked_build_audit.json",
        "first_dry_relaxation_11ns/first_dry_relaxation_audit.json": "first_dry_relaxation_audit.json",
        "selector_seed_1009179/selector_audit.json": "balanced_selector_audit.json",
        "selector_seed_1009179/selected_pairs.csv": "selected_pairs.csv",
        "reaction_seed_1009179/reaction_application_audit.json": "reaction_application_audit.json",
        "crosslink_package_production/generalized_topology_gate_audit.json": "topology_special_bond_improper_audit.json",
        "cleanup/prepare_audit.json": "prepare_audit.json",
        "cleanup/lammps_stage_audit.json": "lammps_stage_audit.json",
        "cleanup/post_make_dry_repair_audit.json": "post_make_dry_repair_audit.json",
        "cleanup/final_2D_cleanup_audit.json": "final_2D_cleanup_audit.json",
        "cleanup/final_network_connectivity_audit.json": "final_network_connectivity_audit.json",
        "cleanup/final_2D_em.gro": "final_2D_em.gro",
        "cleanup/final_2D_em_xy_unwrapped_visualization.gro": "final_2D_em_xy_unwrapped_visualization.gro",
        "cleanup/topol.top": "topol.top",
        "cleanup/CLEANUP_REPORT.md": "CLEANUP_REPORT.md",
    }
    copied: list[dict[str, Any]] = []
    missing: list[str] = []
    for source_name, target_name in copy_map.items():
        source = system_dir / source_name
        target = system_dir / target_name
        if not source.is_file():
            missing.append(source_name)
            continue
        shutil.copy2(source, target)
        copied.append(
            {
                "source": str(source),
                "target": str(target),
                "sha256": _sha256(target),
            }
        )

    topology_gate_path = (
        system_dir / "crosslink_package_production/generalized_topology_gate_audit.json"
    )
    if topology_gate_path.is_file():
        gate = _read(topology_gate_path)
        neutral_audit = {
            "created_at": utc_timestamp(),
            "success": bool(gate.get("success") and gate.get("exact_decimal_charge_gate")),
            "polymer_network_charge_decimal_e": gate.get(
                "polymer_network_charge_decimal_e"
            ),
            "expected_polymer_network_charge_decimal_e": gate.get(
                "expected_polymer_network_charge_decimal_e"
            ),
            "counterion_count": gate.get("counterion_count"),
            "neutralized_total_charge_decimal_e": gate.get(
                "neutralized_total_charge_decimal_e"
            ),
            "source_audit": str(topology_gate_path),
        }
        write_json(system_dir / "neutral_charge_audit.json", neutral_audit)
    else:
        missing.append("neutral_charge_audit.json (topology gate not yet available)")

    manifest = {
        "created_at": utc_timestamp(),
        "system_dir": str(system_dir),
        "copied": copied,
        "missing_not_yet_materialized": missing,
        "complete": not missing,
    }
    write_json(system_dir / "required_output_manifest.json", manifest)
    print(json.dumps({"complete": not missing, "missing": missing}, indent=2))


if __name__ == "__main__":
    main()
