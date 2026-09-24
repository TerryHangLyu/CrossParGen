#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.membrane_geometry_qc import run_membrane_visual_geometry_qc
from crosspargen.pe_aromatic_cleanup import _qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit neutralized raw post-crosslink geometry before cleanup")
    parser.add_argument("--topology-gate-audit", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=32)
    args = parser.parse_args()
    gate_path = args.topology_gate_audit.resolve()
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    if not gate.get("success"):
        raise ValueError("Pre-cleanup QC requires a successful topology gate")
    counterions = gate["counterion_insertion"]
    source_gro = Path(counterions["output_gro"]).resolve()
    source_top = Path(counterions["output_topology"]).resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_gro, output_dir / "conf.gro")
    shutil.copy2(source_top, output_dir / "topol.top")

    geometry = _qc(output_dir, "conf.gro", "pre_cleanup", args.jobs)
    membrane = run_membrane_visual_geometry_qc(
        output_dir,
        gro="conf.gro",
        prefix="pre_cleanup_membrane_geometry_qc",
        pbc_dimensions="xy",
    )
    completed = bool(
        int(geometry.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(geometry.get("angle", {}).get("missing_params", -1)) == 0
        and gate["charged_topology_gate"].get("missing_params") == 0
        and gate["charged_topology_gate"].get("specbond_check", {}).get("passed") is True
        and gate["charged_topology_gate"].get("improper_expected_vs_written", {}).get("accepted") is True
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "neutralized_raw_post_crosslink_pre_cleanup_qc",
        "success": completed,
        "interpretation": (
            "success means the raw structure is topology/parameter/QC-readable; "
            "bond, angle, piercing, planarity, and box failures are recorded inputs "
            "to cleanup and are not accepted as final geometry"
        ),
        "topology_gate_audit": str(gate_path),
        "source_gro": str(source_gro),
        "source_topology": str(source_top),
        "local_gro": str(output_dir / "conf.gro"),
        "local_topology": str(output_dir / "topol.top"),
        "geometry_qc": geometry,
        "membrane_geometry_qc": membrane,
        "raw_defects": {
            "bond_fail_count": geometry.get("bond", {}).get("fail_count"),
            "angle_fail_count": geometry.get("angle", {}).get("fail_count"),
            "piercing_count": geometry.get("detect", {}).get("piercing_count"),
            "planarity_failure_count": geometry.get("planarity", {}).get("failure_count"),
            "z_crossing_bond_count": membrane.get("z_crossing_bond_count"),
            "out_of_box_atom_count": membrane.get("out_of_box_atom_count"),
        },
    }
    write_json(output_dir / "pre_cleanup_qc_audit.json", audit)
    print(json.dumps({"success": completed, "raw_defects": audit["raw_defects"]}, indent=2))
    if not completed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
