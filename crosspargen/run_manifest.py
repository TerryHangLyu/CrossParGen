from __future__ import annotations

from pathlib import Path

from .audit import utc_timestamp, write_json


def create_run_manifest(run_dir: Path, name: str, project_root: Path) -> Path:
    run_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "created_at": utc_timestamp(),
        "name": name,
        "project_root": str(project_root.resolve()),
        "policy": {
            "old_reference_folders_are_read_only": True,
            "all_generated_outputs_under_this_run_dir": True,
            "major_steps_emit_json_or_csv_audits": True,
        },
        "planned_stages": [
            "input_chemistry",
            "resp_charge_constraints",
            "residue_and_forcefield_generation",
            "fragment_replacement",
            "pdb2gmx_specbond_check",
            "post_crosslink_cleanup",
            "final_qc",
        ],
        "reference_behavior_template": "goal_20260713_1",
    }
    path = run_dir / "run_manifest.json"
    write_json(path, manifest)
    return path
