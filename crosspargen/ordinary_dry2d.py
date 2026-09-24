from __future__ import annotations

from pathlib import Path
import shutil
from typing import Any

from .audit import utc_timestamp, write_json


def complete_ordinary_dry2d(
    package_dir: Path,
    *,
    system: str,
    source_package: Path,
    target_payload: dict[str, Any],
    target_stage_audits: dict[str, Any],
    runtime_tools: dict[str, Any],
    reuse: dict[str, Any],
    bonded_coverage_gate: dict[str, Any],
    unlinked: dict[str, Any],
    first_relax: dict[str, Any],
    source_cleanup: dict[str, Any],
    final_annealing: dict[str, Any],
    final_annealing_required: bool,
    chains: int,
    cus_per_chain: int,
    requested_crosslink_stages: dict[str, bool],
) -> dict[str, Any]:
    """Package an accepted ordinary dry film and record skipped reaction stages."""

    target_dir = package_dir / "make_membrane_uncrosslinked"
    source_structure = Path(
        str(
            final_annealing.get("final_structure")
            or source_cleanup.get("final_structure")
            or first_relax.get("relaxed_structure", "")
        )
    )
    source_topology = Path(
        str(
            final_annealing.get("final_topology")
            or source_cleanup.get("final_topology")
            or first_relax.get("relaxed_topology", "")
        )
    )
    outputs_exist = source_structure.is_file() and source_topology.is_file()
    accepted = bool(
        reuse.get("accepted")
        and bonded_coverage_gate.get("accepted")
        and unlinked.get("accepted")
        and first_relax.get("accepted")
        and source_cleanup.get("accepted")
        and (not final_annealing_required or final_annealing.get("accepted"))
        and outputs_exist
    )
    final_structure = target_dir / "selected_dry_uncrosslinked_membrane.gro"
    final_topology = target_dir / "topol.top"
    if accepted:
        target_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source_structure, final_structure)
        shutil.copy2(source_topology, final_topology)

    skipped_reason = (
        "not_applicable: chemical input contains no branching residue, "
        "branching index, or crosslinker"
    )
    skipped_stages = {
        stage: {
            "executed": False,
            "required": False,
            "status": "not_applicable",
            "reason": skipped_reason,
        }
        for stage in (
            "balanced_crosslink_selector",
            "crosslinker_insertion",
            "specbond_crosslink_topology",
            "counterion_insertion",
            "post_crosslink_cleanup",
            "post_crosslink_formal_annealing",
            "crosslinked_annealing_energy_saturation_search",
            "crosslinked_candidate_selection",
        )
    }
    dry_stage_complete = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_uncrosslinked_output_package",
        "accepted": accepted,
        "polymer_mode": "ordinary_polymer",
        "target_dir": str(target_dir),
        "final_structure": str(final_structure) if accepted else None,
        "final_topology": str(final_topology) if accepted else None,
        "reason_not_created": None if accepted else "ordinary final gates did not pass",
    }
    write_json(package_dir / "dry_stage_complete.json", dry_stage_complete)
    if accepted:
        write_json(target_dir / "dry_stage_complete.json", dry_stage_complete)

    required_gate_status = {
        "pre_dynamics_bonded_parameter_coverage": bool(
            bonded_coverage_gate.get("accepted")
        ),
        "build_uncrosslinked_dry_membrane": bool(unlinked.get("accepted")),
        "run_first_dry_em_annealing_and_post_em": bool(first_relax.get("accepted")),
        "run_non_crosslinked_final_cleanup": bool(source_cleanup.get("accepted")),
        "run_non_crosslinked_final_annealing_until_energy_saturated": bool(
            not final_annealing_required or final_annealing.get("accepted")
        ),
        "copy_selected_output_to_make_membrane_uncrosslinked": accepted,
    }
    completion = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_integrated_system_completion",
        "system": system,
        "polymer_mode": "ordinary_polymer",
        "accepted": accepted and all(required_gate_status.values()),
        "package_dir": str(package_dir),
        "source_package": str(source_package),
        "target_system": target_payload,
        "target_system_stage_audits": target_stage_audits,
        "runtime_executables": runtime_tools,
        "chains": chains,
        "cus_per_chain": cus_per_chain,
        "crosslinks": 0,
        "counterions_required": 0,
        "rtp_forcefield_reuse": reuse,
        "bonded_coverage_gate": bonded_coverage_gate,
        "uncrosslinked_dry_build": unlinked,
        "first_dry_relaxation": first_relax,
        "source_cleanup": source_cleanup,
        "final_annealing": final_annealing,
        "requested_crosslink_stages": requested_crosslink_stages,
        "skipped_crosslink_stages": skipped_stages,
        "dry_stage_complete": dry_stage_complete,
        "remaining_required_gates": [
            name for name, passed in required_gate_status.items() if not passed
        ],
    }
    write_json(package_dir / "dry2d_completion_audit.json", completion)
    return completion
