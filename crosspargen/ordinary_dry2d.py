from __future__ import annotations

from pathlib import Path
import hashlib
import shutil
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .gromacs_topology_bundle import inspect_topology_bundle, materialize_topology_bundle


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _publish_ordinary_output_bundle(
    package_dir: Path,
    source_structure: Path,
    source_topology: Path,
    target_dir: Path,
) -> dict[str, Any]:
    target_dir.mkdir(parents=True, exist_ok=True)
    target_structure = target_dir / "selected_dry_uncrosslinked_membrane.gro"
    shutil.copy2(source_structure, target_structure)
    bundle = materialize_topology_bundle(
        source_topology,
        target_dir / "topol.top",
        resolver_roots=[package_dir / "generated_forcefield"],
        audit_path=target_dir / "topology_bundle_publication_audit.json",
        stage="ordinary_dry2d_output_topology_bundle_publication",
    )
    bundle["source_structure_sha256"] = _sha256(source_structure)
    bundle["published_structure_sha256"] = _sha256(target_structure)
    write_json(target_dir / "topology_bundle_publication_audit.json", bundle)
    return bundle


def repair_completed_ordinary_output_bundle(package_dir: Path) -> dict[str, Any]:
    """Publish missing includes from a trusted completed ordinary run without MD."""
    package_dir = package_dir.resolve()
    completion_path = package_dir / "dry2d_completion_audit.json"
    completion = read_json(completion_path)
    if not completion.get("accepted") or completion.get("polymer_mode") != "ordinary_polymer":
        raise ValueError("ordinary_dry2d_completion_not_accepted")
    stage = completion.get("dry_stage_complete") or {}
    source = completion.get("final_annealing") or {}
    if not source.get("accepted"):
        source = completion.get("source_cleanup") or {}
    source_structure = Path(str(source.get("final_structure", ""))).resolve()
    source_topology = Path(str(source.get("final_topology", ""))).resolve()
    target_dir = package_dir / "make_membrane_uncrosslinked"
    target_structure = target_dir / "selected_dry_uncrosslinked_membrane.gro"
    target_topology = target_dir / "topol.top"
    if not all(
        path.is_relative_to(package_dir)
        for path in (source_structure, source_topology, target_structure, target_topology)
    ):
        raise ValueError("ordinary_dry2d_source_outside_package")
    if not all(path.is_file() for path in (source_structure, source_topology, target_structure, target_topology)):
        raise FileNotFoundError("ordinary_dry2d_source_or_published_output_missing")
    if _sha256(source_structure) != _sha256(target_structure):
        raise ValueError("ordinary_dry2d_published_structure_changed")
    old_bundle = inspect_topology_bundle(target_topology)
    recorded = stage.get("topology_bundle_publication", {})
    if old_bundle["accepted"] and recorded.get("accepted"):
        if (
            old_bundle["bundle_sha256"]
            != recorded.get("target_bundle", {}).get("bundle_sha256")
            or _sha256(target_structure) != recorded.get("published_structure_sha256")
        ):
            raise ValueError("ordinary_dry2d_published_bundle_changed")
        return {"accepted": True, "reused": True, "bundle": old_bundle}
    if _sha256(source_topology) != _sha256(target_topology):
        raise ValueError("ordinary_dry2d_published_topology_changed")
    bundle = _publish_ordinary_output_bundle(
        package_dir, source_structure, source_topology, target_dir
    )
    stage["topology_bundle_publication"] = bundle
    stage["topology_bundle_migrated_from_completed_run"] = True
    completion["dry_stage_complete"] = stage
    write_json(target_dir / "dry_stage_complete.json", stage)
    write_json(package_dir / "dry_stage_complete.json", stage)
    write_json(completion_path, completion)
    return {"accepted": True, "reused": False, "bundle": bundle}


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
    topology_bundle_publication: dict[str, Any] = {}
    if accepted:
        topology_bundle_publication = _publish_ordinary_output_bundle(
            package_dir, source_structure, source_topology, target_dir
        )
        accepted = bool(topology_bundle_publication["accepted"])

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
        "topology_bundle_publication": topology_bundle_publication,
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
