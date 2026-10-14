from __future__ import annotations

import hashlib
import json
import math
import re
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Any, Iterable

from .audit import (
    read_json,
    resolve_package_audit_path,
    utc_timestamp,
    write_json,
)
from .gromacs_topology_bundle import (
    TOPOLOGY_BUNDLE_POLICY_VERSION,
    assess_topology_bundle_migration,
    inspect_topology_bundle,
)
from .gromacs_wall import inspect_gromacs_wall_contract
from .dry2d_stage_resume import (
    COUNTERION_INSERTION_POLICY_VERSION,
    POST_CROSSLINK_CLEANUP_ORDER_VERSION,
    assess_geometry_checkpoint_target,
    assess_legacy_geometry_candidate_identity,
    completed_geometry_checkpoints,
    evaluate_counterion_resume,
    evaluate_lammps_cleanup_resume,
    gromacs_bond_graph_identity,
    lammps_topology_semantic_sha256,
    stage_action,
)
from .fixed_z_box import (
    DRY2D_COUNTERION_PLACEMENT_MARGIN_NM,
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    DRY2D_WALL_CLEARANCE_POLICY_VERSION,
    audit_gro_wall_clearance,
)


RESUME_PLAN_SCHEMA_VERSION = 7
RESUME_SEMANTICS_VERSION = "crosspargen_dry2d_resume_semantics_v7"

_INCLUDE_RE = re.compile(r'^\s*#\s*include\s+["<]([^">]+)[">]')
_VALID_REUSE_STATES = {"valid", "migrated_valid"}
_NONINVALID_STAGE_STATES = {
    *_VALID_REUSE_STATES,
    "superseded_valid",
    "superseded_pending_validation",
    "policy_skipped",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _stable_hash(payload: Any) -> str:
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _canonical_token(token: str) -> str:
    lowered = token.strip().lower()
    try:
        value = Decimal(lowered)
    except InvalidOperation:
        return lowered
    if not value.is_finite():
        return lowered
    normalized = value.normalize()
    if normalized == 0:
        return "0"
    return format(normalized, "f")


def mdp_semantic_payload(path: Path) -> dict[str, Any]:
    path = path.resolve()
    values: dict[str, list[str]] = {}
    malformed: list[str] = []
    if not path.is_file():
        return {"exists": False, "values": values, "malformed": malformed}
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if "=" not in line:
            malformed.append(" ".join(line.split()).lower())
            continue
        key, value = line.split("=", 1)
        values[key.strip().lower()] = [
            _canonical_token(token) for token in value.split()
        ]
    return {"exists": True, "values": values, "malformed": malformed}


def mdp_semantic_sha256(path: Path) -> str | None:
    payload = mdp_semantic_payload(path)
    return _stable_hash(payload) if payload["exists"] else None


def _resolve_include(parent: Path, include: str) -> Path:
    candidate = Path(include)
    return candidate.resolve() if candidate.is_absolute() else (parent / candidate).resolve()


def topology_semantic_payload(path: Path) -> dict[str, Any]:
    """Expand local includes and ignore comments, paths, and wall overlay names."""

    visited: set[Path] = set()
    missing: list[dict[str, str]] = []

    def expand(current: Path) -> list[str]:
        current = current.resolve()
        if current in visited:
            return ["@include_cycle_or_repeat"]
        visited.add(current)
        if not current.is_file():
            missing.append({"path": str(current)})
            return ["@missing_include"]
        normalized: list[str] = []
        for raw in current.read_text(encoding="utf-8", errors="ignore").splitlines():
            include_match = _INCLUDE_RE.match(raw)
            if include_match:
                child = _resolve_include(current.parent, include_match.group(1))
                normalized.extend(expand(child))
                continue
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            normalized.append(" ".join(line.split()).lower())
        return normalized

    root = path.resolve()
    lines = expand(root)
    return {
        "exists": root.is_file(),
        "normalized_lines": lines,
        "missing_includes": missing,
    }


def topology_semantic_sha256(path: Path) -> str | None:
    payload = topology_semantic_payload(path)
    return _stable_hash(payload) if payload["exists"] else None


def gro_identity_payload(path: Path) -> dict[str, Any]:
    path = path.resolve()
    if not path.is_file():
        return {"exists": False}
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 3:
        return {"exists": True, "valid": False, "reason": "too_few_lines"}
    try:
        atom_count = int(lines[1].strip())
    except ValueError:
        return {"exists": True, "valid": False, "reason": "invalid_atom_count"}
    if len(lines) < atom_count + 3:
        return {"exists": True, "valid": False, "reason": "truncated"}
    identities = []
    for raw in lines[2 : 2 + atom_count]:
        identities.append(
            [
                raw[0:5].strip(),
                raw[5:10].strip(),
                raw[10:15].strip(),
                raw[15:20].strip(),
            ]
        )
    box = []
    try:
        box = [float(value) for value in lines[2 + atom_count].split()[:3]]
    except ValueError:
        pass
    return {
        "exists": True,
        "valid": len(identities) == atom_count and len(box) == 3,
        "atom_count": atom_count,
        "atom_identity_sha256": _stable_hash(identities),
        "box_nm": box,
    }


def _existing_path(recorded: Any, fallback: Path) -> Path:
    candidate = Path(str(recorded)).expanduser() if recorded else fallback
    if candidate.is_file():
        return candidate.resolve()
    return fallback.resolve()


def prior_name_in_references(name: str, references: set[str]) -> bool:
    if not name:
        return False
    return any(value == name or Path(value).name == name for value in references if value)


def evaluate_completed_first_dry(
    package_dir: Path,
    *,
    input_pdb: Path | None,
    expected_em_mdp: Path,
    expected_anneal_mdp: Path,
    geometry_mode: str,
    target_box_height_nm: float | None,
    expected_target_fingerprint: str | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    audit_path = package_dir / "first_dry_relaxation_audit.json"
    workdir = package_dir / "first_dry_relaxation"
    audit = read_json(audit_path) if audit_path.is_file() else {}
    local_structure = workdir / "first_dry_post_em.gro"
    local_topology = workdir / "topol.top"
    structure = _existing_path(audit.get("relaxed_structure"), local_structure)
    topology = _existing_path(audit.get("relaxed_topology"), local_topology)
    stage_em_mdp = workdir / "first_dry_em.mdp"
    stage_anneal_mdp = workdir / "first_dry_annealing_11ns.mdp"
    input_hash = sha256_file(input_pdb) if input_pdb is not None and input_pdb.is_file() else None
    recorded_target = audit.get("target_system_fingerprint")
    target_compatible = bool(
        expected_target_fingerprint is None
        or recorded_target in (None, expected_target_fingerprint)
    )
    boundary = audit.get("boundary_contract", {})
    expected_pbc = "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
    boundary_compatible = boundary.get("pbc") in (None, expected_pbc)
    structure_identity = gro_identity_payload(structure)
    if (
        target_box_height_nm is not None
        and structure_identity.get("valid")
        and len(structure_identity.get("box_nm", [])) == 3
    ):
        boundary_compatible = boundary_compatible and abs(
            float(structure_identity["box_nm"][2]) - float(target_box_height_nm)
        ) <= 1.0e-4
    mdp_semantics = {
        "em_expected": mdp_semantic_sha256(expected_em_mdp),
        "em_staged": mdp_semantic_sha256(stage_em_mdp),
        "anneal_expected": mdp_semantic_sha256(expected_anneal_mdp),
        "anneal_staged": mdp_semantic_sha256(stage_anneal_mdp),
    }
    mdp_compatible = bool(
        mdp_semantics["em_expected"]
        and mdp_semantics["em_expected"] == mdp_semantics["em_staged"]
        and mdp_semantics["anneal_expected"]
        and mdp_semantics["anneal_expected"] == mdp_semantics["anneal_staged"]
    )
    topology_payload = topology_semantic_payload(topology)
    topology_semantic = topology_semantic_sha256(topology)
    wall_contract = (
        inspect_gromacs_wall_contract(
            topology,
            mdp_paths=[stage_em_mdp, stage_anneal_mdp],
            require_wall=geometry_mode != "periodic_3d_bulk",
        )
        if topology.is_file()
        else {"accepted": False, "missing_atomtypes": ["W"]}
    )
    input_compatible = bool(
        input_hash
        and audit.get("uncrosslinked_input_pdb_sha256") == input_hash
    )
    post_em = audit.get("post_em", {})
    completed = bool(
        audit.get("accepted")
        and post_em.get("success", True)
        and input_compatible
        and target_compatible
        and boundary_compatible
        and structure_identity.get("valid")
        and topology_payload["exists"]
        and not topology_payload["missing_includes"]
        and mdp_compatible
        and wall_contract.get("accepted")
    )
    recorded_semantics = audit.get("resume_semantics", {})
    current_semantics = {
        "version": RESUME_SEMANTICS_VERSION,
        "input_pdb_sha256": input_hash,
        "relaxed_structure_sha256": sha256_file(structure) if structure.is_file() else None,
        "relaxed_structure_identity": structure_identity,
        "topology_semantic_sha256": topology_semantic,
        "mdp_semantics": mdp_semantics,
        "target_system_fingerprint": expected_target_fingerprint,
    }
    exact_semantic_record = bool(
        recorded_semantics.get("version") == RESUME_SEMANTICS_VERSION
        and recorded_semantics.get("topology_semantic_sha256") == topology_semantic
        and recorded_semantics.get("mdp_semantics") == mdp_semantics
        and recorded_semantics.get("relaxed_structure_sha256")
        == current_semantics["relaxed_structure_sha256"]
    )
    status = "valid" if completed and exact_semantic_record else "migrated_valid" if completed else "stale"
    if not audit_path.is_file():
        status = "missing"
    reasons: list[str] = []
    checks = {
        "accepted_audit": bool(audit.get("accepted")),
        "input_pdb_compatible": input_compatible,
        "target_fingerprint_compatible": target_compatible,
        "boundary_compatible": boundary_compatible,
        "terminal_structure_valid": bool(structure_identity.get("valid")),
        "topology_include_closure_complete": bool(
            topology_payload["exists"] and not topology_payload["missing_includes"]
        ),
        "topology_wall_contract_accepted": bool(wall_contract.get("accepted")),
        "mdp_semantics_compatible": mdp_compatible,
        "post_em_accepted": bool(post_em.get("success", audit.get("accepted"))),
    }
    reasons.extend(name for name, passed in checks.items() if not passed)
    if completed and not exact_semantic_record:
        reasons.append("legacy_completed_stage_migrated_to_semantic_resume_contract")
    return {
        "stage": "first_dry_post_em",
        "status": status,
        "reusable": status in _VALID_REUSE_STATES,
        "audit": str(audit_path),
        "structure": str(structure),
        "topology": str(topology),
        "checks": checks,
        "reasons": reasons,
        "resume_semantics": current_semantics,
        "wall_contract": wall_contract,
    }


def _audit_stage(
    package_dir: Path,
    *,
    stage: str,
    audit_relative: str,
    accepted_keys: Iterable[str] = ("accepted", "success", "passed"),
    artifacts: Iterable[Path] = (),
) -> dict[str, Any]:
    audit_path = package_dir / audit_relative
    audit = read_json(audit_path) if audit_path.is_file() else {}
    accepted = any(audit.get(key) is True for key in accepted_keys)
    artifact_rows = [
        {
            "path": str(path.resolve()),
            "exists": path.is_file(),
            "sha256": sha256_file(path) if path.is_file() else None,
        }
        for path in artifacts
    ]
    artifacts_ok = all(row["exists"] for row in artifact_rows)
    status = "valid" if accepted and artifacts_ok else "stale" if audit_path.is_file() else "missing"
    return {
        "stage": stage,
        "status": status,
        "reusable": status == "valid",
        "audit": str(audit_path),
        "audit_exists": audit_path.is_file(),
        "artifacts": artifact_rows,
        "reasons": [] if status == "valid" else ["audit_not_accepted_or_artifact_missing"],
    }


def assess_formal_annealing_dynamics(
    package_dir: Path,
    *,
    expected_target_time_ps: float = 11000.0,
) -> dict[str, Any]:
    """Read-only validation of a completed formal trajectory and post-EM.

    The overall formal audit may be rejected by a later uniformity-QC tool
    failure.  That must not invalidate a trajectory that reached its physical
    target and already produced a converged post-EM structure.
    """

    package_dir = package_dir.resolve()
    audit_path = package_dir / "formal_annealing_audit.json"
    final_qc_path = package_dir / "final_qc.json"
    audit = read_json(audit_path) if audit_path.is_file() else {}
    final_qc = read_json(final_qc_path) if final_qc_path.is_file() else {}
    workdir = Path(str(audit.get("workdir") or package_dir / "formal_annealing")).resolve()
    source_gro = Path(str(final_qc.get("final_structure") or "/nonexistent")).resolve()
    source_topology = Path(str(final_qc.get("final_topology") or "/nonexistent")).resolve()
    recorded_hashes = audit.get("input_sha256", {})
    annealing = audit.get("annealing", {}) if isinstance(audit.get("annealing"), dict) else {}
    pre_em = audit.get("pre_em", {}) if isinstance(audit.get("pre_em"), dict) else {}
    post_em = audit.get("post_em", {}) if isinstance(audit.get("post_em"), dict) else {}
    segmented_path = workdir / "formal_annealing_segmented_audit.json"
    segmented = read_json(segmented_path) if segmented_path.is_file() else {}
    records = annealing.get("mdrun_segment_records") or segmented.get("segments") or []
    mdrun_records = [
        row
        for row in records
        if isinstance(row, dict)
        and isinstance(row.get("command"), list)
        and "mdrun" in row["command"]
    ]
    segment_records_clean = bool(mdrun_records) and all(
        row.get("returncode") == 0 and row.get("advanced") is True
        for row in mdrun_records
    )
    target_time = annealing.get("target_time_ps")
    checkpoint_time = annealing.get("last_checkpoint_time_ps")
    try:
        target_reached = bool(
            annealing.get("target_reached")
            and float(target_time) >= expected_target_time_ps - 1.0e-3
            and float(checkpoint_time) >= expected_target_time_ps - 1.0e-3
        )
    except (TypeError, ValueError):
        target_reached = False
    try:
        post_em_force_accepted = bool(
            post_em.get("success")
            and math.isfinite(float(post_em.get("maximum_force")))
            and float(post_em.get("maximum_force")) < 500.0
        )
    except (TypeError, ValueError):
        post_em_force_accepted = False

    source_structure_hash = sha256_file(source_gro) if source_gro.is_file() else None
    source_topology_hash = (
        sha256_file(source_topology) if source_topology.is_file() else None
    )
    source_topology_semantic = (
        topology_semantic_sha256(source_topology)
        if source_topology.is_file()
        else None
    )
    recorded_structure_hash = recorded_hashes.get("structure")
    recorded_topology_hash = recorded_hashes.get("topology")
    recorded_topology_semantic = recorded_hashes.get("topology_semantic")
    input_hashes_compatible = bool(
        recorded_structure_hash
        and recorded_structure_hash == source_structure_hash
        and (
            recorded_topology_hash == source_topology_hash
            or (
                recorded_topology_semantic
                and recorded_topology_semantic == source_topology_semantic
            )
        )
    )
    input_paths_compatible = bool(
        source_gro.is_file()
        and source_topology.is_file()
        and Path(str(audit.get("input_structure") or "/nonexistent")).resolve()
        == source_gro
        and Path(str(audit.get("input_topology") or "/nonexistent")).resolve()
        == source_topology
    )
    artifacts = {
        "formal_pre_em_gro": workdir / "formal_pre_em.gro",
        "formal_annealing_tpr": workdir / "formal_annealing.tpr",
        "formal_annealing_cpt": workdir / "formal_annealing.cpt",
        "formal_annealing_gro": workdir / "formal_annealing.gro",
        "formal_post_em_gro": workdir / "formal_post_em.gro",
        "formal_topology": workdir / "topol.top",
    }
    artifact_rows = {
        key: {
            "path": str(path),
            "exists": path.is_file(),
            "sha256": sha256_file(path) if path.is_file() else None,
        }
        for key, path in artifacts.items()
    }
    checks = {
        "formal_audit_exists": audit_path.is_file(),
        "accepted_pre_annealing_input": bool(final_qc.get("accepted")),
        "input_paths_compatible": input_paths_compatible,
        "input_hashes_compatible": input_hashes_compatible,
        "pre_em_success": bool(pre_em.get("success")),
        "annealing_success": bool(annealing.get("success")),
        "annealing_target_reached": target_reached,
        "segmented_audit_exists": segmented_path.is_file(),
        "all_mdrun_segments_advanced_cleanly": segment_records_clean,
        "post_em_success_and_force_accepted": post_em_force_accepted,
        "required_artifacts_complete": all(
            row["exists"] for row in artifact_rows.values()
        ),
    }
    accepted = all(checks.values())
    return {
        "schema_version": 1,
        "phase": "dry2d_formal_annealing_dynamics_resume_assessment",
        "accepted": accepted,
        "status": "migrated_valid" if accepted else "stale",
        "action": "reuse_dynamics_and_rerun_post_qc" if accepted else "rerun",
        "formal_annealing_audit": str(audit_path),
        "final_qc": str(final_qc_path),
        "workdir": str(workdir),
        "expected_target_time_ps": expected_target_time_ps,
        "checks": checks,
        "failures": [name for name, passed in checks.items() if not passed],
        "artifacts": artifact_rows,
        "pre_em": pre_em,
        "annealing": annealing,
        "post_em": post_em,
        "input_sha256": {
            "structure": source_structure_hash,
            "topology": source_topology_hash,
            "topology_semantic": source_topology_semantic,
        },
        "completed_mdrun_segment_count": len(mdrun_records),
        "overall_formal_acceptance_before_resume": bool(audit.get("accepted")),
        "post_qc_only_failure_can_be_repaired_without_mdrun": accepted,
    }


def _find_counterion_audit(package_dir: Path) -> Path | None:
    matches = sorted(package_dir.glob("system*_counterion_insertion_audit.json"))
    return matches[0] if len(matches) == 1 else None


def _accepted_post_cleanup_terminal(
    package_dir: Path,
    *,
    expected_counterions: int,
    expected_pbc_dimensions: str,
    target_box_height_nm: float | None,
) -> dict[str, Any]:
    """Validate the accepted pre-EM checkpoint and final GROMACS QC together.

    A successful post-cleanup run legitimately overwrites the originally
    published counterion coordinates while preserving their composition and
    topology.  The accepted transactional geometry checkpoint plus the final
    GROMACS QC therefore supersede an earlier output-GRO byte mismatch, but
    only when their complete physical identity still validates.
    """

    def int_equals(value: Any, expected: int) -> bool:
        try:
            return int(value) == int(expected)
        except (TypeError, ValueError):
            return False

    def float_equals(value: Any, expected: float | None) -> bool:
        if expected is None:
            return value is None
        try:
            return float(value) == float(expected)
        except (TypeError, ValueError):
            return False

    post_dir = package_dir / "cleanup_profiles" / "post_crosslink_product"
    audit_path = post_dir / "pre_em_geometry_repair_audit.json"
    final_qc_path = package_dir / "final_qc.json"
    audit = read_json(audit_path) if audit_path.is_file() else {}
    final_qc = read_json(final_qc_path) if final_qc_path.is_file() else {}
    source_gro = Path(str(audit.get("source_gro") or "/nonexistent"))
    topology = Path(str(audit.get("topology") or "/nonexistent"))
    checkpoint = audit.get("checkpoint") if isinstance(audit.get("checkpoint"), dict) else {}
    physical = (
        checkpoint.get("physical_context")
        if isinstance(checkpoint.get("physical_context"), dict)
        else {}
    )
    counterion = (
        audit.get("counterion_provenance")
        if isinstance(audit.get("counterion_provenance"), dict)
        else {}
    )
    counterion_audit = Path(str(counterion.get("audit") or "/nonexistent"))
    valid_checkpoints = completed_geometry_checkpoints(post_dir / "geometry_repair")
    checkpoint_id = checkpoint.get("checkpoint_id")
    checkpoint_valid = any(
        row.get("checkpoint_id") == checkpoint_id for row in valid_checkpoints
    )
    topology_semantic = (
        lammps_topology_semantic_sha256(topology) if topology.is_file() else None
    )
    topology_graph = gromacs_bond_graph_identity(topology) if topology.is_file() else None
    final_structure = Path(str(final_qc.get("final_structure") or "/nonexistent"))
    final_topology = Path(str(final_qc.get("final_topology") or "/nonexistent"))
    source_identity = gro_identity_payload(source_gro)
    final_identity = gro_identity_payload(final_structure)
    final_topology_semantic = (
        lammps_topology_semantic_sha256(final_topology)
        if final_topology.is_file()
        else None
    )
    expected_wall_model = (
        DRY2D_LAMMPS_WALL_MODEL_VERSION
        if expected_pbc_dimensions == "xy"
        else None
    )
    checks = {
        "pre_em_audit_accepted": bool(
            audit.get("accepted") and audit.get("status") in _VALID_REUSE_STATES
        ),
        "fresh_validation_accepted": bool(
            isinstance(audit.get("fresh_validation"), dict)
            and audit["fresh_validation"].get("accepted")
        ),
        "source_gro_hash": bool(
            source_gro.is_file()
            and audit.get("source_gro_sha256") == sha256_file(source_gro)
        ),
        "checkpoint_transaction_valid": bool(
            checkpoint_valid
            and checkpoint.get("accepted")
            and checkpoint.get("completed")
            and checkpoint.get("next_action") == "enter_gromacs_em"
            and checkpoint.get("output_gro_sha256")
            == audit.get("source_gro_sha256")
        ),
        "topology_semantics": bool(
            topology_semantic
            and topology_semantic == audit.get("topology_semantic_sha256")
            and topology_semantic == physical.get("topology_lammps_semantic_sha256")
        ),
        "topology_bond_graph": bool(
            topology_graph
            and topology_graph.get("bond_graph_sha256")
            == physical.get("topology_bond_graph_sha256")
        ),
        "physical_context": bool(
            physical.get("pbc_dimensions") == expected_pbc_dimensions
            and int_equals(physical.get("counterion_count"), expected_counterions)
            and physical.get("wall_model_version") == expected_wall_model
            and float_equals(
                physical.get("target_box_height_nm"), target_box_height_nm
            )
        ),
        "counterion_provenance": bool(
            counterion.get("accepted")
            and int_equals(counterion.get("counterion_count"), expected_counterions)
            and counterion.get("policy_version")
            == COUNTERION_INSERTION_POLICY_VERSION
            and counterion.get("wall_policy_version")
            == DRY2D_WALL_CLEARANCE_POLICY_VERSION
            and physical.get("counterion_source_gro_sha256")
            == counterion.get("output_gro_sha256")
            and counterion_audit.is_file()
            and counterion.get("audit_sha256") == sha256_file(counterion_audit)
        ),
        "final_qc_accepted": bool(final_qc.get("accepted")),
        "final_qc_hard_geometry": bool(
            int_equals(final_qc.get("bond_fail_count"), 0)
            and int_equals(final_qc.get("angle_fail_count"), 0)
            and int_equals(final_qc.get("piercing_count"), 0)
            and final_qc.get("network_connectivity_accepted") is True
            and int_equals(final_qc.get("network_component_count"), 1)
        ),
        "final_structure_identity": bool(
            source_identity.get("valid")
            and final_identity.get("valid")
            and source_identity.get("atom_count") == final_identity.get("atom_count")
            and source_identity.get("atom_identity_sha256")
            == final_identity.get("atom_identity_sha256")
        ),
        "final_topology_semantics": bool(
            final_topology_semantic
            and final_topology_semantic == topology_semantic
        ),
    }
    accepted = all(checks.values())
    return {
        "accepted": accepted,
        "pre_em_audit": str(audit_path),
        "final_qc_audit": str(final_qc_path),
        "source_gro": str(source_gro),
        "final_structure": str(final_structure),
        "final_topology": str(final_topology),
        "checks": checks,
        "failures": [name for name, passed in checks.items() if not passed],
    }


def evaluate_first_dry_checkpoint(package_dir: Path) -> dict[str, Any]:
    """Validate an interrupted first-dry checkpoint without running GROMACS."""

    workdir = package_dir.resolve() / "first_dry_relaxation"
    deffnm = "first_dry_annealing_11ns"
    checkpoint = workdir / f"{deffnm}.cpt"
    provenance_path = workdir / f"{deffnm}_restart_provenance.json"
    segmented_path = workdir / f"{deffnm}_segmented_audit.json"
    provenance = read_json(provenance_path) if provenance_path.is_file() else {}
    current_paths = {
        "mdp": workdir / "first_dry_annealing_11ns.mdp",
        "coordinates": workdir / "first_dry_em.gro",
        "topology": workdir / "topol.top",
    }
    current = {
        "mdp_sha256": (
            sha256_file(current_paths["mdp"])
            if current_paths["mdp"].is_file()
            else None
        ),
        "coordinates_sha256": (
            sha256_file(current_paths["coordinates"])
            if current_paths["coordinates"].is_file()
            else None
        ),
        "topology_sha256": (
            sha256_file(current_paths["topology"])
            if current_paths["topology"].is_file()
            else None
        ),
        "mdp_semantic_sha256": mdp_semantic_sha256(current_paths["mdp"]),
        "topology_semantic_sha256": topology_semantic_sha256(
            current_paths["topology"]
        ),
    }
    coordinate_exact = bool(
        current["coordinates_sha256"]
        and provenance.get("coordinates_sha256")
        == current["coordinates_sha256"]
    )
    mdp_compatible = bool(
        current["mdp_sha256"]
        and (
            provenance.get("mdp_sha256") == current["mdp_sha256"]
            or (
                provenance.get("mdp_semantic_sha256")
                and provenance.get("mdp_semantic_sha256")
                == current["mdp_semantic_sha256"]
            )
        )
    )
    topology_compatible = bool(
        current["topology_sha256"]
        and (
            provenance.get("topology_sha256") == current["topology_sha256"]
            or (
                provenance.get("topology_semantic_sha256")
                and provenance.get("topology_semantic_sha256")
                == current["topology_semantic_sha256"]
            )
        )
    )
    compatible = bool(
        checkpoint.is_file()
        and provenance_path.is_file()
        and coordinate_exact
        and mdp_compatible
        and topology_compatible
    )
    segmented = read_json(segmented_path) if segmented_path.is_file() else {}
    records = segmented.get("segments", [])
    checkpoint_times = [
        row.get("checkpoint_time_ps_after")
        for row in records
        if isinstance(row, dict) and row.get("checkpoint_time_ps_after") is not None
    ]
    return {
        "stage": "first_dry_11ns_annealing",
        "status": "resumable" if compatible else "stale" if checkpoint.is_file() else "missing",
        "reusable": False,
        "checkpoint": str(checkpoint),
        "checkpoint_exists": checkpoint.is_file(),
        "checkpoint_sha256": sha256_file(checkpoint) if checkpoint.is_file() else None,
        "checkpoint_time_ps": checkpoint_times[-1] if checkpoint_times else None,
        "restart_provenance": str(provenance_path),
        "segmented_audit": str(segmented_path),
        "checks": {
            "checkpoint_exists": checkpoint.is_file(),
            "restart_provenance_exists": provenance_path.is_file(),
            "coordinates_byte_identical": coordinate_exact,
            "mdp_compatible": mdp_compatible,
            "topology_compatible": topology_compatible,
        },
        "current_provenance": current,
        "reasons": [] if compatible else ["checkpoint_provenance_incompatible_or_incomplete"],
    }


def build_dry2d_resume_plan(
    package_dir: Path,
    *,
    expected_target_fingerprint: str,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    candidate_index: int,
    geometry_mode: str,
    target_box_height_nm: float | None,
    expected_em_mdp: Path,
    expected_anneal_mdp: Path,
    execute_topology: bool,
    execute_cleanup: bool,
    execute_formal_annealing: bool,
    anneal_until_energy_saturated: bool,
    expected_counterions: int | None = None,
    expected_counterion_species: str = "CL",
) -> dict[str, Any]:
    expected_counterion_species = expected_counterion_species.strip().upper()
    effective_expected_counterions = (
        int(expected_counterions)
        if expected_counterions is not None
        else crosslinks * 2
    )
    counterion_resnames = (
        ()
        if effective_expected_counterions == 0
        or expected_counterion_species == "NONE"
        else (expected_counterion_species,)
    )
    package_dir = package_dir.resolve()
    target_path = package_dir / "target_system.json"
    existing_target = read_json(target_path) if target_path.is_file() else {}
    recorded_fingerprint = existing_target.get("target_fingerprint")
    target_fields_compatible = bool(
        not existing_target
        or (
            int(existing_target.get("chains", -1)) == int(chains)
            and int(existing_target.get("cus_per_chain", -1)) == int(cus_per_chain)
            and int(existing_target.get("crosslinks", -1)) == int(crosslinks)
            and existing_target.get("geometry_mode", geometry_mode) == geometry_mode
        )
    )
    target_compatible = bool(
        recorded_fingerprint in (None, expected_target_fingerprint)
        and target_fields_compatible
    )
    packing_audit_path = package_dir / "uncrosslinked_dry_build_audit.json"
    packing_audit = read_json(packing_audit_path) if packing_audit_path.is_file() else {}
    packing_pdb = _existing_path(
        packing_audit.get("pdb"),
        package_dir / "uncrosslinked_dry_membrane" / "uncrosslinked_dry_membrane.pdb",
    )
    packing_gro = _existing_path(
        packing_audit.get("gro"),
        package_dir / "uncrosslinked_dry_membrane" / "uncrosslinked_dry_membrane.gro",
    )
    packing = _audit_stage(
        package_dir,
        stage="uncrosslinked_packing",
        audit_relative="uncrosslinked_dry_build_audit.json",
        artifacts=[packing_pdb, packing_gro],
    )
    packing_configuration_compatible = bool(
        int(packing_audit.get("chain_count", -1)) == int(chains)
        and int(packing_audit.get("cus_per_chain", -1)) == int(cus_per_chain)
        and int(packing_audit.get("candidate_index", -1)) == 0
        and packing_audit.get("geometry_mode") == geometry_mode
        and packing_audit.get("target_system_fingerprint")
        in (None, expected_target_fingerprint)
    )
    packing["configuration_compatible"] = packing_configuration_compatible
    if packing["status"] == "valid" and not packing_configuration_compatible:
        packing["status"] = "stale"
        packing["reusable"] = False
        packing["reasons"].append("packing_configuration_changed")
    first = evaluate_completed_first_dry(
        package_dir,
        input_pdb=packing_pdb if packing_pdb.is_file() else None,
        expected_em_mdp=expected_em_mdp,
        expected_anneal_mdp=expected_anneal_mdp,
        geometry_mode=geometry_mode,
        target_box_height_nm=target_box_height_nm,
        expected_target_fingerprint=expected_target_fingerprint,
    )
    checkpoint = evaluate_first_dry_checkpoint(package_dir)
    first_em = {**first, "stage": "first_dry_em"}
    first_anneal = {**first, "stage": "first_dry_11ns_annealing"}
    first_post = {**first, "stage": "first_dry_post_em"}
    first_audit = (
        read_json(package_dir / "first_dry_relaxation_audit.json")
        if (package_dir / "first_dry_relaxation_audit.json").is_file()
        else {}
    )
    if not first.get("reusable") and checkpoint["status"] == "resumable":
        first_em = {
            "stage": "first_dry_em",
            "status": "valid",
            "reusable": True,
            "artifact": str(package_dir / "first_dry_relaxation" / "first_dry_em.gro"),
            "reason": "validated_interrupted_annealing_checkpoint_requires_completed_em",
        }
        first_anneal = checkpoint
        first_post = {
            "stage": "first_dry_post_em",
            "status": "missing",
            "reusable": False,
            "reasons": ["annealing_checkpoint_requires_resume_before_post_em"],
        }
    selector = _audit_stage(
        package_dir,
        stage="selector",
        audit_relative="membrane_plan_resolution_audit.json",
        accepted_keys=("accepted",),
        artifacts=[package_dir / "candidate_selection_report.csv"],
    )
    raw_audit_path = package_dir / "full_raw_build_audit.json"
    raw_payload = read_json(raw_audit_path) if raw_audit_path.is_file() else {}
    raw_dir = package_dir / "crosslinked_full_2d_raw"
    raw_artifacts = []
    for key, default_name in (
        ("raw_pdb", ".missing_raw_pdb"),
        ("residue_inventory", "full_residue_inventory.csv"),
        ("crosslink_insertion_map", "full_crosslink_insertion_map.csv"),
    ):
        recorded = raw_payload.get(key)
        raw_artifacts.append(
            resolve_package_audit_path(
                package_dir,
                recorded,
                fallback=raw_dir
                / (Path(str(recorded)).name if recorded else default_name),
            )
        )
    raw = _audit_stage(
        package_dir,
        stage="all_atom_crosslinked_build",
        audit_relative="full_raw_build_audit.json",
        accepted_keys=("success",),
        artifacts=raw_artifacts,
    )
    topology_audit_path = package_dir / "copolymer_topology_audit.json"
    topology_payload = (
        read_json(topology_audit_path) if topology_audit_path.is_file() else {}
    )
    probe_dir = raw_dir / "pdb2gmx_probe_current_resp"
    topology_artifacts = []
    for key in ("topology", "coordinates"):
        recorded = topology_payload.get(key)
        topology_artifacts.append(
            resolve_package_audit_path(
                package_dir,
                recorded,
                fallback=probe_dir
                / (Path(str(recorded)).name if recorded else f".missing_{key}"),
            )
        )
    topology = _audit_stage(
        package_dir,
        stage="pdb2gmx_topology_gate",
        audit_relative="copolymer_topology_audit.json",
        accepted_keys=("success",),
        artifacts=topology_artifacts,
    )
    raw_pdb_value = raw_payload.get("raw_pdb")
    resolved_raw_pdb = resolve_package_audit_path(
        package_dir,
        raw_pdb_value,
        fallback=raw_dir
        / (Path(str(raw_pdb_value)).name if raw_pdb_value else ".missing_raw_pdb"),
    )
    published_topology = resolved_raw_pdb.parent / "topol.top"
    provenance_topology_value = topology_payload.get("topology")
    provenance_topology = resolve_package_audit_path(
        package_dir,
        provenance_topology_value,
        fallback=probe_dir
        / (
            Path(str(provenance_topology_value)).name
            if provenance_topology_value
            else ".missing_probe_topology"
        ),
    )
    trusted_topology_sha256 = topology_payload.get("resume_provenance", {}).get(
        "topology_sha256"
    )
    topology_resolver_roots = []
    generated_forcefield_root = package_dir / "generated_forcefield"
    if generated_forcefield_root.is_dir():
        topology_resolver_roots.append(generated_forcefield_root)
    if topology["status"] == "valid":
        published_bundle = inspect_topology_bundle(
            published_topology, resolver_roots=topology_resolver_roots
        )
        topology["topology_bundle_policy_version"] = (
            TOPOLOGY_BUNDLE_POLICY_VERSION
        )
        topology["published_topology"] = str(published_topology)
        topology["published_topology_bundle"] = published_bundle
        if published_bundle["accepted"]:
            topology["topology_bundle_resume_action"] = "reuse_complete_bundle"
        else:
            migration = assess_topology_bundle_migration(
                published_topology,
                provenance_topology,
                trusted_provenance_sha256=trusted_topology_sha256,
                resolver_roots=topology_resolver_roots,
            )
            topology["topology_bundle_migration_assessment"] = migration
            if migration["repairable"]:
                topology["status"] = "migrated_valid"
                topology["reusable"] = True
                topology["topology_bundle_resume_action"] = (
                    "restore_trusted_include_closure_before_reuse"
                )
                topology["migration_planned"] = True
            else:
                topology["status"] = "stale"
                topology["reusable"] = False
                topology["topology_bundle_resume_action"] = (
                    "rerun_topology_gate"
                )
                topology.setdefault("reasons", []).append(
                    "published_topology_include_closure_incomplete_or_untrusted"
                )
    counterion_path = _find_counterion_audit(package_dir)
    counterion_payload = (
        read_json(counterion_path)
        if counterion_path is not None and counterion_path.is_file()
        else {}
    )
    counterion_gro_value = counterion_payload.get("output_gro")
    counterion_top_value = counterion_payload.get("output_topology")
    counterion_gro = resolve_package_audit_path(
        package_dir,
        counterion_gro_value,
        fallback=raw_dir
        / (
            Path(str(counterion_gro_value)).name
            if counterion_gro_value
            else ".missing_output_gro"
        ),
    )
    counterion_top = resolve_package_audit_path(
        package_dir,
        counterion_top_value,
        fallback=raw_dir
        / (
            Path(str(counterion_top_value)).name
            if counterion_top_value
            else ".missing_output_topology"
        ),
    )
    counterion_source_top = provenance_topology
    wall_clearance = (
        audit_gro_wall_clearance(
            counterion_gro,
            required_clearance_nm=DRY2D_COUNTERION_PLACEMENT_MARGIN_NM,
            target_height_nm=target_box_height_nm,
            counterion_resnames=counterion_resnames,
        )
        if geometry_mode != "periodic_3d_bulk" and counterion_gro.is_file()
        else {"counterion_wall_clearance_passed": geometry_mode == "periodic_3d_bulk"}
    )
    counterions = evaluate_counterion_resume(
        counterion_path or package_dir / "missing_counterion_audit.json",
        current_gro=counterion_gro,
        current_topology=counterion_top,
        source_topology=counterion_source_top,
        expected_count=effective_expected_counterions,
        expected_pbc_dimensions=(
            "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
        ),
        expected_policy_version=COUNTERION_INSERTION_POLICY_VERSION,
        expected_wall_policy_version=DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        required_wall_clearance_nm=(
            0.0
            if geometry_mode == "periodic_3d_bulk"
            else DRY2D_COUNTERION_PLACEMENT_MARGIN_NM
        ),
        fresh_wall_clearance_passed=bool(
            wall_clearance.get("counterion_wall_clearance_passed")
        ),
        expected_counterion_species=expected_counterion_species,
    )
    post_lammps_dir = package_dir / "cleanup_profiles" / "post_crosslink_product"
    post_lammps = evaluate_lammps_cleanup_resume(
        post_lammps_dir,
        source_gro=counterion_gro,
        source_topology=counterion_top,
        run_steps=200_000,
        target_box_height_nm=(
            None if geometry_mode == "periodic_3d_bulk" else target_box_height_nm
        ),
    )
    cleanup_loop_path = post_lammps_dir / "cleanup_loop_audit.json"
    cleanup_loop = read_json(cleanup_loop_path) if cleanup_loop_path.is_file() else {}
    cleanup_workdir = post_lammps_dir / "workdir"
    pre_em_name = str(cleanup_loop.get("pre_em_gro") or "")
    pre_em_path = cleanup_workdir / pre_em_name if pre_em_name else Path("/nonexistent")
    pre_em_qc = cleanup_loop.get("pre_em_qc", {})
    pre_em_clean = bool(
        pre_em_qc
        and int(pre_em_qc.get("bond", {}).get("fail_count", -1)) == 0
        and int(pre_em_qc.get("angle", {}).get("fail_count", -1)) == 0
        and int(pre_em_qc.get("detect", {}).get("piercing_count", -1)) == 0
    )
    pre_em_references = {
        str(pre_em_qc.get("gro") or ""),
        *{
            str(row.get("input_gro") or "")
            for row in cleanup_loop.get("em_attempts", [])
            if isinstance(row, dict)
        },
    }
    legacy_candidate_evidence = bool(
        cleanup_loop_path.is_file()
        and pre_em_path.is_file()
        and pre_em_path.resolve().is_relative_to(cleanup_workdir.resolve())
        and prior_name_in_references(pre_em_name, pre_em_references)
        and pre_em_qc.get("accepted_geometry") is True
    )
    legacy_candidate_identity = assess_legacy_geometry_candidate_identity(
        cleanup_workdir,
        cleanup_loop,
        counterion_top,
    )
    legacy_candidate_mapping_proven = bool(
        legacy_candidate_evidence and legacy_candidate_identity["accepted"]
    )
    legacy_candidate = bool(
        legacy_candidate_mapping_proven and not pre_em_clean
    )
    checkpoint_context = {
        "pbc_dimensions": (
            "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
        ),
        "target_box_height_nm": (
            None if geometry_mode == "periodic_3d_bulk" else target_box_height_nm
        ),
        "wall_model_version": (
            None
            if geometry_mode == "periodic_3d_bulk"
            else DRY2D_LAMMPS_WALL_MODEL_VERSION
        ),
        "counterion_count": (
            int(expected_counterions)
            if expected_counterions is not None
            else crosslinks * 2
        ),
        "counterion_species": expected_counterion_species,
        "counterion_source_gro_sha256": (
            sha256_file(counterion_gro) if counterion_gro.is_file() else None
        ),
        "topology_lammps_semantic_sha256": (
            lammps_topology_semantic_sha256(counterion_top)
        ),
        "topology_bond_graph_sha256": (
            (gromacs_bond_graph_identity(counterion_top) or {}).get(
                "bond_graph_sha256"
            )
        ),
    }
    all_geometry_checkpoints = completed_geometry_checkpoints(
        post_lammps_dir / "geometry_repair"
    )
    compatible_checkpoints = [
        row
        for row in all_geometry_checkpoints
        if row.get("physical_context") == checkpoint_context
    ]
    target_checkpoint_assessments = [
        {
            "checkpoint": row,
            "assessment": assess_geometry_checkpoint_target(
                row,
                pbc_dimensions=checkpoint_context["pbc_dimensions"],
                target_box_height_nm=checkpoint_context["target_box_height_nm"],
                wall_model_version=checkpoint_context["wall_model_version"],
                counterion_count=checkpoint_context["counterion_count"],
                counterion_species=checkpoint_context["counterion_species"],
            ),
        }
        for row in all_geometry_checkpoints
    ]
    target_compatible_checkpoints = [
        row["checkpoint"]
        for row in target_checkpoint_assessments
        if row["assessment"]["accepted"]
    ]
    resumable_checkpoints = (
        compatible_checkpoints or target_compatible_checkpoints
    )
    if pre_em_path.is_file() and pre_em_clean and legacy_candidate_mapping_proven:
        pre_em_status = "valid"
    elif resumable_checkpoints:
        pre_em_status = "resumable"
    elif legacy_candidate:
        pre_em_status = "migrated_pending_validation"
    elif not cleanup_loop_path.is_file():
        pre_em_status = "missing"
    else:
        pre_em_status = "stale"
    pre_em = {
        "stage": "pre_em_geometry_repair",
        "status": pre_em_status,
        "reusable": pre_em_status == "valid",
        "audit": str(cleanup_loop_path),
        "artifact": str(pre_em_path),
        "artifact_sha256": sha256_file(pre_em_path) if pre_em_path.is_file() else None,
        "candidate_sha256": sha256_file(pre_em_path) if legacy_candidate else None,
        "candidate_source_verified": legacy_candidate,
        "legacy_candidate_evidence": legacy_candidate_evidence,
        "topology_coordinate_mapping": legacy_candidate_identity,
        "compatible_geometry_checkpoint": (
            resumable_checkpoints[-1] if resumable_checkpoints else None
        ),
        "geometry_checkpoint_target_assessments": target_checkpoint_assessments,
        "reasons": (
            []
            if pre_em_path.is_file() and pre_em_clean and legacy_candidate_mapping_proven
            else ["resume_from_last_completed_geometry_repair_iteration"]
            if resumable_checkpoints
            else ["legacy_pre_em_candidate_requires_current_full_qc"]
            if legacy_candidate
            else ["legacy_candidate_topology_coordinate_mapping_unproven"]
            if legacy_candidate_evidence and not legacy_candidate_mapping_proven
            else ["pre_em_geometry_not_revalidated_clean"]
        ),
    }
    downstream_candidate = (
        resumable_checkpoints[-1] if resumable_checkpoints else None
    )
    if downstream_candidate is None and legacy_candidate:
        downstream_candidate = {
            "kind": "legacy_pre_em_candidate",
            "path": str(pre_em_path),
            "sha256": sha256_file(pre_em_path),
        }
    checkpoint_supersedes_regenerated_upstream = bool(
        target_compatible_checkpoints and not compatible_checkpoints
    )
    if target_compatible_checkpoints and counterions.get("status") not in {
        "valid",
        "migrated_valid",
    }:
        counterions = {
            **counterions,
            "status": "superseded_pending_validation",
            "reusable": False,
            "superseded_by": "pre_em_geometry_repair",
            "downstream_candidate": target_compatible_checkpoints[-1],
            "reasons": [
                "trusted_atomic_geometry_checkpoint_contains_the_target_"
                "counterion_population_and_topology_pair"
            ],
        }
    if downstream_candidate is not None and post_lammps.get("status") == "stale" and (
        set(post_lammps.get("failures", [])) == {"source_gro_byte_identical"}
        or checkpoint_supersedes_regenerated_upstream
    ):
        post_lammps = {
            **post_lammps,
            "status": "superseded_pending_validation",
            "reusable": False,
            "superseded_by": "pre_em_geometry_repair",
            "downstream_candidate": downstream_candidate,
            "reasons": [
                (
                    "trusted_atomic_downstream_checkpoint_supersedes_"
                    "regenerated_upstream"
                    if checkpoint_supersedes_regenerated_upstream
                    else "legacy_lammps_source_bytes_changed_but_a_trusted_"
                    "downstream_candidate_requires_current_full_qc"
                )
            ],
        }
    final_qc = _audit_stage(
        package_dir,
        stage="final_gromacs_em_and_qc",
        audit_relative="final_qc.json",
        accepted_keys=("accepted",),
    )
    terminal_resume = _accepted_post_cleanup_terminal(
        package_dir,
        expected_counterions=(
            int(expected_counterions)
            if expected_counterions is not None
            else crosslinks * 2
        ),
        expected_pbc_dimensions=(
            "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
        ),
        target_box_height_nm=(
            None if geometry_mode == "periodic_3d_bulk" else target_box_height_nm
        ),
    )
    if terminal_resume["accepted"]:
        counterions = {
            **counterions,
            "status": "superseded_valid",
            "reusable": False,
            "superseded_by": "accepted_post_cleanup_terminal",
            "terminal_resume_validation": terminal_resume,
            "reasons": [
                "original_counterion_output_bytes_were_superseded_by_a_"
                "validated_post_cleanup_terminal"
            ],
        }
        post_lammps = {
            **post_lammps,
            "status": "superseded_valid",
            "reusable": False,
            "superseded_by": "accepted_post_cleanup_terminal",
            "terminal_resume_validation": terminal_resume,
            "reasons": [
                "post_cleanup_terminal_preserves_the_validated_lammps_"
                "topology_and_geometry_lineage"
            ],
        }
        pre_em = {
            **pre_em,
            "status": "valid",
            "reusable": True,
            "audit": terminal_resume["pre_em_audit"],
            "artifact": terminal_resume["source_gro"],
            "terminal_resume_validation": terminal_resume,
            "reasons": [],
        }
        final_qc = {
            **final_qc,
            "status": "valid",
            "reusable": True,
            "terminal_resume_validation": terminal_resume,
            "reasons": [],
        }
    if geometry_mode != "periodic_3d_bulk" and not terminal_resume["accepted"]:
        if pre_em.get("status") in {
            "valid",
            "resumable",
            "migrated_pending_validation",
        }:
            post_lammps = {
                **post_lammps,
                "status": "superseded_pending_validation",
                "reusable": False,
                "superseded_by": "post_crosslink_local_first_geometry_candidate",
                "cleanup_order_policy_version": (
                    POST_CROSSLINK_CLEANUP_ORDER_VERSION
                ),
                "downstream_candidate": (
                    pre_em.get("compatible_geometry_checkpoint")
                    or {
                        "kind": "legacy_pre_em_candidate",
                        "path": pre_em.get("artifact"),
                        "sha256": pre_em.get("artifact_sha256"),
                    }
                ),
                "reasons": [
                    "front_loaded_make_dry_soft_npt_is_superseded_by_local_first_policy; "
                    "validate_the_downstream_geometry_candidate"
                ],
            }
        else:
            post_lammps = {
                **post_lammps,
                "status": "policy_skipped",
                "reusable": False,
                "cleanup_order_policy_version": (
                    POST_CROSSLINK_CLEANUP_ORDER_VERSION
                ),
                "reasons": [
                    "post_crosslink_dry2d_starts_with_local_geometry_repair_and_"
                    "original_forcefield_em; soft_npt_is_post_em_fallback_only"
                ],
            }
    formal = _audit_stage(
        package_dir,
        stage="formal_annealing",
        audit_relative="formal_annealing_audit.json",
        accepted_keys=("accepted",),
    )
    formal_dynamics = assess_formal_annealing_dynamics(package_dir)
    if not formal.get("reusable") and formal_dynamics.get("accepted"):
        formal = {
            **formal,
            "status": "migrated_valid",
            "reusable": True,
            "action": "reuse_dynamics_and_rerun_post_qc",
            "dynamics_resume_assessment": formal_dynamics,
            "reasons": [
                "formal_dynamics_and_post_em_are_complete; only post-annealing QC remains"
            ],
        }
    post_qc = _audit_stage(
        package_dir,
        stage="post_annealing_qc",
        audit_relative="post_annealing_dry_qc.json",
        accepted_keys=("accepted",),
    )
    adaptive = _audit_stage(
        package_dir,
        stage="adaptive_energy_search",
        audit_relative="annealing_energy_search_integration_audit.json",
        accepted_keys=("accepted",),
    )
    pre_anneal = _audit_stage(
        package_dir,
        stage="pre_anneal_cleanup",
        audit_relative="cleanup_profiles/pre_anneal_initial_packed_source/cleanup_profile_audit.json",
    )
    if first.get("reusable") or checkpoint["status"] == "resumable":
        embedded = first_audit.get("pre_annealing_packed_source_cleanup", {})
        if first.get("reusable") or embedded.get("accepted"):
            pre_anneal = {
                **pre_anneal,
                "status": "valid",
                "reusable": True,
                "reasons": [],
                "validated_by": "accepted_first_dry_terminal_or_checkpoint",
            }
    stages = [
        packing,
        pre_anneal,
        first_em,
        first_anneal,
        first_post,
        _audit_stage(
            package_dir,
            stage="pre_crosslink_cleanup",
            audit_relative="cleanup_profiles/pre_crosslink_source/cleanup_profile_audit.json",
        ),
        selector,
        raw,
        topology,
        counterions,
        post_lammps,
        pre_em,
        final_qc,
        formal,
        post_qc,
        adaptive,
    ]
    requested = {
        "pdb2gmx_topology_gate": execute_topology,
        "post_crosslink_lammps_cleanup": execute_cleanup,
        "pre_em_geometry_repair": execute_cleanup,
        "final_gromacs_em_and_qc": execute_cleanup,
        "formal_annealing": execute_formal_annealing,
        "post_annealing_qc": execute_formal_annealing,
        "adaptive_energy_search": anneal_until_energy_saturated,
    }
    for row in stages:
        if row["stage"] in requested and not requested[row["stage"]]:
            row["status"] = "not_requested"
            row["reusable"] = False
    invalid_seen = False
    invalidated_by: str | None = None
    for row in stages:
        if row["status"] == "not_requested":
            continue
        if invalid_seen and row["status"] in _NONINVALID_STAGE_STATES:
            row["status_before_invalidation"] = row["status"]
            row["status"] = "stale"
            row["reusable"] = False
            row.setdefault("reasons", []).append(
                f"invalidated_by_upstream_stage:{invalidated_by}"
            )
        if row["status"] not in _NONINVALID_STAGE_STATES and not invalid_seen:
            invalid_seen = True
            invalidated_by = row["stage"]
    for row in stages:
        row["action"] = stage_action(row["status"])
        if (
            row["stage"] == "formal_annealing"
            and row.get("dynamics_resume_assessment", {}).get("accepted")
        ):
            row["action"] = "reuse_dynamics_and_rerun_post_qc"
    boundary = next(
        (
            row["stage"]
            for row in stages
            if row["status"] not in _NONINVALID_STAGE_STATES | {"not_requested"}
        ),
        "complete",
    )
    deterministic = {
        "schema_version": RESUME_PLAN_SCHEMA_VERSION,
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "expected_target_fingerprint": expected_target_fingerprint,
        "recorded_target_fingerprint": recorded_fingerprint,
        "target_fingerprint_compatible": target_compatible,
        "target_fields_compatible": target_fields_compatible,
        "requested_build": {
            "chains": chains,
            "cus_per_chain": cus_per_chain,
            "crosslinks": crosslinks,
            "expected_counterions": expected_counterions,
            "candidate_index": candidate_index,
            "geometry_mode": geometry_mode,
        },
        "selected_resume_boundary": boundary,
        "stages": stages,
    }
    plan = {
        "created_at": utc_timestamp(),
        **deterministic,
        "accepted": target_compatible,
        "blocker": None if target_compatible else "target_system_fingerprint_mismatch",
        "decision_fingerprint": _stable_hash(deterministic),
        "reuse_stages": [row["stage"] for row in stages if row["status"] in _VALID_REUSE_STATES],
        "execute_from_stage": boundary,
        "mutation_permitted_after_plan": target_compatible,
    }
    write_json(package_dir / "resume_plan.json", plan)
    return plan
