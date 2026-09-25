from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .fixed_z_box import (
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    FIXED_Z_BOX_POLICY_VERSION,
)
from .gromacs_wall import (
    GROMACS_WALL_OVERLAY_FILENAME,
    LEGACY_GROMACS_WALL_OVERLAY_FILENAMES,
)


STAGE_RESUME_CONTRACT_VERSION = "crosspargen_stage_resume_contract_v1"
GEOMETRY_REPAIR_CHECKPOINT_VERSION = "crosspargen_geometry_repair_checkpoint_v1"
COUNTERION_INSERTION_POLICY_VERSION = "counterion_insertion_wall_safe_v3"
COUNTERION_CLEARANCE_ATTEMPTS_NM = (0.35, 0.30, 0.10, 0.001)
COUNTERION_BASE_SEED = 5821


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def stable_sha256(payload: Any) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def _system_seed_offset(system: str) -> int:
    try:
        return int(system)
    except ValueError:
        digest = hashlib.sha256(system.encode("utf-8")).digest()
        return int.from_bytes(digest[:4], byteorder="big", signed=False)


def stage_action(status: str) -> str:
    return {
        "valid": "reuse",
        "migrated_valid": "migrate_then_reuse",
        "superseded_pending_validation": "validate_downstream_checkpoint",
        "resumable": "resume_next_iteration",
        "migrated_pending_validation": "run_fresh_pre_em_qc",
        "not_requested": "blocked",
    }.get(status, "rerun")


def _normalized_lammps_topology_lines(
    path: Path, *, ignore_counterion_additions: bool
) -> list[str]:
    """Expand physical includes while excluding GROMACS-only staging details."""

    ignored_includes = {
        GROMACS_WALL_OVERLAY_FILENAME,
        *LEGACY_GROMACS_WALL_OVERLAY_FILENAMES,
    }
    include_re = re.compile(r'^\s*#\s*include\s+["<]([^">]+)[">]')
    visited: set[Path] = set()

    def expand(current: Path) -> list[str]:
        current = current.resolve()
        if current in visited:
            return [f"@repeated-include:{current.name.lower()}"]
        visited.add(current)
        if not current.is_file():
            return [f"@missing-include:{current.name.lower()}"]
        section = ""
        posres_depth = 0
        retained: list[str] = []
        for raw in current.read_text(encoding="utf-8", errors="ignore").splitlines():
            stripped = raw.split(";", 1)[0].strip()
            lowered = stripped.lower()
            if lowered.startswith("#ifdef") and "posres" in lowered.split():
                posres_depth += 1
                continue
            if posres_depth:
                if lowered.startswith("#if"):
                    posres_depth += 1
                elif lowered.startswith("#endif"):
                    posres_depth -= 1
                continue
            match = include_re.match(stripped)
            if match:
                include = match.group(1)
                name = Path(include).name
                if name in ignored_includes:
                    continue
                if ignore_counterion_additions and name.lower() == "ions.itp":
                    continue
                child = Path(include)
                if not child.is_absolute():
                    child = current.parent / child
                retained.extend(expand(child))
                continue
            if not stripped:
                continue
            section_match = re.match(r"^\[\s*([^]]+)\s*]$", lowered)
            if section_match:
                section = section_match.group(1).strip()
                retained.append(f"[{section}]")
                continue
            if ignore_counterion_additions and section == "molecules":
                fields = stripped.split()
                if fields and fields[0].upper() == "CL":
                    continue
            retained.append(" ".join(stripped.split()).lower())
        return retained

    return expand(path)


def lammps_topology_semantic_sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    return stable_sha256(
        _normalized_lammps_topology_lines(
            path, ignore_counterion_additions=False
        )
    )


def counterion_covalent_topology_semantic_sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    return stable_sha256(
        _normalized_lammps_topology_lines(
            path, ignore_counterion_additions=True
        )
    )


def _gro_residue_count(path: Path, residue_name: str) -> int:
    if not path.is_file():
        return -1
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    try:
        atom_count = int(lines[1].strip())
    except (IndexError, ValueError):
        return -1
    return sum(
        1
        for row in lines[2 : 2 + atom_count]
        if len(row) >= 10 and row[5:10].strip() == residue_name
    )


def _topology_molecule_count(path: Path, molecule_name: str) -> int:
    if not path.is_file():
        return -1
    section = ""
    count = 0
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        match = re.match(r"^\[\s*([^]]+)\s*]$", line)
        if match:
            section = match.group(1).strip().lower()
            continue
        fields = line.split()
        if section == "molecules" and len(fields) >= 2 and fields[0] == molecule_name:
            try:
                count += int(fields[1])
            except ValueError:
                return -1
    return count


def evaluate_counterion_resume(
    audit_path: Path,
    *,
    current_gro: Path,
    current_topology: Path,
    source_topology: Path,
    expected_count: int,
    expected_pbc_dimensions: str,
    expected_policy_version: str,
    expected_wall_policy_version: str,
    required_wall_clearance_nm: float,
    fresh_wall_clearance_passed: bool,
    accepted_config_sha256s: set[str] | None = None,
) -> dict[str, Any]:
    audit = read_json(audit_path) if audit_path.is_file() else {}
    recorded_config = audit.get("insertion_config")
    recorded_config_hash = (
        stable_sha256(recorded_config) if isinstance(recorded_config, dict) else None
    )
    config_schedule_compatible = False
    if isinstance(recorded_config, dict):
        recorded_system = str(recorded_config.get("system") or "")
        recorded_distance = recorded_config.get("minimum_requested_distance_nm")
        recorded_seed = recorded_config.get("placement_seed")
        for retry_index, retry_distance in enumerate(
            COUNTERION_CLEARANCE_ATTEMPTS_NM
        ):
            expected_seed = (
                COUNTERION_BASE_SEED
                + 1000 * retry_index
                + _system_seed_offset(recorded_system)
            ) % (2**32)
            if recorded_distance == retry_distance and recorded_seed == expected_seed:
                config_schedule_compatible = True
                break
    current_gro_hash = sha256_file(current_gro) if current_gro.is_file() else None
    current_top_hash = (
        sha256_file(current_topology) if current_topology.is_file() else None
    )
    source_semantic = counterion_covalent_topology_semantic_sha256(
        source_topology
    )
    output_semantic = counterion_covalent_topology_semantic_sha256(
        current_topology
    )
    semantic_topology_compatible = bool(
        source_semantic and output_semantic and source_semantic == output_semantic
    )
    config_allowed = bool(
        recorded_config_hash
        and audit.get("insertion_config_sha256") == recorded_config_hash
        and (
            accepted_config_sha256s is None
            or recorded_config_hash in accepted_config_sha256s
        )
        and recorded_config.get("count") == expected_count
        and recorded_config.get("pbc_dimensions") == expected_pbc_dimensions
        and (
            accepted_config_sha256s is not None
            or config_schedule_compatible
        )
    )
    checks = {
        "prior_audit_present": audit_path.is_file(),
        "prior_audit_passed": bool(audit.get("passed")),
        "policy_version": audit.get("counterion_insertion_policy_version")
        == expected_policy_version,
        "wall_policy_version": audit.get("wall_clearance_policy_version")
        == expected_wall_policy_version,
        "config_sha256": config_allowed,
        "source_or_output_gro_path": str(current_gro)
        in {
            str(audit.get("source_gro")),
            str(audit.get("output_gro")),
        },
        "pre_insertion_centering": bool(
            expected_pbc_dimensions == "xyz"
            or (
                isinstance(audit.get("pre_insertion_centering"), dict)
                and audit["pre_insertion_centering"].get("accepted")
            )
        ),
        "counterion_count": bool(
            int(audit.get("counterion_count", -1)) == int(expected_count)
            and _gro_residue_count(current_gro, "CL") == int(expected_count)
            and _topology_molecule_count(current_topology, "CL")
            == int(expected_count)
        ),
        "pbc_dimensions": audit.get("pbc_dimensions") == expected_pbc_dimensions,
        "required_wall_clearance_nm": audit.get("required_wall_clearance_nm")
        == required_wall_clearance_nm,
        "counterion_wall_clearance": bool(fresh_wall_clearance_passed),
        "output_gro_sha256": bool(
            current_gro_hash
            and audit.get("output_gro_sha256") == current_gro_hash
        ),
        "output_topology_sha256": bool(
            current_top_hash
            and audit.get("output_topology_sha256") == current_top_hash
        ),
    }
    source_lineage_present = bool(
        audit.get("source_gro_sha256_before_insertion")
        or audit.get("source_gro_lineage", {}).get("migration_verified")
    )
    source_topology_exact = bool(
        source_topology.is_file()
        and audit.get("source_topology_sha256_before_insertion")
        == sha256_file(source_topology)
    )
    migratable = bool(
        all(checks.values())
        and semantic_topology_compatible
        and (not source_lineage_present or not source_topology_exact)
    )
    valid = bool(all(checks.values()) and source_lineage_present and source_topology_exact)
    status = "valid" if valid else "migrated_valid" if migratable else (
        "stale" if audit_path.is_file() else "missing"
    )
    failures = [name for name, passed in checks.items() if not passed]
    if not semantic_topology_compatible:
        failures.append("source_output_lammps_topology_semantics")
    return {
        "stage": "counterion_insertion",
        "status": status,
        "action": stage_action(status),
        "reusable": status in {"valid", "migrated_valid"},
        "audit": str(audit_path),
        "checks": {
            **checks,
            "source_gro_lineage_present": source_lineage_present,
            "source_topology_sha256": source_topology_exact,
            "source_output_lammps_topology_semantics": semantic_topology_compatible,
        },
        "failures": failures,
        "current": {
            "gro": str(current_gro),
            "gro_sha256": current_gro_hash,
            "topology": str(current_topology),
            "topology_sha256": current_top_hash,
            "source_topology": str(source_topology),
            "source_topology_sha256": (
                sha256_file(source_topology) if source_topology.is_file() else None
            ),
            "source_lammps_semantic_sha256": source_semantic,
            "output_lammps_semantic_sha256": output_semantic,
        },
        "migration_required": status == "migrated_valid",
    }


def migrate_counterion_audit(
    audit_path: Path, assessment: dict[str, Any]
) -> dict[str, Any]:
    if assessment.get("status") != "migrated_valid":
        raise ValueError("Counterion audit migration requires migrated_valid assessment")
    prior = read_json(audit_path)
    current = assessment["current"]
    migrated = {
        **prior,
        "source_topology_sha256_before_insertion": current[
            "source_topology_sha256"
        ],
        "source_topology_lammps_semantic_sha256": current[
            "source_lammps_semantic_sha256"
        ],
        "output_topology_lammps_semantic_sha256": current[
            "output_lammps_semantic_sha256"
        ],
        "source_gro_lineage": {
            "migration_verified": True,
            "basis": (
                "exact output GRO/TOP hashes, current counterion QC, and "
                "LAMMPS-equivalent covalent topology"
            ),
            "legacy_source_gro_sha256_before_insertion": prior.get(
                "source_gro_sha256_before_insertion"
            ),
        },
        "resume_status": "migrated_valid",
        "stage_resume_contract_version": STAGE_RESUME_CONTRACT_VERSION,
    }
    migration = {
        "created_at": utc_timestamp(),
        "accepted": True,
        "applied": True,
        "phase": "counterion_provenance_migration",
        "audit": str(audit_path),
        "assessment": assessment,
        "output_gro_unchanged": current["gro_sha256"],
        "output_topology_unchanged": current["topology_sha256"],
    }
    write_json(audit_path, migrated)
    write_json(audit_path.with_name(audit_path.stem + "_migration_audit.json"), migration)
    return migrated


def evaluate_lammps_cleanup_resume(
    stage_dir: Path,
    *,
    source_gro: Path,
    source_topology: Path,
    run_steps: int,
    target_box_height_nm: float | None,
) -> dict[str, Any]:
    audit_path = stage_dir / "make_dry_precleanup_audit.json"
    audit = read_json(audit_path) if audit_path.is_file() else {}
    formal_dir = stage_dir / "make_dry_style_cleanup"
    lammps_stage_audit_path = formal_dir / "lammps_stage_audit.json"
    lammps_stage_audit = (
        read_json(lammps_stage_audit_path)
        if lammps_stage_audit_path.is_file()
        else {}
    )
    recorded_output = Path(str(audit.get("output_gro") or ""))
    candidates = [
        recorded_output,
        formal_dir / "soft_min_z_centered.gro",
        stage_dir / "workdir" / "make_dry_soft_min_z_centered.gro",
    ]
    output = next((path for path in candidates if path.is_file()), candidates[1])
    current_top_semantic = lammps_topology_semantic_sha256(source_topology)
    recorded = audit.get("source_hashes", {})
    formal_top = formal_dir / "topol.top"
    topology_compatible = bool(
        source_topology.is_file()
        and (
            recorded.get("top_sha256") == sha256_file(source_topology)
            or recorded.get("lammps_semantic_top_sha256") == current_top_semantic
            or (
                formal_top.is_file()
                and lammps_topology_semantic_sha256(formal_top)
                == current_top_semantic
            )
        )
    )
    checks = {
        "audit_success": bool(audit.get("success")),
        "lammps_stage_audit_success": bool(lammps_stage_audit.get("success")),
        "lammps_engine_health": bool(
            lammps_stage_audit.get("engine_health", {}).get("passed", True)
        ),
        "source_gro_byte_identical": bool(
            source_gro.is_file()
            and recorded.get("gro_sha256") == sha256_file(source_gro)
        ),
        "source_topology_lammps_semantics": topology_compatible,
        "run_steps": int(audit.get("run_steps", -1)) == int(run_steps),
        "target_box_height_nm": audit.get("target_box_height_nm")
        == target_box_height_nm,
        "fixed_z_policy": bool(
            target_box_height_nm is None
            or audit.get("fixed_z_box_policy_version") == FIXED_Z_BOX_POLICY_VERSION
        ),
        "wall_model": bool(
            target_box_height_nm is None
            or audit.get("lammps_wall_model_version")
            == DRY2D_LAMMPS_WALL_MODEL_VERSION
        ),
        "output_complete": output.is_file() and output.stat().st_size > 0,
        "output_hash_compatible": bool(
            output.is_file()
            and (
                not audit.get("output_gro_sha256")
                or audit.get("output_gro_sha256") == sha256_file(output)
            )
        ),
    }
    reusable = all(checks.values())
    exact_semantic_record = bool(
        recorded.get("lammps_semantic_top_sha256") == current_top_semantic
        and audit.get("output_gro_sha256")
        and output.is_file()
        and audit.get("output_gro_sha256") == sha256_file(output)
    )
    status = (
        "valid"
        if reusable and exact_semantic_record
        else "migrated_valid"
        if reusable
        else "stale"
        if audit_path.is_file()
        else "missing"
    )
    return {
        "stage": "post_crosslink_lammps_cleanup",
        "status": status,
        "action": stage_action(status),
        "reusable": reusable,
        "audit": str(audit_path),
        "output_gro": str(output),
        "checks": checks,
        "failures": [name for name, passed in checks.items() if not passed],
        "current_lammps_semantic_top_sha256": current_top_semantic,
        "resource_metadata_excluded_from_physical_identity": [
            "lammps_ranks",
            "lammps_gpu_id",
            "lammps_acceleration_requested",
            "cpu_affinity",
        ],
    }


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def completed_geometry_checkpoints(root: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if not root.is_dir():
        return rows
    for directory in sorted(root.glob("iteration_[0-9][0-9][0-9]")):
        audit_path = directory / "completed_audit.json"
        if not audit_path.is_file():
            continue
        audit = read_json(audit_path)
        output = Path(str(audit.get("output_gro") or ""))
        if (
            audit.get("completed")
            and output.is_file()
            and audit.get("output_gro_sha256") == sha256_file(output)
        ):
            rows.append(audit)
    return rows


def write_geometry_checkpoint(
    root: Path,
    *,
    iteration: int,
    input_gro: Path,
    output_gro: Path,
    topology: Path,
    qc: dict[str, Any],
    accepted: bool,
    kind: str,
    physical_context: dict[str, Any],
    runtime_resources: dict[str, Any],
    previous_checkpoint_id: str | None,
) -> dict[str, Any]:
    directory = root / f"iteration_{iteration:03d}"
    directory.mkdir(parents=True, exist_ok=True)
    input_copy = directory / "input.gro"
    output_copy = directory / "output.gro"
    topology_copy = directory / "topology.top"
    input_copy.write_bytes(input_gro.read_bytes())
    output_copy.write_bytes(output_gro.read_bytes())
    topology_copy.write_bytes(topology.read_bytes())
    checkpoint_id = stable_sha256(
        {
            "iteration": iteration,
            "input": sha256_file(input_copy),
            "output": sha256_file(output_copy),
            "topology": lammps_topology_semantic_sha256(topology_copy),
            "physical_context": physical_context,
            "previous": previous_checkpoint_id,
        }
    )
    audit = {
        "created_at": utc_timestamp(),
        "version": GEOMETRY_REPAIR_CHECKPOINT_VERSION,
        "completed": True,
        "checkpoint_id": checkpoint_id,
        "previous_checkpoint_id": previous_checkpoint_id,
        "iteration": iteration,
        "kind": kind,
        "input_gro": str(input_copy),
        "input_gro_sha256": sha256_file(input_copy),
        "output_gro": str(output_copy),
        "output_gro_sha256": sha256_file(output_copy),
        "topology": str(topology_copy),
        "topology_sha256": sha256_file(topology_copy),
        "lammps_topology_semantic_sha256": lammps_topology_semantic_sha256(
            topology_copy
        ),
        "physical_context": physical_context,
        "physical_context_sha256": stable_sha256(physical_context),
        "runtime_resources": runtime_resources,
        "qc": qc,
        "accepted": bool(accepted),
        "next_action": "enter_gromacs_em" if accepted else "continue_geometry_repair",
    }
    _atomic_write_json(directory / "completed_audit.json", audit)
    _atomic_write_json(
        root / "latest_valid_checkpoint.json",
        {
            "version": GEOMETRY_REPAIR_CHECKPOINT_VERSION,
            "checkpoint_id": checkpoint_id,
            "iteration": iteration,
            "completed_audit": str(directory / "completed_audit.json"),
        },
    )
    return audit
