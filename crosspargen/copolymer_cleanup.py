from __future__ import annotations

from collections import defaultdict, deque
from pathlib import Path
import hashlib
import json
import shutil
import sys
from typing import Any

from .audit import utc_timestamp, write_json
from .fixed_z_box import (
    DRY2D_WALL_SINGULARITY_GUARD_NM,
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    FIXED_Z_BOX_POLICY_VERSION,
    dry2d_lammps_wall_model,
    audit_gro_wall_clearance,
    enforce_fixed_z_gro,
    gro_contains_resname,
    preserve_fixed_z_gro,
)
from .gromacs_wall import GROMACS_DRY2D_WALL_POLICY_VERSION
from .dry2d_stage_resume import (
    POST_CROSSLINK_CLEANUP_ORDER_VERSION,
    POST_CROSSLINK_LOCAL_EM_ATTEMPT_LIMIT,
    assess_geometry_checkpoint_target,
    assess_legacy_geometry_candidate_identity,
    completed_geometry_checkpoints,
    evaluate_lammps_cleanup_resume,
    gromacs_bond_graph_identity,
    lammps_data_bond_graph_identity,
    lammps_topology_semantic_sha256,
    write_geometry_checkpoint,
)
from .gromacs_topology_bundle import materialize_topology_bundle
from .pe_aromatic_cleanup import (
    PROJECT_ROOT,
    REFERENCE_CLEANUP_DIR,
    _qc,
    _read_json,
    _repair_to_pre_em_clean,
    _run_bulk3d_soft_npt_after_clean,
    _run_lbfgs,
    _run_logged,
    _run_steep,
    _write_cleanup_csv,
)
from .topology import audit_network_connectivity, parse_gromacs_topology


MAKE_DRY_RUN_STEPS = 200_000
DEFAULT_MAKE_DRY_LAMMPS_RANKS = 8


def _fixed_z_em_mdp(*, integrator: str) -> str:
    """Use the validated dry2d wall model for every fixed-height GROMACS EM."""

    path = Path(__file__).resolve().parents[1] / "configs" / "first_dry_opt.mdp"
    text = path.read_text(encoding="utf-8")
    if integrator == "l-bfgs":
        text = text.replace("integrator              = steep", "integrator              = l-bfgs")
        text = text.replace("emtol                   = 500.0", "emtol                   = 100.0")
        text = text.replace("emstep                  = 0.05", "emstep                  = 0.01")
    elif integrator != "steep":
        raise ValueError(f"Unsupported fixed-z EM integrator: {integrator}")
    return text


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _lammps_topology_semantic_sha256(path: Path) -> str:
    """Compatibility wrapper for the shared LAMMPS physical-topology hash."""

    value = lammps_topology_semantic_sha256(path)
    if value is None:
        raise FileNotFoundError(path)
    return value


def _run_formal_make_dry_precleanup(
    package_dir: Path,
    workdir: Path,
    *,
    system: str,
    lammps_command: str | None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str,
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    lammps_gpu_architecture: str | None = None,
    lammps_gpu_ranks: int = 1,
    lammps_kokkos_threads: int = 1,
    ranks: int = DEFAULT_MAKE_DRY_LAMMPS_RANKS,
    run_steps: int = MAKE_DRY_RUN_STEPS,
    target_box_height_nm: float | None = None,
    required_resume_action: str | None = None,
) -> tuple[str, dict[str, Any]]:
    """Run or reuse the validated InterMol/make_dry soft-NPT pre-cleanup."""
    source_gro = workdir / "conf.gro"
    source_top = workdir / "topol.top"
    source_hashes = {
        "gro_sha256": _sha256(source_gro),
        "top_sha256": _sha256(source_top),
        "lammps_semantic_top_sha256": _lammps_topology_semantic_sha256(source_top),
    }
    source_bond_graph = gromacs_bond_graph_identity(source_top)
    source_hashes["bond_graph_sha256"] = (
        source_bond_graph.get("bond_graph_sha256")
        if source_bond_graph is not None
        else None
    )
    formal_dir = package_dir / "make_dry_style_cleanup"
    formal_dir.mkdir(parents=True, exist_ok=True)
    wrapper_audit_path = package_dir / "make_dry_precleanup_audit.json"
    centered = formal_dir / "soft_min_z_centered.gro"
    existing = _read_json(wrapper_audit_path) if wrapper_audit_path.is_file() else {}
    resume_assessment = evaluate_lammps_cleanup_resume(
        package_dir,
        source_gro=source_gro,
        source_topology=source_top,
        run_steps=run_steps,
        target_box_height_nm=target_box_height_nm,
    )
    existing_topology_compatible = bool(
        resume_assessment.get("checks", {}).get(
            "source_topology_lammps_semantics"
        )
    )
    reusable = bool(resume_assessment.get("reusable"))
    if required_resume_action in {"reuse", "migrate_then_reuse"} and not reusable:
        raise RuntimeError(
            "accepted_resume_plan_runtime_mismatch: post-crosslink LAMMPS was "
            "planned for reuse but runtime validation failed: "
            + ", ".join(resume_assessment.get("failures", []))
        )

    module_command = [sys.executable, "-m", "crosspargen.make_dry_cleanup"]
    common = [
        "--workdir", str(formal_dir),
        "--system", system,
        "--lammps-ranks", str(ranks),
        "--run-steps", str(run_steps),
        "--lammps-acceleration", lammps_acceleration,
        "--lammps-gpu-id", str(lammps_gpu_id),
        "--lammps-gpu-ranks", str(lammps_gpu_ranks),
        "--lammps-kokkos-threads", str(lammps_kokkos_threads),
    ]
    if target_box_height_nm is not None:
        common.extend(["--fixed-box-height-nm", str(target_box_height_nm)])
    if lammps_command:
        common.extend(["--lammps", lammps_command])
    if lammps_cpu_command:
        common.extend(["--lammps-cpu", lammps_cpu_command])
    if lammps_gpu_architecture:
        common.extend(
            ["--lammps-gpu-architecture", lammps_gpu_architecture]
        )
    if mpiexec_command:
        common.extend(["--mpiexec", mpiexec_command])
    prepare_command = [
        *module_command,
        "prepare",
        *common,
        "--source-gro", str(source_gro),
        "--source-top", str(source_top),
    ]
    lammps_stage_command = [*module_command, "lammps", *common]
    prepare_rc: int | None = None
    lammps_rc: int | None = None
    if not reusable:
        prepare_rc = _run_logged(
            prepare_command,
            package_dir,
            formal_dir / "prepare.stdout",
        )
        if prepare_rc != 0:
            raise RuntimeError(
                "Formal make_dry InterMol preparation failed; inspect "
                f"{formal_dir / 'prepare.stdout'}"
            )
        lammps_rc = _run_logged(
            lammps_stage_command,
            package_dir,
            formal_dir / "lammps_stage.stdout",
        )
        if lammps_rc != 0 or not centered.is_file():
            raise RuntimeError(
                "Formal make_dry LAMMPS stage failed; inspect "
                f"{formal_dir / 'lammps_stage.stdout'}"
            )

    lammps_audit = _read_json(formal_dir / "lammps_stage_audit.json")
    prepare_audit = _read_json(formal_dir / "prepare_audit.json")
    if not (
        prepare_audit.get("success")
        and lammps_audit.get("success")
        and lammps_audit.get("lammps_acceleration", {}).get("accepted")
        and (
            reusable
            or lammps_audit.get("lammps_acceleration", {}).get("requested")
            == lammps_acceleration
        )
    ):
        raise RuntimeError(
            "Formal make_dry audits did not pass the requested acceleration gate"
        )
    final_data_value = lammps_audit.get("final_data")
    final_data = (
        Path(str(final_data_value)).expanduser()
        if final_data_value
        else formal_dir / "intermol" / "soft_min.lammps-data"
    )
    completed_bond_graph = lammps_data_bond_graph_identity(final_data)
    if (
        source_bond_graph is not None
        and completed_bond_graph is not None
        and (
            source_bond_graph["atom_count"] != completed_bond_graph["atom_count"]
            or source_bond_graph["bond_count"] != completed_bond_graph["bond_count"]
            or source_bond_graph["bond_graph_sha256"]
            != completed_bond_graph["bond_graph_sha256"]
        )
    ):
        raise RuntimeError(
            "Formal make_dry LAMMPS atom-index bond graph does not match the "
            "source GROMACS topology; refusing to publish a coordinate/topology "
            "mismatch"
        )

    output_name = "make_dry_soft_min_z_centered.gro"
    shutil.copy2(centered, workdir / output_name)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "formal_make_dry_precleanup",
        "success": True,
        "reused_existing_output": reusable,
        "source_gro": str(source_gro),
        "source_top": str(source_top),
        "source_hashes": source_hashes,
        "source_bond_graph": source_bond_graph,
        "completed_lammps_bond_graph": completed_bond_graph,
        "gromacs_wall_policy_version": (
            GROMACS_DRY2D_WALL_POLICY_VERSION
            if target_box_height_nm is not None
            else None
        ),
        "lammps_cache_topology_compatible": existing_topology_compatible,
        "resume_assessment": resume_assessment,
        "resume_action_consumed": required_resume_action,
        "commands_executed_current_run": (
            [] if reusable else [prepare_command, lammps_stage_command]
        ),
        "completed_stage_runtime_resources": {
            "lammps_ranks": lammps_audit.get("ranks"),
            "lammps_acceleration_requested": lammps_audit.get(
                "lammps_acceleration", {}
            ).get("requested"),
            "lammps_acceleration_selected": lammps_audit.get(
                "lammps_acceleration", {}
            ).get("selected"),
        },
        "current_resume_request_resources": {
            "lammps_ranks": ranks,
            "lammps_cpu_command": lammps_cpu_command,
            "lammps_gpu_architecture": lammps_gpu_architecture,
            "lammps_gpu_ranks": lammps_gpu_ranks,
            "lammps_kokkos_threads": lammps_kokkos_threads,
            "lammps_acceleration": lammps_acceleration,
            "lammps_gpu_id": lammps_gpu_id,
        },
        "formal_workdir": str(formal_dir),
        "output_gro": str(workdir / output_name),
        "output_gro_sha256": _sha256(workdir / output_name),
        "prepare_command": prepare_command,
        "prepare_returncode": prepare_rc,
        "lammps_command": lammps_stage_command,
        "lammps_returncode": lammps_rc,
        "lammps_ranks": ranks,
        "lammps_gpu_ranks": lammps_gpu_ranks,
        "lammps_kokkos_threads": lammps_kokkos_threads,
        "lammps_effective_ranks": lammps_audit.get("ranks"),
        "lammps_acceleration_requested": lammps_acceleration,
        "lammps_acceleration_selected": lammps_audit.get(
            "lammps_acceleration", {}
        ).get("selected"),
        "lammps_gpu_id": lammps_gpu_id,
        "run_steps": run_steps,
        "run_time_ps": run_steps / 1000.0,
        "target_box_height_nm": target_box_height_nm,
        "fixed_z_box_policy_version": (
            FIXED_Z_BOX_POLICY_VERSION if target_box_height_nm is not None else None
        ),
        "lammps_wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION
            if target_box_height_nm is not None
            else None
        ),
        "lammps_wall_model": (
            dry2d_lammps_wall_model()
            if target_box_height_nm is not None
            else None
        ),
        "prepare_audit": str(formal_dir / "prepare_audit.json"),
        "lammps_stage_audit": str(formal_dir / "lammps_stage_audit.json"),
        "engine_health": lammps_audit.get("engine_health"),
    }
    write_json(wrapper_audit_path, audit)
    return output_name, audit


def _restore_box_floor(
    workdir: Path,
    gro_name: str,
    floor_gro_name: str,
    label: str,
    *,
    fixed_z_nm: float | None = None,
) -> tuple[str, dict[str, Any]]:
    """Restore bonded z images before expanding a slab-oriented LAMMPS box."""
    source = workdir / gro_name
    floor_source = workdir / floor_gro_name
    if fixed_z_nm is not None:
        output_name = f"{label}_box_restored.gro"
        fixed_z_stage = (
            preserve_fixed_z_gro
            if gro_contains_resname(source)
            else enforce_fixed_z_gro
        )
        audit = fixed_z_stage(
            source,
            workdir / output_name,
            target_height_nm=fixed_z_nm,
        )
        return output_name, {
            **audit,
            "source_gro": gro_name,
            "floor_source_gro": floor_gro_name,
            "output_gro": output_name,
            "changed": bool(
                abs(float(audit["input_box_nm"][2]) - fixed_z_nm) > 1.0e-6
                or abs(float(audit["global_z_translation_nm"])) > 1.0e-6
            ),
            "reason": (
                "Dry2d target box height is an immutable physical wall separation. "
                "Post-counterion coordinates are preserved; z images are not periodic."
            ),
        }
    lines = source.read_text(encoding="utf-8").splitlines()
    floor_lines = floor_source.read_text(encoding="utf-8").splitlines()
    box = [float(value) for value in lines[-1].split()]
    floor = [float(value) for value in floor_lines[-1].split()]
    if len(box) != 3 or len(floor) != 3:
        raise ValueError("Cleanup currently requires orthorhombic three-value GRO boxes")
    box_floor_changed = any(value < floor_value for value, floor_value in zip(box, floor))
    output_name = gro_name
    restored = [max(value, floor_value) for value, floor_value in zip(box, floor)]
    image_shifted_atom_count = 0
    coordinate_updated_atom_count = 0
    maximum_bond_distance_nm = None
    atom_count = int(lines[1].strip())
    coordinates: dict[int, list[float]] = {}
    line_indices: dict[int, int] = {}
    for line_index, line in enumerate(lines[2 : 2 + atom_count], start=2):
        atom_id = int(line[15:20])
        coordinates[atom_id] = [
            float(line[20:28]),
            float(line[28:36]),
            float(line[36:44]),
        ]
        line_indices[atom_id] = line_index
    _atoms, bonds = parse_gromacs_topology(workdir / "topol.top")
    adjacency: dict[int, set[int]] = defaultdict(set)
    for atom_i, atom_j in bonds:
        adjacency[atom_i].add(atom_j)
        adjacency[atom_j].add(atom_i)
    unwrapped_z: dict[int, float] = {}
    for root in coordinates:
        if root in unwrapped_z:
            continue
        unwrapped_z[root] = coordinates[root][2]
        queue: deque[int] = deque([root])
        while queue:
            atom_i = queue.popleft()
            for atom_j in adjacency.get(atom_i, ()):
                if atom_j in unwrapped_z or atom_j not in coordinates:
                    continue
                delta = coordinates[atom_j][2] - coordinates[atom_i][2]
                delta -= round(delta / box[2]) * box[2]
                unwrapped_z[atom_j] = unwrapped_z[atom_i] + delta
                queue.append(atom_j)
    bonded_image_changed = any(
        abs(z_value - coordinates[atom_id][2]) > 5.0e-4
        for atom_id, z_value in unwrapped_z.items()
    )
    changed = box_floor_changed or bonded_image_changed
    if changed:
        margin_nm = 0.15
        z_min = min(unwrapped_z.values())
        z_max = max(unwrapped_z.values())
        shift = margin_nm - z_min
        required_z = z_max - z_min + 2.0 * margin_nm
        restored[2] = max(floor[2], required_z)
        for atom_id, z_value in unwrapped_z.items():
            new_z = z_value + shift
            if abs(z_value - coordinates[atom_id][2]) > 0.5 * box[2]:
                image_shifted_atom_count += 1
            if abs(new_z - coordinates[atom_id][2]) > 5.0e-4:
                coordinate_updated_atom_count += 1
            line_index = line_indices[atom_id]
            line = lines[line_index]
            lines[line_index] = line[:36] + f"{new_z:8.3f}" + line[44:]
            coordinates[atom_id][2] = new_z
        maximum_bond_distance_nm = 0.0
        for atom_i, atom_j in bonds:
            if atom_i not in coordinates or atom_j not in coordinates:
                continue
            delta = []
            for axis in range(3):
                value = coordinates[atom_i][axis] - coordinates[atom_j][axis]
                if axis < 2:
                    value -= round(value / restored[axis]) * restored[axis]
                delta.append(value)
            maximum_bond_distance_nm = max(
                maximum_bond_distance_nm,
                sum(value * value for value in delta) ** 0.5,
            )
        output_name = f"{label}_box_restored.gro"
        lines[-1] = "".join(f"{value:10.5f}" for value in restored)
        (workdir / output_name).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return output_name, {
        "source_gro": gro_name,
        "floor_source_gro": floor_gro_name,
        "input_box_nm": box,
        "floor_box_nm": floor,
        "output_box_nm": restored,
        "changed": changed,
        "box_floor_changed": box_floor_changed,
        "bonded_image_changed": bonded_image_changed,
        "bonded_image_shifted_atom_count": image_shifted_atom_count,
        "coordinate_updated_atom_count": coordinate_updated_atom_count,
        "maximum_bond_distance_after_restore_nm": maximum_bond_distance_nm,
        "output_gro": output_name,
        "reason": (
            "The shared membrane cleanup may contract z to the atomic span for "
            "LAMMPS. Bonded images are unwrapped in that periodic box before "
            "restoring at least the original packed box for GROMACS PME."
        ),
    }


def _em_force_ok(summary: dict[str, Any]) -> bool:
    return bool(summary.get("lbfgs_ok") or summary.get("steep_ok"))


def _geometry_acceptance(qc: dict[str, Any] | None) -> dict[str, Any]:
    bond = qc.get("bond", {}) if qc else {}
    detect = qc.get("detect", {}) if qc else {}
    angle = qc.get("angle", {}) if qc else {}
    planarity = qc.get("planarity", {}) if qc else {}
    return {
        "missing_params": bond.get("missing_param_count"),
        "bond_fail_count": bond.get("fail_count"),
        "piercing_count": detect.get("piercing_count"),
        "angle_missing_params": angle.get("missing_params"),
        "angle_fail_count": angle.get("fail_count"),
        "planarity_failure_count": planarity.get("failure_count"),
    }


def _core_geometry_accepted(qc: dict[str, Any] | None) -> bool:
    """Hard local gates; finite-stiffness improper deviations remain warnings."""
    if not qc:
        return False
    bond = qc.get("bond", {})
    detect = qc.get("detect", {})
    angle = qc.get("angle", {})
    return bool(
        int(bond.get("missing_param_count", -1)) == 0
        and int(bond.get("fail_count", -1)) == 0
        and int(detect.get("piercing_count", -1)) == 0
        and int(angle.get("missing_params", -1)) == 0
        and int(angle.get("fail_count", -1)) == 0
    )


def _count_gro_resname(path: Path, resname: str) -> int:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atom_count = int(lines[1].strip())
    return sum(
        1
        for row in lines[2 : 2 + atom_count]
        if row[5:10].strip() == resname
    )


def _count_topology_molecule(path: Path, molecule: str) -> int:
    section = ""
    count = 0
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip().lower()
            continue
        fields = line.split()
        if section == "molecules" and len(fields) >= 2 and fields[0] == molecule:
            count += int(fields[1])
    return count


def _expected_counterion_count(package_dir: Path, profile: str) -> int | None:
    if profile != "post_crosslink_product":
        return 0
    run_package = package_dir.parents[1]
    matches = sorted(run_package.glob("system*_counterion_insertion_audit.json"))
    if len(matches) != 1:
        return None
    audit = _read_json(matches[0])
    if not audit.get("passed"):
        return None
    value = audit.get("counterion_count")
    return int(value) if value is not None else None


def _expected_counterion_species(package_dir: Path, profile: str) -> str | None:
    if profile != "post_crosslink_product":
        return "none"
    run_package = package_dir.parents[1]
    matches = sorted(run_package.glob("system*_counterion_insertion_audit.json"))
    if len(matches) != 1:
        return None
    audit = _read_json(matches[0])
    if not audit.get("passed"):
        return None
    return str(audit.get("counterion") or "CL").upper()


def _counterion_provenance(
    package_dir: Path,
    profile: str,
    *,
    expected_counterion_count: int | None = None,
    checkpoint: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if profile != "post_crosslink_product":
        return {
            "accepted": True,
            "reason": "not_applicable_before_crosslinking",
            "counterion_count": 0,
            "cleanup_profile": profile,
        }
    run_package = package_dir.parents[1]
    matches = sorted(run_package.glob("system*_counterion_insertion_audit.json"))
    if len(matches) != 1:
        checkpoint_count = (checkpoint or {}).get("physical_context", {}).get(
            "counterion_count"
        )
        if (
            checkpoint is not None
            and expected_counterion_count is not None
            and checkpoint_count is not None
            and int(checkpoint_count) == int(expected_counterion_count)
        ):
            return {
                "accepted": True,
                "reason": "trusted_atomic_geometry_checkpoint",
                "counterion_count": int(checkpoint_count),
                "checkpoint_id": checkpoint.get("checkpoint_id"),
                "checkpoint_output_gro_sha256": checkpoint.get(
                    "output_gro_sha256"
                ),
                "checkpoint_topology_sha256": checkpoint.get("topology_sha256"),
            }
        return {"accepted": False, "reason": "unique_counterion_audit_not_found"}
    audit = _read_json(matches[0])
    return {
        "accepted": bool(audit.get("passed")),
        "audit": str(matches[0]),
        "audit_sha256": _sha256(matches[0]),
        "resume_status": audit.get("resume_status", "valid"),
        "counterion_count": audit.get("counterion_count"),
        "output_gro_sha256": audit.get("output_gro_sha256"),
        "output_topology_sha256": audit.get("output_topology_sha256"),
        "policy_version": audit.get("counterion_insertion_policy_version"),
        "wall_policy_version": audit.get("wall_clearance_policy_version"),
    }


def _fresh_pre_em_validation(
    package_dir: Path,
    workdir: Path,
    gro_name: str,
    *,
    jobs: int,
    pbc_dimensions: str,
    target_box_height_nm: float | None,
    profile: str,
    expected_counterion_count: int | None = None,
    expected_counterion_species: str = "CL",
) -> dict[str, Any]:
    expected_counterion_species = expected_counterion_species.strip().upper()
    gro_path = workdir / gro_name
    topology = workdir / "topol.top"
    expected_counterions = (
        int(expected_counterion_count)
        if expected_counterion_count is not None
        else _expected_counterion_count(package_dir, profile)
    )
    counterion_resnames = (
        ()
        if expected_counterions == 0 or expected_counterion_species == "NONE"
        else (expected_counterion_species,)
    )
    geometry = _qc(workdir, gro_name, "cleanup_resumed_pre_em_qc", jobs)
    wall = (
        audit_gro_wall_clearance(
            gro_path,
            required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
            target_height_nm=target_box_height_nm,
            counterion_resnames=counterion_resnames,
        )
        if pbc_dimensions == "xy"
        else {"accepted": True, "policy": "not_applicable_periodic_3d_bulk"}
    )
    actual_gro_counterions = (
        0
        if not counterion_resnames
        else _count_gro_resname(gro_path, expected_counterion_species)
    )
    actual_top_counterions = (
        0
        if not counterion_resnames
        else _count_topology_molecule(topology, expected_counterion_species)
    )
    counterions = {
        "expected_count": expected_counterions,
        "gro_count": actual_gro_counterions,
        "topology_count": actual_top_counterions,
        "accepted": bool(
            (
                expected_counterions is not None
                and actual_gro_counterions == expected_counterions
                and actual_top_counterions == expected_counterions
            )
            or (
                expected_counterions is None
                and actual_gro_counterions == 0
                and actual_top_counterions == 0
            )
        ),
    }
    if expected_counterion_species != "CL":
        counterions["species"] = expected_counterion_species
    connectivity = (
        audit_network_connectivity(
            topology,
            gro_path,
            excluded_resnames=counterion_resnames,
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        if profile == "post_crosslink_product"
        else {"accepted": True, "reason": "validated_by_profile_contract_later"}
    )
    box_nm = [float(value) for value in gro_path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines()[-1].split()[:3]]
    box = {
        "box_nm": box_nm,
        "pbc_dimensions": pbc_dimensions,
        "target_box_height_nm": target_box_height_nm,
        "accepted": bool(
            len(box_nm) == 3
            and (
                target_box_height_nm is None
                or abs(box_nm[2] - target_box_height_nm) <= 1.0e-5
            )
        ),
    }
    parameter_complete = bool(
        int(geometry.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(geometry.get("angle", {}).get("missing_params", -1)) == 0
    )
    runtime_safe = bool(
        parameter_complete
        and wall.get("accepted")
        and counterions["accepted"]
        and connectivity.get("accepted")
        and box["accepted"]
    )
    accepted = bool(_core_geometry_accepted(geometry) and runtime_safe)
    runtime_safety_failures: list[str] = []
    if not parameter_complete:
        runtime_safety_failures.append("bonded_parameter_coverage")
    if not wall.get("accepted"):
        runtime_safety_failures.append("wall_clearance")
    if not counterions["accepted"]:
        runtime_safety_failures.append("counterion_composition")
    if not connectivity.get("accepted"):
        runtime_safety_failures.append("covalent_network_connectivity")
    if not box["accepted"]:
        runtime_safety_failures.append("fixed_z_box")
    return {
        "accepted": accepted,
        "runtime_safe": runtime_safe,
        "runtime_safety_failures": runtime_safety_failures,
        "parameter_complete": parameter_complete,
        "geometry": geometry,
        "wall": wall,
        "counterions": counterions,
        "connectivity": connectivity,
        "box": box,
    }


def _pre_em_runtime_safe(validation: dict[str, Any]) -> bool:
    """Read the recovery safety gate, including pre-v3 in-memory validators."""

    if "runtime_safe" in validation:
        return bool(validation["runtime_safe"])
    geometry = validation.get("geometry", {})
    parameter_complete = bool(
        int(geometry.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(geometry.get("angle", {}).get("missing_params", -1)) == 0
    )
    return bool(
        parameter_complete
        and validation.get("wall", {}).get("accepted")
        and validation.get("counterions", {}).get("accepted")
        and validation.get("connectivity", {}).get("accepted")
        and validation.get("box", {}).get("accepted")
    )


def _push_piercing_bonds_outward(
    workdir: Path,
    gro_name: str,
    prefix: str,
    jobs: int,
) -> tuple[str, dict[str, Any]]:
    out_gro = f"{prefix}_pushbond.gro"
    summary_json = f"{prefix}_pushbond.json"
    command = [
        sys.executable,
        str(REFERENCE_CLEANUP_DIR / "experimental_push_piercing_bonds_outward.py"),
        "--workdir",
        ".",
        "--gro",
        gro_name,
        "--top",
        "topol.top",
        "--out",
        out_gro,
        "--summary",
        summary_json,
        "--auto-rings",
        "--bond-scope",
        "all",
        "--long-bond-a",
        "2.0",
        "--min-segment-t",
        "0.15",
        "--max-segment-t",
        "0.85",
        "--edge-tol-a",
        "0.03",
        "--jobs",
        str(jobs),
        "--rounds",
        "8",
        "--max-events",
        "50",
        "--edge-clearance-a",
        "4.0",
        "--max-step-a",
        "4.0",
        "--neighbor-depth",
        "5",
        "--decay",
        "0.75",
        "--rigid-resnames",
        "XLK",
    ]
    rc = _run_logged(command, workdir, workdir / f"{prefix}_pushbond.stdout")
    summary = (
        _read_json(workdir / summary_json)
        if (workdir / summary_json).is_file()
        else {"missing_summary": summary_json}
    )
    summary.update(
        {
            "command": command,
            "returncode": rc,
            "out_gro": out_gro,
        }
    )
    return out_gro, summary


def _run_force_fallback(
    workdir: Path,
    start_gro: str,
    prefix: str,
    *,
    gmx_executable: str,
    jobs: int,
    ntomp: int,
    request_gpu: bool,
    lammps_command: str | None,
    mpiexec_command: str,
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    lammps_ranks: int = 8,
) -> dict[str, Any]:
    """Recover cases where geometry is clean but true-force EM remains too high."""
    steps: list[dict[str, Any]] = []
    steep_gro, steep_em = _run_steep(
        workdir,
        start_gro,
        f"{prefix}_steep_fallback1",
        gmx_executable,
        ntomp,
        request_gpu,
        mdp_text=(
            _fixed_z_em_mdp(integrator="steep")
            if target_box_height_nm is not None
            else None
        ),
    )
    steep_qc = _qc(workdir, steep_gro, f"{prefix}_steep_fallback1_qc", jobs) if (workdir / steep_gro).is_file() else None
    steps.append(
        {
            "kind": "steep_fallback",
            "input_gro": start_gro,
            "output_gro": steep_gro,
            "em": steep_em,
            "qc": steep_qc,
            "accepted": _em_force_ok(steep_em) and _core_geometry_accepted(steep_qc),
        }
    )
    if steps[-1]["accepted"]:
        return {
            "accepted": True,
            "final_em_gro": steep_gro,
            "final_em": steep_em,
            "final_qc": steep_qc,
            "steps": steps,
        }
    if steep_qc is None:
        return {"accepted": False, "steps": steps}

    detect = steep_qc.get("detect", {})
    if int(detect.get("piercing_count", 0)) <= 0:
        return {"accepted": False, "steps": steps}

    push_gro, push_summary = _push_piercing_bonds_outward(
        workdir,
        steep_gro,
        f"{prefix}_steep_fallback2",
        jobs,
    )
    push_qc = _qc(workdir, push_gro, f"{prefix}_steep_fallback2_pushbond_qc", jobs)
    steps.append(
        {
            "kind": "push_piercing_bond_fragment",
            "input_gro": steep_gro,
            "output_gro": push_gro,
            "summary": push_summary,
            "qc": push_qc,
            "accepted": _core_geometry_accepted(push_qc),
        }
    )

    soft_gro, reference_soft_qc, repair = _repair_to_pre_em_clean(
        workdir,
        push_gro,
        push_qc,
        f"{prefix}_steep_fallback3",
        jobs,
        ntomp,
        lammps_command,
        mpiexec_command,
        pbc_dimensions,
        target_box_height_nm,
        lammps_ranks=lammps_ranks,
    )
    soft_qc = (
        _qc(workdir, soft_gro, f"{prefix}_steep_fallback3_full_qc", jobs)
        if (workdir / soft_gro).is_file()
        else None
    )
    steps.append(
        {
            "kind": "soft_repair_after_pushbond",
            "input_gro": push_gro,
            "output_gro": soft_gro,
            "reference_qc": reference_soft_qc,
            "qc": soft_qc,
            "repair_attempts": repair,
            "accepted": _core_geometry_accepted(soft_qc),
        }
    )
    if not _core_geometry_accepted(soft_qc):
        return {"accepted": False, "steps": steps}

    final_steep_gro, final_steep_em = _run_steep(
        workdir,
        soft_gro,
        f"{prefix}_steep_fallback4",
        gmx_executable,
        ntomp,
        request_gpu,
        mdp_text=(
            _fixed_z_em_mdp(integrator="steep")
            if target_box_height_nm is not None
            else None
        ),
    )
    final_steep_qc = (
        _qc(workdir, final_steep_gro, f"{prefix}_steep_fallback4_qc", jobs)
        if (workdir / final_steep_gro).is_file()
        else None
    )
    accepted = _em_force_ok(final_steep_em) and _core_geometry_accepted(final_steep_qc)
    steps.append(
        {
            "kind": "final_steep_after_soft_repair",
            "input_gro": soft_gro,
            "output_gro": final_steep_gro,
            "em": final_steep_em,
            "qc": final_steep_qc,
            "accepted": accepted,
        }
    )
    return {
        "accepted": accepted,
        "final_em_gro": final_steep_gro,
        "final_em": final_steep_em,
        "final_qc": final_steep_qc,
        "steps": steps,
    }


def _run_residual_geometry_fallback(
    workdir: Path,
    start_gro: str,
    start_qc: dict[str, Any],
    prefix: str,
    *,
    gmx_executable: str,
    jobs: int,
    ntomp: int,
    request_gpu: bool,
    lammps_command: str | None,
    mpiexec_command: str,
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    lammps_ranks: int = 8,
) -> dict[str, Any]:
    """Final fallback for a small persistent piercing/bond cluster after EM."""
    steps: list[dict[str, Any]] = [
        {
            "kind": "residual_start",
            "input_gro": start_gro,
            "qc": start_qc,
            "accepted": _core_geometry_accepted(start_qc),
        }
    ]
    push_gro, push_summary = _push_piercing_bonds_outward(
        workdir,
        start_gro,
        f"{prefix}_residual_fallback1",
        jobs,
    )
    push_qc = _qc(workdir, push_gro, f"{prefix}_residual_fallback1_pushbond_qc", jobs)
    steps.append(
        {
            "kind": "strong_push_piercing_bond_fragment",
            "input_gro": start_gro,
            "output_gro": push_gro,
            "summary": push_summary,
            "qc": push_qc,
            "accepted": _core_geometry_accepted(push_qc),
        }
    )
    soft_gro, reference_soft_qc, repair = _repair_to_pre_em_clean(
        workdir,
        push_gro,
        push_qc,
        f"{prefix}_residual_fallback2",
        jobs,
        ntomp,
        lammps_command,
        mpiexec_command,
        pbc_dimensions,
        target_box_height_nm,
        lammps_ranks=lammps_ranks,
    )
    soft_qc = (
        _qc(workdir, soft_gro, f"{prefix}_residual_fallback2_full_qc", jobs)
        if (workdir / soft_gro).is_file()
        else None
    )
    steps.append(
        {
            "kind": "soft_repair_after_strong_pushbond",
            "input_gro": push_gro,
            "output_gro": soft_gro,
            "reference_qc": reference_soft_qc,
            "qc": soft_qc,
            "repair_attempts": repair,
            "accepted": _core_geometry_accepted(soft_qc),
        }
    )
    if not _core_geometry_accepted(soft_qc):
        return {"accepted": False, "steps": steps}

    final_steep_gro, final_steep_em = _run_steep(
        workdir,
        soft_gro,
        f"{prefix}_residual_fallback3",
        gmx_executable,
        ntomp,
        request_gpu,
        mdp_text=(
            _fixed_z_em_mdp(integrator="steep")
            if target_box_height_nm is not None
            else None
        ),
    )
    final_steep_qc = (
        _qc(workdir, final_steep_gro, f"{prefix}_residual_fallback3_qc", jobs)
        if (workdir / final_steep_gro).is_file()
        else None
    )
    accepted = _em_force_ok(final_steep_em) and _core_geometry_accepted(final_steep_qc)
    steps.append(
        {
            "kind": "final_steep_after_residual_soft_repair",
            "input_gro": soft_gro,
            "output_gro": final_steep_gro,
            "em": final_steep_em,
            "qc": final_steep_qc,
            "accepted": accepted,
        }
    )
    return {
        "accepted": accepted,
        "final_em_gro": final_steep_gro,
        "final_em": final_steep_em,
        "final_qc": final_steep_qc,
        "steps": steps,
    }


def run_copolymer_cleanup(
    package_dir: Path,
    *,
    gmx_executable: str = "gmx",
    jobs: int = 32,
    ntomp: int = 8,
    request_gpu: bool = True,
    lammps_command: str | None = None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    lammps_gpu_architecture: str | None = None,
    lammps_ranks: int = 8,
    lammps_gpu_ranks: int = 1,
    lammps_kokkos_threads: int = 1,
    max_em_attempts: int = 5,
    profile: str = "post_crosslink_product",
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    resume_stage_actions: dict[str, str] | None = None,
    expected_counterion_count: int | None = None,
    expected_counterion_species: str = "CL",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    packing = json.loads((package_dir / "packing_audit.json").read_text(encoding="utf-8"))
    workdir = Path(packing["target_dir"])
    topology_audit = _read_json(package_dir / "copolymer_topology_audit.json")
    if not topology_audit.get("success"):
        raise ValueError("Minimal/full pdb2gmx and runtime topology gates have not passed")
    if pbc_dimensions == "xyz" and target_box_height_nm is not None:
        raise ValueError("A fixed nonperiodic z height is not valid for periodic xyz cleanup")
    if max_em_attempts < 1:
        raise ValueError("max_em_attempts must be at least 1")

    post_crosslink_local_first = (
        pbc_dimensions == "xy" and profile == "post_crosslink_product"
    )
    effective_max_em_attempts = (
        min(max_em_attempts, POST_CROSSLINK_LOCAL_EM_ATTEMPT_LIMIT)
        if post_crosslink_local_first
        else max_em_attempts
    )

    geometry_root = package_dir / "geometry_repair"
    planned_post_lammps_action = (resume_stage_actions or {}).get(
        "post_crosslink_lammps_cleanup"
    )
    audit_counterion_count = _expected_counterion_count(package_dir, profile)
    expected_counterion_species = expected_counterion_species.strip().upper()
    audit_counterion_species = _expected_counterion_species(package_dir, profile)
    if (
        expected_counterion_count is not None
        and audit_counterion_count is not None
        and int(audit_counterion_count) != int(expected_counterion_count)
    ):
        raise RuntimeError(
            "counterion_target_contract_mismatch: insertion audit records "
            f"{audit_counterion_count}, target requires {expected_counterion_count}"
        )
    if (
        profile == "post_crosslink_product"
        and audit_counterion_species is not None
        and audit_counterion_species != expected_counterion_species
    ):
        raise RuntimeError(
            "counterion_target_contract_mismatch: insertion audit records "
            f"{audit_counterion_species}, target requires "
            f"{expected_counterion_species}"
        )
    effective_counterion_count = (
        int(expected_counterion_count)
        if expected_counterion_count is not None
        else audit_counterion_count
    )
    current_checkpoint_context = {
        "pbc_dimensions": pbc_dimensions,
        "target_box_height_nm": target_box_height_nm,
        "wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION if pbc_dimensions == "xy" else None
        ),
        "counterion_count": effective_counterion_count,
        "counterion_species": expected_counterion_species,
        "counterion_source_gro_sha256": _sha256(workdir / "conf.gro"),
        "topology_lammps_semantic_sha256": _lammps_topology_semantic_sha256(
            workdir / "topol.top"
        ),
        "topology_bond_graph_sha256": (
            gromacs_bond_graph_identity(workdir / "topol.top") or {}
        ).get("bond_graph_sha256"),
    }
    all_completed_checkpoints = completed_geometry_checkpoints(geometry_root)
    completed_checkpoints = [
        row
        for row in all_completed_checkpoints
        if row.get("physical_context") == current_checkpoint_context
    ]
    checkpoint_target_assessments = [
        {
            "checkpoint": row,
            "assessment": assess_geometry_checkpoint_target(
                row,
                pbc_dimensions=pbc_dimensions,
                target_box_height_nm=target_box_height_nm,
                wall_model_version=(
                    DRY2D_LAMMPS_WALL_MODEL_VERSION
                    if pbc_dimensions == "xy"
                    else None
                ),
                counterion_count=current_checkpoint_context["counterion_count"],
                counterion_species=expected_counterion_species,
            ),
        }
        for row in all_completed_checkpoints
    ]
    if (
        not completed_checkpoints
        and planned_post_lammps_action == "validate_downstream_checkpoint"
    ):
        completed_checkpoints = [
            row["checkpoint"]
            for row in checkpoint_target_assessments
            if row["assessment"]["accepted"]
        ]
    previous_checkpoint_id = (
        str(completed_checkpoints[-1]["checkpoint_id"])
        if completed_checkpoints
        else None
    )
    existing_iteration_indices = [
        int(path.name.rsplit("_", 1)[1])
        for path in geometry_root.glob("iteration_[0-9][0-9][0-9]")
        if path.is_dir()
    ]
    next_checkpoint_iteration = (
        max(existing_iteration_indices) + 1 if existing_iteration_indices else 0
    )
    prior_cleanup_path = package_dir / "cleanup_loop_audit.json"
    prior_cleanup = _read_json(prior_cleanup_path) if prior_cleanup_path.is_file() else {}
    prior_pre_em_name = str(prior_cleanup.get("pre_em_gro") or "")
    prior_pre_em_path = (
        (workdir / prior_pre_em_name).resolve() if prior_pre_em_name else None
    )
    prior_references = {
        str(prior_cleanup.get("pre_em_qc", {}).get("gro") or ""),
        *{
            str(row.get("input_gro") or "")
            for row in prior_cleanup.get("em_attempts", [])
            if isinstance(row, dict)
        },
    }
    legacy_candidate_evidence_unbound = bool(
        prior_pre_em_path is not None
        and prior_pre_em_path.is_relative_to(workdir.resolve())
        and prior_pre_em_path.is_file()
        and any(
            value == prior_pre_em_name or Path(value).name == prior_pre_em_name
            for value in prior_references
            if value
        )
        and (
            prior_cleanup.get("pre_em_qc", {}).get("accepted_geometry") is True
            or _core_geometry_accepted(prior_cleanup.get("pre_em_qc"))
        )
    )
    legacy_candidate_identity = assess_legacy_geometry_candidate_identity(
        workdir,
        prior_cleanup,
        workdir / "topol.top",
    )
    legacy_candidate_evidence = bool(
        legacy_candidate_evidence_unbound
        and legacy_candidate_identity["accepted"]
    )
    resume_candidate_name: str | None = None
    resume_candidate_source = None
    if completed_checkpoints:
        selected_checkpoint = completed_checkpoints[-1]
        checkpoint_output = Path(str(selected_checkpoint["output_gro"]))
        checkpoint_topology = Path(str(selected_checkpoint["topology"]))
        shutil.copy2(checkpoint_output, workdir / "resumed_geometry_checkpoint.gro")
        materialize_topology_bundle(
            checkpoint_topology,
            workdir / "topol.top",
            audit_path=package_dir
            / "geometry_checkpoint_resume_topology_audit.json",
            stage="geometry_checkpoint_resume_topology",
        )
        current_checkpoint_context = dict(selected_checkpoint["physical_context"])
        resume_candidate_name = "resumed_geometry_checkpoint.gro"
        resume_candidate_source = "transactional_geometry_checkpoint"
    elif legacy_candidate_evidence:
        resume_candidate_name = prior_pre_em_name
        resume_candidate_source = "legacy_cleanup_loop_candidate"

    if pbc_dimensions == "xyz":
        if planned_post_lammps_action == "validate_downstream_checkpoint":
            raise RuntimeError(
                "accepted_resume_plan_runtime_mismatch: a slab-only downstream "
                "LAMMPS supersession action was requested for periodic bulk cleanup"
            )
        formal_start_gro = "conf.gro"
        formal_make_dry = {
            "created_at": utc_timestamp(),
            "phase": "formal_make_dry_precleanup",
            "success": True,
            "executed": False,
            "skipped": True,
            "reason": (
                "Periodic 3D bulk cleanup has no z walls or slab-only xy-NPT "
                "precleanup; it starts from the fully periodic topology source."
            ),
        }
    elif planned_post_lammps_action == "validate_downstream_checkpoint":
        if resume_candidate_name is None:
            raise RuntimeError(
                "accepted_resume_plan_runtime_mismatch: post-crosslink LAMMPS "
                "was superseded by downstream validation but the referenced "
                "candidate cannot be proven at execution time"
            )
        supersession_assessment = (
            {
                "accepted": True,
                "checks": {
                    "source_topology_lammps_semantics": True,
                    "completed_lammps_bond_graph_identity": True,
                },
                "reason": (
                    "transactional_local_first_geometry_checkpoint_owns_its_"
                    "coordinate_topology_pair"
                ),
                "checkpoint": completed_checkpoints[-1],
            }
            if resume_candidate_source == "transactional_geometry_checkpoint"
            else evaluate_lammps_cleanup_resume(
                package_dir,
                source_gro=workdir / "conf.gro",
                source_topology=workdir / "topol.top",
                run_steps=MAKE_DRY_RUN_STEPS,
                target_box_height_nm=target_box_height_nm,
            )
        )
        supersession_checks = supersession_assessment.get("checks", {})
        if not (
            supersession_checks.get("source_topology_lammps_semantics")
            and supersession_checks.get("completed_lammps_bond_graph_identity")
        ):
            raise RuntimeError(
                "topology_coordinate_mapping_unproven: the downstream geometry "
                "candidate belongs to a different or unaudited atom-index bond "
                "graph; refusing to run fresh QC or geometry repair against the "
                "current topology"
            )
        formal_start_gro = resume_candidate_name
        formal_make_dry = {
            "created_at": utc_timestamp(),
            "phase": "formal_make_dry_precleanup",
            "success": True,
            "executed": False,
            "skipped": True,
            "reused_existing_output": False,
            "reason": "superseded_by_trusted_downstream_candidate_full_qc",
            "resume_action_consumed": planned_post_lammps_action,
            "downstream_candidate_source": resume_candidate_source,
            "downstream_candidate_gro": str(workdir / resume_candidate_name),
            "downstream_candidate_gro_sha256": _sha256(
                workdir / resume_candidate_name
            ),
            "downstream_checkpoint": (
                completed_checkpoints[-1]
                if resume_candidate_source == "transactional_geometry_checkpoint"
                else None
            ),
            "checkpoint_target_assessments": checkpoint_target_assessments,
            "source_cleanup_loop_audit": str(prior_cleanup_path),
            "topology_coordinate_mapping_assessment": supersession_assessment,
            "legacy_candidate_identity": legacy_candidate_identity,
        }
    elif profile == "post_crosslink_product":
        if planned_post_lammps_action not in {None, "rerun", "skip", "reuse"}:
            raise RuntimeError(
                "accepted_resume_plan_runtime_mismatch: unsupported post-crosslink "
                f"local-first action {planned_post_lammps_action!r}"
            )
        formal_start_gro = "conf.gro"
        formal_make_dry = {
            "created_at": utc_timestamp(),
            "phase": "formal_make_dry_precleanup",
            "success": True,
            "executed": False,
            "skipped": True,
            "reused_existing_output": False,
            "reason": "post_crosslink_local_repair_precedes_soft_npt",
            "cleanup_order_policy_version": (
                POST_CROSSLINK_CLEANUP_ORDER_VERSION
            ),
            "superseded_legacy_precleanup_audit": str(
                package_dir / "make_dry_precleanup_audit.json"
            ),
            "resume_action_consumed": planned_post_lammps_action,
        }
        # A legacy candidate is still considered below and must pass current
        # full validation.  The old make-dry terminal by itself is not used as
        # the starting point for the local-first policy.
    else:
        formal_start_gro, formal_make_dry = _run_formal_make_dry_precleanup(
            package_dir,
            workdir,
            system=str(topology_audit.get("system") or "CrossParGen"),
            lammps_command=lammps_command,
            lammps_cpu_command=lammps_cpu_command,
            mpiexec_command=mpiexec_command,
            lammps_acceleration=lammps_acceleration,
            lammps_gpu_id=lammps_gpu_id,
            lammps_gpu_architecture=lammps_gpu_architecture,
            lammps_gpu_ranks=lammps_gpu_ranks,
            lammps_kokkos_threads=lammps_kokkos_threads,
            target_box_height_nm=target_box_height_nm,
            ranks=lammps_ranks,
            required_resume_action=planned_post_lammps_action,
        )
        if (
            resume_candidate_source == "legacy_cleanup_loop_candidate"
            and not formal_make_dry.get("reused_existing_output")
        ):
            resume_candidate_name = None
            resume_candidate_source = None
    initial_qc = _qc(workdir, formal_start_gro, "cleanup_initial", jobs)
    pre_em_gro = formal_start_gro
    pre_em_qc = initial_qc
    repair_attempts: list[dict[str, Any]] = []
    pre_em_resume: dict[str, Any] = {
        "reused": False,
        "reason": "formal_start_geometry_already_clean",
    }

    candidate_validation: dict[str, Any] | None = None
    if resume_candidate_name is not None:
        candidate_validation = _fresh_pre_em_validation(
            package_dir,
            workdir,
            resume_candidate_name,
            jobs=jobs,
            pbc_dimensions=pbc_dimensions,
            target_box_height_nm=target_box_height_nm,
            profile=profile,
            expected_counterion_count=effective_counterion_count,
            expected_counterion_species=expected_counterion_species,
        )
        pre_em_gro = resume_candidate_name
        pre_em_qc = candidate_validation["geometry"]
        pre_em_resume = {
            "reused": bool(candidate_validation["accepted"]),
            "source": resume_candidate_source,
            "source_audit": str(prior_cleanup_path),
            "source_gro": str(workdir / resume_candidate_name),
            "source_gro_sha256": _sha256(workdir / resume_candidate_name),
            "fresh_validation": candidate_validation,
            "reason": (
                "legacy_or_transactional_candidate_passed_current_full_qc"
                if candidate_validation["accepted"]
                else "candidate_failed_current_full_qc_continue_from_candidate"
            ),
        }
    planned_pre_em_action = (resume_stage_actions or {}).get(
        "pre_em_geometry_repair"
    )
    if planned_pre_em_action in {
        "reuse",
        "migrate_then_reuse",
        "run_fresh_pre_em_qc",
        "resume_next_iteration",
    } and resume_candidate_name is None:
        raise RuntimeError(
            "accepted_resume_plan_runtime_mismatch: planned pre-EM candidate or "
            "checkpoint cannot be proven at execution time"
        )

    repair_input = pre_em_gro
    repair_input_qc = pre_em_qc
    needs_repair = bool(
        (candidate_validation is not None and not candidate_validation.get("accepted"))
        or (
            candidate_validation is None
            and not _core_geometry_accepted(repair_input_qc)
        )
    )
    if needs_repair:
        initial_repair_input = repair_input
        if post_crosslink_local_first:
            box_relax_input = repair_input
            (
                repair_input,
                repair_input_qc,
                box_relax_attempts,
            ) = _repair_to_pre_em_clean(
                workdir,
                box_relax_input,
                repair_input_qc,
                f"cleanup_repair_iteration_{next_checkpoint_iteration:03d}_xy_box_relax",
                jobs,
                ntomp,
                lammps_command,
                mpiexec_command,
                pbc_dimensions,
                target_box_height_nm,
                lammps_profile="xy_min",
                lammps_run_steps=0,
                lammps_ranks=lammps_ranks,
                max_rounds=1,
                parallel_dry2d_lammps=True,
            )
            repair_attempts.append(
                {
                    "kind": "dry2d_one_time_xy_box_relax_preconditioner",
                    "input_gro": box_relax_input,
                    "output_gro": repair_input,
                    "qc": repair_input_qc,
                    "attempts": box_relax_attempts,
                    "maximum_rounds": 1,
                    "fixed_z": True,
                }
            )
        if not _core_geometry_accepted(repair_input_qc):
            pre_em_gro, pre_em_qc, fixed_box_attempts = _repair_to_pre_em_clean(
                workdir,
                repair_input,
                repair_input_qc,
                f"cleanup_repair_iteration_{next_checkpoint_iteration:03d}",
                jobs,
                ntomp,
                lammps_command,
                mpiexec_command,
                pbc_dimensions,
                target_box_height_nm,
                lammps_ranks=lammps_ranks,
                max_rounds=(2 if post_crosslink_local_first else 8),
                parallel_dry2d_lammps=post_crosslink_local_first,
            )
            repair_attempts.extend(fixed_box_attempts)
        else:
            pre_em_gro = repair_input
            pre_em_qc = repair_input_qc
        pre_em_resume["repair_started_from"] = initial_repair_input
    if pbc_dimensions == "xyz":
        box_restore_audit = {
            "changed": False,
            "skipped": True,
            "reason": "No slab z-floor restoration in periodic 3D bulk mode.",
        }
    else:
        pre_em_gro, box_restore_audit = _restore_box_floor(
            workdir,
            pre_em_gro,
            "conf.gro",
            "cleanup_pre_em",
            fixed_z_nm=target_box_height_nm,
        )

    full_pre_em_validation = _fresh_pre_em_validation(
        package_dir,
        workdir,
        pre_em_gro,
        jobs=jobs,
        pbc_dimensions=pbc_dimensions,
        target_box_height_nm=target_box_height_nm,
        profile=profile,
        expected_counterion_count=effective_counterion_count,
        expected_counterion_species=expected_counterion_species,
    )
    pre_em_qc = full_pre_em_validation["geometry"]
    physical_context = current_checkpoint_context
    if (
        resume_candidate_source == "transactional_geometry_checkpoint"
        and full_pre_em_validation["accepted"]
        and completed_checkpoints
        and not repair_attempts
    ):
        checkpoint = completed_checkpoints[-1]
    else:
        checkpoint = write_geometry_checkpoint(
            geometry_root,
            iteration=next_checkpoint_iteration,
            input_gro=workdir / repair_input,
            output_gro=workdir / pre_em_gro,
            topology=workdir / "topol.top",
            qc=full_pre_em_validation,
            accepted=bool(full_pre_em_validation["accepted"]),
            kind=(
                "legacy_pre_em_candidate_revalidation"
                if resume_candidate_source == "legacy_cleanup_loop_candidate"
                and not repair_attempts
                else "geometry_repair_round"
            ),
            physical_context=physical_context,
            runtime_resources={
                "lammps_ranks": lammps_ranks,
                "lammps_gpu_id": lammps_gpu_id,
                "lammps_acceleration": lammps_acceleration,
                "gromacs_ntomp": ntomp,
            },
            previous_checkpoint_id=previous_checkpoint_id,
        )
        previous_checkpoint_id = str(checkpoint["checkpoint_id"])
        next_checkpoint_iteration += 1
    pre_em_audit = {
        "created_at": utc_timestamp(),
        "accepted": bool(full_pre_em_validation["accepted"]),
        "runtime_safe": _pre_em_runtime_safe(full_pre_em_validation),
        "runtime_safety_failures": full_pre_em_validation.get(
            "runtime_safety_failures", []
        ),
        "status": (
            "migrated_valid"
            if resume_candidate_source == "legacy_cleanup_loop_candidate"
            and full_pre_em_validation["accepted"]
            else "valid"
            if full_pre_em_validation["accepted"]
            else "runtime_safe_pending_original_forcefield_em"
            if _pre_em_runtime_safe(full_pre_em_validation)
            else "stale"
        ),
        "source": resume_candidate_source or "current_cleanup_execution",
        "source_cleanup_loop_audit": str(prior_cleanup_path),
        "source_gro": str(workdir / pre_em_gro),
        "source_gro_sha256": _sha256(workdir / pre_em_gro),
        "topology": str(workdir / "topol.top"),
        "topology_semantic_sha256": physical_context[
            "topology_lammps_semantic_sha256"
        ],
        "fresh_validation": full_pre_em_validation,
        "counterion_provenance": _counterion_provenance(
            package_dir,
            profile,
            expected_counterion_count=effective_counterion_count,
            checkpoint=(
                checkpoint
                if resume_candidate_source == "transactional_geometry_checkpoint"
                else None
            ),
        ),
        "target_box_height_nm": target_box_height_nm,
        "checkpoint": checkpoint,
    }
    write_json(package_dir / "pre_em_geometry_repair_audit.json", pre_em_audit)
    if not _pre_em_runtime_safe(full_pre_em_validation):
        raise RuntimeError(
            "pre_em_geometry_repair_failed_runtime_safety: inspect "
            f"{package_dir / 'pre_em_geometry_repair_audit.json'}"
        )

    em_attempts: list[dict[str, Any]] = []
    segmented_soft_npt_recovery: dict[str, Any] | None = None
    current_gro = pre_em_gro
    final_qc: dict[str, Any] | None = None
    final_em: dict[str, Any] = {}
    final_em_gro = ""
    for attempt in range(1, effective_max_em_attempts + 1):
        prefix = "final_lbfgs" if attempt == 1 else f"final_lbfgs_retry{attempt - 1}"
        final_em_gro, final_em = _run_lbfgs(
            workdir,
            current_gro,
            prefix,
            gmx_executable,
            ntomp,
            request_gpu,
            mdp_text=(
                _fixed_z_em_mdp(integrator="l-bfgs")
                if target_box_height_nm is not None
                else None
            ),
        )
        if (workdir / final_em_gro).is_file():
            final_qc = _qc(workdir, final_em_gro, f"{prefix}_qc", jobs)
        accepted_attempt = _em_force_ok(final_em) and _core_geometry_accepted(final_qc)
        steep_fallback: dict[str, Any] | None = None
        if not accepted_attempt and (
            final_qc is None or int(final_em.get("mdrun_returncode") or 0) != 0
        ):
            steep_gro, steep_em = _run_steep(
                workdir,
                current_gro,
                f"{prefix}_steep_fallback",
                gmx_executable,
                ntomp,
                request_gpu,
                mdp_text=(
                    _fixed_z_em_mdp(integrator="steep")
                    if target_box_height_nm is not None
                    else None
                ),
            )
            steep_qc = (
                _qc(workdir, steep_gro, f"{prefix}_steep_fallback_qc", jobs)
                if (workdir / steep_gro).is_file()
                else None
            )
            steep_fallback = {
                "trigger": "lbfgs_mdrun_failed_or_no_final_qc",
                "input_gro": current_gro,
                "output_gro": steep_gro,
                "em": steep_em,
                "qc": steep_qc,
                "accepted": _em_force_ok(steep_em)
                and _core_geometry_accepted(steep_qc),
            }
            if steep_fallback["accepted"]:
                final_em_gro = steep_gro
                final_em = steep_em
                final_qc = steep_qc
                accepted_attempt = True
        force_fallback: dict[str, Any] | None = None
        if (
            not accepted_attempt
            and final_qc is not None
            and _core_geometry_accepted(final_qc)
            and not post_crosslink_local_first
        ):
            force_fallback = _run_force_fallback(
                workdir,
                final_em_gro,
                prefix,
                gmx_executable=gmx_executable,
                jobs=jobs,
                ntomp=ntomp,
                request_gpu=request_gpu,
                lammps_command=lammps_command,
                mpiexec_command=mpiexec_command,
                pbc_dimensions=pbc_dimensions,
                target_box_height_nm=target_box_height_nm,
                lammps_ranks=lammps_ranks,
            )
            if force_fallback.get("accepted"):
                final_em_gro = force_fallback["final_em_gro"]
                final_em = force_fallback["final_em"]
                final_qc = force_fallback["final_qc"]
                accepted_attempt = True
        residual_fallback: dict[str, Any] | None = None
        if (
            not accepted_attempt
            and final_qc is not None
            and attempt >= effective_max_em_attempts
            and not post_crosslink_local_first
        ):
            residual = _geometry_acceptance(final_qc)
            piercing_count = int(residual.get("piercing_count") or 0)
            bond_fail_count = int(residual.get("bond_fail_count") or 0)
            angle_fail_count = int(residual.get("angle_fail_count") or 0)
            if (
                0 < piercing_count <= 20
                and bond_fail_count <= 80
                and angle_fail_count <= 20
            ):
                residual_fallback = _run_residual_geometry_fallback(
                    workdir,
                    final_em_gro,
                    final_qc,
                    prefix,
                    gmx_executable=gmx_executable,
                    jobs=jobs,
                    ntomp=ntomp,
                    request_gpu=request_gpu,
                    lammps_command=lammps_command,
                    mpiexec_command=mpiexec_command,
                    pbc_dimensions=pbc_dimensions,
                    target_box_height_nm=target_box_height_nm,
                    lammps_ranks=lammps_ranks,
                )
                if residual_fallback.get("accepted"):
                    final_em_gro = residual_fallback["final_em_gro"]
                    final_em = residual_fallback["final_em"]
                    final_qc = residual_fallback["final_qc"]
                    accepted_attempt = True
        em_attempts.append(
            {
                "attempt": attempt,
                "input_gro": current_gro,
                "output_gro": final_em_gro,
                "em": final_em,
                "qc": final_qc,
                "steep_fallback": steep_fallback,
                "force_fallback": force_fallback,
                "residual_geometry_fallback": residual_fallback,
                "accepted": accepted_attempt,
            }
        )
        if accepted_attempt or final_qc is None:
            break
        repair_after_em = bool(
            attempt < effective_max_em_attempts or post_crosslink_local_first
        )
        if not repair_after_em:
            break
        current_gro, _repaired_qc, recovery = _repair_to_pre_em_clean(
            workdir,
            final_em_gro,
            final_qc,
            f"cleanup_em_retry{attempt}",
            jobs,
            ntomp,
            lammps_command,
            mpiexec_command,
            pbc_dimensions,
            target_box_height_nm,
            lammps_ranks=lammps_ranks,
            max_rounds=(2 if post_crosslink_local_first else 8),
            parallel_dry2d_lammps=post_crosslink_local_first,
        )
        if pbc_dimensions == "xyz" and attempt == 1:
            current_gro, _bulk_npt_qc, bulk_npt = (
                _run_bulk3d_soft_npt_after_clean(
                    workdir,
                    current_gro,
                    "cleanup_after_first_lbfgs_bulk_soft_npt",
                    jobs,
                    ntomp,
                    lammps_command=lammps_command,
                    mpiexec_command=mpiexec_command,
                    lammps_np=lammps_ranks,
                    run_steps=100000,
                )
            )
            recovery.append({"bulk3d_collective_stress_recovery": bulk_npt})
        if pbc_dimensions == "xyz":
            recovery_box_audit = {
                "changed": False,
                "skipped": True,
                "reason": "No slab z-floor restoration in periodic 3D bulk mode.",
            }
        else:
            current_gro, recovery_box_audit = _restore_box_floor(
                workdir,
                current_gro,
                "conf.gro",
                f"cleanup_em_retry{attempt}",
                fixed_z_nm=target_box_height_nm,
            )
        recovery.append({"box_restore": recovery_box_audit})
        retry_validation = _fresh_pre_em_validation(
            package_dir,
            workdir,
            current_gro,
            jobs=jobs,
            pbc_dimensions=pbc_dimensions,
            target_box_height_nm=target_box_height_nm,
            profile=profile,
            expected_counterion_count=effective_counterion_count,
            expected_counterion_species=expected_counterion_species,
        )
        retry_checkpoint = write_geometry_checkpoint(
            geometry_root,
            iteration=next_checkpoint_iteration,
            input_gro=workdir / final_em_gro,
            output_gro=workdir / current_gro,
            topology=workdir / "topol.top",
            qc=retry_validation,
            accepted=bool(retry_validation["accepted"]),
            kind="post_gromacs_geometry_repair_round",
            physical_context=physical_context,
            runtime_resources={
                "lammps_ranks": lammps_ranks,
                "lammps_gpu_id": lammps_gpu_id,
                "lammps_acceleration": lammps_acceleration,
                "gromacs_ntomp": ntomp,
            },
            previous_checkpoint_id=previous_checkpoint_id,
        )
        previous_checkpoint_id = str(retry_checkpoint["checkpoint_id"])
        next_checkpoint_iteration += 1
        recovery.append({"geometry_repair_checkpoint": retry_checkpoint})
        repair_attempts.extend(recovery)
        if not _pre_em_runtime_safe(retry_validation):
            raise RuntimeError(
                "post_gromacs_geometry_repair_failed_runtime_safety: inspect "
                f"checkpoint {retry_checkpoint['checkpoint_id']} under {geometry_root}"
            )
        if attempt >= effective_max_em_attempts:
            break

    if (
        not (_em_force_ok(final_em) and _core_geometry_accepted(final_qc))
        and final_qc is not None
        and pbc_dimensions == "xy"
        and profile == "post_crosslink_product"
        and effective_counterion_count is not None
    ):
        # Imported only at the post-crosslink fallback boundary.  The recovery
        # implementation stages topology workspaces through cleanup_engine,
        # which itself imports this production cleanup entry point.
        from .dry2d_soft_npt_recovery import (
            run_segmented_dry2d_soft_npt_recovery,
        )

        segmented_soft_npt_recovery = run_segmented_dry2d_soft_npt_recovery(
            source_gro=workdir / current_gro,
            source_topology=workdir / "topol.top",
            recovery_root=package_dir / "segmented_soft_npt_recovery",
            gmx_executable=gmx_executable,
            jobs=jobs,
            ntomp=ntomp,
            request_gpu=request_gpu,
            lammps_command=lammps_command,
            lammps_cpu_command=lammps_cpu_command,
            mpiexec_command=mpiexec_command,
            lammps_ranks=lammps_ranks,
            expected_counterion_count=int(effective_counterion_count),
            target_box_height_nm=target_box_height_nm,
        )
        repair_attempts.append(
            {"segmented_dry2d_soft_npt_recovery": segmented_soft_npt_recovery}
        )
        if segmented_soft_npt_recovery.get("accepted"):
            recovered_path = Path(str(segmented_soft_npt_recovery["final_gro"]))
            promoted_name = "final_segmented_soft_npt_forcefield_em.gro"
            shutil.copy2(recovered_path, workdir / promoted_name)
            final_em_gro = promoted_name
            final_em = dict(segmented_soft_npt_recovery.get("final_em") or {})
            recovered_qc = dict(segmented_soft_npt_recovery.get("final_qc") or {})
            recovered_qc["recovery_source_gro"] = recovered_qc.get("gro")
            recovered_qc["gro"] = promoted_name
            final_qc = recovered_qc
            em_attempts.append(
                {
                    "attempt": "segmented_soft_npt_recovery",
                    "input_gro": current_gro,
                    "output_gro": final_em_gro,
                    "em": final_em,
                    "qc": final_qc,
                    "segmented_soft_npt_recovery": segmented_soft_npt_recovery,
                    "accepted": True,
                }
            )

    final_bond = final_qc.get("bond", {}) if final_qc else {}
    final_detect = final_qc.get("detect", {}) if final_qc else {}
    final_angle = final_qc.get("angle", {}) if final_qc else {}
    final_planarity = final_qc.get("planarity", {}) if final_qc else {}
    accepted = (
        _em_force_ok(final_em)
        and final_em.get("maximum_force") is not None
        and float(final_em["maximum_force"]) < 500.0
        and int(final_bond.get("missing_param_count", -1)) == 0
        and int(final_bond.get("fail_count", -1)) == 0
        and int(final_detect.get("piercing_count", -1)) == 0
        and int(final_angle.get("missing_params", -1)) == 0
        and int(final_angle.get("fail_count", -1)) == 0
    )
    summary = {
        "created_at": utc_timestamp(),
        "phase": f"{packing['target_label']}_latest_cleanup_loop",
        "cleanup_profile": profile,
        "pbc_dimensions": pbc_dimensions,
        "target_box_height_nm": target_box_height_nm,
        "fixed_z_box_policy_version": (
            FIXED_Z_BOX_POLICY_VERSION if target_box_height_nm is not None else None
        ),
        "lammps_wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION
            if target_box_height_nm is not None
            else None
        ),
        "lammps_wall_model": (
            dry2d_lammps_wall_model()
            if target_box_height_nm is not None
            else None
        ),
        "post_crosslink_cleanup_order_policy_version": (
            POST_CROSSLINK_CLEANUP_ORDER_VERSION
            if pbc_dimensions == "xy" and profile == "post_crosslink_product"
            else None
        ),
        "accepted": accepted,
        "algorithm": [
            (
                "fully periodic xyz cleanup without slab walls"
                if pbc_dimensions == "xyz"
                else "post-crosslink dry2d local-first cleanup with fixed z and z walls"
            ),
            "bond/angle/all-bonds-piercing hard QC plus audited local-improper deviations",
            "one bounded xy box/relax preconditioner when the initial geometry is dirty",
            "at most two fixed-box local repair and original-force-field EM attempts",
            "post-EM dry2d fallback in checkpointed 10000-step soft-NPT segments",
            "repair every rejected original-force-field EM terminal before the next segment",
            "complete hard QC after every original-force-field GROMACS EM",
            "unconstrained 3D GROMACS L-BFGS ordinary EM",
            "final bond/angle/all-bonds-piercing/force hard QC plus local-improper audit",
        ],
        "reference_50_of_50": str(
            PROJECT_ROOT
            / "xlink50_pushout_intermol_20260711"
            / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50_audit.json"
        ),
        "start_gro": "conf.gro",
        "formal_make_dry_precleanup": formal_make_dry,
        "post_make_dry_start_gro": formal_start_gro,
        "lammps_command": lammps_command or "auto",
        "mpiexec_command": mpiexec_command,
        "lammps_acceleration_requested": lammps_acceleration,
        "lammps_gpu_id": lammps_gpu_id,
        "runtime_resources": {
            "gromacs_ntmpi": 1,
            "gromacs_ntomp": ntomp,
            "lammps_ranks": lammps_ranks,
            "lammps_threads_per_rank": 1,
        },
        "requested_max_em_attempts": max_em_attempts,
        "effective_max_em_attempts": effective_max_em_attempts,
        "max_em_attempts": effective_max_em_attempts,
        "post_crosslink_local_em_attempt_limit": (
            POST_CROSSLINK_LOCAL_EM_ATTEMPT_LIMIT
            if post_crosslink_local_first
            else None
        ),
        "initial_qc": initial_qc,
        "soft_stage_executed": bool(repair_attempts),
        "soft_stage_skip_reason": (
            "initial bond/angle/piercing hard QC was clean"
            if not repair_attempts
            else None
        ),
        "repair_attempts": repair_attempts,
        "pre_em_gro": pre_em_gro,
        "pre_em_qc": pre_em_qc,
        "pre_em_resume": pre_em_resume,
        "pre_em_box_restore": box_restore_audit,
        "em_attempts": em_attempts,
        "segmented_soft_npt_recovery": segmented_soft_npt_recovery,
        "final_em_gro": final_em_gro,
        "final_em": final_em,
        "final_qc": final_qc,
        "acceptance": {
            "missing_params": final_bond.get("missing_param_count"),
            "bond_fail_count": final_bond.get("fail_count"),
            "piercing_count": final_detect.get("piercing_count"),
            "angle_missing_params": final_angle.get("missing_params"),
            "angle_warn_count": final_angle.get("warn_count"),
            "angle_fail_count": final_angle.get("fail_count"),
            "angle_max_abs_delta_deg": final_angle.get("max_abs_delta_deg"),
            "planarity_failure_count": final_planarity.get("failure_count"),
            "planarity_max_out_of_plane_A": final_planarity.get(
                "maximum_out_of_plane_distance_A"
            ),
            "Fmax": final_em.get("maximum_force"),
            "Fmax_limit": 500.0,
            "optimization_target_Fmax": 100.0,
        },
    }
    write_json(package_dir / "cleanup_loop_audit.json", summary)
    _write_cleanup_csv(package_dir / "cleanup_loop_summary.csv", summary)
    final_record = {
        "created_at": utc_timestamp(),
        "accepted": accepted,
        "final_structure": str(workdir / final_em_gro),
        **summary["acceptance"],
        "lbfgs_ok": final_em.get("lbfgs_ok"),
        "gpu_requested": final_em.get("gpu_requested"),
        "gpu_used": final_em.get("gpu_used"),
        "cleanup_audit": str(package_dir / "cleanup_loop_audit.json"),
    }
    write_json(package_dir / "final_qc.json", final_record)
    return summary
