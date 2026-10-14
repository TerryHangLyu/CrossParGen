from __future__ import annotations

from dataclasses import asdict, dataclass
from enum import Enum
import hashlib
from pathlib import Path
import re
import shutil
from typing import Any, Iterable

from .audit import read_json, resolve_package_audit_path, utc_timestamp, write_json
from .copolymer_cleanup import run_copolymer_cleanup
from .fixed_z_box import (
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    FIXED_Z_BOX_POLICY_VERSION,
    dry2d_lammps_wall_model,
    enforce_fixed_z_gro,
    gro_contains_resname,
    preserve_fixed_z_gro,
)
from .gromacs_wall import (
    GROMACS_DRY2D_WALL_POLICY_VERSION,
    provision_gromacs_wall_contract,
)
from .gromacs_topology_bundle import materialize_topology_bundle
from .dry2d_resume import RESUME_SEMANTICS_VERSION, topology_semantic_sha256
from .topology import audit_network_connectivity


class CleanupProfile(str, Enum):
    INITIAL_PACKED_SOURCE = "initial_packed_source"
    PRE_CROSSLINK_SOURCE = "pre_crosslink_source"
    NON_CROSSLINKED_FINAL = "non_crosslinked_final"
    POST_CROSSLINK_PRODUCT = "post_crosslink_product"


@dataclass(frozen=True)
class CleanupContract:
    profile: CleanupProfile
    expected_component_count: int
    excluded_resnames: tuple[str, ...] = ("CL", "BR", "NA")
    crosslinker_resname: str | None = None
    expected_crosslinker_external_bonds: int = 2


def stage_topology_workspace(
    source_gro: Path,
    source_topology: Path,
    workdir: Path,
    *,
    resolver_roots: Iterable[Path] = (),
) -> dict[str, Any]:
    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_gro, workdir / "conf.gro")
    return materialize_topology_bundle(
        source_topology,
        workdir / "topol.top",
        resolver_roots=resolver_roots,
        audit_path=workdir / "topology_bundle_staging_audit.json",
        stage="cleanup_topology_workspace_staging",
    )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _gro_box_nm(path: Path) -> tuple[float, float, float]:
    fields = path.read_text(encoding="utf-8", errors="ignore").splitlines()[-1].split()
    if len(fields) < 3:
        raise ValueError(f"GRO box line has fewer than three values: {path}")
    return tuple(float(value) for value in fields[:3])


def run_cleanup_profile(
    package_dir: Path,
    *,
    source_gro: Path,
    source_topology: Path,
    system: str,
    contract: CleanupContract,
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
    stage_label: str | None = None,
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    resume_stage_actions: dict[str, str] | None = None,
    required_resume_action: str | None = None,
    expected_counterion_count: int | None = None,
    expected_counterion_species: str = "CL",
) -> dict[str, Any]:
    """Run the validated cleanup loop under a stage-specific contract."""

    counterion_resnames = (
        ()
        if expected_counterion_count == 0
        or expected_counterion_species.strip().upper() == "NONE"
        else (expected_counterion_species,)
    )
    package_dir = package_dir.resolve()
    source_gro = source_gro.resolve()
    source_topology = source_topology.resolve()
    if not source_gro.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            f"Cleanup input is incomplete: {source_gro} {source_topology}"
        )
    stage_label = stage_label or contract.profile.value
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", stage_label):
        raise ValueError(f"Invalid cleanup stage label: {stage_label!r}")
    audit_dir = package_dir / "cleanup_profiles" / stage_label
    source_box_nm = _gro_box_nm(source_gro)
    if pbc_dimensions == "xy" and target_box_height_nm is None:
        target_box_height_nm = source_box_nm[2]
    if pbc_dimensions == "xyz" and target_box_height_nm is not None:
        raise ValueError("target_box_height_nm applies only to xy-periodic cleanup")
    workdir = audit_dir / "workdir"
    stage_audit_path = audit_dir / "cleanup_profile_audit.json"
    existing = read_json(stage_audit_path) if stage_audit_path.is_file() else {}
    existing_contract = existing.get("contract", {})
    existing_final_structure_value = existing.get("final_structure")
    existing_final_topology_value = existing.get("final_topology")
    try:
        existing_final_structure = (
            resolve_package_audit_path(package_dir, existing_final_structure_value)
            if existing_final_structure_value
            else None
        )
    except ValueError:
        existing_final_structure = None
    try:
        existing_final_topology = (
            resolve_package_audit_path(package_dir, existing_final_topology_value)
            if existing_final_topology_value
            else None
        )
    except ValueError:
        existing_final_topology = None
    current_source_topology_semantic = topology_semantic_sha256(source_topology)
    recorded_source_semantic = existing.get("source_topology_semantic_sha256")
    staged_topology = workdir / "topol.top"
    staged_topology_semantic = (
        topology_semantic_sha256(staged_topology)
        if staged_topology.is_file()
        else None
    )
    topology_compatible = bool(
        existing.get("source_topology_sha256") == _sha256(source_topology)
        or (
            recorded_source_semantic
            and recorded_source_semantic == current_source_topology_semantic
        )
        or (
            not recorded_source_semantic
            and staged_topology_semantic
            and staged_topology_semantic == current_source_topology_semantic
        )
    )
    contract_compatible = bool(
        existing_contract.get("profile") == contract.profile.value
        and int(existing_contract.get("expected_component_count", -1))
        == contract.expected_component_count
        and tuple(existing_contract.get("excluded_resnames", ()))
        == tuple(contract.excluded_resnames)
        and existing_contract.get("crosslinker_resname") == contract.crosslinker_resname
        and int(existing_contract.get("expected_crosslinker_external_bonds", -1))
        == contract.expected_crosslinker_external_bonds
    )
    boundary = existing.get("boundary_contract", {})
    boundary_compatible = bool(
        boundary.get("pbc") == pbc_dimensions
        and boundary.get("box_height_nm") == target_box_height_nm
    )
    if (
        existing.get("accepted")
        and existing.get("source_gro_sha256") == _sha256(source_gro)
        and topology_compatible
        and contract_compatible
        and boundary_compatible
        and existing_final_structure is not None
        and existing_final_structure.is_file()
        and existing_final_topology is not None
        and existing_final_topology.is_file()
    ):
        resumed_connectivity = audit_network_connectivity(
            existing_final_topology,
            existing_final_structure,
            excluded_resnames=contract.excluded_resnames,
            crosslinker_resname=contract.crosslinker_resname,
            expected_crosslinker_external_bonds=(
                contract.expected_crosslinker_external_bonds
            ),
            expected_component_count=contract.expected_component_count,
        )
        resumed_box_nm = _gro_box_nm(existing_final_structure)
        resumed_height_ok = bool(
            target_box_height_nm is None
            or abs(resumed_box_nm[2] - target_box_height_nm) <= 1.0e-5
        )
        if resumed_connectivity.get("accepted") and resumed_height_ok:
            reused = {
                **existing,
                "final_structure": str(existing_final_structure),
                "final_topology": str(existing_final_topology),
                "source_topology_semantic_sha256": current_source_topology_semantic,
                "resume_semantics_version": RESUME_SEMANTICS_VERSION,
                "resume_status": (
                    "valid" if recorded_source_semantic else "migrated_valid"
                ),
                "reused_existing_completed_stage": True,
                "reused_existing_audit": str(stage_audit_path),
                "resume_path_migration": {
                    "final_structure_rebased": (
                        str(existing_final_structure_value)
                        != str(existing_final_structure)
                    ),
                    "final_topology_rebased": (
                        str(existing_final_topology_value)
                        != str(existing_final_topology)
                    ),
                },
                "resume_validation": {
                    "source_gro_byte_identical": True,
                    "source_topology_compatible": topology_compatible,
                    "contract_compatible": contract_compatible,
                    "boundary_compatible": boundary_compatible,
                    "fresh_connectivity": resumed_connectivity,
                    "final_box_nm": list(resumed_box_nm),
                    "fixed_height_preserved": resumed_height_ok,
                },
            }
            write_json(stage_audit_path, reused)
            return reused
    if required_resume_action in {"reuse", "migrate_then_reuse"}:
        raise RuntimeError(
            "accepted_resume_plan_runtime_mismatch: cleanup stage was planned "
            f"for {required_resume_action} but its accepted terminal could not "
            "be validated without rerunning the stage"
        )
    topology_bundle_staging = stage_topology_workspace(
        source_gro,
        source_topology,
        workdir,
        resolver_roots=[package_dir / "generated_forcefield"],
    )
    gromacs_wall_contract: dict[str, Any] | None = None
    if pbc_dimensions == "xy":
        gromacs_wall_contract = provision_gromacs_wall_contract(
            workdir / "topol.top",
            mdp_paths=[Path(__file__).resolve().parents[1] / "configs" / "first_dry_opt.mdp"],
            require_wall=True,
            audit_path=audit_dir / "gromacs_wall_contract_audit.json",
            stage=stage_label,
        )
    fixed_z_input: dict[str, Any] | None = None
    if target_box_height_nm is not None:
        fixed_z_stage = (
            preserve_fixed_z_gro
            if gro_contains_resname(
                workdir / "conf.gro", counterion_resnames
            )
            else enforce_fixed_z_gro
        )
        fixed_z_input = fixed_z_stage(
            workdir / "conf.gro",
            workdir / "conf_fixed_z.gro",
            target_height_nm=target_box_height_nm,
        )
        shutil.move(workdir / "conf_fixed_z.gro", workdir / "conf.gro")
    write_json(
        audit_dir / "packing_audit.json",
        {
            "created_at": utc_timestamp(),
            "accepted": True,
            "target_dir": str(workdir),
            "target_label": stage_label,
            "source_gro": str(source_gro),
            "source_topology": str(source_topology),
        },
    )
    write_json(
        audit_dir / "copolymer_topology_audit.json",
        {
            "created_at": utc_timestamp(),
            "success": True,
            "system": system,
            "profile": contract.profile.value,
            "source_topology": str(source_topology),
        },
    )
    cleanup = run_copolymer_cleanup(
        audit_dir,
        gmx_executable=gmx_executable,
        jobs=jobs,
        ntomp=ntomp,
        request_gpu=request_gpu,
        lammps_command=lammps_command,
        lammps_cpu_command=lammps_cpu_command,
        mpiexec_command=mpiexec_command,
        lammps_acceleration=lammps_acceleration,
        lammps_gpu_id=lammps_gpu_id,
        lammps_gpu_architecture=lammps_gpu_architecture,
        lammps_ranks=lammps_ranks,
        lammps_gpu_ranks=lammps_gpu_ranks,
        lammps_kokkos_threads=lammps_kokkos_threads,
        profile=contract.profile.value,
        pbc_dimensions=pbc_dimensions,
        target_box_height_nm=target_box_height_nm,
        resume_stage_actions=resume_stage_actions,
        expected_counterion_count=expected_counterion_count,
        expected_counterion_species=expected_counterion_species,
    )
    final_qc = read_json(audit_dir / "final_qc.json")
    final_structure = Path(str(final_qc.get("final_structure", "")))
    connectivity = (
        audit_network_connectivity(
            workdir / "topol.top",
            final_structure,
            excluded_resnames=contract.excluded_resnames,
            crosslinker_resname=contract.crosslinker_resname,
            expected_crosslinker_external_bonds=(
                contract.expected_crosslinker_external_bonds
            ),
            expected_component_count=contract.expected_component_count,
        )
        if final_structure.is_file()
        else {"accepted": False, "blocker": "cleanup_final_structure_missing"}
    )
    final_box_nm = _gro_box_nm(final_structure) if final_structure.is_file() else None
    fixed_height_preserved = bool(
        target_box_height_nm is None
        or (
            final_box_nm is not None
            and abs(final_box_nm[2] - target_box_height_nm) <= 1.0e-5
        )
    )
    accepted = bool(
        cleanup.get("accepted")
        and connectivity.get("accepted")
        and fixed_height_preserved
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "generic_structure_cleanup",
        "stage_label": stage_label,
        "accepted": accepted,
        "contract": {
            **asdict(contract),
            "profile": contract.profile.value,
            "excluded_resnames": list(contract.excluded_resnames),
        },
        "source_gro": str(source_gro),
        "source_gro_sha256": _sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": _sha256(source_topology),
        "source_topology_semantic_sha256": topology_semantic_sha256(
            source_topology
        ),
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "runtime_resources": {
            "gromacs_ntmpi": 1,
            "gromacs_ntomp": ntomp,
            "lammps_ranks": lammps_ranks,
            "lammps_gpu_ranks": lammps_gpu_ranks,
            "lammps_kokkos_threads": lammps_kokkos_threads,
            "lammps_gpu_architecture": lammps_gpu_architecture,
            "lammps_threads_per_rank": 1,
        },
        "gromacs_wall_contract": gromacs_wall_contract,
        "topology_bundle_staging": topology_bundle_staging,
        "boundary_contract": {
            "pbc": pbc_dimensions,
            "box_nm": list(source_box_nm),
            "source_box_height_nm": (
                source_box_nm[2] if pbc_dimensions == "xy" else None
            ),
            "box_height_nm": target_box_height_nm,
            "fixed_z_box_policy_version": (
                FIXED_Z_BOX_POLICY_VERSION
                if target_box_height_nm is not None
                else None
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
            "z_wall_planes_nm": (
                [0.0, target_box_height_nm]
                if target_box_height_nm is not None
                else None
            ),
            "gromacs_wall_source": (
                "GRO z box boundaries" if pbc_dimensions == "xy" else None
            ),
            "gromacs_wall_policy_version": (
                GROMACS_DRY2D_WALL_POLICY_VERSION
                if pbc_dimensions == "xy"
                else None
            ),
            "lammps_wall_source": (
                "TargetSystem immutable physical z wall separation"
                if pbc_dimensions == "xy"
                else None
            ),
            "fixed_z_input": fixed_z_input,
            "final_box_nm": list(final_box_nm) if final_box_nm else None,
            "fixed_height_preserved": fixed_height_preserved,
        },
        "workdir": str(workdir),
        "cleanup": cleanup,
        "connectivity": connectivity,
        "final_structure": str(final_structure) if final_structure.is_file() else None,
        "final_topology": str(workdir / "topol.top"),
        "audit_dir": str(audit_dir),
    }
    published_compatibility_files: list[str] = []
    if contract.profile is CleanupProfile.POST_CROSSLINK_PRODUCT:
        # The package-level compatibility record is consumed by later dry2d
        # gates. It must not retain an inner-cleanup pass after a boundary or
        # connectivity contract has failed.
        final_qc["accepted"] = accepted
        final_qc["cleanup_profile_contract"] = {
            "profile": contract.profile.value,
            "connectivity_accepted": bool(connectivity.get("accepted")),
            "fixed_height_preserved": fixed_height_preserved,
            "target_box_height_nm": target_box_height_nm,
            "fixed_z_box_policy_version": (
                FIXED_Z_BOX_POLICY_VERSION
                if target_box_height_nm is not None
                else None
            ),
            "lammps_wall_model_version": (
                DRY2D_LAMMPS_WALL_MODEL_VERSION
                if target_box_height_nm is not None
                else None
            ),
            "gromacs_wall_policy_version": (
                GROMACS_DRY2D_WALL_POLICY_VERSION
                if target_box_height_nm is not None
                else None
            ),
        }
        write_json(audit_dir / "final_qc.json", final_qc)
        for name in (
            "final_qc.json",
            "cleanup_loop_audit.json",
            "cleanup_loop_summary.csv",
        ):
            source = audit_dir / name
            if source.is_file():
                target = package_dir / name
                shutil.copy2(source, target)
                published_compatibility_files.append(str(target))
    audit["published_compatibility_files"] = published_compatibility_files
    write_json(audit_dir / "cleanup_profile_audit.json", audit)
    return audit
