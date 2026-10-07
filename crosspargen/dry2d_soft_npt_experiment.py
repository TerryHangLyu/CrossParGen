from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import shutil
from typing import Any

from .audit import utc_timestamp, write_json
from .cleanup_engine import stage_topology_workspace
from .fixed_z_box import (
    DRY2D_WALL_SINGULARITY_GUARD_NM,
    audit_gro_wall_clearance,
    preserve_fixed_z_gro,
)
from .gromacs_wall import provision_gromacs_wall_contract
from .pe_aromatic_cleanup import (
    _legacy_cleanup_topology,
    _load_reference_cleanup_module,
    _qc,
    _reference_cleanup_args,
    _repair_to_pre_em_clean,
)
from .topology import audit_network_connectivity


EXPERIMENT_POLICY_VERSION = "dry2d_guarded_soft_npt_segment_v3"
DEFAULT_SOFT_NPT_STEPS = 10_000


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _box_height_nm(path: Path) -> float:
    values = path.read_text(encoding="utf-8", errors="replace").splitlines()[-1].split()
    if len(values) != 3:
        raise ValueError("The soft-NPT experiment requires an orthorhombic GRO box")
    return float(values[2])


def _counterion_count(path: Path) -> int:
    return sum(
        1
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()[2:-1]
        if line[5:10].strip().upper() == "CL"
    )


def _bonded_parameters_complete(qc: dict[str, Any]) -> bool:
    return bool(
        int(qc.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(qc.get("angle", {}).get("missing_params", -1)) == 0
    )


def run_dry2d_soft_npt_experiment(
    *,
    source_gro: Path,
    source_topology: Path,
    output_dir: Path,
    jobs: int = 8,
    ntomp: int = 8,
    lammps_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_ranks: int = 8,
    run_steps: int = DEFAULT_SOFT_NPT_STEPS,
    expected_counterion_count: int = 240,
    target_box_height_nm: float | None = None,
) -> dict[str, Any]:
    """Run bounded dry2d soft-NPT, then restore complete local geometry QC."""

    source_gro = source_gro.resolve()
    source_topology = source_topology.resolve()
    output_dir = output_dir.resolve()
    if not source_gro.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            f"Incomplete experiment input: {source_gro} {source_topology}"
        )
    if run_steps <= 0:
        raise ValueError("run_steps must be positive")
    if lammps_ranks <= 0:
        raise ValueError("lammps_ranks must be positive")
    summary_path = output_dir / "dry2d_soft_npt_experiment_audit.json"
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(
            f"Experiment output must be a new empty directory: {output_dir}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)

    topology_staging = stage_topology_workspace(
        source_gro,
        source_topology,
        output_dir,
        resolver_roots=[source_topology.parent],
    )
    wall_contract = provision_gromacs_wall_contract(
        output_dir / "topol.top",
        mdp_paths=[Path(__file__).resolve().parents[1] / "configs" / "first_dry_opt.mdp"],
        require_wall=True,
        audit_path=output_dir / "gromacs_wall_contract_audit.json",
        stage="dry2d_guarded_soft_npt_experiment",
    )
    target_height = (
        float(target_box_height_nm)
        if target_box_height_nm is not None
        else _box_height_nm(output_dir / "conf.gro")
    )
    fixed = preserve_fixed_z_gro(
        output_dir / "conf.gro",
        output_dir / "conf_fixed_z.gro",
        target_height_nm=target_height,
    )
    shutil.move(output_dir / "conf_fixed_z.gro", output_dir / "conf.gro")

    initial_qc = _qc(output_dir, "conf.gro", "soft_npt_initial", jobs)
    initial_wall = audit_gro_wall_clearance(
        output_dir / "conf.gro",
        required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
        target_height_nm=target_height,
    )
    initial_connectivity = audit_network_connectivity(
        output_dir / "topol.top",
        output_dir / "conf.gro",
        excluded_resnames=("CL",),
        crosslinker_resname="XLK",
        expected_crosslinker_external_bonds=2,
        expected_component_count=1,
    )
    initial_counterions = _counterion_count(output_dir / "conf.gro")
    initial_parameter_complete = _bonded_parameters_complete(initial_qc)
    initial_fixed_z = abs(_box_height_nm(output_dir / "conf.gro") - target_height) <= 5.0e-5
    initial_runtime_safe = bool(
        initial_parameter_complete
        and initial_fixed_z
        and initial_wall.get("accepted")
        and initial_connectivity.get("accepted")
        and initial_counterions == expected_counterion_count
    )
    if not initial_runtime_safe:
        runtime_failures: list[str] = []
        if not initial_parameter_complete:
            runtime_failures.append("bonded_parameter_coverage_failed")
        if not initial_fixed_z:
            runtime_failures.append("fixed_z_box_failed")
        if not initial_wall.get("accepted"):
            runtime_failures.append("wall_clearance_failed")
        if not initial_connectivity.get("accepted"):
            runtime_failures.append("network_connectivity_failed")
        if initial_counterions != expected_counterion_count:
            runtime_failures.append("counterion_count_mismatch")
        audit = {
            "created_at": utc_timestamp(),
            "policy_version": EXPERIMENT_POLICY_VERSION,
            "accepted": False,
            "blocked_before_soft_npt": True,
            "blocker": "dry2d_soft_npt_input_not_runtime_safe",
            "runtime_safety_failures": runtime_failures,
            "soft_npt_executed": False,
            "gromacs_em_executed": False,
            "source_gro": str(source_gro),
            "source_topology": str(source_topology),
            "initial_geometry_qc": initial_qc,
            "initial_bonded_parameters_complete": initial_parameter_complete,
            "initial_fixed_z": initial_fixed_z,
            "initial_wall_qc": initial_wall,
            "initial_connectivity_qc": initial_connectivity,
            "initial_counterion_count": initial_counterions,
        }
        write_json(summary_path, audit)
        return audit

    reference = _load_reference_cleanup_module()
    args = _reference_cleanup_args(
        jobs,
        ntomp,
        lammps_command=lammps_command,
        mpiexec_command=mpiexec_command,
        lammps_np=lammps_ranks,
        allow_serial_fallback=True,
        pbc_dimensions="xy",
        target_box_height_nm=target_height,
        lammps_profile="production_20260702_npt",
        lammps_run_steps=run_steps,
    )
    with _legacy_cleanup_topology(output_dir):
        npt_gro, npt_summary = reference.intermol_soft(
            output_dir,
            "conf.gro",
            "guarded_soft_npt",
            args,
        )

    post_npt_qc = _qc(output_dir, npt_gro, "soft_npt_post_npt", jobs)
    final_gro = npt_gro
    final_qc = post_npt_qc
    post_npt_repair: list[dict[str, Any]] = []
    if not post_npt_qc.get("accepted_geometry"):
        final_gro, _repair_qc, post_npt_repair = _repair_to_pre_em_clean(
            output_dir,
            npt_gro,
            post_npt_qc,
            "soft_npt_post_local_repair",
            jobs,
            ntomp,
            lammps_command,
            mpiexec_command,
            "xy",
            target_height,
            "nve_limit",
            5000,
            lammps_ranks=lammps_ranks,
            max_rounds=2,
        )
        final_qc = _qc(output_dir, final_gro, "soft_npt_final", jobs)

    final_path = output_dir / final_gro
    final_wall = audit_gro_wall_clearance(
        final_path,
        required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
        target_height_nm=target_height,
    )
    final_connectivity = audit_network_connectivity(
        output_dir / "topol.top",
        final_path,
        excluded_resnames=("CL",),
        crosslinker_resname="XLK",
        expected_crosslinker_external_bonds=2,
        expected_component_count=1,
    )
    final_counterions = _counterion_count(final_path)
    final_parameter_complete = _bonded_parameters_complete(final_qc)
    final_fixed_z = abs(_box_height_nm(final_path) - target_height) <= 5.0e-5
    runtime_safe_terminal = bool(
        final_parameter_complete
        and final_fixed_z
        and final_wall.get("accepted")
        and final_connectivity.get("accepted")
        and final_counterions == expected_counterion_count
    )
    accepted = bool(
        final_qc.get("accepted_geometry")
        and final_wall.get("accepted")
        and final_connectivity.get("accepted")
        and final_counterions == expected_counterion_count
    )
    audit = {
        "created_at": utc_timestamp(),
        "policy_version": EXPERIMENT_POLICY_VERSION,
        "accepted": accepted,
        "runtime_safe_terminal": runtime_safe_terminal,
        "question": "Can bounded dry2d soft-NPT break a repeatable local-repair/EM cycle?",
        "soft_npt_executed": True,
        "gromacs_em_executed": False,
        "lammps_profile": "production_20260702_npt",
        "lammps_run_steps": run_steps,
        "lammps_time_ps": run_steps * 0.001,
        "requested_lammps_ranks": lammps_ranks,
        "serial_fallback_allowed_for_runtime_failure": True,
        "post_npt_local_repair_ranks": lammps_ranks,
        "post_npt_maximum_local_repair_rounds": 2,
        "source_gro": str(source_gro),
        "source_gro_sha256": _sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": _sha256(source_topology),
        "target_box_height_nm": target_height,
        "expected_counterion_count": expected_counterion_count,
        "topology_staging": topology_staging,
        "gromacs_wall_contract": wall_contract,
        "fixed_z_input": fixed,
        "initial_geometry_qc": initial_qc,
        "initial_bonded_parameters_complete": initial_parameter_complete,
        "initial_fixed_z": initial_fixed_z,
        "initial_wall_qc": initial_wall,
        "initial_connectivity_qc": initial_connectivity,
        "initial_counterion_count": initial_counterions,
        "soft_npt_output_gro": npt_gro,
        "soft_npt_summary": npt_summary,
        "post_soft_npt_geometry_qc": post_npt_qc,
        "post_soft_npt_local_repair": post_npt_repair,
        "final_gro": str(final_path),
        "final_gro_sha256": _sha256(final_path),
        "final_geometry_qc": final_qc,
        "final_bonded_parameters_complete": final_parameter_complete,
        "final_fixed_z": final_fixed_z,
        "final_wall_qc": final_wall,
        "final_connectivity_qc": final_connectivity,
        "final_counterion_count": final_counterions,
    }
    write_json(summary_path, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run bounded dry2d soft-NPT followed by complete local QC."
    )
    parser.add_argument("--source-gro", required=True, type=Path)
    parser.add_argument("--source-topology", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-ranks", type=int, default=8)
    parser.add_argument("--run-steps", type=int, default=DEFAULT_SOFT_NPT_STEPS)
    parser.add_argument("--expected-counterion-count", type=int, default=240)
    parser.add_argument("--target-box-height-nm", type=float, default=None)
    args = parser.parse_args()
    audit = run_dry2d_soft_npt_experiment(
        source_gro=args.source_gro,
        source_topology=args.source_topology,
        output_dir=args.output_dir,
        jobs=args.jobs,
        ntomp=args.ntomp,
        lammps_command=args.lammps_command,
        mpiexec_command=args.mpiexec_command,
        lammps_ranks=args.lammps_ranks,
        run_steps=args.run_steps,
        expected_counterion_count=args.expected_counterion_count,
        target_box_height_nm=args.target_box_height_nm,
    )
    print(
        f"accepted={audit['accepted']} soft_npt_executed="
        f"{audit.get('soft_npt_executed', False)} audit={Path(args.output_dir).resolve() / 'dry2d_soft_npt_experiment_audit.json'}"
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
