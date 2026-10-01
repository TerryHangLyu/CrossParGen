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
from .pe_aromatic_cleanup import _qc, _repair_to_pre_em_clean
from .topology import audit_network_connectivity


EXPERIMENT_POLICY_VERSION = "dry2d_nve_limit_only_v1"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _box_height_nm(path: Path) -> float:
    values = path.read_text(encoding="utf-8", errors="replace").splitlines()[-1].split()
    if len(values) != 3:
        raise ValueError("The repair-only experiment requires an orthorhombic GRO box")
    return float(values[2])


def run_nve_limit_only_experiment(
    *,
    source_gro: Path,
    source_topology: Path,
    output_dir: Path,
    jobs: int = 8,
    ntomp: int = 8,
    lammps_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_ranks: int = 1,
    expected_counterion_count: int = 240,
    target_box_height_nm: float | None = None,
) -> dict[str, Any]:
    """Run the existing local geometry-repair loop without soft-NPT or GROMACS EM."""

    source_gro = source_gro.resolve()
    source_topology = source_topology.resolve()
    output_dir = output_dir.resolve()
    if not source_gro.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            f"Incomplete experiment input: {source_gro} {source_topology}"
        )
    summary_path = output_dir / "nve_limit_only_experiment_audit.json"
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
        stage="dry2d_nve_limit_only_experiment",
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

    input_wall = audit_gro_wall_clearance(
        output_dir / "conf.gro",
        required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
        target_height_nm=target_height,
    )
    input_connectivity = audit_network_connectivity(
        output_dir / "topol.top",
        output_dir / "conf.gro",
        excluded_resnames=("CL",),
        crosslinker_resname="XLK",
        expected_crosslinker_external_bonds=2,
        expected_component_count=1,
    )
    if not input_wall["accepted"] or not input_connectivity["accepted"]:
        audit = {
            "created_at": utc_timestamp(),
            "policy_version": EXPERIMENT_POLICY_VERSION,
            "accepted": False,
            "blocked_before_lammps": True,
            "soft_npt_executed": False,
            "gromacs_em_executed": False,
            "source_gro": str(source_gro),
            "source_topology": str(source_topology),
            "input_wall_qc": input_wall,
            "input_connectivity_qc": input_connectivity,
        }
        write_json(summary_path, audit)
        return audit

    initial_qc = _qc(output_dir, "conf.gro", "nve_limit_only_initial", jobs)
    final_gro, final_qc, attempts = _repair_to_pre_em_clean(
        output_dir,
        "conf.gro",
        initial_qc,
        "nve_limit_only_repair",
        jobs,
        ntomp,
        lammps_command,
        mpiexec_command,
        "xy",
        target_height,
        "nve_limit",
        5000,
        lammps_ranks=lammps_ranks,
    )
    lammps_attempts = [
        step["soft"]
        for step in attempts
        if isinstance(step.get("soft"), dict)
    ]
    unexpected_profiles = sorted(
        {
            str(attempt.get("lammps_profile"))
            for attempt in lammps_attempts
            if attempt.get("lammps_profile") != "nve_limit"
        }
    )
    if unexpected_profiles:
        raise RuntimeError(
            "The nve/limit-only experiment invoked forbidden LAMMPS profiles: "
            + ", ".join(unexpected_profiles)
        )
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
    counterion_count = sum(
        1
        for line in final_path.read_text(encoding="utf-8", errors="replace").splitlines()[2:-1]
        if line[5:10].strip().upper() == "CL"
    )
    accepted = bool(
        final_qc.get("accepted_geometry")
        and final_wall.get("accepted")
        and final_connectivity.get("accepted")
        and counterion_count == expected_counterion_count
    )
    audit = {
        "created_at": utc_timestamp(),
        "policy_version": EXPERIMENT_POLICY_VERSION,
        "accepted": accepted,
        "question": "Can local repair reach full geometry QC without soft-NPT?",
        "soft_npt_executed": False,
        "gromacs_em_executed": False,
        "lammps_profile": "nve_limit",
        "lammps_run_steps_per_round": 5000,
        "requested_lammps_ranks": lammps_ranks,
        "effective_lammps_ranks": 1,
        "serial_due_to_current_dry2d_policy": True,
        "source_gro": str(source_gro),
        "source_gro_sha256": _sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": _sha256(source_topology),
        "target_box_height_nm": target_height,
        "expected_counterion_count": expected_counterion_count,
        "observed_counterion_count": counterion_count,
        "topology_staging": topology_staging,
        "gromacs_wall_contract": wall_contract,
        "fixed_z_input": fixed,
        "input_wall_qc": input_wall,
        "input_connectivity_qc": input_connectivity,
        "initial_geometry_qc": initial_qc,
        "repair_rounds": attempts,
        "repair_audit_step_count": len(attempts),
        "repair_round_count": len(lammps_attempts),
        "final_gro": str(final_path),
        "final_gro_sha256": _sha256(final_path),
        "final_geometry_qc": final_qc,
        "final_wall_qc": final_wall,
        "final_connectivity_qc": final_connectivity,
    }
    write_json(summary_path, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the existing dry2d local nve/limit repair loop without soft-NPT."
    )
    parser.add_argument("--source-gro", required=True, type=Path)
    parser.add_argument("--source-topology", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-ranks", type=int, default=1)
    parser.add_argument("--expected-counterion-count", type=int, default=240)
    parser.add_argument("--target-box-height-nm", type=float, default=None)
    args = parser.parse_args()
    audit = run_nve_limit_only_experiment(
        source_gro=args.source_gro,
        source_topology=args.source_topology,
        output_dir=args.output_dir,
        jobs=args.jobs,
        ntomp=args.ntomp,
        lammps_command=args.lammps_command,
        mpiexec_command=args.mpiexec_command,
        lammps_ranks=args.lammps_ranks,
        expected_counterion_count=args.expected_counterion_count,
        target_box_height_nm=args.target_box_height_nm,
    )
    print(
        f"accepted={audit['accepted']} soft_npt_executed=False "
        f"audit={Path(args.output_dir).resolve() / 'nve_limit_only_experiment_audit.json'}"
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
