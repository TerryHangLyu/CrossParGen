from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .cleanup_engine import stage_topology_workspace
from .fixed_z_box import DRY2D_WALL_SINGULARITY_GUARD_NM, audit_gro_wall_clearance
from .gromacs_wall import provision_gromacs_wall_contract
from .make_dry_cleanup import OPT_2D_MDP
from .pe_aromatic_cleanup import _qc, _run_steep
from .topology import audit_network_connectivity


VALIDATION_POLICY_VERSION = "dry2d_original_forcefield_em_validation_v2"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _counterion_count(path: Path) -> int:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    return sum(1 for line in lines[2:-1] if line[5:10].strip().upper() == "CL")


def _bonded_parameters_complete(qc: dict[str, Any]) -> bool:
    return bool(
        int(qc.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(qc.get("angle", {}).get("missing_params", -1)) == 0
    )


def run_forcefield_em_validation(
    *,
    source_gro: Path,
    source_topology: Path,
    output_dir: Path,
    gmx_executable: str = "gmx",
    jobs: int = 8,
    ntomp: int = 8,
    request_gpu: bool = False,
    expected_counterion_count: int = 240,
) -> dict[str, Any]:
    """Test a runtime-safe repair terminal with the original GROMACS force field."""

    source_gro = source_gro.resolve()
    source_topology = source_topology.resolve()
    output_dir = output_dir.resolve()
    if not source_gro.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            f"Incomplete force-field EM validation input: {source_gro} {source_topology}"
        )
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(
            f"Force-field EM validation output must be a new empty directory: {output_dir}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "forcefield_em_validation_audit.json"

    topology_staging = stage_topology_workspace(
        source_gro,
        source_topology,
        output_dir,
        resolver_roots=[source_topology.parent],
    )
    wall_contract = provision_gromacs_wall_contract(
        output_dir / "topol.top",
        require_wall=True,
        audit_path=output_dir / "gromacs_wall_contract_audit.json",
        stage="dry2d_original_forcefield_em_validation",
    )
    initial_qc = _qc(output_dir, "conf.gro", "forcefield_em_input", jobs)
    initial_wall = audit_gro_wall_clearance(
        output_dir / "conf.gro",
        required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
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
    if not (
        initial_parameter_complete
        and initial_wall.get("accepted")
        and initial_connectivity.get("accepted")
        and initial_counterions == expected_counterion_count
    ):
        audit = {
            "created_at": utc_timestamp(),
            "policy_version": VALIDATION_POLICY_VERSION,
            "accepted": False,
            "blocked_before_gromacs": True,
            "gromacs_em_executed": False,
            "soft_npt_executed": False,
            "geometry_repair_executed": False,
            "initial_geometry_qc": initial_qc,
            "initial_bonded_parameters_complete": initial_parameter_complete,
            "initial_wall_qc": initial_wall,
            "initial_connectivity_qc": initial_connectivity,
            "initial_counterion_count": initial_counterions,
        }
        write_json(summary_path, audit)
        return audit

    final_name, steep = _run_steep(
        output_dir,
        "conf.gro",
        "forcefield_2d_steep",
        gmx_executable,
        ntomp,
        request_gpu,
        mdp_text=OPT_2D_MDP,
    )
    attempts: list[dict[str, Any]] = [
        {
            "integrator": "steep",
            "boundary_contract": "pbc_xy_with_two_gromacs_walls",
            "input_gro": "conf.gro",
            "output_gro": final_name,
            "em": steep,
        }
    ]
    em_accepted = bool(steep.get("steep_ok"))

    final_path = output_dir / final_name
    final_exists = final_path.is_file()
    final_qc = _qc(output_dir, final_name, "forcefield_em_final", jobs) if final_exists else None
    final_wall = (
        audit_gro_wall_clearance(
            final_path,
            required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
        )
        if final_exists
        else None
    )
    final_connectivity = (
        audit_network_connectivity(
            output_dir / "topol.top",
            final_path,
            excluded_resnames=("CL",),
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        if final_exists
        else None
    )
    final_counterions = _counterion_count(final_path) if final_exists else None
    accepted = bool(
        em_accepted
        and final_qc
        and final_qc.get("accepted_geometry")
        and final_wall
        and final_wall.get("accepted")
        and final_connectivity
        and final_connectivity.get("accepted")
        and final_counterions == expected_counterion_count
    )
    audit = {
        "created_at": utc_timestamp(),
        "policy_version": VALIDATION_POLICY_VERSION,
        "accepted": accepted,
        "question": (
            "Does the locally repaired terminal minimize under the original force field "
            "with the production dry2d boundary contract?"
        ),
        "boundary_contract": "pbc_xy_with_two_gromacs_walls",
        "requested_gpu": request_gpu,
        "gromacs_em_executed": True,
        "soft_npt_executed": False,
        "geometry_repair_executed": False,
        "source_gro": str(source_gro),
        "source_gro_sha256": _sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": _sha256(source_topology),
        "topology_staging": topology_staging,
        "gromacs_wall_contract": wall_contract,
        "gromacs_em_attempts": attempts,
        "initial_geometry_qc": initial_qc,
        "initial_bonded_parameters_complete": initial_parameter_complete,
        "initial_wall_qc": initial_wall,
        "initial_connectivity_qc": initial_connectivity,
        "initial_counterion_count": initial_counterions,
        "final_gro": str(final_path),
        "final_gro_sha256": _sha256(final_path) if final_exists else None,
        "final_geometry_qc": final_qc,
        "final_wall_qc": final_wall,
        "final_connectivity_qc": final_connectivity,
        "final_counterion_count": final_counterions,
    }
    write_json(summary_path, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validate a dry2d repair terminal with original-force-field GROMACS EM."
    )
    parser.add_argument("--source-gro", required=True, type=Path)
    parser.add_argument("--source-topology", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--gmx-executable", default="gmx")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--request-gpu", action="store_true")
    parser.add_argument("--expected-counterion-count", type=int, default=240)
    args = parser.parse_args()
    audit = run_forcefield_em_validation(
        source_gro=args.source_gro,
        source_topology=args.source_topology,
        output_dir=args.output_dir,
        gmx_executable=args.gmx_executable,
        jobs=args.jobs,
        ntomp=args.ntomp,
        request_gpu=args.request_gpu,
        expected_counterion_count=args.expected_counterion_count,
    )
    print(
        f"accepted={audit['accepted']} gromacs_em_executed="
        f"{audit['gromacs_em_executed']} audit="
        f"{Path(args.output_dir).resolve() / 'forcefield_em_validation_audit.json'}"
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
