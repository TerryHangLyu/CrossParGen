from __future__ import annotations

import argparse
from contextlib import contextmanager
import csv
import hashlib
import importlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

from pe_cc_smoke.bond_length_param_qc import resolve_forcefield_parameter_paths

from .audit import utc_timestamp, write_json
from .cleanup_runtime import PACKAGE_ROOT, require_cleanup_runtime
from .gromacs_wall import preflight_gromacs_wall_contract
from .planarity_qc import run_planarity_qc
from .topology import write_expanded_qc_topology


PROJECT_ROOT = PACKAGE_ROOT
REFERENCE_CLEANUP_DIR = require_cleanup_runtime()

PRE_EM_ANGLE_RELIEF_MAX_ROUNDS = 3
PRE_EM_ANGLE_RELIEF_THRESHOLD_DEG = 25.0
PRE_EM_ANGLE_RELIEF_TARGET_DEG = 8.0
PRE_EM_ANGLE_RELIEF_MAX_STEP_A = 0.025


LBFGS_MDP = """; Ordinary unconstrained 3D L-BFGS minimization.
integrator              = l-bfgs
emtol                   = 100.0
emstep                  = 0.01
nsteps                  = 100000
nstxout-compressed      = 200
nstenergy               = 200
nstlog                  = 200
nstlist                 = 20
cutoff-scheme           = Verlet
rlist                   = 1.2
coulombtype             = PME
rcoulomb                = 1.2
vdwtype                 = PME
rvdw                    = 1.2
vdw-modifier            = Potential-shift
lj-pme-comb-rule        = Geometric
DispCorr                = EnerPres
pbc                     = xyz
periodic-molecules      = yes
constraints             = none
"""

STEEP_MDP = """; Conservative unconstrained 3D steepest-descent minimization.
integrator              = steep
emtol                   = 500.0
emstep                  = 0.0005
nsteps                  = 200000
nstenergy               = 500
nstlog                  = 500
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.2
coulombtype             = PME
rcoulomb                = 1.2
vdwtype                 = PME
rvdw                    = 1.2
vdw-modifier            = Potential-shift
lj-pme-comb-rule        = Geometric
DispCorr                = EnerPres
pbc                     = xyz
periodic-molecules      = yes
constraints             = none
"""


def _run_logged(command: list[str], cwd: Path, log_path: Path, env: dict[str, str] | None = None) -> int:
    with log_path.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return completed.returncode


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _forcefield_parameter_paths(workdir: Path, top: str = "topol.top") -> tuple[Path, Path] | None:
    top_path = workdir / top
    if not top_path.is_file():
        return None
    try:
        return resolve_forcefield_parameter_paths(workdir, top_path)
    except FileNotFoundError:
        return None


def _resolve_qc_parameter_paths(
    workdir: Path,
    ffnonbonded: str | Path | None = None,
    ffbonded: str | Path | None = None,
) -> tuple[Path, Path, str]:
    if (ffnonbonded is None) != (ffbonded is None):
        raise ValueError("--qc-ffnonbonded and --qc-ffbonded must be provided together")
    if ffnonbonded is not None:
        paths = resolve_forcefield_parameter_paths(
            workdir, workdir / "topol.top", ffnonbonded, ffbonded
        )
        return *paths, "explicit_cli"
    paths = _forcefield_parameter_paths(workdir)
    if paths is None:
        raise RuntimeError(
            "qc_forcefield_parameter_provenance_missing: no unique standard "
            "forcefield.itp include; provide --qc-ffnonbonded and --qc-ffbonded"
        )
    return *paths, "standard_forcefield_include"


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _qc(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    *,
    ffnonbonded: str | Path | None = None,
    ffbonded: str | Path | None = None,
) -> dict[str, Any]:
    ffnonbonded_path, ffbonded_path, parameter_source = _resolve_qc_parameter_paths(
        workdir, ffnonbonded, ffbonded
    )
    qc_topology = workdir / "topol_qc_expanded.top"
    qc_topology_audit = write_expanded_qc_topology(
        workdir / "topol.top", qc_topology
    )
    gro_lines = (workdir / gro).read_text(encoding="utf-8", errors="replace").splitlines()
    gro_atom_count = int(gro_lines[1].strip())
    if int(qc_topology_audit["atom_count"]) != gro_atom_count:
        raise RuntimeError(
            "Expanded QC topology atom count does not match coordinates: "
            f"{qc_topology_audit['atom_count']} != {gro_atom_count}"
        )
    qc_topology_name = qc_topology.name
    forcefield_args = [
        "--ffnonbonded",
        str(ffnonbonded_path),
        "--ffbonded",
        str(ffbonded_path),
    ]
    parameter_provenance = {
        "source": parameter_source,
        "source_topology": str((workdir / "topol.top").resolve()),
        "source_topology_sha256": _file_sha256(workdir / "topol.top"),
        "ffnonbonded": str(ffnonbonded_path),
        "ffnonbonded_sha256": _file_sha256(ffnonbonded_path),
        "ffbonded": str(ffbonded_path),
        "ffbonded_sha256": _file_sha256(ffbonded_path),
        "expanded_topology": str(qc_topology.resolve()),
        "expanded_topology_sha256": _file_sha256(qc_topology),
        "gro": str((workdir / gro).resolve()),
        "gro_sha256": _file_sha256(workdir / gro),
    }
    bond_csv = f"{prefix}_bond_param_qc.csv"
    bond_json = f"{prefix}_bond_param_qc.json"
    bond_command = [
        sys.executable,
        str(REFERENCE_CLEANUP_DIR / "bond_length_param_qc.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        qc_topology_name,
        *forcefield_args,
        "--out",
        bond_csv,
        "--summary",
        bond_json,
    ]
    bond_log = workdir / f"{prefix}_bond_param_qc.stdout"
    bond_returncode = _run_logged(bond_command, workdir, bond_log)
    if bond_returncode not in {0, 2} or not (workdir / bond_json).is_file():
        raise RuntimeError(f"Bond QC failed; see {bond_log}")

    detect_tsv = f"{prefix}_detect_all.tsv"
    detect_json = f"{prefix}_detect_all.json"
    detect_command = [
        sys.executable,
        str(REFERENCE_CLEANUP_DIR / "geometry_untangle.py"),
        "detect",
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        qc_topology_name,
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
        "--out",
        detect_tsv,
        "--summary",
        detect_json,
    ]
    detect_log = workdir / f"{prefix}_detect_all.stdout"
    detect_returncode = _run_logged(detect_command, workdir, detect_log)
    if detect_returncode not in {0, 2} or not (workdir / detect_json).is_file():
        raise RuntimeError(f"Piercing QC failed; see {detect_log}")

    angle_csv = f"{prefix}_angle_param_qc.csv"
    angle_json = f"{prefix}_angle_param_qc.json"
    angle_command = [
        sys.executable,
        str(REFERENCE_CLEANUP_DIR / "angle_param_qc.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        qc_topology_name,
        *forcefield_args,
        "--out",
        angle_csv,
        "--summary",
        angle_json,
    ]
    angle_log = workdir / f"{prefix}_angle_param_qc.stdout"
    angle_returncode = _run_logged(angle_command, workdir, angle_log)
    if angle_returncode not in {0, 2} or not (workdir / angle_json).is_file():
        raise RuntimeError(f"Angle QC failed; see {angle_log}")

    bond = _read_json(workdir / bond_json)
    detect = _read_json(workdir / detect_json)
    angle = _read_json(workdir / angle_json)
    planarity = run_planarity_qc(
        workdir,
        gro=gro,
        top=qc_topology_name,
        prefix=prefix,
    )
    for key, path in (
        ("source_topology_sha256", workdir / "topol.top"),
        ("ffnonbonded_sha256", ffnonbonded_path),
        ("ffbonded_sha256", ffbonded_path),
        ("expanded_topology_sha256", qc_topology),
        ("gro_sha256", workdir / gro),
    ):
        if _file_sha256(path) != parameter_provenance[key]:
            raise RuntimeError(f"qc_input_changed_during_execution: {path}")
    accepted = (
        int(bond.get("missing_param_count", -1)) == 0
        and int(bond.get("fail_count", -1)) == 0
        and int(detect.get("piercing_count", -1)) == 0
        and int(angle.get("missing_params", -1)) == 0
        and int(angle.get("fail_count", -1)) == 0
        and int(planarity.get("failure_count", -1)) == 0
    )
    return {
        "gro": gro,
        "bond": bond,
        "detect": detect,
        "angle": angle,
        "planarity": planarity,
        "qc_topology": qc_topology_audit,
        "parameter_provenance": parameter_provenance,
        "accepted_geometry": accepted,
        "commands": {"bond": bond_command, "detect": detect_command, "angle": angle_command},
        "logs": {"bond": str(bond_log), "detect": str(detect_log), "angle": str(angle_log)},
    }


def _reference_cleanup_args(
    jobs: int,
    ntomp: int,
    *,
    lammps_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_np: int = 1,
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    lammps_profile: str = "nve_limit",
    lammps_run_steps: int = 5000,
    allow_serial_fallback: bool = False,
    max_rounds: int = 8,
) -> argparse.Namespace:
    return argparse.Namespace(
        long_bond_a=2.0,
        min_segment_t=0.15,
        max_segment_t=0.85,
        edge_tol_a=0.03,
        jobs=jobs,
        push_rounds=20,
        push_max_events=10000,
        edge_clearance_a=2.0,
        push_max_step_a=2.0,
        push_stall_rounds=3,
        push_stall_min_reduction=1,
        max_rounds=max_rounds,
        ntomp=ntomp,
        lammps_command=lammps_command,
        mpiexec_command=mpiexec_command,
        # Extreme raw crosslinked dry-film geometries can have bonded extents
        # larger than a domain-decomposed LAMMPS subdomain.  Serial soft cleanup
        # avoids false "Bond atom missing in image check" failures before the
        # structure is compact enough for parallel production runs.
        lammps_np=lammps_np,
        allow_serial_fallback=allow_serial_fallback,
        lammps_profile=lammps_profile,
        production_staged_local_repair=False,
        intermol_python=sys.executable,
        lammps_run_steps=lammps_run_steps,
        soft_a=20.0,
        soft_cutoff_a=2.5,
        # Let the InterMol/LAMMPS bridge derive this from the repaired
        # structure's longest periodic bond and bonded interaction span.
        comm_cutoff_a=None,
        pbc_dimensions=pbc_dimensions,
        with_walls=target_box_height_nm is not None,
        fixed_z_box_height_nm=target_box_height_nm,
        z_margin_a=1.5,
        pre_lammps_local_bond_repair=True,
        pre_lammps_bonded_image_repair=True,
        bonded_image_repair_warn_a=3.0,
        bonded_image_repair_wrap_axes=pbc_dimensions,
        # Endpoint-constrained linker insertion may leave a repairable
        # 2.0--4.0 A bond.  Flag it before LAMMPS instead of waiting for a
        # chemically agnostic 2.5 A absolute-distance threshold.
        local_bond_repair_trigger_a=2.0,
        local_bond_repair_direct_trigger_a=8.0,
        local_bond_repair_fail_delta_a=1.0,
        local_bond_repair_max_component_atoms=12,
        local_bond_repair_max_step_a=100.0,
        local_bond_repair_max_cycles=4,
        local_bond_repair_max_events_per_cycle=500,
        final_guided_recovery=True,
        guided_piercing_move_mode="same-residue",
        guided_piercing_clearance_a=2.0,
        guided_piercing_max_step_a=4.0,
        guided_piercing_max_events=20,
        guided_bond_min_delta_a=0.25,
        guided_bond_target_extra_a=0.03,
        guided_bond_max_step_a=0.20,
        guided_bond_cycles=4,
        guided_bond_max_bonds=20,
        guided_bond_shared_center_only=False,
        soft_guided_recovery=True,
        # Small residual sets can cycle between ring pushing and soft MD.  The
        # local anchor/fallback repair is validated through nine simultaneous
        # events and is still followed by strict zero-bond-failure/zero-
        # piercing QC.
        soft_guided_piercing_threshold=15,
        soft_guided_bond_threshold=3,
        final_fmax=500.0,
        final_em_recovery_rounds=2,
        accept_post_em_guided_recovery=False,
    )


def _load_reference_cleanup_module() -> Any:
    path_string = str(REFERENCE_CLEANUP_DIR)
    if path_string not in sys.path:
        sys.path.insert(0, path_string)
    return importlib.import_module("run_pushring_intermol_soft_loop")


@contextmanager
def _legacy_cleanup_topology(workdir: Path):
    """Temporarily expose the expanded topology under the legacy filename."""
    production = workdir / "topol.top"
    expanded = workdir / "topol_qc_expanded.top"
    backup = workdir / ".topol_gromacs_original.top"
    if not expanded.is_file():
        raise FileNotFoundError(
            "Legacy cleanup requires topol_qc_expanded.top"
        )
    if backup.exists() or backup.is_symlink():
        production_present = production.exists() or production.is_symlink()
        interrupted_swap = bool(
            production.is_symlink()
            and Path(os.readlink(production)) == Path(expanded.name)
        )
        if production_present and not interrupted_swap:
            raise FileExistsError(
                f"Ambiguous stale topology backup blocks cleanup: {backup}"
            )
        if interrupted_swap:
            production.unlink()
        backup.rename(production)
    if not production.exists() and not production.is_symlink():
        raise FileNotFoundError(
            "Legacy cleanup requires both topol.top and topol_qc_expanded.top"
        )
    production.rename(backup)
    production.symlink_to(expanded.name)
    try:
        yield expanded
    finally:
        if production.exists() or production.is_symlink():
            production.unlink()
        backup.rename(production)


def _run_pre_em_angle_relief(
    workdir: Path,
    gro_name: str,
    prefix: str,
) -> tuple[str, dict[str, Any]]:
    out_gro = f"{prefix}_angle_relief.gro"
    summary_name = f"{prefix}_angle_relief.json"
    cycles_name = f"{prefix}_angle_relief.csv"
    log_path = workdir / f"{prefix}_angle_relief.stdout"
    topology_name = (
        "topol_qc_expanded.top"
        if (workdir / "topol_qc_expanded.top").is_file()
        else "topol.top"
    )
    command = [
        sys.executable,
        str(REFERENCE_CLEANUP_DIR / "relieve_angle_param_deviations.py"),
        "--workdir",
        ".",
        "--gro",
        gro_name,
        "--top",
        topology_name,
        "--out",
        out_gro,
        "--summary",
        summary_name,
        "--cycles-csv",
        cycles_name,
        "--threshold-deg",
        str(PRE_EM_ANGLE_RELIEF_THRESHOLD_DEG),
        "--target-deg",
        str(PRE_EM_ANGLE_RELIEF_TARGET_DEG),
        "--max-step-a",
        str(PRE_EM_ANGLE_RELIEF_MAX_STEP_A),
        "--max-cycles",
        "80",
        "--max-angles-per-cycle",
        "20",
        "--neighbor-depth",
        "1",
        "--decay",
        "0.5",
    ]
    returncode = _run_logged(command, workdir, log_path)
    output_path = workdir / out_gro
    summary_path = workdir / summary_name
    if returncode != 0 or not output_path.is_file() or not summary_path.is_file():
        raise RuntimeError(f"Angle relief failed; see {log_path}")
    return out_gro, {
        "kind": "pre_em_angle_relief",
        "input_gro": gro_name,
        "output_gro": out_gro,
        "command": command,
        "topology": str(workdir / topology_name),
        "returncode": returncode,
        "summary": _read_json(summary_path),
        "summary_path": str(summary_path),
        "cycles_csv": str(workdir / cycles_name),
        "log": str(log_path),
    }


def _angle_relief_is_applicable(qc: dict[str, Any]) -> bool:
    bond = qc.get("bond", {})
    detect = qc.get("detect", {})
    angle = qc.get("angle", {})
    return bool(
        int(bond.get("missing_param_count", -1)) == 0
        and int(bond.get("fail_count", -1)) == 0
        and int(detect.get("piercing_count", -1)) == 0
        and int(angle.get("missing_params", -1)) == 0
        and int(angle.get("fail_count", 0)) > 0
    )


def _repair_to_pre_em_clean(
    workdir: Path,
    start_gro: str,
    initial_qc: dict[str, Any],
    prefix: str,
    jobs: int,
    ntomp: int,
    lammps_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    pbc_dimensions: str = "xy",
    target_box_height_nm: float | None = None,
    lammps_profile: str = "nve_limit",
    lammps_run_steps: int = 5000,
    lammps_ranks: int = 8,
    max_rounds: int = 8,
    parallel_dry2d_lammps: bool = False,
    ffnonbonded: str | Path | None = None,
    ffbonded: str | Path | None = None,
) -> tuple[str, dict[str, Any], list[dict[str, Any]]]:
    reference = _load_reference_cleanup_module()
    parallel_soft = pbc_dimensions == "xyz" or parallel_dry2d_lammps
    args = _reference_cleanup_args(
        jobs,
        ntomp,
        lammps_command=lammps_command,
        mpiexec_command=mpiexec_command,
        lammps_np=lammps_ranks if parallel_soft else 1,
        allow_serial_fallback=parallel_soft,
        pbc_dimensions=pbc_dimensions,
        target_box_height_nm=target_box_height_nm,
        lammps_profile=lammps_profile,
        lammps_run_steps=lammps_run_steps,
        max_rounds=max_rounds,
    )
    current_gro = start_gro
    current_qc = initial_qc
    audit_steps: list[dict[str, Any]] = []
    qc_kwargs = (
        {"ffnonbonded": ffnonbonded, "ffbonded": ffbonded}
        if ffnonbonded is not None or ffbonded is not None
        else {}
    )

    for relief_round in range(PRE_EM_ANGLE_RELIEF_MAX_ROUNDS + 1):
        cleanup_prefix = (
            prefix
            if relief_round == 0
            else f"{prefix}_angle_restart{relief_round}"
        )
        with _legacy_cleanup_topology(workdir):
            current_gro, reference_qc, reference_steps = (
                reference.cleanup_to_soft_clean(
                    workdir,
                    current_gro,
                    cleanup_prefix,
                    args,
                    initial_qc=current_qc,
                )
            )
        audit_steps.extend(reference_steps)
        current_qc = _qc(
            workdir,
            current_gro,
            f"{cleanup_prefix}_crosspargen_full_qc",
            jobs,
            **qc_kwargs,
        )
        audit_steps.append(
            {
                "kind": "crosspargen_full_geometry_qc",
                "input_gro": current_gro,
                "reference_qc": reference_qc,
                "qc": current_qc,
                "accepted": bool(current_qc.get("accepted_geometry")),
            }
        )
        if current_qc.get("accepted_geometry"):
            break
        if (
            relief_round >= PRE_EM_ANGLE_RELIEF_MAX_ROUNDS
            or not _angle_relief_is_applicable(current_qc)
        ):
            break

        relieved_gro, relief_audit = _run_pre_em_angle_relief(
            workdir,
            current_gro,
            f"{prefix}_angle_round{relief_round + 1}",
        )
        relieved_qc = _qc(
            workdir,
            relieved_gro,
            f"{prefix}_angle_round{relief_round + 1}_full_qc",
            jobs,
            **qc_kwargs,
        )
        relief_audit["qc"] = relieved_qc
        relief_audit["accepted"] = bool(relieved_qc.get("accepted_geometry"))
        audit_steps.append(relief_audit)
        current_gro = relieved_gro
        current_qc = relieved_qc
        if current_qc.get("accepted_geometry"):
            break

    return current_gro, current_qc, audit_steps


def _run_bulk3d_soft_npt_after_clean(
    workdir: Path,
    start_gro: str,
    prefix: str,
    jobs: int,
    ntomp: int,
    *,
    lammps_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_np: int = 8,
    run_steps: int = 100000,
) -> tuple[str, dict[str, Any], dict[str, Any]]:
    """Run the guarded high-temperature soft-NPT bulk stress release.

    This stage is deliberately separate from geometric cleanup.  It refuses
    to start until the full CrossParGen bond/angle/piercing gate is clean, so LAMMPS
    never receives the long bonds that can trigger a communication failure.
    """
    initial_qc = _qc(workdir, start_gro, f"{prefix}_pre_npt_qc", jobs)
    if not initial_qc.get("accepted_geometry"):
        return start_gro, initial_qc, {
            "executed": False,
            "accepted": False,
            "blocker": "bulk3d_soft_npt_requires_clean_input_geometry",
            "input_gro": start_gro,
            "input_qc": initial_qc,
        }

    reference = _load_reference_cleanup_module()
    args = _reference_cleanup_args(
        jobs,
        ntomp,
        lammps_command=lammps_command,
        mpiexec_command=mpiexec_command,
        lammps_np=lammps_np,
        allow_serial_fallback=True,
        pbc_dimensions="xyz",
        target_box_height_nm=None,
        lammps_profile="bulk3d_soft_npt",
        lammps_run_steps=run_steps,
    )
    with _legacy_cleanup_topology(workdir):
        npt_gro, npt_summary = reference.intermol_soft(
            workdir,
            start_gro,
            prefix,
            args,
        )
    npt_qc = _qc(workdir, npt_gro, f"{prefix}_post_npt_qc", jobs)
    final_gro = npt_gro
    final_qc = npt_qc
    post_npt_repair: list[dict[str, Any]] = []
    if not npt_qc.get("accepted_geometry"):
        final_gro, _reference_qc, post_npt_repair = _repair_to_pre_em_clean(
            workdir,
            npt_gro,
            npt_qc,
            f"{prefix}_post_npt_repair",
            jobs,
            ntomp,
            lammps_command,
            mpiexec_command,
            "xyz",
            None,
            "nve_limit",
            5000,
            lammps_ranks=lammps_np,
        )
        final_qc = _qc(workdir, final_gro, f"{prefix}_final_qc", jobs)

    accepted = bool(final_qc.get("accepted_geometry"))
    return final_gro, final_qc, {
        "executed": True,
        "accepted": accepted,
        "trigger": "first_real_opls_em_geometry_or_force_failure",
        "input_gro": start_gro,
        "input_qc": initial_qc,
        "npt_gro": npt_gro,
        "npt_qc": npt_qc,
        "final_gro": final_gro,
        "final_qc": final_qc,
        "post_npt_repair": post_npt_repair,
        "lammps": npt_summary,
        "temperature_K": 1000.0,
        "pressure_bar": 100.0,
        "timestep_fs": 1.0,
        "npt_steps": run_steps,
        "npt_time_ps": run_steps * 0.001,
        "lammps_np": lammps_np,
        "pbc": "xyz",
        "walls": False,
    }


def _run_lbfgs(
    workdir: Path,
    gro: str,
    prefix: str,
    gmx_executable: str,
    ntomp: int,
    request_gpu: bool,
    mdp_text: str | None = None,
) -> tuple[str, dict[str, Any]]:
    mdp = workdir / f"{prefix}.mdp"
    effective_mdp = mdp_text or LBFGS_MDP
    mdp.write_text(effective_mdp, encoding="utf-8")
    wall_contract = preflight_gromacs_wall_contract(
        workdir / "topol.top",
        mdp,
        audit_path=workdir / f"{prefix}_gromacs_wall_preflight.json",
        stage=prefix,
    )
    vdw_match = re.search(r"^\s*vdwtype\s*=\s*(\S+)", effective_mdp, re.MULTILINE | re.IGNORECASE)
    coulomb_match = re.search(
        r"^\s*coulombtype\s*=\s*(\S+)", effective_mdp, re.MULTILINE | re.IGNORECASE
    )
    emtol_match = re.search(
        r"^\s*emtol\s*=\s*([0-9.eE+-]+)", effective_mdp, re.MULTILINE | re.IGNORECASE
    )
    optimization_target = float(emtol_match.group(1)) if emtol_match else 100.0
    nonbonded_method = {
        "coulombtype": coulomb_match.group(1) if coulomb_match else None,
        "vdwtype": vdw_match.group(1) if vdw_match else None,
    }
    pbc_match = re.search(
        r"^\s*pbc\s*=\s*(\S+)", effective_mdp, re.MULTILINE | re.IGNORECASE
    )
    grompp_command = [
        gmx_executable,
        "grompp",
        "-f",
        mdp.name,
        "-c",
        gro,
        "-p",
        "topol.top",
        "-o",
        f"{prefix}.tpr",
        "-po",
        f"{prefix}_processed.mdp",
        "-maxwarn",
        "2",
    ]
    grompp_log = workdir / f"{prefix}.grompp.log"
    grompp_returncode = _run_logged(grompp_command, workdir, grompp_log)
    if grompp_returncode != 0:
        return f"{prefix}.gro", {
            "lbfgs_ok": False,
            "maximum_force": None,
            "grompp_returncode": grompp_returncode,
            "grompp_command": grompp_command,
            "grompp_log": str(grompp_log),
            "gpu_requested": request_gpu,
            "gpu_used": False,
            "nonbonded_method": nonbonded_method,
            "optimization_target": optimization_target,
            "gromacs_wall_contract": wall_contract,
        }

    mdrun_command = [
        gmx_executable,
        "mdrun",
        "-deffnm",
        prefix,
        "-ntmpi",
        "1",
        "-ntomp",
        str(ntomp),
        "-pin",
        "off",
    ]
    if request_gpu:
        mdrun_command.extend(["-nb", "gpu", "-pme", "cpu", "-bonded", "cpu", "-gpu_id", "0"])
    mdrun_log = workdir / f"{prefix}.mdrun.stdout"
    mdrun_returncode = _run_logged(mdrun_command, workdir, mdrun_log)
    engine_log = workdir / f"{prefix}.log"
    text = engine_log.read_text(encoding="utf-8", errors="replace") if engine_log.is_file() else ""
    stdout_text = mdrun_log.read_text(encoding="utf-8", errors="replace")
    force_match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)", text)
    maximum_force = float(force_match.group(1)) if force_match else None
    gpu_used = bool(
        request_gpu
        and re.search(r"GPU|CUDA|device #?0", text + "\n" + stdout_text, re.IGNORECASE)
        and "will not be used" not in (text + "\n" + stdout_text).lower()
    )
    lbfgs_ok = (
        mdrun_returncode == 0
        and maximum_force is not None
        and maximum_force < 500.0
        and "Fatal error" not in text
        and "not finite" not in text
    )
    return f"{prefix}.gro", {
        "lbfgs_ok": lbfgs_ok,
        "maximum_force": maximum_force,
        "optimization_target_reached": (
            maximum_force is not None and maximum_force < optimization_target
        ),
        "optimization_target": optimization_target,
        "hard_acceptance_limit": 500.0,
        "grompp_returncode": grompp_returncode,
        "mdrun_returncode": mdrun_returncode,
        "grompp_command": grompp_command,
        "mdrun_command": mdrun_command,
        "grompp_log": str(grompp_log),
        "mdrun_stdout": str(mdrun_log),
        "engine_log": str(engine_log),
        "gpu_requested": request_gpu,
        "gpu_used": gpu_used,
        "nonbonded_method": nonbonded_method,
        "ntmpi": 1,
        "ntomp": ntomp,
        "constraints": "none",
        "pbc": pbc_match.group(1) if pbc_match else None,
        "gromacs_wall_contract": wall_contract,
    }


def _run_steep(
    workdir: Path,
    gro: str,
    prefix: str,
    gmx_executable: str,
    ntomp: int,
    request_gpu: bool,
    mdp_text: str | None = None,
) -> tuple[str, dict[str, Any]]:
    mdp = workdir / f"{prefix}.mdp"
    effective_mdp = mdp_text or STEEP_MDP
    mdp.write_text(effective_mdp, encoding="utf-8")
    wall_contract = preflight_gromacs_wall_contract(
        workdir / "topol.top",
        mdp,
        audit_path=workdir / f"{prefix}_gromacs_wall_preflight.json",
        stage=prefix,
    )
    pbc_match = re.search(
        r"^\s*pbc\s*=\s*(\S+)", effective_mdp, re.MULTILINE | re.IGNORECASE
    )
    grompp_command = [
        gmx_executable,
        "grompp",
        "-f",
        mdp.name,
        "-c",
        gro,
        "-p",
        "topol.top",
        "-o",
        f"{prefix}.tpr",
        "-po",
        f"{prefix}_processed.mdp",
        "-maxwarn",
        "2",
    ]
    grompp_log = workdir / f"{prefix}.grompp.log"
    grompp_returncode = _run_logged(grompp_command, workdir, grompp_log)
    if grompp_returncode != 0:
        return f"{prefix}.gro", {
            "steep_ok": False,
            "maximum_force": None,
            "grompp_returncode": grompp_returncode,
            "grompp_command": grompp_command,
            "grompp_log": str(grompp_log),
            "gpu_requested": request_gpu,
            "gpu_used": False,
            "gromacs_wall_contract": wall_contract,
        }

    mdrun_command = [
        gmx_executable,
        "mdrun",
        "-deffnm",
        prefix,
        "-ntmpi",
        "1",
        "-ntomp",
        str(ntomp),
        "-pin",
        "off",
    ]
    if request_gpu:
        mdrun_command.extend(["-nb", "gpu", "-pme", "cpu", "-bonded", "cpu", "-gpu_id", "0"])
    mdrun_log = workdir / f"{prefix}.mdrun.stdout"
    mdrun_returncode = _run_logged(mdrun_command, workdir, mdrun_log)
    engine_log = workdir / f"{prefix}.log"
    text = engine_log.read_text(encoding="utf-8", errors="replace") if engine_log.is_file() else ""
    stdout_text = mdrun_log.read_text(encoding="utf-8", errors="replace")
    force_match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)", text + "\n" + stdout_text)
    maximum_force = float(force_match.group(1)) if force_match else None
    gpu_used = bool(
        re.search(r"GPU|CUDA|device #?0", text + "\n" + stdout_text, re.IGNORECASE)
        and "will not be used" not in (text + "\n" + stdout_text).lower()
    )
    steep_ok = (
        mdrun_returncode == 0
        and maximum_force is not None
        and maximum_force < 500.0
        and "Fatal error" not in text
        and "not finite" not in text
    )
    return f"{prefix}.gro", {
        "steep_ok": steep_ok,
        "maximum_force": maximum_force,
        "optimization_target_reached": steep_ok,
        "hard_acceptance_limit": 500.0,
        "grompp_returncode": grompp_returncode,
        "mdrun_returncode": mdrun_returncode,
        "grompp_command": grompp_command,
        "mdrun_command": mdrun_command,
        "grompp_log": str(grompp_log),
        "mdrun_stdout": str(mdrun_log),
        "engine_log": str(engine_log),
        "gpu_requested": request_gpu,
        "gpu_used": gpu_used,
        "ntmpi": 1,
        "ntomp": ntomp,
        "constraints": "none",
        "pbc": pbc_match.group(1) if pbc_match else None,
        "gromacs_wall_contract": wall_contract,
    }


def _write_cleanup_csv(path: Path, summary: dict[str, Any]) -> None:
    initial = summary["initial_qc"]
    final = summary.get("final_qc") or {"bond": {}, "detect": {}}
    row = {
        "accepted": summary["accepted"],
        "start_gro": summary["start_gro"],
        "initial_bond_fail": initial["bond"].get("fail_count"),
        "initial_piercing": initial["detect"].get("piercing_count"),
        "repair_rounds": len(summary["repair_attempts"]),
        "soft_stage_executed": summary["soft_stage_executed"],
        "pre_em_gro": summary["pre_em_gro"],
        "em_attempts": len(summary["em_attempts"]),
        "final_em_gro": summary["final_em_gro"],
        "fmax": summary["final_em"].get("maximum_force"),
        "gpu_requested": summary["final_em"].get("gpu_requested"),
        "gpu_used": summary["final_em"].get("gpu_used"),
        "missing_params": final["bond"].get("missing_param_count"),
        "bond_fail_count": final["bond"].get("fail_count"),
        "piercing_count": final["detect"].get("piercing_count"),
        "angle_missing_params": final.get("angle", {}).get("missing_params"),
        "angle_warn_count": final.get("angle", {}).get("warn_count"),
        "angle_fail_count": final.get("angle", {}).get("fail_count"),
        "angle_max_abs_delta_deg": final.get("angle", {}).get("max_abs_delta_deg"),
        "planarity_failure_count": final.get("planarity", {}).get("failure_count"),
        "planarity_max_out_of_plane_A": final.get("planarity", {}).get(
            "maximum_out_of_plane_distance_A"
        ),
    }
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)


def run_pe_aromatic_cleanup(
    package_dir: Path,
    gmx_executable: str = "gmx",
    jobs: int = 32,
    ntomp: int = 8,
    request_gpu: bool = True,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    workdir = package_dir / "target_10x150_x120"
    topology_audit = _read_json(package_dir / "pdb2gmx_special_bond_check.json")
    if not topology_audit.get("success"):
        raise ValueError("pdb2gmx/runtime topology gate is not successful")

    initial_qc = _qc(workdir, "conf.gro", "cleanup_initial", jobs)
    pre_em_gro = "conf.gro"
    pre_em_qc = initial_qc
    repair_attempts: list[dict[str, Any]] = []
    if not initial_qc["accepted_geometry"]:
        pre_em_gro, pre_em_qc, repair_attempts = _repair_to_pre_em_clean(
            workdir,
            "conf.gro",
            initial_qc,
            "cleanup_repair",
            jobs,
            ntomp,
        )

    em_attempts: list[dict[str, Any]] = []
    current_gro = pre_em_gro
    final_qc: dict[str, Any] | None = None
    final_em: dict[str, Any] = {}
    final_em_gro = ""
    for attempt in range(1, 4):
        em_prefix = "final_lbfgs" if attempt == 1 else f"final_lbfgs_retry{attempt - 1}"
        final_em_gro, final_em = _run_lbfgs(
            workdir,
            current_gro,
            em_prefix,
            gmx_executable,
            ntomp,
            request_gpu,
        )
        if (workdir / final_em_gro).is_file():
            final_qc = _qc(workdir, final_em_gro, f"{em_prefix}_qc", jobs)
        accepted = bool(final_em.get("lbfgs_ok")) and final_qc is not None and final_qc["accepted_geometry"]
        em_attempts.append(
            {
                "attempt": attempt,
                "input_gro": current_gro,
                "output_gro": final_em_gro,
                "em": final_em,
                "qc": final_qc,
                "accepted": accepted,
            }
        )
        if accepted or final_qc is None:
            break
        current_gro, _repaired_qc, recovery = _repair_to_pre_em_clean(
            workdir,
            final_em_gro,
            final_qc,
            f"cleanup_em_retry{attempt}",
            jobs,
            ntomp,
        )
        repair_attempts.extend(recovery)

    final_bond = final_qc.get("bond", {}) if final_qc else {}
    final_detect = final_qc.get("detect", {}) if final_qc else {}
    final_angle = final_qc.get("angle", {}) if final_qc else {}
    final_planarity = final_qc.get("planarity", {}) if final_qc else {}
    accepted = (
        bool(final_em.get("lbfgs_ok"))
        and final_em.get("maximum_force") is not None
        and float(final_em["maximum_force"]) < 500.0
        and int(final_bond.get("missing_param_count", -1)) == 0
        and int(final_bond.get("fail_count", -1)) == 0
        and int(final_detect.get("piercing_count", -1)) == 0
        and int(final_angle.get("missing_params", -1)) == 0
        and int(final_angle.get("fail_count", -1)) == 0
        and int(final_planarity.get("failure_count", -1)) == 0
    )
    summary = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_latest_cleanup_loop",
        "accepted": accepted,
        "algorithm": [
            "QC current structure",
            "push/mend pierced rings when diagnosed",
            "InterMol-backed LAMMPS soft cleanup when geometry is not clean",
            "bond-length and all-bonds piercing QC",
            "guided recovery retry for residual defects",
            "unconstrained 3D GROMACS L-BFGS ordinary EM",
            "final bond-length and all-bonds piercing QC",
        ],
        "reference_50_of_50": str(
            PROJECT_ROOT
            / "xlink50_pushout_intermol_20260711"
            / "pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50_audit.json"
        ),
        "start_gro": "conf.gro",
        "initial_qc": initial_qc,
        "soft_stage_executed": bool(repair_attempts),
        "soft_stage_skip_reason": "initial bond/piercing QC was clean" if not repair_attempts else None,
        "repair_attempts": repair_attempts,
        "pre_em_gro": pre_em_gro,
        "pre_em_qc": pre_em_qc,
        "em_attempts": em_attempts,
        "final_em_gro": final_em_gro,
        "final_em": final_em,
        "final_qc": final_qc,
        "acceptance": {
            "missing_params": final_bond.get("missing_param_count"),
            "bond_fail_count": final_bond.get("fail_count"),
            "piercing_count": final_detect.get("piercing_count"),
            "Fmax": final_em.get("maximum_force"),
            "Fmax_limit": 500.0,
            "optimization_target_Fmax": 100.0,
            "angle_missing_params": final_angle.get("missing_params"),
            "angle_warn_count": final_angle.get("warn_count"),
            "angle_fail_count": final_angle.get("fail_count"),
            "angle_max_abs_delta_deg": final_angle.get("max_abs_delta_deg"),
            "planarity_failure_count": final_planarity.get("failure_count"),
            "planarity_max_out_of_plane_A": final_planarity.get(
                "maximum_out_of_plane_distance_A"
            ),
        },
    }
    write_json(package_dir / "cleanup_loop_audit.json", summary)
    _write_cleanup_csv(package_dir / "cleanup_loop_summary.csv", summary)
    final_record = {
        "created_at": utc_timestamp(),
        "accepted": accepted,
        "final_structure": str(workdir / final_em_gro),
        "missing_params": final_bond.get("missing_param_count"),
        "bond_fail_count": final_bond.get("fail_count"),
        "piercing_count": final_detect.get("piercing_count"),
        "Fmax": final_em.get("maximum_force"),
        "Fmax_limit": 500.0,
        "optimization_target_Fmax": 100.0,
        "lbfgs_ok": final_em.get("lbfgs_ok"),
        "angle_missing_params": final_angle.get("missing_params"),
        "angle_warn_count": final_angle.get("warn_count"),
        "angle_fail_count": final_angle.get("fail_count"),
        "angle_max_abs_delta_deg": final_angle.get("max_abs_delta_deg"),
        "planarity_failure_count": final_planarity.get("failure_count"),
        "planarity_max_out_of_plane_A": final_planarity.get(
            "maximum_out_of_plane_distance_A"
        ),
        "gpu_requested": final_em.get("gpu_requested"),
        "gpu_used": final_em.get("gpu_used"),
        "cleanup_audit": str(package_dir / "cleanup_loop_audit.json"),
    }
    write_json(package_dir / "final_qc.json", final_record)
    return summary
