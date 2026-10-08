#!/usr/bin/env python3
"""Experimental ring alignment plus InterMol-backed LAMMPS soft loop.

This script is intentionally separate from the accepted production cleanup
workflow.  It tests whether InterMol-converted bonded terms make the
ring-alignment + soft-relax loop more faithful than the earlier simplified
LAMMPS converter.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from run_post_xlink_geometry_pipeline import (
    ROOT,
    default_lammps_command,
    final_qc,
    lammps_subprocess_env,
    run_lbfgs,
)
from crosspargen.fixed_z_box import (
    dry2d_lammps_wall_fix_block,
    enforce_fixed_z_gro,
    enforce_fixed_z_lammps_data,
    enforce_nonperiodic_z_lammps_input,
)
from crosspargen.audit import utc_timestamp, write_json
from crosspargen.lammps_mpi_affinity import (
    AFFINITY_FAILURE_RETURN_CODE,
    build_lammps_cpu_mpi_command,
    lammps_stage_environment,
    run_rank_affinity_logged,
)

from bond_length_param_qc import parse_gro, parse_topology


def cpu_bound_command(cmd: list[str]) -> list[str]:
    cpuset = os.environ.get("XPOLY_CPUSET", "").strip()
    if not cpuset or cmd[:2] == ["taskset", "-c"]:
        return cmd
    return ["taskset", "-c", cpuset] + cmd


def run_logged(
    cmd: list[str],
    cwd: Path,
    log_name: str,
    env: dict[str, str] | None = None,
    allow_codes: set[int] | None = None,
) -> int:
    allow_codes = allow_codes or {0}
    run_cmd = cpu_bound_command(cmd)
    print("RUN", " ".join(run_cmd), flush=True)
    with (cwd / log_name).open("w", encoding="utf-8") as handle:
        proc = subprocess.run(run_cmd, cwd=cwd, env=env, text=True, stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode not in allow_codes:
        raise RuntimeError(f"command failed returncode={proc.returncode}: {' '.join(run_cmd)}")
    return proc.returncode


def included_path(parent: Path, raw: str) -> Path | None:
    match = re.match(r'\s*#include\s+"([^"]+)"', raw)
    if not match:
        return None
    return (parent.parent / match.group(1)).resolve()


def read_top_defaults(top_path: Path, seen: set[Path] | None = None) -> list[str]:
    seen = seen or set()
    top_path = top_path.resolve()
    if top_path in seen:
        return []
    seen.add(top_path)
    section = None
    rows: list[str] = []
    with top_path.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            inc = included_path(top_path, raw)
            if inc is not None and inc.exists():
                rows.extend(read_top_defaults(inc, seen))
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section == "defaults":
                rows.append(line)
    return rows


def require_usable_topology(sample_dir: Path) -> None:
    top = sample_dir / "topol.top"
    if not top.exists():
        raise FileNotFoundError(top)
    defaults = read_top_defaults(top)
    if not defaults:
        raise RuntimeError("topol.top has no [ defaults ] row; InterMol often fails in this case")
    first = defaults[0].split()
    if len(first) < 5:
        raise RuntimeError(f"topol.top [ defaults ] row has too few fields for InterMol: {defaults[0]!r}")


def default_intermol_python() -> str:
    configured = os.environ.get("XPOLY_INTERMOL_PYTHON")
    if configured:
        return configured
    conda_python = Path("/home/terry/Desktop/Software/miniconda3/bin/python")
    if conda_python.exists():
        return str(conda_python)
    return sys.executable


def intermol_subprocess_env(intermol_python: str) -> dict[str, str]:
    env = os.environ.copy()
    # GROMACS module environments can inject EasyBuild PYTHONPATH entries that
    # break the conda Python where InterMol is installed.
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    py_bin = str(Path(intermol_python).resolve().parent)
    env["PATH"] = py_bin + os.pathsep + env.get("PATH", "")
    return env


def ring_align(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    out_gro = f"{prefix}_aligned.gro"
    summary = f"{prefix}_align.json"
    run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "experimental_align_ring_piercing.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out_gro,
            "--summary",
            summary,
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
            str(args.edge_tol_a),
            "--jobs",
            str(args.jobs),
            "--rounds",
            str(args.align_rounds),
            "--max-events",
            str(args.max_events),
            "--neighbor-depth",
            str(args.neighbor_depth),
            "--max-rotation-deg",
            str(args.max_rotation_deg),
            "--rotation-fraction",
            str(args.rotation_fraction),
        ],
        workdir,
        f"{prefix}_align.stdout",
    )
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def z_safe(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> str:
    if getattr(args, "pbc_dimensions", "xy") == "xyz":
        # Fully periodic bulk coordinates may legitimately straddle z.  Expanding
        # the z box to enclose an unwrapped bonded image changes the bulk density
        # and breaks the periodic-box contract.
        return gro
    out_gro = f"{prefix}_zsafe.gro"
    fixed_height = getattr(args, "fixed_z_box_height_nm", None)
    if fixed_height is not None:
        enforce_fixed_z_gro(
            workdir / gro,
            workdir / out_gro,
            target_height_nm=float(fixed_height),
        )
        return out_gro
    run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "adjust_gro_z_simple.py"),
            gro,
            out_gro,
            "--margin-a",
            str(args.z_margin_a),
        ],
        workdir,
        f"{prefix}_zsafe.stdout",
    )
    return out_gro


def local_bond_repair(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict | None]:
    if not getattr(args, "pre_lammps_local_bond_repair", False):
        return gro, None
    out_gro = f"{prefix}_local_bond_repaired.gro"
    summary = f"{prefix}_local_bond_repaired.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "repair_local_bonded_geometry.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        "topol.top",
        "--out",
        out_gro,
        "--summary",
        summary,
        "--trigger-a",
        str(args.local_bond_repair_trigger_a),
        "--direct-trigger-a",
        str(args.local_bond_repair_direct_trigger_a),
        "--pbc-dimensions",
        str(getattr(args, "pbc_dimensions", "xy")),
        "--fail-delta-a",
        str(args.local_bond_repair_fail_delta_a),
        "--max-component-atoms",
        str(args.local_bond_repair_max_component_atoms),
        "--max-step-a",
        str(args.local_bond_repair_max_step_a),
        "--max-cycles",
        str(args.local_bond_repair_max_cycles),
        "--max-events-per-cycle",
        str(args.local_bond_repair_max_events_per_cycle),
    ]
    run_logged(cmd, workdir, f"{prefix}_local_bond_repair.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def bonded_image_repair(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict | None]:
    if not getattr(args, "pre_lammps_bonded_image_repair", False):
        return gro, None
    out_gro = f"{prefix}_bonded_image_repaired.gro"
    summary = f"{prefix}_bonded_image_repaired.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "repair_bonded_images.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        "topol.top",
        "--out",
        out_gro,
        "--summary",
        summary,
        "--warn-a",
        str(getattr(args, "bonded_image_repair_warn_a", 3.0)),
        "--wrap-axes",
        str(getattr(args, "bonded_image_repair_wrap_axes", "xy")),
    ]
    run_logged(cmd, workdir, f"{prefix}_bonded_image_repair.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def extract_lammps_style_lines(input_path: Path) -> dict[str, str]:
    keep_prefixes = (
        "bond_style",
        "angle_style",
        "dihedral_style",
        "improper_style",
        "special_bonds",
    )
    styles: dict[str, str] = {}
    for raw in input_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        key = line.split(None, 1)[0]
        if key in keep_prefixes:
            styles[key] = line
    return styles


def adjust_lammps_z_bounds_strict(data_path: Path, margin_a: float = 3.0) -> dict[str, float]:
    """Match the 20260702 post-conversion z-bound fix for LAMMPS data files."""
    lines = data_path.read_text(encoding="utf-8", errors="replace").splitlines()
    zline_idx = None
    atoms_idx = None
    next_section_idx = len(lines)
    section_names = {"Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"}
    for idx, raw in enumerate(lines):
        if re.match(
            r"^\s*[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+zlo\s+zhi\b",
            raw,
            flags=re.IGNORECASE,
        ):
            zline_idx = idx
        if raw.strip() == "Atoms":
            atoms_idx = idx
        elif atoms_idx is not None and idx > atoms_idx and raw.strip() in section_names:
            next_section_idx = idx
            break
    if zline_idx is None:
        raise RuntimeError(f"{data_path} has no zlo zhi line")
    if atoms_idx is None:
        raise RuntimeError(f"{data_path} has no Atoms section")

    z_values: list[float] = []
    for raw in lines[atoms_idx + 2 : next_section_idx]:
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        fields = raw.split()
        if len(fields) < 7:
            continue
        z_values.append(float(fields[6]))
    if not z_values:
        raise RuntimeError(f"{data_path} has no atom z coordinates")

    z_min = min(z_values)
    z_max = max(z_values)
    zlo_new = z_min - margin_a
    zhi_new = z_max + margin_a
    lines[zline_idx] = re.sub(
        r"^(\s*)[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?(\s+)[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?(\s+zlo\s+zhi\b.*)$",
        rf"\g<1>{zlo_new:.6f}\g<2>{zhi_new:.6f}\g<3>",
        lines[zline_idx],
        flags=re.IGNORECASE,
    )
    data_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "z_min_a": z_min,
        "z_max_a": z_max,
        "zlo_a": zlo_new,
        "zhi_a": zhi_new,
        "margin_a": margin_a,
    }


def write_intermol_soft_input(
    path: Path,
    data_file: str,
    intermol_input: Path,
    profile: str,
    run_steps: int,
    soft_a: float,
    soft_cutoff_a: float,
    with_walls: bool,
    comm_cutoff_a: float,
) -> dict[str, str]:
    styles = extract_lammps_style_lines(intermol_input)
    required = ("bond_style", "angle_style", "dihedral_style")
    missing = [key for key in required if key not in styles]
    if missing:
        raise RuntimeError(f"InterMol input lacks required style lines: {', '.join(missing)}")
    improper = styles.get("improper_style", "")
    special = styles.get("special_bonds", "special_bonds lj/coul 0.0 0.0 0.5")
    force_walls = with_walls or profile.startswith("production_20260702")
    wall_block = ""
    if force_walls:
        wall_block = "\n" + dry2d_lammps_wall_fix_block()
    if profile in {
        "production_20260702",
        "production_20260702_min",
        "production_20260702_npt",
        "bulk3d_soft_npt",
        "xy_min",
    }:
        if profile == "production_20260702_min":
            stage_block = """min_style cg
minimize 1e-8 1e-8 10000 10000

write_data soft_min.data
"""
        elif profile == "production_20260702_npt":
            stage_block = f"""min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min_after_repair.data

timestep       1.0
velocity       all create 1000.0 4928459
fix            1 all npt temp 1000.0 1000.0 100 x 1.0 1.0 1000 y 1.0 1.0 1000 couple xy
run            {run_steps}
unfix          1
write_data     npt.final.data

min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min.lammps-data
"""
        elif profile == "bulk3d_soft_npt":
            stage_block = f"""min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min_before_bulk_npt.data

# A displacement-limited thermalization prevents a repaired local geometry
# from receiving one unconstrained high-temperature kick.  The following
# fully periodic isotropic NPT stage releases collective stress in a 3D
# crosslinked network.  LAMMPS real units use atm; 98.6923 atm = 100 bar,
# matching the subsequent GROMACS bulk annealing pressure.
timestep       1.0
velocity       all create 300.0 4928459
fix            bulk_warm all nve/limit 0.05
fix            bulk_heat all langevin 300.0 1000.0 100.0 928459 zero yes
run            5000
unfix          bulk_heat
unfix          bulk_warm
velocity       all scale 1000.0

fix            bulk_npt all npt temp 1000.0 1000.0 100.0 iso 98.6923 98.6923 1000.0 drag 2.0
run            {run_steps}
unfix          bulk_npt
write_data     bulk_soft_npt.final.data

min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min.lammps-data
"""
        elif profile == "xy_min":
            stage_block = """# Guarded xy-isotropic box relaxation.  The soft-pair
# pressure is only a geometric preconditioner, so limit each box update and
# follow it with a fixed-box minimization.  The z box length is never relaxed.
fix relaxbox all box/relax x 1.0 y 1.0 couple xy vmax 0.00001
min_style cg
minimize 1e-8 1e-8 200 200
unfix relaxbox

min_style cg
minimize 1e-8 1e-8 10000 10000

write_data soft_xy_min.lammps-data
write_data soft_min.lammps-data
"""
        else:
            stage_block = f"""min_style cg
minimize 1e-8 1e-8 10000 10000

write_data soft_min.data

timestep       1.0
velocity       all create 1000.0 4928459
fix            1 all npt temp 1000.0 1000.0 100 x 1.0 1.0 1000 y 1.0 1.0 1000 couple xy
run            {run_steps}
unfix          1
write_data     npt.final.data

min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min.lammps-data
"""
        text = f"""units real
atom_style full
dimension 3
boundary p p p
comm_modify cutoff {comm_cutoff_a:.6g}

{styles["bond_style"]}
{styles["angle_style"]}
{styles["dihedral_style"]}
{improper}
{special}

read_data {data_file}

pair_style soft {soft_cutoff_a:.6g}
pair_coeff * * {soft_a:.6g}
{wall_block}
thermo 50
thermo_style custom step time temp ebond eangle edihed eimp epair pe
dump 1 all atom 1000 soft_min.lammpstrj

{stage_block}
"""
        path.write_text(text, encoding="utf-8")
        return styles
    if profile != "nve_limit":
        raise RuntimeError(f"unknown InterMol soft profile: {profile}")
    text = f"""units real
atom_style full
dimension 3
boundary p p p
comm_modify cutoff {comm_cutoff_a:.6g}

{styles["bond_style"]}
{styles["angle_style"]}
{styles["dihedral_style"]}
{improper}
{special}

read_data {data_file}

pair_style soft {soft_cutoff_a:.6g}
pair_coeff * * {soft_a:.6g}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
{wall_block}
thermo 50
thermo_style custom step temp ebond eangle edihed eimp epair pe press lx ly lz
dump softdump all atom 500 soft_min.lammpstrj

min_style cg
minimize 1e-8 1e-8 10000 10000

velocity all create 300.0 4928459
fix relax all nve/limit 0.05
run {run_steps}
unfix relax

min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min.lammps-data
"""
    path.write_text(text, encoding="utf-8")
    return styles


def derive_comm_cutoff(
    workdir: Path,
    gro: str,
    *,
    pbc_dimensions: str,
    minimum_a: float = 10.0,
    bonded_span_bonds: int = 3,
    margin_a: float = 2.0,
) -> dict[str, float | int | str]:
    """Derive a conservative communication cutoff from repaired bond extents."""
    atoms, box_nm = parse_gro(workdir / gro)
    _top_atoms, bonds = parse_topology(workdir / "topol.top")
    periodic = set(pbc_dimensions)
    maximum_bond_nm = 0.0
    maximum_pair = ""
    for ai, aj, _b0, _kb in bonds:
        if ai not in atoms or aj not in atoms:
            continue
        delta = []
        for axis, (left, right, box) in enumerate(
            zip(atoms[ai].xyz_nm, atoms[aj].xyz_nm, box_nm)
        ):
            value = left - right
            if "xyz"[axis] in periodic and box > 0.0:
                value -= box * round(value / box)
            delta.append(value)
        distance_nm = math.sqrt(sum(value * value for value in delta))
        if distance_nm > maximum_bond_nm:
            maximum_bond_nm = distance_nm
            maximum_pair = f"{ai}-{aj}"
    maximum_bond_a = maximum_bond_nm * 10.0
    derived_a = max(
        float(minimum_a),
        float(bonded_span_bonds) * maximum_bond_a + float(margin_a),
    )
    return {
        "policy": "max(minimum, bonded_span_bonds * maximum_periodic_bond + margin)",
        "pbc_dimensions": pbc_dimensions,
        "maximum_periodic_bond_A": maximum_bond_a,
        "maximum_bond_pair": maximum_pair,
        "bonded_span_bonds": int(bonded_span_bonds),
        "margin_A": float(margin_a),
        "minimum_A": float(minimum_a),
        "comm_cutoff_A": derived_a,
    }


def run_lammps_with_mpi_fallback(
    *,
    lammps_command: str,
    input_name: str,
    workdir: Path,
    log_prefix: str,
    env: dict[str, str],
    mpiexec_command: str,
    lammps_np: int,
    allow_serial_fallback: bool,
) -> dict[str, object]:
    serial_cmd = [lammps_command, "-in", input_name]
    if lammps_np <= 1:
        run_logged(serial_cmd, workdir, f"{log_prefix}_serial.stdout", env=env)
        return {
            "success": True,
            "requested_np": lammps_np,
            "used_np": 1,
            "mpi_affinity_required": False,
            "mpi_affinity_passed": None,
            "mpi_lammps_success": None,
            "serial_fallback": False,
            "serial_fallback_reason": None,
        }

    safe_prefix = re.sub(r"[^A-Za-z0-9_.-]+", "_", log_prefix).strip("._")
    attempt = 1
    while True:
        attempt_label = (
            f"{safe_prefix}_mpi_affinity"
            if attempt == 1
            else f"{safe_prefix}_mpi_affinity_attempt_{attempt:03d}"
        )
        affinity_dir = workdir / attempt_label
        audit_path = workdir / f"{attempt_label}_audit.json"
        if not affinity_dir.exists() and not audit_path.exists():
            break
        attempt += 1

    execution_audit: dict[str, object] = {
        "created_at": utc_timestamp(),
        "phase": "pe_cc_smoke_lammps_mpi_with_serial_fallback",
        "log_prefix": log_prefix,
        "input_name": input_name,
        "success": False,
        "requested_np": lammps_np,
        "used_np": None,
        "mpi_affinity_required": True,
        "mpi_affinity_passed": False,
        "mpi_lammps_success": False,
        "serial_fallback": False,
        "serial_fallback_reason": None,
        "serial_fallback_success": None,
        "serial_fallback_blocked": False,
        "affinity_audit_dir": str(affinity_dir),
        "audit_path": str(audit_path),
    }
    try:
        mpi_cmd, affinity_plan = build_lammps_cpu_mpi_command(
            mpiexec_command,
            lammps_np,
            serial_cmd,
        )
    except (OSError, RuntimeError, ValueError) as error:
        execution_audit["resource_error"] = str(error)
        execution_audit["serial_fallback_reason"] = "mpi_affinity_planning_failed"
        execution_audit["serial_fallback_blocked"] = True
        write_json(audit_path, execution_audit)
        raise RuntimeError(
            "LAMMPS MPI affinity planning failed; serial fallback is forbidden "
            f"for resource errors: {error}. Inspect {audit_path}"
        ) from error

    mpi_env = lammps_stage_environment(
        env,
        affinity_plan=affinity_plan,
        affinity_dir=affinity_dir,
    )
    mpi_log = workdir / f"{attempt_label}.stdout"
    print("RUN", " ".join(mpi_cmd), flush=True)
    try:
        mpi_returncode, affinity_audit = run_rank_affinity_logged(
            mpi_cmd,
            workdir,
            mpi_log,
            mpi_env,
            affinity_plan,
            affinity_dir,
        )
    except OSError as error:
        execution_audit.update(
            {
                "mpi_command": mpi_cmd,
                "mpi_stdout": str(mpi_log),
                    "resource_error": str(error),
                    "serial_fallback_reason": "mpi_launcher_failed",
                    "serial_fallback_blocked": True,
            }
        )
        write_json(audit_path, execution_audit)
        raise RuntimeError(
            "LAMMPS MPI launcher failed before affinity validation; serial "
            f"fallback is forbidden for resource errors: {error}. "
            f"Inspect {audit_path}"
        ) from error

    affinity_passed = bool(affinity_audit.get("accepted"))
    mpi_success = affinity_passed and mpi_returncode == 0
    execution_audit.update(
        {
            "mpi_command": mpi_cmd,
            "mpi_stdout": str(mpi_log),
            "mpi_returncode": mpi_returncode,
            "mpi_affinity_plan": affinity_plan,
            "mpi_affinity": affinity_audit,
            "mpi_affinity_passed": affinity_passed,
            "mpi_lammps_success": mpi_success,
        }
    )
    if not affinity_passed or mpi_returncode == AFFINITY_FAILURE_RETURN_CODE:
        execution_audit["serial_fallback_reason"] = "mpi_affinity_validation_failed"
        execution_audit["serial_fallback_blocked"] = True
        write_json(audit_path, execution_audit)
        failures = "; ".join(affinity_audit.get("failures", []))
        raise RuntimeError(
            "LAMMPS MPI affinity validation failed; serial fallback is forbidden "
            f"for resource errors: {failures}. Inspect {audit_path}"
        )

    if mpi_returncode == 0:
        execution_audit["used_np"] = lammps_np
        execution_audit["success"] = True
        write_json(audit_path, execution_audit)
        return execution_audit

    mpi_error = (
        f"command failed returncode={mpi_returncode}: {' '.join(mpi_cmd)}"
    )
    execution_audit["mpi_error"] = mpi_error
    if not allow_serial_fallback:
        execution_audit["serial_fallback_reason"] = "mpi_lammps_runtime_failed"
        execution_audit["success"] = False
        write_json(audit_path, execution_audit)
        raise RuntimeError(mpi_error)

    execution_audit["serial_fallback"] = True
    execution_audit["serial_fallback_reason"] = "mpi_lammps_runtime_failed"
    try:
        run_logged(
            serial_cmd,
            workdir,
            f"{log_prefix}_serial_fallback.stdout",
            env=env,
        )
    except RuntimeError as error:
        execution_audit["used_np"] = 1
        execution_audit["serial_fallback_success"] = False
        execution_audit["serial_error"] = str(error)
        execution_audit["success"] = False
        write_json(audit_path, execution_audit)
        raise
    execution_audit["used_np"] = 1
    execution_audit["serial_fallback_success"] = True
    execution_audit["success"] = True
    write_json(audit_path, execution_audit)
    return execution_audit


def intermol_soft(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    require_usable_topology(workdir)
    repaired_gro, repair_summary = local_bond_repair(workdir, gro, prefix, args)
    image_repaired_gro, image_repair_summary = bonded_image_repair(
        workdir,
        repaired_gro,
        prefix,
        args,
    )
    safe_gro = z_safe(workdir, image_repaired_gro, prefix, args)
    pre_lammps_bond_gate = None
    if args.lammps_profile == "bulk3d_soft_npt":
        gate_summary = f"{prefix}_pre_lammps_bond_gate.json"
        run_logged(
            [
                sys.executable,
                str(ROOT / "pe_cc_smoke" / "bond_length_param_qc.py"),
                "--workdir",
                ".",
                "--gro",
                safe_gro,
                "--top",
                "topol.top",
                "--out",
                f"{prefix}_pre_lammps_bond_gate.csv",
                "--summary",
                gate_summary,
            ],
            workdir,
            f"{prefix}_pre_lammps_bond_gate.stdout",
        )
        pre_lammps_bond_gate = json.loads(
            (workdir / gate_summary).read_text(encoding="utf-8")
        )
        if (
            int(pre_lammps_bond_gate.get("missing_param_count", -1)) != 0
            or int(pre_lammps_bond_gate.get("fail_count", -1)) != 0
        ):
            raise RuntimeError(
                "bulk3d soft-NPT preprocessing changed a clean structure into "
                "a bond-QC failure; refusing to start LAMMPS"
            )
    configured_comm_cutoff = getattr(args, "comm_cutoff_a", None)
    comm_cutoff_audit = derive_comm_cutoff(
        workdir,
        safe_gro,
        pbc_dimensions=getattr(args, "pbc_dimensions", "xy"),
    )
    comm_cutoff_a = (
        float(configured_comm_cutoff)
        if configured_comm_cutoff is not None and float(configured_comm_cutoff) > 0.0
        else float(comm_cutoff_audit["comm_cutoff_A"])
    )
    comm_cutoff_audit["configured_A"] = configured_comm_cutoff
    comm_cutoff_audit["selected_A"] = comm_cutoff_a
    inter_dir = (workdir / f"{prefix}_intermol").resolve()
    inter_dir.mkdir(exist_ok=True)
    oname = f"{prefix}_im"
    intermol_python = args.intermol_python or default_intermol_python()
    run_logged(
        [
            intermol_python,
            str(ROOT / "pe_cc_smoke" / "run_intermol_compat.py"),
            "--gro_in",
            safe_gro,
            "topol.top",
            "--lammps",
            "--odir",
            str(inter_dir),
            "--oname",
            oname,
            "-f",
        ],
        workdir,
        f"{prefix}_intermol.stdout",
        env=intermol_subprocess_env(intermol_python),
    )
    data_path = inter_dir / f"{oname}.lmp"
    input_path = inter_dir / f"{oname}.input"
    if not data_path.exists() or not input_path.exists():
        raise RuntimeError(f"InterMol did not produce expected files in {inter_dir}")
    z_bounds = None
    fixed_height = getattr(args, "fixed_z_box_height_nm", None)
    if fixed_height is not None:
        z_bounds = enforce_fixed_z_lammps_data(
            data_path,
            target_height_nm=float(fixed_height),
        )
    elif args.lammps_profile == "production_20260702":
        z_bounds = adjust_lammps_z_bounds_strict(data_path, margin_a=3.0)
    lammps_command = args.lammps_command or default_lammps_command()
    env = lammps_subprocess_env(lammps_command)
    staged_summary = None
    lammps_execution = None
    if (
        args.lammps_profile == "production_20260702"
        and getattr(args, "production_staged_local_repair", False)
        and getattr(args, "pre_lammps_local_bond_repair", False)
    ):
        min_input = inter_dir / f"{prefix}_initial_min.input"
        styles = write_intermol_soft_input(
            min_input,
            data_path.name,
            input_path,
            "production_20260702_min",
            args.lammps_run_steps,
            args.soft_a,
            args.soft_cutoff_a,
            args.with_walls,
            comm_cutoff_a,
        )
        if fixed_height is not None:
            enforce_nonperiodic_z_lammps_input(min_input)
        lammps_execution = run_lammps_with_mpi_fallback(
            lammps_command=lammps_command,
            input_name=min_input.name,
            workdir=inter_dir,
            log_prefix=f"{prefix}_initial_min_lammps",
            env=env,
            mpiexec_command=args.mpiexec_command,
            lammps_np=args.lammps_np,
            allow_serial_fallback=False,
        )
        run_logged(
            [
                sys.executable,
                str(ROOT / "pe_cc_smoke" / "lammps_soft_relax.py"),
                "collect",
                "--workdir",
                str(inter_dir),
                "--data",
                "soft_min.data",
                "--out",
                "initial_min.gro",
                "--title",
                f"{prefix} initial min",
                "--gro-template",
                str((workdir / safe_gro).resolve()),
            ],
            workdir,
            f"{prefix}_initial_min_collect.stdout",
        )
        initial_min_rel = str((inter_dir / "initial_min.gro").relative_to(workdir.resolve()))
        repaired_min_gro, repaired_min_summary = local_bond_repair(
            workdir,
            initial_min_rel,
            f"{prefix}_post_min",
            args,
        )
        image_repaired_min_gro, image_repaired_min_summary = bonded_image_repair(
            workdir,
            repaired_min_gro,
            f"{prefix}_post_min",
            args,
        )
        safe_min_gro = z_safe(workdir, image_repaired_min_gro, f"{prefix}_post_min", args)
        npt_dir = (workdir / f"{prefix}_npt_intermol").resolve()
        npt_dir.mkdir(exist_ok=True)
        npt_oname = f"{prefix}_npt_im"
        run_logged(
            [
                intermol_python,
                str(ROOT / "pe_cc_smoke" / "run_intermol_compat.py"),
                "--gro_in",
                safe_min_gro,
                "topol.top",
                "--lammps",
                "--odir",
                str(npt_dir),
                "--oname",
                npt_oname,
                "-f",
            ],
            workdir,
            f"{prefix}_npt_intermol.stdout",
            env=intermol_subprocess_env(intermol_python),
        )
        npt_data = npt_dir / f"{npt_oname}.lmp"
        npt_input_src = npt_dir / f"{npt_oname}.input"
        z_bounds_npt = (
            enforce_fixed_z_lammps_data(
                npt_data,
                target_height_nm=float(fixed_height),
            )
            if fixed_height is not None
            else adjust_lammps_z_bounds_strict(npt_data, margin_a=3.0)
        )
        soft_input = npt_dir / f"{prefix}_npt_soft.input"
        styles = write_intermol_soft_input(
            soft_input,
            npt_data.name,
            npt_input_src,
            "production_20260702_npt",
            args.lammps_run_steps,
            args.soft_a,
            args.soft_cutoff_a,
            args.with_walls,
            comm_cutoff_a,
        )
        if fixed_height is not None:
            enforce_nonperiodic_z_lammps_input(soft_input)
        lammps_execution = run_lammps_with_mpi_fallback(
            lammps_command=lammps_command,
            input_name=soft_input.name,
            workdir=npt_dir,
            log_prefix=f"{prefix}_npt_lammps",
            env=env,
            mpiexec_command=args.mpiexec_command,
            lammps_np=args.lammps_np,
            allow_serial_fallback=False,
        )
        final_collect_dir = npt_dir
        final_template = workdir / safe_min_gro
        staged_summary = {
            "initial_min_input": str(min_input),
            "initial_min_gro": initial_min_rel,
            "post_min_repaired_gro": repaired_min_gro,
            "post_min_local_bond_repair": repaired_min_summary,
            "post_min_bonded_image_repaired_gro": image_repaired_min_gro,
            "post_min_bonded_image_repair": image_repaired_min_summary,
            "post_min_zsafe_gro": safe_min_gro,
            "npt_intermol_dir": str(npt_dir),
            "npt_z_bounds": z_bounds_npt,
        }
    else:
        soft_input = inter_dir / f"{prefix}_soft.input"
        styles = write_intermol_soft_input(
            soft_input,
            data_path.name,
            input_path,
            args.lammps_profile,
            args.lammps_run_steps,
            args.soft_a,
            args.soft_cutoff_a,
            args.with_walls,
            comm_cutoff_a,
        )
        if fixed_height is not None:
            enforce_nonperiodic_z_lammps_input(soft_input)
        lammps_execution = run_lammps_with_mpi_fallback(
            lammps_command=lammps_command,
            input_name=soft_input.name,
            workdir=inter_dir,
            log_prefix=f"{prefix}_lammps",
            env=env,
            mpiexec_command=args.mpiexec_command,
            lammps_np=args.lammps_np,
            allow_serial_fallback=(
                args.lammps_profile == "bulk3d_soft_npt"
                or bool(getattr(args, "allow_serial_fallback", False))
            ),
        )
        final_collect_dir = inter_dir
        final_template = workdir / safe_gro
    run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "lammps_soft_relax.py"),
            "collect",
            "--workdir",
            str(final_collect_dir),
            "--data",
            "soft_min.lammps-data",
            "--out",
            "soft_min.gro",
            "--title",
            f"{prefix} InterMol soft",
            "--gro-template",
            str(final_template.resolve()),
        ],
        workdir,
        f"{prefix}_collect.stdout",
    )
    rel_gro = str((final_collect_dir / "soft_min.gro").relative_to(workdir.resolve()))
    if fixed_height is not None:
        fixed_output = final_collect_dir / "soft_min_fixed_z.gro"
        enforce_fixed_z_gro(
            final_collect_dir / "soft_min.gro",
            fixed_output,
            target_height_nm=float(fixed_height),
        )
        fixed_output.replace(final_collect_dir / "soft_min.gro")
    summary = {
        "source_gro": gro,
        "pre_lammps_repaired_gro": repaired_gro,
        "pre_lammps_local_bond_repair": repair_summary,
        "pre_lammps_bonded_image_repaired_gro": image_repaired_gro,
        "pre_lammps_bonded_image_repair": image_repair_summary,
        "pre_lammps_bond_gate": pre_lammps_bond_gate,
        "zsafe_gro": safe_gro,
        "intermol_python": intermol_python,
        "intermol_dir": str(inter_dir),
        "intermol_data": str(data_path),
        "intermol_input": str(input_path),
        "soft_input": str(soft_input),
        "soft_gro": rel_gro,
        "lammps_profile": args.lammps_profile,
        "lammps_np": args.lammps_np,
        "allow_serial_fallback": bool(
            getattr(args, "allow_serial_fallback", False)
        ),
        "lammps_execution": lammps_execution,
        "lammps_run_steps": args.lammps_run_steps,
        "soft_a": args.soft_a,
        "soft_cutoff_a": args.soft_cutoff_a,
        "with_walls": args.with_walls or args.lammps_profile == "production_20260702",
        "comm_cutoff_a": comm_cutoff_a,
        "comm_cutoff_audit": comm_cutoff_audit,
        "styles": styles,
        "z_bounds": z_bounds,
        "fixed_z_box_height_nm": fixed_height,
        "staged": staged_summary,
    }
    (workdir / f"{prefix}_intermol_soft_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return rel_gro, summary


def choose_start_gro(sample_dir: Path, requested: str | None) -> str:
    if requested:
        if not (sample_dir / requested).exists():
            raise FileNotFoundError(sample_dir / requested)
        return requested
    for name in ("auto_geom_postlbfgs_bondrepair.gro", "auto_geom_template.gro", "conf.gro"):
        if (sample_dir / name).exists():
            return name
    raise SystemExit(f"no usable start gro in {sample_dir}")


def is_clean(qc: dict) -> bool:
    return (
        qc["bond"]["missing_param_count"] == 0
        and qc["bond"]["fail_count"] == 0
        and qc["detect"]["piercing_count"] == 0
    )


def run_one(sample_dir: Path, sample: str, args: argparse.Namespace) -> dict:
    start_time = time.time()
    current = choose_start_gro(sample_dir, args.start_gro)
    initial_qc = final_qc(sample_dir, current, f"{args.prefix}_initial", args.jobs)
    attempts: list[dict] = []
    best_pre_em_qc = initial_qc
    best_pre_em_gro = current

    for round_id in range(1, args.max_rounds + 1):
        round_prefix = f"{args.prefix}_r{round_id}"
        aligned_gro, align_summary = ring_align(sample_dir, current, round_prefix, args)
        align_qc = final_qc(sample_dir, aligned_gro, f"{round_prefix}_aligned_qc", args.jobs)
        soft_gro, soft_summary = intermol_soft(sample_dir, aligned_gro, f"{round_prefix}_soft", args)
        soft_qc = final_qc(sample_dir, soft_gro, f"{round_prefix}_soft_qc", args.jobs)
        attempts.append(
            {
                "round": round_id,
                "input_gro": current,
                "aligned_gro": aligned_gro,
                "align": align_summary,
                "align_qc": align_qc,
                "soft_gro": soft_gro,
                "soft": soft_summary,
                "soft_qc": soft_qc,
            }
        )
        current = soft_gro
        best_pre_em_gro = soft_gro
        best_pre_em_qc = soft_qc
        if is_clean(soft_qc):
            break

    em_gro, em_summary = run_lbfgs(sample_dir, current, f"{args.prefix}_final_em", args.ntomp, allow_fail=True)
    final = final_qc(sample_dir, em_gro, f"{args.prefix}_final_em_qc", args.jobs) if (sample_dir / em_gro).exists() else None
    accepted = (
        final is not None
        and bool(em_summary.get("lbfgs_ok"))
        and em_summary.get("maximum_force") is not None
        and float(em_summary["maximum_force"]) < args.final_fmax
        and is_clean(final)
    )
    summary = {
        "sample": sample,
        "sample_dir": str(sample_dir),
        "start_gro": choose_start_gro(sample_dir, args.start_gro),
        "initial_qc": initial_qc,
        "attempts": attempts,
        "pre_em_gro": best_pre_em_gro,
        "pre_em_qc": best_pre_em_qc,
        "final_em_gro": em_gro,
        "final_em": em_summary,
        "final_qc": final,
        "accepted": accepted,
        "elapsed_s": time.time() - start_time,
    }
    (sample_dir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return {
        "sample": sample,
        "accepted": accepted,
        "start_gro": summary["start_gro"],
        "pre_em_gro": best_pre_em_gro,
        "pre_em_bond_fail": best_pre_em_qc["bond"].get("fail_count"),
        "pre_em_piercing": best_pre_em_qc["detect"].get("piercing_count"),
        "final_em_gro": em_gro,
        "fmax": em_summary.get("maximum_force"),
        "lbfgs_ok": em_summary.get("lbfgs_ok"),
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": "" if final is None else final["bond"].get("fail_count"),
        "bond_warn_count": "" if final is None else final["bond"].get("warn_count"),
        "max_abs_delta_a": "" if final is None else final["bond"].get("max_abs_delta_a"),
        "piercing_count": "" if final is None else final["detect"].get("piercing_count"),
        "initial_bond_fail": initial_qc["bond"].get("fail_count"),
        "initial_piercing": initial_qc["detect"].get("piercing_count"),
        "rounds_used": len(attempts),
        "elapsed_s": f"{summary['elapsed_s']:.3f}",
        "message": "",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_parallel_20260709_endpoint_selection")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=5)
    parser.add_argument("--start-gro", default="auto_geom_postlbfgs_bondrepair.gro")
    parser.add_argument("--prefix", default="ring_align_intermol_soft")
    parser.add_argument("--summary", default="ring_align_intermol_soft_summary.csv")
    parser.add_argument("--max-rounds", type=int, default=4)
    parser.add_argument("--align-rounds", type=int, default=1)
    parser.add_argument("--max-events", type=int, default=8)
    parser.add_argument("--neighbor-depth", type=int, default=0)
    parser.add_argument("--max-rotation-deg", type=float, default=3.0)
    parser.add_argument("--rotation-fraction", type=float, default=0.25)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--z-margin-a", type=float, default=1.5)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-np", type=int, default=1)
    parser.add_argument("--lammps-profile", choices=("nve_limit", "production_20260702"), default="nve_limit")
    parser.add_argument("--production-staged-local-repair", action="store_true")
    parser.add_argument("--intermol-python", default=None)
    parser.add_argument("--lammps-run-steps", type=int, default=5000)
    parser.add_argument("--soft-a", type=float, default=20.0)
    parser.add_argument("--soft-cutoff-a", type=float, default=2.5)
    parser.add_argument("--comm-cutoff-a", type=float, default=40.0)
    parser.add_argument("--with-walls", action="store_true")
    parser.add_argument("--pre-lammps-local-bond-repair", action="store_true")
    parser.add_argument("--local-bond-repair-trigger-a", type=float, default=2.5)
    parser.add_argument("--local-bond-repair-direct-trigger-a", type=float, default=8.0)
    parser.add_argument("--local-bond-repair-fail-delta-a", type=float, default=1.0)
    parser.add_argument("--local-bond-repair-max-component-atoms", type=int, default=12)
    parser.add_argument("--local-bond-repair-max-step-a", type=float, default=100.0)
    parser.add_argument("--local-bond-repair-max-cycles", type=int, default=4)
    parser.add_argument("--local-bond-repair-max-events-per-cycle", type=int, default=500)
    parser.add_argument("--final-fmax", type=float, default=500.0)
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    rows: list[dict] = []
    for index in range(args.start, args.stop):
        sample = f"sample_{index:02d}"
        sample_dir = batch_dir / sample
        print(f"=== {sample} ===", flush=True)
        try:
            row = run_one(sample_dir, sample, args)
        except Exception as exc:
            row = {
                "sample": sample,
                "accepted": False,
                "start_gro": args.start_gro or "",
                "pre_em_gro": "",
                "pre_em_bond_fail": "",
                "pre_em_piercing": "",
                "final_em_gro": "",
                "fmax": "",
                "lbfgs_ok": False,
                "missing_params": "",
                "bond_fail_count": "",
                "bond_warn_count": "",
                "max_abs_delta_a": "",
                "piercing_count": "",
                "initial_bond_fail": "",
                "initial_piercing": "",
                "rounds_used": "",
                "elapsed_s": "",
                "message": str(exc),
            }
            print(f"{sample} accepted=False error={exc}", flush=True)
        rows.append(row)
        print(
            f"{sample} accepted={row['accepted']} fmax={row['fmax']} "
            f"bond_fail={row['bond_fail_count']} piercing={row['piercing_count']} "
            f"pre_em_bond_fail={row['pre_em_bond_fail']} pre_em_piercing={row['pre_em_piercing']}",
            flush=True,
        )

    fields = [
        "sample",
        "accepted",
        "start_gro",
        "pre_em_gro",
        "pre_em_bond_fail",
        "pre_em_piercing",
        "final_em_gro",
        "fmax",
        "lbfgs_ok",
        "missing_params",
        "bond_fail_count",
        "bond_warn_count",
        "max_abs_delta_a",
        "piercing_count",
        "initial_bond_fail",
        "initial_piercing",
        "rounds_used",
        "elapsed_s",
        "message",
    ]
    out = batch_dir / args.summary
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    ok = sum(1 for row in rows if row["accepted"])
    print(f"SUMMARY accepted={ok} failed={len(rows) - ok} total={len(rows)}")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
