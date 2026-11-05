from __future__ import annotations

import argparse
from collections import deque
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


from crosspargen.cleanup_runtime import require_cleanup_runtime  # noqa: E402


PE_SMOKE = require_cleanup_runtime()
if str(PE_SMOKE) not in sys.path:
    sys.path.insert(0, str(PE_SMOKE))

from lammps_soft_relax import (  # noqa: E402
    GroAtom,
    parse_gro,
    parse_topology,
    write_gro_from_lammps,
)
from run_ring_align_intermol_soft_loop import (  # noqa: E402
    adjust_lammps_z_bounds_strict,
    write_intermol_soft_input,
)

from crosspargen.audit import utc_timestamp, write_json  # noqa: E402
from crosspargen.copolymer_cleanup import _restore_box_floor  # noqa: E402
from crosspargen.fixed_z_box import (  # noqa: E402
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    DRY2D_WALL_SINGULARITY_GUARD_NM,
    FIXED_Z_BOX_POLICY_VERSION,
    audit_gro_wall_clearance,
    dry2d_lammps_wall_model,
    enforce_fixed_z_gro,
    enforce_fixed_z_lammps_data,
    enforce_nonperiodic_z_lammps_input,
    gro_contains_resname,
    preserve_fixed_z_gro,
)
from crosspargen.lammps_acceleration import (  # noqa: E402
    ACCELERATION_MODES,
    CPU_LAMMPS_ISOLATION_ENVIRONMENT,
    CPU_LAMMPS_ISOLATION_POLICY_VERSION,
    cpu_lammps_environment,
    probe_lammps_acceleration,
    select_lammps_acceleration,
)
from crosspargen.lammps_mpi_affinity import (  # noqa: E402
    AFFINITY_AUDIT_TIMEOUT_S as LAMMPS_AFFINITY_AUDIT_TIMEOUT_S,
    build_lammps_cpu_mpi_command,
    build_lammps_kokkos_threaded_command,
    lammps_stage_environment,
    run_rank_affinity_logged,
)
from crosspargen.gromacs_wall import (  # noqa: E402
    preflight_gromacs_wall_contract,
    provision_gromacs_wall_contract,
)
from crosspargen.gromacs_topology_bundle import materialize_topology_bundle  # noqa: E402
from crosspargen.membrane_geometry_qc import (  # noqa: E402
    run_membrane_visual_geometry_qc,
    write_xy_unwrapped_gro_for_visualization,
)
from crosspargen.pe_aromatic_cleanup import (  # noqa: E402
    LBFGS_MDP,
    _qc,
    _repair_to_pre_em_clean,
    _resolve_qc_parameter_paths,
    _run_lbfgs,
)
from crosspargen.topology import (  # noqa: E402
    audit_network_connectivity,
    write_expanded_qc_topology,
)


OPT_2D_MDP = """; make_dry_membrane.sh post-LAMMPS 2D energy minimization
integrator              = steep
emtol                   = 500.0
emstep                  = 0.05
nsteps                  = 100000
nstxout-compressed      = 200
nstvout                 = 0
nstfout                 = 0
nstenergy               = 200
nstlog                  = 200
nstlist                 = 1
cutoff-scheme           = Verlet
rlist                   = 1.5
rcoulomb                = 1.2
rvdw                    = 1.2
rvdw-switch             = 0.9
vdw-modifier            = Potential-shift-Verlet
DispCorr                = EnerPres
pbc                     = xy
wall-r-linpot           = 0.2
ewald-geometry          = 3dc
nwall                   = 2
wall-atomtype           = W W
wall-type               = 12-6
coulombtype             = PME
periodic-molecules      = yes
constraints             = none
"""

TIGHT_2D_LBFGS_MDP = LBFGS_MDP.replace("emtol                   = 100.0", "emtol                   = 10.0")

# CPU fallback for the intermediate 3D repair EM. This stage only returns a
# soft-clean structure to the ordinary force-field basin; final acceptance is
# always decided by the later pbc=xy PME EM and complete QC. Avoid reciprocal
# meshes here because a membrane box makes even one CPU PME mesh impractical.
# The established GPU/default path continues to use LBFGS_MDP unchanged.
CPU_REPAIR_LBFGS_MDP = (
    LBFGS_MDP
    .replace("emtol                   = 100.0", "emtol                   = 400.0")
    .replace("coulombtype             = PME", "coulombtype             = Cut-off")
    .replace("vdwtype                 = PME", "vdwtype                 = Cut-off")
    .replace("vdw-modifier            = Potential-shift", "vdw-modifier            = Potential-shift-Verlet")
    .replace("lj-pme-comb-rule        = Geometric\n", "")
)
LAMMPS_RESTART_INTERVAL_STEPS = 10000
MAX_PRE_EXPANSION_BONDED_Z_DELTA_NM = 0.3


def run_logged(command: list[str], cwd: Path, log: Path, env: dict[str, str] | None = None) -> int:
    with log.open("w", encoding="utf-8") as handle:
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


def add_periodic_lammps_restart(
    input_path: Path,
    run_steps: int,
    interval: int = LAMMPS_RESTART_INTERVAL_STEPS,
) -> bool:
    """Add rotating restart files immediately before the production run."""
    text = input_path.read_text(encoding="utf-8")
    restart_line = f"restart        {interval} soft_restart.1 soft_restart.2\n"
    if restart_line in text:
        return False
    run_line = f"run            {run_steps}\n"
    if run_line not in text:
        raise RuntimeError(f"production LAMMPS run line not found in {input_path}")
    input_path.write_text(
        text.replace(run_line, restart_line + run_line, 1),
        encoding="utf-8",
    )
    return True


def lammps_restart_policy(intermol_dir: Path) -> dict[str, Any]:
    input_path = intermol_dir / "soft_eq.input"
    text = (
        input_path.read_text(encoding="utf-8", errors="replace")
        if input_path.is_file()
        else ""
    )
    match = re.search(r"^restart\s+(\d+)\s+(.+)$", text, re.MULTILINE)
    return {
        "enabled": match is not None,
        "interval_steps": int(match.group(1)) if match else None,
        "configured_files": match.group(2).split() if match else [],
        "files": [
            {"path": str(path), "size_bytes": path.stat().st_size}
            for path in sorted(intermol_dir.glob("soft_restart.*"))
            if path.is_file()
        ],
    }


def lammps_data_qc(
    data_path: Path,
    *,
    pbc_dimensions: str = "xyz",
) -> dict[str, Any]:
    lines = data_path.read_text(encoding="utf-8", errors="replace").splitlines()
    box: dict[str, tuple[float, float]] = {}
    sections: dict[str, int] = {}
    counts: dict[str, int] = {}
    for index, line in enumerate(lines):
        text = line.strip()
        if text in {"Atoms", "Bonds", "Angles", "Dihedrals", "Impropers", "Velocities"}:
            sections[text] = index
        parts = line.split()
        if len(parts) == 2 and parts[1] in {"atoms", "bonds", "angles", "dihedrals", "impropers"}:
            counts[parts[1]] = int(parts[0])
        if len(parts) >= 4 and parts[2:4] == ["xlo", "xhi"]:
            box["x"] = (float(parts[0]), float(parts[1]))
        elif len(parts) >= 4 and parts[2:4] == ["ylo", "yhi"]:
            box["y"] = (float(parts[0]), float(parts[1]))
        elif len(parts) >= 4 and parts[2:4] == ["zlo", "zhi"]:
            box["z"] = (float(parts[0]), float(parts[1]))

    def section_rows(name: str) -> list[str]:
        if name not in sections:
            return []
        following = [value for value in sections.values() if value > sections[name]]
        end = min(following) if following else len(lines)
        return [
            row for row in lines[sections[name] + 2 : end]
            if row.strip() and not row.lstrip().startswith("#")
        ]

    coordinates: dict[int, tuple[float, float, float]] = {}
    out_of_box = 0
    for row in section_rows("Atoms"):
        parts = row.split()
        if len(parts) < 7:
            continue
        atom_id = int(parts[0])
        xyz = tuple(float(value) for value in parts[4:7])
        coordinates[atom_id] = xyz
        if any(not (box[axis][0] <= xyz[i] <= box[axis][1]) for i, axis in enumerate("xyz")):
            out_of_box += 1

    lengths = [box[axis][1] - box[axis][0] for axis in "xyz"]
    max_direct = 0.0
    max_mic = 0.0
    max_mic_bond: dict[str, Any] | None = None
    direct_gt_100 = 0
    mic_gt_40 = 0
    mic_gt_3 = 0
    mic_gt_4 = 0
    for row in section_rows("Bonds"):
        parts = row.split()
        if len(parts) < 4:
            continue
        atom_i, atom_j = int(parts[2]), int(parts[3])
        if atom_i not in coordinates or atom_j not in coordinates:
            continue
        delta = [coordinates[atom_j][i] - coordinates[atom_i][i] for i in range(3)]
        periodic_axes = 3 if pbc_dimensions == "xyz" else 2
        mic = [
            delta[i] - round(delta[i] / lengths[i]) * lengths[i]
            if i < periodic_axes
            else delta[i]
            for i in range(3)
        ]
        direct_distance = math.sqrt(sum(value * value for value in delta))
        mic_distance = math.sqrt(sum(value * value for value in mic))
        max_direct = max(max_direct, direct_distance)
        if mic_distance > max_mic:
            max_mic = mic_distance
            max_mic_bond = {
                "bond_id": int(parts[0]),
                "bond_type": int(parts[1]),
                "atom_ids": [atom_i, atom_j],
                "distance_A": mic_distance,
            }
        direct_gt_100 += direct_distance > 100.0
        mic_gt_40 += mic_distance > 40.0
        mic_gt_3 += mic_distance > 3.0
        mic_gt_4 += mic_distance > 4.0
    return {
        "counts": counts,
        "box_A": {axis: list(box[axis]) for axis in "xyz"},
        "out_of_box_atoms": out_of_box,
        "direct_bonds_gt_100A": direct_gt_100,
        "mic_bonds_gt_40A": mic_gt_40,
        "mic_bonds_gt_3A": mic_gt_3,
        "mic_bonds_gt_4A": mic_gt_4,
        "max_direct_bond_A": max_direct,
        "max_minimum_image_bond_A": max_mic,
        "max_minimum_image_bond": max_mic_bond,
        # The reference make_dry workflow reports out-of-box atoms but lets
        # periodic LAMMPS remap them during read_data. Its hard pre-run signal
        # is the presence of an invalid minimum-image bonded separation.
        # A 3--4 A bonded separation is abnormal but remains within the
        # established local-repair/soft-potential cleanup envelope.  Reject
        # larger separations before LAMMPS, while retaining the >3 A count as
        # a diagnostic that must be cleared by the subsequent geometry QC.
        "passed_make_dry_gate": mic_gt_4 == 0,
        "out_of_box_policy": "diagnostic_only_periodic_read_data_remaps",
        "pbc_dimensions": pbc_dimensions,
    }


def lammps_engine_health(engine_text: str) -> dict[str, Any]:
    dangerous_builds = [
        int(value) for value in re.findall(r"Dangerous builds\s*=\s*(\d+)", engine_text)
    ]
    wall_times = re.findall(r"Total wall time:\s*(\S+)", engine_text)
    final_forces = re.findall(
        r"Force max component initial, final\s*=\s*\S+\s+(\S+)", engine_text
    )
    version_match = re.search(r"^LAMMPS \((.+)\)$", engine_text, re.MULTILINE)
    health = {
        "lammps_version": version_match.group(1) if version_match else None,
        "lost_atoms_count": len(re.findall(r"Lost atoms", engine_text, re.IGNORECASE)),
        "missing_bond_atoms_count": len(
            re.findall(r"Bond atoms.*missing", engine_text, re.IGNORECASE)
        ),
        "non_numeric_error_count": len(
            re.findall(r"Non-numeric", engine_text, re.IGNORECASE)
        ),
        "error_line_count": len(re.findall(r"^ERROR:", engine_text, re.MULTILINE)),
        "dangerous_builds_per_stage": dangerous_builds,
        "dangerous_builds_total": sum(dangerous_builds),
        "total_wall_time": wall_times[-1] if wall_times else None,
        "final_force_max_kcal_mol_A": float(final_forces[-1]) if final_forces else None,
    }
    health["passed"] = bool(
        health["lost_atoms_count"] == 0
        and health["missing_bond_atoms_count"] == 0
        and health["non_numeric_error_count"] == 0
        and health["error_line_count"] == 0
        and health["dangerous_builds_total"] == 0
    )
    return health


def center_gro_z(source: Path, output: Path) -> dict[str, Any]:
    lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    box = [float(value) for value in lines[2 + atom_count].split()[:3]]
    z_values = [float(line[36:44]) for line in lines[2 : 2 + atom_count]]
    shift = 0.5 * box[2] - 0.5 * (min(z_values) + max(z_values))
    output_lines = lines[:2]
    for line in lines[2 : 2 + atom_count]:
        output_lines.append(f"{line[:36]}{float(line[36:44]) + shift:8.3f}{line[44:]}")
    output_lines.append(lines[2 + atom_count])
    output.write_text("\n".join(output_lines) + "\n", encoding="utf-8")
    return {
        "source": str(source),
        "output": str(output),
        "shift_nm": shift,
        "z_min_before_nm": min(z_values),
        "z_max_before_nm": max(z_values),
        "box_z_nm": box[2],
    }


def unwrap_bonded_z_before_box_expansion(
    source_gro: Path,
    source_top: Path,
    output_gro: Path,
) -> dict[str, Any]:
    """Make bonded z images whole while the original z period is still valid."""

    title, atoms, box = parse_gro(source_gro)
    _top_atoms, bonds = parse_topology(source_top)
    if box[2] <= 0.0:
        raise RuntimeError("Cannot unwrap bonded z images with a non-positive z box")
    by_id = {atom.atomid: atom for atom in atoms}
    if len(by_id) != len(atoms):
        raise RuntimeError("GRO atom IDs are not unique before bonded z unwrapping")
    missing = sorted(
        {atom_id for bond in bonds for atom_id in bond if atom_id not in by_id}
    )
    if missing:
        raise RuntimeError(
            f"Topology bonds reference {len(missing)} atoms absent from the GRO file"
        )

    adjacency: dict[int, set[int]] = {atom_id: set() for atom_id in by_id}
    for atom_i, atom_j in bonds:
        adjacency[atom_i].add(atom_j)
        adjacency[atom_j].add(atom_i)

    raw_z = {atom_id: atom.z for atom_id, atom in by_id.items()}
    unwrapped_z: dict[int, float] = {}
    component_count = 0
    closure_conflicts: list[dict[str, Any]] = []
    for start in sorted(adjacency):
        if start in unwrapped_z or not adjacency[start]:
            continue
        component_count += 1
        unwrapped_z[start] = raw_z[start]
        queue: deque[int] = deque([start])
        while queue:
            atom_i = queue.popleft()
            for atom_j in sorted(adjacency[atom_i]):
                delta = raw_z[atom_j] - raw_z[atom_i]
                delta -= round(delta / box[2]) * box[2]
                proposed = unwrapped_z[atom_i] + delta
                if atom_j not in unwrapped_z:
                    unwrapped_z[atom_j] = proposed
                    queue.append(atom_j)
                    continue
                residual = abs(proposed - unwrapped_z[atom_j])
                if residual > 0.02:
                    closure_conflicts.append(
                        {
                            "atom_i": atom_i,
                            "atom_j": atom_j,
                            "residual_nm": residual,
                        }
                    )
    for atom_id in by_id:
        unwrapped_z.setdefault(atom_id, raw_z[atom_id])

    def bond_z_stats(values: dict[int, float]) -> dict[str, Any]:
        rows = [
            (atom_i, atom_j, abs(values[atom_j] - values[atom_i]))
            for atom_i, atom_j in bonds
        ]
        longest = max(rows, key=lambda row: row[2], default=(None, None, 0.0))
        return {
            "max_direct_bonded_z_delta_nm": longest[2],
            "max_direct_bonded_z_atoms": list(longest[:2]),
            "bonded_z_delta_gt_0_3nm_count": sum(
                row[2] > MAX_PRE_EXPANSION_BONDED_Z_DELTA_NM for row in rows
            ),
        }

    before = bond_z_stats(raw_z)
    after = bond_z_stats(unwrapped_z)
    output_atoms = [
        GroAtom(
            resid=atom.resid,
            resname=atom.resname,
            atomname=atom.atomname,
            atomid=atom.atomid,
            x=atom.x,
            y=atom.y,
            z=unwrapped_z[atom.atomid],
        )
        for atom in atoms
    ]
    with output_gro.open("w", encoding="utf-8") as handle:
        handle.write(f"{title} bonded-z unwrapped before box expansion\n")
        handle.write(f"{len(output_atoms):5d}\n")
        for atom in output_atoms:
            handle.write(
                f"{atom.resid % 100000:5d}{atom.resname[:5]:>5s}"
                f"{atom.atomname[:5]:>5s}{atom.atomid % 100000:5d}"
                f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        handle.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")

    audit = {
        "policy": "topology_bond_graph_original_z_mic_before_z_box_expansion",
        "source_gro": str(source_gro),
        "source_top": str(source_top),
        "output_gro": str(output_gro),
        "original_box_z_nm": box[2],
        "bond_count": len(bonds),
        "bonded_component_count": component_count,
        "moved_atom_count": sum(
            abs(unwrapped_z[atom_id] - raw_z[atom_id]) > 1.0e-6
            for atom_id in by_id
        ),
        "before": before,
        "after": after,
        "closure_conflict_count": len(closure_conflicts),
        "closure_conflicts": closure_conflicts[:50],
    }
    audit["accepted"] = bool(
        not closure_conflicts
        and after["bonded_z_delta_gt_0_3nm_count"] == 0
    )
    if not audit["accepted"]:
        raise RuntimeError(
            "Bonded z unwrapping failed before box expansion: "
            f"closure_conflicts={len(closure_conflicts)}, "
            "long_z_bonds="
            f"{after['bonded_z_delta_gt_0_3nm_count']}"
        )
    return audit


def stage_topology_companions(source_top: Path, workdir: Path) -> list[str]:
    """Stage local files that a pdb2gmx-generated topology may include."""
    source_top = source_top.resolve()
    staged: list[str] = []
    for source in sorted(source_top.parent.iterdir()):
        if source == source_top:
            continue
        if source.is_file() and source.suffix.lower() == ".itp":
            target = workdir / source.name
            shutil.copy2(source, target)
        elif source.is_dir() and source.name.endswith(".ff"):
            target = workdir / source.name
            if target.exists() or target.is_symlink():
                if target.is_symlink() and target.resolve() == source.resolve():
                    staged.append(str(target))
                    continue
                if target.is_dir() and not target.is_symlink():
                    shutil.rmtree(target)
                else:
                    target.unlink()
            target.symlink_to(source, target_is_directory=True)
        else:
            continue
        staged.append(str(target))
    return staged


def prepare_bonded_geometry_topology(
    production_topology: Path,
    output_topology: Path,
) -> dict[str, Any]:
    """Expand molecule-local topology indices for legacy geometry tools only."""
    audit = write_expanded_qc_topology(production_topology, output_topology)
    if int(audit.get("atom_count", 0)) <= 0:
        raise RuntimeError(
            "Expanded geometry topology contains no atoms: "
            f"{output_topology}"
        )
    if int(audit.get("bond_count", 0)) <= 0:
        raise RuntimeError(
            "Expanded geometry topology contains no bonds: "
            f"{output_topology}"
        )
    return audit


def prepare(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    wrapped_input = workdir / "conf_wrapped_input.gro"
    shutil.copy2(args.source_gro.resolve(), wrapped_input)
    source_top = args.source_top.resolve()
    topology_bundle = materialize_topology_bundle(
        source_top,
        workdir / "topol.top",
        audit_path=workdir / "topology_bundle_staging_audit.json",
        stage="make_dry_prepare_topology_staging",
    )
    staged_topology_dependencies = [
        row["target"] for row in topology_bundle["copied_files"]
        if row["target"] != str(workdir / "topol.top")
    ]
    gromacs_wall_contract = None
    if args.fixed_box_height_nm is not None:
        gromacs_wall_contract = provision_gromacs_wall_contract(
            workdir / "topol.top",
            require_wall=True,
            audit_path=workdir / "gromacs_wall_contract_audit.json",
            stage="make_dry_prepare",
        )
    geometry_topology = workdir / "topol_qc_expanded.top"
    geometry_topology_audit = prepare_bonded_geometry_topology(
        workdir / "topol.top",
        geometry_topology,
    )
    if args.fixed_box_height_nm is not None:
        contains_counterions = gro_contains_resname(wrapped_input)
        fixed_z_stage = (
            preserve_fixed_z_gro
            if contains_counterions
            else enforce_fixed_z_gro
        )
        bonded_z_unwrap = {
            **fixed_z_stage(
                wrapped_input,
                workdir / "conf.gro",
                target_height_nm=args.fixed_box_height_nm,
            ),
            "bonded_z_unwrap_skipped": True,
            "reason": "z is nonperiodic in the fixed-height dry2d contract",
            "contains_counterions": contains_counterions,
            "post_counterion_z_translation_forbidden": contains_counterions,
        }
        wall_clearance_preflight = audit_gro_wall_clearance(
            workdir / "conf.gro",
            required_clearance_nm=DRY2D_WALL_SINGULARITY_GUARD_NM,
            target_height_nm=args.fixed_box_height_nm,
        )
        wall_clearance_path = workdir / "wall_clearance_preflight.json"
        write_json(wall_clearance_path, wall_clearance_preflight)
        if not wall_clearance_preflight["accepted"]:
            violations = wall_clearance_preflight["violations"]
            summary = "; ".join(
                (
                    f"atom_id={row['atom_id']} resname={row['resname']} "
                    f"atom_name={row['atom_name']} z_nm={row['z_nm']:.6f} "
                    f"distance_nm={row['minimum_wall_distance_nm']:.6f} "
                    f"class={row['classification']}"
                )
                for row in violations[:20]
            )
            write_json(
                workdir / "prepare_audit.json",
                {
                    "created_at": utc_timestamp(),
                    "phase": "make_dry_style_intermol_prepare",
                    "success": False,
                    "blocker": "dry2d_wall_clearance_preflight",
                    "wall_clearance_preflight": wall_clearance_preflight,
                    "wall_clearance_preflight_audit": str(wall_clearance_path),
                    "lammps_started": False,
                },
            )
            raise RuntimeError(
                "dry2d wall-clearance preflight failed before LAMMPS: " + summary
            )
    else:
        bonded_z_unwrap = unwrap_bonded_z_before_box_expansion(
            wrapped_input,
            geometry_topology,
            workdir / "conf.gro",
        )
        wall_clearance_preflight = None
        wall_clearance_path = None
    intermol_dir = workdir / "intermol"
    intermol_dir.mkdir(exist_ok=True)
    command = [
        str(args.intermol_python),
        str(PE_SMOKE / "run_intermol_compat.py"),
        "--gro_in", "conf.gro", "topol.top",
        "--lammps", "--odir", str(intermol_dir), "--oname", "conf_converted", "-f",
    ]
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    rc = run_logged(command, workdir, workdir / "intermol_conversion.log", env)
    data_path = intermol_dir / "conf_converted.lmp"
    generated_input = intermol_dir / "conf_converted.input"
    if rc != 0 or not data_path.is_file() or not generated_input.is_file():
        raise RuntimeError("InterMol conversion failed; inspect intermol_conversion.log")
    if args.fixed_box_height_nm is not None:
        z_bounds = enforce_fixed_z_lammps_data(
            data_path,
            target_height_nm=args.fixed_box_height_nm,
        )
    else:
        z_bounds = adjust_lammps_z_bounds_strict(data_path, margin_a=3.0)
    soft_input = intermol_dir / "soft_eq.input"
    styles = write_intermol_soft_input(
        soft_input,
        data_path.name,
        generated_input,
        "production_20260702",
        args.run_steps,
        5.0,
        1.0,
        True,
        40.0,
    )
    lammps_boundary_contract = (
        enforce_nonperiodic_z_lammps_input(soft_input)
        if args.fixed_box_height_nm is not None
        else None
    )
    # Preserve restart points during the long production soft-NPT stage.  The
    # generated input remains chemically identical; this only makes an
    # interrupted external LAMMPS run recoverable.
    add_periodic_lammps_restart(soft_input, args.run_steps)
    data_qc = lammps_data_qc(
        data_path,
        pbc_dimensions="xy" if args.fixed_box_height_nm is not None else "xyz",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "make_dry_style_intermol_prepare",
        "success": rc == 0 and data_qc["passed_make_dry_gate"],
        "source_gro": str(args.source_gro.resolve()),
        "source_top": str(args.source_top.resolve()),
        "final_lammps_input_gro": str((workdir / "conf.gro").resolve()),
        "final_lammps_input_gro_sha256": hashlib.sha256(
            (workdir / "conf.gro").read_bytes()
        ).hexdigest(),
        "final_lammps_input_topology_sha256": hashlib.sha256(
            (workdir / "topol.top").read_bytes()
        ).hexdigest(),
        "staged_topology_dependencies": staged_topology_dependencies,
        "topology_bundle": topology_bundle,
        "gromacs_wall_contract": gromacs_wall_contract,
        "geometry_topology": str(geometry_topology),
        "geometry_topology_audit": geometry_topology_audit,
        "bonded_z_unwrap": bonded_z_unwrap,
        "wall_clearance_preflight": wall_clearance_preflight,
        "wall_clearance_preflight_audit": (
            str(wall_clearance_path) if wall_clearance_path is not None else None
        ),
        "intermol_command": command,
        "intermol_returncode": rc,
        "intermol_data": str(data_path),
        "intermol_generated_input": str(generated_input),
        "soft_input": str(soft_input),
        "styles": styles,
        "z_bounds": z_bounds,
        "fixed_z_box_policy_version": (
            FIXED_Z_BOX_POLICY_VERSION
            if args.fixed_box_height_nm is not None
            else None
        ),
        "lammps_wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION
            if args.fixed_box_height_nm is not None
            else None
        ),
        "target_box_height_nm": args.fixed_box_height_nm,
        "lammps_boundary_contract": lammps_boundary_contract,
        "lammps_data_qc": data_qc,
        "parameters": {
            "profile": "production_20260702",
            "soft_A": 5.0,
            "soft_cutoff_A": 1.0,
            "temperature_K": 1000.0,
            "timestep_fs": 1.0,
            "run_steps": args.run_steps,
            "run_time_ps": args.run_steps / 1000.0,
            "restart_interval_steps": LAMMPS_RESTART_INTERVAL_STEPS,
            "restart_files": ["soft_restart.1", "soft_restart.2"],
            "xy_coupled_npt": True,
            "z_walls": True,
            "z_wall_model": (
                dry2d_lammps_wall_model()
                if args.fixed_box_height_nm is not None
                else None
            ),
            "comm_cutoff_A": 40.0,
        },
    }
    write_json(workdir / "prepare_audit.json", audit)
    if not audit["success"]:
        raise RuntimeError("make_dry-style preparation gate failed")
    return audit


def _lammps_launch(
    args: argparse.Namespace,
    *,
    requested: str | None = None,
) -> tuple[list[str], dict[str, Any]]:
    requested_mode = requested or args.lammps_acceleration
    cpu_executable = Path(
        getattr(args, "lammps_cpu", None)
        or os.environ.get("CROSSPARGEN_LAMMPS_CPU", "")
        or args.lammps
    )
    executable = cpu_executable if requested_mode == "cpu" else Path(args.lammps)
    capabilities = probe_lammps_acceleration(
        str(executable),
        environment=os.environ,
        expected_gpu_architecture=getattr(
            args, "lammps_gpu_architecture", None
        ),
        runtime_mode=requested_mode,
    )
    plan = select_lammps_acceleration(
        requested_mode,
        capabilities,
        cpu_ranks=args.lammps_ranks,
        gpu_ranks=getattr(args, "lammps_gpu_ranks", 1),
        kokkos_threads=getattr(args, "lammps_kokkos_threads", 1),
        gpu_id=args.lammps_gpu_id,
    )
    if (
        requested_mode == "auto"
        and plan["selected"] == "cpu"
        and Path(executable) != cpu_executable
    ):
        capabilities = probe_lammps_acceleration(
            str(cpu_executable),
            environment=cpu_lammps_environment(os.environ),
            expected_gpu_architecture=getattr(
                args, "lammps_gpu_architecture", None
            ),
            runtime_mode="cpu",
        )
        plan = select_lammps_acceleration(
            "cpu",
            capabilities,
            cpu_ranks=args.lammps_ranks,
            gpu_ranks=getattr(args, "lammps_gpu_ranks", 1),
            kokkos_threads=getattr(args, "lammps_kokkos_threads", 1),
            gpu_id=args.lammps_gpu_id,
        )
        plan["requested"] = "auto"
        plan["fallback_reason"] = "gpu_preflight_rejected_use_cpu_only_lammps"
        if capabilities.get("cuda_linked") is True:
            plan["accepted"] = False
            plan["blocker"] = (
                "lammps_auto_cpu_selection_requires_explicit_cpu_mode_or_"
                "cpu_only_executable"
            )
        executable = cpu_executable
    if not plan["accepted"]:
        raise RuntimeError(
            f"Requested LAMMPS acceleration is unavailable: {plan['blocker']}"
        )
    plan["lammps_executable"] = str(executable.resolve())
    plan["cpu_fallback_executable"] = str(cpu_executable.resolve())
    plan["expected_gpu_architecture"] = getattr(
        args, "lammps_gpu_architecture", None
    )
    plan["cpu_isolation_policy"] = (
        CPU_LAMMPS_ISOLATION_POLICY_VERSION
        if plan["selected"] == "cpu"
        else None
    )
    plan["cpu_isolation_environment"] = (
        dict(CPU_LAMMPS_ISOLATION_ENVIRONMENT)
        if plan["selected"] == "cpu"
        else None
    )
    lammps_part = [str(executable), *plan["command_flags"], "-in", "soft_eq.input"]
    command = lammps_part
    if plan["selected"] == "kokkos" and plan["kokkos_threads"] > 1:
        command, affinity_plan = build_lammps_kokkos_threaded_command(
            str(args.mpiexec),
            int(plan["kokkos_threads"]),
            lammps_part,
        )
        plan["cpu_affinity_plan"] = affinity_plan
    elif plan["mpi_ranks"] > 1:
        if plan["selected"] == "cpu":
            command, affinity_plan = build_lammps_cpu_mpi_command(
                str(args.mpiexec),
                int(plan["mpi_ranks"]),
                lammps_part,
            )
        else:
            affinity_plan = None
            command = [
                str(args.mpiexec),
                "--bind-to",
                "none",
                "--map-by",
                "slot",
                "-n",
                str(plan["mpi_ranks"]),
                *lammps_part,
            ]
        plan["cpu_affinity_plan"] = affinity_plan
    else:
        plan["cpu_affinity_plan"] = None
    return command, plan


def run_lammps_logged(
    command: list[str],
    cwd: Path,
    log: Path,
    env: dict[str, str],
    affinity_plan: dict[str, Any] | None,
    affinity_dir: Path | None,
    *,
    timeout_s: float = LAMMPS_AFFINITY_AUDIT_TIMEOUT_S,
) -> tuple[int, dict[str, Any]]:
    if not affinity_plan or not affinity_plan.get("required"):
        return run_logged(command, cwd, log, env), {
            "accepted": True,
            "required": False,
            "reason": "LAMMPS launch does not use multi-rank CPU mode",
        }
    if affinity_dir is None:
        raise ValueError("CPU MPI LAMMPS launch requires an affinity audit directory")
    return run_rank_affinity_logged(
        command,
        cwd,
        log,
        env,
        affinity_plan,
        affinity_dir,
        timeout_s=timeout_s,
    )


def _collect_lammps_output(
    args: argparse.Namespace,
    command: list[str],
    acceleration_plan: dict[str, Any],
    returncode: int,
    collection_mode: str,
) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    intermol_dir = workdir / "intermol"
    final_data = intermol_dir / "soft_min.lammps-data"
    trajectory = intermol_dir / "soft_min.lammpstrj"
    engine_log = intermol_dir / "log.lammps"
    engine_text = (
        engine_log.read_text(encoding="utf-8", errors="replace")
        if engine_log.is_file()
        else ""
    )
    health = lammps_engine_health(engine_text)
    health_passed = bool(health["passed"])
    complete = (
        returncode == 0 and final_data.is_file() and trajectory.is_file()
        and final_data.stat().st_size > 0 and trajectory.stat().st_size > 0
        and engine_log.is_file() and "Total wall time" in engine_text
        and health_passed
    )
    if not complete:
        raise RuntimeError("LAMMPS stage failed or produced incomplete output")
    soft_gro = workdir / "soft_min.gro"
    write_gro_from_lammps(
        final_data,
        None,
        soft_gro,
        f"{args.system} make_dry-style InterMol/LAMMPS soft cleanup",
        workdir / "conf.gro",
    )
    centered = workdir / "soft_min_z_centered.gro"
    centering = (
        preserve_fixed_z_gro(
            soft_gro,
            centered,
            target_height_nm=args.fixed_box_height_nm,
        )
        if args.fixed_box_height_nm is not None
        else center_gro_z(soft_gro, centered)
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "make_dry_style_lammps_soft_npt",
        "success": complete,
        "collection_mode": collection_mode,
        "command": command,
        "returncode": returncode,
        "ranks": acceleration_plan["mpi_ranks"],
        "lammps_acceleration": acceleration_plan,
        "final_data": str(final_data),
        "trajectory": str(trajectory),
        "engine_log": str(engine_log),
        "engine_health": health,
        "engine_health_passed": health_passed,
        "restart_policy": lammps_restart_policy(intermol_dir),
        "soft_gro": str(soft_gro),
        "centered_gro": str(centered),
        "z_centering": centering,
        "target_box_height_nm": args.fixed_box_height_nm,
        "fixed_z_box_policy_version": (
            FIXED_Z_BOX_POLICY_VERSION
            if args.fixed_box_height_nm is not None
            else None
        ),
        "lammps_wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION
            if args.fixed_box_height_nm is not None
            else None
        ),
        "lammps_wall_model": (
            dry2d_lammps_wall_model()
            if args.fixed_box_height_nm is not None
            else None
        ),
    }
    write_json(workdir / "lammps_stage_audit.json", audit)
    return audit


def run_lammps(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    intermol_dir = workdir / "intermol"
    affinity_root = intermol_dir / "lammps_affinity"
    attempts: list[dict[str, Any]] = []

    def execute_attempt(
        command: list[str],
        plan: dict[str, Any],
        *,
        label: str,
        stdout_path: Path,
    ) -> tuple[int, dict[str, Any]]:
        affinity_plan = plan.get("cpu_affinity_plan")
        affinity_dir = (
            affinity_root / label
            if affinity_plan and affinity_plan.get("required")
            else None
        )
        env = lammps_stage_environment(
            os.environ.copy(),
            affinity_plan=affinity_plan,
            affinity_dir=affinity_dir,
        )
        if plan["selected"] == "cpu":
            # CPU force styles are valid even when the MPI executable is linked
            # to CUDA.  Keep that child process away from CUDA-aware Open MPI,
            # UCX, and every GPU; the parent environment remains unchanged for
            # later GROMACS GPU stages.
            env = cpu_lammps_environment(env)
        returncode, affinity_audit = run_lammps_logged(
            command,
            intermol_dir,
            stdout_path,
            env,
            affinity_plan,
            affinity_dir,
        )
        attempts.append(
            {
                "selected": plan["selected"],
                "command": command,
                "returncode": returncode,
                "stdout": str(stdout_path),
                "cpu_affinity": affinity_audit,
                "cpu_isolation_policy": (
                    CPU_LAMMPS_ISOLATION_POLICY_VERSION
                    if plan["selected"] == "cpu"
                    else None
                ),
                "stage_environment": (
                    {
                        key: env.get(key)
                        for key in CPU_LAMMPS_ISOLATION_ENVIRONMENT
                    }
                    if plan["selected"] == "cpu"
                    else None
                ),
            }
        )
        write_json(
            workdir / "lammps_rank_affinity_audit.json",
            {
                "created_at": utc_timestamp(),
                "phase": "lammps_rank_affinity",
                "success": all(
                    bool(item["cpu_affinity"].get("accepted"))
                    for item in attempts
                ),
                "attempts": attempts,
            },
        )
        if affinity_audit.get("required") and not affinity_audit.get("accepted"):
            failures = "; ".join(affinity_audit.get("failures", []))
            raise RuntimeError(
                "LAMMPS CPU MPI affinity validation failed before the soft-potential "
                f"stage could continue: {failures}. Inspect "
                f"{workdir / 'lammps_rank_affinity_audit.json'}"
            )
        return returncode, affinity_audit

    command, acceleration_plan = _lammps_launch(args)
    rc, affinity_audit = execute_attempt(
        command,
        acceleration_plan,
        label=f"initial_{acceleration_plan['selected']}",
        stdout_path=intermol_dir / "lammps.stdout",
    )
    # Never launch a second LAMMPS mode after a GPU/Kokkos process has entered
    # the runtime and failed.  In particular, do not let many concurrent jobs
    # immediately re-enter the NVIDIA driver through CUDA-aware MPI fallback.
    # A fresh, explicitly requested CPU run is the only supported recovery.
    acceleration_plan["runtime_attempts"] = attempts
    acceleration_plan["runtime_affinity_audit"] = affinity_audit
    return _collect_lammps_output(
        args, command, acceleration_plan, rc, "executed_and_collected"
    )


def collect_lammps(args: argparse.Namespace) -> dict[str, Any]:
    """Validate and convert a completed external LAMMPS result without rerunning it."""
    command, acceleration_plan = _lammps_launch(args)
    return _collect_lammps_output(
        args, command, acceleration_plan, 0, "existing_completed_output"
    )


def parse_maximum_force(log_path: Path) -> float | None:
    if not log_path.is_file():
        return None
    matches = re.findall(
        r"Maximum force\s+=\s+([0-9.eE+-]+)",
        log_path.read_text(encoding="utf-8", errors="replace"),
    )
    return float(matches[-1]) if matches else None


def core_geometry_accepted(qc: dict[str, Any]) -> bool:
    """Hard local geometry gates; finite-stiffness improper deviations are warnings."""
    return bool(
        int(qc.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(qc.get("bond", {}).get("fail_count", -1)) == 0
        and int(qc.get("angle", {}).get("missing_params", -1)) == 0
        and int(qc.get("angle", {}).get("fail_count", -1)) == 0
        and int(qc.get("detect", {}).get("piercing_count", -1)) == 0
    )


def acceleration_args(args: argparse.Namespace) -> list[str]:
    if args.acceleration == "gpu":
        return [
            "-nb", "gpu", "-pme", "cpu", "-bonded", "cpu",
            "-gpu_id", str(args.gpu_id),
        ]
    return ["-nb", "cpu", "-pme", "cpu", "-bonded", "cpu"]


def _qc_parameter_kwargs(args: argparse.Namespace) -> dict[str, Path]:
    ffnonbonded = getattr(args, "qc_ffnonbonded", None)
    ffbonded = getattr(args, "qc_ffbonded", None)
    if (ffnonbonded is None) != (ffbonded is None):
        raise ValueError("--qc-ffnonbonded and --qc-ffbonded must be provided together")
    return (
        {"ffnonbonded": ffnonbonded, "ffbonded": ffbonded}
        if ffnonbonded is not None
        else {}
    )


def run_gromacs(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    qc_kwargs = _qc_parameter_kwargs(args)
    _resolve_qc_parameter_paths(workdir, **qc_kwargs)
    mdp = workdir / "opt_2D.mdp"
    mdp.write_text(OPT_2D_MDP, encoding="utf-8")
    wall_contract = preflight_gromacs_wall_contract(
        workdir / "topol.top",
        mdp,
        audit_path=workdir / "opt_2D_gromacs_wall_preflight.json",
        stage="make_dry_gromacs_em",
    )
    grompp = [
        args.gmx, "grompp", "-f", mdp.name, "-c", "soft_min_z_centered.gro",
        "-p", "topol.top", "-o", "opt.tpr", "-maxwarn", "1",
    ]
    grompp_rc = run_logged(grompp, workdir, workdir / "opt_grompp.log")
    if grompp_rc != 0:
        raise RuntimeError("GROMACS grompp failed; inspect opt_grompp.log")
    mdrun = [
        args.gmx, "mdrun", "-ntmpi", "1", "-ntomp", str(args.ntomp),
        "-deffnm", "opt", *acceleration_args(args), "-cpt", "4", "-v",
    ]
    mdrun_rc = run_logged(mdrun, workdir, workdir / "opt_mdrun.stdout")
    force = parse_maximum_force(workdir / "opt.log")
    if mdrun_rc != 0 or not (workdir / "opt.gro").is_file():
        raise RuntimeError("GROMACS EM failed; inspect opt_mdrun.stdout and opt.log")
    qc = _qc(workdir, "opt.gro", "final_make_dry_cleanup_qc", args.jobs, **qc_kwargs)
    accepted = force is not None and force < 500.0 and core_geometry_accepted(qc)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "make_dry_style_gromacs_em_and_final_qc",
        "success": accepted,
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "acceleration": args.acceleration,
        "mdrun_returncode": mdrun_rc,
        "maximum_force_kj_mol_nm": force,
        "final_gro": str(workdir / "opt.gro"),
        "final_qc": qc,
        "gromacs_wall_contract": wall_contract,
        "acceptance": {
            "Fmax_lt_500": force is not None and force < 500.0,
            "bond_fail_count": qc.get("bond", {}).get("fail_count"),
            "angle_fail_count": qc.get("angle", {}).get("fail_count"),
            "piercing_count": qc.get("detect", {}).get("piercing_count"),
            "planarity_failure_count": qc.get("planarity", {}).get("failure_count"),
        },
    }
    write_json(workdir / "final_cleanup_audit.json", audit)
    return audit


def run_repair(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    qc_kwargs = _qc_parameter_kwargs(args)
    forcefield_paths = _resolve_qc_parameter_paths(workdir, **qc_kwargs)[:2]
    if forcefield_paths is not None:
        forcefield_link = workdir / "10Q5.ff"
        if not forcefield_link.exists() and not forcefield_link.is_symlink():
            forcefield_link.symlink_to(forcefield_paths[0].parent)

    current_gro = "opt.gro"
    final_qc = _qc(workdir, current_gro, "make_dry_repair_initial", args.jobs, **qc_kwargs)
    attempts: list[dict[str, Any]] = []
    accepted = False
    final_em: dict[str, Any] = {}
    final_gro = current_gro
    for attempt in range(1, args.repair_attempts + 1):
        prefix = f"make_dry_repair_attempt{attempt}"
        if attempt == 1 and args.repair_pre_em_gro is not None:
            resume_path = args.repair_pre_em_gro
            if not resume_path.is_absolute():
                resume_path = workdir / resume_path
            resume_path = resume_path.resolve()
            if not resume_path.is_file():
                raise FileNotFoundError(f"Repair pre-EM GRO does not exist: {resume_path}")
            try:
                pre_em_gro = str(resume_path.relative_to(workdir))
            except ValueError:
                pre_em_gro = str(resume_path)
            pre_em_qc = _qc(
                workdir, pre_em_gro, f"{prefix}_resumed_pre_em_qc", args.jobs,
                **qc_kwargs,
            )
            if not core_geometry_accepted(pre_em_qc):
                raise RuntimeError(
                    "Refusing --repair-pre-em-gro because its core geometry QC is not clean"
                )
            repair_rounds = [
                {
                    "phase": "resume_from_audited_pre_em_structure",
                    "gro": str(resume_path),
                    "qc": pre_em_qc,
                }
            ]
        else:
            pre_em_gro, pre_em_qc, repair_rounds = _repair_to_pre_em_clean(
                workdir,
                current_gro,
                final_qc,
                prefix,
                args.jobs,
                args.ntomp,
                str(args.lammps),
                str(args.mpiexec),
                **qc_kwargs,
            )
        final_gro, final_em = _run_lbfgs(
            workdir,
            pre_em_gro,
            f"{prefix}_final_lbfgs",
            args.gmx,
            args.ntomp,
            args.acceleration == "gpu",
            mdp_text=(CPU_REPAIR_LBFGS_MDP if args.acceleration == "cpu" else None),
        )
        final_qc = (
            _qc(workdir, final_gro, f"{prefix}_final_qc", args.jobs, **qc_kwargs)
            if (workdir / final_gro).is_file()
            else {}
        )
        accepted = bool(final_em.get("lbfgs_ok") and core_geometry_accepted(final_qc))
        attempts.append(
            {
                "attempt": attempt,
                "input_gro": current_gro,
                "pre_em_gro": pre_em_gro,
                "pre_em_qc": pre_em_qc,
                "repair_rounds": repair_rounds,
                "final_gro": final_gro,
                "final_em": final_em,
                "final_qc": final_qc,
                "accepted": accepted,
            }
        )
        if accepted:
            break
        current_gro = final_gro

    acceptance = {
        "Fmax": final_em.get("maximum_force"),
        "missing_params": final_qc.get("bond", {}).get("missing_param_count"),
        "bond_fail_count": final_qc.get("bond", {}).get("fail_count"),
        "angle_missing_params": final_qc.get("angle", {}).get("missing_params"),
        "angle_fail_count": final_qc.get("angle", {}).get("fail_count"),
        "piercing_count": final_qc.get("detect", {}).get("piercing_count"),
        "planarity_failure_count": final_qc.get("planarity", {}).get("failure_count"),
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "post_make_dry_crosspargen_geometry_repair",
        "success": accepted,
        "start_gro": "opt.gro",
        "final_gro": str(workdir / final_gro),
        "attempts": attempts,
        "acceptance": acceptance,
        "acceleration": args.acceleration,
        "repair_pre_em_gro": (
            str(args.repair_pre_em_gro) if args.repair_pre_em_gro is not None else None
        ),
    }
    write_json(workdir / "post_make_dry_repair_audit.json", audit)
    return audit


def run_tight_em(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    _resolve_qc_parameter_paths(workdir, **_qc_parameter_kwargs(args))
    repair_audit = json.loads(
        (workdir / "post_make_dry_repair_audit.json").read_text(encoding="utf-8")
    )
    start_gro = Path(repair_audit["final_gro"]).name
    mdp = workdir / "tight_planarity_2D_lbfgs.mdp"
    mdp.write_text(TIGHT_2D_LBFGS_MDP, encoding="utf-8")
    grompp = [
        args.gmx,
        "grompp",
        "-f",
        mdp.name,
        "-c",
        start_gro,
        "-p",
        "topol.top",
        "-o",
        "tight_planarity_2D_lbfgs.tpr",
        "-maxwarn",
        "1",
    ]
    grompp_rc = run_logged(grompp, workdir, workdir / "tight_planarity_2D_lbfgs_grompp.log")
    if grompp_rc != 0:
        raise RuntimeError("Tight GROMACS grompp failed")
    mdrun = [
        args.gmx,
        "mdrun",
        "-ntmpi",
        "1",
        "-ntomp",
        str(args.ntomp),
        "-deffnm",
        "tight_planarity_2D_lbfgs",
        *acceleration_args(args),
        "-v",
    ]
    mdrun_rc = run_logged(mdrun, workdir, workdir / "tight_planarity_2D_lbfgs_mdrun.log")
    force = parse_maximum_force(workdir / "tight_planarity_2D_lbfgs.log")
    final_gro = "tight_planarity_2D_lbfgs.gro"
    if mdrun_rc != 0 or not (workdir / final_gro).is_file():
        raise RuntimeError("Tight GROMACS EM failed")
    qc = _qc(
        workdir, final_gro, "tight_planarity_2D_lbfgs_final_qc", args.jobs,
        **_qc_parameter_kwargs(args),
    )
    accepted = bool(force is not None and force < 500.0 and core_geometry_accepted(qc))
    audit = {
        "created_at": utc_timestamp(),
        "phase": "tight_2D_lbfgs_planarity_validation",
        "success": accepted,
        "start_gro": start_gro,
        "final_gro": str(workdir / final_gro),
        "maximum_force_kj_mol_nm": force,
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "acceleration": args.acceleration,
        "mdrun_returncode": mdrun_rc,
        "final_qc": qc,
    }
    write_json(workdir / "tight_planarity_2D_lbfgs_audit.json", audit)
    return audit


def run_restore_box(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    repair_audit = json.loads(
        (workdir / "post_make_dry_repair_audit.json").read_text(encoding="utf-8")
    )
    repaired_gro = Path(repair_audit["final_gro"]).name
    output_name, restore = _restore_box_floor(
        workdir,
        repaired_gro,
        "conf.gro",
        "make_dry_repair_final_2d",
        fixed_z_nm=args.fixed_box_height_nm,
    )
    required_name = "make_dry_repair_final_2d_box_restored.gro"
    if output_name != required_name:
        shutil.copy2(workdir / output_name, workdir / required_name)
        output_name = required_name
        restore["copied_without_box_expansion"] = True
        restore["output_gro"] = output_name
    success = (workdir / output_name).is_file()
    audit = {
        "created_at": utc_timestamp(),
        "phase": "bonded_z_image_and_2D_box_restore",
        "success": success,
        "repaired_gro": repaired_gro,
        "output_gro": str(workdir / output_name),
        "restore": restore,
    }
    write_json(workdir / "make_dry_repair_final_2d_box_restore_audit.json", audit)
    return audit


def run_final_2d_em(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    _resolve_qc_parameter_paths(workdir, **_qc_parameter_kwargs(args))
    start_gro = "make_dry_repair_final_2d_box_restored.gro"
    mdp = workdir / "final_2D_em.mdp"
    mdp.write_text(OPT_2D_MDP, encoding="utf-8")
    grompp = [
        args.gmx,
        "grompp",
        "-f",
        mdp.name,
        "-c",
        start_gro,
        "-p",
        "topol.top",
        "-o",
        "final_2D_em.tpr",
        "-maxwarn",
        "1",
    ]
    grompp_rc = run_logged(grompp, workdir, workdir / "final_2D_em_grompp.log")
    if grompp_rc != 0:
        raise RuntimeError("Final 2D GROMACS grompp failed")
    mdrun = [
        args.gmx,
        "mdrun",
        "-ntmpi",
        "1",
        "-ntomp",
        str(args.ntomp),
        "-deffnm",
        "final_2D_em",
        *acceleration_args(args),
        "-v",
    ]
    mdrun_rc = run_logged(mdrun, workdir, workdir / "final_2D_em_mdrun.log")
    force = parse_maximum_force(workdir / "final_2D_em.log")
    final_gro = "final_2D_em.gro"
    if mdrun_rc != 0 or not (workdir / final_gro).is_file():
        raise RuntimeError("Final 2D GROMACS EM failed")
    qc = _qc(
        workdir, final_gro, "final_2D_em_qc", args.jobs,
        **_qc_parameter_kwargs(args),
    )
    membrane_qc = run_membrane_visual_geometry_qc(
        workdir,
        gro=final_gro,
        prefix="final_2D_em_membrane_geometry_qc",
        pbc_dimensions="xy",
    )
    core_geometry_accepted = (
        int(qc.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(qc.get("bond", {}).get("fail_count", -1)) == 0
        and int(qc.get("angle", {}).get("missing_params", -1)) == 0
        and int(qc.get("angle", {}).get("fail_count", -1)) == 0
        and int(qc.get("detect", {}).get("piercing_count", -1)) == 0
        and membrane_qc.get("accepted_membrane_geometry") is True
    )
    accepted = bool(force is not None and force < 500.0 and core_geometry_accepted)
    visualization = write_xy_unwrapped_gro_for_visualization(
        workdir,
        gro=final_gro,
        output="final_2D_em_xy_unwrapped_visualization.gro",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "final_2D_gromacs_em_and_membrane_qc",
        "success": accepted,
        "start_gro": start_gro,
        "final_gro": str(workdir / final_gro),
        "maximum_force_kj_mol_nm": force,
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "acceleration": args.acceleration,
        "mdrun_returncode": mdrun_rc,
        "final_qc": qc,
        "membrane_geometry_qc": membrane_qc,
        "visualization_only_copy": visualization,
        "acceptance_policy": {
            "hard_gates": [
                "Fmax < 500 kJ mol-1 nm-1",
                "missing bond/angle parameters = 0",
                "bond_fail = 0",
                "angle_fail = 0",
                "piercing = 0",
                "z-crossing bonds = 0",
                "out-of-box atoms = 0",
                "whole-ring planarity failures = 0",
            ],
            "improper_out_of_plane_policy": (
                "audited_warning; finite OPLS improper stiffness permits local "
                "steric/network-strain deviations when complete aromatic rings remain planar"
            ),
        },
    }
    write_json(workdir / "final_2D_cleanup_audit.json", audit)
    return audit


def run_connectivity(args: argparse.Namespace) -> dict[str, Any]:
    workdir = args.workdir.resolve()
    coordinate_name = "final_2D_em.gro"
    excluded_resnames = tuple(
        dict.fromkeys(args.excluded_resname or ["CL", "BR", "NA"])
    )
    connectivity = audit_network_connectivity(
        workdir / "topol.top",
        workdir / coordinate_name,
        excluded_resnames=excluded_resnames,
        crosslinker_resname=args.crosslinker_resname,
        expected_crosslinker_external_bonds=2,
    )
    connectivity_path = workdir / "final_network_connectivity_audit.json"
    write_json(connectivity_path, connectivity)

    final_audit_path = workdir / "final_2D_cleanup_audit.json"
    final_audit = json.loads(final_audit_path.read_text(encoding="utf-8"))
    connectivity_summary = {
        key: value
        for key, value in connectivity.items()
        if key != "crosslinkers"
    }
    connectivity_summary["full_audit"] = str(connectivity_path)
    final_audit["network_connectivity"] = connectivity_summary
    final_audit["success"] = bool(
        final_audit.get("success") and connectivity.get("accepted")
    )
    hard_gates = final_audit.setdefault("acceptance_policy", {}).setdefault(
        "hard_gates", []
    )
    connectivity_gate = (
        "after excluding free counterions: exactly one connected component covering "
        "all covalent-network atoms, with every XLK having two external bonds"
    )
    if connectivity_gate not in hard_gates:
        hard_gates.append(connectivity_gate)
    write_json(final_audit_path, final_audit)
    return {
        "phase": "final_covalent_network_connectivity_qc",
        "success": bool(connectivity["accepted"]),
        "audit": str(connectivity_path),
        "component_count": connectivity["component_count"],
        "network_atom_count": connectivity["network_atom_count"],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "stage",
        choices=(
            "prepare",
            "lammps",
            "collect-lammps",
            "gromacs",
            "repair",
            "tight-em",
            "restore-box",
            "final-2d",
            "connectivity",
        ),
    )
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--source-gro", type=Path)
    parser.add_argument("--source-top", type=Path)
    parser.add_argument(
        "--intermol-python", type=Path,
        default=Path(sys.executable),
    )
    parser.add_argument(
        "--lammps", type=Path,
        default=Path(shutil.which("lmp") or "lmp"),
    )
    parser.add_argument(
        "--lammps-cpu",
        type=Path,
        default=(
            Path(os.environ["CROSSPARGEN_LAMMPS_CPU"])
            if os.environ.get("CROSSPARGEN_LAMMPS_CPU")
            else None
        ),
        help=(
            "Optional CPU LAMMPS executable. Explicit CPU mode permits a "
            "CUDA-linked MPI build under stage-local CUDA/MPI isolation; "
            "automatic selection requires a genuinely CPU-only executable."
        ),
    )
    parser.add_argument(
        "--mpiexec", type=Path,
        default=Path(shutil.which("mpiexec") or "mpiexec"),
    )
    parser.add_argument("--lammps-ranks", type=int, default=8)
    parser.add_argument(
        "--lammps-gpu-ranks",
        type=int,
        default=1,
        help="MPI ranks for GPU/Kokkos mode (default: one rank per visible GPU).",
    )
    parser.add_argument(
        "--lammps-kokkos-threads",
        type=int,
        default=1,
        help=(
            "OpenMP host threads for one Kokkos GPU rank. Values above one "
            "require a CUDA+OpenMP Kokkos build."
        ),
    )
    parser.add_argument(
        "--lammps-acceleration",
        choices=ACCELERATION_MODES,
        default="auto",
        help="Select CPU, GPU-package, KOKKOS-CUDA, or capability-driven auto mode.",
    )
    parser.add_argument("--lammps-gpu-id", type=int, default=0)
    parser.add_argument(
        "--lammps-gpu-architecture",
        default=os.environ.get("CROSSPARGEN_GPU_ARCH"),
        help=(
            "Required native CUDA architecture such as sm_89. GPU execution "
            "is rejected unless cuobjdump finds this native cubin."
        ),
    )
    parser.add_argument("--run-steps", type=int, default=200000)
    parser.add_argument(
        "--fixed-box-height-nm",
        type=float,
        help=(
            "Immutable physical z-wall separation for dry2d. Enables xy-only "
            "periodicity and forbids atom-wise z reimaging or box expansion."
        ),
    )
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--gpu-id", type=int, default=0)
    parser.add_argument("--acceleration", choices=("gpu", "cpu"), default="gpu")
    parser.add_argument("--jobs", type=int, default=32)
    parser.add_argument(
        "--qc-ffnonbonded", type=Path,
        help="Bond/angle QC atom-type parameters; relative paths resolve from --workdir.",
    )
    parser.add_argument(
        "--qc-ffbonded", type=Path,
        help="Bond/angle QC bonded parameters; provide with --qc-ffnonbonded.",
    )
    parser.add_argument("--repair-attempts", type=int, default=3)
    parser.add_argument(
        "--repair-pre-em-gro",
        type=Path,
        help="Resume repair from a core-QC-clean pre-EM GRO and skip the first soft stage",
    )
    parser.add_argument("--system", default="CrossParGen")
    parser.add_argument("--excluded-resname", action="append", default=[])
    parser.add_argument("--crosslinker-resname", default="XLK")
    args = parser.parse_args()
    if (args.qc_ffnonbonded is None) != (args.qc_ffbonded is None):
        parser.error("--qc-ffnonbonded and --qc-ffbonded must be provided together")
    if args.stage == "prepare":
        if args.source_gro is None or args.source_top is None:
            parser.error("prepare requires --source-gro and --source-top")
        result = prepare(args)
    elif args.stage == "lammps":
        result = run_lammps(args)
    elif args.stage == "collect-lammps":
        result = collect_lammps(args)
    elif args.stage == "gromacs":
        result = run_gromacs(args)
    elif args.stage == "repair":
        result = run_repair(args)
    elif args.stage == "tight-em":
        result = run_tight_em(args)
    elif args.stage == "restore-box":
        result = run_restore_box(args)
    elif args.stage == "final-2d":
        result = run_final_2d_em(args)
    else:
        result = run_connectivity(args)
    print(json.dumps({"success": result["success"], "phase": result["phase"]}))
    return 0 if result["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
