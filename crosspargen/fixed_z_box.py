from __future__ import annotations

import hashlib
from pathlib import Path
import re
from typing import Any


FIXED_Z_BOX_POLICY_VERSION = "dry2d_fixed_physical_z_v1"
# Keep the temporary LAMMPS wall, placement margins, and hard failure boundary
# as distinct physical policies.  The wall cutoff is at the LJ minimum, so the
# retained part of wall/lj126 is purely repulsive.  Placement remains more
# conservative, while the singularity guard is the only universal hard limit.
DRY2D_LAMMPS_WALL_MODEL_VERSION = "dry2d_lammps_wall_wca_v1"
DRY2D_LAMMPS_WALL_EPSILON_KCAL_MOL = 1.0
DRY2D_LAMMPS_WALL_SIGMA_A = 1.0
DRY2D_LAMMPS_WALL_CUTOFF_A = (
    2.0 ** (1.0 / 6.0) * DRY2D_LAMMPS_WALL_SIGMA_A
)
DRY2D_LAMMPS_WALL_CUTOFF_NM = DRY2D_LAMMPS_WALL_CUTOFF_A / 10.0
DRY2D_COUNTERION_PLACEMENT_MARGIN_NM = 0.25
DRY2D_INITIAL_PACKING_MARGIN_NM = 0.25
DRY2D_XLINK_PLACEMENT_MARGIN_A = 1.5
DRY2D_WALL_SINGULARITY_GUARD_NM = 0.10
DRY2D_WALL_CLEARANCE_POLICY_VERSION = "dry2d_wall_clearance_v3"

# Compatibility name retained for callers that imported the old symbol.  It
# now means the actual wall interaction cutoff, not a placement clearance.
DRY2D_WALL_CUTOFF_NM = DRY2D_LAMMPS_WALL_CUTOFF_NM


def dry2d_lammps_wall_model() -> dict[str, Any]:
    """Return the canonical temporary dry2d LAMMPS wall definition."""

    return {
        "policy_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
        "style": "wall/lj126",
        "epsilon_kcal_mol": DRY2D_LAMMPS_WALL_EPSILON_KCAL_MOL,
        "sigma_A": DRY2D_LAMMPS_WALL_SIGMA_A,
        "cutoff_A": DRY2D_LAMMPS_WALL_CUTOFF_A,
        "cutoff_nm": DRY2D_LAMMPS_WALL_CUTOFF_NM,
        "cutoff_definition": "2^(1/6) * sigma",
        "purely_repulsive_force_interval": True,
        "temporary_cleanup_wall": True,
    }


def dry2d_lammps_wall_fix_block() -> str:
    """Render the canonical lower and upper LAMMPS wall fixes."""

    epsilon = DRY2D_LAMMPS_WALL_EPSILON_KCAL_MOL
    sigma = DRY2D_LAMMPS_WALL_SIGMA_A
    cutoff = DRY2D_LAMMPS_WALL_CUTOFF_A
    return (
        "variable ztop equal zhi\n"
        "variable zbot equal zlo\n"
        f"fix wall_lo all wall/lj126 zlo v_zbot {epsilon:.9g} "
        f"{sigma:.9g} {cutoff:.9g} units box pbc yes\n"
        f"fix wall_hi all wall/lj126 zhi v_ztop {epsilon:.9g} "
        f"{sigma:.9g} {cutoff:.9g} units box pbc yes\n"
    )


class TargetBoxInfeasibleError(RuntimeError):
    """The structure cannot fit in the requested nonperiodic z interval."""


def gro_contains_resname(
    gro_path: Path,
    resnames: tuple[str, ...] = ("CL", "BR"),
) -> bool:
    """Return whether a GRO contains one of the requested residue names."""

    lines = gro_path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {gro_path}")
    atom_count = int(lines[1].strip())
    if len(lines) < atom_count + 3:
        raise ValueError(f"Truncated GRO file: {gro_path}")
    wanted = {name.upper() for name in resnames}
    return any(
        row[5:10].strip().upper() in wanted
        for row in lines[2 : 2 + atom_count]
    )


def audit_gro_residue_wall_margin(
    gro_path: Path,
    *,
    residue_names: tuple[str, ...],
    required_margin_nm: float,
    target_height_nm: float | None = None,
    tolerance_nm: float = 5.0e-4,
) -> dict[str, Any]:
    """Audit a residue subset against a placement margin in a fixed-z box."""

    if required_margin_nm < 0.0:
        raise ValueError("required_margin_nm must not be negative")
    lines = gro_path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {gro_path}")
    atom_count = int(lines[1].strip())
    if len(lines) < atom_count + 3:
        raise ValueError(f"Truncated GRO file: {gro_path}")
    box = [float(value) for value in lines[2 + atom_count].split()]
    if len(box) != 3:
        raise ValueError("Fixed dry2d residue audits require an orthorhombic GRO box")
    box_height_nm = float(target_height_nm if target_height_nm is not None else box[2])
    if box_height_nm <= 2.0 * required_margin_nm:
        raise TargetBoxInfeasibleError(
            "target_box_infeasible: residue wall margins leave no valid interval"
        )

    wanted = {name.upper() for name in residue_names}
    threshold = required_margin_nm - tolerance_nm
    selected_count = 0
    distances: list[float] = []
    violations: list[dict[str, Any]] = []
    for file_atom_index, line in enumerate(lines[2 : 2 + atom_count], start=1):
        resname = line[5:10].strip()
        if resname.upper() not in wanted:
            continue
        try:
            atom_id = int(line[15:20])
            atom_name = line[10:15].strip()
            z_nm = float(line[36:44])
        except ValueError as exc:
            raise ValueError(
                f"Cannot parse GRO atom line {file_atom_index}: {line!r}"
            ) from exc
        selected_count += 1
        lower_distance = z_nm
        upper_distance = box_height_nm - z_nm
        wall_distance = min(lower_distance, upper_distance)
        distances.append(wall_distance)
        if wall_distance < threshold:
            violations.append(
                {
                    "file_atom_index": file_atom_index,
                    "atom_id": atom_id,
                    "resname": resname,
                    "atom_name": atom_name,
                    "z_nm": z_nm,
                    "lower_wall_distance_nm": lower_distance,
                    "upper_wall_distance_nm": upper_distance,
                    "minimum_wall_distance_nm": wall_distance,
                }
            )

    return {
        "accepted": not violations,
        "policy": "dry2d_residue_wall_placement_margin_v1",
        "coordinates": str(gro_path.resolve()),
        "coordinates_sha256": hashlib.sha256(gro_path.read_bytes()).hexdigest(),
        "pbc_dimensions": "xy",
        "residue_names": sorted(wanted),
        "selected_atom_count": selected_count,
        "box_height_nm": box_height_nm,
        "required_margin_nm": required_margin_nm,
        "tolerance_nm": tolerance_nm,
        "minimum_selected_atom_wall_distance_nm": (
            min(distances) if distances else None
        ),
        "violation_count": len(violations),
        "violations": violations,
    }


def audit_gro_wall_clearance(
    gro_path: Path,
    *,
    required_clearance_nm: float = DRY2D_WALL_SINGULARITY_GUARD_NM,
    target_height_nm: float | None = None,
    tolerance_nm: float = 5.0e-4,
    counterion_resnames: tuple[str, ...] = ("CL", "BR"),
) -> dict[str, Any]:
    """Audit a fixed-z GRO before applying the physical LAMMPS walls."""

    if required_clearance_nm < 0.0:
        raise ValueError("required_clearance_nm must not be negative")
    lines = gro_path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {gro_path}")
    atom_count = int(lines[1].strip())
    if len(lines) < atom_count + 3:
        raise ValueError(f"Truncated GRO file: {gro_path}")
    box = [float(value) for value in lines[2 + atom_count].split()]
    if len(box) != 3:
        raise ValueError("Fixed dry2d wall audits require an orthorhombic GRO box")
    box_height_nm = float(target_height_nm if target_height_nm is not None else box[2])
    if box_height_nm <= 2.0 * required_clearance_nm:
        raise TargetBoxInfeasibleError(
            "target_box_infeasible: dry2d wall clearances leave no mobile interval"
        )

    violations: list[dict[str, Any]] = []
    counterion_distances: list[float] = []
    network_distances: list[float] = []
    counterion_names = {name.upper() for name in counterion_resnames}
    threshold = required_clearance_nm - tolerance_nm
    for file_atom_index, line in enumerate(lines[2 : 2 + atom_count], start=1):
        try:
            atom_id = int(line[15:20])
            resname = line[5:10].strip()
            atom_name = line[10:15].strip()
            z_nm = float(line[36:44])
        except ValueError as exc:
            raise ValueError(
                f"Cannot parse GRO atom line {file_atom_index}: {line!r}"
            ) from exc
        lower_distance = z_nm
        upper_distance = box_height_nm - z_nm
        wall_distance = min(lower_distance, upper_distance)
        classification = (
            "mobile_counterion"
            if resname.upper() in counterion_names
            else "covalent_network"
        )
        if classification == "mobile_counterion":
            counterion_distances.append(wall_distance)
        else:
            network_distances.append(wall_distance)
        if wall_distance < threshold:
            violations.append(
                {
                    "file_atom_index": file_atom_index,
                    "atom_id": atom_id,
                    "resname": resname,
                    "atom_name": atom_name,
                    "z_nm": z_nm,
                    "lower_wall_distance_nm": lower_distance,
                    "upper_wall_distance_nm": upper_distance,
                    "minimum_wall_distance_nm": wall_distance,
                    "classification": classification,
                }
            )

    counterion_violations = [
        row for row in violations if row["classification"] == "mobile_counterion"
    ]
    network_violations = [
        row for row in violations if row["classification"] == "covalent_network"
    ]
    return {
        "accepted": not violations,
        "policy": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        "coordinates": str(gro_path.resolve()),
        "pbc_dimensions": "xy",
        "atom_count": atom_count,
        "box_height_nm": box_height_nm,
        "required_wall_clearance_nm": required_clearance_nm,
        "wall_model": dry2d_lammps_wall_model(),
        "wall_interaction_cutoff_nm": DRY2D_LAMMPS_WALL_CUTOFF_NM,
        "hard_failure_boundary": (
            "wall_singularity_guard"
            if required_clearance_nm <= DRY2D_WALL_SINGULARITY_GUARD_NM
            else "caller_requested_clearance"
        ),
        "coordinates_sha256": hashlib.sha256(gro_path.read_bytes()).hexdigest(),
        "tolerance_nm": tolerance_nm,
        "z_sampling_interval_nm": [
            required_clearance_nm,
            box_height_nm - required_clearance_nm,
        ],
        "minimum_counterion_wall_distance_nm": (
            min(counterion_distances) if counterion_distances else None
        ),
        "minimum_covalent_network_wall_distance_nm": (
            min(network_distances) if network_distances else None
        ),
        "counterion_within_wall_interaction_cutoff_count": sum(
            distance < DRY2D_LAMMPS_WALL_CUTOFF_NM
            for distance in counterion_distances
        ),
        "covalent_network_within_wall_interaction_cutoff_count": sum(
            distance < DRY2D_LAMMPS_WALL_CUTOFF_NM
            for distance in network_distances
        ),
        "counterion_wall_clearance_passed": not counterion_violations,
        "covalent_network_wall_clearance_passed": not network_violations,
        "mobile_counterion_violation_count": len(counterion_violations),
        "covalent_network_violation_count": len(network_violations),
        "violation_count": len(violations),
        "violations": violations,
    }


def _target_box_error(*, span_nm: float, target_height_nm: float, source: Path) -> str:
    return (
        "target_box_infeasible: direct nonperiodic z span "
        f"{span_nm:.6f} nm exceeds target physical wall separation "
        f"{target_height_nm:.6f} nm for {source}"
    )


def enforce_fixed_z_gro(
    source: Path,
    output: Path,
    *,
    target_height_nm: float,
    tolerance_nm: float = 1.0e-6,
) -> dict[str, Any]:
    """Center one whole structure in a fixed nonperiodic z box.

    Only one global translation is applied. Individual atoms or connected
    components are never wrapped through z because dry2d uses pbc=xy.
    """

    if target_height_nm <= 0.0:
        raise ValueError("target_height_nm must be positive")
    lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {source}")
    atom_count = int(lines[1].strip())
    if len(lines) < atom_count + 3:
        raise ValueError(f"Truncated GRO file: {source}")
    box = [float(value) for value in lines[2 + atom_count].split()]
    if len(box) != 3:
        raise ValueError("Fixed dry2d z boxes require orthorhombic GRO boxes")
    z_values = [float(line[36:44]) for line in lines[2 : 2 + atom_count]]
    if not z_values:
        span = 0.0
        z_min = z_max = 0.5 * target_height_nm
    else:
        z_min = min(z_values)
        z_max = max(z_values)
        span = z_max - z_min
    if span > target_height_nm + tolerance_nm:
        raise TargetBoxInfeasibleError(
            _target_box_error(
                span_nm=span,
                target_height_nm=target_height_nm,
                source=source,
            )
        )
    shift = 0.5 * target_height_nm - 0.5 * (z_min + z_max)
    centered_min = z_min + shift
    centered_max = z_max + shift
    if centered_min < -tolerance_nm or centered_max > target_height_nm + tolerance_nm:
        raise TargetBoxInfeasibleError(
            _target_box_error(
                span_nm=span,
                target_height_nm=target_height_nm,
                source=source,
            )
        )

    output_lines = lines[:2]
    for line in lines[2 : 2 + atom_count]:
        z = float(line[36:44]) + shift
        output_lines.append(f"{line[:36]}{z:8.3f}{line[44:]}")
    output_box = [box[0], box[1], float(target_height_nm)]
    output_lines.append("".join(f"{value:10.5f}" for value in output_box))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(output_lines) + "\n", encoding="utf-8")
    return {
        "accepted": True,
        "policy": FIXED_Z_BOX_POLICY_VERSION,
        "pbc": "xy",
        "source": str(source),
        "output": str(output),
        "atom_count": atom_count,
        "input_box_nm": box,
        "output_box_nm": output_box,
        "target_box_height_nm": float(target_height_nm),
        "z_wall_planes_nm": [0.0, float(target_height_nm)],
        "z_min_before_nm": z_min,
        "z_max_before_nm": z_max,
        "z_span_nm": span,
        "global_z_translation_nm": shift,
        "z_min_after_nm": centered_min,
        "z_max_after_nm": centered_max,
        "per_atom_z_wrapping": False,
    }


def preserve_fixed_z_gro(
    source: Path,
    output: Path,
    *,
    target_height_nm: float,
    tolerance_nm: float = 1.0e-6,
) -> dict[str, Any]:
    """Stage an already positioned dry2d structure without translating it."""

    if target_height_nm <= 0.0:
        raise ValueError("target_height_nm must be positive")
    lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {source}")
    atom_count = int(lines[1].strip())
    if len(lines) < atom_count + 3:
        raise ValueError(f"Truncated GRO file: {source}")
    box = [float(value) for value in lines[2 + atom_count].split()]
    if len(box) != 3:
        raise ValueError("Fixed dry2d z boxes require orthorhombic GRO boxes")
    z_values = [float(line[36:44]) for line in lines[2 : 2 + atom_count]]
    z_min = min(z_values) if z_values else 0.5 * target_height_nm
    z_max = max(z_values) if z_values else 0.5 * target_height_nm
    if z_min < -tolerance_nm or z_max > target_height_nm + tolerance_nm:
        raise TargetBoxInfeasibleError(
            "target_box_infeasible: frozen post-counterion coordinates have z range "
            f"[{z_min:.6f}, {z_max:.6f}] nm outside [0, {target_height_nm:.6f}] "
            f"nm for {source}"
        )
    staged = lines[: 2 + atom_count]
    staged.append(
        "".join(f"{value:10.5f}" for value in (box[0], box[1], target_height_nm))
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(staged) + "\n", encoding="utf-8")
    return {
        "accepted": True,
        "policy": FIXED_Z_BOX_POLICY_VERSION,
        "source": str(source),
        "output": str(output),
        "atom_count": atom_count,
        "input_box_nm": box,
        "output_box_nm": [box[0], box[1], float(target_height_nm)],
        "target_box_height_nm": float(target_height_nm),
        "z_wall_planes_nm": [0.0, float(target_height_nm)],
        "z_min_before_nm": z_min,
        "z_max_before_nm": z_max,
        "z_span_nm": z_max - z_min,
        "global_z_translation_nm": 0.0,
        "z_min_after_nm": z_min,
        "z_max_after_nm": z_max,
        "per_atom_z_wrapping": False,
        "coordinates_frozen": True,
    }


def enforce_fixed_z_lammps_data(
    data_path: Path,
    *,
    target_height_nm: float,
    tolerance_a: float = 1.0e-5,
) -> dict[str, Any]:
    """Set a LAMMPS data box to 0..target z without changing atom images."""

    target_height_a = 10.0 * float(target_height_nm)
    lines = data_path.read_text(encoding="utf-8", errors="replace").splitlines()
    zline_idx: int | None = None
    atoms_idx: int | None = None
    next_section_idx = len(lines)
    section_names = {"Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"}
    for idx, raw in enumerate(lines):
        if re.match(
            r"^\s*[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+zlo\s+zhi\b",
            raw,
            flags=re.IGNORECASE,
        ):
            zline_idx = idx
        if raw.strip().startswith("Atoms"):
            atoms_idx = idx
        elif atoms_idx is not None and idx > atoms_idx and raw.strip() in section_names:
            next_section_idx = idx
            break
    if zline_idx is None or atoms_idx is None:
        raise RuntimeError(f"LAMMPS data lacks z bounds or Atoms section: {data_path}")
    z_values: list[float] = []
    for raw in lines[atoms_idx + 2 : next_section_idx]:
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        fields = raw.split()
        if len(fields) >= 7:
            z_values.append(float(fields[6]))
    if not z_values:
        raise RuntimeError(f"LAMMPS data has no atom coordinates: {data_path}")
    z_min = min(z_values)
    z_max = max(z_values)
    if z_min < -tolerance_a or z_max > target_height_a + tolerance_a:
        raise TargetBoxInfeasibleError(
            "target_box_infeasible: LAMMPS atom z range "
            f"[{z_min:.6f}, {z_max:.6f}] A lies outside fixed walls "
            f"[0, {target_height_a:.6f}] A in {data_path}"
        )
    old_fields = lines[zline_idx].split()
    old_bounds = [float(old_fields[0]), float(old_fields[1])]
    lines[zline_idx] = f"0.000000 {target_height_a:.6f} zlo zhi"
    data_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "accepted": True,
        "policy": FIXED_Z_BOX_POLICY_VERSION,
        "data_path": str(data_path),
        "input_z_bounds_A": old_bounds,
        "output_z_bounds_A": [0.0, target_height_a],
        "atom_z_min_A": z_min,
        "atom_z_max_A": z_max,
        "atom_z_span_A": z_max - z_min,
        "coordinates_shifted": False,
    }


def enforce_nonperiodic_z_lammps_input(input_path: Path) -> dict[str, Any]:
    """Make the dry2d LAMMPS stage periodic in xy and fixed in z."""

    text = input_path.read_text(encoding="utf-8")
    boundary_count = text.count("boundary p p p")
    if boundary_count != 1:
        raise RuntimeError(
            f"Expected one LAMMPS periodic boundary declaration in {input_path}, "
            f"found {boundary_count}"
        )
    text = text.replace("boundary p p p", "boundary p p f", 1)
    text = text.replace(" units box pbc yes", " units box")
    input_path.write_text(text, encoding="utf-8")
    return {
        "accepted": True,
        "policy": FIXED_Z_BOX_POLICY_VERSION,
        "input": str(input_path),
        "boundary": "p p f",
        "physical_z_walls": True,
    }
