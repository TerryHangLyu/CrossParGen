from __future__ import annotations

from pathlib import Path
import re
from typing import Any


FIXED_Z_BOX_POLICY_VERSION = "dry2d_fixed_physical_z_v1"
# The validated LAMMPS wall/lj126 declaration uses a 2.5 A cutoff. Initial
# rigid-chain packing therefore reserves this physical wall-interaction layer.
DRY2D_WALL_CUTOFF_NM = 0.25


class TargetBoxInfeasibleError(RuntimeError):
    """The structure cannot fit in the requested nonperiodic z interval."""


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
