from __future__ import annotations

from pathlib import Path

import pytest

from crosspargen.fixed_z_box import (
    DRY2D_WALL_CUTOFF_NM,
    TargetBoxInfeasibleError,
    audit_gro_wall_clearance,
    enforce_fixed_z_gro,
    enforce_fixed_z_lammps_data,
    enforce_nonperiodic_z_lammps_input,
)


def _write_gro(path: Path, z_values: list[float], box_z: float) -> None:
    rows = ["test", f"{len(z_values):5d}"]
    for index, z in enumerate(z_values, start=1):
        rows.append(
            f"{1:5d}{'RES':>5s}{('C' + str(index))[:5]:>5s}{index:5d}"
            f"{0.1 * index:8.3f}{0.2 * index:8.3f}{z:8.3f}"
        )
    rows.append(f"{2.0:10.5f}{2.0:10.5f}{box_z:10.5f}")
    path.write_text("\n".join(rows) + "\n", encoding="ascii")


def test_fixed_z_gro_uses_one_global_translation_and_exact_height(tmp_path: Path) -> None:
    source = tmp_path / "source.gro"
    output = tmp_path / "fixed.gro"
    _write_gro(source, [-0.2, 0.4, 5.6], 8.0)

    audit = enforce_fixed_z_gro(source, output, target_height_nm=6.0)
    lines = output.read_text(encoding="ascii").splitlines()
    z_values = [float(line[36:44]) for line in lines[2:5]]

    assert float(lines[-1].split()[2]) == 6.0
    assert z_values == pytest.approx([0.1, 0.7, 5.9], abs=1.0e-3)
    assert z_values[1] - z_values[0] == pytest.approx(0.6, abs=1.0e-3)
    assert z_values[2] - z_values[1] == pytest.approx(5.2, abs=1.0e-3)
    assert audit["per_atom_z_wrapping"] is False


def test_fixed_z_gro_rejects_structure_taller_than_target(tmp_path: Path) -> None:
    source = tmp_path / "source.gro"
    _write_gro(source, [0.0, 6.01], 8.0)

    with pytest.raises(TargetBoxInfeasibleError, match="target_box_infeasible"):
        enforce_fixed_z_gro(
            source,
            tmp_path / "fixed.gro",
            target_height_nm=6.0,
        )


def test_fixed_z_lammps_contract_keeps_coordinates_and_sets_nonperiodic_boundary(
    tmp_path: Path,
) -> None:
    data = tmp_path / "conf.lmp"
    data.write_text(
        "test\n\n2 atoms\n\n0 20 xlo xhi\n0 20 ylo yhi\n-3 63 zlo zhi\n\n"
        "Atoms\n\n1 1 1 0 1 2 0.1\n2 1 1 0 1 2 59.9\n\n",
        encoding="ascii",
    )
    audit = enforce_fixed_z_lammps_data(data, target_height_nm=6.0)
    assert "0.000000 60.000000 zlo zhi" in data.read_text(encoding="ascii")
    assert audit["coordinates_shifted"] is False

    input_path = tmp_path / "soft.input"
    input_path.write_text(
        "boundary p p p\nfix wall_lo all wall/lj126 zlo 0.0 1 1 2.5 units box pbc yes\n",
        encoding="ascii",
    )
    enforce_nonperiodic_z_lammps_input(input_path)
    text = input_path.read_text(encoding="ascii")
    assert "boundary p p f" in text
    assert "pbc yes" not in text


def test_wall_clearance_audit_separates_counterion_and_network_violations(
    tmp_path: Path,
) -> None:
    gro = tmp_path / "wall_violation.gro"
    gro.write_text(
        "wall check\n3\n"
        f"{1:5d}{'POL':<5s}{'C1':>5s}{1:5d}{0.5:8.3f}{0.5:8.3f}{0.100:8.3f}\n"
        f"{1:5d}{'POL':<5s}{'C2':>5s}{2:5d}{0.5:8.3f}{0.5:8.3f}{5.000:8.3f}\n"
        f"{2:5d}{'CL':<5s}{'CL':>5s}{3:5d}{1.0:8.3f}{1.0:8.3f}{9.900:8.3f}\n"
        "  2.00000  2.00000 10.00000\n",
        encoding="ascii",
    )

    audit = audit_gro_wall_clearance(gro)

    assert audit["accepted"] is False
    assert audit["required_wall_clearance_nm"] == DRY2D_WALL_CUTOFF_NM
    assert audit["mobile_counterion_violation_count"] == 1
    assert audit["covalent_network_violation_count"] == 1
    assert {row["classification"] for row in audit["violations"]} == {
        "mobile_counterion",
        "covalent_network",
    }
