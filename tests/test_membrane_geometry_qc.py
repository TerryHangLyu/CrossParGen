from pathlib import Path

from crosspargen.dry2d_integrated import _wrap_gro_xy_for_qc
from crosspargen.membrane_geometry_qc import run_membrane_visual_geometry_qc


def _write_single_atom_fixture(workdir: Path) -> None:
    (workdir / "conf.gro").write_text(
        "rounding fixture\n"
        "1\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{4.987:8.3f}{1.000:8.3f}{1.000:8.3f}\n"
        "4.98667 5.00000 5.00000\n",
        encoding="utf-8",
    )
    (workdir / "topol.top").write_text(
        "[ atoms ]\n"
        "1 opls_135 1 RES C1 1 0.0 12.011\n",
        encoding="utf-8",
    )


def test_out_of_box_tolerance_handles_gro_coordinate_rounding(tmp_path: Path) -> None:
    _write_single_atom_fixture(tmp_path)

    strict = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="strict",
        out_of_box_tol_nm=1.0e-4,
    )
    gro_precision = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="gro_precision",
        out_of_box_tol_nm=5.1e-4,
    )
    default_precision = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="default_precision",
    )

    assert strict["out_of_box_atom_count"] == 1
    assert strict["periodic_out_of_primary_cell_atom_count"] == 1
    assert strict["nonperiodic_out_of_box_atom_count"] == 0
    assert strict["out_of_box_tolerance_nm"] == 1.0e-4
    assert gro_precision["out_of_box_atom_count"] == 0
    assert gro_precision["out_of_box_tolerance_nm"] == 5.1e-4
    assert default_precision["out_of_box_atom_count"] == 0
    assert default_precision["out_of_box_tolerance_nm"] == 5.1e-4


def test_nonperiodic_z_out_of_box_remains_a_hard_failure(tmp_path: Path) -> None:
    (tmp_path / "conf.gro").write_text(
        "z boundary fixture\n"
        "1\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{1.000:8.3f}{1.000:8.3f}{5.010:8.3f}\n"
        "5.00000 5.00000 5.00000\n",
        encoding="utf-8",
    )
    (tmp_path / "topol.top").write_text(
        "[ atoms ]\n1 opls_135 1 RES C1 1 0.0 12.011\n",
        encoding="utf-8",
    )

    result = run_membrane_visual_geometry_qc(tmp_path, gro="conf.gro")

    assert result["out_of_box_atom_count"] == 1
    assert result["periodic_out_of_primary_cell_atom_count"] == 0
    assert result["nonperiodic_out_of_box_atom_count"] == 1
    assert result["accepted_membrane_geometry"] is False


def _write_ringless_chain_fixture(workdir: Path) -> None:
    points = [
        (1.000, 1.000, 1.000),
        (1.150, 1.000, 1.000),
        (1.300, 1.000, 1.000),
    ]
    gro_lines = ["ringless chain fixture", "3"]
    top_lines = ["[ atoms ]"]
    for atom_id, (x, y, z) in enumerate(points, start=1):
        gro_lines.append(
            f"{1:5d}{'LIN':<5}{f'C{atom_id}':>5}{atom_id:5d}"
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
        )
        top_lines.append(
            f"{atom_id} opls_135 1 LIN C{atom_id} {atom_id} 0.0 12.011"
        )
    gro_lines.append("3.00000 3.00000 3.00000")
    top_lines.extend(["", "[ bonds ]", "1 2", "2 3"])
    (workdir / "conf.gro").write_text(
        "\n".join(gro_lines) + "\n", encoding="utf-8"
    )
    (workdir / "topol.top").write_text(
        "\n".join(top_lines) + "\n", encoding="utf-8"
    )


def test_ringless_dry2d_planarity_is_not_applicable_and_passes(
    tmp_path: Path,
) -> None:
    _write_ringless_chain_fixture(tmp_path)

    result = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="ringless_dry2d",
        pbc_dimensions="xy",
    )

    assert result["ring_count"] == 0
    assert result["ring_planarity_applicable"] is False
    assert result["ring_planarity_passed"] is True
    assert result["ring_planarity_status"] == "not_applicable_no_supported_rings"
    assert result["accepted_membrane_geometry"] is True
    assert result["accepted_visual_geometry"] is True


def test_ringless_bulk3d_planarity_is_not_applicable_and_passes(
    tmp_path: Path,
) -> None:
    _write_ringless_chain_fixture(tmp_path)

    result = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="ringless_bulk3d",
        pbc_dimensions="xyz",
    )

    assert result["ring_count"] == 0
    assert result["ring_planarity_applicable"] is False
    assert result["ring_planarity_passed"] is True
    assert result["ring_planarity_status"] == "not_applicable_no_supported_rings"
    assert result["accepted_membrane_geometry"] is True
    assert result["accepted_visual_geometry"] is True


def test_periodic_xyz_z_boundary_is_not_a_hard_failure(tmp_path: Path) -> None:
    points = [
        (1.100, 1.000, 4.980),
        (1.031, 1.095, 0.010),
        (0.919, 1.059, 0.010),
        (0.919, 0.941, 4.980),
        (1.031, 0.905, 4.980),
    ]
    gro_lines = ["periodic z ring fixture", "5"]
    for atom_id, (x, y, z) in enumerate(points, start=1):
        atom_name = "N1" if atom_id == 1 else f"C{atom_id}"
        gro_lines.append(
            f"{1:5d}{'IMD':<5}{atom_name:>5}{atom_id:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    gro_lines.append("3.00000 3.00000 5.00000")
    (tmp_path / "conf.gro").write_text("\n".join(gro_lines) + "\n", encoding="utf-8")

    top_lines = ["[ atoms ]"]
    for atom_id in range(1, 6):
        atom_name = "N1" if atom_id == 1 else f"C{atom_id}"
        atom_type = "opls_503" if atom_id == 1 else "opls_145"
        top_lines.append(f"{atom_id} {atom_type} 1 IMD {atom_name} {atom_id} 0.0 12.0")
    top_lines.extend(["", "[ bonds ]", "1 2", "2 3", "3 4", "4 5", "5 1"])
    (tmp_path / "topol.top").write_text("\n".join(top_lines) + "\n", encoding="utf-8")

    result = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="periodic_xyz",
        pbc_dimensions="xyz",
    )

    assert result["z_crossing_bond_count"] > 0
    assert result["hard_nonperiodic_z_crossing_bond_count"] == 0
    assert result["nonperiodic_out_of_box_atom_count"] == 0
    assert result["accepted_membrane_geometry"] is True


def test_post_annealing_wrap_changes_only_periodic_xy(tmp_path: Path) -> None:
    source = tmp_path / "post_em.gro"
    target = tmp_path / "post_em_xy_wrapped.gro"
    source.write_text(
        "xy wrapping fixture\n"
        "2\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{-0.011:8.3f}{4.845:8.3f}{-0.250:8.3f}\n"
        f"{1:5d}{'RES':<5}{'C2':>5}{2:5d}{1.000:8.3f}{2.000:8.3f}{5.250:8.3f}\n"
        "4.84000 4.84000 5.00000\n",
        encoding="utf-8",
    )

    audit = _wrap_gro_xy_for_qc(source, target)
    lines = target.read_text(encoding="utf-8").splitlines()

    assert float(lines[2][20:28]) == 4.829
    assert float(lines[2][28:36]) == 0.005
    assert float(lines[2][36:44]) == -0.250
    assert float(lines[3][20:28]) == 1.000
    assert float(lines[3][28:36]) == 2.000
    assert float(lines[3][36:44]) == 5.250
    assert audit["wrapped_x_atom_count"] == 1
    assert audit["wrapped_y_atom_count"] == 1
    assert audit["z_coordinates_unchanged"] is True
    assert audit["pbc_dimensions"] == "xy"


def test_complete_five_member_ring_is_included_in_planarity_gate(tmp_path: Path) -> None:
    points = [
        (1.100, 1.000, 1.000),
        (1.031, 1.095, 1.000),
        (0.919, 1.059, 1.000),
        (0.919, 0.941, 1.000),
        (1.031, 0.905, 1.000),
    ]
    gro_lines = ["five-member aromatic fixture", "5"]
    for atom_id, (x, y, z) in enumerate(points, start=1):
        atom_name = "N1" if atom_id == 1 else f"C{atom_id}"
        gro_lines.append(
            f"{1:5d}{'IMD':<5}{atom_name:>5}{atom_id:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    gro_lines.append("3.00000 3.00000 3.00000")
    (tmp_path / "conf.gro").write_text("\n".join(gro_lines) + "\n", encoding="utf-8")

    top_lines = ["[ atoms ]"]
    for atom_id in range(1, 6):
        atom_name = "N1" if atom_id == 1 else f"C{atom_id}"
        atom_type = "opls_503" if atom_id == 1 else "opls_145"
        top_lines.append(f"{atom_id} {atom_type} 1 IMD {atom_name} {atom_id} 0.0 12.0")
    top_lines.extend(["", "[ bonds ]", "1 2", "2 3", "3 4", "4 5", "5 1"])
    (tmp_path / "topol.top").write_text("\n".join(top_lines) + "\n", encoding="utf-8")

    result = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="five_member",
        pbc_dimensions="xy",
    )

    assert result["ring_count"] == 1
    assert result["ring_planarity_fail_count"] == 0
    assert result["ring_planarity_applicable"] is True
    assert result["ring_planarity_passed"] is True
    assert result["ring_planarity_status"] == "passed"
    assert result["accepted_membrane_geometry"] is True


def test_ring_planarity_threshold_can_be_relaxed_for_bulk_qc(tmp_path: Path) -> None:
    points = [
        (1.100, 1.000, 1.060),
        (1.050, 1.087, 1.000),
        (0.950, 1.087, 1.000),
        (0.900, 1.000, 1.000),
        (0.950, 0.913, 1.000),
        (1.050, 0.913, 1.000),
    ]
    gro_lines = ["distorted six-member ring fixture", "6"]
    top_lines = ["[ atoms ]"]
    for atom_id, (x, y, z) in enumerate(points, start=1):
        gro_lines.append(
            f"{1:5d}{'PYR':<5}{f'C{atom_id}':>5}{atom_id:5d}"
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
        )
        top_lines.append(
            f"{atom_id} opls_145 1 PYR C{atom_id} {atom_id} 0.0 12.0"
        )
    gro_lines.append("3.00000 3.00000 3.00000")
    top_lines.extend(
        ["", "[ bonds ]", "1 2", "2 3", "3 4", "4 5", "5 6", "6 1"]
    )
    (tmp_path / "conf.gro").write_text("\n".join(gro_lines) + "\n", encoding="utf-8")
    (tmp_path / "topol.top").write_text("\n".join(top_lines) + "\n", encoding="utf-8")

    strict = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="strict_planarity",
    )
    bulk = run_membrane_visual_geometry_qc(
        tmp_path,
        gro="conf.gro",
        prefix="bulk_planarity",
        pbc_dimensions="xyz",
        ring_planarity_warning_a=0.25,
        ring_planarity_failure_a=0.40,
    )

    assert strict["ring_planarity_fail_count"] == 1
    assert strict["ring_planarity_applicable"] is True
    assert strict["ring_planarity_passed"] is False
    assert strict["ring_planarity_status"] == "failed"
    assert strict["accepted_membrane_geometry"] is False
    assert bulk["ring_planarity_warn_count"] == 1
    assert bulk["ring_planarity_fail_count"] == 0
    assert bulk["ring_planarity_applicable"] is True
    assert bulk["ring_planarity_passed"] is True
    assert bulk["ring_planarity_status"] == "passed"
    assert bulk["ring_planarity_failure_threshold_A"] == 0.40
    assert bulk["accepted_membrane_geometry"] is True
