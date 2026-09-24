from argparse import Namespace
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_CLEANUP_DIR = ROOT / "pe_cc_smoke"
if str(REFERENCE_CLEANUP_DIR) not in sys.path:
    sys.path.insert(0, str(REFERENCE_CLEANUP_DIR))

from run_ring_align_intermol_soft_loop import (  # noqa: E402
    derive_comm_cutoff,
    run_lammps_with_mpi_fallback,
    write_intermol_soft_input,
    z_safe,
)
from repair_local_bonded_geometry import (  # noqa: E402
    add,
    bonded_repair_shift,
    bonded_vector,
    nonperiodic_direct_vector,
    norm,
)


def test_xyz_periodic_cross_boundary_bond_is_not_a_direct_distance_defect() -> None:
    left = (0.1, 0.1, 0.1)
    right = (8.3, 8.3, 8.3)
    box = (8.4, 8.4, 8.4)

    assert norm(bonded_vector(left, right, box, "xyz")) < 0.35
    assert norm(nonperiodic_direct_vector(left, right, "xyz")) == 0.0


def test_xyz_periodic_bond_repair_uses_small_mic_shift() -> None:
    fixed = (0.1, 1.0, 1.0)
    mobile = (8.3, 1.0, 1.0)
    box = (8.4, 8.4, 8.4)

    shift = bonded_repair_shift(fixed, mobile, box, "xyz", 0.15)
    repaired = add(mobile, shift)

    assert norm(shift) < 0.1
    assert abs(norm(bonded_vector(fixed, repaired, box, "xyz")) - 0.15) < 1e-12


def test_nonperiodic_bond_repair_still_uses_direct_vector() -> None:
    fixed = (0.1, 1.0, 0.1)
    mobile = (8.3, 1.0, 8.3)
    box = (8.4, 8.4, 8.4)

    shift = bonded_repair_shift(fixed, mobile, box, "xy", 0.15)
    repaired = add(mobile, shift)

    assert norm(shift) > 8.0
    assert abs(norm(bonded_vector(fixed, repaired, box, "xy")) - 0.15) < 1e-12


def test_xy_slab_keeps_z_direct_separation_nonperiodic() -> None:
    left = (0.1, 0.1, 0.1)
    right = (8.3, 8.3, 8.3)
    box = (8.4, 8.4, 8.4)

    assert norm(bonded_vector(left, right, box, "xy")) > 8.0
    assert norm(nonperiodic_direct_vector(left, right, "xy")) > 8.0


def _write_comm_cutoff_fixture(tmp_path: Path, distance_nm: float) -> None:
    (tmp_path / "bonded.gro").write_text(
        "bonded\n"
        "2\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{1.000:8.3f}{1.000:8.3f}{1.000:8.3f}\n"
        f"{1:5d}{'RES':<5}{'C2':>5}{2:5d}{1.000 + distance_nm:8.3f}{1.000:8.3f}{1.000:8.3f}\n"
        "10.00000 10.00000 10.00000\n",
        encoding="ascii",
    )
    (tmp_path / "topol.top").write_text(
        "[ atoms ]\n"
        "1 CT 1 RES C1 1 0.0 12.0\n"
        "2 CT 1 RES C2 1 0.0 12.0\n"
        "[ bonds ]\n"
        "1 2 1 0.153 1000\n",
        encoding="ascii",
    )


def test_dynamic_comm_cutoff_can_be_below_or_above_40_angstrom(tmp_path: Path) -> None:
    _write_comm_cutoff_fixture(tmp_path, 0.15)
    ordinary = derive_comm_cutoff(tmp_path, "bonded.gro", pbc_dimensions="xyz")
    assert ordinary["comm_cutoff_A"] == 10.0

    _write_comm_cutoff_fixture(tmp_path, 1.50)
    extended = derive_comm_cutoff(tmp_path, "bonded.gro", pbc_dimensions="xyz")
    assert extended["comm_cutoff_A"] == 47.0


def test_bulk_mpi_failure_restarts_same_input_in_serial(monkeypatch, tmp_path: Path) -> None:
    calls: list[list[str]] = []

    def fake_run_logged(cmd, *_args, **_kwargs):
        calls.append(cmd)
        if cmd[0] == "mpiexec":
            raise RuntimeError("Bond atoms missing in image check")
        return 0

    monkeypatch.setattr(
        "run_ring_align_intermol_soft_loop.run_logged", fake_run_logged
    )
    audit = run_lammps_with_mpi_fallback(
        lammps_command="lmp",
        input_name="bulk.input",
        workdir=tmp_path,
        log_prefix="bulk",
        env={},
        mpiexec_command="mpiexec",
        lammps_np=8,
        allow_serial_fallback=True,
    )

    assert calls == [
        ["mpiexec", "-n", "8", "lmp", "-in", "bulk.input"],
        ["lmp", "-in", "bulk.input"],
    ]
    assert audit["requested_np"] == 8
    assert audit["used_np"] == 1
    assert audit["serial_fallback"] is True


def test_xyz_z_safe_preserves_periodic_box_and_coordinates(tmp_path: Path) -> None:
    source = tmp_path / "bulk.gro"
    text = (
        "periodic bulk\n"
        "1\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{1.000:8.3f}{1.000:8.3f}{-0.250:8.3f}\n"
        "8.42000 8.42000 8.42000\n"
    )
    source.write_text(text, encoding="utf-8")

    result = z_safe(
        tmp_path,
        source.name,
        "bulk",
        Namespace(pbc_dimensions="xyz", fixed_z_box_height_nm=None, z_margin_a=1.5),
    )

    assert result == source.name
    assert source.read_text(encoding="utf-8") == text
    assert not (tmp_path / "bulk_zsafe.gro").exists()


def test_bulk3d_soft_npt_is_xyz_periodic_wall_free_and_matches_bulk_pressure(
    tmp_path: Path,
) -> None:
    intermol_input = tmp_path / "intermol.input"
    intermol_input.write_text(
        "bond_style hybrid harmonic\n"
        "angle_style hybrid harmonic\n"
        "dihedral_style hybrid multi/harmonic\n"
        "special_bonds lj 0.0 0.0 0.5 coul 0.0 0.0 0.5\n",
        encoding="ascii",
    )
    output = tmp_path / "bulk_soft_npt.input"

    write_intermol_soft_input(
        output,
        "bulk.lmp",
        intermol_input,
        "bulk3d_soft_npt",
        100000,
        20.0,
        2.5,
        False,
        40.0,
    )

    text = output.read_text(encoding="ascii")
    assert "boundary p p p" in text
    assert "wall/lj126" not in text
    assert "timestep       1.0" in text
    assert "fix            bulk_warm all nve/limit 0.05" in text
    assert "fix            bulk_npt all npt temp 1000.0 1000.0 100.0 iso 98.6923 98.6923 1000.0 drag 2.0" in text
    assert "run            100000" in text
    assert "write_data soft_min.lammps-data" in text
