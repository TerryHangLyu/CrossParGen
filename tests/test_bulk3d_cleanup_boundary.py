from argparse import Namespace
import json
import os
from pathlib import Path
import shutil
import sys

import pytest

from crosspargen import lammps_mpi_affinity as AFFINITY
from crosspargen.fixed_z_box import DRY2D_LAMMPS_WALL_CUTOFF_A

ROOT = Path(__file__).resolve().parents[1]
REFERENCE_CLEANUP_DIR = ROOT / "pe_cc_smoke"
if str(REFERENCE_CLEANUP_DIR) not in sys.path:
    sys.path.insert(0, str(REFERENCE_CLEANUP_DIR))

import run_ring_align_intermol_soft_loop as RING  # noqa: E402
import run_pushout_intermol_soft_loop as PUSHOUT  # noqa: E402
import run_pushring_intermol_soft_loop as PUSHRING  # noqa: E402
import run_candidate_repair_lammps_soft_experiment as CANDIDATE  # noqa: E402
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


def _patch_eight_core_plan(monkeypatch) -> list[int]:
    cpu_ids = list(range(40, 48))
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_cpu_affinity",
        lambda ranks: {
            "required": True,
            "rank_count": ranks,
            "selection_source": "test",
            "parent_allowed_cpu_ids": cpu_ids,
            "candidate_cpu_ids": cpu_ids,
            "selected_cpu_ids": cpu_ids,
            "selected_physical_cores": [[0, cpu] for cpu in cpu_ids],
            "mapping": [
                {"local_rank": rank, "cpu_id": cpu, "physical_core": [0, cpu]}
                for rank, cpu in enumerate(cpu_ids)
            ],
        },
    )
    return cpu_ids


def _accepted_affinity(cpu_ids: list[int]) -> dict[str, object]:
    return {
        "accepted": True,
        "required": True,
        "expected_rank_count": len(cpu_ids),
        "observed_rank_count": len(cpu_ids),
        "observed_cpu_ids": cpu_ids,
        "distinct_cpu_count": len(cpu_ids),
        "distinct_physical_core_count": len(cpu_ids),
        "records": [],
        "failures": [],
    }


def test_bulk_mpi_failure_restarts_same_input_in_serial(
    monkeypatch, tmp_path: Path
) -> None:
    monkeypatch.delenv("SLURMD_NODENAME", raising=False)
    cpu_ids = _patch_eight_core_plan(monkeypatch)
    serial_calls: list[list[str]] = []
    mpi_calls: list[dict[str, object]] = []

    def fake_run_logged(cmd, *_args, **_kwargs):
        serial_calls.append(cmd)
        return 0

    def fake_mpi(command, cwd, log, env, plan, audit_dir):
        mpi_calls.append(
            {
                "command": command,
                "cwd": cwd,
                "log": log,
                "env": env,
                "plan": plan,
                "audit_dir": audit_dir,
            }
        )
        return 17, _accepted_affinity(cpu_ids)

    monkeypatch.setattr(RING, "run_logged", fake_run_logged)
    monkeypatch.setattr(RING, "run_rank_affinity_logged", fake_mpi)
    monkeypatch.setenv("OMP_NUM_THREADS", "12")
    monkeypatch.setenv("OMP_PROC_BIND", "close")
    monkeypatch.setenv("OMP_PLACES", "cores")
    base_env = os.environ.copy()
    audit = run_lammps_with_mpi_fallback(
        lammps_command="lmp",
        input_name="bulk.input",
        workdir=tmp_path,
        log_prefix="bulk",
        env=base_env,
        mpiexec_command="mpiexec",
        lammps_np=8,
        allow_serial_fallback=True,
    )

    mpi_command = mpi_calls[0]["command"]
    host, _ = AFFINITY.local_mpi_slot_host()
    assert mpi_command[:9] == [
        "mpiexec", "--host", f"{host}:8", "--bind-to", "none",
        "--map-by", "slot", "-n", "8",
    ]
    wrapper = str(Path(AFFINITY.__file__).with_name("lammps_rank_affinity.py"))
    assert wrapper in mpi_command
    assert "OVERSUBSCRIBE" not in mpi_command
    child_env = mpi_calls[0]["env"]
    assert child_env["OMP_NUM_THREADS"] == "1"
    assert "OMP_PROC_BIND" not in child_env
    assert "OMP_PLACES" not in child_env
    assert os.environ["OMP_NUM_THREADS"] == "12"
    assert os.environ["OMP_PROC_BIND"] == "close"
    assert os.environ["OMP_PLACES"] == "cores"
    assert serial_calls == [["lmp", "-in", "bulk.input"]]
    assert audit["requested_np"] == 8
    assert audit["used_np"] == 1
    assert audit["serial_fallback"] is True
    assert audit["mpi_affinity_passed"] is True
    assert audit["mpi_lammps_success"] is False
    assert audit["serial_fallback_reason"] == "mpi_lammps_runtime_failed"
    stored = json.loads(Path(audit["audit_path"]).read_text(encoding="utf-8"))
    assert stored["serial_fallback_success"] is True


def test_bulk_affinity_failure_never_uses_serial_fallback(
    monkeypatch, tmp_path: Path
) -> None:
    _patch_eight_core_plan(monkeypatch)
    serial_calls: list[list[str]] = []
    monkeypatch.setattr(
        RING,
        "run_logged",
        lambda command, *args, **kwargs: serial_calls.append(command),
    )
    monkeypatch.setattr(
        RING,
        "run_rank_affinity_logged",
        lambda *args, **kwargs: (
            AFFINITY.AFFINITY_FAILURE_RETURN_CODE,
            {
                "accepted": False,
                "required": True,
                "failures": ["MPI ranks cover only 1 distinct CPUs"],
            },
        ),
    )

    with pytest.raises(RuntimeError, match="serial fallback is forbidden"):
        run_lammps_with_mpi_fallback(
            lammps_command="lmp",
            input_name="bulk.input",
            workdir=tmp_path,
            log_prefix="collapsed",
            env=os.environ.copy(),
            mpiexec_command="mpiexec",
            lammps_np=8,
            allow_serial_fallback=True,
        )

    assert serial_calls == []
    stored = json.loads(
        (tmp_path / "collapsed_mpi_affinity_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert stored["mpi_affinity_passed"] is False
    assert stored["serial_fallback"] is False
    assert stored["serial_fallback_reason"] == "mpi_affinity_validation_failed"


def test_single_rank_lammps_keeps_original_serial_behavior(
    monkeypatch, tmp_path: Path
) -> None:
    calls: list[tuple[list[str], dict[str, str]]] = []
    outer_env = {
        "OMP_NUM_THREADS": "12",
        "OMP_PROC_BIND": "close",
        "OMP_PLACES": "cores",
    }

    def fake_serial(command, _cwd, _log, env=None):
        calls.append((command, dict(env)))
        return 0

    monkeypatch.setattr(RING, "run_logged", fake_serial)
    monkeypatch.setattr(
        RING,
        "run_rank_affinity_logged",
        lambda *args, **kwargs: pytest.fail("single-rank path used MPI affinity"),
    )

    audit = run_lammps_with_mpi_fallback(
        lammps_command="lmp",
        input_name="serial.input",
        workdir=tmp_path,
        log_prefix="serial",
        env=outer_env,
        mpiexec_command="mpiexec",
        lammps_np=1,
        allow_serial_fallback=True,
    )

    assert calls == [(["lmp", "-in", "serial.input"], outer_env)]
    assert audit["mpi_affinity_required"] is False
    assert audit["serial_fallback"] is False
    assert not list(tmp_path.glob("*_mpi_affinity_audit.json"))


def test_repeated_prefix_preserves_each_affinity_audit(
    monkeypatch, tmp_path: Path
) -> None:
    cpu_ids = _patch_eight_core_plan(monkeypatch)
    monkeypatch.setattr(
        RING,
        "run_rank_affinity_logged",
        lambda *args, **kwargs: (0, _accepted_affinity(cpu_ids)),
    )

    audits = [
        run_lammps_with_mpi_fallback(
            lammps_command="lmp",
            input_name="bulk.input",
            workdir=tmp_path,
            log_prefix="candidate_03",
            env={},
            mpiexec_command="mpiexec",
            lammps_np=8,
            allow_serial_fallback=False,
        )
        for _ in range(2)
    ]

    assert audits[0]["audit_path"] != audits[1]["audit_path"]
    assert Path(audits[0]["audit_path"]).is_file()
    assert Path(audits[1]["audit_path"]).is_file()


def test_experimental_entrypoints_share_the_ring_soft_implementation() -> None:
    assert PUSHRING.intermol_soft is RING.intermol_soft
    assert PUSHOUT.intermol_soft is RING.intermol_soft
    assert CANDIDATE.intermol_soft is RING.intermol_soft


@pytest.mark.skipif(
    os.environ.get("CROSSPARGEN_RUN_MPI_AFFINITY_TEST") != "1",
    reason="set CROSSPARGEN_RUN_MPI_AFFINITY_TEST=1 for the bulk helper integration test",
)
def test_bulk_helper_real_lammps_uses_twelve_distinct_cores(
    monkeypatch, tmp_path: Path
) -> None:
    mpirun = shutil.which("mpirun")
    lammps = shutil.which("lmp")
    if mpirun is None or lammps is None:
        pytest.skip("mpirun or lmp is unavailable")
    input_path = tmp_path / "bulk_minimal.input"
    input_path.write_text(
        "units lj\n"
        "atom_style atomic\n"
        "boundary p p p\n"
        "region box block 0 4 0 4 0 4\n"
        "create_box 1 box\n"
        "create_atoms 1 single 2 2 2\n"
        "mass 1 1\n"
        "pair_style zero 1.0\n"
        "pair_coeff * *\n"
        "run 0\n"
        "shell sleep 2\n",
        encoding="ascii",
    )
    monkeypatch.setenv("OMP_NUM_THREADS", "12")
    monkeypatch.setenv("OMP_PROC_BIND", "close")
    monkeypatch.setenv("OMP_PLACES", "cores")

    audit = run_lammps_with_mpi_fallback(
        lammps_command=lammps,
        input_name=input_path.name,
        workdir=tmp_path,
        log_prefix="real_bulk",
        env=os.environ.copy(),
        mpiexec_command=mpirun,
        lammps_np=12,
        allow_serial_fallback=True,
    )

    assert audit["mpi_affinity_passed"] is True
    assert audit["mpi_lammps_success"] is True
    assert audit["serial_fallback"] is False
    affinity = audit["mpi_affinity"]
    assert affinity["distinct_cpu_count"] == 12
    assert affinity["distinct_physical_core_count"] == 12
    assert all(
        record["cpus_allowed_list"] == str(record["selected_cpu"])
        for record in affinity["records"]
    )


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


def test_dry2d_soft_input_uses_shared_purely_repulsive_wall_cutoff(
    tmp_path: Path,
) -> None:
    intermol_input = tmp_path / "intermol.input"
    intermol_input.write_text(
        "bond_style hybrid harmonic\n"
        "angle_style hybrid harmonic\n"
        "dihedral_style hybrid multi/harmonic\n",
        encoding="ascii",
    )
    output = tmp_path / "dry2d_soft.input"

    write_intermol_soft_input(
        output,
        "dry2d.lmp",
        intermol_input,
        "production_20260702",
        100,
        5.0,
        1.0,
        True,
        40.0,
    )

    text = output.read_text(encoding="ascii")
    cutoff = f"{DRY2D_LAMMPS_WALL_CUTOFF_A:.9g}"
    assert text.count(f" 1 1 {cutoff} units box pbc yes") == 2
    assert " 1.0 1.0 2.5 units box" not in text


def test_dry2d_xy_min_profile_relaxes_only_xy_before_fixed_box_cg(
    tmp_path: Path,
) -> None:
    intermol_input = tmp_path / "intermol.input"
    intermol_input.write_text(
        "bond_style hybrid harmonic\n"
        "angle_style hybrid harmonic\n"
        "dihedral_style hybrid multi/harmonic\n",
        encoding="ascii",
    )
    output = tmp_path / "dry2d_xy_min.input"

    write_intermol_soft_input(
        output,
        "dry2d.lmp",
        intermol_input,
        "xy_min",
        0,
        20.0,
        2.5,
        True,
        40.0,
    )

    text = output.read_text(encoding="ascii")
    assert "fix relaxbox all box/relax x 1.0 y 1.0 couple xy vmax 0.00001" in text
    assert "z 1.0" not in text
    assert "fix            1 all npt" not in text
    assert "minimize 1e-8 1e-8 200 200" in text
    assert "minimize 1e-8 1e-8 10000 10000" in text
    assert "write_data soft_min.lammps-data" in text
    assert text.count("wall/lj126") == 2
