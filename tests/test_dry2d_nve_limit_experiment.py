from pathlib import Path

import pytest

from crosspargen import dry2d_nve_limit_experiment as experiment


def _complete_qc(*, accepted: bool = True) -> dict:
    return {
        "accepted_geometry": accepted,
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
    }


def test_repair_only_experiment_records_no_npt_or_gromacs_em(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_topology = tmp_path / "source.top"
    source_gro.write_text("test\n1\n    1XLK     C1    1   0.100   0.100   0.500\n1 1 1\n")
    source_topology.write_text("[ system ]\ntest\n")

    monkeypatch.setattr(
        experiment,
        "stage_topology_workspace",
        lambda source_gro, source_topology, workdir, **kwargs: (
            (workdir / "conf.gro").write_bytes(source_gro.read_bytes()),
            (workdir / "topol.top").write_bytes(source_topology.read_bytes()),
            {"accepted": True},
        )[-1],
    )
    monkeypatch.setattr(
        experiment,
        "provision_gromacs_wall_contract",
        lambda *args, **kwargs: {"accepted": True},
    )
    monkeypatch.setattr(
        experiment,
        "preserve_fixed_z_gro",
        lambda source, output, **kwargs: (
            output.write_bytes(source.read_bytes()),
            {"changed": False},
        )[-1],
    )
    monkeypatch.setattr(
        experiment,
        "audit_gro_wall_clearance",
        lambda *args, **kwargs: {"accepted": True},
    )
    monkeypatch.setattr(
        experiment,
        "audit_network_connectivity",
        lambda *args, **kwargs: {"accepted": True},
    )
    clean_qc = _complete_qc()
    monkeypatch.setattr(experiment, "_qc", lambda *args, **kwargs: clean_qc)
    repair_call: dict[str, object] = {}

    def fake_repair(*args: object, **kwargs: object):
        repair_call["args"] = args
        repair_call["kwargs"] = kwargs
        return "conf.gro", clean_qc, []

    monkeypatch.setattr(experiment, "_repair_to_pre_em_clean", fake_repair)

    audit = experiment.run_nve_limit_only_experiment(
        source_gro=source_gro,
        source_topology=source_topology,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is True
    assert audit["valid_next_soft_npt_terminal"] is True
    assert audit["fixed_z_preserved"] is True
    assert audit["final_box_height_nm"] == pytest.approx(1.0)
    assert audit["soft_npt_executed"] is False
    assert audit["gromacs_em_executed"] is False
    assert audit["lammps_profile"] == "nve_limit"
    assert audit["lammps_run_steps_per_round"] == 5000
    assert audit["requested_lammps_ranks"] == 1
    assert audit["parallel_lammps_requested"] is True
    assert audit["actual_lammps_rank_counts"] == []
    assert audit["serial_fallback_allowed"] is True
    assert audit["serial_fallback_used"] is False
    assert audit["repair_audit_step_count"] == 0
    assert audit["repair_round_count"] == 0
    repair_args = repair_call["args"]
    assert isinstance(repair_args, tuple)
    assert repair_args[10] == "nve_limit"
    assert repair_args[11] == 5000
    assert repair_call["kwargs"] == {
        "lammps_ranks": 1,
        "max_rounds": 2,
        "parallel_dry2d_lammps": True,
    }


def test_repair_only_experiment_blocks_wall_violation_before_lammps(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_topology = tmp_path / "source.top"
    source_gro.write_text("test\n1\n    1XLK     C1    1   0.100   0.100   0.001\n1 1 1\n")
    source_topology.write_text("[ system ]\ntest\n")
    output = tmp_path / "out"

    monkeypatch.setattr(
        experiment,
        "stage_topology_workspace",
        lambda source_gro, source_topology, workdir, **kwargs: (
            (workdir / "conf.gro").write_bytes(source_gro.read_bytes()),
            (workdir / "topol.top").write_bytes(source_topology.read_bytes()),
            {"accepted": True},
        )[-1],
    )
    monkeypatch.setattr(
        experiment,
        "provision_gromacs_wall_contract",
        lambda *args, **kwargs: {"accepted": True},
    )
    monkeypatch.setattr(
        experiment,
        "preserve_fixed_z_gro",
        lambda source, target, **kwargs: (
            target.write_bytes(source.read_bytes()),
            {"changed": False},
        )[-1],
    )
    monkeypatch.setattr(
        experiment,
        "audit_gro_wall_clearance",
        lambda *args, **kwargs: {"accepted": False, "violation_count": 1},
    )
    monkeypatch.setattr(
        experiment,
        "audit_network_connectivity",
        lambda *args, **kwargs: {"accepted": True},
    )
    monkeypatch.setattr(experiment, "_qc", lambda *args, **kwargs: _complete_qc())
    monkeypatch.setattr(
        experiment,
        "_repair_to_pre_em_clean",
        lambda *args, **kwargs: pytest.fail("LAMMPS repair must not start"),
    )

    audit = experiment.run_nve_limit_only_experiment(
        source_gro=source_gro,
        source_topology=source_topology,
        output_dir=output,
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["blocked_before_lammps"] is True
    assert "valid_next_soft_npt_terminal" not in audit
    assert audit["soft_npt_executed"] is False
