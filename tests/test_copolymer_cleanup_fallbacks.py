from __future__ import annotations

from pathlib import Path

import crosspargen.copolymer_cleanup as cleanup


def _clean_qc() -> dict:
    return {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
    }


def _incomplete_reference_qc() -> dict:
    return {
        "accepted_geometry": True,
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
    }


def test_residual_fallback_runs_full_qc_after_reference_soft_repair(
    monkeypatch, tmp_path: Path
) -> None:
    def fake_push(*_args, **_kwargs):
        (tmp_path / "push.gro").write_text("push\n", encoding="ascii")
        return "push.gro", {"applied": True}

    def fake_repair(*_args, **_kwargs):
        (tmp_path / "soft.gro").write_text("soft\n", encoding="ascii")
        return "soft.gro", _incomplete_reference_qc(), [{"kind": "soft"}]

    def fake_steep(*_args, **_kwargs):
        (tmp_path / "final.gro").write_text("final\n", encoding="ascii")
        return "final.gro", {"steep_ok": True, "maximum_force": 50.0}

    qc_calls: list[str] = []

    def fake_qc(_workdir, gro_name, _prefix, _jobs):
        qc_calls.append(gro_name)
        return _clean_qc()

    monkeypatch.setattr(cleanup, "_push_piercing_bonds_outward", fake_push)
    monkeypatch.setattr(cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(cleanup, "_run_steep", fake_steep)
    monkeypatch.setattr(cleanup, "_qc", fake_qc)

    result = cleanup._run_residual_geometry_fallback(
        tmp_path,
        "start.gro",
        {
            "bond": {"missing_param_count": 0, "fail_count": 7},
            "angle": {"missing_params": 0, "fail_count": 0},
            "detect": {"piercing_count": 1},
        },
        "retry4",
        gmx_executable="gmx",
        jobs=8,
        ntomp=8,
        request_gpu=False,
        lammps_command="lmp",
        mpiexec_command="mpiexec",
    )

    assert result["accepted"] is True
    assert qc_calls == ["push.gro", "soft.gro", "final.gro"]
    soft_step = result["steps"][2]
    assert "angle" not in soft_step["reference_qc"]
    assert soft_step["qc"]["angle"]["fail_count"] == 0
    assert soft_step["accepted"] is True


def test_force_fallback_runs_full_qc_after_reference_soft_repair(
    monkeypatch, tmp_path: Path
) -> None:
    steep_calls = 0

    def fake_steep(*_args, **_kwargs):
        nonlocal steep_calls
        steep_calls += 1
        name = "steep.gro" if steep_calls == 1 else "final.gro"
        (tmp_path / name).write_text(f"{name}\n", encoding="ascii")
        return name, {
            "steep_ok": steep_calls == 2,
            "maximum_force": 50.0 if steep_calls == 2 else 5000.0,
        }

    def fake_push(*_args, **_kwargs):
        (tmp_path / "push.gro").write_text("push\n", encoding="ascii")
        return "push.gro", {"applied": True}

    def fake_repair(*_args, **_kwargs):
        (tmp_path / "soft.gro").write_text("soft\n", encoding="ascii")
        return "soft.gro", _incomplete_reference_qc(), [{"kind": "soft"}]

    qc_calls: list[str] = []

    def fake_qc(_workdir, gro_name, _prefix, _jobs):
        qc_calls.append(gro_name)
        if gro_name == "steep.gro":
            return {
                "bond": {"missing_param_count": 0, "fail_count": 1},
                "angle": {"missing_params": 0, "fail_count": 0},
                "detect": {"piercing_count": 1},
            }
        return _clean_qc()

    monkeypatch.setattr(cleanup, "_run_steep", fake_steep)
    monkeypatch.setattr(cleanup, "_push_piercing_bonds_outward", fake_push)
    monkeypatch.setattr(cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(cleanup, "_qc", fake_qc)

    result = cleanup._run_force_fallback(
        tmp_path,
        "start.gro",
        "force",
        gmx_executable="gmx",
        jobs=8,
        ntomp=8,
        request_gpu=False,
        lammps_command="lmp",
        mpiexec_command="mpiexec",
    )

    assert result["accepted"] is True
    assert qc_calls == ["steep.gro", "push.gro", "soft.gro", "final.gro"]
    soft_step = result["steps"][2]
    assert "angle" not in soft_step["reference_qc"]
    assert soft_step["qc"]["angle"]["fail_count"] == 0
    assert soft_step["accepted"] is True
