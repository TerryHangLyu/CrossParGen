from __future__ import annotations

from pathlib import Path

import pytest

import crosspargen.copolymer_cleanup as cleanup
import crosspargen.dry2d_soft_npt_recovery as soft_npt_recovery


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


@pytest.mark.parametrize("failure_mode", ["force", "geometry"])
def test_post_crosslink_dry2d_uses_segmented_soft_npt_after_two_em_attempts(
    monkeypatch, tmp_path: Path, failure_mode: str
) -> None:
    package = tmp_path / "cleanup_profile"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    (workdir / "conf.gro").write_text("conf\n0\n1 1 10\n", encoding="ascii")
    (workdir / "formal.gro").write_text("formal\n0\n1 1 10\n", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")
    (package / "packing_audit.json").write_text(
        '{"target_dir": "' + str(workdir) + '", "target_label": "post"}',
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        '{"success": true, "system": "TEST"}', encoding="utf-8"
    )
    clean = _clean_qc()
    failed = (
        clean
        if failure_mode == "force"
        else {
            "bond": {"missing_param_count": 0, "fail_count": 1},
            "angle": {"missing_params": 0, "fail_count": 0},
            "detect": {"piercing_count": 1},
        }
    )
    monkeypatch.setattr(
        cleanup,
        "_run_formal_make_dry_precleanup",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("post-crosslink dry2d must not run front-loaded soft-NPT")
        ),
    )
    monkeypatch.setattr(
        cleanup,
        "_fresh_pre_em_validation",
        lambda *_args, **_kwargs: {
            "accepted": True,
            "geometry": clean,
            "wall": {"accepted": True},
            "counterions": {"accepted": True, "expected_count": 0},
            "connectivity": {"accepted": True},
            "box": {"accepted": True},
        },
    )

    def fake_qc(_workdir, gro, *_args, **_kwargs):
        return failed if gro == "failed.gro" else clean

    lbfgs_inputs: list[str] = []

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        lbfgs_inputs.append(gro)
        (workdir / "failed.gro").write_text(
            "failed\n0\n1 1 10\n", encoding="ascii"
        )
        return "failed.gro", {
            "lbfgs_ok": False,
            "maximum_force": 900.0,
            "mdrun_returncode": 0,
        }

    repair_inputs: list[str] = []
    repair_kwargs: list[dict] = []

    def fake_repair(_workdir, gro, *_args, **_kwargs):
        repair_inputs.append(gro)
        repair_kwargs.append(_kwargs)
        repaired_name = f"repaired_{len(repair_inputs)}.gro"
        (workdir / repaired_name).write_text(
            f"{repaired_name}\n0\n1 1 10\n", encoding="ascii"
        )
        return repaired_name, clean, [{"kind": "local_repair"}]

    recovery_calls: list[dict] = []

    def fake_segmented(**kwargs):
        recovery_calls.append(kwargs)
        recovered = tmp_path / "recovered.gro"
        recovered.write_text("recovered\n0\n1 1 10\n", encoding="ascii")
        return {
            "accepted": True,
            "final_gro": str(recovered),
            "final_em": {"steep_ok": True, "maximum_force": 20.0},
            "final_qc": clean,
        }

    monkeypatch.setattr(cleanup, "_qc", fake_qc)
    monkeypatch.setattr(cleanup, "_run_lbfgs", fake_lbfgs)
    monkeypatch.setattr(cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(
        cleanup,
        "_run_force_fallback",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("post-crosslink dry2d must not add a force fallback EM")
        ),
    )
    monkeypatch.setattr(
        cleanup,
        "_run_residual_geometry_fallback",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("post-crosslink dry2d must not add a residual fallback EM")
        ),
    )
    monkeypatch.setattr(
        cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )
    monkeypatch.setattr(
        soft_npt_recovery,
        "run_segmented_dry2d_soft_npt_recovery",
        fake_segmented,
    )

    result = cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        expected_counterion_count=0,
        max_em_attempts=5,
    )

    assert result["accepted"] is True
    assert lbfgs_inputs == ["conf.gro", "repaired_1.gro"]
    assert repair_inputs == ["failed.gro", "failed.gro"]
    assert [row["max_rounds"] for row in repair_kwargs] == [2, 2]
    assert [row["parallel_dry2d_lammps"] for row in repair_kwargs] == [True, True]
    assert len([row for row in result["em_attempts"] if isinstance(row["attempt"], int)]) == 2
    assert result["requested_max_em_attempts"] == 5
    assert result["effective_max_em_attempts"] == 2
    assert result["post_crosslink_local_em_attempt_limit"] == 2
    assert len(recovery_calls) == 1
    assert recovery_calls[0]["source_gro"] == workdir / "repaired_2.gro"
    assert recovery_calls[0]["expected_counterion_count"] == 0
    assert result["segmented_soft_npt_recovery"]["accepted"] is True
    assert result["final_em_gro"] == "final_segmented_soft_npt_forcefield_em.gro"


def test_post_crosslink_runtime_safe_residual_geometry_enters_gromacs_em(
    monkeypatch, tmp_path: Path
) -> None:
    package = tmp_path / "cleanup_profile"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    (workdir / "conf.gro").write_text("dirty\n0\n1 1 10\n", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")
    (package / "packing_audit.json").write_text(
        '{"target_dir": "' + str(workdir) + '", "target_label": "post"}',
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        '{"success": true, "system": "TEST"}', encoding="utf-8"
    )
    dirty = {
        "bond": {"missing_param_count": 0, "fail_count": 2},
        "angle": {"missing_params": 0, "fail_count": 1},
        "detect": {"piercing_count": 0},
    }
    clean = _clean_qc()
    em_inputs: list[str] = []
    repair_policies: list[tuple[str, int]] = []

    monkeypatch.setattr(
        cleanup,
        "_run_formal_make_dry_precleanup",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("front-loaded soft-NPT must remain disabled")
        ),
    )
    monkeypatch.setattr(cleanup, "_qc", lambda *_args, **_kwargs: dirty)

    def fake_repair(*_args, **kwargs):
        repair_policies.append(
            (str(kwargs.get("lammps_profile", "nve_limit")), int(kwargs["max_rounds"]))
        )
        return "conf.gro", dirty, []

    monkeypatch.setattr(cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(
        cleanup,
        "_fresh_pre_em_validation",
        lambda *_args, **_kwargs: {
            "accepted": False,
            "runtime_safe": True,
            "runtime_safety_failures": [],
            "parameter_complete": True,
            "geometry": dirty,
            "wall": {"accepted": True},
            "counterions": {"accepted": True, "expected_count": 0},
            "connectivity": {"accepted": True},
            "box": {"accepted": True},
        },
    )

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        em_inputs.append(gro)
        (workdir / "final.gro").write_text("final\n0\n1 1 10\n", encoding="ascii")
        return "final.gro", {"lbfgs_ok": True, "maximum_force": 25.0}

    monkeypatch.setattr(cleanup, "_run_lbfgs", fake_lbfgs)
    monkeypatch.setattr(
        cleanup,
        "_qc",
        lambda _workdir, gro, *_args, **_kwargs: dirty if gro == "conf.gro" else clean,
    )
    monkeypatch.setattr(
        cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )

    result = cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        expected_counterion_count=0,
        resume_stage_actions={"post_crosslink_lammps_cleanup": "skip"},
    )

    assert result["accepted"] is True
    assert em_inputs == ["conf.gro"]
    assert repair_policies == [("xy_min", 1), ("nve_limit", 2)]
    audit = cleanup._read_json(package / "pre_em_geometry_repair_audit.json")
    assert audit["accepted"] is False
    assert audit["runtime_safe"] is True
    assert audit["status"] == "runtime_safe_pending_original_forcefield_em"


def test_post_crosslink_dry2d_runs_regular_local_repair_before_gromacs_em(
    monkeypatch, tmp_path: Path
) -> None:
    package = tmp_path / "cleanup_profile"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    (workdir / "conf.gro").write_text("dirty\n0\n1 1 10\n", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")
    (package / "packing_audit.json").write_text(
        '{"target_dir": "' + str(workdir) + '", "target_label": "post"}',
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        '{"success": true, "system": "TEST"}', encoding="utf-8"
    )
    clean = _clean_qc()
    dirty = {
        "bond": {"missing_param_count": 0, "fail_count": 3},
        "angle": {"missing_params": 0, "fail_count": 1},
        "detect": {"piercing_count": 1},
    }
    order: list[str] = []
    repair_policies: list[tuple[str, int]] = []

    monkeypatch.setattr(
        cleanup,
        "_run_formal_make_dry_precleanup",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("front-loaded soft-NPT must remain disabled")
        ),
    )
    monkeypatch.setattr(
        cleanup,
        "_qc",
        lambda _workdir, gro, *_args, **_kwargs: dirty if gro == "conf.gro" else clean,
    )

    def fake_repair(_workdir, gro, *_args, **_kwargs):
        order.append("local_repair")
        repair_policies.append(
            (str(_kwargs.get("lammps_profile", "nve_limit")), int(_kwargs["max_rounds"]))
        )
        assert gro == "conf.gro"
        (workdir / "repaired.gro").write_text(
            "repaired\n0\n1 1 10\n", encoding="ascii"
        )
        return "repaired.gro", clean, [{"kind": "local_repair"}]

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        order.append("gromacs_em")
        assert gro == "repaired.gro"
        (workdir / "final.gro").write_text(
            "final\n0\n1 1 10\n", encoding="ascii"
        )
        return "final.gro", {"lbfgs_ok": True, "maximum_force": 25.0}

    monkeypatch.setattr(cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(cleanup, "_run_lbfgs", fake_lbfgs)
    monkeypatch.setattr(
        cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )
    monkeypatch.setattr(
        cleanup,
        "_fresh_pre_em_validation",
        lambda *_args, **_kwargs: {
            "accepted": True,
            "geometry": clean,
            "wall": {"accepted": True},
            "counterions": {"accepted": True, "expected_count": 0},
            "connectivity": {"accepted": True},
            "box": {"accepted": True},
        },
    )

    result = cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        expected_counterion_count=0,
        resume_stage_actions={"post_crosslink_lammps_cleanup": "skip"},
    )

    assert result["accepted"] is True
    assert order == ["local_repair", "gromacs_em"]
    assert repair_policies == [("xy_min", 1)]
    assert result["formal_make_dry_precleanup"]["executed"] is False
    assert result["formal_make_dry_precleanup"]["reason"] == (
        "post_crosslink_local_repair_precedes_soft_npt"
    )
    assert result["segmented_soft_npt_recovery"] is None
