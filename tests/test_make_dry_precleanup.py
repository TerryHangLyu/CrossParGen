from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest

from crosspargen import copolymer_cleanup, make_dry_cleanup
from crosspargen.dry2d_stage_resume import (
    gromacs_bond_graph_identity,
    lammps_topology_semantic_sha256,
    write_geometry_checkpoint,
)
from crosspargen.fixed_z_box import DRY2D_LAMMPS_WALL_MODEL_VERSION
from crosspargen.gromacs_wall import provision_gromacs_wall_contract


def test_formal_make_dry_precleanup_uses_eight_ranks_and_reuses_audit(
    tmp_path: Path,
    monkeypatch,
) -> None:
    package_dir = tmp_path / "package"
    workdir = tmp_path / "raw"
    package_dir.mkdir()
    workdir.mkdir()
    (workdir / "conf.gro").write_text("test coordinates\n", encoding="utf-8")
    (workdir / "topol.top").write_text("test topology\n", encoding="utf-8")
    commands: list[list[str]] = []

    def fake_run_logged(command, _cwd, _log):
        commands.append(command)
        formal_dir = package_dir / "make_dry_style_cleanup"
        if "prepare" in command:
            (formal_dir / "prepare_audit.json").write_text(
                json.dumps({"success": True}), encoding="utf-8"
            )
        elif "lammps" in command:
            (formal_dir / "soft_min_z_centered.gro").write_text(
                "formal output\n", encoding="utf-8"
            )
            (formal_dir / "lammps_stage_audit.json").write_text(
                json.dumps(
                    {
                        "success": True,
                        "ranks": 8,
                        "lammps_acceleration": {
                            "requested": "auto",
                            "selected": "cpu",
                            "accepted": True,
                        },
                        "engine_health": {"passed": True},
                    }
                ),
                encoding="utf-8",
            )
        return 0

    monkeypatch.setattr(copolymer_cleanup, "_run_logged", fake_run_logged)
    output, audit = copolymer_cleanup._run_formal_make_dry_precleanup(
        package_dir,
        workdir,
        system="181",
        lammps_command="/opt/lammps/lmp",
        mpiexec_command="/opt/lammps/mpiexec",
    )

    assert output == "make_dry_soft_min_z_centered.gro"
    assert audit["success"] is True
    assert audit["reused_existing_output"] is False
    assert audit["lammps_ranks"] == 8
    assert audit["lammps_effective_ranks"] == 8
    assert audit["lammps_acceleration_selected"] == "cpu"
    assert audit["run_steps"] == 200_000
    assert "--lammps-ranks" in commands[1]
    assert commands[1][commands[1].index("--lammps-ranks") + 1] == "8"
    assert (workdir / output).read_text(encoding="utf-8") == "formal output\n"

    # Adding the GROMACS-only wall overlay must not invalidate an already
    # successful LAMMPS stage because no molecular atom uses W.
    provision_gromacs_wall_contract(workdir / "topol.top")
    commands.clear()
    output2, audit2 = copolymer_cleanup._run_formal_make_dry_precleanup(
        package_dir,
        workdir,
        system="181",
        lammps_command="/opt/lammps/lmp",
        mpiexec_command="/opt/lammps/mpiexec",
    )
    assert output2 == output
    assert audit2["reused_existing_output"] is True
    assert commands == []

    # Runtime resources are provenance, not physical cache identity, once the
    # completed LAMMPS output has passed its physical-input validation.
    output3, audit3 = copolymer_cleanup._run_formal_make_dry_precleanup(
        package_dir,
        workdir,
        system="181",
        lammps_command="/opt/lammps/lmp",
        mpiexec_command="/opt/lammps/mpiexec",
        lammps_acceleration="cpu",
        lammps_gpu_id=7,
        ranks=12,
        required_resume_action="reuse",
    )
    assert output3 == output
    assert audit3["reused_existing_output"] is True
    assert audit3["resume_assessment"][
        "resource_metadata_excluded_from_physical_identity"
    ]
    assert commands == []


def test_core_geometry_keeps_local_improper_deviations_as_warnings() -> None:
    qc = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "planarity": {"failure_count": 143},
    }

    assert copolymer_cleanup._core_geometry_accepted(qc) is True


def test_pre_crosslink_validation_ignores_post_crosslink_counterion_audit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "package"
    profile = package / "cleanup_profiles" / "pre_crosslink_source"
    workdir = profile / "workdir"
    workdir.mkdir(parents=True)
    (workdir / "candidate.gro").write_text(
        "pre-crosslink\n0\n1.0 1.0 10.0\n", encoding="ascii"
    )
    (workdir / "topol.top").write_text(
        "[ system ]\npre-crosslink\n\n[ molecules ]\n", encoding="ascii"
    )
    (package / "systemTEST_counterion_insertion_audit.json").write_text(
        json.dumps({"passed": True, "counterion_count": 200}),
        encoding="utf-8",
    )
    clean = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 0},
    }
    monkeypatch.setattr(copolymer_cleanup, "_qc", lambda *_args, **_kwargs: clean)
    monkeypatch.setattr(
        copolymer_cleanup,
        "audit_gro_wall_clearance",
        lambda *_args, **_kwargs: {"accepted": True},
    )

    pre = copolymer_cleanup._fresh_pre_em_validation(
        profile,
        workdir,
        "candidate.gro",
        jobs=1,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        profile="pre_crosslink_source",
    )
    post = copolymer_cleanup._fresh_pre_em_validation(
        profile,
        workdir,
        "candidate.gro",
        jobs=1,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        profile="post_crosslink_product",
    )

    assert pre["accepted"] is True
    assert pre["counterions"] == {
        "expected_count": 0,
        "gro_count": 0,
        "topology_count": 0,
        "accepted": True,
    }
    assert post["accepted"] is False
    assert post["counterions"]["expected_count"] == 200
    assert post["counterions"]["accepted"] is False


def test_pre_crosslink_checkpoint_context_has_no_counterion_provenance(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    profile = package / "cleanup_profiles" / "pre_crosslink_source"
    profile.mkdir(parents=True)
    (package / "systemTEST_counterion_insertion_audit.json").write_text(
        json.dumps({"passed": True, "counterion_count": 200}),
        encoding="utf-8",
    )

    assert copolymer_cleanup._expected_counterion_count(
        profile, "pre_crosslink_source"
    ) == 0
    assert copolymer_cleanup._counterion_provenance(
        profile, "pre_crosslink_source"
    ) == {
        "accepted": True,
        "reason": "not_applicable_before_crosslinking",
        "counterion_count": 0,
        "cleanup_profile": "pre_crosslink_source",
    }


def test_cleanup_resume_reuses_revalidated_post_lammps_pre_em_geometry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "cleanup_profile"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    (workdir / "conf.gro").write_text("conf\n0\n1 1 10\n", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")
    (workdir / "prior_pre_em.gro").write_text(
        "prior\n0\n1 1 10\n", encoding="ascii"
    )
    (package / "packing_audit.json").write_text(
        json.dumps({"target_dir": str(workdir), "target_label": "post_crosslink"}),
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        json.dumps({"success": True, "system": "TEST"}), encoding="utf-8"
    )
    (package / "cleanup_loop_audit.json").write_text(
        json.dumps(
            {
                "pre_em_gro": "prior_pre_em.gro",
                "pre_em_qc": {
                    "gro": "prior_pre_em.gro",
                    "accepted_geometry": True,
                    "bond": {"fail_count": 0},
                    "detect": {"piercing_count": 0},
                },
                "em_attempts": [{"input_gro": "prior_pre_em.gro"}],
            }
        ),
        encoding="utf-8",
    )

    clean = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 0},
    }
    def fake_formal(*_args, **_kwargs):
        raise AssertionError("formal LAMMPS must be superseded by downstream QC")

    def fake_qc(_workdir, gro, *_args, **_kwargs):
        assert gro in {"prior_pre_em.gro", "final.gro"}
        return clean

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        assert gro == "prior_pre_em.gro"
        (workdir / "final.gro").write_text("final\n0\n1 1 10\n", encoding="ascii")
        return "final.gro", {
            "lbfgs_ok": True,
            "maximum_force": 10.0,
            "grompp_returncode": 0,
        }

    monkeypatch.setattr(copolymer_cleanup, "_run_formal_make_dry_precleanup", fake_formal)
    monkeypatch.setattr(
        copolymer_cleanup,
        "assess_legacy_geometry_candidate_identity",
        lambda *_args, **_kwargs: {"accepted": True, "failures": []},
    )
    monkeypatch.setattr(
        copolymer_cleanup,
        "evaluate_lammps_cleanup_resume",
        lambda *_args, **_kwargs: {
            "checks": {
                "source_topology_lammps_semantics": True,
                "completed_lammps_bond_graph_identity": True,
            }
        },
    )
    monkeypatch.setattr(copolymer_cleanup, "_qc", fake_qc)
    monkeypatch.setattr(
        copolymer_cleanup,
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
    monkeypatch.setattr(copolymer_cleanup, "_run_lbfgs", fake_lbfgs)
    monkeypatch.setattr(
        copolymer_cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )
    monkeypatch.setattr(
        copolymer_cleanup,
        "_repair_to_pre_em_clean",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("validated pre-EM geometry should be reused")
        ),
    )

    audit = copolymer_cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        resume_stage_actions={
            "post_crosslink_lammps_cleanup": "validate_downstream_checkpoint",
            "pre_em_geometry_repair": "run_fresh_pre_em_qc",
        },
    )

    assert audit["accepted"] is True
    assert audit["pre_em_resume"]["reused"] is True
    assert audit["pre_em_gro"] == "prior_pre_em.gro"
    assert audit["formal_make_dry_precleanup"]["skipped"] is True
    assert audit["formal_make_dry_precleanup"]["reason"] == (
        "superseded_by_trusted_downstream_candidate_full_qc"
    )
    migration = json.loads(
        (package / "pre_em_geometry_repair_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert migration["accepted"] is True
    assert migration["status"] == "migrated_valid"
    assert migration["source"] == "legacy_cleanup_loop_candidate"


def test_cleanup_restores_atomic_checkpoint_pair_without_rerunning_precleanup(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run_package = tmp_path / "run" / "package"
    package = run_package / "cleanup_profiles" / "post_crosslink_product"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    current_gro = workdir / "conf.gro"
    current_topology = workdir / "topol.top"
    current_gro.write_text("regenerated upstream\n0\n1 1 10\n", encoding="ascii")
    current_topology.write_text("[ system ]\nregenerated\n", encoding="ascii")
    (package / "packing_audit.json").write_text(
        json.dumps({"target_dir": str(workdir), "target_label": "post_crosslink"}),
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        json.dumps({"success": True, "system": "TEST"}), encoding="utf-8"
    )
    checkpoint_source = tmp_path / "checkpoint_source"
    checkpoint_source.mkdir()
    checkpoint_gro = checkpoint_source / "output.gro"
    checkpoint_topology = checkpoint_source / "topol.top"
    checkpoint_gro.write_text("trusted downstream\n0\n1 1 10\n", encoding="ascii")
    checkpoint_topology.write_text("[ system ]\ntrusted\n", encoding="ascii")
    graph = gromacs_bond_graph_identity(checkpoint_topology)
    semantic = lammps_topology_semantic_sha256(checkpoint_topology)
    checkpoint = write_geometry_checkpoint(
        package / "geometry_repair",
        iteration=5,
        input_gro=checkpoint_gro,
        output_gro=checkpoint_gro,
        topology=checkpoint_topology,
        qc={"accepted": False},
        accepted=False,
        kind="geometry_repair_round",
        physical_context={
            "pbc_dimensions": "xy",
            "target_box_height_nm": 10.0,
            "wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
            "counterion_count": 0,
            "counterion_source_gro_sha256": "old-upstream-hash",
            "topology_lammps_semantic_sha256": semantic,
            "topology_bond_graph_sha256": graph["bond_graph_sha256"],
        },
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )

    clean = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 0},
    }

    monkeypatch.setattr(
        copolymer_cleanup,
        "_run_formal_make_dry_precleanup",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("atomic downstream checkpoint must supersede precleanup")
        ),
    )
    monkeypatch.setattr(
        copolymer_cleanup,
        "evaluate_lammps_cleanup_resume",
        lambda *_args, **_kwargs: {
            "checks": {
                "source_topology_lammps_semantics": True,
                "completed_lammps_bond_graph_identity": True,
            }
        },
    )
    monkeypatch.setattr(copolymer_cleanup, "_qc", lambda *_args, **_kwargs: clean)
    monkeypatch.setattr(
        copolymer_cleanup,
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
    monkeypatch.setattr(
        copolymer_cleanup,
        "_repair_to_pre_em_clean",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("accepted checkpoint should proceed directly to GROMACS")
        ),
    )
    monkeypatch.setattr(
        copolymer_cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        assert gro == "resumed_geometry_checkpoint.gro"
        (workdir / "final.gro").write_text("final\n0\n1 1 10\n", encoding="ascii")
        return "final.gro", {
            "lbfgs_ok": True,
            "maximum_force": 10.0,
            "grompp_returncode": 0,
        }

    monkeypatch.setattr(copolymer_cleanup, "_run_lbfgs", fake_lbfgs)

    result = copolymer_cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        resume_stage_actions={
            "post_crosslink_lammps_cleanup": "validate_downstream_checkpoint",
            "pre_em_geometry_repair": "resume_next_iteration",
        },
        expected_counterion_count=0,
    )

    assert result["accepted"] is True
    assert result["pre_em_resume"]["source"] == (
        "transactional_geometry_checkpoint"
    )
    assert result["formal_make_dry_precleanup"]["downstream_checkpoint"][
        "checkpoint_id"
    ] == checkpoint["checkpoint_id"]
    assert (workdir / "resumed_geometry_checkpoint.gro").read_text(
        encoding="ascii"
    ).startswith("trusted downstream")
    assert "trusted" in (workdir / "topol.top").read_text(encoding="ascii")
    provenance = json.loads(
        (package / "pre_em_geometry_repair_audit.json").read_text(
            encoding="utf-8"
        )
    )["counterion_provenance"]
    assert provenance["accepted"] is True
    assert provenance["reason"] == "trusted_atomic_geometry_checkpoint"


def test_legacy_pre_em_angle_failure_repairs_from_candidate_not_formal_start(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "cleanup_profile"
    workdir = package / "workdir"
    workdir.mkdir(parents=True)
    for name in ("conf.gro", "formal.gro", "legacy_pre_em.gro"):
        (workdir / name).write_text(f"{name}\n0\n1 1 10\n", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")
    (package / "packing_audit.json").write_text(
        json.dumps({"target_dir": str(workdir), "target_label": "post_crosslink"}),
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        json.dumps({"success": True, "system": "TEST"}), encoding="utf-8"
    )
    (package / "cleanup_loop_audit.json").write_text(
        json.dumps(
            {
                "accepted": False,
                "pre_em_gro": "legacy_pre_em.gro",
                "pre_em_qc": {
                    "gro": "legacy_pre_em.gro",
                    "accepted_geometry": True,
                    "bond": {"fail_count": 0},
                    "detect": {"piercing_count": 0},
                },
                "em_attempts": [{"input_gro": "legacy_pre_em.gro"}],
            }
        ),
        encoding="utf-8",
    )
    clean = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 0},
    }
    angle_failure = {
        **clean,
        "angle": {"missing_params": 0, "fail_count": 1},
    }
    validations = iter(
        [
            {
                "accepted": False,
                "geometry": angle_failure,
                "wall": {"accepted": True},
                "counterions": {"accepted": True, "expected_count": 0},
                "connectivity": {"accepted": True},
                "box": {"accepted": True},
            },
            {
                "accepted": True,
                "geometry": clean,
                "wall": {"accepted": True},
                "counterions": {"accepted": True, "expected_count": 0},
                "connectivity": {"accepted": True},
                "box": {"accepted": True},
            },
        ]
    )
    repair_inputs: list[str] = []

    monkeypatch.setattr(
        copolymer_cleanup,
        "_run_formal_make_dry_precleanup",
        lambda *_args, **_kwargs: (
            "formal.gro",
            {"success": True, "reused_existing_output": True},
        ),
    )
    monkeypatch.setattr(
        copolymer_cleanup,
        "assess_legacy_geometry_candidate_identity",
        lambda *_args, **_kwargs: {"accepted": True, "failures": []},
    )
    monkeypatch.setattr(copolymer_cleanup, "_qc", lambda *_args, **_kwargs: clean)
    monkeypatch.setattr(
        copolymer_cleanup,
        "_fresh_pre_em_validation",
        lambda *_args, **_kwargs: next(validations),
    )

    def fake_repair(_workdir, start_gro, *_args, **_kwargs):
        repair_inputs.append(start_gro)
        (workdir / "repaired.gro").write_text(
            "repaired\n0\n1 1 10\n", encoding="ascii"
        )
        return "repaired.gro", clean, [{"kind": "angle_repair"}]

    monkeypatch.setattr(copolymer_cleanup, "_repair_to_pre_em_clean", fake_repair)
    monkeypatch.setattr(
        copolymer_cleanup,
        "_restore_box_floor",
        lambda _workdir, gro, *_args, **_kwargs: (gro, {"changed": False}),
    )

    def fake_lbfgs(_workdir, gro, *_args, **_kwargs):
        assert gro == "repaired.gro"
        (workdir / "final.gro").write_text("final\n0\n1 1 10\n", encoding="ascii")
        return "final.gro", {"lbfgs_ok": True, "maximum_force": 10.0}

    monkeypatch.setattr(copolymer_cleanup, "_run_lbfgs", fake_lbfgs)

    result = copolymer_cleanup.run_copolymer_cleanup(
        package,
        request_gpu=False,
        target_box_height_nm=10.0,
        resume_stage_actions={
            "post_crosslink_lammps_cleanup": "reuse",
            "pre_em_geometry_repair": "run_fresh_pre_em_qc",
        },
    )

    assert result["accepted"] is True
    assert repair_inputs == ["legacy_pre_em.gro"]
    checkpoint = json.loads(
        (package / "geometry_repair" / "iteration_000" / "completed_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert checkpoint["completed"] is True
    assert checkpoint["accepted"] is True


def test_formal_make_dry_accepts_twelve_lammps_ranks(
    tmp_path: Path, monkeypatch
) -> None:
    package_dir = tmp_path / "package"
    workdir = tmp_path / "raw"
    package_dir.mkdir()
    workdir.mkdir()
    (workdir / "conf.gro").write_text("test coordinates\n", encoding="utf-8")
    (workdir / "topol.top").write_text("test topology\n", encoding="utf-8")
    commands: list[list[str]] = []

    def fake_run_logged(command, _cwd, _log):
        commands.append(command)
        formal_dir = package_dir / "make_dry_style_cleanup"
        if "prepare" in command:
            (formal_dir / "prepare_audit.json").write_text(
                json.dumps({"success": True}), encoding="utf-8"
            )
        else:
            (formal_dir / "soft_min_z_centered.gro").write_text(
                "formal output\n", encoding="utf-8"
            )
            (formal_dir / "lammps_stage_audit.json").write_text(
                json.dumps(
                    {
                        "success": True,
                        "ranks": 12,
                        "lammps_acceleration": {
                            "requested": "auto",
                            "selected": "cpu",
                            "accepted": True,
                        },
                        "engine_health": {"passed": True},
                    }
                ),
                encoding="utf-8",
            )
        return 0

    monkeypatch.setattr(copolymer_cleanup, "_run_logged", fake_run_logged)
    _output, audit = copolymer_cleanup._run_formal_make_dry_precleanup(
        package_dir,
        workdir,
        system="181",
        lammps_command="/opt/lammps/lmp",
        mpiexec_command="/opt/lammps/mpiexec",
        ranks=12,
    )

    assert audit["lammps_ranks"] == 12
    assert audit["lammps_effective_ranks"] == 12
    assert commands[1][commands[1].index("--lammps-ranks") + 1] == "12"


def test_prepare_rejects_wall_violations_before_starting_intermol_or_lammps(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_gro = tmp_path / "source.gro"
    source_gro.write_text(
        "wall violation\n3\n"
        f"{1:5d}{'CL':<5s}{'CL':>5s}{1:5d}{0.5:8.3f}{0.5:8.3f}{0.010:8.3f}\n"
        f"{2:5d}{'POL':<5s}{'C1':>5s}{2:5d}{1.0:8.3f}{1.0:8.3f}{5.000:8.3f}\n"
        f"{2:5d}{'POL':<5s}{'C2':>5s}{3:5d}{1.0:8.3f}{1.0:8.3f}{9.990:8.3f}\n"
        "  2.00000  2.00000 10.00000\n",
        encoding="ascii",
    )
    source_top = tmp_path / "topol.top"
    source_top.write_text("[ bonds ]\n1 2 1\n", encoding="ascii")
    workdir = tmp_path / "cleanup"

    def fake_geometry_topology(_source: Path, output: Path) -> dict[str, object]:
        output.write_text("[ bonds ]\n1 2 1\n", encoding="ascii")
        return {"atom_count": 3, "bond_count": 1}

    called = {"external": False}

    def forbidden_external(*_args: object, **_kwargs: object) -> int:
        called["external"] = True
        raise AssertionError("InterMol/LAMMPS must not start after wall preflight failure")

    monkeypatch.setattr(
        make_dry_cleanup,
        "prepare_bonded_geometry_topology",
        fake_geometry_topology,
    )
    monkeypatch.setattr(make_dry_cleanup, "run_logged", forbidden_external)

    with pytest.raises(RuntimeError, match="wall-clearance preflight failed"):
        make_dry_cleanup.prepare(
            argparse.Namespace(
                workdir=workdir,
                source_gro=source_gro,
                source_top=source_top,
                fixed_box_height_nm=10.0,
                intermol_python=Path("python"),
                run_steps=10,
            )
        )

    assert called["external"] is False
    audit = json.loads((workdir / "prepare_audit.json").read_text(encoding="utf-8"))
    assert audit["lammps_started"] is False
    wall = audit["wall_clearance_preflight"]
    assert wall["mobile_counterion_violation_count"] == 1
    assert wall["covalent_network_violation_count"] == 1


def test_prepare_freezes_z_after_counterion_insertion(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_gro = tmp_path / "source.gro"
    source_gro.write_text(
        "final ion coordinates\n3\n"
        f"{1:5d}{'POL':<5s}{'C1':>5s}{1:5d}{0.5:8.3f}{0.5:8.3f}{0.151:8.3f}\n"
        f"{1:5d}{'POL':<5s}{'C2':>5s}{2:5d}{0.5:8.3f}{0.5:8.3f}{9.700:8.3f}\n"
        f"{2:5d}{'CL':<5s}{'CL':>5s}{3:5d}{1.0:8.3f}{1.0:8.3f}{9.736:8.3f}\n"
        "  2.00000  2.00000 10.00000\n",
        encoding="ascii",
    )
    source_top = tmp_path / "topol.top"
    source_top.write_text("[ bonds ]\n1 2 1\n", encoding="ascii")
    workdir = tmp_path / "cleanup"

    def fake_geometry_topology(_source: Path, output: Path) -> dict[str, object]:
        output.write_text("[ bonds ]\n1 2 1\n", encoding="ascii")
        return {"atom_count": 3, "bond_count": 1}

    def inspect_staged_coordinates(
        _command: list[str], cwd: Path, _log: Path, _env: dict[str, str]
    ) -> int:
        lines = (cwd / "conf.gro").read_text(encoding="ascii").splitlines()
        z_values = [float(row[36:44]) for row in lines[2:5]]
        assert z_values == pytest.approx([0.151, 9.700, 9.736], abs=1.0e-6)
        raise RuntimeError("staged coordinates inspected")

    monkeypatch.setattr(
        make_dry_cleanup,
        "prepare_bonded_geometry_topology",
        fake_geometry_topology,
    )
    monkeypatch.setattr(make_dry_cleanup, "run_logged", inspect_staged_coordinates)

    with pytest.raises(RuntimeError, match="staged coordinates inspected"):
        make_dry_cleanup.prepare(
            argparse.Namespace(
                workdir=workdir,
                source_gro=source_gro,
                source_top=source_top,
                fixed_box_height_nm=10.0,
                intermol_python=Path("python"),
                run_steps=10,
            )
        )

    wall = json.loads(
        (workdir / "wall_clearance_preflight.json").read_text(encoding="utf-8")
    )
    assert wall["accepted"] is True
    assert wall["minimum_covalent_network_wall_distance_nm"] == pytest.approx(0.151)
    assert wall["minimum_counterion_wall_distance_nm"] == pytest.approx(0.264)
