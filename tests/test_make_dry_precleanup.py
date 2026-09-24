from __future__ import annotations

import json
from pathlib import Path

from crosspargen import copolymer_cleanup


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


def test_core_geometry_keeps_local_improper_deviations_as_warnings() -> None:
    qc = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "planarity": {"failure_count": 143},
    }

    assert copolymer_cleanup._core_geometry_accepted(qc) is True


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
