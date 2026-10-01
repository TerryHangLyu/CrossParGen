from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import pytest

from crosspargen import dry2d_soft_npt_experiment as experiment


def _prepare(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> tuple[Path, Path]:
    gro = tmp_path / "source.gro"
    top = tmp_path / "source.top"
    gro.write_text("test\n1\n    1XLK     C1    1   0.1   0.1   0.5\n1 1 1\n")
    top.write_text("[ system ]\ntest\n")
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
    monkeypatch.setattr(experiment, "_counterion_count", lambda path: 0)
    return gro, top


def test_guarded_soft_npt_uses_xy_walls_and_10000_steps(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    clean_qc = {"accepted_geometry": True}
    monkeypatch.setattr(experiment, "_qc", lambda *args, **kwargs: clean_qc)
    monkeypatch.setattr(experiment, "_legacy_cleanup_topology", lambda path: nullcontext())
    captured: dict[str, object] = {}

    def fake_args(*args: object, **kwargs: object) -> SimpleNamespace:
        captured.update(kwargs)
        return SimpleNamespace()

    def fake_soft(workdir: Path, source: str, prefix: str, args: object):
        (workdir / "soft_npt.gro").write_bytes((workdir / source).read_bytes())
        return "soft_npt.gro", {"lammps_execution": {"success": True}}

    monkeypatch.setattr(experiment, "_reference_cleanup_args", fake_args)
    monkeypatch.setattr(
        experiment,
        "_load_reference_cleanup_module",
        lambda: SimpleNamespace(intermol_soft=fake_soft),
    )
    monkeypatch.setattr(
        experiment,
        "_repair_to_pre_em_clean",
        lambda *args, **kwargs: pytest.fail("clean soft-NPT output needs no local repair"),
    )

    audit = experiment.run_dry2d_soft_npt_experiment(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is True
    assert audit["soft_npt_executed"] is True
    assert audit["gromacs_em_executed"] is False
    assert audit["lammps_run_steps"] == 10000
    assert captured["lammps_profile"] == "production_20260702_npt"
    assert captured["lammps_run_steps"] == 10000
    assert captured["lammps_np"] == 8
    assert captured["pbc_dimensions"] == "xy"
    assert captured["target_box_height_nm"] == 1.0
    assert captured["allow_serial_fallback"] is True
    assert audit["post_npt_local_repair_ranks"] == 8


def test_guarded_soft_npt_refuses_dirty_input(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    monkeypatch.setattr(
        experiment, "_qc", lambda *args, **kwargs: {"accepted_geometry": False}
    )
    monkeypatch.setattr(
        experiment,
        "_load_reference_cleanup_module",
        lambda: pytest.fail("soft-NPT must not start for dirty input"),
    )

    audit = experiment.run_dry2d_soft_npt_experiment(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["blocked_before_soft_npt"] is True
    assert audit["soft_npt_executed"] is False
    assert audit["blocker"] == "dry2d_soft_npt_requires_clean_complete_input"
