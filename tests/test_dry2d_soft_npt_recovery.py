from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from crosspargen import dry2d_soft_npt_recovery as recovery


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _inputs(tmp_path: Path) -> tuple[Path, Path]:
    gro = tmp_path / "input.gro"
    top = tmp_path / "topol.top"
    gro.write_text("source\n0\n1 1 10\n", encoding="ascii")
    top.write_text("[ system ]\ntest\n", encoding="ascii")
    return gro, top


def _successful_post_em_repair(calls: list[Path] | None = None):
    def fake_repair(**kwargs):
        source = Path(kwargs["source_gro"])
        if calls is not None:
            calls.append(source)
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "repaired_post_em.gro"
        final.write_bytes(source.read_bytes() + b"post-em-repair\n")
        return {
            "accepted": False,
            "valid_next_soft_npt_terminal": True,
            "final_gro": str(final),
            "final_gro_sha256": _sha256(final),
            "final_geometry_qc": {"accepted_geometry": False},
            "final_wall_qc": {"accepted": True},
            "final_connectivity_qc": {"accepted": True},
        }

    return fake_repair


def test_segmented_recovery_runs_10000_steps_until_forcefield_em_passes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _inputs(tmp_path)
    segment_sources: list[bytes] = []
    requested_steps: list[int] = []
    validation_calls = 0
    repair_calls: list[Path] = []

    def fake_segment(**kwargs):
        source = Path(kwargs["source_gro"])
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        requested_steps.append(kwargs["run_steps"])
        segment_sources.append(source.read_bytes())
        terminal = output / "terminal.gro"
        terminal.write_bytes(source.read_bytes() + f"segment-{len(segment_sources)}\n".encode())
        return {
            "accepted": True,
            "runtime_safe_terminal": True,
            "final_gro": str(terminal),
        }

    def fake_validation(**kwargs):
        nonlocal validation_calls
        validation_calls += 1
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "forcefield.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"em\n")
        accepted = validation_calls == 2
        return {
            "accepted": accepted,
            "final_gro": str(final),
            "final_gro_sha256": _sha256(final),
            "gromacs_em_attempts": [
                {
                    "em": {
                        "steep_ok": accepted,
                        "maximum_force": 100.0 if accepted else 900.0,
                    }
                }
            ],
            "final_geometry_qc": {"accepted_geometry": accepted},
        }

    monkeypatch.setattr(recovery, "run_dry2d_soft_npt_experiment", fake_segment)
    monkeypatch.setattr(recovery, "run_forcefield_em_validation", fake_validation)
    monkeypatch.setattr(
        recovery,
        "run_nve_limit_only_experiment",
        _successful_post_em_repair(repair_calls),
    )

    audit = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is True
    assert audit["completed_segment_count"] == 2
    assert audit["cumulative_soft_npt_steps"] == 20_000
    assert requested_steps == [10_000, 10_000]
    assert segment_sources[0] == gro.read_bytes()
    assert segment_sources[1].endswith(b"em\npost-em-repair\n")
    assert repair_calls and repair_calls[0].read_bytes().endswith(b"em\n")
    assert all(row["completed"] for row in audit["rounds"])
    assert audit["rounds"][0]["next_action"] == (
        "run_next_10000_step_soft_npt_segment"
    )
    assert audit["rounds"][0]["next_segment_source_kind"] == (
        "post_forcefield_em_locally_repaired"
    )
    assert audit["rounds"][0]["post_forcefield_em_local_repair_executed"] is True
    assert audit["rounds"][1]["next_action"] == "leave_soft_npt_recovery"
    assert audit["rounds"][1]["post_forcefield_em_local_repair_executed"] is False


def test_segmented_recovery_resumes_completed_failed_round(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _inputs(tmp_path)
    segment_calls = 0
    validation_calls = 0

    def fake_segment(**kwargs):
        nonlocal segment_calls
        segment_calls += 1
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        terminal = output / "terminal.gro"
        terminal.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"segment\n")
        return {
            "accepted": True,
            "runtime_safe_terminal": True,
            "final_gro": str(terminal),
        }

    def fake_validation(**kwargs):
        nonlocal validation_calls
        validation_calls += 1
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "forcefield.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"em\n")
        accepted = validation_calls == 2
        return {
            "accepted": accepted,
            "final_gro": str(final),
            "gromacs_em_attempts": [
                {"em": {"steep_ok": accepted, "maximum_force": 100.0}}
            ],
            "final_geometry_qc": {"accepted_geometry": accepted},
        }

    monkeypatch.setattr(recovery, "run_dry2d_soft_npt_experiment", fake_segment)
    monkeypatch.setattr(recovery, "run_forcefield_em_validation", fake_validation)
    monkeypatch.setattr(
        recovery,
        "run_nve_limit_only_experiment",
        _successful_post_em_repair(),
    )

    first = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
        max_segments=1,
    )
    assert first["accepted"] is False
    assert first["blocker"] == "maximum_soft_npt_segments_exhausted"
    assert segment_calls == 1

    second = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
        max_segments=2,
    )
    assert second["accepted"] is True
    assert second["resumed_completed_segment_count"] == 1
    assert second["completed_segment_count"] == 2
    assert segment_calls == 2
    assert validation_calls == 2


def test_segmented_recovery_fails_closed_after_old_100k_budget(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _inputs(tmp_path)

    def fake_segment(**kwargs):
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        terminal = output / "terminal.gro"
        terminal.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"segment\n")
        return {
            "accepted": True,
            "runtime_safe_terminal": True,
            "final_gro": str(terminal),
        }

    def fake_validation(**kwargs):
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "forcefield.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes())
        return {
            "accepted": False,
            "final_gro": str(final),
            "gromacs_em_attempts": [
                {"em": {"steep_ok": False, "maximum_force": 900.0}}
            ],
            "final_geometry_qc": {"accepted_geometry": False},
        }

    monkeypatch.setattr(recovery, "run_dry2d_soft_npt_experiment", fake_segment)
    monkeypatch.setattr(recovery, "run_forcefield_em_validation", fake_validation)
    monkeypatch.setattr(
        recovery,
        "run_nve_limit_only_experiment",
        _successful_post_em_repair(),
    )

    audit = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["completed_segment_count"] == 10
    assert audit["cumulative_soft_npt_steps"] == 100_000
    assert audit["blocker"] == "maximum_soft_npt_segments_exhausted"


def test_segmented_recovery_rejects_nonproduction_segment_length(
    tmp_path: Path,
) -> None:
    gro, top = _inputs(tmp_path)
    with pytest.raises(ValueError, match="fixed at 10000"):
        recovery.run_segmented_dry2d_soft_npt_recovery(
            source_gro=gro,
            source_topology=top,
            recovery_root=tmp_path / "recovery",
            expected_counterion_count=0,
            segment_steps=9999,
        )


def test_segmented_recovery_sends_runtime_safe_residual_bonds_to_gromacs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _inputs(tmp_path)
    validation_calls = 0

    def fake_segment(**kwargs):
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        terminal = output / "terminal.gro"
        terminal.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"segment\n")
        return {
            "accepted": False,
            "runtime_safe_terminal": True,
            "final_gro": str(terminal),
        }

    def fake_validation(**kwargs):
        nonlocal validation_calls
        validation_calls += 1
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "forcefield.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"em\n")
        return {
            "accepted": True,
            "final_gro": str(final),
            "gromacs_em_attempts": [{"em": {"steep_ok": True}}],
            "final_geometry_qc": {"accepted_geometry": True},
        }

    monkeypatch.setattr(recovery, "run_dry2d_soft_npt_experiment", fake_segment)
    monkeypatch.setattr(recovery, "run_forcefield_em_validation", fake_validation)
    monkeypatch.setattr(
        recovery,
        "run_nve_limit_only_experiment",
        lambda **kwargs: pytest.fail("accepted EM must not invoke local repair"),
    )

    audit = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
    )

    assert validation_calls == 1
    assert audit["accepted"] is True
    assert audit["rounds"][0]["segment_local_hard_gates_passed"] is False
    assert audit["rounds"][0]["segment_terminal_runtime_safe"] is True


def test_segmented_recovery_blocks_when_post_em_repair_is_not_runtime_safe(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _inputs(tmp_path)
    segment_calls = 0

    def fake_segment(**kwargs):
        nonlocal segment_calls
        segment_calls += 1
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        terminal = output / "terminal.gro"
        terminal.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"segment\n")
        return {
            "accepted": True,
            "runtime_safe_terminal": True,
            "final_gro": str(terminal),
        }

    def fake_validation(**kwargs):
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "forcefield.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes() + b"em\n")
        return {
            "accepted": False,
            "final_gro": str(final),
            "gromacs_em_attempts": [{"em": {"steep_ok": False}}],
            "final_geometry_qc": {"accepted_geometry": False},
        }

    def fake_repair(**kwargs):
        output = Path(kwargs["output_dir"])
        output.mkdir(parents=True)
        final = output / "unsafe.gro"
        final.write_bytes(Path(kwargs["source_gro"]).read_bytes())
        return {
            "accepted": False,
            "valid_next_soft_npt_terminal": False,
            "final_gro": str(final),
        }

    monkeypatch.setattr(recovery, "run_dry2d_soft_npt_experiment", fake_segment)
    monkeypatch.setattr(recovery, "run_forcefield_em_validation", fake_validation)
    monkeypatch.setattr(recovery, "run_nve_limit_only_experiment", fake_repair)

    audit = recovery.run_segmented_dry2d_soft_npt_recovery(
        source_gro=gro,
        source_topology=top,
        recovery_root=tmp_path / "recovery",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["completed_segment_count"] == 1
    assert audit["blocker"] == (
        "post_forcefield_em_local_repair_failed_runtime_safety_gate"
    )
    assert segment_calls == 1
    assert audit["rounds"][0]["next_action"] == (
        "blocked_post_forcefield_em_transition"
    )
