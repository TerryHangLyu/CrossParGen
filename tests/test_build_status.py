from pathlib import Path

import pytest

from crosspargen.audit import write_json
from crosspargen.build_status import inspect_build_status, run_recorded_build
from crosspargen.v5_balanced_selector import SelectorFailure


def test_build_status_reports_live_stage_and_does_not_start_second_build(tmp_path):
    def build():
        write_json(tmp_path / "package/first_dry_relaxation_audit.json", {"accepted": True})
        status = inspect_build_status(tmp_path)
        assert status["state"] == "running"
        assert status["last_passed_stage"] == "first_dry_relaxation"
        with pytest.raises(SelectorFailure, match="build_already_running"):
            run_recorded_build(tmp_path, "dry2d-build", lambda: 0)
        return 0

    assert run_recorded_build(tmp_path, "dry2d-build", build) == 0
    assert inspect_build_status(tmp_path)["state"] == "completed"


def test_build_status_interrupted_with_no_terminal_record(tmp_path):
    write_json(tmp_path / "build_attempt.json", {"state": "running"})
    (tmp_path / ".crosspargen-build.lock").touch()
    write_json(tmp_path / "package/cleanup_loop_audit.json", {"accepted": True})
    status = inspect_build_status(tmp_path)
    assert status["state"] == "interrupted"
    assert status["last_passed_stage"] == "structure_repair"
    assert status["failure"]["code"] == "no_terminal_build_record"


def test_build_status_keeps_selector_failure_reason(tmp_path):
    def build():
        raise SelectorFailure("solver_timeout", "Budget exhausted")

    with pytest.raises(SelectorFailure):
        run_recorded_build(tmp_path, "bulk3d-build", build)
    status = inspect_build_status(tmp_path)
    assert status["state"] == "failed"
    assert status["failure"]["code"] == "solver_timeout"
    assert "revalidates" in status["resume"]


def test_previous_run_without_a_lifecycle_record_is_read_only(tmp_path: Path):
    audit = tmp_path / "package/bulk3d_completion_audit.json"
    write_json(audit, {"accepted": True})
    assert inspect_build_status(tmp_path)["state"] == "completed"
    assert not (tmp_path / ".crosspargen-build.lock").exists()
    assert not (tmp_path / "build_attempt.json").exists()


def test_legacy_progress_does_not_claim_process_is_running(tmp_path):
    write_json(tmp_path / "package/first_dry_relaxation_audit.json", {"accepted": True})
    assert inspect_build_status(tmp_path)["state"] == "unknown"
