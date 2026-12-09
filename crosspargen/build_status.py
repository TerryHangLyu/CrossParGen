from __future__ import annotations

import fcntl
import json
import os
import socket
import tempfile
import time
from pathlib import Path
from typing import Any, Callable

from .audit import read_json, utc_timestamp, write_json
from .v5_balanced_selector import SelectorFailure


_ATTEMPT = "build_attempt.json"
_LOCK = ".crosspargen-build.lock"
_STAGES = (
    ("uncrosslinked_packing", "uncrosslinked_dry_build_audit.json"),
    ("first_dry_relaxation", "first_dry_relaxation_audit.json"),
    ("balanced_selector", "pinned_v5_selector/candidate_*/**/candidate_pool_audit.json"),
    ("balanced_selector", "bulk3d_selector/candidate_*/candidate_pool_audit.json"),
    ("balanced_selector", "pinned_v5_selector/candidate_*/**/selector_audit.json"),
    ("balanced_selector", "bulk3d_selector/candidate_*/selector_audit.json"),
    ("balanced_selector", "membrane_build_audit.json"),
    ("topology", "copolymer_topology_audit.json"),
    ("structure_repair", "cleanup_loop_audit.json"),
    ("geometry_qc", "final_qc.json"),
    ("formal_annealing", "formal_annealing_audit.json"),
    ("formal_annealing", "formal_bulk3d_annealing_audit.json"),
    ("post_annealing_qc", "post_annealing_dry_qc.json"),
    ("post_annealing_qc", "post_annealing_bulk3d_qc.json"),
    ("adaptive_annealing", "annealing_energy_search_integration_audit.json"),
    ("final_publication", "dry_stage_complete.json"),
    ("final_publication", "make_bulk_crosslinked/bulk3d_stage_complete.json"),
    ("blend_build", "multispecies_blend_audit.json"),
    ("completion", "dry2d_completion_audit.json"),
    ("completion", "bulk3d_completion_audit.json"),
    ("resume_preflight", "dry2d_resume_blocked_audit.json"),
    ("candidate_failure", "candidate_failure_audit.json"),
)


def _read(path: Path) -> dict[str, Any]:
    try:
        data = read_json(path)
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _rows(run_dir: Path) -> list[tuple[int, str, Path, dict[str, Any]]]:
    packages = [run_dir] if run_dir.name == "package" else [run_dir / "package"]
    packages.extend(sorted(run_dir.glob("candidates/candidate_*/package")))
    paths = [
        (stage, path) for package in packages for stage, pattern in _STAGES
        for path in package.glob(pattern)
    ]
    paths.extend(("completion", path) for path in run_dir.glob("dry2d_candidate_set_summary.json"))
    rows = []
    for stage, path in paths:
        try:
            modified = path.stat().st_mtime_ns
        except OSError:
            continue
        if data := _read(path):
            rows.append((modified, stage, path, data))
    return sorted(rows, key=lambda row: (row[0], str(row[2])))


def _failure(stage: str, data: dict[str, Any]) -> dict[str, Any] | None:
    candidate = data.get("candidate_set_selection") or {}
    nested = candidate.get("primary_candidate_failure") or {}
    if nested and not data.get("accepted"):
        data = nested
    code = data.get("primary_failure_code") or data.get("failure_reason")
    message = data.get("primary_failure_message") or data.get("error")
    if not code and data.get("blocked"):
        code = data.get("blocker") or "build_blocked"
    if not code and stage == "completion" and data.get("accepted") is False:
        code = "final_gates_not_accepted"
        message = message or data.get("remaining_required_gates")
    return (
        {"stage": data.get("primary_failure_phase") or stage, "code": code, "message": message}
        if code else None
    )


def _active(lock: Path) -> bool | None:
    try:
        with lock.open("rb") as handle:
            try:
                fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                return True
            return False
    except OSError:
        return None


def inspect_build_status(run_dir: Path) -> dict[str, Any]:
    root = run_dir.resolve()
    lifecycle_root = root.parent if root.name == "package" else root
    attempt = _read(lifecycle_root / _ATTEMPT)
    active = _active(lifecycle_root / _LOCK)
    rows = _rows(root)
    recent = [row for row in rows if row[0] >= attempt.get("started_ns", 0)]
    latest = recent[-1] if recent else None
    accepted = [row for row in rows if (
        row[3].get("accepted") is True
        or row[3].get("accepted_as_selector_plan") is True
        or row[3].get("success") is True
    )]
    failure = next(
        (value for _, stage, _, data in reversed(recent) if (value := _failure(stage, data))),
        None,
    )
    state = "unknown"
    if active is True:
        state = "running"
    elif attempt.get("state") == "running":
        state = "interrupted" if active is False else "unknown"
        failure = failure or {"stage": latest[1] if latest else None, "code": "no_terminal_build_record"}
    elif attempt.get("state") in {"completed", "failed", "interrupted"}:
        state = attempt["state"]
        failure = attempt.get("failure") or failure
    elif latest and latest[1] in {"completion", "candidate_failure", "resume_preflight"}:
        if latest[3].get("accepted") is True:
            state = "completed"
        elif failure:
            state = "failed"
    elif latest and _failure(latest[1], latest[3]):
        state = "failed"
    if state in {"completed", "running", "unknown"}:
        failure = None
    return {
        "state": state,
        "run_dir": str(root),
        "last_recorded_stage": latest[1] if latest else None,
        "latest_audit": str(latest[2].relative_to(root)) if latest else None,
        "last_passed_stage": accepted[-1][1] if accepted else None,
        "last_passed_audit": str(accepted[-1][2].relative_to(root)) if accepted else None,
        "failure": failure,
        "attempt": attempt or None,
        "resume": (
            "Repeat the original build command and run directory; the build revalidates reusable stages."
            if state in {"failed", "interrupted"} else None
        ),
    }


def run_recorded_build(run_dir: Path, command: str, build: Callable[[], int]) -> int:
    root = run_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    with (root / _LOCK).open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise SelectorFailure("build_already_running", f"Run directory is in use: {root}") from exc
        record = {
            "schema": "crosspargen.build_attempt/v1", "command": command,
            "state": "running", "host": socket.gethostname(), "pid": os.getpid(),
            "started_ns": time.time_ns(), "started_at": utc_timestamp(),
        }

        def save() -> None:
            with tempfile.NamedTemporaryFile(dir=root, prefix=".build-attempt-", delete=False) as handle:
                temporary = Path(handle.name)
            try:
                write_json(temporary, record)
                temporary.replace(root / _ATTEMPT)
            finally:
                temporary.unlink(missing_ok=True)

        save()
        try:
            status = build()
        except KeyboardInterrupt:
            record.update(state="interrupted", failure={"code": "keyboard_interrupt"})
            raise
        except Exception as exc:
            record.update(state="failed", failure={
                "stage": "balanced_selector" if isinstance(exc, SelectorFailure) else None,
                "code": exc.reason if isinstance(exc, SelectorFailure) else "execution_error",
                "message": str(exc),
            })
            raise
        else:
            failure = None
            if status:
                for modified, stage, _, data in reversed(_rows(root)):
                    if modified >= record["started_ns"] and (failure := _failure(stage, data)):
                        break
            record.update(
                state="failed" if status else "completed", returncode=status,
                failure=(failure or {"code": "build_rejected"}) if status else None,
            )
            return status
        finally:
            record["finished_at"] = utc_timestamp()
            save()
