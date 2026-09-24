from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .references import ReferencePaths
from .regression import audit_native_regressions
from .snapshot import verify_reference_snapshot


def _run_logged(command: list[str], cwd: Path, log_path: Path) -> dict[str, Any]:
    with log_path.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return {
        "command": command,
        "returncode": completed.returncode,
        "log": str(log_path),
        "passed": completed.returncode == 0,
    }


def run_copolymer_regressions(run_dir: Path) -> dict[str, Any]:
    run_dir = run_dir.resolve()
    mainline_root = Path(__file__).resolve().parents[1]
    project_root = mainline_root.parent
    out_dir = run_dir / "regression"
    out_dir.mkdir(parents=True, exist_ok=True)
    compile_result = _run_logged(
        [sys.executable, "-m", "compileall", "-q", "crosspargen"],
        mainline_root,
        out_dir / "compileall.log",
    )
    smoke_result = _run_logged(
        [sys.executable, "tests/run_smoke_tests.py"],
        mainline_root,
        out_dir / "smoke_tests.log",
    )
    native = audit_native_regressions(
        ReferencePaths(project_root=project_root),
        out_dir / "native_regression",
    )
    protected = verify_reference_snapshot(
        run_dir / "reference_snapshot",
        out_dir,
    )
    pe_audit_path = (
        mainline_root
        / "runs"
        / "pe_aromatic_crosslink_20260723_0"
        / "foyer_overlay_probe_v3"
        / "goal_20260723_0_completion_audit.json"
    )
    pe_audit = json.loads(pe_audit_path.read_text(encoding="utf-8"))
    pe_passed = bool(
        pe_audit.get("passed")
        and all(row.get("passed") for row in pe_audit.get("requirements", []))
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cop3_mainline_and_protected_workflow_regressions",
        "compileall": compile_result,
        "smoke_tests": smoke_result,
        "native_regression": native,
        "protected_reference_hashes": protected,
        "pe_aromatic_reference_completion": {
            "path": str(pe_audit_path),
            "requirement_count": len(pe_audit.get("requirements", [])),
            "passed": pe_passed,
            "policy": (
                "Re-evaluated the protected completion evidence read-only; "
                "the protected run was not overwritten."
            ),
        },
    }
    audit["passed"] = bool(
        compile_result["passed"]
        and smoke_result["passed"]
        and native["passed"]
        and protected["passed"]
        and pe_passed
    )
    write_json(run_dir / "package" / "regression_audit.json", audit)
    return audit
