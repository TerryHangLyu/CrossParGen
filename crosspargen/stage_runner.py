from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


@dataclass(frozen=True)
class CommandResult:
    command: list[str]
    cwd: str
    returncode: int
    stdout_tail: str
    audit_path: str


def run_command_with_audit(
    command: list[str],
    cwd: Path,
    audit_path: Path,
    *,
    env: dict[str, str] | None = None,
    tail_lines: int = 120,
    timeout_s: float | None = None,
) -> CommandResult:
    stdout = ""
    returncode = 0
    status = "completed"
    try:
        proc = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=timeout_s,
        )
        stdout = proc.stdout
        returncode = proc.returncode
    except subprocess.TimeoutExpired as exc:
        stdout = exc.stdout or ""
        if isinstance(stdout, bytes):
            stdout = stdout.decode(errors="replace")
        returncode = 124
        status = "timeout"
    except KeyboardInterrupt:
        returncode = 130
        status = "interrupted"
    stdout_tail = "\n".join(stdout.splitlines()[-tail_lines:])
    payload: dict[str, Any] = {
        "created_at": utc_timestamp(),
        "command": command,
        "cwd": str(cwd),
        "returncode": returncode,
        "status": status,
        "timeout_s": timeout_s,
        "stdout_tail": stdout_tail,
        "passed": returncode == 0,
    }
    write_json(audit_path, payload)
    return CommandResult(command, str(cwd), returncode, stdout_tail, str(audit_path))
