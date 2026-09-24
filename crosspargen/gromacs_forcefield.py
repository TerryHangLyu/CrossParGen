from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Mapping

from .external_tools import resolve_executable


REQUIRED_OPLSAA_FILES = (
    "forcefield.itp",
    "ffnonbonded.itp",
    "ffbonded.itp",
    "atomtypes.atp",
)


def _candidate(path: Path, origin: str) -> dict[str, Any]:
    resolved = path.expanduser().resolve()
    missing = [name for name in REQUIRED_OPLSAA_FILES if not (resolved / name).is_file()]
    return {
        "path": str(resolved),
        "origin": origin,
        "accepted": resolved.is_dir() and not missing,
        "missing_required_files": missing,
    }


def _gromacs_data_prefix(executable: str) -> str | None:
    try:
        completed = subprocess.run(
            [executable, "--version"],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if completed.returncode != 0:
        return None
    match = re.search(r"^Data prefix:\s*(.+?)\s*$", completed.stdout, re.MULTILINE)
    return match.group(1) if match else None


def resolve_oplsaa_forcefield(
    requested: Path | str | None = None,
    *,
    environment: Mapping[str, str] | None = None,
    allow_legacy_fallback: bool = True,
) -> dict[str, Any]:
    """Resolve one complete GROMACS OPLS-AA directory with provenance.

    An explicit path is authoritative and fails without falling through. The
    automatic path follows the managed GROMACS executable/environment before
    considering the historical CrossParGen reference tree.
    """

    env = os.environ if environment is None else environment
    candidates: list[dict[str, Any]] = []
    seen: set[str] = set()

    def add(path: Path | str, origin: str) -> None:
        row = _candidate(Path(path), origin)
        if row["path"] not in seen:
            candidates.append(row)
            seen.add(row["path"])

    if requested is not None:
        add(requested, "explicit_cli_or_api")
        selected = candidates[0]
        if not selected["accepted"]:
            raise FileNotFoundError(
                "Explicit GROMACS OPLS-AA directory is incomplete: "
                f"{selected['path']}; missing {selected['missing_required_files']}"
            )
        return {
            "accepted": True,
            "policy": "explicit_source_forcefield",
            "selected": selected,
            "candidates": candidates,
        }

    configured = env.get("CROSSPARGEN_OPLSAA_FF")
    if configured:
        add(configured, "environment:CROSSPARGEN_OPLSAA_FF")

    gmxlibrary = env.get("GMXLIB")
    if gmxlibrary:
        add(Path(gmxlibrary) / "oplsaa.ff", "environment:GMXLIB")

    gmx = resolve_executable("gmx", environment=env)
    executable = gmx.get("executable")
    executable_prefix = gmx.get("executable_prefix")
    if executable_prefix:
        add(
            Path(str(executable_prefix)) / "share/gromacs/top/oplsaa.ff",
            f"{gmx.get('origin')}:executable_prefix",
        )
    if executable:
        data_prefix = _gromacs_data_prefix(str(executable))
        if data_prefix:
            add(
                Path(data_prefix) / "share/gromacs/top/oplsaa.ff",
                f"{gmx.get('origin')}:gmx_data_prefix",
            )

    add(Path(sys.prefix) / "share/gromacs/top/oplsaa.ff", "python_prefix")

    if allow_legacy_fallback:
        project_root = Path(__file__).resolve().parents[2]
        add(
            project_root / "20260702/10Q5.ff",
            "legacy_project_reference_fallback",
        )

    selected = next((row for row in candidates if row["accepted"]), None)
    if selected is None:
        attempted = ", ".join(row["path"] for row in candidates)
        raise FileNotFoundError(
            "No complete GROMACS OPLS-AA force-field directory was found. "
            "Set --source-forcefield or CROSSPARGEN_OPLSAA_FF. Attempted: "
            + attempted
        )
    return {
        "accepted": True,
        "policy": (
            "managed_or_system_gromacs_then_legacy_fallback"
            if allow_legacy_fallback
            else "managed_or_system_gromacs"
        ),
        "selected": selected,
        "candidates": candidates,
    }


def resolve_oplsaa_forcefield_path(
    requested: Path | str | None = None,
    *,
    environment: Mapping[str, str] | None = None,
    allow_legacy_fallback: bool = True,
) -> tuple[Path, dict[str, Any]]:
    audit = resolve_oplsaa_forcefield(
        requested,
        environment=environment,
        allow_legacy_fallback=allow_legacy_fallback,
    )
    return Path(str(audit["selected"]["path"])), audit
