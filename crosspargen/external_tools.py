from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from typing import Any, Mapping


TOOL_ALIASES = {
    "gmx": ("gmx", "gmx_mpi"),
    "lammps": ("lmp", "lammps"),
    "mpiexec": ("mpiexec", "mpirun"),
    "orca": ("orca",),
    "nvidia_smi": ("nvidia-smi",),
}

TOOL_ENVIRONMENT_VARIABLES = {
    "gmx": "CROSSPARGEN_GMX",
    "lammps": "CROSSPARGEN_LAMMPS",
    "mpiexec": "CROSSPARGEN_MPIEXEC",
    "orca": "CROSSPARGEN_ORCA",
    "nvidia_smi": "CROSSPARGEN_NVIDIA_SMI",
}

SIDECAR_PREFIX_ENVIRONMENT_VARIABLES = {
    "lammps": "CROSSPARGEN_LAMMPS_PREFIX",
    "mpiexec": "CROSSPARGEN_LAMMPS_PREFIX",
}


def _existing_executable(command: str) -> str | None:
    candidate = Path(command).expanduser()
    if candidate.is_absolute() or candidate.parent != Path("."):
        return (
            str(candidate.resolve())
            if candidate.is_file() and os.access(candidate, os.X_OK)
            else None
        )
    found = shutil.which(command)
    return str(Path(found).resolve()) if found else None


def _active_environment_prefix(environment: Mapping[str, str]) -> Path | None:
    configured = environment.get("CONDA_PREFIX")
    if configured:
        return Path(configured).expanduser().resolve()
    prefix = Path(sys.prefix).resolve()
    return prefix if (prefix / "conda-meta").is_dir() else None


def executable_prefix(executable: str | None) -> str | None:
    if not executable:
        return None
    path = Path(executable).resolve()
    if path.parent.name in {"bin", "Scripts"}:
        return str(path.parent.parent)
    return None


def resolve_executable(
    key: str,
    requested: str | None = None,
    *,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Resolve one external tool without silently preferring a host module.

    Resolution order is an explicit CLI value, a CROSSPARGEN_* override, the managed
    LAMMPS sidecar when applicable, the active conda environment, and finally
    PATH. The returned provenance is suitable for a run audit.
    """

    if key not in TOOL_ALIASES:
        raise ValueError(f"Unknown external tool key: {key}")
    env = os.environ if environment is None else environment
    active_prefix = _active_environment_prefix(env)
    env_name = TOOL_ENVIRONMENT_VARIABLES[key]
    attempts: list[dict[str, str]] = []

    def try_command(command: str, origin: str) -> tuple[str | None, str | None]:
        executable = _existing_executable(command)
        attempts.append(
            {
                "origin": origin,
                "requested": command,
                "resolved": executable or "",
            }
        )
        return executable, origin if executable else None

    executable: str | None = None
    origin: str | None = None
    if requested:
        executable, origin = try_command(requested, "explicit_cli")
    elif env.get(env_name):
        executable, origin = try_command(str(env[env_name]), f"environment:{env_name}")
    else:
        sidecar_prefix: Path | None = None
        sidecar_env_name = SIDECAR_PREFIX_ENVIRONMENT_VARIABLES.get(key)
        if sidecar_env_name and env.get(sidecar_env_name):
            sidecar_prefix = Path(str(env[sidecar_env_name])).expanduser().resolve()
        elif sidecar_env_name and active_prefix:
            for name in ("crosspargen-lammps", "xpoly-lammps"):
                sibling = active_prefix.parent / name
                if sibling.is_dir():
                    sidecar_prefix = sibling.resolve()
                    break
        if sidecar_prefix:
            for alias in TOOL_ALIASES[key]:
                candidate = sidecar_prefix / "bin" / alias
                executable, origin = try_command(
                    str(candidate), "conda_sidecar_environment"
                )
                if executable:
                    break
        if not executable and active_prefix:
            for alias in TOOL_ALIASES[key]:
                candidate = active_prefix / "bin" / alias
                executable, origin = try_command(
                    str(candidate), "active_conda_environment"
                )
                if executable:
                    break
        if not executable:
            for alias in TOOL_ALIASES[key]:
                executable, origin = try_command(alias, "PATH")
                if executable:
                    break

    prefix = executable_prefix(executable)
    within_active_environment = bool(
        executable
        and active_prefix
        and Path(executable).is_relative_to(active_prefix)
    )
    within_managed_environment = bool(
        within_active_environment or origin == "conda_sidecar_environment"
    )
    return {
        "key": key,
        "requested": requested,
        "environment_variable": env_name,
        "environment_override": env.get(env_name),
        "aliases": list(TOOL_ALIASES[key]),
        "available": executable is not None,
        "executable": executable,
        "origin": origin,
        "executable_prefix": prefix,
        "active_environment_prefix": str(active_prefix) if active_prefix else None,
        "within_active_environment": within_active_environment,
        "within_managed_environment": within_managed_environment,
        "attempts": attempts,
    }


def resolve_md_runtime(
    *,
    gmx: str | None = None,
    lammps: str | None = None,
    mpiexec: str | None = None,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    tools = {
        "gmx": resolve_executable("gmx", gmx, environment=environment),
        "lammps": resolve_executable("lammps", lammps, environment=environment),
        "mpiexec": resolve_executable("mpiexec", mpiexec, environment=environment),
    }
    lammps_prefix = tools["lammps"]["executable_prefix"]
    mpiexec_prefix = tools["mpiexec"]["executable_prefix"]
    return {
        "schema_version": 1,
        "resolution_policy": [
            "explicit_cli",
            "CROSSPARGEN_environment_override",
            "managed_conda_sidecar_environment",
            "active_conda_environment",
            "PATH",
        ],
        "tools": tools,
        "lammps_mpiexec_same_prefix": bool(
            lammps_prefix and lammps_prefix == mpiexec_prefix
        ),
    }
