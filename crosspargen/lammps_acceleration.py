from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from typing import Any, Mapping


ACCELERATION_MODES = ("auto", "cpu", "gpu", "kokkos")


def parse_lammps_help(text: str) -> dict[str, Any]:
    """Extract the accelerator capabilities needed by CrossParGen's soft cleanup."""

    installed_match = re.search(
        r"Installed packages:\s*(.*?)(?:\n\s*List of individual style options|\Z)",
        text,
        re.DOTALL | re.IGNORECASE,
    )
    installed = (
        sorted(set(installed_match.group(1).split())) if installed_match else []
    )
    gpu_api_match = re.search(r"^GPU package API:\s*(.+)$", text, re.MULTILINE)
    kokkos_api_match = re.search(r"^KOKKOS package API:\s*(.+)$", text, re.MULTILINE)
    return {
        "installed_packages": installed,
        "gpu_package": "GPU" in installed or gpu_api_match is not None,
        "gpu_api": gpu_api_match.group(1).strip() if gpu_api_match else None,
        "kokkos_package": "KOKKOS" in installed or kokkos_api_match is not None,
        "kokkos_api": kokkos_api_match.group(1).strip() if kokkos_api_match else None,
        "soft_style": bool(re.search(r"\bsoft\b", text)),
        "soft_gpu_style": bool(re.search(r"\bsoft/gpu\b", text)),
        "soft_kokkos_style": bool(re.search(r"\bsoft/kk\b", text)),
        "soft_openmp_style": bool(re.search(r"\bsoft/omp\b", text)),
    }


def _run_probe(
    command: list[str],
    *,
    environment: Mapping[str, str] | None = None,
    timeout: int = 30,
) -> dict[str, Any]:
    try:
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=dict(environment) if environment is not None else None,
        )
        output = completed.stdout + completed.stderr
        return {
            "command": command,
            "returncode": completed.returncode,
            "output": output,
            "error": None,
        }
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {
            "command": command,
            "returncode": None,
            "output": "",
            "error": str(exc),
        }


def probe_lammps_acceleration(
    executable: str,
    *,
    nvidia_smi: str | None = None,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    help_probe = _run_probe([executable, "-h"], environment=environment)
    capabilities = parse_lammps_help(help_probe["output"])
    visible_devices = os.environ.get("CUDA_VISIBLE_DEVICES")
    gpu_probe = (
        _run_probe([nvidia_smi, "-L"], environment=environment)
        if nvidia_smi
        else {
            "command": None,
            "returncode": None,
            "output": "",
            "error": "nvidia-smi was not resolved",
        }
    )
    nvidia_visible = gpu_probe["returncode"] == 0 and bool(gpu_probe["output"].strip())
    capabilities.update(
        {
            "lammps_executable": str(Path(executable).resolve()),
            "help_probe_returncode": help_probe["returncode"],
            "help_probe_error": help_probe["error"],
            "nvidia_smi": nvidia_smi,
            "nvidia_probe_returncode": gpu_probe["returncode"],
            "nvidia_probe_error": gpu_probe["error"],
            "nvidia_gpu_visible": nvidia_visible,
            "cuda_visible_devices": visible_devices,
        }
    )
    capabilities["gpu_soft_usable"] = bool(
        capabilities["gpu_package"]
        and capabilities["soft_gpu_style"]
        and nvidia_visible
    )
    capabilities["kokkos_soft_usable"] = bool(
        capabilities["kokkos_package"]
        and capabilities["soft_kokkos_style"]
        and nvidia_visible
    )
    return capabilities


def select_lammps_acceleration(
    requested: str,
    capabilities: Mapping[str, Any],
    *,
    cpu_ranks: int = 8,
    gpu_id: int = 0,
) -> dict[str, Any]:
    if requested not in ACCELERATION_MODES:
        raise ValueError(
            f"Unknown LAMMPS acceleration mode {requested!r}; "
            f"choose one of {', '.join(ACCELERATION_MODES)}"
        )

    selected = requested
    fallback_reason: str | None = None
    if requested == "auto":
        if capabilities.get("gpu_soft_usable"):
            selected = "gpu"
        elif capabilities.get("kokkos_soft_usable"):
            selected = "kokkos"
        else:
            selected = "cpu"
            fallback_reason = "no_visible_supported_lammps_soft_gpu_style"

    available = {
        "cpu": bool(capabilities.get("soft_style")),
        "gpu": bool(capabilities.get("gpu_soft_usable")),
        "kokkos": bool(capabilities.get("kokkos_soft_usable")),
    }
    accepted = bool(available.get(selected))
    flags: list[str] = []
    ranks = cpu_ranks
    if selected == "gpu":
        flags = ["-sf", "gpu", "-pk", "gpu", "1", "gpuID", str(gpu_id)]
        ranks = 1
    elif selected == "kokkos":
        flags = ["-k", "on", "g", "1", "-sf", "kk"]
        ranks = 1

    return {
        "requested": requested,
        "selected": selected,
        "accepted": accepted,
        "fallback_reason": fallback_reason,
        "command_flags": flags,
        "mpi_ranks": ranks,
        "gpu_id": gpu_id if selected in {"gpu", "kokkos"} else None,
        "capabilities": dict(capabilities),
        "blocker": None if accepted else f"lammps_{selected}_soft_not_available",
    }
