from __future__ import annotations

import importlib.metadata
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


def _command_probe(command: list[str]) -> dict[str, Any]:
    executable = shutil.which(command[0]) if not Path(command[0]).is_absolute() else command[0]
    if not executable or not Path(executable).exists():
        return {
            "command": command,
            "executable": executable,
            "returncode": None,
            "output": "",
            "available": False,
        }
    try:
        completed = subprocess.run(
            [executable, *command[1:]],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=20,
            check=False,
        )
        output = completed.stdout
        return {
            "command": [executable, *command[1:]],
            "executable": str(Path(executable).resolve()),
            "returncode": completed.returncode,
            "output": output[:12000],
            "available": True,
        }
    except subprocess.TimeoutExpired as exc:
        return {
            "command": [executable, *command[1:]],
            "executable": str(Path(executable).resolve()),
            "returncode": None,
            "output": (exc.stdout or "")[:12000],
            "available": True,
            "timed_out": True,
        }


def _package_version(name: str) -> str | None:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def write_environment_audit(
    package_dir: Path,
    *,
    orca_executable: str,
    gmx_executable: str,
    lammps_executable: str,
    multiwfn_executable: str = "Multiwfn",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    orca_version = None
    for output in sorted((package_dir / "resp_models").glob("*.out")):
        text = output.read_text(encoding="utf-8", errors="replace")
        marker = "Program Version"
        if marker in text:
            orca_version = text.split(marker, 1)[1].splitlines()[0].strip().split()[0]
            break
    cpu_affinity = (
        sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    )
    gmx = _command_probe([gmx_executable, "--version"])
    lammps = _command_probe([lammps_executable, "-h"])
    gpu = _command_probe(["nvidia-smi", "-L"])
    multiwfn = shutil.which(multiwfn_executable)
    audit = {
        "created_at": utc_timestamp(),
        "hostname": platform.node(),
        "platform": platform.platform(),
        "python": {
            "executable": str(Path(sys.executable).resolve()),
            "version": sys.version,
        },
        "python_packages": {
            name: _package_version(name)
            for name in (
                "numpy",
                "scipy",
                "rdkit",
                "foyer",
                "ParmEd",
                "InterMol",
            )
        },
        "cpu": {
            "logical_cpu_count": os.cpu_count(),
            "available_affinity": cpu_affinity,
            "available_affinity_count": len(cpu_affinity) if cpu_affinity else None,
            "orca_parallel_policy": "4 simultaneous jobs x 8 processes = 32 processes",
            "python_qc_worker_limit": 32,
            "gromacs_thread_policy": "1 thread-MPI rank x 8 OpenMP threads",
            "lammps_mpi_policy": "8 MPI ranks when conditional soft cleanup is required",
        },
        "orca": {
            "executable": str(Path(orca_executable).resolve()),
            "version_from_real_output": orca_version,
        },
        "gromacs": gmx,
        "lammps": lammps,
        "multiwfn": {
            "executable": str(Path(multiwfn).resolve()) if multiwfn else None,
            "available": multiwfn is not None,
            "used": False,
            "reason": "ORCA-native RESP was selected as the reproducible backend.",
        },
        "gpu": {
            **gpu,
            "visible": bool(gpu.get("available") and gpu.get("returncode") == 0),
        },
        "loaded_modules": os.environ.get("LOADEDMODULES", "").split(":")
        if os.environ.get("LOADEDMODULES")
        else [],
    }
    audit["success"] = bool(
        audit["orca"]["version_from_real_output"]
        and audit["gromacs"]["available"]
        and audit["lammps"]["available"]
        and audit["cpu"]["available_affinity_count"]
    )
    write_json(package_dir / "environment_audit.json", audit)
    return audit
