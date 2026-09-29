from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any, Mapping


ACCELERATION_MODES = ("auto", "cpu", "gpu", "kokkos")
CPU_LAMMPS_ISOLATION_POLICY_VERSION = "cpu_lammps_cuda_isolation_v1"
CPU_LAMMPS_ISOLATION_ENVIRONMENT = {
    "CUDA_VISIBLE_DEVICES": "",
    "OMPI_MCA_opal_cuda_support": "0",
    "OMPI_MCA_btl": "^smcuda",
    "UCX_TLS": "^cuda",
}


def cpu_lammps_environment(
    environment: Mapping[str, str] | None = None,
) -> dict[str, str]:
    """Build the stage-local environment for an explicitly CPU LAMMPS run."""

    env = dict(environment if environment is not None else os.environ)
    env.update(CPU_LAMMPS_ISOLATION_ENVIRONMENT)
    env.pop("KOKKOS_DEVICE_ID", None)
    return env


def _normalize_cuda_architecture(value: str | None) -> str | None:
    if value is None or not str(value).strip():
        return None
    token = str(value).strip().lower().replace("compute_", "sm_")
    digits = token[3:] if token.startswith("sm_") else token.replace(".", "")
    if not digits.isdigit():
        raise ValueError(
            f"Invalid CUDA architecture {value!r}; expected sm_89 or 8.9"
        )
    return f"sm_{digits}"


def _visible_gpu_tokens(environment: Mapping[str, str] | None = None) -> list[str]:
    env = environment if environment is not None else os.environ
    value = env.get("CUDA_VISIBLE_DEVICES")
    if value is None:
        return []
    return [
        token.strip()
        for token in value.split(",")
        if token.strip() and token.strip() not in {"-1", "none", "None"}
    ]


def inspect_lammps_linkage(executable: str) -> dict[str, Any]:
    """Inspect dynamic linkage without starting the LAMMPS/CUDA runtime."""

    resolved = str(Path(executable).resolve())
    ldd = shutil.which("ldd")
    if not ldd:
        return {
            "lammps_executable": resolved,
            "linkage_probe_command": None,
            "linkage_probe_returncode": None,
            "linkage_probe_error": "ldd was not resolved",
            "cuda_linked": None,
            "cuda_linked_libraries": [],
        }
    probe = _run_probe([ldd, resolved], timeout=10)
    lammps_library_match = re.search(
        r"\bliblammps\.so(?:\.[0-9]+)*\s+=>\s+(\S+)", probe["output"]
    )
    lammps_library = (
        str(Path(lammps_library_match.group(1)).resolve())
        if lammps_library_match
        else None
    )
    libraries = sorted(
        set(
            re.findall(
                r"\b(lib(?:cuda|cudart|nvidia-ml)\.so(?:\.[0-9]+)*)\b",
                probe["output"],
            )
        )
    )
    return {
        "lammps_executable": resolved,
        "linkage_probe_command": probe["command"],
        "linkage_probe_returncode": probe["returncode"],
        "linkage_probe_error": probe["error"],
        "cuda_linked": bool(libraries) if probe["returncode"] == 0 else None,
        "cuda_linked_libraries": libraries,
        "lammps_shared_library": lammps_library,
    }


def inspect_cuda_architectures(
    linkage: Mapping[str, Any],
    *,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """List native CUDA cubins without loading CUDA/NVML or opening a GPU."""

    env = environment if environment is not None else os.environ
    cuobjdump = env.get("CROSSPARGEN_CUOBJDUMP") or shutil.which("cuobjdump")
    library = linkage.get("lammps_shared_library")
    if not cuobjdump or not library:
        return {
            "cuobjdump_command": None,
            "cuobjdump_returncode": None,
            "cuobjdump_error": (
                "cuobjdump was not resolved"
                if not cuobjdump
                else "liblammps shared library was not resolved"
            ),
            "cuda_native_architectures": [],
        }
    probe = _run_probe([str(cuobjdump), "--list-elf", str(library)], timeout=30)
    architectures = sorted(
        set(re.findall(r"\bsm_[0-9]+\b", probe["output"])),
        key=lambda item: int(item.split("_", 1)[1]),
    )
    return {
        "cuobjdump_command": probe["command"],
        "cuobjdump_returncode": probe["returncode"],
        "cuobjdump_error": probe["error"],
        "cuda_native_architectures": architectures,
    }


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
    expected_gpu_architecture: str | None = None,
    runtime_mode: str = "auto",
) -> dict[str, Any]:
    if runtime_mode not in ACCELERATION_MODES:
        raise ValueError(
            f"Unknown LAMMPS probe mode {runtime_mode!r}; "
            f"choose one of {', '.join(ACCELERATION_MODES)}"
        )
    probe_env = environment if environment is not None else os.environ
    visible_devices = probe_env.get("CUDA_VISIBLE_DEVICES")
    visible_tokens = _visible_gpu_tokens(probe_env)
    # Do not invoke NVML/nvidia-smi from a production build.  A wedged NVIDIA
    # kernel driver can leave the probe itself permanently in uninterruptible
    # sleep.  The outer resource allocator must provide CUDA_VISIBLE_DEVICES.
    gpu_probe = {
        "command": None,
        "returncode": None,
        "output": "",
        "error": "runtime nvidia-smi probing is disabled; use CUDA_VISIBLE_DEVICES",
    }
    nvidia_visible = bool(visible_tokens)
    linkage = inspect_lammps_linkage(executable)
    architecture = inspect_cuda_architectures(linkage, environment=probe_env)
    expected_architecture = _normalize_cuda_architecture(
        expected_gpu_architecture or probe_env.get("CROSSPARGEN_GPU_ARCH")
    )
    native_architectures = architecture["cuda_native_architectures"]
    if linkage.get("cuda_linked") is True and expected_architecture is None:
        gpu_runtime_safe = False
        gpu_safety_blocker = "lammps_gpu_architecture_not_declared"
    elif (
        linkage.get("cuda_linked") is True
        and expected_architecture not in native_architectures
    ):
        gpu_runtime_safe = False
        gpu_safety_blocker = (
            "lammps_native_gpu_architecture_missing:"
            f"required={expected_architecture},"
            f"available={','.join(native_architectures) or 'none'}"
        )
    elif linkage.get("cuda_linked") is True:
        gpu_runtime_safe = True
        gpu_safety_blocker = None
    else:
        gpu_runtime_safe = False
        gpu_safety_blocker = "lammps_executable_is_not_cuda_linked"
    help_environment = (
        cpu_lammps_environment(probe_env)
        if runtime_mode == "cpu"
        else dict(probe_env)
    )
    if (
        runtime_mode != "cpu"
        and linkage.get("cuda_linked") is True
        and not gpu_runtime_safe
    ):
        help_probe = {
            "command": [executable, "-h"],
            "returncode": None,
            "output": "",
            "error": (
                "LAMMPS help probe skipped because static CUDA architecture "
                f"preflight failed: {gpu_safety_blocker}"
            ),
        }
    else:
        help_probe = _run_probe(
            [executable, "-h"], environment=help_environment
        )
    capabilities = parse_lammps_help(help_probe["output"])
    kokkos_api = str(capabilities.get("kokkos_api") or "")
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
            "visible_gpu_tokens": visible_tokens,
            "visible_gpu_count": len(visible_tokens),
            "kokkos_host_openmp": bool(
                re.search(r"\bOpenMP\b", kokkos_api, re.IGNORECASE)
            ),
            **linkage,
            **architecture,
            "expected_gpu_architecture": expected_architecture,
            "gpu_runtime_safe": gpu_runtime_safe,
            "gpu_safety_blocker": gpu_safety_blocker,
            "probe_runtime_mode": runtime_mode,
            "cpu_probe_isolation_policy": (
                CPU_LAMMPS_ISOLATION_POLICY_VERSION
                if runtime_mode == "cpu"
                else None
            ),
            "cpu_probe_environment": (
                dict(CPU_LAMMPS_ISOLATION_ENVIRONMENT)
                if runtime_mode == "cpu"
                else None
            ),
        }
    )
    capabilities["gpu_soft_usable"] = bool(
        capabilities["gpu_package"]
        and capabilities["soft_gpu_style"]
        and nvidia_visible
        and gpu_runtime_safe
    )
    capabilities["kokkos_soft_usable"] = bool(
        capabilities["kokkos_package"]
        and capabilities["soft_kokkos_style"]
        and nvidia_visible
        and gpu_runtime_safe
    )
    return capabilities


def select_lammps_acceleration(
    requested: str,
    capabilities: Mapping[str, Any],
    *,
    cpu_ranks: int = 8,
    gpu_ranks: int = 1,
    kokkos_threads: int = 1,
    gpu_id: int = 0,
) -> dict[str, Any]:
    if requested not in ACCELERATION_MODES:
        raise ValueError(
            f"Unknown LAMMPS acceleration mode {requested!r}; "
            f"choose one of {', '.join(ACCELERATION_MODES)}"
        )

    if cpu_ranks < 1:
        raise ValueError("LAMMPS CPU MPI rank count must be positive")
    if gpu_ranks < 1:
        raise ValueError("LAMMPS GPU MPI rank count must be positive")
    if kokkos_threads < 1:
        raise ValueError("LAMMPS Kokkos host thread count must be positive")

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

    cpu_linkage_safe = capabilities.get("cuda_linked") is False
    explicit_cpu_cuda_linked_allowed = bool(
        requested == "cpu" and capabilities.get("cuda_linked") is True
    )
    visible_gpu_count = int(capabilities.get("visible_gpu_count") or 0)
    gpu_rank_mapping_safe = bool(
        visible_gpu_count > 0 and gpu_ranks <= visible_gpu_count
    )
    kokkos_threading_safe = bool(
        kokkos_threads == 1 or capabilities.get("kokkos_host_openmp")
    )
    available = {
        "cpu": bool(
            capabilities.get("soft_style")
            and (cpu_linkage_safe or explicit_cpu_cuda_linked_allowed)
        ),
        "gpu": bool(capabilities.get("gpu_soft_usable")),
        "kokkos": bool(
            capabilities.get("kokkos_soft_usable") and kokkos_threading_safe
        ),
    }
    if selected in {"gpu", "kokkos"} and not gpu_rank_mapping_safe:
        available[selected] = False
    accepted = bool(available.get(selected))
    flags: list[str] = []
    ranks = cpu_ranks
    if selected == "gpu":
        flags = [
            "-sf", "gpu", "-pk", "gpu", str(gpu_ranks),
            "gpuID", str(gpu_id),
        ]
        ranks = gpu_ranks
    elif selected == "kokkos":
        flags = ["-k", "on", "g", str(gpu_ranks)]
        if kokkos_threads > 1:
            flags.extend(["t", str(kokkos_threads)])
        flags.extend(["-sf", "kk", "-pk", "kokkos", "gpu/aware", "off"])
        ranks = gpu_ranks

    blocker: str | None = None
    if not accepted:
        if (
            selected == "cpu"
            and requested == "auto"
            and capabilities.get("cuda_linked") is True
        ):
            blocker = (
                "lammps_auto_cpu_selection_requires_explicit_cpu_mode_or_"
                "cpu_only_executable"
            )
        elif (
            selected == "cpu"
            and capabilities.get("help_probe_returncode") not in (None, 0)
        ):
            blocker = (
                "lammps_cpu_help_probe_failed:returncode="
                f"{capabilities['help_probe_returncode']}"
            )
        elif selected == "cpu" and not capabilities.get("soft_style"):
            blocker = "lammps_cpu_soft_not_available"
        elif selected in {"gpu", "kokkos"} and capabilities.get(
            "gpu_runtime_safe"
        ) is False:
            blocker = str(
                capabilities.get("gpu_safety_blocker")
                or "lammps_gpu_runtime_safety_not_proven"
            )
        elif selected in {"gpu", "kokkos"} and not gpu_rank_mapping_safe:
            blocker = (
                "lammps_gpu_ranks_exceed_visible_gpus:"
                f"ranks={gpu_ranks},visible={visible_gpu_count}"
            )
        elif selected == "kokkos" and not kokkos_threading_safe:
            blocker = (
                "lammps_kokkos_openmp_backend_unavailable:"
                f"api={capabilities.get('kokkos_api')!r},threads={kokkos_threads}"
            )
        else:
            blocker = f"lammps_{selected}_soft_not_available"

    return {
        "requested": requested,
        "selected": selected,
        "accepted": accepted,
        "fallback_reason": fallback_reason,
        "command_flags": flags,
        "mpi_ranks": ranks,
        "cpu_ranks": cpu_ranks,
        "gpu_ranks": gpu_ranks,
        "kokkos_threads": kokkos_threads,
        "visible_gpu_count": visible_gpu_count,
        "gpu_rank_mapping_safe": gpu_rank_mapping_safe,
        "cpu_linkage_safe": cpu_linkage_safe,
        "explicit_cpu_cuda_linked_allowed": explicit_cpu_cuda_linked_allowed,
        "gpu_id": gpu_id if selected in {"gpu", "kokkos"} else None,
        "capabilities": dict(capabilities),
        "blocker": blocker,
    }
