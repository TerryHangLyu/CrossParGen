from __future__ import annotations

import importlib.metadata
import importlib.util
import json
import os
import platform
import re
import site
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from . import __version__
from .audit import utc_timestamp, write_json
from .cleanup_runtime import validate_cleanup_runtime
from .external_tools import resolve_executable
from .lammps_acceleration import parse_lammps_help, probe_lammps_acceleration
from .qm_resp_backend import resolve_qm_python, resolve_xtb
from .selector_runtime import validate_selector_runtime
from .dry_membrane_uniformity_qc import (
    REQUIRED_RUNTIME_FUNCTIONS as UNIFORMITY_QC_REQUIRED_FUNCTIONS,
    runtime_self_test as uniformity_qc_runtime_self_test,
)


PROFILE_REQUIREMENTS = {
    "core": {"numpy", "rdkit"},
    "typing": {"numpy", "rdkit", "foyer", "parmed"},
    "resp": {"numpy", "rdkit", "qm_python", "xtb"},
    "dry2d": {
        "numpy",
        "rdkit",
        "polyconf",
        "gmx",
        "lammps",
        "mpiexec",
        "intermol",
        "cleanup_runtime",
        "selector_runtime",
        "uniformity_qc_runtime",
    },
    "gpu-dry2d": {
        "numpy",
        "rdkit",
        "polyconf",
        "gmx",
        "lammps",
        "mpiexec",
        "intermol",
        "cleanup_runtime",
        "selector_runtime",
        "uniformity_qc_runtime",
        "nvidia_smi",
    },
    "gromacs-gpu-dry2d": {
        "numpy",
        "rdkit",
        "polyconf",
        "gmx",
        "lammps",
        "mpiexec",
        "intermol",
        "cleanup_runtime",
        "selector_runtime",
        "uniformity_qc_runtime",
        "nvidia_smi",
    },
    "auto-dry2d": {
        "numpy",
        "rdkit",
        "polyconf",
        "gmx",
        "lammps",
        "mpiexec",
        "intermol",
        "cleanup_runtime",
        "selector_runtime",
        "uniformity_qc_runtime",
        "qm_python",
        "xtb",
    },
    "full": {
        "numpy",
        "scipy",
        "rdkit",
        "foyer",
        "parmed",
        "polyconf",
        "intermol",
        "qm_python",
        "xtb",
        "gmx",
        "lammps",
        "mpiexec",
        "cleanup_runtime",
        "selector_runtime",
        "uniformity_qc_runtime",
    },
}


def validate_uniformity_qc_runtime() -> dict[str, Any]:
    from . import dry_membrane_uniformity_qc as implementation

    source = Path(implementation.__file__).resolve()
    package_dir = Path(__file__).resolve().parent
    missing = [
        name
        for name in UNIFORMITY_QC_REQUIRED_FUNCTIONS
        if not callable(getattr(implementation, name, None))
    ]
    try:
        self_test = uniformity_qc_runtime_self_test()
        probe_error = None
    except Exception as exc:
        self_test = {"accepted": False}
        probe_error = f"{type(exc).__name__}: {exc}"
    inside_package = source.parent == package_dir
    accepted = bool(not missing and inside_package and self_test.get("accepted"))
    return {
        "accepted": accepted,
        "implementation_module": implementation.__name__,
        "implementation_source": str(source),
        "package_dir": str(package_dir),
        "inside_crosspargen_package": inside_package,
        "required_functions": list(UNIFORMITY_QC_REQUIRED_FUNCTIONS),
        "missing_functions": missing,
        "self_test": self_test,
        "probe_error": probe_error,
        "external_reference_used": False,
    }


def _distribution_version(name: str) -> str | None:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def _module_probe(key: str, module: str, distribution: str, required: set[str]) -> dict[str, Any]:
    spec = importlib.util.find_spec(module)
    available = spec is not None
    return {
        "key": key,
        "module": module,
        "distribution": distribution,
        "required": key in required,
        "available": available,
        "version": _distribution_version(distribution),
        "origin": str(Path(spec.origin).resolve()) if spec and spec.origin else None,
        "status": "pass" if available else ("fail" if key in required else "skip"),
    }


def _executable_probe(
    key: str,
    command: str | None,
    version_args: tuple[str, ...],
    required: set[str],
) -> dict[str, Any]:
    resolution = resolve_executable(key, command)
    executable = resolution["executable"]
    result: dict[str, Any] = {
        **resolution,
        "key": key,
        "requested": command,
        "required": key in required,
        "available": executable is not None,
        "executable": str(Path(executable).resolve()) if executable else None,
        "returncode": None,
        "version_output": "",
    }
    runtime_probe_disabled = key in {"lammps", "nvidia_smi"}
    if executable and not runtime_probe_disabled:
        try:
            completed = subprocess.run(
                [executable, *version_args],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=20,
                check=False,
            )
            result["returncode"] = completed.returncode
            output_limit = 120000 if key == "lammps" else 4000
            result["version_output"] = completed.stdout[:output_limit]
        except (OSError, subprocess.TimeoutExpired) as exc:
            result["probe_error"] = str(exc)
    elif executable and runtime_probe_disabled:
        result["probe_error"] = (
            "runtime probe disabled to avoid touching CUDA/NVML before static "
            "LAMMPS architecture validation"
        )
    result["status"] = (
        "pass" if result["available"] else ("fail" if key in required else "skip")
    )
    return result


def _qm_stack_probe(required: set[str]) -> tuple[dict[str, Any], dict[str, Any]]:
    if not {"qm_python", "xtb"}.intersection(required):
        return (
            {"key": "qm_python", "required": False, "available": False, "status": "skip", "cpu_fallback_available": False, "gpu4pyscf_available": False},
            {"key": "xtb", "required": False, "available": False, "status": "skip"},
        )
    resolution = resolve_qm_python()
    executable = resolution.get("executable")
    qm: dict[str, Any] = {
        **resolution,
        "key": "qm_python",
        "required": "qm_python" in required,
        "returncode": None,
        "version_output": "",
        "cpu_fallback_available": False,
        "gpu4pyscf_available": False,
    }
    if executable:
        script = (
            "import json, pyscf; result={'pyscf_version':pyscf.__version__}; "
            "\ntry:\n import cupy, gpu4pyscf\n result.update(gpu4pyscf_available=True, "
            "gpu4pyscf_version=gpu4pyscf.__version__, device_count=int(cupy.cuda.runtime.getDeviceCount()))"
            "\nexcept Exception as exc:\n result.update(gpu4pyscf_available=False, gpu_error=type(exc).__name__+': '+str(exc))"
            "\nprint(json.dumps(result))"
        )
        try:
            completed = subprocess.run(
                [executable, "-c", script],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=30,
                check=False,
            )
            qm["returncode"] = completed.returncode
            qm["version_output"] = completed.stdout[:8000]
            if completed.returncode == 0:
                payload = json.loads(completed.stdout.strip().splitlines()[-1])
                qm.update(payload)
                qm["cpu_fallback_available"] = True
                qm["version"] = payload.get("pyscf_version")
        except (OSError, subprocess.TimeoutExpired, json.JSONDecodeError) as exc:
            qm["probe_error"] = str(exc)
    qm["available"] = bool(executable and qm["cpu_fallback_available"])
    qm["status"] = "pass" if qm["available"] else ("fail" if qm["required"] else "skip")

    xtb_resolution = resolve_xtb(None, executable or sys.executable)
    xtb: dict[str, Any] = {
        **xtb_resolution,
        "key": "xtb",
        "required": "xtb" in required,
        "returncode": None,
        "version_output": "",
    }
    xtb_executable = xtb_resolution.get("executable")
    if xtb_executable:
        try:
            completed = subprocess.run(
                [xtb_executable, "--version"],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=20,
                check=False,
            )
            xtb["returncode"] = completed.returncode
            xtb["version_output"] = completed.stdout[:4000]
        except (OSError, subprocess.TimeoutExpired) as exc:
            xtb["probe_error"] = str(exc)
    xtb["available"] = bool(xtb_executable and xtb.get("returncode") == 0)
    xtb["status"] = "pass" if xtb["available"] else ("fail" if xtb["required"] else "skip")
    return qm, xtb


def build_doctor_report(
    *,
    profile: str = "full",
    orca: str | None = None,
    gmx: str | None = None,
    lammps: str | None = None,
    mpiexec: str | None = None,
    strict: bool = False,
    require_active_env_tools: bool = False,
    require_managed_env_tools: bool = False,
    allow_system_gmx: bool = False,
) -> dict[str, Any]:
    if profile not in PROFILE_REQUIREMENTS:
        raise ValueError(f"Unknown doctor profile: {profile}")
    required = PROFILE_REQUIREMENTS[profile]
    import crosspargen

    package_source = Path(crosspargen.__file__).resolve()
    distribution_version = _distribution_version("crosspargen")
    identity_warning = bool(distribution_version and distribution_version != __version__)
    identity = {
        "imported_version": __version__,
        "distribution_version": distribution_version,
        "module_file": str(package_source),
        "source_root": str(package_source.parent.parent),
        "console_script": shutil.which("crosspargen"),
        "status": "warn" if identity_warning else "pass",
        "message": (
            "Imported source version differs from installed distribution metadata; "
            "reinstall this source tree or invoke it with an explicit PYTHONPATH."
            if identity_warning
            else "Imported source and installed distribution versions agree."
        ),
    }

    packages = {
        key: _module_probe(key, module, distribution, required)
        for key, module, distribution in (
            ("numpy", "numpy", "numpy"),
            ("scipy", "scipy", "scipy"),
            ("rdkit", "rdkit", "rdkit"),
            ("foyer", "foyer", "foyer"),
            ("parmed", "parmed", "ParmEd"),
            ("polyconf", "polyconf", "polyconf"),
            ("intermol", "intermol", "InterMol"),
        )
    }
    executables = {
        key: probe
        for key, probe in (
            ("orca", _executable_probe("orca", orca, (), required)),
            ("gmx", _executable_probe("gmx", gmx, ("--version",), required)),
            ("lammps", _executable_probe("lammps", lammps, ("-h",), required)),
            ("mpiexec", _executable_probe("mpiexec", mpiexec, ("--version",), required)),
            (
                "nvidia_smi",
                _executable_probe("nvidia_smi", None, ("-L",), required),
            ),
        )
    }
    qm_probe, xtb_probe = _qm_stack_probe(required)
    executables.update({"qm_python": qm_probe, "xtb": xtb_probe})
    cleanup_runtime = validate_cleanup_runtime()
    cleanup_runtime.update(
        {
            "key": "cleanup_runtime",
            "required": "cleanup_runtime" in required,
            "available": bool(cleanup_runtime["accepted"]),
            "origin": cleanup_runtime["runtime_dir"],
            "status": (
                "pass"
                if cleanup_runtime["accepted"]
                else "fail"
                if "cleanup_runtime" in required
                else "skip"
            ),
        }
    )
    selector_runtime = validate_selector_runtime()
    selector_runtime.update(
        {
            "key": "selector_runtime",
            "required": "selector_runtime" in required,
            "available": bool(selector_runtime["accepted"]),
            "origin": selector_runtime["selector_path"],
            "status": (
                "pass"
                if selector_runtime["accepted"]
                else "fail"
                if "selector_runtime" in required
                else "skip"
            ),
        }
    )
    uniformity_qc_runtime = validate_uniformity_qc_runtime()
    uniformity_qc_runtime.update(
        {
            "key": "uniformity_qc_runtime",
            "required": "uniformity_qc_runtime" in required,
            "available": bool(uniformity_qc_runtime["accepted"]),
            "origin": uniformity_qc_runtime["implementation_source"],
            "status": (
                "pass"
                if uniformity_qc_runtime["accepted"]
                else "fail"
                if "uniformity_qc_runtime" in required
                else "skip"
            ),
        }
    )
    bundled_components = {
        "cleanup_runtime": cleanup_runtime,
        "selector_runtime": selector_runtime,
        "uniformity_qc_runtime": uniformity_qc_runtime,
    }
    failures = [
        f"python:{key}" for key, value in packages.items() if value["status"] == "fail"
    ] + [
        f"executable:{key}"
        for key, value in executables.items()
        if value["status"] == "fail"
    ] + [
        f"bundled:{key}"
        for key, value in bundled_components.items()
        if value["status"] == "fail"
    ]
    warnings = ["CrossParGen:distribution-version-mismatch"] if identity_warning else []
    python_isolation = {
        "python_no_user_site": os.environ.get("PYTHONNOUSERSITE"),
        "user_site_enabled": bool(site.ENABLE_USER_SITE),
        "user_site_path": str(Path(site.getusersitepackages()).resolve()),
    }
    if require_managed_env_tools and python_isolation["user_site_enabled"]:
        failures.append("environment:python-user-site-enabled")
    gmx_output = executables["gmx"].get("version_output", "")
    gpu_support_match = re.search(r"^GPU support:\s*(.+)$", gmx_output, re.MULTILINE)
    gmx_gpu_backend = gpu_support_match.group(1).strip() if gpu_support_match else None
    gmx_cuda = bool(gmx_gpu_backend and "CUDA" in gmx_gpu_backend.upper())
    lammps_capabilities = parse_lammps_help(
        executables["lammps"].get("version_output", "")
    )
    lammps_executable = executables["lammps"].get("executable")
    lammps_static_runtime: dict[str, Any] | None = None
    if lammps_executable and Path(str(lammps_executable)).is_file():
        lammps_static_runtime = probe_lammps_acceleration(
            str(lammps_executable),
            environment=os.environ,
            expected_gpu_architecture=os.environ.get("CROSSPARGEN_GPU_ARCH"),
        )
        lammps_capabilities = lammps_static_runtime
    visible_gpu_tokens = [
        token.strip()
        for token in os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",")
        if token.strip() and token.strip() not in {"-1", "none", "None"}
    ]
    capabilities = {
        "gromacs_cuda_build": gmx_cuda,
        "gromacs_gpu_backend": gmx_gpu_backend,
        "nvidia_gpu_visible": bool(visible_gpu_tokens),
        "visible_gpu_tokens": visible_gpu_tokens,
        "gpu_visibility_source": "CUDA_VISIBLE_DEVICES",
        "pyscf_cpu_fallback_available": bool(qm_probe["cpu_fallback_available"]),
        "gpu4pyscf_available": bool(qm_probe["gpu4pyscf_available"]),
        "lammps_gpu_package": lammps_capabilities["gpu_package"],
        "lammps_gpu_api": lammps_capabilities["gpu_api"],
        "lammps_kokkos_package": lammps_capabilities["kokkos_package"],
        "lammps_kokkos_api": lammps_capabilities["kokkos_api"],
        "lammps_soft_gpu_style": lammps_capabilities["soft_gpu_style"],
        "lammps_soft_kokkos_style": lammps_capabilities["soft_kokkos_style"],
        "lammps_soft_gpu_acceleration_available": bool(
            lammps_capabilities["soft_gpu_style"]
            or lammps_capabilities["soft_kokkos_style"]
        ),
        "lammps_gpu_runtime_safe": (
            lammps_static_runtime.get("gpu_runtime_safe")
            if lammps_static_runtime
            else None
        ),
        "lammps_gpu_safety_blocker": (
            lammps_static_runtime.get("gpu_safety_blocker")
            if lammps_static_runtime
            else None
        ),
        "lammps_expected_gpu_architecture": (
            lammps_static_runtime.get("expected_gpu_architecture")
            if lammps_static_runtime
            else os.environ.get("CROSSPARGEN_GPU_ARCH")
        ),
        "lammps_native_gpu_architectures": (
            lammps_static_runtime.get("cuda_native_architectures", [])
            if lammps_static_runtime
            else []
        ),
        "lammps_mpiexec_same_prefix": bool(
            executables["lammps"].get("executable_prefix")
            and executables["lammps"].get("executable_prefix")
            == executables["mpiexec"].get("executable_prefix")
        ),
    }
    gromacs_gpu_profiles = {"gpu-dry2d", "gromacs-gpu-dry2d"}
    if profile in gromacs_gpu_profiles and not capabilities["gromacs_cuda_build"]:
        failures.append("capability:gromacs-cuda-build")
    if profile in gromacs_gpu_profiles and not capabilities["nvidia_gpu_visible"]:
        failures.append("capability:nvidia-gpu-visible")
    if profile == "gpu-dry2d" and not capabilities[
        "lammps_soft_gpu_acceleration_available"
    ]:
        failures.append("capability:lammps-soft-gpu-acceleration")
    if profile == "gpu-dry2d" and capabilities[
        "lammps_gpu_runtime_safe"
    ] is False:
        failures.append("capability:lammps-gpu-runtime-safety")
    if require_active_env_tools:
        for key in ("gmx", "lammps", "mpiexec"):
            if key in required and not executables[key].get("within_active_environment"):
                failures.append(f"environment:{key}-outside-active-environment")
        if {"lammps", "mpiexec"}.issubset(required) and not capabilities[
            "lammps_mpiexec_same_prefix"
        ]:
            failures.append("environment:lammps-mpiexec-prefix-mismatch")
    if require_managed_env_tools:
        if "gmx" in required and not allow_system_gmx and not executables["gmx"].get(
            "within_active_environment"
        ):
            failures.append("environment:gmx-outside-active-environment")
        for key in ("lammps", "mpiexec"):
            if key in required and not executables[key].get(
                "within_managed_environment"
            ):
                failures.append(f"environment:{key}-outside-managed-environments")
        if "qm_python" in required and qm_probe.get("origin") not in {
            "conda_sidecar_environment",
            "environment:CROSSPARGEN_QM_PYTHON",
            "environment:CROSSPARGEN_QM_PREFIX",
            "managed_qm_wrapper",
        }:
            failures.append("environment:qm-python-outside-managed-environments")
        if "xtb" in required and xtb_probe.get("origin") not in {
            "environment:CROSSPARGEN_XTB",
            "environment:CROSSPARGEN_QM_PREFIX",
            "qm_sidecar_environment",
        }:
            failures.append("environment:xtb-outside-managed-environments")
        if {"lammps", "mpiexec"}.issubset(required) and not capabilities[
            "lammps_mpiexec_same_prefix"
        ]:
            failures.append("environment:lammps-mpiexec-prefix-mismatch")
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    success = not failures and not (strict and warnings)
    return {
        "schema_version": 1,
        "created_at": utc_timestamp(),
        "profile": profile,
        "strict": strict,
        "require_active_env_tools": require_active_env_tools,
        "require_managed_env_tools": require_managed_env_tools,
        "allow_system_gmx": allow_system_gmx,
        "success": success,
        "failures": failures,
        "warnings": warnings,
        "identity": identity,
        "runtime": {
            "hostname": platform.node(),
            "platform": platform.platform(),
            "python_executable": str(Path(sys.executable).resolve()),
            "python_version": platform.python_version(),
            "sys_prefix": str(Path(sys.prefix).resolve()),
            "conda_prefix": os.environ.get("CONDA_PREFIX"),
            "conda_default_env": os.environ.get("CONDA_DEFAULT_ENV"),
            "cpu_count": os.cpu_count(),
            "cpu_affinity": affinity,
            "loaded_modules": os.environ.get("LOADEDMODULES", "").split(":")
            if os.environ.get("LOADEDMODULES")
            else [],
        },
        "python_isolation": python_isolation,
        "python_packages": packages,
        "executables": executables,
        "bundled_components": bundled_components,
        "capabilities": capabilities,
    }


def write_doctor_report(path: Path, **kwargs: Any) -> dict[str, Any]:
    report = build_doctor_report(**kwargs)
    write_json(path, report)
    return report
