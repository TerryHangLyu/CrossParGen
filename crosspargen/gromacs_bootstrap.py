from __future__ import annotations

import hashlib
import http.client
import os
import re
import shlex
import shutil
import subprocess
import tarfile
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Mapping, Sequence

from .audit import utc_timestamp, write_json


GROMACS_VERSION = "2024.5"
GROMACS_SOURCE_URL = (
    "https://ftp.gromacs.org/gromacs/gromacs-2024.5.tar.gz"
)
GROMACS_SOURCE_SHA256 = (
    "fecf06b186cddb942cfb42ee8da5f3eb2b9993e6acc0a2f18d14ac0b014424f3"
)
MINIMUM_SYSTEM_GROMACS = (2024, 0)
MINIMUM_CUDA = (11, 0)
UNSUPPORTED_CUDA = {(11, 3)}
MINIMUM_CMAKE = (3, 18, 4)


def _version_tuple(text: str, *, fields: int = 3) -> tuple[int, ...] | None:
    match = re.search(r"(\d+)(?:\.(\d+))?(?:\.(\d+))?", text)
    if not match:
        return None
    values = [int(value or 0) for value in match.groups()]
    return tuple(values[:fields])


def parse_gromacs_version_output(output: str) -> dict[str, Any]:
    version_match = re.search(
        r"^GROMACS version:\s*(?:GROMACS version:\s*)?([^\s]+)",
        output,
        re.MULTILINE | re.IGNORECASE,
    )
    mpi_match = re.search(r"^MPI library:\s*(.+)$", output, re.MULTILINE)
    gpu_match = re.search(r"^GPU support:\s*(.+)$", output, re.MULTILINE)
    version_text = version_match.group(1).strip() if version_match else None
    version = _version_tuple(version_text or "", fields=2)
    mpi = mpi_match.group(1).strip() if mpi_match else None
    gpu = gpu_match.group(1).strip() if gpu_match else None
    reasons: list[str] = []
    if version is None or version < MINIMUM_SYSTEM_GROMACS:
        reasons.append("gromacs_version_older_than_2024.0_or_unreadable")
    if not gpu or "CUDA" not in gpu.upper():
        reasons.append("gromacs_cuda_support_missing")
    if not mpi or "THREAD_MPI" not in mpi.upper().replace("-", "_"):
        reasons.append("gromacs_is_not_thread_mpi")
    return {
        "version": version_text,
        "version_tuple": list(version) if version else None,
        "mpi_library": mpi,
        "gpu_support": gpu,
        "qualified": not reasons,
        "rejection_reasons": reasons,
    }


def parse_nvcc_version_output(output: str) -> dict[str, Any]:
    match = re.search(r"release\s+(\d+)\.(\d+)", output, re.IGNORECASE)
    version = (int(match.group(1)), int(match.group(2))) if match else None
    reasons: list[str] = []
    if version is None:
        reasons.append("cuda_version_unreadable")
    elif version < MINIMUM_CUDA:
        reasons.append("cuda_older_than_11.0")
    elif version in UNSUPPORTED_CUDA:
        reasons.append("cuda_11.3_is_unsupported_by_gromacs_2024.5")
    return {
        "version": ".".join(str(item) for item in version) if version else None,
        "version_tuple": list(version) if version else None,
        "basic_version_gate": not reasons,
        "rejection_reasons": reasons,
    }


def _run(
    command: Sequence[str],
    *,
    environment: Mapping[str, str] | None = None,
    timeout: int = 30,
) -> dict[str, Any]:
    try:
        completed = subprocess.run(
            list(command),
            env=dict(environment) if environment is not None else None,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=timeout,
            check=False,
        )
        return {
            "command": list(command),
            "returncode": completed.returncode,
            "output": completed.stdout,
        }
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {
            "command": list(command),
            "returncode": None,
            "output": "",
            "error": str(exc),
        }


def _module_environment(module_name: str) -> tuple[dict[str, str] | None, str | None]:
    script = r'''
if ! type module >/dev/null 2>&1; then
  for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /shared/opt/lmod/lmod/init/bash; do
    if [[ -r "$init" ]]; then source "$init"; break; fi
  done
fi
type module >/dev/null 2>&1 || exit 127
module load "$1" >/dev/null 2>&1 || exit 126
env -0
'''
    result = subprocess.run(
        ["bash", "-c", script, "CrossParGen-module-probe", module_name],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if result.returncode != 0:
        error = result.stderr.decode(errors="replace").strip()
        return None, error or f"module load returned {result.returncode}"
    environment: dict[str, str] = {}
    for item in result.stdout.split(b"\0"):
        if b"=" not in item:
            continue
        key, value = item.split(b"=", 1)
        environment[key.decode(errors="replace")] = value.decode(errors="replace")
    return environment, None


def _probe_gromacs_executable(
    executable: str,
    *,
    origin: str,
    environment: Mapping[str, str] | None = None,
    module_name: str | None = None,
) -> dict[str, Any]:
    result = _run([executable, "--version"], environment=environment)
    parsed = parse_gromacs_version_output(result["output"])
    return {
        "origin": origin,
        "module": module_name,
        "executable": str(Path(executable).resolve()),
        "returncode": result["returncode"],
        "probe_error": result.get("error"),
        "version_output": result["output"][:8000],
        **parsed,
        "qualified": bool(result["returncode"] == 0 and parsed["qualified"]),
    }


def discover_system_gromacs(
    *,
    requested: str | None = None,
    module_name: str | None = None,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    env = dict(os.environ if environment is None else environment)
    candidates: list[dict[str, Any]] = []
    seen: set[str] = set()

    command_candidates = [
        (requested, "explicit_cli"),
        (env.get("CROSSPARGEN_GMX"), "environment:CROSSPARGEN_GMX"),
        (shutil.which("gmx", path=env.get("PATH")), "PATH"),
        (shutil.which("gmx_mpi", path=env.get("PATH")), "PATH"),
    ]
    for executable, origin in command_candidates:
        if not executable:
            continue
        resolved = str(Path(executable).expanduser().resolve())
        if resolved in seen or not os.access(resolved, os.X_OK):
            continue
        seen.add(resolved)
        candidates.append(_probe_gromacs_executable(resolved, origin=origin, environment=env))

    modules = []
    for candidate in (
        module_name,
        env.get("CROSSPARGEN_GROMACS_MODULE"),
        "GROMACS",
        "gromacs",
    ):
        if candidate and candidate not in modules:
            modules.append(candidate)
    for candidate_module in modules:
        module_env, error = _module_environment(candidate_module)
        if module_env is None:
            candidates.append(
                {
                    "origin": "environment_module",
                    "module": candidate_module,
                    "qualified": False,
                    "rejection_reasons": ["module_load_failed"],
                    "probe_error": error,
                }
            )
            continue
        executable = shutil.which("gmx", path=module_env.get("PATH")) or shutil.which(
            "gmx_mpi", path=module_env.get("PATH")
        )
        if not executable:
            candidates.append(
                {
                    "origin": "environment_module",
                    "module": candidate_module,
                    "qualified": False,
                    "rejection_reasons": ["module_did_not_supply_gmx"],
                }
            )
            continue
        resolved = str(Path(executable).resolve())
        if resolved in seen:
            continue
        seen.add(resolved)
        candidates.append(
            _probe_gromacs_executable(
                resolved,
                origin="environment_module",
                environment=module_env,
                module_name=candidate_module,
            )
        )

    selected = next((item for item in candidates if item.get("qualified")), None)
    return {"found": selected is not None, "selected": selected, "candidates": candidates}


def _cuda_roots(environment: Mapping[str, str]) -> list[tuple[Path, str]]:
    rows: list[tuple[Path, str]] = []
    for key in ("CUDAToolkit_ROOT", "CUDA_HOME", "CUDA_PATH", "EBROOTCUDA"):
        if environment.get(key):
            rows.append((Path(environment[key]).expanduser(), f"environment:{key}"))
    nvcc = shutil.which("nvcc", path=environment.get("PATH"))
    if nvcc:
        rows.append((Path(nvcc).resolve().parent.parent, "PATH:nvcc"))
    rows.extend((Path(path), "standard_location") for path in ("/usr/local/cuda", "/opt/cuda"))
    return rows


def _probe_cuda_root(
    root: Path,
    *,
    origin: str,
    environment: Mapping[str, str],
    module_name: str | None = None,
) -> dict[str, Any]:
    root = root.resolve()
    nvcc = root / "bin" / "nvcc"
    if not nvcc.is_file() or not os.access(nvcc, os.X_OK):
        return {
            "root": str(root),
            "origin": origin,
            "module": module_name,
            "qualified": False,
            "rejection_reasons": ["nvcc_not_found_under_cuda_root"],
        }
    result = _run([str(nvcc), "--version"], environment=environment)
    parsed = parse_nvcc_version_output(result["output"])
    return {
        "root": str(root),
        "nvcc": str(nvcc),
        "origin": origin,
        "module": module_name,
        "returncode": result["returncode"],
        "probe_error": result.get("error"),
        "version_output": result["output"][:4000],
        **parsed,
        "qualified": bool(result["returncode"] == 0 and parsed["basic_version_gate"]),
    }


def discover_cuda_toolkit(
    *,
    requested_root: str | None = None,
    module_name: str | None = None,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    env = dict(os.environ if environment is None else environment)
    sources: list[tuple[dict[str, str], Path, str, str | None]] = []
    if requested_root:
        sources.append((env, Path(requested_root).expanduser(), "explicit_cli", None))
    sources.extend((env, root, origin, None) for root, origin in _cuda_roots(env))

    modules = []
    for candidate in (module_name, env.get("CROSSPARGEN_CUDA_MODULE"), "CUDA"):
        if candidate and candidate not in modules:
            modules.append(candidate)
    module_errors: list[dict[str, Any]] = []
    module_environments: dict[str, dict[str, str]] = {}
    for candidate_module in modules:
        module_env, error = _module_environment(candidate_module)
        if module_env is None:
            module_errors.append(
                {
                    "origin": "environment_module",
                    "module": candidate_module,
                    "qualified": False,
                    "rejection_reasons": ["module_load_failed"],
                    "probe_error": error,
                }
            )
            continue
        module_environments[candidate_module] = module_env
        sources.extend(
            (module_env, root, origin, candidate_module)
            for root, origin in _cuda_roots(module_env)
        )

    candidates: list[dict[str, Any]] = []
    seen: set[tuple[str, str | None]] = set()
    for candidate_env, root, origin, candidate_module in sources:
        key = (str(root.resolve()), candidate_module)
        if key in seen:
            continue
        seen.add(key)
        candidates.append(
            _probe_cuda_root(
                root,
                origin=origin if not candidate_module else "environment_module",
                environment=candidate_env,
                module_name=candidate_module,
            )
        )
    candidates.extend(module_errors)
    selected = next((item for item in candidates if item.get("qualified")), None)
    selected_environment = (
        module_environments.get(selected.get("module"))
        if selected and selected.get("module")
        else env
    )
    return {
        "found": selected is not None,
        "selected": selected,
        "candidates": candidates,
        "_selected_environment": selected_environment,
    }


def plan_gromacs_bootstrap(
    *,
    gmx: str | None = None,
    gromacs_module: str | None = None,
    cuda_root: str | None = None,
    cuda_module: str | None = None,
    prefix: Path | None = None,
    force_source_build: bool = False,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    env = dict(os.environ if environment is None else environment)
    system = (
        {
            "found": False,
            "selected": None,
            "candidates": [],
            "not_checked_reason": "force_source_build_requested",
        }
        if force_source_build
        else discover_system_gromacs(
            requested=gmx, module_name=gromacs_module, environment=env
        )
    )
    cuda = (
        {
            "found": False,
            "selected": None,
            "candidates": [],
            "not_checked_reason": "qualified_system_gromacs_found",
            "_selected_environment": None,
        }
        if system["found"]
        else discover_cuda_toolkit(
            requested_root=cuda_root, module_name=cuda_module, environment=env
        )
    )
    cuda_public = {key: value for key, value in cuda.items() if not key.startswith("_")}
    install_prefix = prefix or (Path(env["CONDA_PREFIX"]) if env.get("CONDA_PREFIX") else None)
    if system["found"]:
        strategy = "reuse_system_gromacs"
        status = "ready"
        blocker = None
    elif cuda["found"] and install_prefix:
        strategy = "build_gromacs_2024.5_with_system_cuda"
        status = "ready"
        blocker = None
    elif cuda["found"]:
        strategy = None
        status = "blocked"
        blocker = "no_active_or_explicit_conda_install_prefix"
    else:
        strategy = None
        status = "blocked"
        blocker = "cuda_toolkit_not_found"
    return {
        "schema_version": 1,
        "created_at": utc_timestamp(),
        "status": status,
        "strategy": strategy,
        "blocker": blocker,
        "policy": [
            "reuse_qualified_system_cuda_thread_mpi_gromacs",
            "build_gromacs_2024.5_into_conda_prefix_with_system_cuda",
            "stop_and_require_user_to_install_or_load_cuda_toolkit",
        ],
        "automatic_conda_cuda_fallback": False,
        "force_source_build": force_source_build,
        "install_prefix": str(install_prefix.resolve()) if install_prefix else None,
        "system_gromacs": system,
        "cuda_toolkit": cuda_public,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _safe_extract(archive: Path, destination: Path) -> None:
    destination = destination.resolve()
    with tarfile.open(archive, "r:gz") as handle:
        for member in handle.getmembers():
            target = (destination / member.name).resolve()
            if not target.is_relative_to(destination):
                raise RuntimeError(f"Unsafe path in GROMACS archive: {member.name}")
        handle.extractall(destination)


def _download_source(
    archive: Path, *, attempts: int = 5, retry_delay: float = 1.0
) -> None:
    archive.parent.mkdir(parents=True, exist_ok=True)
    partial = archive.with_suffix(archive.suffix + ".partial")
    last_error: Exception | None = None
    for attempt in range(1, max(1, attempts) + 1):
        if partial.is_file() and _sha256(partial) == GROMACS_SOURCE_SHA256:
            partial.replace(archive)
            return

        offset = partial.stat().st_size if partial.is_file() else 0
        headers = {"Range": f"bytes={offset}-"} if offset else {}
        request = urllib.request.Request(GROMACS_SOURCE_URL, headers=headers)
        action = f"resuming at byte {offset}" if offset else "starting"
        print(
            f"CrossParGen: GROMACS source download attempt {attempt}/{attempts} ({action})",
            flush=True,
        )
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                status = getattr(response, "status", response.getcode())
                content_range = response.headers.get("Content-Range", "")
                resumed = bool(
                    offset
                    and status == 206
                    and content_range.startswith(f"bytes {offset}-")
                )
                mode = "ab" if resumed else "wb"
                expected = response.headers.get("Content-Length")
                expected_bytes = int(expected) if expected else None
                received = 0
                with partial.open(mode) as handle:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk:
                            break
                        handle.write(chunk)
                        received += len(chunk)
                if expected_bytes is not None and received != expected_bytes:
                    raise OSError(
                        "incomplete HTTP response: "
                        f"received {received} of {expected_bytes} bytes"
                    )
        except (
            http.client.IncompleteRead,
            TimeoutError,
            urllib.error.URLError,
            OSError,
        ) as exc:
            last_error = exc
            if isinstance(exc, urllib.error.HTTPError) and exc.code == 416:
                partial.unlink(missing_ok=True)
            if attempt < attempts:
                print(f"CrossParGen: download interrupted ({exc}); retrying", flush=True)
                time.sleep(retry_delay * min(2 ** (attempt - 1), 8))
            continue

        if _sha256(partial) == GROMACS_SOURCE_SHA256:
            partial.replace(archive)
            return

        last_error = RuntimeError("downloaded archive failed SHA256 verification")
        partial.unlink(missing_ok=True)
        if attempt < attempts:
            print("CrossParGen: source checksum mismatch; restarting download", flush=True)
            time.sleep(retry_delay * min(2 ** (attempt - 1), 8))

    raise RuntimeError(
        f"Could not download verified GROMACS 2024.5 source after {attempts} attempts: "
        f"{last_error}"
    )


def _check_build_prerequisites(environment: Mapping[str, str]) -> dict[str, Any]:
    rows: dict[str, Any] = {}
    for name, command in (
        ("cmake", shutil.which("cmake", path=environment.get("PATH"))),
        ("cxx", environment.get("CXX") or shutil.which("c++", path=environment.get("PATH"))),
    ):
        if not command:
            rows[name] = {"available": False}
            continue
        result = _run([command, "--version"], environment=environment)
        rows[name] = {
            "available": result["returncode"] == 0,
            "executable": str(Path(command).resolve()),
            "version_output": result["output"][:1000],
        }
    cmake_version = _version_tuple(rows.get("cmake", {}).get("version_output", ""))
    rows["cmake"]["version_tuple"] = list(cmake_version) if cmake_version else None
    rows["cmake"]["qualified"] = bool(cmake_version and cmake_version >= MINIMUM_CMAKE)
    rows["cxx"]["qualified"] = bool(rows["cxx"].get("available"))
    rows["qualified"] = bool(rows["cmake"]["qualified"] and rows["cxx"]["qualified"])
    return rows


def _cuda_install_layout(root: Path) -> dict[str, str | None]:
    """Resolve both traditional and multi-architecture CUDA installations."""
    root = root.resolve()
    include_candidates = [root / "include"]
    include_candidates.extend(sorted((root / "targets").glob("*/include")))
    include_dir = next(
        (
            path
            for path in include_candidates
            if (path / "cuda_runtime.h").is_file()
            and (path / "device_functions.h").is_file()
        ),
        None,
    )

    library_candidates = [root / "lib64", root / "lib"]
    library_candidates.extend(sorted((root / "targets").glob("*/lib")))
    library_candidates.extend(sorted((root / "targets").glob("*/lib64")))
    library_dir = next(
        (
            path
            for path in library_candidates
            if (path / "libcudart_static.a").is_file()
            or any(path.glob("libcudart.so*"))
        ),
        None,
    )
    static_runtime = (
        library_dir / "libcudart_static.a"
        if library_dir and (library_dir / "libcudart_static.a").is_file()
        else None
    )
    shared_runtime = (
        next(iter(sorted(library_dir.glob("libcudart.so*"))), None)
        if library_dir
        else None
    )
    return {
        "include_dir": str(include_dir) if include_dir else None,
        "library_dir": str(library_dir) if library_dir else None,
        "cudart_static": str(static_runtime) if static_runtime else None,
        "cudart_shared": str(shared_runtime) if shared_runtime else None,
    }


def _write_module_activation(prefix: Path, module_name: str, source_root: Path) -> Path:
    wrapper_source = source_root / "scripts" / "crosspargen_module_gmx.sh"
    wrapper = prefix / "bin" / "CrossParGen-module-gmx"
    wrapper.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(wrapper_source, wrapper)
    wrapper.chmod(0o755)
    activation = prefix / "etc" / "conda" / "activate.d" / "crosspargen_gromacs.sh"
    activation.parent.mkdir(parents=True, exist_ok=True)
    activation.write_text(
        f"export CROSSPARGEN_GROMACS_MODULE={shlex.quote(module_name)}\n"
        f"export CROSSPARGEN_GMX={shlex.quote(str(wrapper))}\n",
        encoding="utf-8",
    )
    return activation


def _write_cuda_build_activation(
    prefix: Path, cuda_root: Path, cuda_module: str | None
) -> Path:
    activation = prefix / "etc" / "conda" / "activate.d" / "crosspargen_gromacs.sh"
    activation.parent.mkdir(parents=True, exist_ok=True)
    installed_gmx = prefix / "bin" / "gmx"
    if cuda_module:
        wrapper = prefix / "bin" / "CrossParGen-cuda-module-gmx"
        wrapper.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n"
            "if ! type module >/dev/null 2>&1; then\n"
            "  for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash "
            "/shared/opt/lmod/lmod/init/bash; do\n"
            "    if [[ -r \"$init\" ]]; then source \"$init\"; break; fi\n"
            "  done\n"
            "fi\n"
            "type module >/dev/null 2>&1 || exit 127\n"
            f"module load {shlex.quote(cuda_module)} >/dev/null 2>&1\n"
            f"exec {shlex.quote(str(installed_gmx))} \"$@\"\n",
            encoding="utf-8",
        )
        wrapper.chmod(0o755)
        activation.write_text(
            f"export CROSSPARGEN_GMX={shlex.quote(str(wrapper))}\n",
            encoding="utf-8",
        )
    else:
        activation.write_text(
            f"export CROSSPARGEN_GMX={shlex.quote(str(installed_gmx))}\n"
            f"export CUDA_HOME={shlex.quote(str(cuda_root))}\n"
            f"export CUDAToolkit_ROOT={shlex.quote(str(cuda_root))}\n"
            f"export PATH={shlex.quote(str(cuda_root / 'bin'))}:\"$PATH\"\n"
            f"export LD_LIBRARY_PATH={shlex.quote(str(cuda_root / 'lib64'))}:"
            "\"${LD_LIBRARY_PATH:-}\"\n",
            encoding="utf-8",
        )
    return activation


def execute_gromacs_bootstrap(
    *,
    plan: dict[str, Any],
    work_dir: Path,
    jobs: int,
    source_root: Path,
    source_archive: Path | None = None,
) -> dict[str, Any]:
    if plan["status"] != "ready":
        return {**plan, "executed": False, "success": False}
    if plan["strategy"] == "reuse_system_gromacs":
        selected = plan["system_gromacs"]["selected"]
        activation = None
        if selected.get("module"):
            prefix = Path(plan["install_prefix"]) if plan.get("install_prefix") else None
            if prefix:
                activation = _write_module_activation(
                    prefix, selected["module"], source_root.resolve()
                )
        return {
            **plan,
            "executed": True,
            "success": True,
            "activation_script": str(activation) if activation else None,
            "installed_gmx": selected.get("executable"),
        }

    prefix = Path(plan["install_prefix"]).resolve()
    selected_cuda = plan["cuda_toolkit"]["selected"]
    cuda_module = selected_cuda.get("module")
    build_env = dict(os.environ)
    if cuda_module:
        module_env, error = _module_environment(cuda_module)
        if module_env is None:
            raise RuntimeError(f"Could not reload CUDA module {cuda_module}: {error}")
        build_env.update(module_env)
    cuda_root = Path(selected_cuda["root"])
    cuda_layout = _cuda_install_layout(cuda_root)
    if not cuda_layout["include_dir"] or not cuda_layout["library_dir"]:
        return {
            **plan,
            "executed": True,
            "success": False,
            "blocker": "cuda_development_layout_incomplete",
            "cuda_layout": cuda_layout,
        }
    build_env["CUDA_HOME"] = str(cuda_root)
    build_env["CUDAToolkit_ROOT"] = str(cuda_root)
    # GROMACS 2024.5 still uses CMake's legacy FindCUDA module. Unlike modern
    # FindCUDAToolkit, it does not reliably search targets/<arch> on Linux.
    build_env["CUDA_INC_PATH"] = str(cuda_layout["include_dir"])
    build_env["CUDA_LIB_PATH"] = str(cuda_layout["library_dir"])
    build_env["PATH"] = f"{prefix / 'bin'}:{build_env.get('PATH', '')}"
    prerequisites = _check_build_prerequisites(build_env)
    if not prerequisites["qualified"]:
        return {
            **plan,
            "executed": True,
            "success": False,
            "blocker": "gromacs_build_prerequisites_missing",
            "build_prerequisites": prerequisites,
        }

    work_dir = work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    archive = source_archive.resolve() if source_archive else work_dir / f"gromacs-{GROMACS_VERSION}.tar.gz"
    if not archive.is_file():
        _download_source(archive)
    elif _sha256(archive) != GROMACS_SOURCE_SHA256:
        raise RuntimeError("Provided GROMACS 2024.5 source archive SHA256 mismatch")
    source_dir = work_dir / f"gromacs-{GROMACS_VERSION}"
    if not source_dir.is_dir():
        _safe_extract(archive, work_dir)
    build_dir = work_dir / f"gromacs-{GROMACS_VERSION}-build"
    generator = ["-G", "Ninja"] if shutil.which("ninja", path=build_env.get("PATH")) else []
    configure = [
        shutil.which("cmake", path=build_env.get("PATH")) or "cmake",
        "-S",
        str(source_dir),
        "-B",
        str(build_dir),
        *generator,
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DCMAKE_INSTALL_PREFIX={prefix}",
        f"-DCMAKE_PREFIX_PATH={prefix}",
        "-DGMX_GPU=CUDA",
        "-DGMX_MPI=OFF",
        "-DGMX_THREAD_MPI=ON",
        "-DGMX_OPENMP=ON",
        "-DGMX_FFT_LIBRARY=fftw3",
        "-DGMX_BUILD_OWN_FFTW=OFF",
        "-DREGRESSIONTEST_DOWNLOAD=OFF",
        f"-DCUDAToolkit_ROOT={cuda_root}",
        f"-DCUDA_TOOLKIT_ROOT_DIR={cuda_root}",
        f"-DCUDA_TOOLKIT_INCLUDE={cuda_layout['include_dir']}",
        f"-DCMAKE_CUDA_COMPILER={cuda_root / 'bin' / 'nvcc'}",
    ]
    if cuda_layout["cudart_static"]:
        configure.append(
            f"-DCUDA_cudart_static_LIBRARY={cuda_layout['cudart_static']}"
        )
    elif cuda_layout["cudart_shared"]:
        configure.append(f"-DCUDA_CUDART_LIBRARY={cuda_layout['cudart_shared']}")
    configure_result = _run(configure, environment=build_env, timeout=600)
    if configure_result["returncode"] != 0:
        return {
            **plan,
            "executed": True,
            "success": False,
            "blocker": "gromacs_cmake_cuda_compatibility_probe_failed",
            "build_prerequisites": prerequisites,
            "cuda_layout": cuda_layout,
            "configure": configure_result,
        }
    build_result = _run(
        [configure[0], "--build", str(build_dir), "--parallel", str(max(1, jobs))],
        environment=build_env,
        timeout=7200,
    )
    if build_result["returncode"] != 0:
        return {
            **plan,
            "executed": True,
            "success": False,
            "blocker": "gromacs_build_failed",
            "build_prerequisites": prerequisites,
            "cuda_layout": cuda_layout,
            "configure": configure_result,
            "build": build_result,
        }
    install_result = _run(
        [configure[0], "--install", str(build_dir)], environment=build_env, timeout=600
    )
    installed_gmx = prefix / "bin" / "gmx"
    verification = _probe_gromacs_executable(
        str(installed_gmx), origin="built_into_conda_prefix", environment=build_env
    )
    success = bool(install_result["returncode"] == 0 and verification["qualified"])
    activation = (
        _write_cuda_build_activation(prefix, cuda_root, cuda_module) if success else None
    )
    return {
        **plan,
        "executed": True,
        "success": success,
        "blocker": None if success else "installed_gromacs_verification_failed",
        "build_prerequisites": prerequisites,
        "cuda_layout": cuda_layout,
        "source_archive": str(archive),
        "source_sha256": GROMACS_SOURCE_SHA256,
        "configure": configure_result,
        "build": build_result,
        "install": install_result,
        "installed_gmx": str(installed_gmx),
        "activation_script": str(activation) if activation else None,
        "verification": verification,
    }


def run_gromacs_bootstrap(
    *,
    out: Path,
    execute: bool = False,
    gmx: str | None = None,
    gromacs_module: str | None = None,
    cuda_root: str | None = None,
    cuda_module: str | None = None,
    prefix: Path | None = None,
    force_source_build: bool = False,
    work_dir: Path | None = None,
    jobs: int = 1,
    source_root: Path,
    source_archive: Path | None = None,
) -> dict[str, Any]:
    plan = plan_gromacs_bootstrap(
        gmx=gmx,
        gromacs_module=gromacs_module,
        cuda_root=cuda_root,
        cuda_module=cuda_module,
        prefix=prefix,
        force_source_build=force_source_build,
    )
    result = (
        execute_gromacs_bootstrap(
            plan=plan,
            work_dir=work_dir or Path.home() / ".cache" / "CrossParGen" / "gromacs",
            jobs=jobs,
            source_root=source_root,
            source_archive=source_archive,
        )
        if execute
        else {**plan, "executed": False, "success": plan["status"] == "ready"}
    )
    write_json(out, result)
    return result
