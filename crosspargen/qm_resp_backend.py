from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Mapping

from .audit import utc_timestamp, write_json


GPU4PYSCF_PEAK_REFERENCE_BYTES = int(14.61 * 1024**3)
GPU4PYSCF_PEAK_REFERENCE_AO = 910


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def resolve_qm_python(
    requested: str | None = None,
    *,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    env = os.environ if environment is None else environment
    attempts: list[dict[str, str]] = []
    candidates: list[tuple[str, str]] = []
    if requested:
        candidates.append((requested, "explicit_cli"))
    elif env.get("CROSSPARGEN_QM_PYTHON"):
        candidates.append((str(env["CROSSPARGEN_QM_PYTHON"]), "environment:CROSSPARGEN_QM_PYTHON"))
    else:
        if env.get("CROSSPARGEN_QM_PREFIX"):
            candidates.append(
                (str(Path(env["CROSSPARGEN_QM_PREFIX"]) / "bin" / "python"), "environment:CROSSPARGEN_QM_PREFIX")
            )
        prefixes = [Path(sys.prefix).resolve()]
        if env.get("CONDA_PREFIX"):
            environment_prefix = Path(str(env["CONDA_PREFIX"])).resolve()
            if environment_prefix not in prefixes:
                prefixes.append(environment_prefix)
        for prefix in prefixes:
            for wrapper in ("crosspargen-qm-python", "xpoly-qm-python"):
                candidates.append(
                    (str(prefix / "bin" / wrapper), "managed_qm_wrapper")
                )
            for name in (
                "crosspargen-qm",
                "crosspargen-qm-gpu4pyscf",
                "xpoly-qm",
                "xpoly-qm-gpu4pyscf",
            ):
                candidates.append(
                    (str(prefix.parent / name / "bin" / "python"), "conda_sidecar_environment")
                )
        candidates.append((sys.executable, "active_python"))

    executable = None
    origin = None
    for command, candidate_origin in candidates:
        path = Path(command).expanduser()
        resolved = (
            str(path.resolve())
            if path.is_file() and os.access(path, os.X_OK)
            else shutil.which(command)
        )
        attempts.append(
            {"requested": command, "origin": candidate_origin, "resolved": resolved or ""}
        )
        if resolved:
            executable = str(Path(resolved).resolve())
            origin = candidate_origin
            break
    return {
        "available": executable is not None,
        "executable": executable,
        "origin": origin,
        "attempts": attempts,
    }


def resolve_xtb(
    requested: str | None,
    qm_python: str,
    *,
    environment: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    env = os.environ if environment is None else environment
    if requested and requested.lower() in {"none", "off", "disabled"}:
        return {
            "available": False,
            "executable": None,
            "origin": "explicitly_disabled",
            "attempts": [],
        }
    candidates: list[tuple[str, str]] = []
    if requested:
        candidates.append((requested, "explicit_cli"))
    elif env.get("CROSSPARGEN_XTB"):
        candidates.append((str(env["CROSSPARGEN_XTB"]), "environment:CROSSPARGEN_XTB"))
    if env.get("CROSSPARGEN_QM_PREFIX"):
        candidates.append(
            (str(Path(env["CROSSPARGEN_QM_PREFIX"]) / "bin" / "xtb"), "environment:CROSSPARGEN_QM_PREFIX")
        )
    prefixes = [Path(sys.prefix).resolve()]
    if env.get("CONDA_PREFIX"):
        environment_prefix = Path(str(env["CONDA_PREFIX"])).resolve()
        if environment_prefix not in prefixes:
            prefixes.append(environment_prefix)
    for prefix in prefixes:
        for name in (
            "crosspargen-qm",
            "crosspargen-qm-gpu4pyscf",
            "crosspargen-qm-xtb",
            "xpoly-qm",
            "xpoly-qm-gpu4pyscf",
            "xpoly-qm-xtb",
        ):
            candidates.append(
                (str(prefix.parent / name / "bin" / "xtb"), "qm_sidecar_environment")
            )
    candidates.append((str(Path(qm_python).parent / "xtb"), "qm_sidecar_environment"))
    candidates.append(("xtb", "PATH"))
    attempts = []
    for command, origin in candidates:
        path = Path(command).expanduser()
        resolved = (
            str(path.resolve())
            if path.is_file() and os.access(path, os.X_OK)
            else shutil.which(command)
        )
        attempts.append({"requested": command, "origin": origin, "resolved": resolved or ""})
        if resolved:
            return {"available": True, "executable": str(Path(resolved).resolve()), "origin": origin, "attempts": attempts}
    return {"available": False, "executable": None, "origin": None, "attempts": attempts}


def _run_command(command: list[str], *, cwd: Path, output: Path) -> dict[str, Any]:
    start = time.monotonic()
    with output.open("w", encoding="utf-8") as handle:
        process = subprocess.run(
            command,
            cwd=cwd,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    return {
        "command": command,
        "cwd": str(cwd),
        "output": str(output),
        "returncode": process.returncode,
        "elapsed_seconds": time.monotonic() - start,
    }


def _run_xtb_preoptimization(
    *,
    executable: str,
    initial_xyz: Path,
    out_dir: Path,
    charge: int,
    multiplicity: int,
    threads: int,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    destination = out_dir / "initial.xyz"
    shutil.copy2(initial_xyz, destination)
    command = [
        executable,
        destination.name,
        "--gfn",
        "2",
        "--chrg",
        str(charge),
        "--uhf",
        str(multiplicity - 1),
        "--opt",
        "tight",
    ]
    env_threads = str(max(1, threads))
    old_omp = os.environ.get("OMP_NUM_THREADS")
    os.environ["OMP_NUM_THREADS"] = env_threads
    try:
        execution = _run_command(command, cwd=out_dir, output=out_dir / "xtb.out")
    finally:
        if old_omp is None:
            os.environ.pop("OMP_NUM_THREADS", None)
        else:
            os.environ["OMP_NUM_THREADS"] = old_omp
    optimized = out_dir / "xtbopt.xyz"
    success = execution["returncode"] == 0 and optimized.exists()
    audit = {
        "backend": "GFN2-xTB",
        "charge": charge,
        "multiplicity": multiplicity,
        "input_xyz": str(initial_xyz),
        "optimized_xyz": str(optimized),
        "success": success,
        **execution,
    }
    write_json(out_dir / "audit.json", audit)
    return audit


def _worker_path() -> Path:
    return Path(__file__).with_name("pyscf_resp_worker.py").resolve()


def _model_charge(constraint: dict[str, Any]) -> int:
    value = float(constraint.get("model_total_charge", constraint["target_charge"]))
    rounded = int(round(value))
    if abs(value - rounded) > 1.0e-8:
        raise ValueError(f"PySCF requires an integer molecular charge, received {value}")
    return rounded


def _gpu_preflight(
    *,
    qm_python: str,
    xyz: Path,
    charge: int,
    multiplicity: int,
    basis: str,
    threads: int,
    memory_mb: int,
    out_dir: Path,
    gpu_headroom_mb: int,
) -> dict[str, Any]:
    audit_path = out_dir / "gpu_preflight.json"
    command = [
        qm_python,
        str(_worker_path()),
        "--preflight",
        "--audit",
        str(audit_path),
        "--xyz",
        str(xyz),
        "--charge",
        str(charge),
        "--multiplicity",
        str(multiplicity),
        "--basis",
        basis,
        "--threads",
        str(threads),
        "--memory-mb",
        str(memory_mb),
    ]
    execution = _run_command(command, cwd=out_dir, output=out_dir / "gpu_preflight.out")
    audit = _read_json(audit_path) if audit_path.exists() else {"success": False}
    audit["execution"] = execution
    if audit.get("success"):
        ao = int(audit["basis_functions"])
        estimated_peak = max(
            int(1.5 * 1024**3),
            int(GPU4PYSCF_PEAK_REFERENCE_BYTES * (ao / GPU4PYSCF_PEAK_REFERENCE_AO) ** 2),
        )
        required = estimated_peak + gpu_headroom_mb * 1024**2
        free = int(audit["gpu"]["free_bytes"])
        memory_estimate_within_free = free >= required
        audit.update(
            {
                "estimated_peak_bytes": estimated_peak,
                "headroom_bytes": gpu_headroom_mb * 1024**2,
                "required_free_bytes": required,
                "memory_estimate_within_free": memory_estimate_within_free,
                "memory_estimate_is_advisory": True,
                "accepted": True,
                "decision": (
                    "attempt_gpu"
                    if memory_estimate_within_free
                    else "attempt_gpu_memory_estimate_exceeds_free"
                ),
                "warning": (
                    None
                    if memory_estimate_within_free
                    else "Estimated GPU memory exceeds currently free memory; "
                    "auto mode will select the lower-memory GPU AO-direct route."
                ),
            }
        )
    else:
        audit.update({"accepted": False, "decision": "fallback_cpu_gpu_probe_failed"})
    write_json(audit_path, audit)
    return audit


def _worker_command(
    *,
    qm_python: str,
    engine: str,
    xyz: Path,
    out_dir: Path,
    charge: int,
    multiplicity: int,
    opt_basis: str,
    resp_basis: str,
    threads: int,
    memory_mb: int,
    run_frequency: bool,
    integral_algorithm: str = "density-fitting",
    density_checkpoint: Path | None = None,
    resp_single_point_only: bool = False,
) -> list[str]:
    command = [
        qm_python,
        str(_worker_path()),
        "--xyz",
        str(xyz),
        "--out-dir",
        str(out_dir),
        "--engine",
        engine,
        "--integral-algorithm",
        integral_algorithm,
        "--charge",
        str(charge),
        "--multiplicity",
        str(multiplicity),
        "--opt-basis",
        opt_basis,
        "--resp-basis",
        resp_basis,
        "--threads",
        str(threads),
        "--memory-mb",
        str(memory_mb),
        "--freq",
        "yes" if run_frequency else "no",
    ]
    if density_checkpoint is not None and density_checkpoint.exists():
        command.extend(["--density-checkpoint", str(density_checkpoint)])
    if resp_single_point_only:
        command.append("--resp-single-point-only")
    return command


def _completed_attempt(
    path: Path, *, run_frequency: bool, integral_algorithm: str
) -> dict[str, Any] | None:
    audit_path = path / "audit.json"
    if not audit_path.exists():
        return None
    audit = _read_json(audit_path)
    recorded_algorithm = str(
        audit.get(
            "integral_algorithm",
            "density_fitting" if audit.get("density_fitting", True) else "ao_direct",
        )
    ).replace("-", "_")
    if recorded_algorithm != integral_algorithm.replace("-", "_"):
        return None
    raw = Path(str(audit.get("raw_resp_charges", "")))
    optimized = path / "optimized.xyz"
    frequency_compatible = (
        not run_frequency
        or (
            audit.get("frequency_completed")
            and audit.get("frequency_summary", {}).get("accepted") is True
        )
    )
    if (
        audit.get("success")
        and frequency_compatible
        and raw.is_file()
        and optimized.is_file()
    ):
        return audit
    return None


def _normalized_run(model_id: str, audit: dict[str, Any], attempts: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "model_id": model_id,
        "protocol_version": "xpoly_resp_gas_b3lyp_pyscf_v1",
        "backend": audit.get("backend"),
        "integral_algorithm": audit.get(
            "integral_algorithm",
            "density_fitting" if audit.get("density_fitting", True) else "ao_direct",
        ),
        "density_fitting": bool(audit.get("density_fitting", True)),
        "output": audit.get("raw_resp_charges"),
        "raw_resp_charges": audit.get("raw_resp_charges"),
        "exists": True,
        "terminated_normally": bool(audit.get("terminated_normally")),
        "optimization_converged": bool(audit.get("optimization_converged")),
        "frequency_requested": bool(audit.get("frequency_requested", True)),
        "frequency_completed": bool(audit.get("frequency_completed")),
        "frequency_summary": audit.get("frequency_summary", {}),
        "resp_table_present": bool(audit.get("resp_table_present")),
        "optimized_geometry": str(Path(audit["raw_resp_charges"]).parent / "optimized.xyz"),
        "optimized_geometry_exists": (Path(audit["raw_resp_charges"]).parent / "optimized.xyz").exists(),
        "elapsed_seconds": sum(float(row.get("elapsed_seconds", 0.0)) for row in attempts),
        "attempts": attempts,
    }


def run_pyscf_resp_model(
    *,
    package_dir: Path,
    model_id: str,
    model_spec: dict[str, Any],
    constraint: dict[str, Any],
    qm_python: str,
    xtb_executable: str | None,
    backend: str,
    threads: int,
    memory_mb: int,
    gpu_headroom_mb: int,
    skip_completed: bool,
    run_frequency: bool = True,
) -> dict[str, Any]:
    protocol = model_spec["orca_protocol"]
    initial_xyz = Path(model_spec["xyz"])
    charge = _model_charge(constraint)
    multiplicity = int(model_spec.get("multiplicity", 1))
    opt_basis = str(protocol["opt_freq"]["basis"])
    resp_basis = str(protocol["resp"]["basis"])
    root = package_dir / "cu_state_qm" / model_id
    root.mkdir(parents=True, exist_ok=True)
    attempts: list[dict[str, Any]] = []

    completed_candidates = {
        "auto": (
            ("gpu4pyscf", "density-fitting"),
            ("gpu4pyscf_ao_direct", "ao-direct"),
            ("pyscf_cpu", "density-fitting"),
        ),
        "gpu4pyscf": (("gpu4pyscf", "density-fitting"),),
        "gpu4pyscf-aodirect": (("gpu4pyscf_ao_direct", "ao-direct"),),
        "pyscf": (("pyscf_cpu", "density-fitting"),),
    }[backend]
    for attempt_name, integral_algorithm in completed_candidates:
        completed = (
            _completed_attempt(
                root / attempt_name,
                run_frequency=run_frequency,
                integral_algorithm=integral_algorithm,
            )
            if skip_completed
            else None
        )
        if completed:
            attempts.append({"backend": completed["backend"], "status": "reused_completed", "elapsed_seconds": 0.0})
            result = _normalized_run(model_id, completed, attempts)
            write_json(root / "model_execution_audit.json", result)
            return result

    geometry = initial_xyz
    xtb_audit: dict[str, Any]
    xtb_dir = root / "xtb_preopt"
    existing_xtb = _read_json(xtb_dir / "audit.json") if (xtb_dir / "audit.json").exists() else None
    if skip_completed and existing_xtb and existing_xtb.get("success") and Path(existing_xtb["optimized_xyz"]).exists():
        xtb_audit = existing_xtb
    elif xtb_executable:
        xtb_audit = _run_xtb_preoptimization(
            executable=xtb_executable,
            initial_xyz=initial_xyz,
            out_dir=xtb_dir,
            charge=charge,
            multiplicity=multiplicity,
            threads=threads,
        )
    else:
        xtb_audit = {"success": False, "reason": "xtb_unavailable", "input_xyz": str(initial_xyz)}
        write_json(xtb_dir / "audit.json", xtb_audit)
    if xtb_audit.get("success"):
        geometry = Path(xtb_audit["optimized_xyz"])

    gpu_requested = backend in {"auto", "gpu4pyscf", "gpu4pyscf-aodirect"}
    fallback_reason: str | None = None
    fallback_history: list[str] = []
    failed_gpu_attempts = 0
    if gpu_requested:
        preflight_dir = root / "gpu_preflight"
        preflight_dir.mkdir(parents=True, exist_ok=True)
        preflight = _gpu_preflight(
            qm_python=qm_python,
            xyz=geometry,
            charge=charge,
            multiplicity=multiplicity,
            basis=resp_basis,
            threads=threads,
            memory_mb=memory_mb,
            out_dir=preflight_dir,
            gpu_headroom_mb=gpu_headroom_mb,
        )
        attempts.append({"backend": "GPU4PySCF", "stage": "preflight", **preflight})
        if preflight.get("accepted"):
            if backend == "gpu4pyscf":
                gpu_modes = (("density-fitting", "gpu4pyscf"),)
            elif backend == "gpu4pyscf-aodirect":
                gpu_modes = (("ao-direct", "gpu4pyscf_ao_direct"),)
            elif preflight.get("memory_estimate_within_free") is False:
                gpu_modes = (("ao-direct", "gpu4pyscf_ao_direct"),)
                attempts.append(
                    {
                        "backend": "GPU4PySCF",
                        "gpu_execution_mode": "density_fitting",
                        "stage": "selection",
                        "status": "skipped_df_estimate_exceeds_free_vram",
                        "elapsed_seconds": 0.0,
                    }
                )
            else:
                gpu_modes = (
                    ("density-fitting", "gpu4pyscf"),
                    ("ao-direct", "gpu4pyscf_ao_direct"),
                )

            for integral_algorithm, directory_name in gpu_modes:
                gpu_dir = root / directory_name
                prior_gpu_audit = (
                    _read_json(gpu_dir / "audit.json")
                    if skip_completed and (gpu_dir / "audit.json").exists()
                    else None
                )
                gpu_density_checkpoint = None
                gpu_resp_single_point_only = False
                if skip_completed:
                    for candidate in (
                        gpu_dir / "optimized.xyz",
                        gpu_dir / "optimization_checkpoint.xyz",
                    ):
                        if candidate.exists():
                            geometry = candidate
                            gpu_resp_single_point_only = (
                                candidate.name == "optimized.xyz" and not run_frequency
                            )
                            for density_name in (
                                "optimized_density.npy",
                                "optimization_density.npy",
                            ):
                                density_candidate = gpu_dir / density_name
                                if density_candidate.exists():
                                    gpu_density_checkpoint = density_candidate
                                    break
                            break
                mode_name = integral_algorithm.replace("-", "_")
                if (
                    backend == "auto"
                    and prior_gpu_audit
                    and not prior_gpu_audit.get("success")
                ):
                    reason = f"prior_gpu_{mode_name}_attempt_failed"
                    fallback_reason = fallback_reason or reason
                    fallback_history.append(reason)
                    failed_gpu_attempts += 1
                    attempts.append(
                        {
                            "backend": "GPU4PySCF",
                            "gpu_execution_mode": mode_name,
                            "stage": "prior_failed_attempt",
                            "status": "not_repeated_in_auto_mode",
                            "result": prior_gpu_audit,
                            "elapsed_seconds": 0.0,
                        }
                    )
                    continue

                gpu_dir.mkdir(parents=True, exist_ok=True)
                command = _worker_command(
                    qm_python=qm_python,
                    engine="gpu",
                    integral_algorithm=integral_algorithm,
                    xyz=geometry,
                    out_dir=gpu_dir,
                    charge=charge,
                    multiplicity=multiplicity,
                    opt_basis=opt_basis,
                    resp_basis=resp_basis,
                    threads=threads,
                    memory_mb=memory_mb,
                    run_frequency=run_frequency,
                    density_checkpoint=gpu_density_checkpoint,
                    resp_single_point_only=gpu_resp_single_point_only,
                )
                execution = _run_command(
                    command, cwd=gpu_dir, output=gpu_dir / "worker.out"
                )
                gpu_audit = (
                    _read_json(gpu_dir / "audit.json")
                    if (gpu_dir / "audit.json").exists()
                    else {"success": False}
                )
                attempts.append(
                    {
                        "backend": "GPU4PySCF",
                        "gpu_execution_mode": mode_name,
                        "stage": "calculation",
                        **execution,
                        "result": gpu_audit,
                    }
                )
                if gpu_audit.get("success"):
                    result = _normalized_run(model_id, gpu_audit, attempts)
                    result["xtb_preoptimization"] = xtb_audit
                    result["gpu_execution_mode"] = mode_name
                    result["fallback_used"] = failed_gpu_attempts > 0
                    result["fallback_reason"] = fallback_reason
                    result["fallback_history"] = fallback_history
                    write_json(root / "model_execution_audit.json", result)
                    return result
                reason = (
                    f"gpu_{mode_name}_runtime_"
                    f"{gpu_audit.get('error_type', 'failure')}"
                )
                fallback_reason = fallback_reason or reason
                fallback_history.append(reason)
                failed_gpu_attempts += 1
                for candidate in (
                    gpu_dir / "optimized.xyz",
                    gpu_dir / "optimization_checkpoint.xyz",
                ):
                    if candidate.exists():
                        geometry = candidate
                        break
        else:
            fallback_reason = str(preflight.get("decision", "gpu_preflight_rejected"))
            fallback_history.append(fallback_reason)
        if backend in {"gpu4pyscf", "gpu4pyscf-aodirect"}:
            failure = {
                "model_id": model_id,
                "backend": "GPU4PySCF",
                "terminated_normally": False,
                "optimization_converged": False,
                "frequency_requested": run_frequency,
                "frequency_completed": False,
                "frequency_summary": {
                    "accepted": False if run_frequency else None,
                    "skipped": not run_frequency,
                },
                "resp_table_present": False,
                "attempts": attempts,
                "xtb_preoptimization": xtb_audit,
                "fallback_used": False,
                "fallback_reason": fallback_reason,
                "fallback_history": fallback_history,
            }
            write_json(root / "model_execution_audit.json", failure)
            return failure

    cpu_dir = root / "pyscf_cpu"
    cpu_dir.mkdir(parents=True, exist_ok=True)
    cpu_density_checkpoint = None
    cpu_resp_single_point_only = False
    if skip_completed:
        # Resume a model killed after optimization but before Hessian/ESP.
        for candidate in (
            cpu_dir / "optimized.xyz",
            cpu_dir / "optimization_checkpoint.xyz",
        ):
            if candidate.exists():
                geometry = candidate
                cpu_resp_single_point_only = (
                    candidate.name == "optimized.xyz" and not run_frequency
                )
                if (cpu_dir / "optimized_density.npy").exists():
                    cpu_density_checkpoint = cpu_dir / "optimized_density.npy"
                elif (cpu_dir / "optimization_density.npy").exists():
                    cpu_density_checkpoint = cpu_dir / "optimization_density.npy"
                break
    command = _worker_command(
        qm_python=qm_python,
        engine="cpu",
        xyz=geometry,
        out_dir=cpu_dir,
        charge=charge,
        multiplicity=multiplicity,
        opt_basis=opt_basis,
        resp_basis=resp_basis,
        threads=threads,
        memory_mb=memory_mb,
        run_frequency=run_frequency,
        integral_algorithm="density-fitting",
        density_checkpoint=cpu_density_checkpoint,
        resp_single_point_only=cpu_resp_single_point_only,
    )
    execution = _run_command(command, cwd=cpu_dir, output=cpu_dir / "worker.out")
    cpu_audit = _read_json(cpu_dir / "audit.json") if (cpu_dir / "audit.json").exists() else {"success": False}
    attempts.append({"backend": "PySCF", "stage": "calculation", **execution, "result": cpu_audit})
    if cpu_audit.get("success"):
        result = _normalized_run(model_id, cpu_audit, attempts)
    else:
        result = {
            "model_id": model_id,
            "backend": "PySCF",
            "terminated_normally": False,
            "optimization_converged": bool(cpu_audit.get("optimization_converged")),
            "frequency_requested": run_frequency,
            "frequency_completed": bool(cpu_audit.get("frequency_completed")),
            "frequency_summary": cpu_audit.get("frequency_summary", {"accepted": False}),
            "resp_table_present": False,
            "attempts": attempts,
        }
    result["xtb_preoptimization"] = xtb_audit
    result["fallback_used"] = gpu_requested
    result["fallback_reason"] = fallback_reason if gpu_requested else None
    result["fallback_history"] = fallback_history if gpu_requested else []
    write_json(root / "model_execution_audit.json", result)
    return result


def load_pyscf_raw_resp(run: dict[str, Any], atom_ids: list[str]) -> dict[str, float]:
    document = _read_json(Path(run["raw_resp_charges"]))
    charges = document["charges"]
    if len(charges) != len(atom_ids):
        raise ValueError(
            f"RESP charge count {len(charges)} does not match atom count {len(atom_ids)}"
        )
    return dict(zip(atom_ids, (float(value) for value in charges)))


def write_qm_runtime_audit(
    package_dir: Path,
    *,
    backend: str,
    qm_python: dict[str, Any],
    xtb: dict[str, Any],
    runs: dict[str, dict[str, Any]],
    run_frequency: bool = True,
) -> dict[str, Any]:
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_qm_backend_execution",
        "requested_backend": backend,
        "frequency_requested": run_frequency,
        "qm_python": qm_python,
        "xtb": xtb,
        "model_count": len(runs),
        "gpu_success_count": sum(row.get("backend") == "GPU4PySCF" and row.get("terminated_normally") for row in runs.values()),
        "gpu_density_fitting_success_count": sum(
            row.get("backend") == "GPU4PySCF"
            and row.get("integral_algorithm", "density_fitting")
            == "density_fitting"
            and row.get("terminated_normally")
            for row in runs.values()
        ),
        "gpu_ao_direct_success_count": sum(
            row.get("backend") == "GPU4PySCF"
            and row.get("integral_algorithm") == "ao_direct"
            and row.get("terminated_normally")
            for row in runs.values()
        ),
        "cpu_fallback_success_count": sum(row.get("backend") == "PySCF" and row.get("terminated_normally") for row in runs.values()),
        "fallback_count": sum(bool(row.get("fallback_used")) for row in runs.values()),
        "models": list(runs.values()),
        "success": bool(runs) and all(
            row.get("terminated_normally")
            and row.get("optimization_converged")
            and (
                not run_frequency
                or (
                    row.get("frequency_completed")
                    and row.get("frequency_summary", {}).get("accepted")
                )
            )
            and row.get("resp_table_present")
            for row in runs.values()
        ),
    }
    write_json(package_dir / "cu_state_qm_execution_audit.json", audit)
    return audit
