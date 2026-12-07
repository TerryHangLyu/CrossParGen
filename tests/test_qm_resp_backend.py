from __future__ import annotations

import json
import os
from pathlib import Path

from crosspargen import qm_resp_backend as backend


def _write_result(path: Path, *, name: str, success: bool) -> None:
    path.mkdir(parents=True, exist_ok=True)
    raw = path / "raw_resp_charges.json"
    raw.write_text(json.dumps({"charges": [0.1, -0.1]}), encoding="utf-8")
    (path / "optimized.xyz").write_text("2\nprobe\nH 0 0 0\nH 0 0 1\n", encoding="utf-8")
    (path / "audit.json").write_text(
        json.dumps(
            {
                "backend": name,
                "success": success,
                "terminated_normally": success,
                "optimization_converged": success,
                "frequency_completed": success,
                "frequency_summary": {"accepted": success},
                "resp_table_present": success,
                "raw_resp_charges": str(raw),
            }
        ),
        encoding="utf-8",
    )


def _inputs(tmp_path: Path):
    model_dir = tmp_path / "cu_state_resp_models"
    model_dir.mkdir()
    xyz = model_dir / "probe_initial.xyz"
    xyz.write_text("2\nprobe\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
    return {
        "package_dir": tmp_path,
        "model_id": "probe",
        "model_spec": {
            "xyz": str(xyz),
            "orca_protocol": {
                "opt_freq": {"basis": "6-31G(d,p)"},
                "resp": {"basis": "6-311++G(d,p)"},
            },
        },
        "constraint": {"target_charge": 0, "model_total_charge": 0},
        "qm_python": "/managed/python",
        "xtb_executable": None,
        "backend": "auto",
        "threads": 8,
        "memory_mb": 32000,
        "gpu_headroom_mb": 512,
        "skip_completed": False,
    }


def test_auto_attempts_gpu_when_memory_estimate_is_advisory(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(
        backend,
        "_gpu_preflight",
        lambda **_kwargs: {
            "success": True,
            "accepted": True,
            "decision": "attempt_gpu_memory_estimate_exceeds_free",
            "memory_estimate_within_free": False,
            "memory_estimate_is_advisory": True,
        },
    )

    def fake_run(command, *, cwd, output):
        assert "--engine" in command
        assert command[command.index("--engine") + 1] == "gpu"
        _write_result(cwd, name="GPU4PySCF", success=True)
        return {"returncode": 0, "elapsed_seconds": 1.0, "command": command, "output": str(output)}

    monkeypatch.setattr(backend, "_run_command", fake_run)
    result = backend.run_pyscf_resp_model(**_inputs(tmp_path))
    assert result["backend"] == "GPU4PySCF"
    assert result["fallback_used"] is False
    assert result["terminated_normally"] is True


def test_gpu_preflight_memory_estimate_is_warning_not_rejection(
    monkeypatch, tmp_path: Path
) -> None:
    def fake_run(command, *, cwd, output):
        audit_path = Path(command[command.index("--audit") + 1])
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        audit_path.write_text(
            json.dumps(
                {
                    "success": True,
                    "basis_functions": 1612,
                    "gpu": {"available": True, "free_bytes": 16 * 1024**3},
                }
            ),
            encoding="utf-8",
        )
        return {"returncode": 0, "elapsed_seconds": 0.1, "command": command}

    monkeypatch.setattr(backend, "_run_command", fake_run)
    xyz = tmp_path / "probe.xyz"
    xyz.write_text("1\nprobe\nH 0 0 0\n", encoding="utf-8")
    audit = backend._gpu_preflight(
        qm_python="/managed/python",
        xyz=xyz,
        charge=0,
        multiplicity=1,
        basis="6-311++G(d,p)",
        threads=8,
        memory_mb=32000,
        out_dir=tmp_path / "gpu",
        gpu_headroom_mb=512,
    )
    assert audit["memory_estimate_within_free"] is False
    assert audit["memory_estimate_is_advisory"] is True
    assert audit["accepted"] is True
    assert audit["decision"] == "attempt_gpu_memory_estimate_exceeds_free"


def test_frequency_can_be_disabled_for_worker_and_audit(monkeypatch, tmp_path: Path) -> None:
    inputs = _inputs(tmp_path)
    inputs["run_frequency"] = False
    monkeypatch.setattr(
        backend,
        "_gpu_preflight",
        lambda **_kwargs: {
            "success": True,
            "accepted": True,
            "decision": "attempt_gpu_memory_estimate_exceeds_free",
        },
    )

    def fake_run(command, *, cwd, output):
        assert command[command.index("--freq") + 1] == "no"
        _write_result(cwd, name="PySCF", success=True)
        audit_path = cwd / "audit.json"
        audit = json.loads(audit_path.read_text(encoding="utf-8"))
        audit.update(
            {
                "frequency_requested": False,
                "frequency_completed": False,
                "frequency_summary": {
                    "accepted": None,
                    "skipped": True,
                    "reason": "disabled_by_cli",
                },
            }
        )
        audit_path.write_text(json.dumps(audit), encoding="utf-8")
        return {
            "returncode": 0,
            "elapsed_seconds": 1.0,
            "command": command,
            "output": str(output),
        }

    monkeypatch.setattr(backend, "_run_command", fake_run)
    result = backend.run_pyscf_resp_model(**inputs)
    assert result["terminated_normally"] is True
    assert result["frequency_requested"] is False
    assert result["frequency_completed"] is False
    assert result["frequency_summary"]["skipped"] is True


def test_runtime_audit_accepts_requested_no_frequency_mode(tmp_path: Path) -> None:
    audit = backend.write_qm_runtime_audit(
        tmp_path,
        backend="pyscf",
        qm_python={"available": True},
        xtb={"available": True},
        runs={
            "probe": {
                "terminated_normally": True,
                "optimization_converged": True,
                "frequency_completed": False,
                "frequency_summary": {"accepted": None, "skipped": True},
                "resp_table_present": True,
            }
        },
        run_frequency=False,
    )
    assert audit["success"] is True
    assert audit["frequency_requested"] is False


def test_no_frequency_resume_starts_from_saved_cpu_optimized_geometry(
    monkeypatch, tmp_path: Path
) -> None:
    inputs = _inputs(tmp_path)
    inputs.update(
        {
            "backend": "pyscf",
            "run_frequency": False,
            "skip_completed": True,
        }
    )
    cpu_dir = tmp_path / "cu_state_qm" / "probe" / "pyscf_cpu"
    cpu_dir.mkdir(parents=True)
    optimized = cpu_dir / "optimized.xyz"
    optimized.write_text("2\noptimized\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
    density = cpu_dir / "optimized_density.npy"
    density.write_bytes(b"checkpoint")

    def fake_run(command, *, cwd, output):
        assert command[command.index("--xyz") + 1] == str(optimized)
        assert "--resp-single-point-only" in command
        assert command[command.index("--freq") + 1] == "no"
        _write_result(cwd, name="PySCF", success=True)
        return {
            "returncode": 0,
            "elapsed_seconds": 1.0,
            "command": command,
            "output": str(output),
        }

    monkeypatch.setattr(backend, "_run_command", fake_run)
    result = backend.run_pyscf_resp_model(**inputs)
    assert result["terminated_normally"] is True


def test_gpu_runtime_failure_uses_geometry_checkpoint_for_cpu(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(
        backend,
        "_gpu_preflight",
        lambda **_kwargs: {"success": True, "accepted": True, "decision": "attempt_gpu"},
    )
    checkpoints: list[Path] = []
    seen_cpu_xyz: list[Path] = []

    def fake_run(command, *, cwd, output):
        engine = command[command.index("--engine") + 1]
        if engine == "gpu":
            cwd.mkdir(parents=True, exist_ok=True)
            checkpoint = cwd / "optimization_checkpoint.xyz"
            checkpoint.write_text("2\ncheckpoint\nH 0 0 0\nH 0 0 0.75\n", encoding="utf-8")
            checkpoints.append(checkpoint)
            (cwd / "audit.json").write_text(
                json.dumps({"backend": "GPU4PySCF", "success": False, "error_type": "OutOfMemoryError"}),
                encoding="utf-8",
            )
            return {"returncode": 1, "elapsed_seconds": 2.0, "command": command, "output": str(output)}
        seen_cpu_xyz.append(Path(command[command.index("--xyz") + 1]))
        _write_result(cwd, name="PySCF", success=True)
        return {"returncode": 0, "elapsed_seconds": 3.0, "command": command, "output": str(output)}

    monkeypatch.setattr(backend, "_run_command", fake_run)
    result = backend.run_pyscf_resp_model(**_inputs(tmp_path))
    assert len(checkpoints) == 2
    assert seen_cpu_xyz == [checkpoints[-1]]
    assert result["backend"] == "PySCF"
    assert result["fallback_used"] is True
    assert result["fallback_reason"] == "gpu_density_fitting_runtime_OutOfMemoryError"
    assert result["fallback_history"] == [
        "gpu_density_fitting_runtime_OutOfMemoryError",
        "gpu_ao_direct_runtime_OutOfMemoryError",
    ]


def test_xtb_receives_charge_and_uhf(monkeypatch, tmp_path: Path) -> None:
    captured = {}

    def fake_run(command, *, cwd, output):
        captured["command"] = command
        cwd.mkdir(parents=True, exist_ok=True)
        (cwd / "xtbopt.xyz").write_text("1\nprobe\nH 0 0 0\n", encoding="utf-8")
        return {"returncode": 0, "elapsed_seconds": 0.1, "command": command, "output": str(output)}

    monkeypatch.setattr(backend, "_run_command", fake_run)
    xyz = tmp_path / "in.xyz"
    xyz.write_text("1\nprobe\nH 0 0 0\n", encoding="utf-8")
    audit = backend._run_xtb_preoptimization(
        executable="/managed/xtb",
        initial_xyz=xyz,
        out_dir=tmp_path / "xtb",
        charge=2,
        multiplicity=1,
        threads=8,
    )
    assert audit["success"] is True
    assert captured["command"][captured["command"].index("--chrg") + 1] == "2"
    assert captured["command"][captured["command"].index("--uhf") + 1] == "0"


def test_load_pyscf_raw_resp_preserves_atom_order(tmp_path: Path) -> None:
    raw = tmp_path / "raw.json"
    raw.write_text(json.dumps({"charges": [0.25, -0.25]}), encoding="utf-8")
    assert backend.load_pyscf_raw_resp(
        {"raw_resp_charges": str(raw)}, ["A", "B"]
    ) == {"A": 0.25, "B": -0.25}


def test_qm_sidecar_resolution_uses_runtime_python_prefix(
    monkeypatch, tmp_path: Path
) -> None:
    runtime_prefix = tmp_path / "envs" / "crosspargen-gpu"
    sidecar_python = tmp_path / "envs" / "crosspargen-qm" / "bin" / "python"
    sidecar_python.parent.mkdir(parents=True)
    sidecar_python.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    sidecar_python.chmod(0o755)
    runtime_python = runtime_prefix / "bin" / "python"
    runtime_python.parent.mkdir(parents=True)
    runtime_python.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    runtime_python.chmod(0o755)

    monkeypatch.setattr(backend.sys, "prefix", str(runtime_prefix))
    monkeypatch.setattr(backend.sys, "executable", str(runtime_python))
    resolved = backend.resolve_qm_python(
        environment={"CONDA_PREFIX": str(tmp_path / "unrelated-base")}
    )

    assert resolved["executable"] == os.path.realpath(sidecar_python)
    assert resolved["origin"] == "conda_sidecar_environment"


def test_qm_wrapper_is_preferred_over_direct_sidecar(monkeypatch, tmp_path: Path) -> None:
    runtime_prefix = tmp_path / "envs" / "crosspargen-gpu"
    wrapper = runtime_prefix / "bin" / "crosspargen-qm-python"
    wrapper.parent.mkdir(parents=True)
    wrapper.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    wrapper.chmod(0o755)
    sidecar_python = tmp_path / "envs" / "crosspargen-qm" / "bin" / "python"
    sidecar_python.parent.mkdir(parents=True)
    sidecar_python.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    sidecar_python.chmod(0o755)

    monkeypatch.setattr(backend.sys, "prefix", str(runtime_prefix))
    resolved = backend.resolve_qm_python(environment={})

    assert resolved["executable"] == os.path.realpath(wrapper)
    assert resolved["origin"] == "managed_qm_wrapper"
