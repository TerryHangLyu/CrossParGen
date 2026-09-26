from __future__ import annotations

import os
import subprocess
from pathlib import Path

from crosspargen.cli import build_parser
from crosspargen.dry2d_integrated import DEFAULT_RUN_ROOT, MAINLINE_ROOT
from crosspargen.external_tools import resolve_executable, resolve_md_runtime


def _executable(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    path.chmod(0o755)
    return path


def test_active_conda_environment_precedes_path(tmp_path: Path, monkeypatch) -> None:
    active = tmp_path / "active"
    host = tmp_path / "host"
    active_gmx = _executable(active / "bin" / "gmx")
    _executable(host / "gmx")
    monkeypatch.setenv("PATH", str(host))

    result = resolve_executable(
        "gmx",
        environment={"CONDA_PREFIX": str(active), "PATH": str(host)},
    )

    assert result["executable"] == str(active_gmx.resolve())
    assert result["origin"] == "active_conda_environment"
    assert result["within_active_environment"] is True


def test_explicit_override_precedes_active_environment(tmp_path: Path) -> None:
    active = tmp_path / "active"
    explicit = _executable(tmp_path / "explicit" / "gmx")
    _executable(active / "bin" / "gmx")

    result = resolve_executable(
        "gmx",
        str(explicit),
        environment={"CONDA_PREFIX": str(active)},
    )

    assert result["executable"] == str(explicit.resolve())
    assert result["origin"] == "explicit_cli"
    assert result["within_active_environment"] is False


def test_lammps_and_mpiexec_cohesion_is_audited(tmp_path: Path) -> None:
    active = tmp_path / "active"
    _executable(active / "bin" / "lmp")
    _executable(active / "bin" / "mpiexec")
    _executable(active / "bin" / "gmx")

    result = resolve_md_runtime(environment={"CONDA_PREFIX": str(active)})

    assert result["lammps_mpiexec_same_prefix"] is True
    assert all(
        item["within_active_environment"] for item in result["tools"].values()
    )


def test_sibling_lammps_sidecar_precedes_host_path(tmp_path: Path, monkeypatch) -> None:
    active = tmp_path / "envs" / "crosspargen-gpu"
    sidecar = tmp_path / "envs" / "crosspargen-lammps"
    host = tmp_path / "host"
    active.mkdir(parents=True)
    lmp = _executable(sidecar / "bin" / "lmp")
    mpiexec = _executable(sidecar / "bin" / "mpiexec")
    _executable(host / "lmp")
    _executable(host / "mpiexec")
    monkeypatch.setenv("PATH", str(host))

    result = resolve_md_runtime(
        environment={"CONDA_PREFIX": str(active), "PATH": str(host)}
    )

    assert result["tools"]["lammps"]["executable"] == str(lmp.resolve())
    assert result["tools"]["mpiexec"]["executable"] == str(mpiexec.resolve())
    assert result["tools"]["lammps"]["origin"] == "conda_sidecar_environment"
    assert result["lammps_mpiexec_same_prefix"] is True


def test_dry2d_cli_uses_automatic_runtime_resolution() -> None:
    args = build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            "package",
            "--run-dir",
            "run",
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
        ]
    )

    assert args.gmx_command is None
    assert args.lammps_command is None
    assert args.lammps_cpu_command is None
    assert args.mpiexec_command is None
    assert args.lammps_acceleration == "auto"
    assert args.lammps_gpu_id == 0
    assert args.lammps_cpu_ranks is None
    assert args.lammps_gpu_ranks is None
    assert args.lammps_kokkos_threads is None
    assert args.lammps_gpu_architecture is None
    assert args.candidate_count == 5


def test_dry2d_cli_separates_cpu_and_gpu_lammps_resources() -> None:
    args = build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir", "package",
            "--run-dir", "run",
            "--chains", "10",
            "--cus-per-chain", "150",
            "--crosslinks", "120",
            "--lammps-cpu-command", "/opt/cpu/bin/lmp",
            "--lammps-cpu-ranks", "12",
            "--lammps-gpu-ranks", "1",
            "--lammps-kokkos-threads", "12",
            "--lammps-gpu-architecture", "sm_89",
        ]
    )

    assert args.lammps_cpu_command == "/opt/cpu/bin/lmp"
    assert args.lammps_cpu_ranks == 12
    assert args.lammps_gpu_ranks == 1
    assert args.lammps_kokkos_threads == 12
    assert args.lammps_gpu_architecture == "sm_89"


def test_gpu_environment_declares_pinned_native_tools() -> None:
    path = Path(__file__).resolve().parents[1] / "environment-gpu-nvidia.yml"
    text = path.read_text(encoding="utf-8")
    sidecar = (path.parent / "environment-lammps.yml").read_text(encoding="utf-8")

    assert '"gromacs=2024.5=nompi_cuda_*"' in text
    assert "cudatoolkit=11.8" in text
    assert "rdkit=2025.03.6" in text
    assert "nodefaults" in text
    assert "intermol=0.1.2" in text
    assert '"lammps=2025.07.22=cuda129_py311*_mpi_openmpi_*"' in sidecar
    assert "cuda-version=12.9" in sidecar
    assert "cuda-cudart=12.9" in sidecar
    assert "nodefaults" in sidecar
    assert "openmpi=5" in sidecar

    latest = (path.parent / "environment-gpu-nvidia-latest.yml").read_text(
        encoding="utf-8"
    )
    assert "name: crosspargen-gpu-latest" in latest
    assert '"gromacs=2026.3=nompi_cuda_*"' in latest

    cpu_sidecar = (path.parent / "environment-lammps-cpu.yml").read_text(
        encoding="utf-8"
    )
    assert '"lammps=2025.07.22=cpu_py311*_mpi_openmpi_*"' in cpu_sidecar

    system_profile = (path.parent / "environment-system-gromacs.yml").read_text(
        encoding="utf-8"
    )
    assert "name: crosspargen-system-gromacs" in system_profile
    assert "foyer=1.1.0" in system_profile
    assert "rdkit=2025.03.6" in system_profile
    assert "intermol=0.1.2" in system_profile
    assert "gromacs=" not in system_profile
    assert "cudatoolkit" not in system_profile
    assert "cuda-toolkit" not in system_profile

    module_wrapper = (path.parent / "scripts/crosspargen_module_gmx.sh").read_text(
        encoding="utf-8"
    )
    assert "CROSSPARGEN_GROMACS_MODULE" in module_wrapper
    assert 'exec "$gmx_bin" "$@"' in module_wrapper


def test_host_gpu_installer_manages_lammps_sidecar_by_default() -> None:
    root = Path(__file__).resolve().parents[1]
    installer = (root / "scripts" / "install_crosspargen_host_gpu.sh").read_text(
        encoding="utf-8"
    )

    assert 'lammps_environment_name="crosspargen-lammps"' in installer
    assert 'CROSSPARGEN_LAMMPS_ENV_FILE' in installer
    assert 'CROSSPARGEN_SKIP_LAMMPS' in installer
    assert "create_or_update_environment" in installer
    assert '"$lammps_environment_name"' in installer
    assert '--profile auto-dry2d' in installer
    assert '--require-managed-env-tools' in installer


def test_host_gpu_installer_accepts_a_bootstrap_verified_system_gromacs() -> None:
    root = Path(__file__).resolve().parents[1]
    installer = (root / "scripts" / "install_crosspargen_host_gpu.sh").read_text(
        encoding="utf-8"
    )

    assert 'gromacs_strategy=' in installer
    assert '"$gromacs_strategy" == "reuse_system_gromacs"' in installer
    assert 'doctor_args+=(--allow-system-gmx)' in installer
    assert "bootstrap-verified system GROMACS" in installer
    assert "GROMACS: managed by $environment_name" in installer
    assert "GROMACS: bootstrap-verified system installation" in installer
    assert (
        "crosspargen doctor --profile auto-dry2d --require-managed-env-tools "
        "--allow-system-gmx --strict"
    ) in installer


def test_host_gpu_installer_manages_qm_sidecar_by_default() -> None:
    root = Path(__file__).resolve().parents[1]
    installer = (root / "scripts" / "install_crosspargen_host_gpu.sh").read_text(
        encoding="utf-8"
    )
    environment = (root / "environment-qm-gpu4pyscf.yml").read_text(
        encoding="utf-8"
    )

    assert 'qm_environment_name="${CROSSPARGEN_QM_ENV_NAME:-crosspargen-qm}"' in installer
    assert "CROSSPARGEN_SKIP_QM" in installer
    assert "CROSSPARGEN_QM_PYTHON" in installer
    assert "CROSSPARGEN_XTB" in installer
    assert "pyscf==2.14.0" in environment
    assert "gpu4pyscf-cuda12x==1.8.0" in environment
    assert "xtb" in environment


def test_main_environments_use_the_omara_polyconf_source() -> None:
    root = Path(__file__).resolve().parents[1]
    source = (
        "https://github.com/OMaraLab/polyconstruct/archive/"
        "55f0f83f715c0828eac9c5c60c6cf28d1beb47fd.tar.gz"
        "#subdirectory=polyconf"
    )
    for name in (
        "environment-gpu-host.yml",
        "environment-gpu-nvidia.yml",
        "environment-gpu-nvidia-latest.yml",
        "environment-system-gromacs.yml",
    ):
        text = (root / name).read_text(encoding="utf-8")
        assert source in text
        assert "polyconf==1.0" not in text
        assert "mdanalysis" in text
        assert "conda-pack" in text

    project = (root / "pyproject.toml").read_text(encoding="utf-8")
    assert source in project
    assert "polyconf>=1.0" not in project


def test_host_gpu_installer_reports_retryable_network_failures(tmp_path: Path) -> None:
    root = Path(__file__).resolve().parents[1]
    installer = (root / "scripts" / "install_crosspargen_host_gpu.sh").read_text(
        encoding="utf-8"
    )

    assert "run_install_step" in installer
    assert "network_failure_pattern" in installer
    assert "SSLEOFError" in installer
    assert "IncompleteRead" in installer
    assert "network interruption detected during" in installer
    assert "rerun the same installation command" in installer
    assert "待网络恢复通畅后，可重新执行同一安装命令" in installer
    assert "partial GROMACS source download will resume automatically" in installer
    assert "final doctor reports success=True" in installer

    fake_conda = tmp_path / "fake-conda"
    fake_conda.write_text(
        """#!/usr/bin/env bash
if [[ "$1" == "env" && "$2" == "list" && "$3" == "--json" ]]; then
  printf '{"envs":[]}\\n'
  exit 0
fi
if [[ "$1" == "env" && "$2" == "create" ]]; then
  printf '%s\\n' 'CondaSSLError: SSLEOFError UNEXPECTED_EOF_WHILE_READING' >&2
  exit 1
fi
exit 99
""",
        encoding="utf-8",
    )
    fake_conda.chmod(0o755)

    result = subprocess.run(
        ["bash", str(root / "scripts" / "install_crosspargen_host_gpu.sh")],
        cwd=root,
        env={**os.environ, "CROSSPARGEN_CONDA_FRONTEND": str(fake_conda)},
        text=True,
        capture_output=True,
        check=False,
    )
    output = result.stdout + result.stderr

    assert result.returncode != 0
    assert "wait until the network connection is stable" in output
    assert "待网络恢复通畅后，可重新执行同一安装命令" in output
    assert "the installation is not ready until the final doctor" in output


def test_dry2d_runtime_assets_are_resolved_from_current_mainline() -> None:
    assert MAINLINE_ROOT == Path(__file__).resolve().parents[1]
    assert DEFAULT_RUN_ROOT == MAINLINE_ROOT / "runs" / "dry2d_integrated"
    assert (MAINLINE_ROOT / "configs" / "first_dry_opt.mdp").is_file()
    assert (
        MAINLINE_ROOT / "configs" / "first_dry_annealing_11ns.mdp"
    ).is_file()
    assert (
        MAINLINE_ROOT / "scripts" / "generalized_dry_membrane_qc.py"
    ).is_file()
