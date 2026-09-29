from __future__ import annotations

from crosspargen import lammps_acceleration as MODULE
from crosspargen.lammps_acceleration import (
    parse_lammps_help,
    probe_lammps_acceleration,
    select_lammps_acceleration,
)


CPU_HELP = """
Accelerator configuration:
OPENMP package API: OpenMP
Installed packages:
EXTRA-PAIR MOLECULE OPENMP
List of individual style options included in this LAMMPS executable
soft soft/omp
"""

GPU_HELP = """
Accelerator configuration:
GPU package API: CUDA
Installed packages:
EXTRA-PAIR GPU MOLECULE
List of individual style options included in this LAMMPS executable
soft soft/gpu
"""

KOKKOS_HELP = """
Accelerator configuration:
KOKKOS package API: CUDA
Installed packages:
EXTRA-PAIR KOKKOS MOLECULE
List of individual style options included in this LAMMPS executable
soft soft/kk
"""


def test_auto_falls_back_to_cpu_for_cpu_build() -> None:
    capabilities = parse_lammps_help(CPU_HELP)
    capabilities["cuda_linked"] = False
    capabilities["nvidia_gpu_visible"] = True
    capabilities["gpu_soft_usable"] = False
    capabilities["kokkos_soft_usable"] = False

    plan = select_lammps_acceleration("auto", capabilities, cpu_ranks=8)

    assert plan["accepted"] is True
    assert plan["selected"] == "cpu"
    assert plan["mpi_ranks"] == 8
    assert plan["command_flags"] == []
    assert plan["fallback_reason"] is not None


def test_auto_selects_gpu_soft_and_one_rank() -> None:
    capabilities = parse_lammps_help(GPU_HELP)
    capabilities["nvidia_gpu_visible"] = True
    capabilities["gpu_soft_usable"] = True
    capabilities["kokkos_soft_usable"] = False
    capabilities["visible_gpu_count"] = 1

    plan = select_lammps_acceleration(
        "auto", capabilities, cpu_ranks=8, gpu_id=2
    )

    assert plan["accepted"] is True
    assert plan["selected"] == "gpu"
    assert plan["mpi_ranks"] == 1
    assert plan["command_flags"] == [
        "-sf",
        "gpu",
        "-pk",
        "gpu",
        "1",
        "gpuID",
        "2",
    ]


def test_auto_selects_kokkos_when_gpu_package_style_is_absent() -> None:
    capabilities = parse_lammps_help(KOKKOS_HELP)
    capabilities["nvidia_gpu_visible"] = True
    capabilities["gpu_soft_usable"] = False
    capabilities["kokkos_soft_usable"] = True
    capabilities["visible_gpu_count"] = 1
    capabilities["kokkos_host_openmp"] = False

    plan = select_lammps_acceleration("auto", capabilities)

    assert plan["accepted"] is True
    assert plan["selected"] == "kokkos"
    assert plan["command_flags"] == [
        "-k", "on", "g", "1", "-sf", "kk", "-pk", "kokkos",
        "gpu/aware", "off",
    ]


def test_explicit_gpu_request_fails_for_cpu_only_build() -> None:
    capabilities = parse_lammps_help(CPU_HELP)
    capabilities["gpu_soft_usable"] = False
    capabilities["kokkos_soft_usable"] = False
    capabilities["visible_gpu_count"] = 1

    plan = select_lammps_acceleration("gpu", capabilities)

    assert plan["accepted"] is False
    assert plan["blocker"] == "lammps_gpu_soft_not_available"


def test_explicit_cpu_mode_accepts_cuda_linked_executable_without_gpu_flags() -> None:
    capabilities = parse_lammps_help(CPU_HELP)
    capabilities["cuda_linked"] = True

    plan = select_lammps_acceleration("cpu", capabilities, cpu_ranks=12)

    assert plan["accepted"] is True
    assert plan["selected"] == "cpu"
    assert plan["mpi_ranks"] == 12
    assert plan["command_flags"] == []
    assert plan["explicit_cpu_cuda_linked_allowed"] is True


def test_explicit_cpu_missing_soft_style_is_not_reported_as_auto_failure() -> None:
    capabilities = parse_lammps_help("")
    capabilities["cuda_linked"] = True

    plan = select_lammps_acceleration("cpu", capabilities, cpu_ranks=12)

    assert plan["accepted"] is False
    assert plan["blocker"] == "lammps_cpu_soft_not_available"


def test_explicit_cpu_reports_nonzero_help_probe() -> None:
    capabilities = parse_lammps_help("")
    capabilities.update(
        {
            "cuda_linked": True,
            "help_probe_returncode": 127,
        }
    )

    plan = select_lammps_acceleration("cpu", capabilities, cpu_ranks=12)

    assert plan["accepted"] is False
    assert plan["blocker"] == "lammps_cpu_help_probe_failed:returncode=127"


def test_auto_mode_does_not_silently_use_cuda_linked_cpu_path() -> None:
    capabilities = parse_lammps_help(CPU_HELP)
    capabilities.update(
        {
            "cuda_linked": True,
            "gpu_soft_usable": False,
            "kokkos_soft_usable": False,
        }
    )

    plan = select_lammps_acceleration("auto", capabilities, cpu_ranks=12)

    assert plan["accepted"] is False
    assert plan["selected"] == "cpu"
    assert plan["blocker"] == (
        "lammps_auto_cpu_selection_requires_explicit_cpu_mode_or_"
        "cpu_only_executable"
    )


def test_gpu_ranks_cannot_exceed_visible_gpu_count() -> None:
    capabilities = parse_lammps_help(KOKKOS_HELP)
    capabilities.update(
        {
            "kokkos_soft_usable": True,
            "kokkos_host_openmp": True,
            "visible_gpu_count": 1,
        }
    )

    plan = select_lammps_acceleration(
        "kokkos", capabilities, gpu_ranks=12, kokkos_threads=1
    )

    assert plan["accepted"] is False
    assert plan["blocker"] == (
        "lammps_gpu_ranks_exceed_visible_gpus:ranks=12,visible=1"
    )


def test_kokkos_threads_require_openmp_backend() -> None:
    capabilities = parse_lammps_help(KOKKOS_HELP)
    capabilities.update(
        {
            "kokkos_soft_usable": True,
            "kokkos_host_openmp": False,
            "visible_gpu_count": 1,
        }
    )

    plan = select_lammps_acceleration(
        "kokkos", capabilities, gpu_ranks=1, kokkos_threads=12
    )

    assert plan["accepted"] is False
    assert plan["blocker"].startswith(
        "lammps_kokkos_openmp_backend_unavailable:"
    )


def test_kokkos_threads_are_emitted_for_cuda_openmp_build() -> None:
    capabilities = parse_lammps_help(KOKKOS_HELP)
    capabilities.update(
        {
            "kokkos_soft_usable": True,
            "kokkos_host_openmp": True,
            "visible_gpu_count": 1,
        }
    )

    plan = select_lammps_acceleration(
        "kokkos", capabilities, gpu_ranks=1, kokkos_threads=12
    )

    assert plan["accepted"] is True
    assert plan["mpi_ranks"] == 1
    assert plan["command_flags"][:7] == [
        "-k", "on", "g", "1", "t", "12", "-sf",
    ]


def test_probe_rejects_missing_native_gpu_architecture(monkeypatch) -> None:
    runtime_commands: list[list[str]] = []

    def forbidden_runtime_probe(command, **kwargs):
        del kwargs
        runtime_commands.append(list(command))
        return {
            "command": list(command),
            "returncode": 0,
            "output": KOKKOS_HELP,
            "error": None,
        }

    monkeypatch.setattr(
        MODULE,
        "_run_probe",
        forbidden_runtime_probe,
    )
    monkeypatch.setattr(
        MODULE,
        "inspect_lammps_linkage",
        lambda _executable: {
            "cuda_linked": True,
            "cuda_linked_libraries": ["libcuda.so.1"],
            "lammps_shared_library": "/opt/lib/liblammps.so.0",
        },
    )
    monkeypatch.setattr(
        MODULE,
        "inspect_cuda_architectures",
        lambda *args, **kwargs: {
            "cuobjdump_command": ["cuobjdump", "--list-elf"],
            "cuobjdump_returncode": 0,
            "cuobjdump_error": None,
            "cuda_native_architectures": ["sm_50"],
        },
    )

    capabilities = probe_lammps_acceleration(
        "/opt/bin/lmp",
        environment={"CUDA_VISIBLE_DEVICES": "0"},
        expected_gpu_architecture="sm_89",
    )
    plan = select_lammps_acceleration("kokkos", capabilities)

    assert capabilities["gpu_runtime_safe"] is False
    assert runtime_commands == []
    assert capabilities["kokkos_soft_usable"] is False
    assert plan["accepted"] is False
    assert plan["blocker"] == (
        "lammps_native_gpu_architecture_missing:required=sm_89,available=sm_50"
    )


def test_explicit_cpu_probe_runs_help_with_cuda_isolation_despite_arch_mismatch(
    monkeypatch,
) -> None:
    observed_environments: list[dict[str, str]] = []

    def fake_probe(command, **kwargs):
        observed_environments.append(dict(kwargs["environment"]))
        return {
            "command": list(command),
            "returncode": 0,
            "output": CPU_HELP,
            "error": None,
        }

    monkeypatch.setattr(MODULE, "_run_probe", fake_probe)
    monkeypatch.setattr(
        MODULE,
        "inspect_lammps_linkage",
        lambda _executable: {
            "cuda_linked": True,
            "cuda_linked_libraries": ["libcuda.so.1"],
            "lammps_shared_library": "/opt/lib/liblammps.so.0",
        },
    )
    monkeypatch.setattr(
        MODULE,
        "inspect_cuda_architectures",
        lambda *args, **kwargs: {
            "cuobjdump_command": ["cuobjdump", "--list-elf"],
            "cuobjdump_returncode": 0,
            "cuobjdump_error": None,
            "cuda_native_architectures": ["sm_50"],
        },
    )

    capabilities = probe_lammps_acceleration(
        "/opt/bin/lmp",
        environment={"CUDA_VISIBLE_DEVICES": "0", "KOKKOS_DEVICE_ID": "0"},
        expected_gpu_architecture="sm_89",
        runtime_mode="cpu",
    )
    plan = select_lammps_acceleration("cpu", capabilities, cpu_ranks=12)

    assert capabilities["gpu_runtime_safe"] is False
    assert capabilities["soft_style"] is True
    assert plan["accepted"] is True
    assert len(observed_environments) == 1
    probe_env = observed_environments[0]
    assert probe_env["CUDA_VISIBLE_DEVICES"] == ""
    assert probe_env["OMPI_MCA_opal_cuda_support"] == "0"
    assert probe_env["OMPI_MCA_btl"] == "^smcuda"
    assert probe_env["UCX_TLS"] == "^cuda"
    assert "KOKKOS_DEVICE_ID" not in probe_env


def test_probe_accepts_matching_native_gpu_architecture(monkeypatch) -> None:
    monkeypatch.setattr(
        MODULE,
        "_run_probe",
        lambda *args, **kwargs: {
            "command": list(args[0]),
            "returncode": 0,
            "output": KOKKOS_HELP,
            "error": None,
        },
    )
    monkeypatch.setattr(
        MODULE,
        "inspect_lammps_linkage",
        lambda _executable: {
            "cuda_linked": True,
            "cuda_linked_libraries": ["libcuda.so.1"],
            "lammps_shared_library": "/opt/lib/liblammps.so.0",
        },
    )
    monkeypatch.setattr(
        MODULE,
        "inspect_cuda_architectures",
        lambda *args, **kwargs: {
            "cuobjdump_command": ["cuobjdump", "--list-elf"],
            "cuobjdump_returncode": 0,
            "cuobjdump_error": None,
            "cuda_native_architectures": ["sm_50", "sm_89"],
        },
    )

    capabilities = probe_lammps_acceleration(
        "/opt/bin/lmp",
        environment={"CUDA_VISIBLE_DEVICES": "0"},
        expected_gpu_architecture="8.9",
    )

    assert capabilities["expected_gpu_architecture"] == "sm_89"
    assert capabilities["gpu_runtime_safe"] is True
    assert capabilities["kokkos_soft_usable"] is True
