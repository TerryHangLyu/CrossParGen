from __future__ import annotations

from crosspargen.lammps_acceleration import (
    parse_lammps_help,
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

    plan = select_lammps_acceleration("auto", capabilities)

    assert plan["accepted"] is True
    assert plan["selected"] == "kokkos"
    assert plan["command_flags"] == ["-k", "on", "g", "1", "-sf", "kk"]


def test_explicit_gpu_request_fails_for_cpu_only_build() -> None:
    capabilities = parse_lammps_help(CPU_HELP)
    capabilities["gpu_soft_usable"] = False
    capabilities["kokkos_soft_usable"] = False

    plan = select_lammps_acceleration("gpu", capabilities)

    assert plan["accepted"] is False
    assert plan["blocker"] == "lammps_gpu_soft_not_available"
