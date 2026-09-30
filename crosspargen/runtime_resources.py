"""Resolve and audit per-build GROMACS and LAMMPS CPU resources."""

from __future__ import annotations

import os
from typing import Any

from .lammps_mpi_affinity import physical_core_key, reserved_cpu_candidates


DEFAULT_GROMACS_NTOMP = 8
DEFAULT_LAMMPS_RANKS = 8
DEFAULT_LAMMPS_GPU_RANKS = 1
DEFAULT_LAMMPS_KOKKOS_THREADS = 1


def resolve_build_resource_options(
    *,
    gromacs_ntomp: int | None,
    annealing_ntomp: int | None,
    lammps_ranks: int | None,
    lammps_cpu_ranks: int | None = None,
    lammps_gpu_ranks: int | None = None,
    lammps_kokkos_threads: int | None = None,
) -> dict[str, Any]:
    """Resolve new resource options while retaining the legacy annealing alias."""
    if (
        gromacs_ntomp is not None
        and annealing_ntomp is not None
        and int(gromacs_ntomp) != int(annealing_ntomp)
    ):
        raise ValueError(
            "--gromacs-ntomp and legacy --annealing-ntomp were both supplied "
            "with different values"
        )
    if gromacs_ntomp is not None:
        effective_gromacs = int(gromacs_ntomp)
        gromacs_source = (
            "cli:gromacs_ntomp+annealing_ntomp"
            if annealing_ntomp is not None
            else "cli:gromacs_ntomp"
        )
    elif annealing_ntomp is not None:
        effective_gromacs = int(annealing_ntomp)
        gromacs_source = "cli:annealing_ntomp_legacy_alias"
    else:
        effective_gromacs = DEFAULT_GROMACS_NTOMP
        gromacs_source = "default"

    if (
        lammps_cpu_ranks is not None
        and lammps_ranks is not None
        and int(lammps_cpu_ranks) != int(lammps_ranks)
    ):
        raise ValueError(
            "--lammps-cpu-ranks and legacy --lammps-ranks were both supplied "
            "with different values"
        )
    if lammps_cpu_ranks is not None:
        effective_lammps = int(lammps_cpu_ranks)
        lammps_source = (
            "cli:lammps_cpu_ranks+lammps_ranks"
            if lammps_ranks is not None
            else "cli:lammps_cpu_ranks"
        )
    elif lammps_ranks is not None:
        effective_lammps = int(lammps_ranks)
        lammps_source = "cli:lammps_ranks_legacy_alias"
    else:
        effective_lammps = DEFAULT_LAMMPS_RANKS
        lammps_source = "default"
    effective_gpu_ranks = (
        DEFAULT_LAMMPS_GPU_RANKS
        if lammps_gpu_ranks is None
        else int(lammps_gpu_ranks)
    )
    effective_kokkos_threads = (
        DEFAULT_LAMMPS_KOKKOS_THREADS
        if lammps_kokkos_threads is None
        else int(lammps_kokkos_threads)
    )
    if effective_gromacs < 1:
        raise ValueError("GROMACS OpenMP thread count must be positive")
    if effective_lammps < 1:
        raise ValueError("LAMMPS CPU MPI rank count must be positive")
    if effective_gpu_ranks < 1:
        raise ValueError("LAMMPS GPU MPI rank count must be positive")
    if effective_kokkos_threads < 1:
        raise ValueError("LAMMPS Kokkos host thread count must be positive")
    return {
        "requested_gromacs_ntomp": (
            int(gromacs_ntomp)
            if gromacs_ntomp is not None
            else int(annealing_ntomp)
            if annealing_ntomp is not None
            else None
        ),
        "effective_gromacs_ntomp": effective_gromacs,
        "gromacs_ntmpi": 1,
        "gromacs_resource_source": gromacs_source,
        "legacy_annealing_ntomp": (
            int(annealing_ntomp) if annealing_ntomp is not None else None
        ),
        "requested_lammps_ranks": (
            int(lammps_ranks) if lammps_ranks is not None else None
        ),
        "requested_lammps_cpu_ranks": (
            int(lammps_cpu_ranks) if lammps_cpu_ranks is not None else None
        ),
        "requested_lammps_gpu_ranks": (
            int(lammps_gpu_ranks) if lammps_gpu_ranks is not None else None
        ),
        "requested_lammps_kokkos_threads": (
            int(lammps_kokkos_threads)
            if lammps_kokkos_threads is not None
            else None
        ),
        "effective_lammps_ranks": effective_lammps,
        "effective_lammps_cpu_ranks": effective_lammps,
        "effective_lammps_gpu_ranks": effective_gpu_ranks,
        "effective_lammps_kokkos_threads": effective_kokkos_threads,
        "lammps_threads_per_rank": 1,
        "lammps_resource_source": lammps_source,
    }


def validate_build_resources(
    resources: dict[str, Any],
    *,
    require_gromacs: bool = True,
    require_lammps: bool = True,
) -> dict[str, Any]:
    """Fail closed when a build asks for more physical cores than permitted."""
    candidates, cpu_source = reserved_cpu_candidates()
    physical: list[tuple[int, int]] = []
    physical_cpu_ids: list[int] = []
    seen: set[tuple[int, int]] = set()
    for cpu_id in candidates:
        key = physical_core_key(cpu_id)
        if key in seen:
            continue
        seen.add(key)
        physical.append(key)
        physical_cpu_ids.append(cpu_id)

    failures: list[str] = []
    gromacs_ntomp = int(resources["effective_gromacs_ntomp"])
    lammps_ranks = int(
        resources.get("effective_lammps_cpu_ranks")
        or resources["effective_lammps_ranks"]
    )
    lammps_gpu_ranks = int(resources.get("effective_lammps_gpu_ranks", 1))
    lammps_kokkos_threads = int(
        resources.get("effective_lammps_kokkos_threads", 1)
    )
    if require_gromacs and gromacs_ntomp > len(physical):
        failures.append(
            f"GROMACS requested {gromacs_ntomp} OpenMP threads but only "
            f"{len(physical)} distinct physical cores are available"
        )
    if require_lammps and lammps_ranks > len(physical):
        failures.append(
            f"LAMMPS requested {lammps_ranks} MPI ranks but only "
            f"{len(physical)} distinct physical cores are available"
        )
    if require_lammps and lammps_gpu_ranks > len(physical):
        failures.append(
            f"LAMMPS GPU execution requested {lammps_gpu_ranks} MPI ranks but "
            f"only {len(physical)} distinct physical cores are available"
        )
    if require_lammps and lammps_kokkos_threads > len(physical):
        failures.append(
            f"LAMMPS Kokkos requested {lammps_kokkos_threads} host threads but "
            f"only {len(physical)} distinct physical cores are available"
        )
    cleanup_jobs = min(
        len(physical),
        max(
            gromacs_ntomp,
            lammps_ranks,
            lammps_gpu_ranks * lammps_kokkos_threads,
        ),
    )
    return {
        **resources,
        "accepted": not failures,
        "failures": failures,
        "cpu_selection_source": cpu_source,
        "parent_cpus_allowed_list": sorted(os.sched_getaffinity(0)),
        "reserved_cpu_candidates": candidates,
        "available_physical_core_count": len(physical),
        "available_physical_core_cpu_ids": physical_cpu_ids,
        "available_physical_cores": [list(value) for value in physical],
        "effective_cleanup_jobs": cleanup_jobs,
        "cleanup_jobs_source": "derived_from_validated_build_resources",
        "gromacs_required": require_gromacs,
        "lammps_required": require_lammps,
    }
