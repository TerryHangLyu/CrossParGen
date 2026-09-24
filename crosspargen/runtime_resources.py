"""Resolve and audit per-build GROMACS and LAMMPS CPU resources."""

from __future__ import annotations

import os
from typing import Any

from .lammps_mpi_affinity import physical_core_key, reserved_cpu_candidates


DEFAULT_GROMACS_NTOMP = 8
DEFAULT_LAMMPS_RANKS = 8


def resolve_build_resource_options(
    *,
    gromacs_ntomp: int | None,
    annealing_ntomp: int | None,
    lammps_ranks: int | None,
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

    effective_lammps = (
        DEFAULT_LAMMPS_RANKS if lammps_ranks is None else int(lammps_ranks)
    )
    lammps_source = "default" if lammps_ranks is None else "cli:lammps_ranks"
    if effective_gromacs < 1:
        raise ValueError("GROMACS OpenMP thread count must be positive")
    if effective_lammps < 1:
        raise ValueError("LAMMPS MPI rank count must be positive")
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
        "effective_lammps_ranks": effective_lammps,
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
    lammps_ranks = int(resources["effective_lammps_ranks"])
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
        "gromacs_required": require_gromacs,
        "lammps_required": require_lammps,
    }
