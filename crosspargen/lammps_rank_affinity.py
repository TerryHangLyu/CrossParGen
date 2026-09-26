"""Pin one MPI-launched LAMMPS rank to one preselected CPU."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys


def _rank_from_environment(*names: str) -> int | None:
    for name in names:
        value = os.environ.get(name)
        if value is not None:
            return int(value)
    return None


def _format_cpu_list(cpu_ids: list[int]) -> str:
    if not cpu_ids:
        return ""
    ranges: list[str] = []
    start = previous = cpu_ids[0]
    for cpu_id in cpu_ids[1:]:
        if cpu_id == previous + 1:
            previous = cpu_id
            continue
        ranges.append(str(start) if start == previous else f"{start}-{previous}")
        start = previous = cpu_id
    ranges.append(str(start) if start == previous else f"{start}-{previous}")
    return ",".join(ranges)


def main(argv: list[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if not arguments:
        print("CrossParGen affinity wrapper requires a command", file=sys.stderr)
        return 64
    cpu_ids = [
        int(value)
        for value in os.environ.get("CROSSPARGEN_LAMMPS_CPU_IDS", "").split(",")
        if value.strip()
    ]
    local_rank = _rank_from_environment(
        "OMPI_COMM_WORLD_LOCAL_RANK",
        "PMI_LOCAL_RANK",
        "MPI_LOCALRANKID",
        "SLURM_LOCALID",
    )
    global_rank = _rank_from_environment(
        "OMPI_COMM_WORLD_RANK",
        "PMI_RANK",
        "PMIX_RANK",
        "SLURM_PROCID",
    )
    mode = os.environ.get(
        "CROSSPARGEN_LAMMPS_AFFINITY_MODE", "cpu_mpi_one_rank_per_core"
    )
    threaded_kokkos = mode == "kokkos_single_gpu_threaded"
    if (
        local_rank is None
        or local_rank < 0
        or (not threaded_kokkos and local_rank >= len(cpu_ids))
        or (threaded_kokkos and local_rank != 0)
    ):
        print(
            "CrossParGen could not map the MPI local rank to a reserved CPU: "
            f"local_rank={local_rank} cpu_ids={cpu_ids}",
            file=sys.stderr,
        )
        return 65

    selected_cpu = cpu_ids[0] if threaded_kokkos else cpu_ids[local_rank]
    selected_affinity = set(cpu_ids) if threaded_kokkos else {selected_cpu}
    os.sched_setaffinity(0, selected_affinity)
    observed = sorted(os.sched_getaffinity(0))
    record = {
        "global_rank": global_rank,
        "local_rank": local_rank,
        "pid": os.getpid(),
        "selected_cpu": selected_cpu,
        "selected_cpus": sorted(selected_affinity),
        "affinity_mode": mode,
        "cpus_allowed": observed,
        "cpus_allowed_list": _format_cpu_list(observed),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "omp_proc_bind": os.environ.get("OMP_PROC_BIND"),
        "omp_places": os.environ.get("OMP_PLACES"),
    }
    audit_dir_value = os.environ.get("CROSSPARGEN_LAMMPS_AFFINITY_DIR")
    if audit_dir_value:
        audit_dir = Path(audit_dir_value)
        audit_dir.mkdir(parents=True, exist_ok=True)
        rank_label = global_rank if global_rank is not None else local_rank
        target = audit_dir / f"rank_{rank_label:04d}.json"
        temporary = target.with_suffix(f".tmp.{os.getpid()}")
        temporary.write_text(
            json.dumps(record, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        os.replace(temporary, target)

    if observed != sorted(selected_affinity):
        print(
            "CrossParGen rank affinity verification failed before LAMMPS exec: "
            f"{record}",
            file=sys.stderr,
        )
        return 66

    environment = os.environ.copy()
    if threaded_kokkos:
        environment["OMP_NUM_THREADS"] = os.environ.get(
            "CROSSPARGEN_LAMMPS_THREADS_PER_RANK", str(len(cpu_ids))
        )
        environment["OMP_PLACES"] = "cores"
        environment["OMP_PROC_BIND"] = "spread"
    else:
        environment.pop("OMP_PLACES", None)
        environment.pop("OMP_PROC_BIND", None)
        environment["OMP_NUM_THREADS"] = "1"
    os.execvpe(arguments[0], arguments, environment)
    return 127


if __name__ == "__main__":
    raise SystemExit(main())
