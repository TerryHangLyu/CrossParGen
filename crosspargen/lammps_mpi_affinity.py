"""Validated one-rank-per-core placement for CPU MPI LAMMPS stages."""

from __future__ import annotations

import json
import os
import re
import signal
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


AFFINITY_AUDIT_TIMEOUT_S = 30.0
AFFINITY_FAILURE_RETURN_CODE = 97


def local_mpi_slot_host() -> tuple[str, str]:
    """Return the allocated local host used to declare validated MPI slots."""

    slurm_host = os.environ.get("SLURMD_NODENAME", "").strip()
    host = slurm_host or socket.gethostname().strip()
    if not host or any(token in host for token in (",", ":", " ", "\t", "\n")):
        raise RuntimeError(f"Invalid local MPI slot host: {host!r}")
    return host, "SLURMD_NODENAME" if slurm_host else "socket.gethostname()"


def parse_cpu_id_list(value: str) -> list[int]:
    ids: list[int] = []
    for token in re.split(r"[\s,]+", value.strip()):
        if not token:
            continue
        if "-" in token:
            start_text, end_text = token.split("-", 1)
            start, end = int(start_text), int(end_text)
            if end < start:
                raise ValueError(f"Invalid CPU range: {token}")
            ids.extend(range(start, end + 1))
        else:
            ids.append(int(token))
    return list(dict.fromkeys(ids))


def physical_core_key(cpu_id: int) -> tuple[int, int]:
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu_id}/topology")
    try:
        package = int((topology / "physical_package_id").read_text().strip())
        core = int((topology / "core_id").read_text().strip())
    except (OSError, ValueError):
        return (0, cpu_id)
    return (package, core)


def reserved_cpu_candidates() -> tuple[list[int], str]:
    allowed = sorted(os.sched_getaffinity(0))
    explicit = os.environ.get("CROSSPARGEN_CPU_IDS")
    source = "CROSSPARGEN_CPU_IDS"
    if explicit is None:
        explicit = os.environ.get("CPU_CORES")
        source = "CPU_CORES"
    if explicit is None or not explicit.strip():
        return allowed, "os.sched_getaffinity(0)"

    text = explicit.strip()
    if text.isdigit():
        count = int(text)
        if count < 1 or count > len(allowed):
            raise RuntimeError(
                f"{source}={text} cannot select from allowed CPUs {allowed}"
            )
        return allowed[:count], f"{source}_count"

    requested = parse_cpu_id_list(text)
    outside = sorted(set(requested) - set(allowed))
    if outside:
        raise RuntimeError(
            f"{source} requests CPUs outside the parent affinity: {outside}; "
            f"allowed={allowed}"
        )
    return requested, f"{source}_list"


def plan_lammps_cpu_affinity(ranks: int) -> dict[str, Any]:
    if ranks < 1:
        raise ValueError("LAMMPS MPI rank count must be positive")
    candidates, source = reserved_cpu_candidates()
    selected: list[int] = []
    selected_keys: list[tuple[int, int]] = []
    seen_cores: set[tuple[int, int]] = set()
    for cpu_id in candidates:
        key = physical_core_key(cpu_id)
        if key in seen_cores:
            continue
        seen_cores.add(key)
        selected.append(cpu_id)
        selected_keys.append(key)
        if len(selected) == ranks:
            break
    if len(selected) < ranks:
        raise RuntimeError(
            f"LAMMPS requested {ranks} MPI ranks but only {len(selected)} distinct "
            f"physical cores are available in {candidates}"
        )
    return {
        "mode": "cpu_mpi_one_rank_per_core",
        "required": True,
        "rank_count": ranks,
        "selection_source": source,
        "parent_allowed_cpu_ids": sorted(os.sched_getaffinity(0)),
        "candidate_cpu_ids": candidates,
        "selected_cpu_ids": selected,
        "selected_physical_cores": [list(value) for value in selected_keys],
        "mapping": [
            {
                "local_rank": rank,
                "cpu_id": cpu_id,
                "physical_core": list(core),
            }
            for rank, (cpu_id, core) in enumerate(
                zip(selected, selected_keys, strict=True)
            )
        ],
    }


def plan_lammps_kokkos_thread_affinity(threads: int) -> dict[str, Any]:
    """Reserve distinct physical cores for one threaded Kokkos GPU rank."""

    base = plan_lammps_cpu_affinity(threads)
    return {
        "mode": "kokkos_single_gpu_threaded",
        "required": True,
        "rank_count": 1,
        "threads_per_rank": threads,
        "selection_source": base["selection_source"],
        "parent_allowed_cpu_ids": base["parent_allowed_cpu_ids"],
        "candidate_cpu_ids": base["candidate_cpu_ids"],
        "selected_cpu_ids": base["selected_cpu_ids"],
        "selected_physical_cores": base["selected_physical_cores"],
        "mapping": [
            {
                "local_rank": 0,
                "cpu_ids": base["selected_cpu_ids"],
                "physical_cores": base["selected_physical_cores"],
            }
        ],
    }


def build_lammps_cpu_mpi_command(
    mpiexec_command: str,
    ranks: int,
    lammps_command: list[str],
) -> tuple[list[str], dict[str, Any]]:
    plan = plan_lammps_cpu_affinity(ranks)
    host, host_source = local_mpi_slot_host()
    slurm_ras_excluded = host_source == "SLURMD_NODENAME"
    plan["mpi_slot_contract"] = {
        "mode": "explicit_single_node_slots",
        "host": host,
        "host_source": host_source,
        "declared_slots": ranks,
        "slurm_ras_excluded": slurm_ras_excluded,
        "reason": (
            "Slurm cpus-per-task reserves cores but Open MPI may expose only "
            "ntasks-per-node slots; on a Slurm compute node its RAS slot "
            "inference is excluded and local slots are declared only after "
            "affinity planning verifies distinct physical cores"
        ),
    }
    command = [
        str(mpiexec_command),
        *(["--mca", "ras", "^slurm"] if slurm_ras_excluded else []),
        "--host",
        f"{host}:{ranks}",
        "--bind-to",
        "none",
        "--map-by",
        "slot",
        "-n",
        str(ranks),
        sys.executable,
        str(Path(__file__).with_name("lammps_rank_affinity.py")),
        *lammps_command,
    ]
    return command, plan


def build_lammps_kokkos_threaded_command(
    mpiexec_command: str,
    threads: int,
    lammps_command: list[str],
) -> tuple[list[str], dict[str, Any]]:
    plan = plan_lammps_kokkos_thread_affinity(threads)
    command = [
        str(mpiexec_command),
        "--bind-to",
        "none",
        "--map-by",
        "slot",
        "-n",
        "1",
        sys.executable,
        str(Path(__file__).with_name("lammps_rank_affinity.py")),
        *lammps_command,
    ]
    return command, plan


def lammps_stage_environment(
    base: dict[str, str],
    *,
    affinity_plan: dict[str, Any] | None,
    affinity_dir: Path | None,
) -> dict[str, str]:
    env = dict(base)
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    env.pop("OMP_PLACES", None)
    env.pop("OMP_PROC_BIND", None)
    threaded_kokkos = bool(
        affinity_plan
        and affinity_plan.get("mode") == "kokkos_single_gpu_threaded"
    )
    threads = (
        int(affinity_plan.get("threads_per_rank", 1))
        if affinity_plan
        else 1
    )
    env.update(
        {
            "OMP_NUM_THREADS": str(threads),
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "UCX_TLS": env.get("UCX_TLS", "self,tcp"),
        }
    )
    if affinity_plan and affinity_plan.get("required"):
        env["CROSSPARGEN_LAMMPS_CPU_IDS"] = ",".join(
            str(value) for value in affinity_plan["selected_cpu_ids"]
        )
        env["CROSSPARGEN_LAMMPS_EXPECTED_RANKS"] = str(
            affinity_plan["rank_count"]
        )
        if affinity_dir is not None:
            env["CROSSPARGEN_LAMMPS_AFFINITY_DIR"] = str(affinity_dir.resolve())
        env["CROSSPARGEN_LAMMPS_AFFINITY_MODE"] = str(
            affinity_plan.get("mode", "cpu_mpi_one_rank_per_core")
        )
        env["CROSSPARGEN_LAMMPS_THREADS_PER_RANK"] = str(threads)
        if threaded_kokkos:
            env["OMP_PLACES"] = "cores"
            env["OMP_PROC_BIND"] = "spread"
    else:
        env.pop("CROSSPARGEN_LAMMPS_CPU_IDS", None)
        env.pop("CROSSPARGEN_LAMMPS_EXPECTED_RANKS", None)
        env.pop("CROSSPARGEN_LAMMPS_AFFINITY_DIR", None)
        env.pop("CROSSPARGEN_LAMMPS_AFFINITY_MODE", None)
        env.pop("CROSSPARGEN_LAMMPS_THREADS_PER_RANK", None)
    return env


def read_rank_affinity_records(audit_dir: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for path in sorted(audit_dir.glob("rank_*.json")):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        record["audit_file"] = str(path)
        records.append(record)
    return records


def runtime_rank_affinity_audit(
    records: list[dict[str, Any]],
    plan: dict[str, Any],
) -> dict[str, Any]:
    expected_ranks = int(plan["rank_count"])
    selected = {int(value) for value in plan["selected_cpu_ids"]}
    failures: list[str] = []
    if len(records) != expected_ranks:
        failures.append(
            f"expected {expected_ranks} rank records, observed {len(records)}"
        )
    global_ranks = [record.get("global_rank") for record in records]
    local_ranks = [record.get("local_rank") for record in records]
    threaded_kokkos = plan.get("mode") == "kokkos_single_gpu_threaded"
    observed_cpus = [int(record["selected_cpu"]) for record in records]
    if len(set(global_ranks)) != len(global_ranks):
        failures.append("MPI global rank records are not unique")
    if set(local_ranks) != set(range(expected_ranks)):
        failures.append(
            f"MPI local ranks do not cover 0..{expected_ranks - 1}: {local_ranks}"
        )
    if not threaded_kokkos and len(set(observed_cpus)) != expected_ranks:
        failures.append(
            f"MPI ranks cover only {len(set(observed_cpus))} distinct CPUs: "
            f"{observed_cpus}"
        )
    outside = sorted(set(observed_cpus) - selected)
    if outside:
        failures.append(f"MPI ranks escaped the reserved CPU set: {outside}")

    physical = [physical_core_key(cpu_id) for cpu_id in observed_cpus]
    if not threaded_kokkos and len(set(physical)) != len(physical):
        failures.append("MPI ranks do not cover distinct physical cores")

    for record in records:
        cpu_id = int(record["selected_cpu"])
        allowed = [int(value) for value in record.get("cpus_allowed", [])]
        expected_allowed = (
            sorted(selected) if threaded_kokkos else [cpu_id]
        )
        if allowed != expected_allowed:
            failures.append(
                f"rank {record.get('global_rank')} wrapper affinity is {allowed}, "
                f"expected {expected_allowed}"
            )
        pid = int(record.get("pid", -1))
        live_allowed: list[int] | None = None
        if pid > 0:
            try:
                live_allowed = sorted(os.sched_getaffinity(pid))
            except OSError:
                live_allowed = None
        record["live_cpus_allowed"] = live_allowed
        if live_allowed is not None and live_allowed != expected_allowed:
            failures.append(
                f"rank {record.get('global_rank')} live affinity is "
                f"{live_allowed}, expected {expected_allowed}"
            )
        if threaded_kokkos:
            if record.get("omp_places") != "cores":
                failures.append(
                    f"rank {record.get('global_rank')} OMP_PLACES is not cores"
                )
            if record.get("omp_proc_bind") != "spread":
                failures.append(
                    f"rank {record.get('global_rank')} OMP_PROC_BIND is not spread"
                )
        else:
            if record.get("omp_places") is not None:
                failures.append(
                    f"rank {record.get('global_rank')} inherited OMP_PLACES"
                )
            if record.get("omp_proc_bind") is not None:
                failures.append(
                    f"rank {record.get('global_rank')} inherited OMP_PROC_BIND"
                )
        expected_threads = str(plan.get("threads_per_rank", 1))
        if record.get("omp_num_threads") != expected_threads:
            failures.append(
                f"rank {record.get('global_rank')} OMP_NUM_THREADS is not "
                f"{expected_threads}"
            )
    return {
        "accepted": not failures,
        "required": True,
        "expected_rank_count": expected_ranks,
        "observed_rank_count": len(records),
        "selected_cpu_ids": sorted(selected),
        "observed_cpu_ids": observed_cpus,
        "distinct_cpu_count": (
            len(selected) if threaded_kokkos else len(set(observed_cpus))
        ),
        "distinct_physical_core_count": (
            len(plan.get("selected_physical_cores", []))
            if threaded_kokkos
            else len(set(physical))
        ),
        "records": records,
        "failures": failures,
    }


def terminate_process_group(process: subprocess.Popen[str]) -> None:
    if process.poll() is not None:
        return
    try:
        os.killpg(process.pid, signal.SIGTERM)
        process.wait(timeout=5.0)
    except (ProcessLookupError, subprocess.TimeoutExpired):
        if process.poll() is None:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()


def run_rank_affinity_logged(
    command: list[str],
    cwd: Path,
    log: Path,
    env: dict[str, str],
    affinity_plan: dict[str, Any],
    affinity_dir: Path,
    *,
    timeout_s: float = AFFINITY_AUDIT_TIMEOUT_S,
) -> tuple[int, dict[str, Any]]:
    if affinity_dir.exists():
        shutil.rmtree(affinity_dir)
    affinity_dir.mkdir(parents=True)

    with log.open("w", encoding="utf-8") as handle:
        process = subprocess.Popen(
            command,
            cwd=cwd,
            env=env,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        deadline = time.monotonic() + timeout_s
        records: list[dict[str, Any]] = []
        while time.monotonic() < deadline:
            records = read_rank_affinity_records(affinity_dir)
            if len(records) >= int(affinity_plan["rank_count"]):
                break
            if process.poll() is not None:
                break
            time.sleep(0.05)
        audit = runtime_rank_affinity_audit(records, affinity_plan)
        audit["audit_dir"] = str(affinity_dir)
        audit["timeout_s"] = timeout_s
        if not audit["accepted"]:
            terminate_process_group(process)
            audit["launcher_returncode"] = process.returncode
            return AFFINITY_FAILURE_RETURN_CODE, audit
        returncode = process.wait()
        audit["launcher_returncode"] = returncode
        return returncode, audit
