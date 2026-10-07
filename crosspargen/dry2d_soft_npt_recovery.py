from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
from typing import Any

from .audit import utc_timestamp, write_json
from .dry2d_forcefield_em_validation import run_forcefield_em_validation
from .dry2d_nve_limit_experiment import run_nve_limit_only_experiment
from .dry2d_soft_npt_experiment import run_dry2d_soft_npt_experiment


RECOVERY_POLICY_VERSION = "dry2d_segmented_soft_npt_recovery_v3"
SOFT_NPT_SEGMENT_STEPS = 10_000
# The former one-shot fallback used 100,000 steps. Keep that total as a
# fail-closed ceiling rather than allowing an irreparable structure to loop
# indefinitely.
MAX_SOFT_NPT_SEGMENTS = 10


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def _artifact(run_dir: Path, value: str) -> Path:
    candidate = (run_dir / value).resolve()
    if not candidate.is_relative_to(run_dir.resolve()):
        raise RuntimeError(f"soft-NPT checkpoint path escapes recovery root: {value}")
    return candidate


def _relative_artifact(run_dir: Path, path: Path) -> str:
    resolved = path.resolve()
    if not resolved.is_relative_to(run_dir.resolve()):
        raise RuntimeError(f"soft-NPT artifact is outside recovery root: {resolved}")
    return resolved.relative_to(run_dir.resolve()).as_posix()


def _round_checkpoint_is_valid(
    checkpoint: dict[str, Any],
    *,
    run_dir: Path,
    iteration: int,
    expected_source_sha256: str,
    expected_topology_sha256: str,
    segment_steps: int,
) -> tuple[bool, list[str]]:
    failures: list[str] = []
    if checkpoint.get("completed") is not True:
        failures.append("completed_marker")
    if checkpoint.get("policy_version") != RECOVERY_POLICY_VERSION:
        failures.append("policy_version")
    if int(checkpoint.get("iteration", -1)) != iteration:
        failures.append("iteration")
    if int(checkpoint.get("segment_steps", -1)) != segment_steps:
        failures.append("segment_steps")
    if checkpoint.get("source_gro_sha256") != expected_source_sha256:
        failures.append("source_gro_sha256")
    if checkpoint.get("source_topology_sha256") != expected_topology_sha256:
        failures.append("source_topology_sha256")
    terminal_value = checkpoint.get("segment_terminal_gro")
    terminal = _artifact(run_dir, str(terminal_value)) if terminal_value else None
    if terminal is None or not terminal.is_file():
        failures.append("segment_terminal_gro")
    elif checkpoint.get("segment_terminal_gro_sha256") != _sha256(terminal):
        failures.append("segment_terminal_gro_sha256")
    if checkpoint.get("accepted"):
        if not (checkpoint.get("forcefield_em_validation") or {}).get("accepted"):
            failures.append("forcefield_em_validation_accepted")
        final_value = checkpoint.get("forcefield_em_final_gro")
        final = _artifact(run_dir, str(final_value)) if final_value else None
        if final is None or not final.is_file():
            failures.append("forcefield_em_final_gro")
        elif checkpoint.get("forcefield_em_final_gro_sha256") != _sha256(final):
            failures.append("forcefield_em_final_gro_sha256")
    elif checkpoint.get("next_action") == "run_next_10000_step_soft_npt_segment":
        next_value = checkpoint.get("next_segment_source_gro")
        next_source = _artifact(run_dir, str(next_value)) if next_value else None
        if checkpoint.get("next_segment_source_runtime_safe") is not True:
            failures.append("next_segment_source_runtime_safe")
        if next_source is None or not next_source.is_file():
            failures.append("next_segment_source_gro")
        elif checkpoint.get("next_segment_source_gro_sha256") != _sha256(next_source):
            failures.append("next_segment_source_gro_sha256")
    return not failures, failures


def _summary_from_rounds(
    *,
    recovery_root: Path,
    run_dir: Path,
    run_id: str,
    rounds: list[dict[str, Any]],
    accepted: bool,
    segment_steps: int,
    max_segments: int,
    resumed_round_count: int,
    blocker: str | None,
) -> dict[str, Any]:
    last = rounds[-1] if rounds else {}
    summary = {
        "created_at": utc_timestamp(),
        "policy_version": RECOVERY_POLICY_VERSION,
        "accepted": accepted,
        "blocker": blocker,
        "run_id": run_id,
        "run_dir": str(run_dir),
        "segment_steps": segment_steps,
        "maximum_segments": max_segments,
        "completed_segment_count": len(rounds),
        "resumed_completed_segment_count": resumed_round_count,
        "cumulative_soft_npt_steps": len(rounds) * segment_steps,
        "stop_reason": (
            "original_forcefield_em_and_all_hard_gates_passed"
            if accepted
            else blocker
        ),
        "rounds": rounds,
        "final_gro": (
            str(_artifact(run_dir, last["forcefield_em_final_gro"]))
            if accepted and last.get("forcefield_em_final_gro")
            else None
        ),
        "final_gro_sha256": (
            last.get("forcefield_em_final_gro_sha256") if accepted else None
        ),
        "final_em": last.get("forcefield_em"),
        "final_qc": last.get("forcefield_em_final_geometry_qc"),
        "last_segment_terminal_gro": (
            str(_artifact(run_dir, last["segment_terminal_gro"]))
            if last.get("segment_terminal_gro")
            else None
        ),
        "last_next_segment_source_gro": (
            str(_artifact(run_dir, last["next_segment_source_gro"]))
            if last.get("next_segment_source_gro")
            else None
        ),
    }
    _atomic_write_json(run_dir / "segmented_soft_npt_recovery_audit.json", summary)
    _atomic_write_json(recovery_root / "latest_segmented_soft_npt_recovery_audit.json", summary)
    return summary


def run_segmented_dry2d_soft_npt_recovery(
    *,
    source_gro: Path,
    source_topology: Path,
    recovery_root: Path,
    gmx_executable: str = "gmx",
    jobs: int = 8,
    ntomp: int = 8,
    request_gpu: bool = False,
    lammps_command: str | None = None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_ranks: int = 8,
    expected_counterion_count: int = 240,
    target_box_height_nm: float | None = None,
    segment_steps: int = SOFT_NPT_SEGMENT_STEPS,
    max_segments: int = MAX_SOFT_NPT_SEGMENTS,
) -> dict[str, Any]:
    """Run checkpointed 10k-step soft-NPT segments until full validation passes.

    Each segment starts from the preceding segment's accepted transition
    checkpoint.  When original-force-field GROMACS EM produces a structure
    that fails geometry QC, that EM output is repaired locally before it is
    allowed to seed the next soft-NPT segment.  The failed EM coordinates are
    therefore neither discarded nor passed directly into soft-NPT.
    """

    source_gro = source_gro.resolve()
    source_topology = source_topology.resolve()
    recovery_root = recovery_root.resolve()
    if not source_gro.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            f"Incomplete segmented soft-NPT input: {source_gro} {source_topology}"
        )
    if segment_steps != SOFT_NPT_SEGMENT_STEPS:
        raise ValueError(
            f"Production dry2d soft-NPT segments are fixed at {SOFT_NPT_SEGMENT_STEPS} steps"
        )
    if max_segments <= 0:
        raise ValueError("max_segments must be positive")
    if expected_counterion_count < 0:
        raise ValueError("expected_counterion_count must be non-negative")

    source_topology_sha256 = _sha256(source_topology)
    identity = {
        "policy_version": RECOVERY_POLICY_VERSION,
        "source_gro_sha256": _sha256(source_gro),
        "source_topology_sha256": source_topology_sha256,
        "target_box_height_nm": target_box_height_nm,
        "expected_counterion_count": expected_counterion_count,
        "segment_steps": segment_steps,
    }
    run_id = hashlib.sha256(
        json.dumps(identity, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()[:16]
    run_dir = recovery_root / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    write_json(run_dir / "recovery_contract.json", {**identity, "run_id": run_id})

    current_source = source_gro
    current_source_sha256 = identity["source_gro_sha256"]
    rounds: list[dict[str, Any]] = []
    resumed_round_count = 0
    selected_lammps_command = lammps_cpu_command or lammps_command

    for iteration in range(max_segments):
        iteration_dir = run_dir / f"iteration_{iteration:03d}"
        completed_path = iteration_dir / "completed_audit.json"
        if completed_path.is_file():
            checkpoint = json.loads(completed_path.read_text(encoding="utf-8"))
            valid, failures = _round_checkpoint_is_valid(
                checkpoint,
                run_dir=run_dir,
                iteration=iteration,
                expected_source_sha256=str(current_source_sha256),
                expected_topology_sha256=source_topology_sha256,
                segment_steps=segment_steps,
            )
            if not valid:
                return _summary_from_rounds(
                    recovery_root=recovery_root,
                    run_dir=run_dir,
                    run_id=run_id,
                    rounds=rounds,
                    accepted=False,
                    segment_steps=segment_steps,
                    max_segments=max_segments,
                    resumed_round_count=resumed_round_count,
                    blocker="completed_soft_npt_checkpoint_failed_validation:"
                    + ",".join(failures),
                )
            rounds.append(checkpoint)
            resumed_round_count += 1
            if checkpoint.get("accepted"):
                return _summary_from_rounds(
                    recovery_root=recovery_root,
                    run_dir=run_dir,
                    run_id=run_id,
                    rounds=rounds,
                    accepted=True,
                    segment_steps=segment_steps,
                    max_segments=max_segments,
                    resumed_round_count=resumed_round_count,
                    blocker=None,
                )
            if checkpoint.get("next_action") != "run_next_10000_step_soft_npt_segment":
                return _summary_from_rounds(
                    recovery_root=recovery_root,
                    run_dir=run_dir,
                    run_id=run_id,
                    rounds=rounds,
                    accepted=False,
                    segment_steps=segment_steps,
                    max_segments=max_segments,
                    resumed_round_count=resumed_round_count,
                    blocker=str(checkpoint.get("round_blocker") or "soft_npt_round_blocked"),
                )
            current_source = _artifact(run_dir, checkpoint["next_segment_source_gro"])
            current_source_sha256 = checkpoint["next_segment_source_gro_sha256"]
            continue

        if iteration_dir.exists():
            archived = iteration_dir.with_name(
                f"{iteration_dir.name}.incomplete_{utc_timestamp().replace(':', '').replace('-', '')}"
            )
            iteration_dir.rename(archived)
        iteration_dir.mkdir(parents=True)
        segment_dir = iteration_dir / "soft_npt_segment"
        segment = run_dry2d_soft_npt_experiment(
            source_gro=current_source,
            source_topology=source_topology,
            output_dir=segment_dir,
            jobs=jobs,
            ntomp=ntomp,
            lammps_command=selected_lammps_command,
            mpiexec_command=mpiexec_command,
            lammps_ranks=lammps_ranks,
            run_steps=segment_steps,
            expected_counterion_count=expected_counterion_count,
            target_box_height_nm=target_box_height_nm,
        )
        terminal = Path(str(segment.get("final_gro") or ""))
        terminal_runtime_safe = bool(
            segment.get("runtime_safe_terminal") and terminal.is_file()
        )
        validation: dict[str, Any] | None = None
        if terminal_runtime_safe:
            validation = run_forcefield_em_validation(
                source_gro=terminal,
                source_topology=source_topology,
                output_dir=iteration_dir / "original_forcefield_em_validation",
                gmx_executable=gmx_executable,
                jobs=jobs,
                ntomp=ntomp,
                request_gpu=request_gpu,
                expected_counterion_count=expected_counterion_count,
            )

        final_validation_path = (
            Path(str(validation.get("final_gro")))
            if validation and validation.get("final_gro")
            else None
        )
        validation_attempts = (
            validation.get("gromacs_em_attempts", []) if validation else []
        )
        final_em = (
            validation_attempts[-1].get("em") if validation_attempts else None
        )
        validation_accepted = bool(validation and validation.get("accepted"))
        post_em_local_repair: dict[str, Any] | None = None
        next_segment_source: Path | None = None
        next_segment_source_runtime_safe = False
        round_blocker: str | None = None
        if not validation_accepted:
            if final_validation_path is None or not final_validation_path.is_file():
                round_blocker = "forcefield_em_failed_without_repairable_output"
            else:
                post_em_local_repair = run_nve_limit_only_experiment(
                    source_gro=final_validation_path,
                    source_topology=source_topology,
                    output_dir=iteration_dir / "post_forcefield_em_local_repair",
                    jobs=jobs,
                    ntomp=ntomp,
                    lammps_command=selected_lammps_command,
                    mpiexec_command=mpiexec_command,
                    lammps_ranks=lammps_ranks,
                    expected_counterion_count=expected_counterion_count,
                    target_box_height_nm=target_box_height_nm,
                )
                repaired_value = post_em_local_repair.get("final_gro")
                repaired_path = Path(str(repaired_value)) if repaired_value else None
                next_segment_source_runtime_safe = bool(
                    post_em_local_repair.get("valid_next_soft_npt_terminal")
                    and repaired_path is not None
                    and repaired_path.is_file()
                )
                if next_segment_source_runtime_safe:
                    next_segment_source = repaired_path
                else:
                    round_blocker = "post_forcefield_em_local_repair_failed_runtime_safety_gate"

        next_action = (
            "leave_soft_npt_recovery"
            if validation_accepted
            else "run_next_10000_step_soft_npt_segment"
            if next_segment_source_runtime_safe
            else "blocked_post_forcefield_em_transition"
        )
        checkpoint = {
            "created_at": utc_timestamp(),
            "completed": True,
            "policy_version": RECOVERY_POLICY_VERSION,
            "iteration": iteration,
            "segment_steps": segment_steps,
            "cumulative_soft_npt_steps": (iteration + 1) * segment_steps,
            "source_gro_sha256": current_source_sha256,
            "source_topology_sha256": source_topology_sha256,
            "runtime_resources": {
                "lammps_command": selected_lammps_command,
                "lammps_cpu_command_selected": bool(lammps_cpu_command),
                "lammps_ranks": lammps_ranks,
                "gmx_executable": gmx_executable,
                "gromacs_ntmpi": 1,
                "gromacs_ntomp": ntomp,
                "gromacs_gpu_requested": request_gpu,
            },
            "segment_audit": segment,
            "segment_local_hard_gates_passed": bool(segment.get("accepted")),
            "segment_terminal_runtime_safe": terminal_runtime_safe,
            "segment_terminal_gro": (
                _relative_artifact(run_dir, terminal) if terminal.is_file() else None
            ),
            "segment_terminal_gro_sha256": (
                _sha256(terminal) if terminal.is_file() else None
            ),
            "forcefield_em_validation": validation,
            "forcefield_em": final_em,
            "forcefield_em_final_geometry_qc": (
                validation.get("final_geometry_qc") if validation else None
            ),
            "forcefield_em_final_gro": (
                _relative_artifact(run_dir, final_validation_path)
                if final_validation_path is not None and final_validation_path.is_file()
                else None
            ),
            "forcefield_em_final_gro_sha256": (
                _sha256(final_validation_path)
                if final_validation_path is not None and final_validation_path.is_file()
                else None
            ),
            "post_forcefield_em_local_repair_executed": post_em_local_repair is not None,
            "post_forcefield_em_local_repair": post_em_local_repair,
            "next_segment_source_gro": (
                _relative_artifact(run_dir, next_segment_source)
                if next_segment_source is not None
                else None
            ),
            "next_segment_source_gro_sha256": (
                _sha256(next_segment_source) if next_segment_source is not None else None
            ),
            "next_segment_source_runtime_safe": next_segment_source_runtime_safe,
            "next_segment_source_kind": (
                "post_forcefield_em_locally_repaired"
                if next_segment_source is not None
                else None
            ),
            "round_blocker": round_blocker,
            "accepted": validation_accepted,
            "next_action": next_action,
        }
        _atomic_write_json(completed_path, checkpoint)
        rounds.append(checkpoint)
        if checkpoint["accepted"]:
            return _summary_from_rounds(
                recovery_root=recovery_root,
                run_dir=run_dir,
                run_id=run_id,
                rounds=rounds,
                accepted=True,
                segment_steps=segment_steps,
                max_segments=max_segments,
                resumed_round_count=resumed_round_count,
                blocker=None,
            )
        if next_action != "run_next_10000_step_soft_npt_segment":
            return _summary_from_rounds(
                recovery_root=recovery_root,
                run_dir=run_dir,
                run_id=run_id,
                rounds=rounds,
                accepted=False,
                segment_steps=segment_steps,
                max_segments=max_segments,
                resumed_round_count=resumed_round_count,
                blocker=round_blocker or "soft_npt_round_blocked",
            )
        current_source = next_segment_source
        current_source_sha256 = checkpoint["next_segment_source_gro_sha256"]

    return _summary_from_rounds(
        recovery_root=recovery_root,
        run_dir=run_dir,
        run_id=run_id,
        rounds=rounds,
        accepted=False,
        segment_steps=segment_steps,
        max_segments=max_segments,
        resumed_round_count=resumed_round_count,
        blocker="maximum_soft_npt_segments_exhausted",
    )
