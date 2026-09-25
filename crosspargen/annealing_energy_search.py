from __future__ import annotations

import csv
import hashlib
import math
import os
import re
import shutil
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .dry2d_integrated import (
    _run_formal_annealing_segmented,
    _run_gmx_grompp_mdrun,
    _write_formal_em_mdp,
)
from .external_tools import resolve_executable
from .gromacs_wall import provision_gromacs_wall_contract


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_em_energy(log_path: Path, *, emtol: float = 500.0) -> dict[str, Any]:
    text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
    energy_matches = re.findall(
        r"Potential Energy\s*=\s*([0-9.eE+-]+|inf|-inf)", text, flags=re.IGNORECASE
    )
    force_matches = re.findall(
        r"Maximum force\s*=\s*([0-9.eE+-]+|inf|-inf)", text, flags=re.IGNORECASE
    )
    potential_energy = float(energy_matches[-1]) if energy_matches else None
    maximum_force = float(force_matches[-1]) if force_matches else None
    converged = bool(re.search(r"converged to Fmax\s*<", text, flags=re.IGNORECASE))
    finite = bool(
        potential_energy is not None
        and maximum_force is not None
        and math.isfinite(potential_energy)
        and math.isfinite(maximum_force)
    )
    return {
        "log": str(log_path.resolve()),
        "potential_energy_kj_mol": potential_energy,
        "maximum_force_kj_mol_nm": maximum_force,
        "emtol_kj_mol_nm": float(emtol),
        "converged": converged,
        "accepted": bool(finite and converged and float(maximum_force) < float(emtol)),
    }


def classify_energy_improvement(
    energy: float,
    previous_best: float,
    *,
    atom_count: int,
    tolerance_per_atom: float,
) -> dict[str, Any]:
    tolerance_total = float(tolerance_per_atom) * int(atom_count)
    improvement = float(previous_best) - float(energy)
    significant = improvement > tolerance_total
    return {
        "improvement_kj_mol": improvement,
        "tolerance_total_kj_mol": tolerance_total,
        "tolerance_per_atom_kj_mol": float(tolerance_per_atom),
        "significant_improvement": significant,
        "updated_best_energy_kj_mol": float(energy) if significant else float(previous_best),
    }


ANNEALING_PHASES = (
    ("phase_01_heat", 0.001, 2000.0, 300.0, "high"),
    ("phase_02_high_hold", 0.001, 1000.0, "high", "high"),
    ("phase_03_cool", 0.001, 2000.0, "high", 300.0),
    ("phase_04_300k_hold", 0.002, 1000.0, 300.0, 300.0),
)


def write_annealing_phase_mdp(
    path: Path,
    *,
    dt_ps: float,
    duration_ps: float,
    start_temperature_k: float | str,
    end_temperature_k: float | str,
    pressure_bar: float = 100.0,
    high_temperature_k: float = 1500.0,
    initialize_velocities: bool = False,
) -> None:
    start_temperature = (
        high_temperature_k if start_temperature_k == "high" else float(start_temperature_k)
    )
    end_temperature = (
        high_temperature_k if end_temperature_k == "high" else float(end_temperature_k)
    )
    nsteps = int(round(duration_ps / dt_ps))
    nst_per_ps = max(1, int(round(1.0 / dt_ps)))
    nst_per_5ps = max(1, int(round(5.0 / dt_ps)))
    is_ramp = not math.isclose(start_temperature, end_temperature)
    annealing_block = (
        "annealing               = single\n"
        "annealing-npoints       = 2\n"
        f"annealing-time          = 0 {duration_ps:g}\n"
        f"annealing-temp          = {start_temperature:g} {end_temperature:g}\n"
        if is_ramp
        else "annealing               = no\n"
    )
    continuation_block = (
        "continuation            = no\n"
        "gen_vel                 = yes\n"
        f"gen_temp                = {start_temperature:g}\n"
        "gen_seed                = -1\n"
        if initialize_velocities
        else "continuation            = yes\ngen_vel                 = no\n"
    )
    path.write_text(
        f"""; CrossParGen adaptive energy-search annealing phase
integrator              = md
dt                      = {dt_ps:g}
nsteps                  = {nsteps}

nstxout_compressed      = {nst_per_5ps}
nstvout                 = 0
nstenergy               = {nst_per_ps}
nstlog                  = {nst_per_ps}

cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.5
rcoulomb                = 1.2
rvdw                    = 1.2
rvdw-switch             = 0.9
vdw-modifier            = Potential-shift-Verlet
DispCorr                = EnerPres
coulombtype             = PME

tcoupl                  = V-rescale
tc_grps                 = System
tau_t                   = 0.5
ref_t                   = {start_temperature:g}

pcoupl                  = C-rescale
pcoupltype              = semiisotropic
tau_p                   = 10.0
compressibility         = 4.5e-5 0.0
ref_p                   = {pressure_bar:g} 0.0

constraints             = h-bonds
constraint_algorithm    = lincs
lincs_iter              = 1
lincs_order             = 4

pbc                     = xy
wall_r_linpot           = 0.2
ewald-geometry          = 3dc
nwall                   = 2
wall-atomtype           = W W
wall-type               = 12-6
periodic_molecules      = yes

{continuation_block}

{annealing_block}
""",
        encoding="utf-8",
    )


def write_annealing_cycle_mdps(
    directory: Path,
    *,
    pressure_bar: float = 100.0,
    high_temperature_k: float = 1500.0,
    initialize_velocities: bool = False,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for phase_index, (name, dt_ps, duration_ps, start_temperature, end_temperature) in enumerate(ANNEALING_PHASES):
        path = directory / f"{name}.mdp"
        write_annealing_phase_mdp(
            path,
            dt_ps=dt_ps,
            duration_ps=duration_ps,
            start_temperature_k=start_temperature,
            end_temperature_k=end_temperature,
            pressure_bar=pressure_bar,
            high_temperature_k=high_temperature_k,
            initialize_velocities=initialize_velocities and phase_index == 0,
        )
        records.append(
            {
                "name": name,
                "mdp": str(path),
                "dt_fs": dt_ps * 1000.0,
                "duration_ns": duration_ps / 1000.0,
                "start_temperature_k": (
                    high_temperature_k if start_temperature == "high" else start_temperature
                ),
                "end_temperature_k": (
                    high_temperature_k if end_temperature == "high" else end_temperature
                ),
            }
        )
    return records


def _prior_high_temperature_2fs_failure(
    cycle_dir: Path,
    phase_name: str,
) -> str | None:
    """Return auditable evidence that a previous 2 fs attempt was unstable."""

    evidence_patterns = (
        (r"CUDA error #700|cudaErrorIllegalAddress", "cuda_illegal_memory_access"),
        (r"LINCS WARNING", "lincs_instability"),
        (r"not finite|NaN|extremely high", "non_finite_or_extreme_state"),
    )
    candidates = sorted(
        [
            *cycle_dir.glob(f"{phase_name}_segment*_mdrun.stdout"),
            *cycle_dir.glob(f"{phase_name}*.log"),
        ],
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    for path in candidates:
        text = path.read_text(encoding="utf-8", errors="replace")
        for pattern, reason in evidence_patterns:
            if re.search(pattern, text, flags=re.IGNORECASE):
                return f"{reason}:{path.name}"
    return None


def _is_high_temperature_2fs_phase(
    phase: dict[str, Any],
    *,
    high_temperature_k: float,
) -> bool:
    return bool(
        float(phase["dt_fs"]) > 1.0
        and max(
            float(phase["start_temperature_k"]),
            float(phase["end_temperature_k"]),
        )
        >= float(high_temperature_k) - 1.0e-6
    )


def _is_safe_timestep_reduction(
    previous: dict[str, Any],
    current: dict[str, Any],
) -> bool:
    """Allow a failed search to resume after only reducing phase timesteps."""

    previous_base = _normalized_scientific_configuration(
        {key: value for key, value in previous.items() if key != "phase_schedule"}
    )
    current_base = _normalized_scientific_configuration(
        {key: value for key, value in current.items() if key != "phase_schedule"}
    )
    if previous_base != current_base:
        return False
    old_schedule = previous.get("phase_schedule")
    new_schedule = current.get("phase_schedule")
    if not isinstance(old_schedule, list) or not isinstance(new_schedule, list):
        return False
    if len(old_schedule) != len(new_schedule):
        return False
    reduced = False
    for old, new in zip(old_schedule, new_schedule):
        if not isinstance(old, dict) or not isinstance(new, dict):
            return False
        if old.get("name") != new.get("name") or old.get("duration_ns") != new.get("duration_ns"):
            return False
        old_dt = float(old.get("dt_fs", 0.0))
        new_dt = float(new.get("dt_fs", 0.0))
        if new_dt > old_dt or new_dt <= 0.0:
            return False
        reduced = reduced or new_dt < old_dt
    return reduced


def _normalized_scientific_configuration(config: dict[str, Any]) -> dict[str, Any]:
    """Remove executable-discovery session metadata from a run configuration."""

    normalized = {**config}
    # Thread count and executable-discovery details are runtime choices, not
    # physical inputs. They may change while continuing a compatible checkpoint.
    normalized.pop("ntomp", None)
    gromacs = normalized.get("gromacs")
    if isinstance(gromacs, dict):
        normalized["gromacs"] = {
            key: gromacs.get(key)
            for key in ("available", "executable")
        }
    return normalized


def _gro_atom_count(path: Path) -> int:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid GRO file: {path}")
    count = int(lines[1].strip())
    if count <= 0 or len(lines) < count + 3:
        raise ValueError(f"Invalid atom count in GRO file: {path}")
    return count


def _stage_topology_dependencies(source_dir: Path, cycle_dir: Path, topology: Path) -> Path:
    local_top = cycle_dir / "topol.top"
    if not local_top.exists():
        shutil.copy2(topology, local_top)
    for child in source_dir.iterdir():
        target = cycle_dir / child.name
        if child.is_file() and child.suffix == ".itp" and not target.exists():
            shutil.copy2(child, target)
        elif child.is_dir() and child.name.endswith(".ff") and not target.exists():
            target.symlink_to(child.resolve(), target_is_directory=True)
        elif child.is_symlink() and child.name.endswith(".ff") and not target.exists():
            target.symlink_to(child.resolve(), target_is_directory=True)
    return local_top


def _write_energy_csv(path: Path, records: list[dict[str, Any]]) -> None:
    fields = [
        "cycle",
        "role",
        "valid_candidate",
        "potential_energy_kj_mol",
        "energy_per_atom_kj_mol",
        "maximum_force_kj_mol_nm",
        "improvement_kj_mol",
        "tolerance_total_kj_mol",
        "significant_improvement",
        "no_improvement_streak",
        "annealed_structure",
        "annealed_checkpoint",
        "quenched_structure",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            writer.writerow({field: record.get(field, "") for field in fields})


def run_annealing_energy_search(
    source_dir: Path,
    run_dir: Path,
    *,
    topology: Path | None = None,
    seed_gro: Path | None = None,
    seed_cpt: Path | None = None,
    baseline_em_log: Path | None = None,
    baseline_em_gro: Path | None = None,
    completed_cycles: int = 2,
    min_cycles: int = 3,
    max_cycles: int = 10,
    patience: int = 2,
    energy_tolerance_per_atom: float = 0.001,
    pressure_bar: float = 100.0,
    high_temperature_k: float = 1500.0,
    gmx_executable: str | None = None,
    ntomp: int = 8,
    request_gpu: bool = True,
    maxh_per_segment: float = 0.03,
    execute: bool = False,
    start_without_checkpoint: bool = False,
) -> dict[str, Any]:
    source_dir = source_dir.resolve()
    run_dir = run_dir.resolve()
    topology = (topology or source_dir / "topol.top").resolve()
    seed_gro = (seed_gro or source_dir / "formal_annealing.gro").resolve()
    seed_cpt = (
        None
        if start_without_checkpoint
        else (seed_cpt or source_dir / "formal_annealing.cpt").resolve()
    )
    baseline_em_log = (baseline_em_log or source_dir / "formal_post_em.log").resolve()
    baseline_em_gro = (baseline_em_gro or source_dir / "formal_post_em.gro").resolve()
    for required in (
        source_dir,
        topology,
        seed_gro,
        baseline_em_log,
        baseline_em_gro,
    ):
        if not required.exists():
            raise FileNotFoundError(required)
    if seed_cpt is not None and not seed_cpt.exists():
        raise FileNotFoundError(seed_cpt)
    if not (0 <= completed_cycles < max_cycles):
        raise ValueError("Require 0 <= completed_cycles < max_cycles")
    if min_cycles < completed_cycles:
        min_cycles = completed_cycles
    if max_cycles < min_cycles or patience < 1 or energy_tolerance_per_atom < 0.0:
        raise ValueError("Invalid cycle-count, patience, or energy-tolerance settings")

    resolution = resolve_executable("gmx", gmx_executable)
    if not resolution["available"]:
        raise RuntimeError("GROMACS executable could not be resolved")
    resolved_gmx = str(resolution["executable"])
    run_dir.mkdir(parents=True, exist_ok=True)
    atom_count = _gro_atom_count(baseline_em_gro)
    baseline = parse_em_energy(baseline_em_log)
    if not baseline["accepted"]:
        raise RuntimeError(f"Baseline EM is not converged and comparable: {baseline_em_log}")

    configuration = {
        "source_dir": str(source_dir),
        "source_seed_sha256": _sha256(seed_gro),
        "source_checkpoint": str(seed_cpt) if seed_cpt is not None else None,
        "source_checkpoint_sha256": (
            _sha256(seed_cpt) if seed_cpt is not None else None
        ),
        "start_without_checkpoint": bool(start_without_checkpoint),
        "topology": str(topology),
        "topology_sha256": _sha256(topology),
        "baseline_em_log": str(baseline_em_log),
        "baseline_em_gro": str(baseline_em_gro),
        "completed_cycles": completed_cycles,
        "min_cycles": min_cycles,
        "max_cycles": max_cycles,
        "patience": patience,
        "energy_tolerance_per_atom_kj_mol": energy_tolerance_per_atom,
        "pressure_bar": pressure_bar,
        "high_temperature_k": high_temperature_k,
        "phase_schedule": [
            {
                "name": name,
                "dt_fs": dt_ps * 1000.0,
                "duration_ns": duration_ps / 1000.0,
            }
            for name, dt_ps, duration_ps, _start, _end in ANNEALING_PHASES
        ],
        "ntomp": ntomp,
        "request_gpu": request_gpu,
        "maxh_per_segment": maxh_per_segment,
        "gromacs": resolution,
    }
    audit_path = run_dir / "annealing_energy_saturation_audit.json"
    records: list[dict[str, Any]] = []
    if audit_path.is_file():
        existing = read_json(audit_path)
        if existing.get("configuration") != configuration:
            existing_records = [
                row for row in existing.get("cycles", []) if isinstance(row, dict)
            ]
            same_scientific_configuration = bool(
                _normalized_scientific_configuration(
                    existing.get("configuration", {})
                )
                == _normalized_scientific_configuration(configuration)
            )
            safe_reduction = bool(
                existing.get("status") == "failed"
                and all(int(row.get("cycle", 0)) <= completed_cycles for row in existing_records)
                and _is_safe_timestep_reduction(existing.get("configuration", {}), configuration)
            )
            if not (same_scientific_configuration or safe_reduction):
                raise RuntimeError(
                    "Existing annealing-energy search has different configuration; "
                    "use a new --run-dir."
                )
            ntomp_changed = existing.get("configuration", {}).get("ntomp") != (
                configuration.get("ntomp")
            )
            migration_reason = (
                "runtime_resources_changed"
                if same_scientific_configuration and ntomp_changed
                else "runtime_discovery_metadata_changed"
                if same_scientific_configuration
                else "failed_high_temperature_2fs_phase_reduced_to_1fs"
            )
            write_json(
                run_dir / "annealing_configuration_migration_audit.json",
                {
                    "created_at": utc_timestamp(),
                    "reason": migration_reason,
                    "previous_phase_schedule": existing["configuration"]["phase_schedule"],
                    "current_phase_schedule": configuration["phase_schedule"],
                    "previous_gromacs": existing["configuration"].get("gromacs"),
                    "current_gromacs": configuration.get("gromacs"),
                    "previous_gromacs_ntomp": existing["configuration"].get("ntomp"),
                    "current_gromacs_ntomp": configuration.get("ntomp"),
                    "checkpoint_physical_inputs_compatible": bool(
                        same_scientific_configuration
                    ),
                    "completed_cycle_records_preserved": [
                        int(row["cycle"]) for row in existing_records
                    ],
                },
            )
        records = [row for row in existing.get("cycles", []) if isinstance(row, dict)]
        if existing.get("annealing_energy_saturated") and (run_dir / "best_observed_minimum.gro").is_file():
            return existing

    if not records:
        baseline_energy = float(baseline["potential_energy_kj_mol"])
        records.append(
            {
                "cycle": completed_cycles,
                "role": "existing_baseline",
                "valid_candidate": True,
                "potential_energy_kj_mol": baseline_energy,
                "energy_per_atom_kj_mol": baseline_energy / atom_count,
                "maximum_force_kj_mol_nm": baseline["maximum_force_kj_mol_nm"],
                "improvement_kj_mol": 0.0,
                "tolerance_total_kj_mol": energy_tolerance_per_atom * atom_count,
                "significant_improvement": True,
                "no_improvement_streak": 0,
                "annealed_structure": str(seed_gro),
                "annealed_checkpoint": str(seed_cpt) if seed_cpt is not None else None,
                "quenched_structure": str(baseline_em_gro),
                "em_log": str(baseline_em_log),
            }
        )
        shutil.copy2(baseline_em_gro, run_dir / "best_observed_minimum.gro")

    best_record = min(
        (row for row in records if row.get("valid_candidate")),
        key=lambda row: float(row["potential_energy_kj_mol"]),
    )
    best_energy = float(best_record["potential_energy_kj_mol"])
    no_improvement_streak = int(records[-1].get("no_improvement_streak", 0))
    last_cycle = int(records[-1]["cycle"])
    current_seed = (
        Path(str(records[-1]["annealed_structure"])).resolve()
        if last_cycle > completed_cycles
        else seed_gro
    )
    recorded_checkpoint = records[-1].get("annealed_checkpoint")
    current_seed_cpt = (
        Path(str(recorded_checkpoint)).resolve()
        if last_cycle > completed_cycles and recorded_checkpoint
        else seed_cpt
    )

    def write_audit(status: str, saturated: bool, blocker: str | None = None) -> dict[str, Any]:
        payload = {
            "created_at": utc_timestamp(),
            "phase": "adaptive_annealing_energy_search",
            "executed": execute,
            "accepted": saturated,
            "status": status,
            "annealing_energy_saturated": saturated,
            "best_observed_minimum": str(run_dir / "best_observed_minimum.gro"),
            "best_energy_kj_mol": best_energy,
            "best_energy_per_atom_kj_mol": best_energy / atom_count,
            "atom_count": atom_count,
            "no_improvement_streak": no_improvement_streak,
            "configuration": configuration,
            "cycles": records,
            "energy_table": str(run_dir / "annealing_cycle_energy.csv"),
            "blocker": blocker,
        }
        _write_energy_csv(run_dir / "annealing_cycle_energy.csv", records)
        write_json(audit_path, payload)
        return payload

    if not execute:
        plan_dir = run_dir / f"cycle_{last_cycle + 1:02d}"
        plan_dir.mkdir(parents=True, exist_ok=True)
        write_annealing_cycle_mdps(
            plan_dir,
            pressure_bar=pressure_bar,
            high_temperature_k=high_temperature_k,
            initialize_velocities=current_seed_cpt is None,
        )
        _write_formal_em_mdp(plan_dir / "quench_em.mdp")
        return write_audit("planned", False)

    for cycle in range(last_cycle + 1, max_cycles + 1):
        print(f"CrossParGen: starting annealing energy-search cycle {cycle}/{max_cycles}", flush=True)
        cycle_dir = run_dir / f"cycle_{cycle:02d}"
        cycle_dir.mkdir(parents=True, exist_ok=True)
        local_top = _stage_topology_dependencies(source_dir, cycle_dir, topology)
        input_gro = cycle_dir / "input.gro"
        input_cpt = cycle_dir / "input.cpt"
        if not input_gro.exists():
            shutil.copy2(current_seed, input_gro)
        if current_seed_cpt is not None and not input_cpt.exists():
            shutil.copy2(current_seed_cpt, input_cpt)
        phase_plan = write_annealing_cycle_mdps(
            cycle_dir,
            pressure_bar=pressure_bar,
            high_temperature_k=high_temperature_k,
            initialize_velocities=current_seed_cpt is None,
        )
        _write_formal_em_mdp(cycle_dir / "quench_em.mdp")
        provision_gromacs_wall_contract(
            local_top,
            mdp_paths=[
                *(Path(str(row["mdp"])) for row in phase_plan),
                cycle_dir / "quench_em.mdp",
            ],
            require_wall=True,
            audit_path=cycle_dir / "gromacs_wall_contract_audit.json",
            stage=f"adaptive_annealing_cycle_{cycle}",
        )
        phase_audits: list[dict[str, Any]] = []
        phase_coordinates = "input.gro"
        phase_checkpoint = "input.cpt" if current_seed_cpt is not None else None
        for phase in phase_plan:
            phase_name = str(phase["name"])
            fallback_eligible = _is_high_temperature_2fs_phase(
                phase,
                high_temperature_k=high_temperature_k,
            )
            prior_failure = (
                _prior_high_temperature_2fs_failure(cycle_dir, phase_name)
                if fallback_eligible
                else None
            )
            if prior_failure:
                phase_audit: dict[str, Any] = {
                    "success": False,
                    "skipped_repeated_unstable_attempt": True,
                    "failure_evidence": prior_failure,
                }
            else:
                phase_audit = _run_formal_annealing_segmented(
                    cycle_dir,
                    gmx_executable=resolved_gmx,
                    mdp=Path(str(phase["mdp"])).name,
                    coordinates=phase_coordinates,
                    topology=local_top.name,
                    deffnm=phase_name,
                    ntomp=ntomp,
                    request_gpu=request_gpu,
                    maxh_per_segment=maxh_per_segment,
                    state_checkpoint=phase_checkpoint,
                )
            phase_record: dict[str, Any] = {**phase, "execution": phase_audit}
            if not phase_audit.get("success") and fallback_eligible:
                fallback_name = f"{phase_name}_fallback_1fs"
                fallback_mdp = cycle_dir / f"{fallback_name}.mdp"
                write_annealing_phase_mdp(
                    fallback_mdp,
                    dt_ps=0.001,
                    duration_ps=float(phase["duration_ns"]) * 1000.0,
                    start_temperature_k=float(phase["start_temperature_k"]),
                    end_temperature_k=float(phase["end_temperature_k"]),
                    pressure_bar=pressure_bar,
                    high_temperature_k=high_temperature_k,
                )
                fallback_reason = prior_failure or (
                    "two_fs_high_temperature_phase_runtime_failure:"
                    f"mdrun_returncode={phase_audit.get('mdrun_returncode')}"
                )
                write_json(
                    cycle_dir / f"{phase_name}_timestep_fallback_audit.json",
                    {
                        "created_at": utc_timestamp(),
                        "phase": phase_name,
                        "requested_dt_fs": float(phase["dt_fs"]),
                        "effective_dt_fs": 1.0,
                        "temperature_k": [
                            float(phase["start_temperature_k"]),
                            float(phase["end_temperature_k"]),
                        ],
                        "reason": fallback_reason,
                        "action": "restart_same_phase_from_its_input_checkpoint_at_1_fs",
                    },
                )
                print(
                    f"CrossParGen: {phase_name} 2 fs attempt was unstable; "
                    "retrying the same high-temperature phase at 1 fs",
                    flush=True,
                )
                fallback_audit = _run_formal_annealing_segmented(
                    cycle_dir,
                    gmx_executable=resolved_gmx,
                    mdp=fallback_mdp.name,
                    coordinates=phase_coordinates,
                    topology=local_top.name,
                    deffnm=fallback_name,
                    ntomp=ntomp,
                    request_gpu=request_gpu,
                    maxh_per_segment=maxh_per_segment,
                    state_checkpoint=phase_checkpoint,
                )
                phase_record["timestep_fallback"] = {
                    "reason": fallback_reason,
                    "requested_dt_fs": float(phase["dt_fs"]),
                    "effective_dt_fs": 1.0,
                    "execution": fallback_audit,
                }
                phase_audits.append(phase_record)
                if not fallback_audit.get("success"):
                    return write_audit(
                        "failed",
                        False,
                        f"annealing cycle {cycle} phase {phase_name} failed at 2 fs and 1 fs",
                    )
                phase_coordinates = f"{fallback_name}.gro"
                phase_checkpoint = f"{fallback_name}.cpt"
                continue
            phase_audits.append(phase_record)
            if not phase_audit.get("success"):
                return write_audit(
                    "failed", False, f"annealing cycle {cycle} phase {phase_name} failed"
                )
            phase_coordinates = f"{phase_name}.gro"
            phase_checkpoint = f"{phase_name}.cpt"
        final_phase = str(phase_plan[-1]["name"])
        anneal = {
            "success": True,
            "four_phase_variable_timestep_cycle": True,
            "phases": phase_audits,
            "output_gro": str(cycle_dir / f"{final_phase}.gro"),
            "checkpoint": str(cycle_dir / f"{final_phase}.cpt"),
        }
        quench = _run_gmx_grompp_mdrun(
            cycle_dir,
            gmx_executable=resolved_gmx,
            mdp="quench_em.mdp",
            coordinates=f"{final_phase}.gro",
            topology=local_top.name,
            deffnm="quench_em",
            ntomp=ntomp,
            request_gpu=request_gpu,
        )
        energy = parse_em_energy(cycle_dir / "quench_em.log")
        valid = bool(quench.get("success") and energy["accepted"])
        if not valid:
            records.append(
                {
                    "cycle": cycle,
                    "role": "adaptive_cycle",
                    "valid_candidate": False,
                    "annealed_structure": str(cycle_dir / f"{final_phase}.gro"),
                    "annealed_checkpoint": str(cycle_dir / f"{final_phase}.cpt"),
                    "quenched_structure": str(cycle_dir / "quench_em.gro"),
                    "maximum_force_kj_mol_nm": energy.get("maximum_force_kj_mol_nm"),
                    "no_improvement_streak": no_improvement_streak,
                }
            )
            return write_audit("failed", False, f"quench EM for cycle {cycle} failed")

        cycle_energy = float(energy["potential_energy_kj_mol"])
        comparison = classify_energy_improvement(
            cycle_energy,
            best_energy,
            atom_count=atom_count,
            tolerance_per_atom=energy_tolerance_per_atom,
        )
        significant = bool(comparison["significant_improvement"])
        if significant:
            best_energy = cycle_energy
            no_improvement_streak = 0
            shutil.copy2(cycle_dir / "quench_em.gro", run_dir / "best_observed_minimum.gro")
        else:
            no_improvement_streak += 1
        record = {
            "cycle": cycle,
            "role": "adaptive_cycle",
            "valid_candidate": True,
            "potential_energy_kj_mol": cycle_energy,
            "energy_per_atom_kj_mol": cycle_energy / atom_count,
            "maximum_force_kj_mol_nm": energy["maximum_force_kj_mol_nm"],
            **comparison,
            "no_improvement_streak": no_improvement_streak,
            "annealed_structure": str(cycle_dir / f"{final_phase}.gro"),
            "annealed_checkpoint": str(cycle_dir / f"{final_phase}.cpt"),
            "quenched_structure": str(cycle_dir / "quench_em.gro"),
            "em_log": str(cycle_dir / "quench_em.log"),
            "annealing_audit": anneal,
            "quench_em_audit": quench,
        }
        records.append(record)
        current_seed = cycle_dir / f"{final_phase}.gro"
        current_seed_cpt = cycle_dir / f"{final_phase}.cpt"
        print(
            "CrossParGen: cycle "
            f"{cycle} E={cycle_energy:.8g} kJ/mol "
            f"best={best_energy:.8g} significant={significant} "
            f"no_improvement_streak={no_improvement_streak}/{patience}",
            flush=True,
        )
        write_audit("running", False)
        if cycle >= min_cycles and no_improvement_streak >= patience:
            return write_audit("saturated", True)

    return write_audit(
        "max_cycles_reached",
        False,
        "Maximum cycle count reached before the no-improvement patience criterion.",
    )
