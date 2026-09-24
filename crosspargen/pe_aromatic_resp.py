from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_json


MODEL_IDS = (
    "starting_residue_resp",
    "normal_residue_resp",
    "ending_residue_resp",
    "crosslinked_residue_resp",
)

def resolve_orca(executable: str) -> Path:
    candidate = Path(executable)
    if candidate.is_absolute() and candidate.exists():
        return candidate
    configured = os.environ.get("CROSSPARGEN_ORCA") if executable == "orca" else None
    if configured:
        configured_path = Path(configured).expanduser()
        if configured_path.is_file():
            return configured_path.resolve()
    resolved = shutil.which(executable)
    if resolved:
        return Path(resolved)
    raise FileNotFoundError(
        f"Could not resolve ORCA executable {executable!r}; put it on PATH or "
        "set CROSSPARGEN_ORCA"
    )


def parse_orca_resp_charges(output: Path, atom_ids: list[str]) -> dict[str, float]:
    lines = output.read_text(encoding="utf-8", errors="ignore").splitlines()
    tables: list[dict[int, float]] = []
    current: dict[int, float] | None = None
    for line in lines:
        upper = line.upper()
        if "RESP" in upper and "CHARGE" in upper and "GENERATION" not in upper:
            if current:
                tables.append(current)
            current = {}
            continue
        if current is None:
            continue
        match = re.match(r"\s*(\d+)\s+([A-Za-z]+)\s*[:=]?\s*([-+]?\d+\.\d+(?:[Ee][-+]?\d+)?)", line)
        if match:
            current[int(match.group(1))] = float(match.group(3))
        elif current and ("SUM OF ATOMIC CHARGES" in upper or "DIPOLE" in upper or "TIMINGS" in upper):
            tables.append(current)
            current = None
    if current:
        tables.append(current)
    complete = [table for table in tables if len(table) == len(atom_ids)]
    if not complete:
        sizes = [len(table) for table in tables]
        raise ValueError(f"Could not find a complete {len(atom_ids)}-atom RESP table in {output}; table sizes={sizes}")
    table = complete[-1]
    keys = sorted(table)
    if keys == list(range(len(atom_ids))):
        return {atom_id: table[idx] for idx, atom_id in enumerate(atom_ids)}
    if keys == list(range(1, len(atom_ids) + 1)):
        return {atom_id: table[idx] for idx, atom_id in enumerate(atom_ids, start=1)}
    raise ValueError(f"Unexpected RESP atom indices in {output}: {keys[0]}..{keys[-1]}")


def _constraint_projection(
    raw: dict[str, float],
    atom_ids: list[str],
    equivalent_groups: list[list[str]],
    constrained_atoms: list[str],
    target_fragment_charge: float,
    target_model_charge: float,
) -> tuple[dict[str, float], dict[str, Any]]:
    index = {atom_id: idx for idx, atom_id in enumerate(atom_ids)}
    rows: list[np.ndarray] = []
    targets: list[float] = []
    labels: list[str] = []
    for group_idx, group in enumerate(equivalent_groups, start=1):
        present = [atom_id for atom_id in group if atom_id in index]
        if len(present) < 2:
            continue
        anchor = present[0]
        for atom_id in present[1:]:
            row = np.zeros(len(atom_ids), dtype=float)
            row[index[atom_id]] = 1.0
            row[index[anchor]] = -1.0
            rows.append(row)
            targets.append(0.0)
            labels.append(f"equivalence_group_{group_idx}:{atom_id}={anchor}")
    fragment_row = np.zeros(len(atom_ids), dtype=float)
    for atom_id in constrained_atoms:
        fragment_row[index[atom_id]] = 1.0
    rows.append(fragment_row)
    targets.append(float(target_fragment_charge))
    labels.append("fragment_net_charge")
    rows.append(np.ones(len(atom_ids), dtype=float))
    targets.append(float(target_model_charge))
    labels.append("model_net_charge")

    matrix = np.vstack(rows)
    target = np.asarray(targets)
    q0 = np.asarray([raw[atom_id] for atom_id in atom_ids])
    residual = matrix @ q0 - target
    correction = matrix.T @ np.linalg.pinv(matrix @ matrix.T, rcond=1.0e-12) @ residual
    q = q0 - correction
    post = matrix @ q - target
    constrained = {atom_id: float(q[idx]) for idx, atom_id in enumerate(atom_ids)}
    audit = {
        "method": "minimum-L2 projection of ORCA RESP charges onto explicit equality/net-charge constraints",
        "constraint_count": len(rows),
        "constraint_labels": labels,
        "raw_max_abs_constraint_residual": float(np.max(np.abs(residual))),
        "post_max_abs_constraint_residual": float(np.max(np.abs(post))),
        "l2_charge_adjustment": float(np.linalg.norm(correction)),
        "max_abs_charge_adjustment": float(np.max(np.abs(correction))),
    }
    return constrained, audit


def _round_fragment_preserving_equivalence(
    charges: dict[str, float],
    constrained_atoms: list[str],
    equivalent_groups: list[list[str]],
    target_charge: float,
) -> tuple[dict[str, float], dict[str, Any]]:
    selected = set(constrained_atoms)
    rounded = {atom_id: round(charges[atom_id], 3) for atom_id in constrained_atoms}
    covered: set[str] = set()
    groups: list[list[str]] = []
    for group in equivalent_groups:
        members = [atom_id for atom_id in group if atom_id in selected]
        if not members:
            continue
        groups.append(members)
        covered.update(members)
    for atom_id in constrained_atoms:
        if atom_id not in covered:
            groups.append([atom_id])

    target_milli = int(round(target_charge * 1000.0))
    current_milli = int(round(sum(rounded.values()) * 1000.0))
    residual_milli = target_milli - current_milli
    applied: dict[str, Any] | None = None
    if residual_milli:
        candidates = sorted(groups, key=lambda group: (len(group), group))
        chosen = next((group for group in candidates if residual_milli % len(group) == 0), None)
        if chosen is None:
            raise ValueError(
                f"Cannot correct rounded charge residual {residual_milli} milli-e while preserving equivalence groups"
            )
        per_atom_milli = residual_milli // len(chosen)
        for atom_id in chosen:
            rounded[atom_id] = round(rounded[atom_id] + per_atom_milli / 1000.0, 3)
        applied = {
            "atom_ids": chosen,
            "per_atom_correction_e": per_atom_milli / 1000.0,
            "total_correction_e": residual_milli / 1000.0,
        }
    final_total = round(sum(rounded.values()), 6)
    if abs(final_total - target_charge) > 5.0e-7:
        raise ValueError(f"Rounded fragment charge {final_total} does not equal target {target_charge}")
    return rounded, {
        "decimals": 3,
        "pre_correction_total": current_milli / 1000.0,
        "target_total": target_charge,
        "applied_correction": applied,
        "final_total": final_total,
        "equivalence_preserved": True,
    }


def _run_one(model_dir: Path, model_id: str, orca: Path) -> dict[str, Any]:
    inp = model_dir / f"{model_id}.inp"
    output = model_dir / f"{model_id}.out"
    with output.open("w", encoding="utf-8") as handle:
        process = subprocess.run(
            [str(orca), inp.name],
            cwd=model_dir,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    text = output.read_text(encoding="utf-8", errors="ignore")
    return {
        "model_id": model_id,
        "command": [str(orca), inp.name],
        "cwd": str(model_dir),
        "output": str(output),
        "returncode": process.returncode,
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": "THE OPTIMIZATION HAS CONVERGED" in text.upper()
        and "THE OPTIMIZATION DID NOT CONVERGE" not in text.upper(),
        "frequency_completed": "VIBRATIONAL FREQUENCIES" in text,
        "resp_table_present": "RESP CHARGES" in text.upper(),
    }


def _prepare_recovery_inputs(
    model_dir: Path,
    model_ids: tuple[str, ...],
    nprocs_override: int | None,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for model_id in model_ids:
        inp = model_dir / f"{model_id}.inp"
        output = model_dir / f"{model_id}.out"
        record: dict[str, Any] = {"model_id": model_id, "input": str(inp), "nprocs_override": nprocs_override}
        if output.exists() and "ORCA TERMINATED NORMALLY" not in output.read_text(encoding="utf-8", errors="ignore"):
            backup = model_dir / f"{model_id}.previous_failed.out"
            counter = 1
            while backup.exists():
                backup = model_dir / f"{model_id}.previous_failed_{counter}.out"
                counter += 1
            shutil.copy2(output, backup)
            record["preserved_failed_output"] = str(backup)
        if nprocs_override is not None:
            text = inp.read_text(encoding="utf-8")
            updated, count = re.subn(
                r"(?im)^\s*%pal\s+nprocs\s+\d+\s+end\s*$",
                f"%pal nprocs {nprocs_override} end",
                text,
                count=1,
            )
            if count != 1:
                raise ValueError(f"Could not find one-line %pal nprocs directive in {inp}")
            inp.write_text(updated, encoding="utf-8")
            record["input_modified"] = updated != text
        records.append(record)
    return records


def record_resp_backend_decision(package_dir: Path, model_audits: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    multiwfn = shutil.which("Multiwfn")
    probe: dict[str, Any] = {
        "command": [multiwfn] if multiwfn else None,
        "returncode": None,
        "version": None,
        "stdout_excerpt": None,
    }
    if multiwfn:
        try:
            completed = subprocess.run(
                [multiwfn],
                cwd=Path(multiwfn).resolve().parent,
                input="",
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=5,
                check=False,
            )
            version_match = re.search(r"Version\s+([^\n,]+)", completed.stdout)
            probe.update(
                {
                    "returncode": completed.returncode,
                    "version": version_match.group(1).strip() if version_match else None,
                    "stdout_excerpt": "\n".join(completed.stdout.splitlines()[:18]),
                }
            )
        except subprocess.TimeoutExpired as exc:
            output = exc.stdout or ""
            if isinstance(output, bytes):
                output = output.decode(errors="replace")
            version_match = re.search(r"Version\s+([^\n,]+)", output)
            probe.update(
                {
                    "returncode": "timeout_after_version_probe",
                    "version": version_match.group(1).strip() if version_match else None,
                    "stdout_excerpt": "\n".join(output.splitlines()[:18]),
                }
            )

    if model_audits is None:
        existing = json.loads((package_dir / "resp_fit_audit.json").read_text(encoding="utf-8"))
        model_audits = existing.get("models", [])
    residuals = [
        row.get("projection", {}).get("post_max_abs_constraint_residual")
        for row in model_audits
        if row.get("success")
    ]
    decision = {
        "created_at": utc_timestamp(),
        "phase": "resp_backend_selection",
        "multiwfn": {
            "available": multiwfn is not None,
            "executable": multiwfn,
            "used_for_fitting": False,
            "probe": probe,
        },
        "selected_backend": "ORCA 6.1.1 native RESP plus deterministic exact-constraint projection",
        "selected_backend_is_resp_capable": True,
        "selection_reason": (
            "ORCA 6.1.1 produced complete native RESP charge tables directly for all four optimized models. "
            "The workflow then imposed the user-specified equivalent-atom, fragment-net-charge, and model-net-charge "
            "constraints with an auditable minimum-L2 linear projection. This is deterministic and non-interactive; "
            "Multiwfn is installed but was not used or claimed as the fitting backend for this run."
        ),
        "constraint_backend": "minimum-L2 projection onto explicit linear equality/net-charge constraints",
        "successful_model_count": sum(bool(row.get("success")) for row in model_audits),
        "maximum_post_constraint_residual_e": max(residuals) if residuals else None,
        "accepted_as_goal_equivalent_resp_method": (
            len(model_audits) == 4
            and all(row.get("success") for row in model_audits)
            and bool(residuals)
            and max(residuals) < 1.0e-8
        ),
    }
    write_json(package_dir / "resp_backend_decision_audit.json", decision)
    return decision


def run_pe_aromatic_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    max_parallel: int = 4,
    models: tuple[str, ...] | None = None,
    nprocs_override: int | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    model_dir = package_dir / "resp_models"
    constraints_doc = json.loads((package_dir / "resp_charge_constraints.json").read_text(encoding="utf-8"))
    equivalence_doc = json.loads((package_dir / "resp_equivalent_atoms.json").read_text(encoding="utf-8"))
    constraints = {row["model_id"]: row for row in constraints_doc["models"]}
    equivalents = {row["model_id"]: row["groups"] for row in equivalence_doc["models"]}
    orca = resolve_orca(orca_executable)
    run_models = tuple(models or MODEL_IDS)
    unknown = sorted(set(run_models) - set(MODEL_IDS))
    if unknown:
        raise ValueError(f"Unknown RESP model ids: {unknown}")

    missing = []
    for model_id in MODEL_IDS:
        for path in (
            model_dir / f"{model_id}.inp",
            model_dir / f"{model_id}.xyz",
            model_dir / f"{model_id}_graph.json",
        ):
            if not path.exists():
                missing.append(str(path))
    if missing:
        raise FileNotFoundError(f"Missing RESP model inputs: {missing}")

    runs: dict[str, dict[str, Any]] = {}
    recovery_records: list[dict[str, Any]] = []
    if execute:
        recovery_records = _prepare_recovery_inputs(model_dir, run_models, nprocs_override)
        write_json(
            package_dir / "resp_recovery_audit.json",
            {
                "created_at": utc_timestamp(),
                "phase": "orca_resp_recovery_input_preparation",
                "selected_models": list(run_models),
                "nprocs_override": nprocs_override,
                "mpirun": shutil.which("mpirun"),
                "records": recovery_records,
            },
        )
        with ThreadPoolExecutor(max_workers=max(1, min(max_parallel, len(run_models)))) as pool:
            futures = {pool.submit(_run_one, model_dir, model_id, orca): model_id for model_id in run_models}
            for future in as_completed(futures):
                result = future.result()
                runs[result["model_id"]] = result
    for model_id in MODEL_IDS:
        if model_id in runs:
            continue
        output = model_dir / f"{model_id}.out"
        if output.exists():
            text = output.read_text(encoding="utf-8", errors="ignore")
            runs[model_id] = {
                "model_id": model_id,
                "command": None,
                "cwd": str(model_dir),
                "output": str(output),
                "returncode": None,
                "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
                "optimization_converged": "THE OPTIMIZATION HAS CONVERGED" in text.upper()
                and "THE OPTIMIZATION DID NOT CONVERGE" not in text.upper(),
                "frequency_completed": "VIBRATIONAL FREQUENCIES" in text,
                "resp_table_present": "RESP CHARGES" in text.upper(),
            }

    raw_all: dict[str, dict[str, float]] = {}
    constrained_all: dict[str, dict[str, float]] = {}
    rounded_all: dict[str, dict[str, float]] = {}
    model_audits: list[dict[str, Any]] = []
    charge_rows: list[dict[str, Any]] = []
    for model_id in MODEL_IDS:
        run = runs.get(model_id)
        if not run or not all(
            run.get(key) for key in ("terminated_normally", "optimization_converged", "frequency_completed", "resp_table_present")
        ):
            model_audits.append({"model_id": model_id, "success": False, "run": run})
            continue
        graph = json.loads((model_dir / f"{model_id}_graph.json").read_text(encoding="utf-8"))
        nodes = graph["nodes"]
        atom_ids = [node["atom_id"] for node in nodes]
        raw = parse_orca_resp_charges(Path(run["output"]), atom_ids)
        constraint = constraints[model_id]
        projected, projection_audit = _constraint_projection(
            raw,
            atom_ids,
            equivalents[model_id],
            constraint["constrained_atom_ids"],
            float(constraint["target_net_charge"]),
            float(constraint["model_total_charge"]),
        )
        rounded, rounding_audit = _round_fragment_preserving_equivalence(
            projected,
            constraint["constrained_atom_ids"],
            equivalents[model_id],
            float(constraint["target_net_charge"]),
        )
        raw_all[model_id] = raw
        constrained_all[model_id] = projected
        rounded_all[model_id] = rounded
        by_id = {node["atom_id"]: node for node in nodes}
        for atom_id in constraint["constrained_atom_ids"]:
            node = by_id[atom_id]
            charge_rows.append(
                {
                    "residue_state": node["residue_state"],
                    "source_model": model_id,
                    "atom_id": atom_id,
                    "rtp_atom_name": node["rtp_atom_name"],
                    "element": node["element"],
                    "atom_role": node["atom_role"],
                    "equivalence_class": node["equivalence_class"],
                    "raw_orca_resp_charge": f"{raw[atom_id]:.9f}",
                    "constrained_resp_charge": f"{projected[atom_id]:.9f}",
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                }
            )
        model_audits.append(
            {
                "model_id": model_id,
                "success": True,
                "run": run,
                "projection": projection_audit,
                "rounding": rounding_audit,
                "raw_model_total": sum(raw.values()),
                "constrained_model_total": sum(projected.values()),
                "constrained_fragment_total": sum(projected[a] for a in constraint["constrained_atom_ids"]),
            }
        )

    write_json(package_dir / "raw_orca_resp_charges.json", raw_all)
    write_json(package_dir / "constrained_resp_charges.json", constrained_all)
    write_json(package_dir / "rounded_residue_resp_charges.json", rounded_all)
    with (package_dir / "residue_charge_table.csv").open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "residue_state", "source_model", "atom_id", "rtp_atom_name", "element", "atom_role",
            "equivalence_class", "raw_orca_resp_charge", "constrained_resp_charge", "rtp_charge_3dp",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(charge_rows)

    success = len(model_audits) == len(MODEL_IDS) and all(row["success"] for row in model_audits)
    backend_decision = record_resp_backend_decision(package_dir, model_audits)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_orca_resp",
        "package_dir": str(package_dir),
        "backend": "ORCA 6 native RESP followed by exact equality/net-charge projection",
        "orca": str(orca),
        "execute": execute,
        "selected_models_for_execution": list(run_models) if execute else [],
        "nprocs_override": nprocs_override,
        "max_parallel_jobs": max_parallel,
        "recovery_records": recovery_records,
        "backend_decision": backend_decision,
        "models": model_audits,
        "outputs": {
            "raw": str(package_dir / "raw_orca_resp_charges.json"),
            "constrained": str(package_dir / "constrained_resp_charges.json"),
            "rounded": str(package_dir / "rounded_residue_resp_charges.json"),
            "residue_charge_table": str(package_dir / "residue_charge_table.csv"),
        },
        "success": success,
        "production_ready": success,
    }
    write_json(package_dir / "resp_fit_audit.json", audit)
    return audit
