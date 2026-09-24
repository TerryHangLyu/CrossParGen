from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import time
from datetime import datetime, timedelta, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .copolymer_schema import load_copolymer_schema
from .cu_state_resp import (
    _inspect_orca_output as _inspect_staged_orca_output,
    _model_input_paths as _staged_model_input_paths,
    _prepare_inputs as _prepare_staged_inputs,
    _run_one as _run_staged_model,
)
from .pe_aromatic_resp import (
    _constraint_projection,
    _round_fragment_preserving_equivalence,
    parse_orca_resp_charges,
    resolve_orca,
)


MODEL_IDS = (
    "cru_start_resp",
    "cru_normal_resp",
    "cru_end_resp",
    "cru_branch_crosslink_resp",
)


def _parse_frequency_summary(text: str) -> dict[str, Any]:
    values = [
        float(match.group(1))
        for match in re.finditer(
            r"(?m)^\s*\d+\s*:\s*(-?\d+(?:\.\d+)?)\s+cm\*\*-1",
            text,
        )
    ]
    negatives = sorted(value for value in values if value < -1.0e-6)
    significant = [value for value in negatives if value < -20.0]
    return {
        "frequency_count": len(values),
        "minimum_frequency_cm-1": min(values) if values else None,
        "negative_frequencies_cm-1": negatives,
        "significant_imaginary_threshold_cm-1": -20.0,
        "significant_imaginary_frequencies_cm-1": significant,
        "accepted": bool(values) and not significant,
    }


def _inspect_output(model_dir: Path, model_id: str) -> dict[str, Any]:
    output = model_dir / f"{model_id}.out"
    text = output.read_text(encoding="utf-8", errors="ignore")
    version_match = re.search(r"Program Version\s+(\S+)", text)
    start_match = re.search(r"\* Starting time:\s+(.+)$", text, re.MULTILINE)
    elapsed_match = re.search(
        r"TOTAL RUN TIME:\s+(\d+) days\s+(\d+) hours\s+(\d+) minutes\s+"
        r"(\d+) seconds\s+(\d+) msec",
        text,
    )
    started_at = None
    elapsed_seconds = None
    ended_at = None
    if start_match:
        parsed_start = datetime.strptime(
            start_match.group(1).strip(), "%a %b %d %H:%M:%S %Y"
        ).replace(tzinfo=timezone(timedelta(hours=8)))
        started_at = parsed_start.isoformat()
    if elapsed_match:
        days, hours, minutes, seconds, milliseconds = map(
            int, elapsed_match.groups()
        )
        elapsed_seconds = (
            days * 86400
            + hours * 3600
            + minutes * 60
            + seconds
            + milliseconds / 1000.0
        )
    if started_at and elapsed_seconds is not None:
        ended_at = (
            datetime.fromisoformat(started_at) + timedelta(seconds=elapsed_seconds)
        ).isoformat()
    input_text = (model_dir / f"{model_id}.inp").read_text(encoding="utf-8")
    nprocs_match = re.search(r"(?im)^\s*%pal\s+nprocs\s+(\d+)\s+end", input_text)
    maxcore_match = re.search(r"(?im)^\s*%maxcore\s+(\d+)", input_text)
    return {
        "model_id": model_id,
        "cwd": str(model_dir),
        "output": str(output),
        "output_size_bytes": output.stat().st_size,
        "orca_version": version_match.group(1) if version_match else None,
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": (
            "THE OPTIMIZATION HAS CONVERGED" in text.upper()
            and "THE OPTIMIZATION DID NOT CONVERGE" not in text.upper()
        ),
        "frequency_completed": "VIBRATIONAL FREQUENCIES" in text,
        "frequency_summary": _parse_frequency_summary(text),
        "resp_table_present": "RESP CHARGES" in text.upper(),
        "optimized_geometry": str(model_dir / f"{model_id}.xyz"),
        "trajectory": str(model_dir / f"{model_id}_trj.xyz"),
        "resp_point_charge_file": str(model_dir / f"{model_id}.pc_resp"),
        "started_at": started_at,
        "ended_at": ended_at,
        "elapsed_seconds": elapsed_seconds,
        "allocated_processes": int(nprocs_match.group(1)) if nprocs_match else None,
        "maxcore_mb_per_process": int(maxcore_match.group(1))
        if maxcore_match
        else None,
    }


def _run_one(model_dir: Path, model_id: str, orca: Path) -> dict[str, Any]:
    inp = model_dir / f"{model_id}.inp"
    output = model_dir / f"{model_id}.out"
    started_at = utc_timestamp()
    start = time.monotonic()
    with output.open("w", encoding="utf-8") as handle:
        process = subprocess.run(
            [str(orca), inp.name],
            cwd=model_dir,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    result = _inspect_output(model_dir, model_id)
    result.update(
        {
            "command": [str(orca), inp.name],
            "input": str(inp),
            "returncode": process.returncode,
            "started_at": started_at,
            "ended_at": utc_timestamp(),
            "elapsed_seconds": time.monotonic() - start,
        }
    )
    return result


def _prepare_inputs(
    model_dir: Path,
    model_ids: tuple[str, ...],
    nprocs_override: int | None,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for model_id in model_ids:
        inp = model_dir / f"{model_id}.inp"
        output = model_dir / f"{model_id}.out"
        record: dict[str, Any] = {
            "model_id": model_id,
            "input": str(inp),
            "nprocs_override": nprocs_override,
        }
        if output.exists() and "ORCA TERMINATED NORMALLY" not in output.read_text(
            encoding="utf-8", errors="ignore"
        ):
            backup = model_dir / f"{model_id}.previous_failed.out"
            counter = 1
            while backup.exists():
                backup = model_dir / f"{model_id}.previous_failed_{counter}.out"
                counter += 1
            shutil.copy2(output, backup)
            record["preserved_failed_output"] = str(backup)
        text = inp.read_text(encoding="utf-8")
        required = (" RESP ", "%chelpg", "RESPPENALTY HYPERBOLIC")
        missing = [token.strip() for token in required if token not in text]
        if missing:
            raise ValueError(
                f"{inp} is not a native ORCA RESP input; missing directives {missing}"
            )
        if nprocs_override is not None:
            updated, count = re.subn(
                r"(?im)^\s*%pal\s+nprocs\s+\d+\s+end\s*$",
                f"%pal nprocs {nprocs_override} end",
                text,
                count=1,
            )
            if count != 1:
                raise ValueError(f"Could not find one-line %pal directive in {inp}")
            inp.write_text(updated, encoding="utf-8")
            record["input_modified"] = updated != text
        records.append(record)
    return records


def _equivalence_groups(document: dict[str, Any], model_id: str) -> list[list[str]]:
    return [row["atom_ids"] for row in document["models"][model_id]]


def _atom_equivalence_lookup(
    document: dict[str, Any], model_id: str
) -> dict[str, str]:
    result: dict[str, str] = {}
    for row in document["models"][model_id]:
        for atom_id in row["atom_ids"]:
            if atom_id in result:
                raise ValueError(f"{atom_id} occurs in multiple equivalence groups")
            result[atom_id] = row["group_id"]
    return result


def _representative_retained_nodes(
    model_id: str,
    nodes: list[dict[str, Any]],
    expected_crosslinked_states: set[str],
) -> list[dict[str, Any]]:
    retained = [node for node in nodes if node["project_role"] != "resp_cap"]
    if model_id != "cru_branch_crosslink_resp":
        return retained
    selected = [
        node
        for node in retained
        if node["residue_instance_id"] in {"A_CRU_BRANCH", "XL"}
    ]
    states = {node["residue_state"] for node in selected}
    if states != expected_crosslinked_states:
        raise ValueError(
            f"Crosslinked RESP projection did not find branch-A and XLINK states: {states}"
        )
    return selected


def _probe_multiwfn() -> dict[str, Any]:
    executable = shutil.which("Multiwfn")
    return {
        "available": executable is not None,
        "executable": executable,
        "used_for_fitting": False,
        "reason": (
            "ORCA native RESP is selected for deterministic non-interactive fitting; "
            "Multiwfn availability is recorded as an alternative."
        ),
    }


def run_copolymer_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    max_parallel: int = 4,
    models: tuple[str, ...] | None = None,
    nprocs_override: int | None = None,
    allow_optimization_resp_only: tuple[str, ...] = (),
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    schema = load_copolymer_schema(package_dir, write_audit=True)
    model_dir = package_dir / "resp_models"
    constraints_doc = json.loads(
        (package_dir / "resp_charge_constraints.json").read_text(encoding="utf-8")
    )
    equivalence_doc = json.loads(
        (package_dir / "resp_equivalent_atoms.json").read_text(encoding="utf-8")
    )
    model_plan = json.loads(
        (package_dir / "resp_model_plan.json").read_text(encoding="utf-8")
    )
    model_specs = {row["model"]: row for row in model_plan["models"]}
    constraints = {
        row["model_id"]: row for row in constraints_doc["constraints"]
    }
    run_models = tuple(models or MODEL_IDS)
    unknown = sorted(set(run_models) - set(MODEL_IDS))
    if unknown:
        raise ValueError(f"Unknown whole-CRU RESP models: {unknown}")
    unknown_fallback = sorted(set(allow_optimization_resp_only) - set(MODEL_IDS))
    if unknown_fallback:
        raise ValueError(
            f"Unknown optimization/RESP-only fallback models: {unknown_fallback}"
        )
    missing_models = sorted(set(MODEL_IDS) - set(constraints))
    if missing_models:
        raise ValueError(f"Missing charge constraints for {missing_models}")

    missing_paths = [
        str(path)
        for model_id in MODEL_IDS
        for path in (
            *_staged_model_input_paths(model_dir, model_id, model_specs[model_id]),
            Path(model_specs[model_id]["xyz"]),
            model_dir / f"{model_id}_graph.json",
        )
        if not path.exists()
    ]
    if missing_paths:
        raise FileNotFoundError(f"Missing whole-CRU RESP inputs: {missing_paths}")

    orca = resolve_orca(orca_executable)
    preparation = _prepare_staged_inputs(
        model_dir, run_models, nprocs_override, model_specs
    )
    write_json(
        package_dir / "resp_execution_preparation_audit.json",
        {
            "created_at": utc_timestamp(),
            "selected_models": list(run_models),
            "orca": str(orca),
            "nprocs_override": nprocs_override,
            "max_parallel": max_parallel,
            "records": preparation,
        },
    )

    runs: dict[str, dict[str, Any]] = {}
    if execute:
        workers = max(1, min(max_parallel, len(run_models)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(
                    _run_staged_model,
                    model_dir,
                    model_id,
                    orca,
                    model_specs[model_id],
                ): model_id
                for model_id in run_models
            }
            for future in as_completed(futures):
                result = future.result()
                runs[result["model_id"]] = result

    for model_id in MODEL_IDS:
        if model_id in runs:
            continue
        result = _inspect_staged_orca_output(
            model_dir, model_id, model_specs[model_id]
        )
        if result["exists"]:
            result.update(
                {
                    "inputs": [
                        str(path)
                        for path in _staged_model_input_paths(
                            model_dir, model_id, model_specs[model_id]
                        )
                    ],
                    "returncode": 0 if result["terminated_normally"] else None,
                    "execution_record_source": (
                        "reconstructed from preserved ORCA output header, "
                        "normal-termination marker, and total runtime"
                    ),
                }
            )
            runs[model_id] = result

    raw_all: dict[str, dict[str, float]] = {}
    constrained_all: dict[str, dict[str, float]] = {}
    rounded_all: dict[str, dict[str, float]] = {}
    model_audits: list[dict[str, Any]] = []
    charge_rows: list[dict[str, Any]] = []
    fragment_rows: list[dict[str, Any]] = []

    for model_id in MODEL_IDS:
        run = runs.get(model_id)
        required_run_checks = (
            "terminated_normally",
            "optimization_converged",
            "frequency_completed",
            "resp_table_present",
        )
        strict_ok = bool(
            run
            and all(run.get(key) for key in required_run_checks)
            and run["frequency_summary"]["accepted"]
        )
        fallback_ok = bool(
            run
            and model_id in allow_optimization_resp_only
            and run.get("optimization_converged")
            and run.get("resp_table_present")
        )
        if not strict_ok and not fallback_ok:
            model_audits.append(
                {
                    "model_id": model_id,
                    "success": False,
                    "run": run,
                    "failed_checks": [
                        key
                        for key in required_run_checks
                        if not run or not run.get(key)
                    ]
                    + (
                        ["significant_imaginary_frequency"]
                        if run and not run["frequency_summary"]["accepted"]
                        else []
                    ),
                }
            )
            continue
        validation_mode = (
            "strict_opt_freq_resp" if strict_ok else "optimization_resp_only"
        )

        graph = json.loads(
            (model_dir / f"{model_id}_graph.json").read_text(encoding="utf-8")
        )
        nodes = graph["nodes"]
        atom_ids = [node["atom_id"] for node in nodes]
        raw = parse_orca_resp_charges(Path(run["output"]), atom_ids)
        constraint = constraints[model_id]
        groups = _equivalence_groups(equivalence_doc, model_id)
        projected, projection = _constraint_projection(
            raw,
            atom_ids,
            groups,
            constraint["retained_atom_ids"],
            float(constraint["target_charge"]),
            float(constraint.get("model_total_charge", constraint["target_charge"])),
        )
        rounded, rounding = _round_fragment_preserving_equivalence(
            projected,
            constraint["retained_atom_ids"],
            groups,
            float(constraint["target_charge"]),
        )
        raw_all[model_id] = raw
        constrained_all[model_id] = projected
        rounded_all[model_id] = rounded
        equivalence_lookup = _atom_equivalence_lookup(equivalence_doc, model_id)

        expected_crosslinked_states = {
            schema["rtp_to_state"]["CRB"],
            schema["rtp_to_state"]["XLK"],
        }
        for node in _representative_retained_nodes(
            model_id, nodes, expected_crosslinked_states
        ):
            atom_id = node["atom_id"]
            charge_rows.append(
                {
                    "residue_state": node["residue_state"],
                    "residue_instance_id": node["residue_instance_id"],
                    "source_model": model_id,
                    "atom_id": atom_id,
                    "rtp_atom_name": node["local_atom_name"],
                    "element": node["element"],
                    "component_id": node["component_id"],
                    "equivalence_class": equivalence_lookup.get(atom_id, ""),
                    "raw_orca_resp_charge": f"{raw[atom_id]:.9f}",
                    "constrained_resp_charge": f"{projected[atom_id]:.9f}",
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                }
            )

        by_fragment: dict[str, list[str]] = {}
        for node in nodes:
            fragment = (
                "RESP_CAPS"
                if node["project_role"] == "resp_cap"
                else node["residue_instance_id"]
            )
            by_fragment.setdefault(fragment, []).append(node["atom_id"])
        for fragment, members in sorted(by_fragment.items()):
            fragment_rows.append(
                {
                    "model_id": model_id,
                    "fragment": fragment,
                    "atom_count": len(members),
                    "raw_charge": f"{sum(raw[a] for a in members):.9f}",
                    "constrained_charge": f"{sum(projected[a] for a in members):.9f}",
                    "rounded_retained_charge": (
                        f"{sum(rounded[a] for a in members if a in rounded):.3f}"
                    ),
                    "constraint_role": (
                        "excluded_resp_cap"
                        if fragment == "RESP_CAPS"
                        else "retained_product_component"
                    ),
                }
            )

        model_audits.append(
            {
                "model_id": model_id,
                "success": True,
                "validation_mode": validation_mode,
                "frequency_gate_passed": strict_ok,
                "run": run,
                "projection": projection,
                "rounding": rounding,
                "warnings": (
                    []
                    if strict_ok
                    else [
                        "ORCA optimization converged and RESP charges were parsed, "
                        "but the full Opt/Freq/RESP run did not terminate normally "
                        "or did not complete the frequency gate. This model was "
                        "accepted only because it was explicitly listed in "
                        "allow_optimization_resp_only."
                    ]
                ),
                "raw_model_total": sum(raw.values()),
                "constrained_model_total": sum(projected.values()),
                "constrained_retained_total": sum(
                    projected[atom_id]
                    for atom_id in constraint["retained_atom_ids"]
                ),
                "rounded_retained_total": sum(
                    rounded[atom_id] for atom_id in constraint["retained_atom_ids"]
                ),
            }
        )

    write_json(package_dir / "raw_orca_resp_charges.json", raw_all)
    write_json(package_dir / "constrained_resp_charges.json", constrained_all)
    write_json(package_dir / "rounded_residue_resp_charges.json", rounded_all)

    charge_path = package_dir / "residue_charge_table.csv"
    charge_fields = [
        "residue_state",
        "residue_instance_id",
        "source_model",
        "atom_id",
        "rtp_atom_name",
        "element",
        "component_id",
        "equivalence_class",
        "raw_orca_resp_charge",
        "constrained_resp_charge",
        "rtp_charge_3dp",
    ]
    with charge_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=charge_fields)
        writer.writeheader()
        writer.writerows(charge_rows)

    fragment_path = package_dir / "resp_fragment_charge_sums.csv"
    fragment_fields = [
        "model_id",
        "fragment",
        "atom_count",
        "raw_charge",
        "constrained_charge",
        "rounded_retained_charge",
        "constraint_role",
    ]
    with fragment_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fragment_fields)
        writer.writeheader()
        writer.writerows(fragment_rows)

    expected_states = set(schema["state_to_rtp"])
    success = (
        len(model_audits) == len(MODEL_IDS)
        and all(row["success"] for row in model_audits)
        and {row["residue_state"] for row in charge_rows} == expected_states
    )
    residuals = [
        row["projection"]["post_max_abs_constraint_residual"]
        for row in model_audits
        if row["success"]
    ]
    backend = {
        "created_at": utc_timestamp(),
        "selected_backend": (
            "ORCA native hyperbolic RESP plus deterministic minimum-L2 "
            "projection onto graph-equivalence and net-charge constraints"
        ),
        "selected_backend_is_resp_capable": True,
        "multiwfn": _probe_multiwfn(),
        "maximum_post_constraint_residual_e": max(residuals) if residuals else None,
        "accepted": success and max(residuals, default=1.0) < 1.0e-8,
        "frequency_fallback_caveat": (
            "One or more models used optimization_resp_only fallback; their "
            "frequency checks are not treated as passed."
            if any(
                row.get("validation_mode") == "optimization_resp_only"
                for row in model_audits
            )
            else None
        ),
    }
    write_json(package_dir / "resp_backend_decision_audit.json", backend)
    success = bool(success and backend["accepted"])
    rounding_audit = {
        "created_at": utc_timestamp(),
        "charge_decimals": 3,
        "models": [
            {
                "model_id": row["model_id"],
                "success": row["success"],
                "rounding": row.get("rounding"),
                "rounded_retained_total": row.get("rounded_retained_total"),
            }
            for row in model_audits
        ],
        "all_required_models_present": len(model_audits) == len(MODEL_IDS),
        "accepted": success
        and all(
            abs(float(row.get("rounded_retained_total", 1.0))) < 5.0e-7
            for row in model_audits
            if row["success"]
        ),
    }
    write_json(package_dir / "charge_rounding_audit.json", rounding_audit)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "whole_cru_copolymer_orca_resp",
        "package_dir": str(package_dir),
        "execute": execute,
        "orca": str(orca),
        "selected_models_for_execution": list(run_models) if execute else [],
        "nprocs_override": nprocs_override,
        "max_parallel_jobs": max_parallel,
        "allow_optimization_resp_only": list(allow_optimization_resp_only),
        "optimization_resp_only_models_used": [
            row["model_id"]
            for row in model_audits
            if row.get("validation_mode") == "optimization_resp_only"
        ],
        "models": model_audits,
        "backend_decision": backend,
        "representative_residue_charge_rows": len(charge_rows),
        "outputs": {
            "raw": str(package_dir / "raw_orca_resp_charges.json"),
            "constrained": str(package_dir / "constrained_resp_charges.json"),
            "rounded": str(package_dir / "rounded_residue_resp_charges.json"),
            "residue_charge_table": str(charge_path),
            "fragment_charge_sums": str(fragment_path),
        },
        "success": success,
        "production_ready": success
        and not any(
            row.get("validation_mode") == "optimization_resp_only"
            for row in model_audits
        ),
    }
    write_json(
        package_dir / "orca_execution_audit.json",
        {
            "created_at": utc_timestamp(),
            "orca": str(orca),
            "model_count": len(runs),
            "models": list(runs.values()),
            "normal_termination_count": sum(
                bool(row.get("terminated_normally")) for row in runs.values()
            ),
            "all_optimized_frequency_resp_complete": all(
                row.get("terminated_normally")
                and row.get("optimization_converged")
                and row.get("frequency_summary", {}).get("accepted")
                and row.get("resp_table_present")
                for row in runs.values()
            )
            and len(runs) == len(MODEL_IDS),
            "resource_policy": {
                "maximum_parallel_jobs": max_parallel,
                "nprocs_override": nprocs_override,
                "maximum_requested_processes": (
                    max_parallel * nprocs_override
                    if nprocs_override is not None
                    else None
                ),
            },
            "failed_attempts": [
                {
                    "output": str(path),
                    "model_id": path.name.split(".previous_failed", 1)[0],
                    "terminated_normally": "ORCA TERMINATED NORMALLY"
                    in path.read_text(encoding="utf-8", errors="ignore"),
                    "error_stage": (
                        "PROPERTIES"
                        if "error termination in PROPERTIES"
                        in path.read_text(encoding="utf-8", errors="ignore")
                        else "other"
                    ),
                    "parallel_hessian_segfault": (
                        "Caught signal 11"
                        in path.read_text(encoding="utf-8", errors="ignore")
                    ),
                }
                for path in sorted(model_dir.glob("*.previous_failed*.out"))
            ],
        },
    )
    write_json(package_dir / "resp_fit_audit.json", audit)
    return audit
