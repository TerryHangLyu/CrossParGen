from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_csv_rows, write_json
from .cu_state_bonded_coverage import require_cu_state_bonded_coverage
from .pe_aromatic_resp import (
    _constraint_projection,
    _round_fragment_preserving_equivalence,
    parse_orca_resp_charges,
    resolve_orca,
)
from .qm_resp_backend import (
    load_pyscf_raw_resp,
    resolve_qm_python,
    resolve_xtb,
    run_pyscf_resp_model,
    write_qm_runtime_audit,
)


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _model_ids(package_dir: Path) -> tuple[str, ...]:
    plan = _read_json(package_dir / "cu_state_resp_model_plan.json")
    return tuple(row["model"] for row in plan["models"])


def _model_specs(package_dir: Path) -> dict[str, dict[str, Any]]:
    plan = _read_json(package_dir / "cu_state_resp_model_plan.json")
    return {row["model"]: row for row in plan["models"]}


def _model_input_paths(
    model_dir: Path, model_id: str, model_spec: dict[str, Any] | None = None
) -> list[Path]:
    protocol = (model_spec or {}).get("orca_protocol", {})
    if protocol.get("version") == "xpoly_resp_gas_b3lyp_v2":
        return [
            Path(protocol["opt_freq"]["input"]),
            Path(protocol["resp"]["input"]),
        ]
    return [model_dir / f"{model_id}.inp"]


def _node_initial_label(node: dict[str, Any]) -> tuple[str, ...]:
    component = str(node.get("component_id", ""))
    instance = str(node.get("instance_id", ""))
    if component == "resp_cap":
        component_class = "resp_cap"
        match = re.search(r"_CAP(\d+)$", instance)
        side = f"cap{match.group(1)}" if match else "cap"
    elif component == "branching_residue":
        component_class = "branching_residue"
        side = "branch"
    elif component == "crosslinker":
        component_class = "crosslinker"
        side = "xlink"
    elif re.fullmatch(r"CU\d+", component):
        component_class = "ordinary_cu"
        side = "cu"
    else:
        component_class = component
        side = "other"
    return (
        str(node.get("element", "")),
        str(node.get("project_role", "")),
        component_class,
        side,
    )


def _wl_equivalence_groups(graph: dict[str, Any]) -> list[dict[str, Any]]:
    """Suggest chemically equivalent atom groups with conservative graph colors.

    This is an auditable suggestion, not a non-overridable chemistry oracle.  It
    deliberately normalizes A/B branch instance labels so symmetric branch
    halves can be grouped, while retaining element/project/component labels.
    """
    nodes = {node["atom_id"]: node for node in graph["nodes"]}
    mol2_to_atom = {node["mol2_name"]: node["atom_id"] for node in graph["nodes"]}
    adjacency: dict[str, set[str]] = {atom_id: set() for atom_id in nodes}
    for edge in graph["edges"]:
        a = mol2_to_atom[edge["a"]]
        b = mol2_to_atom[edge["b"]]
        adjacency[a].add(b)
        adjacency[b].add(a)

    colors: dict[str, tuple[Any, ...]] = {
        atom_id: _node_initial_label(node) for atom_id, node in nodes.items()
    }
    for _ in range(len(nodes)):
        new_colors = {
            atom_id: (
                colors[atom_id],
                tuple(sorted(colors[neighbor] for neighbor in adjacency[atom_id])),
            )
            for atom_id in nodes
        }
        compressed: dict[tuple[Any, ...], int] = {}
        next_colors: dict[str, tuple[Any, ...]] = {}
        for atom_id, color in new_colors.items():
            compressed.setdefault(color, len(compressed))
            next_colors[atom_id] = (compressed[color],)
        if next_colors == colors:
            break
        colors = next_colors

    grouped: dict[tuple[Any, ...], list[str]] = {}
    for atom_id, color in colors.items():
        grouped.setdefault(color, []).append(atom_id)

    groups: list[dict[str, Any]] = []
    for index, atom_ids in enumerate(
        sorted((sorted(v) for v in grouped.values() if len(v) > 1), key=lambda v: v[0]),
        start=1,
    ):
        labels = [_node_initial_label(nodes[atom_id]) for atom_id in atom_ids]
        groups.append(
            {
                "group_id": f"CU_STATE_EQ{index:03d}",
                "atom_ids": atom_ids,
                "size": len(atom_ids),
                "elements": sorted({nodes[atom_id]["element"] for atom_id in atom_ids}),
                "project_roles": sorted({nodes[atom_id]["project_role"] for atom_id in atom_ids}),
                "initial_labels": sorted({str(label) for label in labels}),
            }
        )
    return groups


def write_cu_state_resp_equivalence(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    model_dir = package_dir / "cu_state_resp_models"
    model_ids = _model_ids(package_dir)
    models: dict[str, list[dict[str, Any]]] = {}
    rows: list[dict[str, Any]] = []
    for model_id in model_ids:
        graph = _read_json(model_dir / f"{model_id}_graph.json")
        groups = _wl_equivalence_groups(graph)
        models[model_id] = groups
        for group in groups:
            rows.append(
                {
                    "model_id": model_id,
                    "group_id": group["group_id"],
                    "size": group["size"],
                    "atom_ids": " ".join(group["atom_ids"]),
                    "elements": " ".join(group["elements"]),
                    "project_roles": " ".join(group["project_roles"]),
                }
            )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_atom_level_resp_equivalence",
        "policy": (
            "Suggested by labelled graph color refinement. Groups are auditable "
            "and user-overridable before production RESP fitting."
        ),
        "granularity": "CU_state",
        "model_count": len(model_ids),
        "models": models,
        "group_count": sum(len(groups) for groups in models.values()),
        "accepted": True,
    }
    write_json(package_dir / "cu_state_resp_equivalent_atoms.json", audit)
    write_csv_rows(package_dir / "cu_state_resp_equivalent_atoms.csv", rows)
    return audit


def _inspect_stage_output(output: Path) -> dict[str, Any]:
    if not output.exists():
        return {
            "output": str(output),
            "exists": False,
            "terminated_normally": False,
            "optimization_converged": False,
            "frequency_completed": False,
            "frequency_summary": {
                "frequency_count": 0,
                "minimum_frequency_cm-1": None,
                "negative_frequencies_cm-1": [],
                "significant_imaginary_threshold_cm-1": -20.0,
                "significant_imaginary_frequencies_cm-1": [],
                "accepted": False,
            },
            "resp_table_present": False,
        }
    text = output.read_text(encoding="utf-8", errors="ignore")
    frequency_values = [
        float(match.group(1))
        for match in re.finditer(
            r"(?m)^\s*\d+\s*:\s*(-?\d+(?:\.\d+)?)\s+cm\*\*-1",
            text,
        )
    ]
    negative_frequencies = sorted(value for value in frequency_values if value < -1.0e-6)
    significant_imaginary = [value for value in negative_frequencies if value < -20.0]
    frequency_summary = {
        "frequency_count": len(frequency_values),
        "minimum_frequency_cm-1": min(frequency_values) if frequency_values else None,
        "negative_frequencies_cm-1": negative_frequencies,
        "significant_imaginary_threshold_cm-1": -20.0,
        "significant_imaginary_frequencies_cm-1": significant_imaginary,
        "accepted": bool(frequency_values) and not significant_imaginary,
    }
    return {
        "output": str(output),
        "exists": True,
        "output_size_bytes": output.stat().st_size,
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": (
            "THE OPTIMIZATION HAS CONVERGED" in text.upper()
            and "THE OPTIMIZATION DID NOT CONVERGE" not in text.upper()
        ),
        "frequency_completed": "VIBRATIONAL FREQUENCIES" in text,
        "frequency_summary": frequency_summary,
        "resp_table_present": "RESP CHARGES" in text.upper(),
    }


def _inspect_orca_output(
    model_dir: Path,
    model_id: str,
    model_spec: dict[str, Any] | None = None,
) -> dict[str, Any]:
    protocol = (model_spec or {}).get("orca_protocol", {})
    if protocol.get("version") != "xpoly_resp_gas_b3lyp_v2":
        result = _inspect_stage_output(model_dir / f"{model_id}.out")
        result["model_id"] = model_id
        result["protocol_version"] = "legacy_single_stage"
        return result

    opt_output = Path(protocol["opt_freq"]["output"])
    resp_output = Path(protocol["resp"]["output"])
    optimized_geometry = Path(protocol["opt_freq"]["optimized_geometry"])
    opt = _inspect_stage_output(opt_output)
    resp = _inspect_stage_output(resp_output)
    return {
        "model_id": model_id,
        "protocol_version": protocol["version"],
        "output": str(resp_output),
        "exists": opt["exists"] or resp["exists"],
        "terminated_normally": bool(
            opt["terminated_normally"] and resp["terminated_normally"]
        ),
        "optimization_converged": opt["optimization_converged"],
        "frequency_completed": opt["frequency_completed"],
        "frequency_summary": opt["frequency_summary"],
        "resp_table_present": resp["resp_table_present"],
        "optimized_geometry": str(optimized_geometry),
        "optimized_geometry_exists": optimized_geometry.exists(),
        "opt_freq_stage": opt,
        "resp_stage": resp,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_model_graph_hash(model_dir: Path, model_id: str) -> str | None:
    """Hash chemistry, atom order and initial geometry without CU-position labels."""
    graph_path = model_dir / f"{model_id}_graph.json"
    if not graph_path.exists():
        return None
    graph = _read_json(graph_path)
    name_to_index = {
        node["mol2_name"]: int(node["atom_index"])
        for node in graph.get("nodes", [])
    }
    nodes = []
    for node in sorted(graph.get("nodes", []), key=lambda row: int(row["atom_index"])):
        nodes.append(
            {
                "atom_index": int(node["atom_index"]),
                "element": node["element"],
                "formal_charge": int(node.get("formal_charge", 0)),
                "positive_aromatic_ring_context": bool(
                    node.get("positive_aromatic_ring_context", False)
                ),
                "local_atom_name": node["local_atom_name"],
                "project_role": node["project_role"],
                "x": float(node["x"]),
                "y": float(node["y"]),
                "z": float(node["z"]),
            }
        )
    edges = []
    for edge in graph.get("edges", []):
        a, b = sorted((name_to_index[edge["a"]], name_to_index[edge["b"]]))
        edges.append({"a": a, "b": b, "order": edge["order"]})
    edges.sort(key=lambda row: (row["a"], row["b"], str(row["order"])))
    payload = json.dumps(
        {"nodes": nodes, "edges": edges}, sort_keys=True, separators=(",", ":")
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _canonical_orca_protocol_hash(path: Path) -> str:
    """Hash chemistry settings while ignoring the number of requested MPI ranks."""
    lines: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if line.lower().startswith("%pal "):
            line = "%pal nprocs <RESOURCE_SETTING> end"
        lines.append(line)
    payload = "\n".join(lines) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def reuse_equivalent_orca_outputs(
    source_package: Path, target_package: Path
) -> dict[str, Any]:
    source_package = source_package.resolve()
    target_package = target_package.resolve()
    source_plan = _read_json(source_package / "cu_state_resp_model_plan.json")
    target_plan = _read_json(target_package / "cu_state_resp_model_plan.json")
    source_by_key = {row["equivalence_key"]: row for row in source_plan["models"]}
    source_dir = source_package / "cu_state_resp_models"
    target_dir = target_package / "cu_state_resp_models"
    records: list[dict[str, Any]] = []
    reused: list[str] = []

    for target in target_plan["models"]:
        model_id = target["model"]
        key = target["equivalence_key"]
        source = source_by_key.get(key)
        record: dict[str, Any] = {
            "target_model": model_id,
            "equivalence_key": key,
            "source_model": source.get("model") if source else None,
            "accepted": False,
        }
        if source is None:
            record["reason"] = "equivalence_key_not_found_in_source"
            records.append(record)
            continue
        source_model = source["model"]
        file_checks: dict[str, Any] = {}
        source_inputs = _model_input_paths(source_dir, source_model, source)
        target_inputs = _model_input_paths(target_dir, model_id, target)
        source_is_v2 = source.get("orca_protocol", {}).get("version") == "xpoly_resp_gas_b3lyp_v2"
        target_is_v2 = target.get("orca_protocol", {}).get("version") == "xpoly_resp_gas_b3lyp_v2"
        source_xyz = Path(source["xyz"]) if source_is_v2 else source_dir / f"{source_model}.xyz"
        target_xyz = Path(target["xyz"]) if target_is_v2 else target_dir / f"{model_id}.xyz"
        xyz_label = "initial_xyz" if source_is_v2 and target_is_v2 else "xyz"
        for label, source_path, target_path in [
            (xyz_label, source_xyz, target_xyz),
            *[
                (f"input_{index}", source_path, target_path)
                for index, (source_path, target_path) in enumerate(
                    zip(source_inputs, target_inputs), start=1
                )
            ],
        ]:
            source_hash = _sha256(source_path)
            target_hash = _sha256(target_path)
            file_checks[label] = {
                "source": str(source_path),
                "target": str(target_path),
                "source_sha256": source_hash,
                "target_sha256": target_hash,
                "match": source_hash == target_hash,
            }
        source_graph_hash = _canonical_model_graph_hash(source_dir, source_model)
        target_graph_hash = _canonical_model_graph_hash(target_dir, model_id)
        if source_graph_hash is not None and target_graph_hash is not None:
            graph_match = source_graph_hash == target_graph_hash
            coordinate_gate = {
                "mode": "immutable_model_graph",
                "source_sha256": source_graph_hash,
                "target_sha256": target_graph_hash,
                "match": graph_match,
            }
        else:
            # Backward-compatible fallback for old packages without graph JSON.
            graph_match = bool(file_checks[xyz_label]["match"])
            coordinate_gate = {
                "mode": "legacy_working_xyz",
                "source_sha256": file_checks[xyz_label]["source_sha256"],
                "target_sha256": file_checks[xyz_label]["target_sha256"],
                "match": graph_match,
            }
        protocol_versions_match = source_is_v2 == target_is_v2
        source_protocol_hash = hashlib.sha256(
            "".join(_canonical_orca_protocol_hash(path) for path in source_inputs).encode()
        ).hexdigest()
        target_protocol_hash = hashlib.sha256(
            "".join(_canonical_orca_protocol_hash(path) for path in target_inputs).encode()
        ).hexdigest()
        protocol_match = protocol_versions_match and source_protocol_hash == target_protocol_hash
        record["model_graph_gate"] = coordinate_gate
        record["orca_protocol_gate"] = {
            "resource_settings_ignored": ["%pal nprocs"],
            "source_sha256": source_protocol_hash,
            "target_sha256": target_protocol_hash,
            "match": protocol_match,
        }
        record["input_files"] = file_checks
        source_run = _inspect_orca_output(source_dir, source_model, source)
        strict_source = all(
            source_run.get(key_name)
            for key_name in (
                "terminated_normally",
                "optimization_converged",
                "frequency_completed",
                "resp_table_present",
            )
        ) and bool(source_run["frequency_summary"]["accepted"])
        record["source_run"] = source_run
        if not graph_match:
            record["reason"] = "immutable_model_graph_mismatch"
        elif not protocol_match:
            record["reason"] = "orca_chemistry_protocol_mismatch"
        elif not strict_source:
            record["reason"] = "source_output_failed_strict_opt_freq_resp_gate"
        else:
            if source_is_v2:
                copy_pairs = [
                    (
                        Path(source["orca_protocol"][stage][field]),
                        Path(target["orca_protocol"][stage][field]),
                    )
                    for stage, field in (
                        ("opt_freq", "output"),
                        ("opt_freq", "optimized_geometry"),
                        ("resp", "output"),
                    )
                ]
            else:
                copy_pairs = [
                    (source_dir / f"{source_model}.out", target_dir / f"{model_id}.out")
                ]
            copied = []
            for source_output, target_output in copy_pairs:
                shutil.copy2(source_output, target_output)
                copied.append(
                    {
                        "source": str(source_output),
                        "target": str(target_output),
                        "source_sha256": _sha256(source_output),
                        "target_sha256": _sha256(target_output),
                    }
                )
            record.update(
                {
                    "accepted": True,
                    "reason": "strict_equivalent_orca_output_reused",
                    "copied_outputs": copied,
                    "source_output_sha256": copied[-1]["source_sha256"],
                    "target_output_sha256": copied[-1]["target_sha256"],
                }
            )
            reused.append(model_id)
        records.append(record)

    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_equivalent_orca_output_reuse",
        "source_package": str(source_package),
        "target_package": str(target_package),
        "target_model_count": len(target_plan["models"]),
        "reused_model_count": len(reused),
        "reused_models": reused,
        "records": records,
        "accepted": len(reused) == len(target_plan["models"]),
    }
    write_json(target_package / "cu_state_resp_reuse_audit.json", audit)
    return audit


def reuse_constrained_resp_charges_by_source_atom(
    source_package: Path, target_package: Path
) -> dict[str, Any]:
    """Migrate an audited RESP table across force-field atom renaming.

    CU-state generation preserves ``source_atom`` identifiers even when a new
    backend assigns different RTP atom names.  Reuse is accepted only for a
    complete one-to-one state/source-atom mapping with matching elements and
    formal charges.  No force-field atom type or bonded parameter is copied.
    """
    source_package = source_package.resolve()
    target_package = target_package.resolve()
    source_audit_path = source_package / "cu_state_resp_fit_audit.json"
    source_charge_path = source_package / "cu_state_residue_charge_table.csv"
    source_projection_path = source_package / "cu_state_projected_atom_types.csv"
    target_generic_projection_path = (
        target_package / "cu_state_projected_atom_types.csv"
    )
    backend_projection_candidates = sorted(
        target_package.glob("*/crosslinked_atom_projection.csv")
    )
    if len(backend_projection_candidates) > 1:
        raise ValueError(
            "Multiple backend crosslinked atom projections found: "
            f"{backend_projection_candidates}"
        )
    target_projection_path = (
        backend_projection_candidates[0]
        if backend_projection_candidates
        else target_generic_projection_path
    )
    required = (
        source_audit_path,
        source_charge_path,
        source_projection_path,
        target_generic_projection_path,
        target_projection_path,
    )
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing RESP reuse inputs: {missing}")

    source_audit = _read_json(source_audit_path)
    source_models = source_audit.get("models", [])
    strict_source_models = bool(source_models) and all(
        row.get("success") is True
        and row.get("run", {}).get("terminated_normally") is True
        and row.get("run", {}).get("optimization_converged") is True
        and row.get("run", {}).get("frequency_completed") is True
        and row.get("run", {}).get("frequency_summary", {}).get("accepted") is True
        and row.get("run", {}).get("resp_table_present") is True
        for row in source_models
    )
    source_ready = bool(
        source_audit.get("success") is True
        and source_audit.get("production_ready") is True
        and int(source_audit.get("uncovered_projected_atom_count", -1)) == 0
        and strict_source_models
    )
    if not source_ready:
        raise ValueError(
            "Source package does not contain a complete, strict, production-ready "
            "QM RESP result"
        )

    source_projection = _read_csv(source_projection_path)
    target_generic_projection = _read_csv(target_generic_projection_path)
    target_projection = _read_csv(target_projection_path)
    source_charges = _read_csv(source_charge_path)

    def unique_index(
        rows: list[dict[str, str]], fields: tuple[str, ...], label: str
    ) -> dict[tuple[str, ...], dict[str, str]]:
        index: dict[tuple[str, ...], dict[str, str]] = {}
        for row in rows:
            key = tuple(str(row[field]) for field in fields)
            if key in index:
                prior = index[key]
                identity_fields = (
                    "source_atom",
                    "rtp_atom_name",
                    "element",
                    "formal_charge",
                )
                conflicts = {
                    field: (prior.get(field), row.get(field))
                    for field in identity_fields
                    if str(prior.get(field, "")) != str(row.get(field, ""))
                }
                if conflicts:
                    raise ValueError(
                        f"Conflicting duplicate {label} key {key}: {conflicts}"
                    )
                continue
            index[key] = row
        return index

    source_by_state_name = unique_index(
        source_projection, ("target_state", "rtp_atom_name"), "source projection"
    )
    target_generic_by_state_source = unique_index(
        target_generic_projection,
        ("target_state", "source_atom"),
        "target generic projection",
    )
    if backend_projection_candidates:
        for row in target_projection:
            key = (str(row["state"]), str(row["source_atom"]))
            generic = target_generic_by_state_source.get(key)
            if generic is None:
                raise ValueError(
                    f"Backend atom has no target generic projection: {key}"
                )
            row.setdefault("formal_charge", str(generic["formal_charge"]))
            row.setdefault("target_state", str(row["state"]))
    target_by_state_source = unique_index(
        target_projection, ("target_state", "source_atom"), "target projection"
    )

    migrated: list[dict[str, str]] = []
    mapping_rows: list[dict[str, str]] = []
    consumed_target_keys: set[tuple[str, str]] = set()
    for charge in source_charges:
        source_key = (str(charge["target_state"]), str(charge["rtp_atom_name"]))
        source_atom = source_by_state_name.get(source_key)
        if source_atom is None:
            raise ValueError(f"RESP row has no source atom projection: {source_key}")
        target_key = (source_key[0], str(source_atom["source_atom"]))
        target_atom = target_by_state_source.get(target_key)
        if target_atom is None:
            raise ValueError(f"No target atom for stable chemical identity: {target_key}")
        if target_key in consumed_target_keys:
            raise ValueError(f"Multiple RESP rows map to target atom: {target_key}")
        consumed_target_keys.add(target_key)
        for field in ("element", "formal_charge"):
            if str(source_atom.get(field, "")) != str(target_atom.get(field, "")):
                raise ValueError(
                    f"Chemical identity mismatch for {target_key}: {field} "
                    f"{source_atom.get(field)} != {target_atom.get(field)}"
                )
        target_name = str(target_atom["rtp_atom_name"])
        migrated.append(
            {
                **charge,
                "target_state": target_key[0],
                "rtp_atom_name": target_name,
                "atom_id": target_key[1],
                "element": str(target_atom["element"]),
                "charge_source": "reused_audited_constrained_resp_by_source_atom",
            }
        )
        mapping_rows.append(
            {
                "target_state": target_key[0],
                "source_atom": target_key[1],
                "source_rtp_atom_name": source_key[1],
                "target_rtp_atom_name": target_name,
                "element": str(target_atom["element"]),
                "formal_charge": str(target_atom["formal_charge"]),
                "rtp_charge_3dp": str(charge["rtp_charge_3dp"]),
            }
        )

    target_keys = set(target_by_state_source)
    uncovered = sorted(target_keys - consumed_target_keys)
    extra = sorted(consumed_target_keys - target_keys)
    if uncovered or extra or len(migrated) != len(target_by_state_source):
        raise ValueError(
            "RESP source-atom migration is not one-to-one: "
            f"migrated={len(migrated)} target={len(target_by_state_source)} "
            f"uncovered={uncovered[:10]} extra={extra[:10]}"
        )

    state_totals: dict[str, float] = {}
    for row in migrated:
        state = row["target_state"]
        state_totals[state] = state_totals.get(state, 0.0) + float(
            row["rtp_charge_3dp"]
        )
    target_charge_path = target_package / "cu_state_residue_charge_table.csv"
    mapping_path = target_package / "cu_state_resp_charge_reuse_mapping.csv"
    write_csv_rows(target_charge_path, migrated)
    write_csv_rows(mapping_path, mapping_rows)

    source_outputs = []
    for model in source_models:
        output = Path(model["run"]["output"])
        source_outputs.append(
            {
                "model_id": model["model_id"],
                "path": str(output),
                "exists": output.is_file(),
                "sha256": _sha256(output) if output.is_file() else None,
            }
        )
    if not all(row["exists"] for row in source_outputs):
        raise FileNotFoundError("One or more audited source QM outputs are missing")

    reuse_audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_constrained_resp_charge_reuse",
        "accepted": True,
        "source_package": str(source_package),
        "target_package": str(target_package),
        "mapping_key": ["target_state", "source_atom"],
        "source_charge_row_count": len(source_charges),
        "target_projection_raw_row_count": len(target_projection),
        "target_projection_unique_atom_count": len(target_by_state_source),
        "target_projection": str(target_projection_path),
        "migrated_charge_row_count": len(migrated),
        "uncovered_target_atoms": [],
        "state_charge_totals": state_totals,
        "source_resp_audit": str(source_audit_path),
        "source_resp_audit_sha256": _sha256(source_audit_path),
        "source_charge_table_sha256": _sha256(source_charge_path),
        "source_qm_outputs": source_outputs,
        "mapping_csv": str(mapping_path),
        "forcefield_parameters_reused": False,
        "caveat": (
            "Only audited constrained RESP charges were migrated. Atom types, "
            "LJ terms, and bonded parameters remain those of the target backend."
        ),
    }
    reuse_audit_path = target_package / "cu_state_resp_charge_reuse_audit.json"
    write_json(reuse_audit_path, reuse_audit)
    target_audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_reused_qm_resp",
        "execute": False,
        "validated_source_execution_reuse": True,
        "success": True,
        "production_ready": True,
        "charge_row_count": len(migrated),
        "uncovered_projected_atom_count": 0,
        "maximum_post_constraint_residual_e": source_audit.get(
            "maximum_post_constraint_residual_e"
        ),
        "source_package": str(source_package),
        "source_resp_phase": source_audit.get("phase"),
        "source_models_strictly_validated": True,
        "charge_reuse_audit": str(reuse_audit_path),
        "outputs": {
            "residue_charge_table": str(target_charge_path),
            "charge_mapping": str(mapping_path),
        },
    }
    write_json(target_package / "cu_state_resp_fit_audit.json", target_audit)
    return reuse_audit


def _prepare_inputs(
    model_dir: Path,
    model_ids: tuple[str, ...],
    nprocs_override: int | None,
    model_specs: dict[str, dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for model_id in model_ids:
        inputs = _model_input_paths(
            model_dir, model_id, (model_specs or {}).get(model_id)
        )
        for inp in inputs:
            if not inp.exists():
                raise FileNotFoundError(f"Missing ORCA input: {inp}")
        record: dict[str, Any] = {
            "model_id": model_id,
            "inputs": [str(path) for path in inputs],
            "nprocs_override": nprocs_override,
        }
        if nprocs_override is not None:
            modified: list[str] = []
            for inp in inputs:
                text = inp.read_text(encoding="utf-8")
                updated, count = re.subn(
                    r"(?im)^\s*%pal\s+nprocs\s+\d+\s+end\s*$",
                    f"%pal nprocs {nprocs_override} end",
                    text,
                    count=1,
                )
                if count != 1:
                    raise ValueError(f"Could not find one-line %pal directive in {inp}")
                inp.write_text(updated, encoding="utf-8")
                if updated != text:
                    modified.append(str(inp))
            record["modified_inputs"] = modified
        records.append(record)
    return records


def _input_nprocs(inp: Path) -> int:
    match = re.search(
        r"(?im)^\s*%pal\s+nprocs\s+(\d+)\s+end\s*$",
        inp.read_text(encoding="utf-8"),
    )
    return int(match.group(1)) if match else 1


def _orca_parallel_preflight(
    model_dir: Path,
    model_ids: tuple[str, ...],
    nprocs_override: int | None,
    model_specs: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Fail before ORCA submission when its MPI launcher is unavailable."""
    input_nprocs = {
        model_id: max(
            _input_nprocs(path)
            for path in _model_input_paths(
                model_dir, model_id, (model_specs or {}).get(model_id)
            )
        )
        for model_id in model_ids
    }
    requested = int(
        nprocs_override
        if nprocs_override is not None
        else max(input_nprocs.values(), default=1)
    )
    mpirun = shutil.which("mpirun") if requested > 1 else None
    audit = {
        "requested_nprocs": requested,
        "input_nprocs": input_nprocs,
        "nprocs_override": nprocs_override,
        "parallel_requested": requested > 1,
        "mpirun": mpirun,
        "accepted": requested <= 1 or mpirun is not None,
    }
    if not audit["accepted"]:
        raise RuntimeError(
            "Parallel ORCA execution requested but mpirun is not available. "
            "Load the ORCA-compatible MPI runtime first; on this machine use "
            "`module load OpenMPI/4.1.6-GCC-13.2.0`."
        )
    return audit


def _run_orca_input(orca: Path, inp: Path, output: Path, model_dir: Path) -> dict[str, Any]:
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
    return {
        "command": [str(orca), inp.name],
        "cwd": str(model_dir),
        "returncode": process.returncode,
        "elapsed_seconds": time.monotonic() - start,
        "output": str(output),
    }


def _orca_input_without_frequency(text: str) -> str:
    """Remove the ORCA Freq keyword without changing any other protocol setting."""
    lines: list[str] = []
    for line in text.splitlines(keepends=True):
        if line.lstrip().startswith("!"):
            line = re.sub(r"(?i)(?<!\S)freq(?!\S)", "", line)
            line = re.sub(r"[ \t]{2,}", " ", line)
        lines.append(line)
    return "".join(lines)


def _run_orca_input_with_frequency_policy(
    orca: Path,
    inp: Path,
    output: Path,
    model_dir: Path,
    *,
    run_frequency: bool,
) -> dict[str, Any]:
    """Run ORCA while preserving the generated input stored in the package."""
    original = inp.read_text(encoding="utf-8")
    modified = False
    if not run_frequency:
        updated = _orca_input_without_frequency(original)
        modified = updated != original
        if modified:
            inp.write_text(updated, encoding="utf-8")
    try:
        result = _run_orca_input(orca, inp, output, model_dir)
    finally:
        if modified:
            inp.write_text(original, encoding="utf-8")
    result["frequency_requested"] = run_frequency
    result["frequency_keyword_temporarily_removed"] = modified
    return result


def _run_one(
    model_dir: Path,
    model_id: str,
    orca: Path,
    model_spec: dict[str, Any] | None = None,
    run_frequency: bool = True,
) -> dict[str, Any]:
    protocol = (model_spec or {}).get("orca_protocol", {})
    if protocol.get("version") != "xpoly_resp_gas_b3lyp_v2":
        inp = model_dir / f"{model_id}.inp"
        command = _run_orca_input_with_frequency_policy(
            orca, inp, model_dir / f"{model_id}.out", model_dir,
            run_frequency=run_frequency,
        )
        result = _inspect_orca_output(model_dir, model_id, model_spec)
        result["frequency_requested"] = run_frequency
        result.update(command)
        return result

    commands: list[dict[str, Any]] = []
    current = _inspect_orca_output(model_dir, model_id, model_spec)
    opt_ready = bool(
        current["opt_freq_stage"]["terminated_normally"]
        and current["optimization_converged"]
        and (
            not run_frequency
            or (
                current["frequency_completed"]
                and current["frequency_summary"]["accepted"]
            )
        )
        and current["optimized_geometry_exists"]
    )
    if not opt_ready:
        commands.append(
            _run_orca_input_with_frequency_policy(
                orca,
                Path(protocol["opt_freq"]["input"]),
                Path(protocol["opt_freq"]["output"]),
                model_dir,
                run_frequency=run_frequency,
            )
        )
        current = _inspect_orca_output(model_dir, model_id, model_spec)
        opt_ready = bool(
            current["opt_freq_stage"]["terminated_normally"]
            and current["optimization_converged"]
            and (
                not run_frequency
                or (
                    current["frequency_completed"]
                    and current["frequency_summary"]["accepted"]
                )
            )
            and current["optimized_geometry_exists"]
        )
    if opt_ready and not (
        current["resp_stage"]["terminated_normally"]
        and current["resp_table_present"]
    ):
        commands.append(
            _run_orca_input(
                orca,
                Path(protocol["resp"]["input"]),
                Path(protocol["resp"]["output"]),
                model_dir,
            )
        )
    result = _inspect_orca_output(model_dir, model_id, model_spec)
    result["frequency_requested"] = run_frequency
    result["commands"] = commands
    result["elapsed_seconds"] = sum(row["elapsed_seconds"] for row in commands)
    return result


def _equivalence_groups(document: dict[str, Any], model_id: str) -> list[list[str]]:
    return [row["atom_ids"] for row in document["models"].get(model_id, [])]


def _target_states_for_retained_node(node: dict[str, Any]) -> list[str]:
    atom_id = str(node["atom_id"])
    residue_state = str(node.get("residue_state", ""))
    if re.fullmatch(r"CU\d+_(?:START|NORMAL|END)", residue_state):
        return [residue_state]
    if atom_id.startswith("CU"):
        cu_index = int(atom_id.split("_", 1)[0][2:])
        return [f"CU{cu_index}_NORMAL"]
    if atom_id.startswith("A_BRANCH_") or atom_id.startswith("B_BRANCH_"):
        return ["BRANCH_TEMPLATE"]
    if atom_id.startswith("XL_"):
        return ["XLINK"]
    return []


def _atom_suffix(atom_id: str) -> str:
    if atom_id.startswith("CAP_START_"):
        return "CAP_START_" + atom_id.split("CAP_START_", 1)[1]
    if atom_id.startswith("CAP_END_"):
        return "CAP_END_" + atom_id.split("CAP_END_", 1)[1]
    if atom_id.startswith("CU") and "_CU_" in atom_id:
        return atom_id.split("_CU_", 1)[1]
    if atom_id.startswith("A_BRANCH_") or atom_id.startswith("B_BRANCH_"):
        return atom_id.split("_BRANCH_", 1)[1]
    if atom_id.startswith("XL_"):
        return atom_id.split("XL_", 1)[1]
    return atom_id.rsplit("_", 1)[-1]


def _source_suffix(source_atom: str) -> str:
    if "_CAP_START_" in source_atom:
        return "CAP_START_" + source_atom.split("_CAP_START_", 1)[1]
    if "_CAP_END_" in source_atom:
        return "CAP_END_" + source_atom.split("_CAP_END_", 1)[1]
    physical_end = re.search(
        r"_CU\d+_((?:START|END)_[A-Za-z]\d+_[A-Za-z]\d+)$", source_atom
    )
    if physical_end:
        return physical_end.group(1)
    return source_atom.rsplit("_", 1)[-1]


def _state_expansion(package_dir: Path) -> dict[str, list[str]]:
    rows = _read_csv(package_dir / "resp_equivalence_audit.csv")
    projected_rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv")
    states_by_cu: dict[int, set[str]] = {}
    for row in projected_rows:
        if row.get("cu_index", "") == "":
            continue
        states_by_cu.setdefault(int(row["cu_index"]), set()).add(row["target_state"])
    branch_states = sorted(
        {f"CU{int(row['cu_index'])}_BRANCH" for row in rows if row["state_type"] == "branch_crosslink_product"}
    )
    expansion_sets: dict[str, set[str]] = {}
    for row in rows:
        state_type = row["state_type"]
        if state_type == "branch_crosslink_product":
            continue
        cu_index = int(row["cu_index"])
        available = states_by_cu.get(cu_index, {f"CU{cu_index}_NORMAL"})
        if state_type == "ordinary":
            selected = {state for state in available if state.endswith("_NORMAL")}
        elif state_type == "starting":
            selected = {row.get("target_state") or f"CU{cu_index}_START"}
        elif state_type == "ending":
            selected = {row.get("target_state") or f"CU{cu_index}_END"}
        else:
            selected = set()
        expansion_sets.setdefault(row["model_id"], set()).update(selected)
    expansion = {model: sorted(states) for model, states in expansion_sets.items()}
    expansion["BRANCH_TEMPLATE"] = branch_states
    return expansion


def _projection_name_lookup(package_dir: Path) -> dict[tuple[str, str, str], str]:
    """Map RESP graph atom suffixes to concrete CU-state RTP atom names."""
    projected_rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv")
    equiv_rows = _read_csv(package_dir / "resp_equivalence_audit.csv")
    ordinary_model_by_cu_and_kind = {
        (int(row["cu_index"]), row["state_type"]): row["model_id"]
        for row in equiv_rows
        if row["state_type"] in {"ordinary", "starting", "ending"}
    }
    lookup: dict[tuple[str, str, str], str] = {}
    for row in projected_rows:
        suffix = _source_suffix(row["source_atom"])
        state = row["target_state"]
        if state == "XLINK":
            key = ("XLINK", state, suffix)
        elif state.endswith("_BRANCH"):
            key = ("BRANCH_TEMPLATE", state, suffix)
        else:
            state_type = (
                "starting"
                if state.endswith("_START")
                else "ending"
                if state.endswith("_END")
                else "ordinary"
            )
            model_id = ordinary_model_by_cu_and_kind.get(
                (int(row["cu_index"]), state_type)
            )
            if model_id is None:
                continue
            key = (model_id, state, suffix)
        previous = lookup.get(key)
        if previous is not None and previous != row["rtp_atom_name"]:
            raise ValueError(f"Conflicting RESP projection name lookup for {key}: {previous} vs {row['rtp_atom_name']}")
        lookup[key] = row["rtp_atom_name"]
    return lookup


def _terminal_hydrogen_stem(source_atom: str) -> str | None:
    local = source_atom.rsplit("_", 1)[-1]
    match = re.fullmatch(r"HC(\d+)(\d)", local)
    if not match:
        return None
    prefix = source_atom.rsplit("_", 1)[0]
    return f"{prefix}_HC{match.group(1)}"


def _terminal_hydrogen_heavy_source(source_atom: str) -> str | None:
    local = source_atom.rsplit("_", 1)[-1]
    match = re.fullmatch(r"HC(\d+)(\d)", local)
    if not match:
        return None
    prefix = source_atom.rsplit("_", 1)[0]
    heavy_prefix = re.sub(r"(^|_)H($|_)", r"\1C\2", prefix, count=1)
    return f"{heavy_prefix}_C{match.group(1)}"


def _complete_terminal_hydrogen_charge_rows(
    package_dir: Path,
    charge_rows: list[dict[str, Any]],
    projected_rows: list[dict[str, str]],
) -> dict[str, Any]:
    """Fill start/end extra H atoms that are absent from compact CU RESP models.

    Compact `resp_cap-CU-resp_cap` models may not contain terminal hydrogens
    introduced by `starting_cap=H` or `ending_cap=H`.  Rather than making the
    entire terminal residue fall back to reference RTP charges, assign the
    missing terminal H the average charge of already-covered hydrogens attached
    to the same terminal heavy atom and compensate that exact rounded charge on
    the heavy atom.  This keeps the residue net-charge constraint unchanged and
    writes an explicit audit.
    """

    row_lookup = {
        (row["target_state"], row["rtp_atom_name"]): row
        for row in charge_rows
    }
    projected_by_key = {
        (row["target_state"], row["rtp_atom_name"]): row
        for row in projected_rows
    }
    projected_by_source = {
        (row["target_state"], row["source_atom"]): row
        for row in projected_rows
    }
    rows_by_state = {}
    for row in projected_rows:
        rows_by_state.setdefault(row["target_state"], []).append(row)

    additions: list[dict[str, Any]] = []
    adjustments: list[dict[str, Any]] = []
    existing_keys = set(row_lookup)
    missing = [
        row
        for row in projected_rows
        if (row["target_state"], row["rtp_atom_name"]) not in existing_keys
    ]
    for missing_row in missing:
        state = missing_row["target_state"]
        if missing_row.get("element") != "H" or not (state.endswith("_START") or state.endswith("_END")):
            continue
        stem = _terminal_hydrogen_stem(missing_row["source_atom"])
        heavy_source = _terminal_hydrogen_heavy_source(missing_row["source_atom"])
        if stem is None or heavy_source is None:
            continue
        candidate_charges: list[float] = []
        candidate_atoms: list[str] = []
        for candidate in rows_by_state.get(state, []):
            if candidate.get("element") != "H":
                continue
            if _terminal_hydrogen_stem(candidate["source_atom"]) != stem:
                continue
            existing = row_lookup.get((state, candidate["rtp_atom_name"]))
            if existing is None:
                continue
            candidate_charges.append(float(existing["rtp_charge_3dp"]))
            candidate_atoms.append(candidate["rtp_atom_name"])
        heavy_projected = projected_by_source.get((state, heavy_source))
        heavy_row = (
            row_lookup.get((state, heavy_projected["rtp_atom_name"]))
            if heavy_projected is not None
            else None
        )
        if not candidate_charges or heavy_row is None:
            continue
        assigned = round(sum(candidate_charges) / len(candidate_charges), 3)
        old_heavy = float(heavy_row["rtp_charge_3dp"])
        new_heavy = round(old_heavy - assigned, 3)
        heavy_row["rtp_charge_3dp"] = f"{new_heavy:.3f}"
        heavy_row["charge_source"] = (
            str(heavy_row.get("charge_source", ""))
            + "_terminal_extra_hydrogen_balance_adjusted"
        )
        add_row = {
            "model_id": "terminal_state_charge_completion",
            "target_state": state,
            "rtp_atom_name": missing_row["rtp_atom_name"],
            "atom_id": missing_row["source_atom"],
            "element": missing_row["element"],
            "project_role": "terminal_extra_hydrogen",
            "rtp_charge_3dp": f"{assigned:.3f}",
            "raw_orca_resp_charge": "",
            "constrained_resp_charge": "",
            "charge_source": "terminal_extra_hydrogen_equivalent_existing_resp_charge",
        }
        charge_rows.append(add_row)
        row_lookup[(state, missing_row["rtp_atom_name"])] = add_row
        additions.append(add_row)
        adjustments.append(
            {
                "target_state": state,
                "missing_hydrogen": missing_row["rtp_atom_name"],
                "missing_source_atom": missing_row["source_atom"],
                "assigned_charge": assigned,
                "equivalent_existing_hydrogens": candidate_atoms,
                "adjusted_heavy_atom": heavy_projected["rtp_atom_name"],
                "adjusted_heavy_source_atom": heavy_source,
                "old_heavy_charge": old_heavy,
                "new_heavy_charge": new_heavy,
                "net_charge_delta_after_adjustment": round(assigned + new_heavy - old_heavy, 6),
            }
        )

    state_totals: dict[str, float] = {}
    for row in charge_rows:
        state_totals[row["target_state"]] = state_totals.get(row["target_state"], 0.0) + float(row["rtp_charge_3dp"])

    audit = {
        "created_at": utc_timestamp(),
        "phase": "terminal_extra_hydrogen_resp_completion",
        "policy": (
            "Only terminal start/end hydrogens absent from compact CU-state RESP "
            "models are completed. The missing H receives the average rounded "
            "RESP charge of already-covered hydrogens on the same terminal heavy "
            "atom; that heavy atom is adjusted by the opposite charge to preserve "
            "the state net charge."
        ),
        "addition_count": len(additions),
        "adjustment_count": len(adjustments),
        "additions": additions,
        "adjustments": adjustments,
        "state_totals_after_completion": state_totals,
        "accepted_for_downstream": True,
        "caveat": (
            "These terminal H charges are generated from local RESP-equivalent "
            "hydrogens and charge-balanced on the bonded heavy atom; they are not "
            "direct ORCA RESP rows from a dedicated terminal capped model."
        )
        if additions
        else None,
    }
    write_json(package_dir / "cu_state_terminal_charge_completion_audit.json", audit)
    write_csv_rows(package_dir / "cu_state_terminal_charge_completion.csv", adjustments)
    return audit


def run_cu_state_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    max_parallel: int = 4,
    models: tuple[str, ...] | None = None,
    nprocs_override: int | None = None,
    allow_optimization_resp_only: tuple[str, ...] = (),
    reuse_equivalent_from: Path | None = None,
    allow_legacy_terminal_charge_completion: bool = False,
    allow_unaccepted_bonded_coverage: bool = False,
    skip_completed_models: bool = False,
    backend: str = "orca",
    qm_python: str | None = None,
    xtb_executable: str | None = None,
    memory_mb: int = 64000,
    gpu_headroom_mb: int = 512,
    run_frequency: bool = True,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    if execute:
        require_cu_state_bonded_coverage(
            package_dir, allow_unaccepted=allow_unaccepted_bonded_coverage
        )
    model_dir = package_dir / "cu_state_resp_models"
    all_models = _model_ids(package_dir)
    model_specs = _model_specs(package_dir)
    run_models = tuple(models or all_models)
    unknown = sorted(set(run_models) - set(all_models))
    if unknown:
        raise ValueError(f"Unknown CU-state RESP models: {unknown}")

    if backend not in {
        "auto",
        "gpu4pyscf",
        "gpu4pyscf-aodirect",
        "pyscf",
        "orca",
    }:
        raise ValueError(f"Unknown RESP QM backend: {backend}")

    preexisting_runs: dict[str, dict[str, Any]] = {}
    skipped_completed_models: list[str] = []
    if execute and skip_completed_models and backend == "orca":
        for model_id in run_models:
            inspected = _inspect_orca_output(
                model_dir, model_id, model_specs[model_id]
            )
            strict_complete = bool(
                inspected.get("terminated_normally")
                and inspected.get("optimization_converged")
                and (
                    not run_frequency
                    or (
                        inspected.get("frequency_completed")
                        and inspected.get("frequency_summary", {}).get("accepted")
                    )
                )
                and inspected.get("resp_table_present")
            )
            if strict_complete:
                preexisting_runs[model_id] = inspected
                skipped_completed_models.append(model_id)
        run_models = tuple(
            model_id
            for model_id in run_models
            if model_id not in preexisting_runs
        )

    equivalence = write_cu_state_resp_equivalence(package_dir)
    reuse_audit = (
        reuse_equivalent_orca_outputs(reuse_equivalent_from, package_dir)
        if reuse_equivalent_from is not None and backend == "orca"
        else None
    )
    if reuse_audit:
        reused = set(reuse_audit["reused_models"])
        run_models = tuple(model_id for model_id in run_models if model_id not in reused)
    constraints_doc = _read_json(package_dir / "resp_charge_constraints.json")
    constraints = {row["model_id"]: row for row in constraints_doc["constraints"]}
    missing_constraints = sorted(set(all_models) - set(constraints))
    if missing_constraints:
        raise ValueError(f"Missing CU-state RESP charge constraints: {missing_constraints}")

    orca = resolve_orca(orca_executable) if backend == "orca" else None
    mpi_preflight = (
        _orca_parallel_preflight(model_dir, run_models, nprocs_override, model_specs)
        if backend == "orca"
        else None
    )
    preparation = (
        _prepare_inputs(model_dir, run_models, nprocs_override, model_specs)
        if backend == "orca"
        else []
    )
    qm_python_resolution = None
    xtb_resolution = None
    if backend != "orca":
        qm_python_resolution = resolve_qm_python(qm_python)
        if not qm_python_resolution["available"]:
            raise RuntimeError(
                "GPU4PySCF/PySCF backend requested, but no managed QM Python "
                "was found. Install the crosspargen-qm sidecar or pass --qm-python."
            )
        xtb_resolution = resolve_xtb(
            xtb_executable, str(qm_python_resolution["executable"])
        )
    write_json(
        package_dir / "cu_state_resp_execution_preparation_audit.json",
        {
            "created_at": utc_timestamp(),
            "selected_models": list(run_models),
            "backend": backend,
            "orca": str(orca) if orca else None,
            "qm_python": qm_python_resolution,
            "xtb": xtb_resolution,
            "nprocs_override": nprocs_override,
            "max_parallel": max_parallel,
            "frequency_requested": run_frequency,
            "mpi_preflight": mpi_preflight,
            "records": preparation,
        },
    )

    runs: dict[str, dict[str, Any]] = dict(preexisting_runs)
    if execute:
        if backend == "orca":
            workers = max(1, min(max_parallel, len(run_models)))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                futures = {
                    pool.submit(
                        _run_one, model_dir, model_id, orca, model_specs[model_id],
                        run_frequency,
                    ): model_id
                    for model_id in run_models
                }
                for future in as_completed(futures):
                    result = future.result()
                    runs[result["model_id"]] = result
        else:
            # One GPU model at a time avoids competing allocations. PySCF CPU
            # fallback already uses all requested threads within that model.
            for model_id in run_models:
                result = run_pyscf_resp_model(
                    package_dir=package_dir,
                    model_id=model_id,
                    model_spec=model_specs[model_id],
                    constraint=constraints[model_id],
                    qm_python=str(qm_python_resolution["executable"]),
                    xtb_executable=(
                        str(xtb_resolution["executable"])
                        if xtb_resolution and xtb_resolution["available"]
                        else None
                    ),
                    backend=backend,
                    threads=int(nprocs_override or 16),
                    memory_mb=memory_mb,
                    gpu_headroom_mb=gpu_headroom_mb,
                    skip_completed=skip_completed_models,
                    run_frequency=run_frequency,
                )
                runs[result["model_id"]] = result

    for model_id in all_models:
        if model_id in runs:
            continue
        if backend != "orca":
            continue
        run = _inspect_orca_output(model_dir, model_id, model_specs[model_id])
        if run["exists"]:
            run["inputs"] = [
                str(path)
                for path in _model_input_paths(
                    model_dir, model_id, model_specs[model_id]
                )
            ]
            runs[model_id] = run

    expansion = _state_expansion(package_dir)
    name_lookup = _projection_name_lookup(package_dir)
    charge_rows: list[dict[str, Any]] = []
    fragment_rows: list[dict[str, Any]] = []
    model_audits: list[dict[str, Any]] = []
    raw_all: dict[str, dict[str, float]] = {}
    constrained_all: dict[str, dict[str, float]] = {}
    rounded_all: dict[str, dict[str, float]] = {}

    for model_id in all_models:
        run = runs.get(model_id)
        strict_ok = bool(
            run
            and run.get("terminated_normally")
            and run.get("optimization_converged")
            and run.get("frequency_completed")
            and run.get("frequency_summary", {}).get("accepted")
            and run.get("resp_table_present")
        )
        no_frequency_ok = bool(
            run
            and not run_frequency
            and run.get("terminated_normally")
            and run.get("optimization_converged")
            and run.get("resp_table_present")
        )
        fallback_ok = bool(
            run
            and model_id in allow_optimization_resp_only
            and run.get("optimization_converged")
            and run.get("resp_table_present")
        )
        if not strict_ok and not no_frequency_ok and not fallback_ok:
            model_audits.append(
                {
                    "model_id": model_id,
                    "success": False,
                    "run": run,
                    "failed_checks": [
                        key
                        for key in (
                            "terminated_normally",
                            "optimization_converged",
                            *(("frequency_completed",) if run_frequency else ()),
                            "resp_table_present",
                        )
                        if not run or not run.get(key)
                    ]
                    + (
                        ["significant_imaginary_frequency"]
                        if run
                        and run.get("frequency_completed")
                        and not run.get("frequency_summary", {}).get("accepted")
                        else []
                    ),
                }
            )
            continue

        graph = _read_json(model_dir / f"{model_id}_graph.json")
        nodes = sorted(graph["nodes"], key=lambda row: int(row["atom_index"]))
        atom_ids = [node["atom_id"] for node in nodes]
        raw = (
            parse_orca_resp_charges(Path(run["output"]), atom_ids)
            if backend == "orca"
            else load_pyscf_raw_resp(run, atom_ids)
        )
        constraint = constraints[model_id]
        groups = _equivalence_groups(equivalence, model_id)
        target = float(constraint["target_charge"])
        projected, projection = _constraint_projection(
            raw,
            atom_ids,
            groups,
            constraint["retained_atom_ids"],
            target,
            float(constraint.get("model_total_charge", target)),
        )
        rounded, rounding = _round_fragment_preserving_equivalence(
            projected, constraint["retained_atom_ids"], groups, target
        )
        raw_all[model_id] = raw
        constrained_all[model_id] = projected
        rounded_all[model_id] = rounded

        retained = set(constraint["retained_atom_ids"])
        branch_accumulator: dict[str, list[float]] = {}
        for node in nodes:
            atom_id = node["atom_id"]
            if atom_id not in retained:
                continue
            local_name = node["local_atom_name"]
            targets = _target_states_for_retained_node(node)
            if "BRANCH_TEMPLATE" in targets:
                branch_accumulator.setdefault(_atom_suffix(atom_id), []).append(rounded[atom_id])
                continue
            for state in targets:
                for expanded_state in expansion.get(model_id, [state]):
                    rtp_name = name_lookup.get((model_id, expanded_state, _atom_suffix(atom_id)))
                    if rtp_name is None:
                        continue
                    charge_rows.append(
                        {
                            "model_id": model_id,
                            "target_state": expanded_state,
                            "rtp_atom_name": rtp_name,
                            "atom_id": atom_id,
                            "element": node["element"],
                            "project_role": node["project_role"],
                            "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                            "raw_resp_charge": f"{raw[atom_id]:.9f}",
                            "raw_orca_resp_charge": (
                                f"{raw[atom_id]:.9f}" if backend == "orca" else ""
                            ),
                            "constrained_resp_charge": f"{projected[atom_id]:.9f}",
                            "charge_source": f"{run.get('backend', 'ORCA')}_resp_constrained",
                        }
                    )
        for suffix, values in branch_accumulator.items():
            averaged = round(sum(values) / len(values), 3)
            for branch_state in expansion.get("BRANCH_TEMPLATE", []):
                rtp_name = name_lookup.get(("BRANCH_TEMPLATE", branch_state, suffix))
                if rtp_name is None:
                    continue
                charge_rows.append(
                    {
                        "model_id": model_id,
                        "target_state": branch_state,
                        "rtp_atom_name": rtp_name,
                        "atom_id": f"A/B_BRANCH:{suffix}",
                        "element": "",
                        "project_role": "retained",
                        "rtp_charge_3dp": f"{averaged:.3f}",
                        "raw_orca_resp_charge": "",
                        "constrained_resp_charge": "",
                        "charge_source": f"{run.get('backend', 'ORCA')}_resp_constrained_branch_AB_average",
                    }
                )
        for node in nodes:
            atom_id = node["atom_id"]
            if atom_id not in retained or not atom_id.startswith("XL_"):
                continue
            rtp_name = name_lookup.get(("XLINK", "XLINK", _atom_suffix(atom_id)))
            if rtp_name is None:
                continue
            charge_rows.append(
                {
                    "model_id": model_id,
                    "target_state": "XLINK",
                    "rtp_atom_name": rtp_name,
                    "atom_id": atom_id,
                    "element": node["element"],
                    "project_role": node["project_role"],
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                    "raw_resp_charge": f"{raw[atom_id]:.9f}",
                    "raw_orca_resp_charge": (
                        f"{raw[atom_id]:.9f}" if backend == "orca" else ""
                    ),
                    "constrained_resp_charge": f"{projected[atom_id]:.9f}",
                    "charge_source": f"{run.get('backend', 'ORCA')}_resp_constrained",
                }
            )
        retained_charge = sum(projected[atom_id] for atom_id in constraint["retained_atom_ids"])
        fragment_rows.append(
            {
                "model_id": model_id,
                "target_charge": f"{target:.6f}",
                "constrained_retained_charge": f"{retained_charge:.9f}",
                "rounded_retained_charge": f"{sum(rounded.values()):.3f}",
                "retained_atom_count": len(constraint["retained_atom_ids"]),
                "equivalence_group_count": len(groups),
            }
        )
        model_audits.append(
            {
                "model_id": model_id,
                "success": True,
                "validation_mode": (
                    "strict_opt_freq_resp"
                    if strict_ok
                    else "optimization_resp_without_frequency"
                    if no_frequency_ok
                    else "optimization_resp_only"
                ),
                "run": run,
                "projection": projection,
                "rounding": rounding,
                "raw_model_total": sum(raw.values()),
                "constrained_model_total": sum(projected.values()),
                "constrained_retained_total": retained_charge,
                "rounded_retained_total": sum(rounded.values()),
            }
        )

    projected_rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv")
    plan = _read_json(package_dir / "cu_state_resp_model_plan.json")
    dedicated_terminal_models = (
        plan.get("terminal_model_policy") == "dedicated_start_normal_end_models"
    )
    if allow_legacy_terminal_charge_completion and not dedicated_terminal_models:
        terminal_completion = _complete_terminal_hydrogen_charge_rows(
            package_dir, charge_rows, projected_rows
        )
    else:
        terminal_completion = {
            "created_at": utc_timestamp(),
            "phase": "terminal_extra_hydrogen_resp_completion",
            "policy": (
                "Dedicated terminal RESP models supply terminal charges directly."
                if dedicated_terminal_models
                else "Legacy terminal charge completion is disabled unless explicitly enabled."
            ),
            "dedicated_terminal_models": dedicated_terminal_models,
            "legacy_completion_enabled": allow_legacy_terminal_charge_completion,
            "addition_count": 0,
            "adjustment_count": 0,
            "additions": [],
            "adjustments": [],
            "accepted_for_downstream": dedicated_terminal_models,
            "caveat": None
            if dedicated_terminal_models
            else "Legacy package requires --allow-legacy-terminal-charge-completion.",
        }
        write_json(
            package_dir / "cu_state_terminal_charge_completion_audit.json",
            terminal_completion,
        )

    write_json(package_dir / "cu_state_raw_resp_charges.json", raw_all)
    if backend == "orca":
        write_json(package_dir / "cu_state_raw_orca_resp_charges.json", raw_all)
    write_json(package_dir / "cu_state_constrained_resp_charges.json", constrained_all)
    write_json(package_dir / "cu_state_rounded_residue_resp_charges.json", rounded_all)
    write_csv_rows(package_dir / "cu_state_residue_charge_table.csv", charge_rows)
    write_csv_rows(package_dir / "cu_state_resp_fragment_charge_sums.csv", fragment_rows)

    successful = [row for row in model_audits if row.get("success")]
    residuals = [
        float(row["projection"]["post_max_abs_constraint_residual"])
        for row in successful
    ]
    missing_models = sorted(set(all_models) - {row["model_id"] for row in successful})
    states_with_charges = {
        (row["target_state"], row["rtp_atom_name"]) for row in charge_rows
    }
    uncovered_rows = [
        {
            "target_state": row["target_state"],
            "rtp_atom_name": row["rtp_atom_name"],
            "reason": "no matching CU/state RESP charge row",
        }
        for row in projected_rows
        if (row["target_state"], row["rtp_atom_name"]) not in states_with_charges
    ]
    success = (
        not missing_models
        and max(residuals, default=1.0) < 1.0e-8
        and not uncovered_rows
    )
    fallback_models = [
        row["model_id"]
        for row in model_audits
        if row.get("success") and row.get("validation_mode") == "optimization_resp_only"
    ]
    caveats: list[str] = []
    no_frequency_models = [
        row["model_id"]
        for row in model_audits
        if row.get("success")
        and row.get("validation_mode") == "optimization_resp_without_frequency"
    ]
    if no_frequency_models:
        caveats.append(
            "Harmonic-frequency calculations were explicitly disabled with "
            "--freq no for the following models; their optimized geometries were "
            "not verified as local minima: "
            f"{', '.join(no_frequency_models)}."
        )
    if fallback_models:
        caveats.append(
            "The following models were accepted with optimization_resp_only rather "
            f"than the requested validation protocol: {', '.join(fallback_models)}."
        )
    if terminal_completion.get("addition_count", 0):
        caveats.append(str(terminal_completion["caveat"]))

    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_qm_resp",
        "package_dir": str(package_dir),
        "execute": execute,
        "backend": backend,
        "frequency_requested": run_frequency,
        "orca": str(orca) if orca else None,
        "qm_python": qm_python_resolution,
        "xtb": xtb_resolution,
        "model_ids": list(all_models),
        "selected_models_for_execution": list(run_models) if execute else [],
        "skip_completed_models": skip_completed_models,
        "skipped_completed_models": skipped_completed_models,
        "equivalent_output_reuse": reuse_audit,
        "max_parallel_jobs": max_parallel,
        "nprocs_override": nprocs_override,
        "allow_legacy_terminal_charge_completion": (
            allow_legacy_terminal_charge_completion
        ),
        "models": model_audits,
        "missing_successful_models": missing_models,
        "maximum_post_constraint_residual_e": max(residuals) if residuals else None,
        "charge_row_count": len(charge_rows),
        "uncovered_projected_atom_count": len(uncovered_rows),
        "uncovered_projected_atoms": uncovered_rows[:200],
        "terminal_charge_completion": terminal_completion,
        "outputs": {
            "equivalent_atoms": str(package_dir / "cu_state_resp_equivalent_atoms.json"),
            "residue_charge_table": str(package_dir / "cu_state_residue_charge_table.csv"),
            "fragment_charge_sums": str(package_dir / "cu_state_resp_fragment_charge_sums.csv"),
        },
        "success": success,
        "production_ready": success,
        "caveat": " ".join(caveats)
        if caveats
        else (
            None
            if success
            else (
                "CU/state RESP is not complete until every QM model passes and "
                "every projected RTP atom has an explicit RESP charge row."
            )
        ),
    }
    write_json(package_dir / "cu_state_resp_fit_audit.json", audit)
    if backend == "orca":
        write_json(
            package_dir / "cu_state_orca_execution_audit.json",
            {
                "created_at": utc_timestamp(),
                "orca": str(orca),
                "model_count": len(runs),
                "normal_termination_count": sum(bool(row.get("terminated_normally")) for row in runs.values()),
                "all_optimized_frequency_resp_complete": all(
                    row.get("terminated_normally")
                    and row.get("optimization_converged")
                    and row.get("frequency_completed")
                    and row.get("frequency_summary", {}).get("accepted")
                    and row.get("resp_table_present")
                    for row in runs.values()
                )
                and len(runs) == len(all_models),
                "models": list(runs.values()),
                "frequency_requested": run_frequency,
                "all_requested_qm_resp_complete": all(
                    row.get("terminated_normally")
                    and row.get("optimization_converged")
                    and (
                        not run_frequency
                        or (
                            row.get("frequency_completed")
                            and row.get("frequency_summary", {}).get("accepted")
                        )
                    )
                    and row.get("resp_table_present")
                    for row in runs.values()
                )
                and len(runs) == len(all_models),
            },
        )
    else:
        write_qm_runtime_audit(
            package_dir,
            backend=backend,
            qm_python=qm_python_resolution,
            xtb=xtb_resolution,
            runs=runs,
            run_frequency=run_frequency,
        )
    return audit
