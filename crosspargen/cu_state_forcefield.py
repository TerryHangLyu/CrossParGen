from __future__ import annotations

import csv
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_csv_rows, write_json
from .clp_ionic_parameter_layer import (
    external_type_registry,
    install_gromacs_parameter_layer,
)
from .cu_state_bonded_coverage import (
    materialize_required_wildcard_class_extensions,
    write_cu_state_bonded_coverage,
)
from .forcefield_mapping import write_foyer_gromacs_type_mapping_audit
from .improper_assignments import infer_planarity_impropers


BONDEDTYPES = """[ bondedtypes ]
; bonds  angles  dihedrals  impropers all_dihedrals nrexcl HH14 RemoveDih
     1       1          3          1        1         3      1     0
"""

def _package_name(package_dir: Path) -> str:
    audit_path = package_dir / "chemical_input_audit.json"
    if audit_path.exists():
        audit = read_json(audit_path)
        if audit.get("name"):
            return str(audit["name"])
    summary_path = package_dir / "copolymer_input_package_summary.json"
    if summary_path.exists():
        summary = read_json(summary_path)
        if summary.get("name"):
            return str(summary["name"])
    return package_dir.parent.name or "COPOLYMER"


def _forcefield_name(package_dir: Path) -> str:
    raw = _package_name(package_dir).upper()
    safe = "".join(ch if ch.isalnum() else "_" for ch in raw).strip("_") or "COPOLYMER"
    return f"10Q5_{safe}"


def state_to_gromacs_residue(state: str) -> str:
    """Map verbose CU-state ids to residue names that fit PDB/GRO conventions."""
    if state == "XLINK":
        return "XLK"
    if state.startswith("CU") and state.endswith("_START"):
        return f"S{int(state[2:].split('_', 1)[0]):02d}"
    if state.startswith("CU") and state.endswith("_NORMAL"):
        return f"N{int(state[2:].split('_', 1)[0]):02d}"
    if state.startswith("CU") and state.endswith("_END"):
        return f"E{int(state[2:].split('_', 1)[0]):02d}"
    if state.startswith("CU") and state.endswith("_BRANCH"):
        return f"B{int(state[2:].split('_', 1)[0]):02d}"
    raise ValueError(f"Unsupported CU-state residue name: {state}")


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _write_bonded_overlay_policy_audit(
    generated_root: Path,
    *,
    package_dir: Path | None = None,
    ff_dir: Path | None = None,
) -> dict[str, Any]:
    """Install an explicitly requested, accepted provisional bonded layer."""
    package_dir = package_dir or generated_root.parent
    source = package_dir / "ligpargen_provisional/accepted_parameters.json"
    proposal = read_json(source) if source.is_file() else {}
    rows = list(proposal.get("rows", [])) if proposal.get("accepted") else []
    section_by_kind = {
        "bond": "bondtypes",
        "angle": "angletypes",
        "proper": "dihedraltypes",
    }
    if rows and ff_dir is None:
        candidates = sorted(generated_root.glob("*.ff"))
        ff_dir = candidates[0] if len(candidates) == 1 else None
    if rows and ff_dir is None:
        raise ValueError("Cannot identify destination force field for bonded overlays")
    lines: list[str] = []
    for kind in ("bond", "angle", "proper"):
        selected = [row for row in rows if row["kind"] == kind]
        if not selected:
            continue
        lines.extend(
            [
                "",
                "; CrossParGen user-selected LigParGen provisional bonded parameters",
                f"[ {section_by_kind[kind]} ]",
            ]
        )
        for row in selected:
            classes = str(row["classes"]).split()
            parameters = " ".join(f"{float(value):.10g}" for value in row["parameters"])
            lines.append(
                " ".join(f"{value:<8s}" for value in classes)
                + f" {int(row['function'])} {parameters}"
                + " ; ligpargen_provisional_parameter / "
                + str(
                    row.get(
                        "parameter_provenance_subclass",
                        "boss_oplsaa_local_fragment_consensus",
                    )
                )
            )
    if lines:
        bonded = ff_dir / "ffbonded.itp"
        bonded.write_text(
            bonded.read_text(encoding="utf-8") + "\n".join(lines) + "\n",
            encoding="utf-8",
        )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "bonded_parameter_overlay_policy",
        "policy": (
            "ligpargen_provisional" if rows else "native_gromacs_parameters_only"
        ),
        "applied": bool(rows),
        "applied_row_count": len(rows),
        "proposal_count": len(proposal.get("candidate_rows", [])),
        "rows": rows,
        "classification": (
            "ligpargen_provisional_parameter"
            if rows else "no_parameter_overlay_applied"
        ),
        "source_audit": str(source) if source.is_file() else None,
        "production_ready": not rows,
        "production_caveat": proposal.get("caveat") if rows else None,
        "missing_parameter_policy": (
            "Do not append chemistry-specific analog rows automatically. Exact "
            "missing interactions must be reported by the topology/parameter "
            "completeness gate and treated as a blocker unless a separately "
            "reviewed force-field decision is recorded."
        ),
    }
    write_csv_rows(generated_root / "bonded_parameter_overlays.csv", rows)
    write_json(generated_root / "bonded_parameter_overlay_audit.json", audit)
    return audit


def _graph_path_for_model(package_dir: Path, source_model: str) -> Path:
    typing_dir = package_dir / "cru_neighborhood_typing"
    return typing_dir / f"{source_model}_graph.json"


def _edge_lookup(package_dir: Path, source_models: set[str]) -> dict[str, list[dict[str, Any]]]:
    lookup: dict[str, list[dict[str, Any]]] = {}
    for model in source_models:
        path = _graph_path_for_model(package_dir, model)
        if path.exists():
            lookup[model] = read_json(path)["edges"]
    return lookup


def _graph_lookup(package_dir: Path, source_models: set[str]) -> dict[str, dict[str, Any]]:
    lookup: dict[str, dict[str, Any]] = {}
    for model in source_models:
        path = _graph_path_for_model(package_dir, model)
        if path.exists():
            lookup[model] = read_json(path)
    return lookup


def _node_lookup(graph: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {node["mol2_name"]: node for node in graph["nodes"]}


def _internal_bond_count(graph: dict[str, Any], node_name: str, target_state: str) -> int:
    nodes = _node_lookup(graph)
    count = 0
    for edge in graph["edges"]:
        if edge["a"] == node_name:
            other = nodes[edge["b"]]
        elif edge["b"] == node_name:
            other = nodes[edge["a"]]
        else:
            continue
        if target_state == "XLINK":
            if other["component_id"] == "crosslinker":
                count += 1
        elif other["component_id"] != "crosslinker":
            count += 1
    return count


def _write_port_and_specbond_audits(
    package_dir: Path,
    out_dir: Path,
    *,
    atom_name_overrides: dict[tuple[str, str], str] | None = None,
) -> dict[str, Any]:
    typing_dir = package_dir / "cru_neighborhood_typing"
    branch_graph_paths = sorted(typing_dir.glob("branch_context_*_typing_model_graph.json"))
    rows: list[dict[str, Any]] = []
    specbond_rules: list[dict[str, Any]] = []
    seen_rules: set[tuple[str, str, str, str]] = set()
    for graph_path in branch_graph_paths:
        model = graph_path.name.removesuffix("_graph.json")
        graph = read_json(graph_path)
        nodes = _node_lookup(graph)
        for edge in graph["edges"]:
            left = nodes[edge["a"]]
            right = nodes[edge["b"]]
            pair = (left, right)
            if left["component_id"] == "crosslinker" and right["component_id"] == "branching_residue":
                pair = (right, left)
            branch, linker = pair
            if branch["component_id"] != "branching_residue" or linker["component_id"] != "crosslinker":
                continue
            branch_cu = int(branch["instance_id"].split("_CU", 1)[1].split("_", 1)[0])
            target_state = f"CU{branch_cu}_BRANCH"
            residue = state_to_gromacs_residue(target_state)
            branch_atom = str(branch["local_atom_name"])
            linker_atom = str(linker["local_atom_name"])
            if atom_name_overrides:
                branch_atom = atom_name_overrides.get(
                    (target_state, branch_atom), branch_atom
                )
                linker_atom = atom_name_overrides.get(
                    ("XLINK", linker_atom), linker_atom
                )
            row = {
                "source_model": model,
                "branch_cu_index": branch_cu,
                "branch_target_state": target_state,
                "branch_project_role": branch.get("project_role", ""),
                "branch_instance_id": branch["instance_id"],
                "branch_residue": residue,
                "branch_atom": branch_atom,
                "branch_element": branch["element"],
                "branch_existing_bonds": _internal_bond_count(graph, branch["mol2_name"], residue),
                "linker_target_state": "XLINK",
                "linker_residue": state_to_gromacs_residue("XLINK"),
                "linker_instance_id": linker["instance_id"],
                "linker_atom": linker_atom,
                "linker_element": linker["element"],
                "linker_existing_bonds": _internal_bond_count(graph, linker["mol2_name"], "XLINK"),
                "target_distance_nm": 0.153,
                "source_edge": f"{edge['a']}--{edge['b']}",
            }
            rows.append(row)
            key = (residue, row["branch_atom"], row["linker_residue"], row["linker_atom"])
            if key in seen_rules:
                continue
            seen_rules.add(key)
            specbond_rules.append(row)

    body = [
        (
            f"{row['branch_residue']:<12s} {row['branch_atom']:<6s} "
            f"{int(row['branch_existing_bonds'])} "
            f"{row['linker_residue']:<8s} {row['linker_atom']:<6s} "
            f"{int(row['linker_existing_bonds'])} "
            f"{float(row['target_distance_nm']):.3f} "
            f"{row['branch_residue']:<12s} {row['linker_residue']:<8s}"
        )
        for row in specbond_rules
    ]
    specbond_path = out_dir / "specbond.dat"
    specbond_path.write_text(str(len(body)) + "\n" + "\n".join(body) + "\n", encoding="utf-8")
    write_csv_rows(out_dir / "cu_state_special_bond_endpoints.csv", rows)
    observed_branch_states = sorted({row["branch_target_state"] for row in rows})
    residue_name_map = {
        row["branch_target_state"]: row["branch_residue"]
        for row in rows
    }
    observed_linker_atoms_by_branch = {
        residue_name_map[state]: sorted(
            {
                row["linker_atom"]
                for row in rows
                if row["branch_target_state"] == state
            }
        )
        for state in observed_branch_states
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_specbond_generation",
        "endpoint_observation_count": len(rows),
        "rule_count": len(specbond_rules),
        "expected_rule_count": 2 * len(observed_branch_states),
        "observed_branch_states": observed_branch_states,
        "state_to_gromacs_residue": residue_name_map | {"XLINK": "XLK"},
        "observed_linker_atoms_by_branch": observed_linker_atoms_by_branch,
        "specbond_dat": str(specbond_path),
        "endpoint_csv": str(out_dir / "cu_state_special_bond_endpoints.csv"),
        "rules": specbond_rules,
        "accepted_as_plan": len(specbond_rules) == 2 * len(observed_branch_states)
        and all(len(atoms) == 2 for atoms in observed_linker_atoms_by_branch.values()),
        "production_ready": False,
        "caveat": (
            "Rules are inferred from CRU-neighborhood typing graphs. They still need "
            "validation by pdb2gmx on an all-atom target."
        ),
    }
    write_json(out_dir / "cu_state_specbond_generation_audit.json", audit)
    return audit


def _write_generated_improper_audits(
    out_dir: Path, rtp_audit: dict[str, Any]
) -> dict[str, Any]:
    internal_rows = list(rtp_audit["improper_rows"])
    special_templates = list(rtp_audit["cross_special_bond_impropers"])
    unresolved = list(rtp_audit["unresolved_impropers"])
    special_rows = [
        {
            "target_state": row["target_state"],
            "gromacs_residue_name": row["gromacs_residue_name"],
            "center": row["center"],
            "center_element": row["center_element"],
            "atom_tuple": " ".join(row["atoms"]),
            "external_atom": " ".join(row["external_atoms"]),
            "macro": row["macro"],
            "chemical_class": row["chemical_class"],
            "source_model": row["source_model"],
            "status": row["status"],
        }
        for row in special_templates
    ]
    write_csv_rows(out_dir / "cu_state_improper_assignments.csv", internal_rows)
    write_csv_rows(out_dir / "cu_state_cross_special_bond_improper_templates.csv", special_rows)
    write_json(
        out_dir / "cu_state_cross_special_bond_improper_templates.json",
        {
            "created_at": utc_timestamp(),
            "count": len(special_templates),
            "templates": special_templates,
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_graph_improper_generation",
        "candidate_count": len(internal_rows) + len(special_templates) + len(unresolved),
        "rtp_assignment_count": len(internal_rows),
        "cross_special_bond_template_count": len(special_templates),
        "unresolved_count": len(unresolved),
        "counts_by_state": {
            row["state"]: {
                "rtp_assignment_count": int(row["improper_count"]),
                "cross_special_bond_template_count": int(
                    row["cross_special_bond_improper_template_count"]
                ),
            }
            for row in rtp_audit["residues"]
        },
        "rtp_assignments_csv": str(out_dir / "cu_state_improper_assignments.csv"),
        "cross_special_bond_templates_csv": str(
            out_dir / "cu_state_cross_special_bond_improper_templates.csv"
        ),
        "cross_special_bond_templates_json": str(
            out_dir / "cu_state_cross_special_bond_improper_templates.json"
        ),
        "unresolved": unresolved,
        # An alkane-like residue can legitimately require no planarity improper.
        "accepted": not unresolved,
        "production_ready": False,
        "production_gate": (
            "Assignments are generated from retained molecular graphs. RTP-local "
            "assignments must be verified after pdb2gmx, and special-bond templates "
            "must be materialized and counted in the generated topology."
        ),
    }
    write_json(out_dir / "cu_state_improper_generation_audit.json", audit)
    return audit


def _cu_index_from_state(state: str) -> int | None:
    if not state.startswith("CU"):
        return None
    return int(state[2:].split("_", 1)[0])


def _charge_targets_for_states(package_dir: Path, states: list[str]) -> dict[str, float]:
    input_path = package_dir / "normalized_chemical_input.json"
    if not input_path.exists():
        return {}
    constraints = read_json(input_path).get("charge_constraints", {})
    cu_charges = [float(value) for value in constraints.get("CU_charge", [])]
    crosslinked_target = float(
        constraints.get("crosslinked_product_target_charge") or 0.0
    )
    targets: dict[str, float] = {}
    for state in states:
        if state == "XLINK":
            targets[state] = 0.0
            continue
        cu_index = _cu_index_from_state(state)
        if cu_index is None:
            continue
        if state.endswith("_BRANCH"):
            targets[state] = crosslinked_target / 2.0
        elif cu_index < len(cu_charges):
            targets[state] = cu_charges[cu_index]
    return targets


def _normalized_charges(rows: list[dict[str, str]], target_charge: float | None) -> tuple[list[float], dict[str, Any]]:
    raw = [float(row.get("reference_rtp_charge") or 0.0) for row in rows]
    raw_total = sum(raw)
    if target_charge is None:
        return raw, {
            "charge_source": (
                "reference_rtp_charge"
                if any(row.get("reference_rtp_charge") for row in rows)
                else "zero_placeholder"
            ),
            "raw_total_charge": raw_total,
            "target_charge": None,
            "normalization_delta": 0.0,
            "normalized_total_charge": raw_total,
        }
    if not rows:
        return raw, {
            "charge_source": "empty_residue",
            "raw_total_charge": raw_total,
            "target_charge": target_charge,
            "normalization_delta": 0.0,
            "normalized_total_charge": raw_total,
        }
    delta = target_charge - raw_total
    normalized = [charge + delta / len(rows) for charge in raw]
    rounded = [round(charge, 6) for charge in normalized]
    rounded[-1] = round(target_charge - sum(rounded[:-1]), 6)
    return rounded, {
        "charge_source": "reference_rtp_charge_normalized_to_input_charge_constraint",
        "raw_total_charge": raw_total,
        "target_charge": target_charge,
        "normalization_delta": delta,
        "normalized_total_charge": sum(rounded),
    }


def _resp_charge_lookup(package_dir: Path) -> dict[tuple[str, str], float]:
    path = package_dir / "cu_state_residue_charge_table.csv"
    if not path.exists():
        return {}
    lookup: dict[tuple[str, str], float] = {}
    for row in _read_csv(path):
        state = row.get("target_state", "")
        atom = row.get("rtp_atom_name", "")
        charge = row.get("rtp_charge_3dp", "")
        if not state or not atom or charge == "":
            continue
        key = (state, atom)
        value = float(charge)
        previous = lookup.get(key)
        if previous is not None and abs(previous - value) > 5.0e-7:
            raise ValueError(
                f"Conflicting CU-state RESP charges for {state}:{atom}: {previous} vs {value}"
            )
        lookup[key] = value
    return lookup


def _component_slot(node: dict[str, Any]) -> int:
    if node.get("component_slot") is not None:
        return int(node["component_slot"])
    instance_id = str(node.get("instance_id", ""))
    if "_CU" not in instance_id:
        raise KeyError(f"Cannot derive component slot from node {node.get('mol2_name')}")
    return int(instance_id.split("_CU", 1)[1].split("_", 1)[0])


def _residue_index(node: dict[str, Any]) -> int:
    if node.get("residue_index") is not None:
        return int(node["residue_index"])
    instance_id = str(node.get("instance_id", ""))
    if "_R" not in instance_id:
        raise KeyError(f"Cannot derive residue index from node {node.get('mol2_name')}")
    return int(instance_id.split("_R", 1)[1].split("_", 1)[0])


def _is_next_cu_boundary(current: dict[str, Any], external: dict[str, Any]) -> bool:
    # The graph edge establishes covalent adjacency. Ordering by the actual CRU
    # copy and CU slot gives its direction without assuming a fixed CRU size.
    current_position = (_residue_index(current), _component_slot(current))
    external_position = (_residue_index(external), _component_slot(external))
    return external_position > current_position


def _is_previous_cu_boundary(current: dict[str, Any], external: dict[str, Any]) -> bool:
    return _is_next_cu_boundary(external, current)


def _write_rtp(
    path: Path,
    grouped_rows: dict[str, list[dict[str, str]]],
    graph_lookup: dict[str, dict[str, Any]],
    charge_targets: dict[str, float] | None = None,
    resp_charges: dict[tuple[str, str], float] | None = None,
) -> dict[str, Any]:
    lines = [BONDEDTYPES.rstrip(), ""]
    residue_audits: list[dict[str, Any]] = []
    improper_rows: list[dict[str, Any]] = []
    special_bond_impropers: list[dict[str, Any]] = []
    unresolved_impropers: list[dict[str, Any]] = []
    charge_targets = charge_targets or {}
    resp_charges = resp_charges or {}
    for state, rows in sorted(grouped_rows.items()):
        residue_name = state_to_gromacs_residue(state)
        source_to_name = {row["source_atom"]: row["rtp_atom_name"] for row in rows}
        source_models = sorted({row["source_model"] for row in rows})
        bonds: set[tuple[str, str]] = set()
        inter_residue_bonds: set[tuple[str, str]] = set()
        impropers_by_key: dict[tuple[tuple[str, ...], str], dict[str, Any]] = {}
        special_by_key: dict[tuple[tuple[str, ...], str], dict[str, Any]] = {}
        for model in source_models:
            graph = graph_lookup.get(model)
            if not graph:
                continue
            nodes = _node_lookup(graph)
            for edge in graph["edges"]:
                left = source_to_name.get(edge["a"])
                right = source_to_name.get(edge["b"])
                if left and right:
                    bonds.add(tuple(sorted((left, right))))
                    continue
                if state == "XLINK" or state.endswith("_END"):
                    continue
                if bool(left) == bool(right):
                    continue
                current_name = edge["a"] if left else edge["b"]
                external_name = edge["b"] if left else edge["a"]
                current = nodes[current_name]
                external = nodes[external_name]
                if current["component_id"] == "crosslinker" or external["component_id"] == "crosslinker":
                    continue
                if _is_next_cu_boundary(current, external):
                    inter_residue_bonds.add(
                        (
                            source_to_name[current_name],
                            f"+{external['local_atom_name']}",
                        )
                    )
            selected_names = {
                source: atom_name
                for source, atom_name in source_to_name.items()
                if source in nodes
            }

            def resolve_external(
                current: dict[str, Any], external: dict[str, Any]
            ) -> str | None:
                if (
                    current["component_id"] == "crosslinker"
                    or external["component_id"] == "crosslinker"
                ):
                    return None
                if _is_next_cu_boundary(current, external):
                    return f"+{external['local_atom_name']}"
                if _is_previous_cu_boundary(current, external):
                    return f"-{external['local_atom_name']}"
                return None

            inferred = infer_planarity_impropers(
                graph,
                selected_names,
                selected_names,
                external_atom_resolver=resolve_external,
            )
            for improper in inferred["internal"]:
                key = (tuple(improper["atoms"]), improper["macro"])
                impropers_by_key.setdefault(key, {**improper, "source_model": model})
            for improper in inferred["special_bond"]:
                record = {
                    **improper,
                    "target_state": state,
                    "gromacs_residue_name": residue_name,
                    "source_model": model,
                }
                key = (tuple(improper["atoms"]), improper["macro"])
                special_by_key.setdefault(key, record)
            for improper in inferred["unresolved"]:
                unresolved_impropers.append(
                    {
                        **improper,
                        "target_state": state,
                        "gromacs_residue_name": residue_name,
                        "source_model": model,
                    }
                )
        bonds.update(inter_residue_bonds)
        missing_resp_atoms = [
            row["rtp_atom_name"]
            for row in rows
            if (state, row["rtp_atom_name"]) not in resp_charges
        ]
        if not missing_resp_atoms:
            charges = [resp_charges[(state, row["rtp_atom_name"])] for row in rows]
            charge_audit = {
                "charge_source": "cu_state_orca_resp_constrained_rounded_3dp",
                "raw_total_charge": sum(charges),
                "target_charge": charge_targets.get(state),
                "normalization_delta": 0.0,
                "normalized_total_charge": sum(charges),
                "missing_resp_atom_count": 0,
                "missing_resp_atoms": [],
            }
        else:
            charges, charge_audit = _normalized_charges(rows, charge_targets.get(state))
            charge_audit["missing_resp_atom_count"] = len(missing_resp_atoms)
            charge_audit["missing_resp_atoms"] = missing_resp_atoms
        lines.extend([f"[ {residue_name} ]", "", " [ atoms ]"])
        for row, charge in zip(rows, charges, strict=True):
            lines.append(
                f"    {row['rtp_atom_name']:<6s} {row['atom_type']:<14s} {float(charge):>10.6f}    1"
            )
        lines.extend(["", " [ bonds ]"])
        for left, right in sorted(bonds, key=lambda item: (item[0], item[1])):
            lines.append(f"    {left:<6s} {right:<6s}")
        if impropers_by_key:
            lines.extend(["", " [ impropers ]"])
            for improper in sorted(
                impropers_by_key.values(),
                key=lambda row: (row["center"], row["atoms"], row["macro"]),
            ):
                a, b, c, d = improper["atoms"]
                lines.append(
                    f"    {a:<6s} {b:<6s} {c:<6s} {d:<6s} {improper['macro']}"
                )
                improper_rows.append(
                    {
                        "target_state": state,
                        "gromacs_residue_name": residue_name,
                        "center": improper["center"],
                        "center_element": improper["center_element"],
                        "atom_tuple": " ".join(improper["atoms"]),
                        "macro": improper["macro"],
                        "chemical_class": improper["chemical_class"],
                        "source_model": improper["source_model"],
                        "status": "written_to_rtp",
                    }
                )
        special_bond_impropers.extend(special_by_key.values())
        lines.append("")
        residue_audits.append(
            {
                "state": state,
                "gromacs_residue_name": residue_name,
                "atom_count": len(rows),
                "internal_bond_count": len(bonds),
                "inter_residue_bond_count": len(inter_residue_bonds),
                "inter_residue_bonds": [
                    {"atom": left, "next_atom": right}
                    for left, right in sorted(inter_residue_bonds)
                ],
                "improper_count": len(impropers_by_key),
                "cross_special_bond_improper_template_count": len(special_by_key),
                "source_models": source_models,
                **charge_audit,
            }
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "residues": residue_audits,
        "rtp": str(path),
        "improper_rows": improper_rows,
        "cross_special_bond_impropers": special_bond_impropers,
        "unresolved_impropers": unresolved_impropers,
    }


def write_cu_state_forcefield_draft(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    projection_path = package_dir / "cu_state_projected_atom_types.csv"
    projection_audit_path = package_dir / "cu_state_projected_atom_types_audit.json"
    if not projection_path.exists():
        raise FileNotFoundError(f"Missing projected atom types: {projection_path}")
    projection_audit = read_json(projection_audit_path)
    rows = _read_csv(projection_path)
    missing = [row for row in rows if not row.get("atom_type")]
    out_dir = package_dir / "cu_state_forcefield"
    out_dir.mkdir(parents=True, exist_ok=True)
    grouped_by_name: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    duplicate_projection_count = 0
    duplicate_projection_conflicts: list[dict[str, Any]] = []
    for row in rows:
        state = row["target_state"]
        atom_name = row["rtp_atom_name"]
        existing = grouped_by_name[state].get(atom_name)
        if existing is None:
            grouped_by_name[state][atom_name] = row
            continue
        duplicate_projection_count += 1
        compared_fields = ("element", "atom_type", "reference_rtp_atom_name", "reference_rtp_charge")
        conflicts = {
            field: {"first": existing.get(field, ""), "duplicate": row.get(field, "")}
            for field in compared_fields
            if existing.get(field, "") != row.get(field, "")
        }
        if conflicts:
            duplicate_projection_conflicts.append(
                {
                    "target_state": state,
                    "rtp_atom_name": atom_name,
                    "first_source_model": existing.get("source_model", ""),
                    "duplicate_source_model": row.get("source_model", ""),
                    "conflicts": conflicts,
                }
            )
    if duplicate_projection_conflicts:
        write_json(
            out_dir / "cu_state_duplicate_projection_conflicts.json",
            {
                "created_at": utc_timestamp(),
                "phase": "cu_state_forcefield_duplicate_projection_check",
                "conflict_count": len(duplicate_projection_conflicts),
                "conflicts": duplicate_projection_conflicts,
            },
        )
        raise ValueError(
            "Duplicate CU-state atom projections have inconsistent element/type/charge assignments; "
            f"see {out_dir / 'cu_state_duplicate_projection_conflicts.json'}"
        )
    grouped: dict[str, list[dict[str, str]]] = {
        state: list(by_name.values())
        for state, by_name in grouped_by_name.items()
    }
    graph_by_model = _graph_lookup(package_dir, {row["source_model"] for row in rows})
    charge_targets = _charge_targets_for_states(package_dir, sorted(grouped))
    resp_charges = _resp_charge_lookup(package_dir)
    rtp_audit = _write_rtp(
        out_dir / "system181_cu_state_draft.rtp",
        grouped,
        graph_by_model,
        charge_targets,
        resp_charges,
    )

    specbond_audit = _write_port_and_specbond_audits(package_dir, out_dir)
    improper_audit = _write_generated_improper_audits(out_dir, rtp_audit)
    residues_with_resp = [
        row for row in rtp_audit["residues"]
        if row.get("charge_source") == "cu_state_orca_resp_constrained_rounded_3dp"
    ]
    residues_missing_resp = [
        row for row in rtp_audit["residues"]
        if row.get("charge_source") != "cu_state_orca_resp_constrained_rounded_3dp"
    ]
    missing_tasks = []
    if residues_missing_resp:
        missing_tasks.append(
            "Replace reference RTP charges with completed CU/state RESP charges for residues not covered by cu_state_residue_charge_table.csv."
        )
    continuation_states = [
        row
        for row in rtp_audit["residues"]
        if row["state"] != "XLINK" and not row["state"].endswith("_END")
    ]
    missing_continuation_states = [
        row["state"]
        for row in continuation_states
        if int(row["inter_residue_bond_count"]) == 0
    ]
    if missing_continuation_states:
        missing_tasks.append(
            "Generate explicit inter-CU continuation bonds for: "
            + ", ".join(missing_continuation_states)
        )
    if not specbond_audit["accepted_as_plan"]:
        missing_tasks.append(
            "Generate complete branch-CU to XLINK specbond rules from graph endpoints."
        )
    if not improper_audit["accepted"]:
        missing_tasks.append(
            "Resolve every graph-derived aromatic/carbonyl improper assignment."
        )
    rtp_ready_for_pdb2gmx = bool(rows) and not missing and not missing_tasks
    missing_tasks.append(
        "Run pdb2gmx/grompp and verify exact expected-versus-written improper and bonded-parameter counts."
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_forcefield_draft",
        "success": bool(rows) and not missing,
        "rtp_ready_for_pdb2gmx": rtp_ready_for_pdb2gmx,
        "production_ready": False,
        "projection_audit": str(projection_audit_path),
        "projection_missing_atom_type_count": projection_audit.get("missing_atom_type_count"),
        "rtp": rtp_audit["rtp"],
        "specbond_dat": specbond_audit["specbond_dat"],
        "specbond_audit": str(out_dir / "cu_state_specbond_generation_audit.json"),
        "improper_generation_audit": str(
            out_dir / "cu_state_improper_generation_audit.json"
        ),
        "specbond_rule_count": specbond_audit["rule_count"],
        "improper_candidate_count": improper_audit["candidate_count"],
        "improper_rtp_assignment_count": improper_audit["rtp_assignment_count"],
        "improper_cross_special_bond_template_count": improper_audit[
            "cross_special_bond_template_count"
        ],
        "improper_unresolved_count": improper_audit["unresolved_count"],
        "residue_count": len(grouped),
        "residue_resp_charge_count": len(residues_with_resp),
        "residue_missing_resp_charge_count": len(residues_missing_resp),
        "input_projection_row_count": len(rows),
        "deduplicated_projection_row_count": sum(len(items) for items in grouped.values()),
        "duplicate_projection_count": duplicate_projection_count,
        "duplicate_projection_conflict_count": len(duplicate_projection_conflicts),
        "residues": rtp_audit["residues"],
        "missing_tasks_before_pdb2gmx": missing_tasks,
        "caveat": (
            "The CU-state RTP/specbond package is generated from projected atom "
            "types and retained molecular graphs. Production readiness remains "
            "false until pdb2gmx/grompp and exact topology-assignment audits pass."
        ),
    }
    write_json(out_dir / "cu_state_forcefield_draft_audit.json", audit)
    write_csv_rows(out_dir / "cu_state_forcefield_draft_residue_summary.csv", rtp_audit["residues"])
    return audit


def write_cu_state_gromacs_package(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    draft_audit_path = package_dir / "cu_state_forcefield" / "cu_state_forcefield_draft_audit.json"
    if not draft_audit_path.exists():
        write_cu_state_forcefield_draft(package_dir)
    draft_audit = read_json(draft_audit_path)
    if not draft_audit.get("rtp_ready_for_pdb2gmx", False):
        raise ValueError(
            "CU-state RTP is not ready for pdb2gmx; unresolved tasks: "
            + "; ".join(draft_audit.get("missing_tasks_before_pdb2gmx", []))
        )
    rtp_path = Path(draft_audit["rtp"])
    specbond_path = Path(draft_audit["specbond_dat"])
    existing_coverage_path = package_dir / "cu_state_bonded_coverage.json"
    existing_coverage = (
        read_json(existing_coverage_path) if existing_coverage_path.is_file() else {}
    )
    previous_source = existing_coverage.get("source_forcefield")
    bonded_coverage_audit = write_cu_state_bonded_coverage(
        package_dir,
        source_forcefield=Path(previous_source) if previous_source else None,
    )
    if not bonded_coverage_audit["accepted"]:
        raise ValueError(
            "CU-state bonded coverage is unaccepted; refusing to replace or "
            "write a generated GROMACS force field."
        )

    source_ff = Path(bonded_coverage_audit["source_forcefield"])
    generated_root = package_dir / "generated_forcefield"
    forcefield_name = _forcefield_name(package_dir)
    ff_dir = generated_root / f"{forcefield_name}.ff"
    generated_root.mkdir(parents=True, exist_ok=True)
    removed_stale_forcefields: list[str] = []
    for stale_ff in sorted(generated_root.glob("*.ff")):
        removed_stale_forcefields.append(str(stale_ff))
        shutil.rmtree(stale_ff)
    shutil.copytree(source_ff, ff_dir)
    projected_rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv")
    active_types = sorted(
        {row["atom_type"] for row in projected_rows if row.get("atom_type")}
    )
    clp_layer_audit = install_gromacs_parameter_layer(
        ff_dir, generated_root, set(active_types)
    )
    wildcard_extension_audit = materialize_required_wildcard_class_extensions(
        bonded_coverage_audit, ff_dir, generated_root
    )
    bonded_overlay_audit = _write_bonded_overlay_policy_audit(
        generated_root, package_dir=package_dir, ff_dir=ff_dir
    )
    shutil.copy2(rtp_path, ff_dir / "aminoacids.rtp")
    shutil.copy2(specbond_path, ff_dir / "specbond.dat")
    shutil.copy2(specbond_path, generated_root / "specbond.dat")
    improper_template_source = (
        package_dir
        / "cu_state_forcefield"
        / "cu_state_cross_special_bond_improper_templates.json"
    )
    improper_template_destination = (
        generated_root / "cu_state_cross_special_bond_improper_templates.json"
    )
    shutil.copy2(improper_template_source, improper_template_destination)

    residue_rows = [
        {
            "target_state": row["state"],
            "gromacs_residue_name": row["gromacs_residue_name"],
            "residue_type": "10Q",
            "atom_count": row["atom_count"],
            "inter_residue_bond_count": row["inter_residue_bond_count"],
        }
        for row in draft_audit["residues"]
    ]
    write_csv_rows(generated_root / "system181_residuetypes.csv", residue_rows)
    (generated_root / "residuetypes.dat").write_text(
        "".join(f"{row['gromacs_residue_name']:<7s} 10Q\n" for row in residue_rows),
        encoding="utf-8",
    )

    atp_types = {
        fields[0]
        for raw in (ff_dir / "atomtypes.atp").read_text(
            encoding="utf-8", errors="ignore"
        ).splitlines()
        if (fields := raw.partition(";")[0].split())
    }
    missing_atp_types = sorted(set(active_types) - atp_types)
    foyer_audit_paths = sorted(
        (package_dir / "cru_neighborhood_typing").glob("*foyer_typing_audit.json")
    )
    foyer_audits = [read_json(path) for path in foyer_audit_paths]
    foyer_xmls = {
        str(row.get("forcefield_xml", "")) for row in foyer_audits
        if row.get("forcefield_xml")
    }
    foyer_versions = {
        str(row.get("foyer_version", "")) for row in foyer_audits
        if row.get("foyer_version")
    }
    if len(foyer_xmls) != 1:
        raise ValueError(
            "CU-state package must resolve to exactly one audited Foyer XML; "
            f"found {sorted(foyer_xmls)}"
        )
    if len(foyer_versions) > 1:
        raise ValueError(
            "CU-state package contains conflicting Foyer versions: "
            f"{sorted(foyer_versions)}"
        )
    mapping_audit = write_foyer_gromacs_type_mapping_audit(
        package_dir,
        active_atoms=projected_rows,
        foyer_xml=Path(next(iter(foyer_xmls))),
        gromacs_ffnonbonded=ff_dir / "ffnonbonded.itp",
        foyer_version=next(iter(foyer_versions), None),
        external_type_registry=external_type_registry(),
    )
    missing_atomtypes = sorted(
        set(missing_atp_types)
        | {
            str(row["atom_type"])
            for row in mapping_audit["unresolved"]
        }
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_gromacs_forcefield_package",
        "success": (
            not missing_atomtypes
            and bool(residue_rows)
            and wildcard_extension_audit["accepted"]
        ),
        "production_ready": False,
        "generated_root": str(generated_root),
        "forcefield_dir": str(ff_dir),
        "forcefield_name": forcefield_name,
        "removed_stale_forcefields": removed_stale_forcefields,
        "source_forcefield": str(source_ff),
        "source_forcefield_resolution": bonded_coverage_audit.get(
            "source_forcefield_resolution"
        ),
        "aminoacids_rtp": str(ff_dir / "aminoacids.rtp"),
        "specbond_dat": str(ff_dir / "specbond.dat"),
        "top_level_specbond_dat": str(generated_root / "specbond.dat"),
        "cross_special_bond_improper_templates": str(
            improper_template_destination
        ),
        "residuetypes_dat": str(generated_root / "residuetypes.dat"),
        "residue_count": len(residue_rows),
        "active_atom_type_count": len(active_types),
        "missing_atomtype_rows": missing_atomtypes,
        "missing_atomtypes_atp_rows": missing_atp_types,
        "foyer_gromacs_type_mapping_audit": str(
            package_dir / "foyer_gromacs_type_mapping_audit.json"
        ),
        "foyer_gromacs_type_mapping_accepted": mapping_audit["accepted"],
        "gromacs_bonded_classes": sorted(
            {
                str(row["gromacs_bonded_class"])
                for row in mapping_audit["rows"]
            }
        ),
        "bonded_parameter_overlay_audit": str(
            generated_root / "bonded_parameter_overlay_audit.json"
        ),
        "bonded_parameter_overlay_applied_count": bonded_overlay_audit[
            "applied_row_count"
        ],
        "bonded_parameter_overlay_classification": bonded_overlay_audit[
            "classification"
        ],
        "bonded_parameter_coverage_audit": str(
            package_dir / "cu_state_bonded_coverage.json"
        ),
        "bonded_parameter_coverage_accepted": bonded_coverage_audit["accepted"],
        "wildcard_class_extension_audit": str(
            generated_root / "wildcard_class_extension_audit.json"
        ),
        "wildcard_class_extension_applied": wildcard_extension_audit["applied"],
        "wildcard_class_extension_applied_count": wildcard_extension_audit[
            "applied_row_count"
        ],
        "wildcard_class_extension_classification": wildcard_extension_audit[
            "classification"
        ],
        "clp_ionic_parameter_layer_audit": str(
            generated_root / "clp_ionic_parameter_layer_audit.json"
        ),
        "clp_ionic_parameter_layer_applied": clp_layer_audit["applied"],
        "clp_ionic_parameter_layer_accepted": clp_layer_audit["accepted"],
        "draft_audit": str(draft_audit_path),
        "caveat": (
            "This package is ready for pdb2gmx probing, but production readiness still "
            "requires RESP charge replacement, parameter-completeness checks, pdb2gmx "
            "success, a native-parameter completeness gate, cleanup, and final QC. "
            + (
                "The user-selected LigParGen provisional bonded layer is installed; "
                "it is not a junction-specific QM fit and remains a production caveat. "
                if bonded_overlay_audit["applied"] else
                "No chemistry-specific bonded parameter overlay is applied automatically. "
            )
            +
            "Any required wildcard class extension is materialized from the same "
            "accepted native-GROMACS resolver used by the pre-RESP coverage gate."
        ),
    }
    write_json(generated_root / "cu_state_gromacs_forcefield_package_audit.json", audit)
    write_json(package_dir / "cu_state_gromacs_forcefield_package_audit.json", audit)
    # Compatibility alias for historical callers; contents use the generic schema.
    write_json(package_dir / "system181_gromacs_forcefield_package_audit.json", audit)
    return audit
