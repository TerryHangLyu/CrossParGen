from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


RTP_BY_ROLE = {
    "starting": "CRS",
    "normal": "CRN",
    "ending": "CRE",
    "post_reaction_branching": "CRB",
    "post_reaction_crosslinker": "XLK",
}
RTP_ORDER = ("CRS", "CRN", "CRE", "CRB", "XLK")
REPRESENTATIVE_INSTANCE = {
    "CRS": "R0_CRU",
    "CRN": "R1_CRU",
    "CRE": "R2_CRU",
    "CRB": "A_R1_CRU_BRANCH",
    "XLK": "XL",
}


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _load_graph(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _edge_between(
    graph: dict[str, Any],
    left_instance: str,
    right_instance: str,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    nodes = {node["mol2_name"]: node for node in graph["nodes"]}
    matches: list[tuple[dict[str, Any], dict[str, Any], dict[str, Any]]] = []
    for edge in graph["edges"]:
        left = nodes[edge["a"]]
        right = nodes[edge["b"]]
        if (
            left["residue_instance_id"] == left_instance
            and right["residue_instance_id"] == right_instance
        ):
            matches.append((left, right, edge))
        elif (
            left["residue_instance_id"] == right_instance
            and right["residue_instance_id"] == left_instance
        ):
            matches.append((right, left, edge))
    if len(matches) != 1:
        raise ValueError(
            f"Expected one graph edge between {left_instance} and {right_instance}; "
            f"found {len(matches)}"
        )
    return matches[0]


def _degree_by_name(graph: dict[str, Any]) -> dict[str, int]:
    degree: dict[str, int] = defaultdict(int)
    for edge in graph["edges"]:
        degree[edge["a"]] += 1
        degree[edge["b"]] += 1
    return dict(degree)


def load_copolymer_schema(package_dir: Path, *, write_audit: bool = False) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    state_plan = json.loads(
        (package_dir / "residue_state_plan.json").read_text(encoding="utf-8")
    )
    role_to_state = {
        row["role"]: row["state"] for row in state_plan["residue_states"]
    }
    missing_roles = sorted(set(RTP_BY_ROLE) - set(role_to_state))
    if missing_roles:
        raise ValueError(f"Residue-state plan is missing roles: {missing_roles}")
    state_to_rtp = {
        role_to_state[role]: rtp for role, rtp in RTP_BY_ROLE.items()
    }
    rtp_to_state = {rtp: state for state, rtp in state_to_rtp.items()}

    ordinary_graph = _load_graph(package_dir / "ordinary_typing_model_graph.json")
    cross_graph = _load_graph(package_dir / "crosslinked_typing_model_graph.json")
    ordinary_head_left, ordinary_head_right, _ = _edge_between(
        ordinary_graph, "R0_CRU", "R1_CRU"
    )
    ordinary_tail_left, ordinary_tail_right, _ = _edge_between(
        ordinary_graph, "R1_CRU", "R2_CRU"
    )
    branch_head_left, branch_head_right, _ = _edge_between(
        cross_graph, "A_R0_CRU", "A_R1_CRU_BRANCH"
    )
    branch_tail_left, branch_tail_right, _ = _edge_between(
        cross_graph, "A_R1_CRU_BRANCH", "A_R2_CRU"
    )
    if ordinary_head_right["local_atom_name"] != ordinary_tail_right["local_atom_name"]:
        raise ValueError("Ordinary CRU head atom is inconsistent across residue states")
    if ordinary_head_left["local_atom_name"] != ordinary_tail_left["local_atom_name"]:
        raise ValueError("Ordinary CRU tail atom is inconsistent across residue states")
    if branch_head_left["local_atom_name"] != ordinary_head_left["local_atom_name"]:
        raise ValueError("Branch previous-residue tail does not match the ordinary tail atom")
    if branch_head_right["local_atom_name"] != ordinary_head_right["local_atom_name"]:
        raise ValueError("Branch head atom does not match the ordinary head atom")
    if branch_tail_left["local_atom_name"] != ordinary_tail_left["local_atom_name"]:
        raise ValueError("Branch tail atom does not match the ordinary tail atom")
    if branch_tail_right["local_atom_name"] != ordinary_tail_right["local_atom_name"]:
        raise ValueError("Branch next-residue head does not match the ordinary head atom")

    degree = _degree_by_name(cross_graph)
    special_bonds: list[dict[str, Any]] = []
    for side, branch_instance in (("A", "A_R1_CRU_BRANCH"), ("B", "B_R1_CRU_BRANCH")):
        branch_node, linker_node, edge = _edge_between(cross_graph, branch_instance, "XL")
        special_bonds.append(
            {
                "side": side,
                "branch_instance": branch_instance,
                "branch_atom": branch_node["local_atom_name"],
                "branch_element": branch_node["element"],
                "branch_existing_bonds": degree[branch_node["mol2_name"]] - 1,
                "branch_final_degree": degree[branch_node["mol2_name"]],
                "linker_atom": linker_node["local_atom_name"],
                "linker_element": linker_node["element"],
                "linker_existing_bonds": degree[linker_node["mol2_name"]] - 1,
                "linker_final_degree": degree[linker_node["mol2_name"]],
                "bond_order": edge["order"],
            }
        )
    branch_atoms = {row["branch_atom"] for row in special_bonds}
    if len(branch_atoms) != 1:
        raise ValueError(f"The two branch endpoints are not equivalent: {branch_atoms}")
    if len({row["linker_atom"] for row in special_bonds}) != 2:
        raise ValueError("Crosslinker does not expose two distinct endpoint atoms")

    atom_counts: dict[str, int] = {rtp: 0 for rtp in RTP_ORDER}
    for filename in (
        "ordinary_residue_atom_types.csv",
        "crosslinked_residue_atom_types.csv",
    ):
        for row in _read_csv(package_dir / filename):
            rtp = state_to_rtp.get(row["residue_state"])
            if rtp and row["residue_instance_id"] == REPRESENTATIVE_INSTANCE[rtp]:
                atom_counts[rtp] += 1
    if any(count <= 0 for count in atom_counts.values()):
        raise ValueError(f"Could not derive representative residue atom counts: {atom_counts}")

    normalized = json.loads(
        (package_dir / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    schema = {
        "created_at": utc_timestamp(),
        "polymer": state_plan["polymer"],
        "ordered_cu_count": state_plan["ordered_cu_count"],
        "branching_index": normalized["branching_index"],
        "state_to_rtp": state_to_rtp,
        "rtp_to_state": rtp_to_state,
        "rtp_order": list(RTP_ORDER),
        "representative_instance": REPRESENTATIVE_INSTANCE,
        "expected_atom_counts": atom_counts,
        "backbone": {
            "head_atom": ordinary_head_right["local_atom_name"],
            "tail_atom": ordinary_head_left["local_atom_name"],
            "branch_head_atom": branch_head_right["local_atom_name"],
            "branch_tail_atom": branch_tail_left["local_atom_name"],
        },
        "special_bonds": special_bonds,
        "target_distance_A": 1.43,
        "accepted": True,
    }
    if write_audit:
        write_json(package_dir / "workflow_schema.json", schema)
    return schema
