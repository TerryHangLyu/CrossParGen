from __future__ import annotations

import argparse
import collections
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


DYNAMIC = Path(__file__).resolve().parents[1] / "dynamic_reachable_crosslinking_v1"
sys.path.insert(0, str(DYNAMIC))
import plan_final_extensible as final_contract  # noqa: E402
import plan_staged_reachable as planner  # noqa: E402

from crosspargen.audit import utc_timestamp  # noqa: E402
from crosspargen.v5_balanced_selector import build_site_inventory  # noqa: E402


LAYER_COUNT = 10
GUIDE_STAGES = (40, 80, 100, 110, 120)
ALLOWED_STAGE_TARGETS = tuple(range(40, 121, 5))
ALL_DISTANCE_PER_GROUP_LIMIT = 30
GUIDE_POLICY = "layered_reachable_nested_20nm_guide_v1"
MATERIALIZED_POLICY = "layered_reachable_materialized_10_20A_v1"


def edge_key(edge: dict[str, Any]) -> tuple[tuple[int, int], tuple[int, int]]:
    return tuple(
        sorted(
            (
                planner.endpoint_key(edge["site_a"]),
                planner.endpoint_key(edge["site_b"]),
            )
        )
    )


def layer_index(site: dict[str, Any], box_z_a: float) -> int:
    return max(
        0,
        min(LAYER_COUNT - 1, int(LAYER_COUNT * float(site["z_A"]) / box_z_a)),
    )


def edge_layers(edge: dict[str, Any], box_z_a: float) -> tuple[int, int, int]:
    layer_a = layer_index(edge["site_a"], box_z_a)
    layer_b = layer_index(edge["site_b"], box_z_a)
    center_z = 0.5 * (
        float(edge["site_a"]["z_A"]) + float(edge["site_b"]["z_A"])
    )
    center = max(
        0,
        min(LAYER_COUNT - 1, int(LAYER_COUNT * center_z / box_z_a)),
    )
    return layer_a, layer_b, center


def layer_targets(target_crosslinks: int) -> dict[str, int]:
    endpoint_average = 2.0 * target_crosslinks / LAYER_COUNT
    center_average = target_crosslinks / LAYER_COUNT
    return {
        "endpoint_lower": max(0, math.floor(endpoint_average) - 4),
        "endpoint_upper": math.ceil(endpoint_average) + 4,
        "center_lower": max(1, math.floor(center_average) - 4),
        "center_upper": math.ceil(center_average) + 4,
        "interface_bridge_minimum": max(1, target_crosslinks // 40),
    }


def layer_metrics(edges: list[dict[str, Any]], box_z_a: float) -> dict[str, Any]:
    endpoints = collections.Counter()
    centers = collections.Counter()
    interfaces = collections.Counter()
    for edge in edges:
        layer_a, layer_b, center = edge_layers(edge, box_z_a)
        endpoints[layer_a] += 1
        endpoints[layer_b] += 1
        centers[center] += 1
        for interface in range(min(layer_a, layer_b), max(layer_a, layer_b)):
            interfaces[interface] += 1
    return {
        "layer_count": LAYER_COUNT,
        "endpoint_counts": [endpoints[layer] for layer in range(LAYER_COUNT)],
        "crosslink_center_counts": [centers[layer] for layer in range(LAYER_COUNT)],
        "adjacent_interface_bridge_counts": [
            interfaces[interface] for interface in range(LAYER_COUNT - 1)
        ],
    }


def layer_contract_failures(
    edges: list[dict[str, Any]], target_crosslinks: int, box_z_a: float
) -> list[str]:
    targets = layer_targets(target_crosslinks)
    metrics = layer_metrics(edges, box_z_a)
    failures: list[str] = []
    if any(
        not targets["endpoint_lower"] <= count <= targets["endpoint_upper"]
        for count in metrics["endpoint_counts"]
    ):
        failures.append("z_layer_endpoint_counts")
    if any(
        not targets["center_lower"] <= count <= targets["center_upper"]
        for count in metrics["crosslink_center_counts"]
    ):
        failures.append("z_layer_crosslink_center_counts")
    if any(
        count < targets["interface_bridge_minimum"]
        for count in metrics["adjacent_interface_bridge_counts"]
    ):
        failures.append("z_layer_interface_bridges")
    return failures


def select_layered(
    candidates: list[dict[str, Any]],
    prior: list[dict[str, Any]],
    target_crosslinks: int,
    box_z_a: float,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    targets = planner.stage_targets(target_crosslinks)
    layer_target = layer_targets(target_crosslinks)
    counts = planner.accumulated_counts(prior)
    additions = target_crosslinks - len(prior)
    if additions <= 0:
        raise ValueError("Target must exceed prior cumulative crosslink count")

    pair_keys = [
        (a, b)
        for a in range(planner.CHAIN_COUNT)
        for b in range(a + 1, planner.CHAIN_COUNT)
    ]
    pair_variable = {
        pair: len(candidates) + index for index, pair in enumerate(pair_keys)
    }
    variable_count = len(candidates) + len(pair_keys)
    objective = np.zeros(variable_count, dtype=float)
    for index, edge in enumerate(candidates):
        layer_a, layer_b, _center = edge_layers(edge, box_z_a)
        interface_reward = 1.0 if layer_a != layer_b else 0.0
        objective[index] = (
            (float(edge["distance_A"]) - planner.IDEAL_ENDPOINT_DISTANCE_A) ** 2
            + 0.01 * float(edge["z_gap_A"]) ** 2
            - 0.1 * interface_reward
            + 1.0e-9 * int(edge["candidate_order"])
        )
    for index in pair_variable.values():
        objective[index] = -0.25

    rows: list[tuple[dict[int, float], float, float, str]] = []

    def add(
        coefficients: dict[int, float], lower: float, upper: float, label: str
    ) -> None:
        rows.append((coefficients, lower, upper, label))

    add(
        {index: 1.0 for index in range(len(candidates))},
        additions,
        additions,
        "addition_count",
    )
    endpoint_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    chain_to_edges: dict[int, list[int]] = collections.defaultdict(list)
    branch_to_edges: dict[int, list[int]] = collections.defaultdict(list)
    sequence_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    pair_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    layer_endpoint_coefficients = [collections.Counter() for _ in range(LAYER_COUNT)]
    layer_center_edges: list[list[int]] = [[] for _ in range(LAYER_COUNT)]
    interface_edges: list[list[int]] = [[] for _ in range(LAYER_COUNT - 1)]
    for index, edge in enumerate(candidates):
        pair_to_edges[planner.pair_key(edge)].append(index)
        layer_a, layer_b, center = edge_layers(edge, box_z_a)
        layer_endpoint_coefficients[layer_a][index] += 1.0
        layer_endpoint_coefficients[layer_b][index] += 1.0
        layer_center_edges[center].append(index)
        for interface in range(min(layer_a, layer_b), max(layer_a, layer_b)):
            interface_edges[interface].append(index)
        for side in ("site_a", "site_b"):
            site = edge[side]
            endpoint_to_edges[planner.endpoint_key(site)].append(index)
            chain_to_edges[int(site["chain_index"])].append(index)
            branch_to_edges[planner.branch_index(site)].append(index)
            sequence_to_edges[planner.sequence_bin(site)].append(index)

    for endpoint, edges in endpoint_to_edges.items():
        add({index: 1.0 for index in edges}, 0.0, 1.0, f"endpoint:{endpoint}")
    for chain in range(planner.CHAIN_COUNT):
        lower, upper = targets["per_chain_bounds"]
        add(
            {index: 1.0 for index in chain_to_edges[chain]},
            max(0, lower - counts["chain"][chain]),
            upper - counts["chain"][chain],
            f"chain:{chain}",
        )
    for branch, (lower, upper) in targets["per_branch_bounds"].items():
        add(
            {index: 1.0 for index in branch_to_edges[branch]},
            max(0, lower - counts["branch"][branch]),
            upper - counts["branch"][branch],
            f"branch:{branch}",
        )
    for sequence_bin, edges in sequence_to_edges.items():
        add(
            {index: 1.0 for index in edges},
            0.0,
            planner.MAX_SEQUENCE_BIN_COUNT - counts["seq_bin"][sequence_bin],
            f"sequence_bin:{sequence_bin}",
        )

    prior_covered = {pair for pair, count in counts["pair"].items() if count > 0}
    for pair in pair_keys:
        edges = pair_to_edges.get(pair, [])
        remaining = targets["pair_max"] - counts["pair"][pair]
        if edges:
            add({index: 1.0 for index in edges}, 0.0, remaining, f"pair_max:{pair}")
        y = pair_variable[pair]
        if pair in prior_covered:
            add({y: 1.0}, 1.0, 1.0, f"pair_used_prior:{pair}")
        elif not edges:
            add({y: 1.0}, 0.0, 0.0, f"pair_unavailable:{pair}")
        else:
            coefficients = {index: 1.0 for index in edges}
            coefficients[y] = -float(max(1, remaining))
            add(coefficients, -math.inf, 0.0, f"pair_edge_implies_used:{pair}")
            coefficients = {index: -1.0 for index in edges}
            coefficients[y] = 1.0
            add(coefficients, -math.inf, 0.0, f"pair_used_implies_edge:{pair}")
    add(
        {pair_variable[pair]: 1.0 for pair in pair_keys},
        targets["pair_coverage"],
        math.inf,
        "pair_coverage",
    )
    for chain in range(planner.CHAIN_COUNT):
        add(
            {pair_variable[pair]: 1.0 for pair in pair_keys if chain in pair},
            targets["partner_degree"],
            math.inf,
            f"partner_degree:{chain}",
        )

    prior_layers = layer_metrics(prior, box_z_a)
    for layer in range(LAYER_COUNT):
        add(
            dict(layer_endpoint_coefficients[layer]),
            max(
                0,
                layer_target["endpoint_lower"]
                - prior_layers["endpoint_counts"][layer],
            ),
            layer_target["endpoint_upper"]
            - prior_layers["endpoint_counts"][layer],
            f"z_layer_endpoints:{layer}",
        )
        add(
            {index: 1.0 for index in layer_center_edges[layer]},
            max(
                0,
                layer_target["center_lower"]
                - prior_layers["crosslink_center_counts"][layer],
            ),
            layer_target["center_upper"]
            - prior_layers["crosslink_center_counts"][layer],
            f"z_layer_centers:{layer}",
        )
    for interface in range(LAYER_COUNT - 1):
        add(
            {index: 1.0 for index in interface_edges[interface]},
            max(
                0,
                layer_target["interface_bridge_minimum"]
                - prior_layers["adjacent_interface_bridge_counts"][interface],
            ),
            math.inf,
            f"z_interface:{interface}",
        )

    row_indices: list[int] = []
    col_indices: list[int] = []
    data: list[float] = []
    lower = np.empty(len(rows), dtype=float)
    upper = np.empty(len(rows), dtype=float)
    for row_index, (coefficients, row_lower, row_upper, _label) in enumerate(rows):
        lower[row_index] = row_lower
        upper[row_index] = row_upper
        for column, value in coefficients.items():
            row_indices.append(row_index)
            col_indices.append(column)
            data.append(value)
    matrix = coo_array(
        (data, (row_indices, col_indices)), shape=(len(rows), variable_count)
    ).tocsr()
    result = milp(
        c=objective,
        integrality=np.ones(variable_count, dtype=np.uint8),
        bounds=Bounds(np.zeros(variable_count), np.ones(variable_count)),
        constraints=LinearConstraint(matrix, lower, upper),
        options={"time_limit": 300.0, "mip_rel_gap": 0.0, "presolve": True},
    )
    audit = {
        "success": bool(result.success),
        "status": int(result.status),
        "message": str(result.message),
        "objective": float(result.fun) if result.fun is not None else None,
        "candidate_count": len(candidates),
        "variable_count": variable_count,
        "constraint_count": len(rows),
        "target": targets,
        "layer_target": layer_target,
        "addition_count": additions,
    }
    if result.x is None:
        raise RuntimeError(f"Layered reachable MILP failed: {audit}")
    selected = [
        candidates[index]
        for index in range(len(candidates))
        if float(result.x[index]) > 0.5
    ]
    if len(selected) != additions:
        raise RuntimeError(f"MILP selected {len(selected)} additions, expected {additions}")
    return selected, audit


def solve_nested(
    source_gro: Path, selector_config: Path, output: Path
) -> dict[str, Any]:
    candidates, box_a = final_contract.all_distance_candidates(
        source_gro,
        selector_config,
        [],
        per_group_limit=ALL_DISTANCE_PER_GROUP_LIMIT,
    )
    final_edges, final_solver = select_layered(candidates, [], 120, float(box_a[2]))
    stages: dict[str, Any] = {}
    prior: list[dict[str, Any]] = []
    solvers: dict[str, Any] = {"120_joint": final_solver}
    final_by_key = {edge_key(edge): edge for edge in final_edges}
    for target in GUIDE_STAGES:
        remaining = [
            edge for key, edge in final_by_key.items() if key not in {edge_key(e) for e in prior}
        ]
        additions, solver = select_layered(remaining, prior, target, float(box_a[2]))
        prior = prior + additions
        failures = final_contract.stage_contract_failures(prior, target)
        failures.extend(layer_contract_failures(prior, target, float(box_a[2])))
        if failures:
            raise RuntimeError(f"Nested stage {target} failed validation: {failures}")
        stages[str(target)] = {
            "target_crosslink_count": target,
            "selected_edges": list(prior),
            "topology_metrics": planner.topology_metrics(prior),
            "layer_targets": layer_targets(target),
            "layer_metrics": layer_metrics(prior, float(box_a[2])),
        }
        solvers[str(target)] = solver
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_layered_reachable_nested_guide",
        "policy_version": GUIDE_POLICY,
        "accepted": False,
        "guide_only": True,
        "reason_not_accepted": (
            "Every stage must refresh current coordinates and revalidate 10-20 A "
            "before covalent materialization"
        ),
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "box_A": [float(value) for value in box_a],
        "layer_count": LAYER_COUNT,
        "candidate_count": len(candidates),
        "candidate_mode": "all_distance_guide_only_reduced_per_chain_branch_group",
        "solvers": solvers,
        "stages": stages,
    }
    planner.write_json(output, payload)
    return payload


def materialize(
    source_gro: Path,
    selector_config: Path,
    guide_path: Path,
    target: int,
    prior_plan: Path | None,
    output: Path,
) -> dict[str, Any]:
    guide = planner.read_json(guide_path)
    guided = guide["stages"][str(target)]["selected_edges"]
    prior = planner.load_prior(prior_plan)
    prior_keys = {edge_key(edge) for edge in prior}
    guided_keys = {edge_key(edge) for edge in guided}
    if not prior_keys.issubset(guided_keys):
        raise ValueError("Prior plan is not a subset of the nested guide stage")
    definition = planner.site_definition(selector_config)
    sites, _residues, box_a = build_site_inventory(
        source_gro,
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    by_endpoint = {planner.endpoint_key(site): site for site in sites}
    refreshed: list[dict[str, Any]] = []
    new_distances: list[float] = []
    for order, old_edge in enumerate(guided):
        endpoint_a = planner.endpoint_key(old_edge["site_a"])
        endpoint_b = planner.endpoint_key(old_edge["site_b"])
        site_a = by_endpoint[endpoint_a]
        site_b = by_endpoint[endpoint_b]
        dx = float(site_b["x_A"]) - float(site_a["x_A"])
        dy = float(site_b["y_A"]) - float(site_a["y_A"])
        dz = float(site_b["z_A"]) - float(site_a["z_A"])
        dx -= round(dx / float(box_a[0])) * float(box_a[0])
        dy -= round(dy / float(box_a[1])) * float(box_a[1])
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        edge = {
            "candidate_order": order,
            "site_a": dict(site_a),
            "site_b": dict(site_b),
            "distance_A": distance,
            "z_gap_A": abs(dz),
            "distance_strain_A": abs(distance - planner.IDEAL_ENDPOINT_DISTANCE_A),
            "coordinates_refreshed_from_current_source": True,
            "nested_guide": str(guide_path),
        }
        refreshed.append(edge)
        if edge_key(edge) not in prior_keys:
            new_distances.append(distance)
    for link_id, edge in enumerate(refreshed):
        edge["link_id"] = link_id
        edge["selected_stage_crosslinks"] = target
    failures = final_contract.stage_contract_failures(refreshed, target)
    failures.extend(layer_contract_failures(refreshed, target, float(box_a[2])))
    if any(
        not planner.MIN_REACHABLE_DISTANCE_A
        <= distance
        <= planner.MAX_REACHABLE_DISTANCE_A
        for distance in new_distances
    ):
        failures.append("new_edge_reachable_distance")
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_layered_reachable_materialized_plan",
        "policy_version": MATERIALIZED_POLICY,
        "accepted": not failures,
        "failures": failures,
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "guide": str(guide_path),
        "guide_sha256": planner.sha256(guide_path),
        "prior_plan": str(prior_plan) if prior_plan else None,
        "prior_plan_sha256": planner.sha256(prior_plan) if prior_plan else None,
        "target_crosslink_count": target,
        "prior_crosslink_count": len(prior),
        "new_crosslink_count": target - len(prior),
        "new_edge_distance_A": {
            "minimum": min(new_distances),
            "maximum": max(new_distances),
        },
        "box_A": [float(value) for value in box_a],
        "metrics": planner.topology_metrics(refreshed),
        "layer_targets": layer_targets(target),
        "layer_metrics": layer_metrics(refreshed, float(box_a[2])),
        "selected_edges": refreshed,
    }
    planner.write_json(output, payload)
    planner.write_csv(output.with_suffix(".csv"), refreshed)
    return payload


def plan_current_stage(
    source_gro: Path,
    selector_config: Path,
    target: int,
    prior_plan: Path | None,
    output: Path,
) -> dict[str, Any]:
    prior = planner.load_prior(prior_plan)
    failures: list[str] = []
    definition = planner.site_definition(selector_config)
    _sites, reachable_candidates, box_a = planner.candidate_edges(
        source_gro, definition, prior
    )
    completion_solver: dict[str, Any] | None = None
    completion_metrics: dict[str, Any] | None = None
    completion_layer_metrics: dict[str, Any] | None = None
    if target < planner.FINAL_CROSSLINKS:
        try:
            additions, stage_solver = select_layered(
                reachable_candidates, prior, target, float(box_a[2])
            )
        except RuntimeError as exc:
            additions = []
            stage_solver = {"error": str(exc)}
        if additions:
            proposed = prior + additions
            future_candidates, future_box = final_contract.all_distance_candidates(
                source_gro,
                selector_config,
                proposed,
                per_group_limit=ALL_DISTANCE_PER_GROUP_LIMIT,
            )
            try:
                future, completion_solver = select_layered(
                    future_candidates,
                    proposed,
                    planner.FINAL_CROSSLINKS,
                    float(future_box[2]),
                )
                completion = proposed + future
                completion_failures = final_contract.stage_contract_failures(
                    completion, planner.FINAL_CROSSLINKS
                )
                completion_failures.extend(
                    layer_contract_failures(
                        completion,
                        planner.FINAL_CROSSLINKS,
                        float(future_box[2]),
                    )
                )
                if completion_failures:
                    failures.append("layered_final_completion_contract")
                completion_metrics = planner.topology_metrics(completion)
                completion_layer_metrics = layer_metrics(
                    completion, float(future_box[2])
                )
            except RuntimeError as exc:
                completion_solver = {"error": str(exc)}
                failures.append("layered_final_completion_infeasible")
    else:
        additions, stage_solver = select_layered(
            reachable_candidates, prior, target, float(box_a[2])
        )
    selected = prior + additions
    failures.extend(final_contract.stage_contract_failures(selected, target))
    failures.extend(layer_contract_failures(selected, target, float(box_a[2])))
    if not additions:
        failures.append("layered_current_reachable_stage_infeasible")
    for link_id, edge in enumerate(selected):
        edge["link_id"] = link_id
        edge["selected_stage_crosslinks"] = target
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_layered_current_reachable_stage_plan",
        "policy_version": MATERIALIZED_POLICY,
        "accepted": not failures,
        "failures": failures,
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "prior_plan": str(prior_plan) if prior_plan else None,
        "prior_plan_sha256": planner.sha256(prior_plan) if prior_plan else None,
        "target_crosslink_count": target,
        "prior_crosslink_count": len(prior),
        "new_crosslink_count": len(additions),
        "candidate_count": len(reachable_candidates),
        "all_distance_per_group_limit": ALL_DISTANCE_PER_GROUP_LIMIT,
        "planning_order": "current_reachable_stage_then_final_completion_proof",
        "new_edge_distance_A": {
            "minimum": (
                min(float(edge["distance_A"]) for edge in additions)
                if additions
                else None
            ),
            "maximum": (
                max(float(edge["distance_A"]) for edge in additions)
                if additions
                else None
            ),
        },
        "box_A": [float(value) for value in box_a],
        "stage_solver": stage_solver,
        "metrics": planner.topology_metrics(selected),
        "layer_targets": layer_targets(target),
        "layer_metrics": layer_metrics(selected, float(box_a[2])),
        "final_completion_proven": bool(
            target == planner.FINAL_CROSSLINKS
            or (
                completion_solver
                and "error" not in completion_solver
                and completion_metrics is not None
            )
        ),
        "final_completion_solver": completion_solver,
        "final_completion_metrics": completion_metrics,
        "final_completion_layer_metrics": completion_layer_metrics,
        "selected_edges": selected,
    }
    planner.write_json(output, payload)
    planner.write_csv(output.with_suffix(".csv"), selected)
    return payload


def main() -> int:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    solve = subparsers.add_parser("solve")
    solve.add_argument("--source-gro", type=Path, required=True)
    solve.add_argument("--selector-config", type=Path, required=True)
    solve.add_argument("--out", type=Path, required=True)
    materialize_parser = subparsers.add_parser("materialize")
    materialize_parser.add_argument("--source-gro", type=Path, required=True)
    materialize_parser.add_argument("--selector-config", type=Path, required=True)
    materialize_parser.add_argument("--guide", type=Path, required=True)
    materialize_parser.add_argument(
        "--target-crosslinks", type=int, choices=ALLOWED_STAGE_TARGETS, required=True
    )
    materialize_parser.add_argument("--prior-plan", type=Path)
    materialize_parser.add_argument("--out", type=Path, required=True)
    stage_parser = subparsers.add_parser("plan-stage")
    stage_parser.add_argument("--source-gro", type=Path, required=True)
    stage_parser.add_argument("--selector-config", type=Path, required=True)
    stage_parser.add_argument(
        "--target-crosslinks", type=int, choices=ALLOWED_STAGE_TARGETS, required=True
    )
    stage_parser.add_argument("--prior-plan", type=Path)
    stage_parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "solve":
        payload = solve_nested(
            args.source_gro.resolve(), args.selector_config.resolve(), args.out.resolve()
        )
        print(
            f"guide=True stages={list(payload['stages'])} "
            f"candidate_count={payload['candidate_count']} out={args.out.resolve()}"
        )
        return 0
    if args.command == "materialize":
        payload = materialize(
            args.source_gro.resolve(),
            args.selector_config.resolve(),
            args.guide.resolve(),
            args.target_crosslinks,
            args.prior_plan.resolve() if args.prior_plan else None,
            args.out.resolve(),
        )
    else:
        payload = plan_current_stage(
            args.source_gro.resolve(),
            args.selector_config.resolve(),
            args.target_crosslinks,
            args.prior_plan.resolve() if args.prior_plan else None,
            args.out.resolve(),
        )
    print(
        f"accepted={payload['accepted']} target={args.target_crosslinks} "
        f"failures={payload['failures']} out={args.out.resolve()}"
    )
    return 0 if payload["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
