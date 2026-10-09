from __future__ import annotations

import argparse
import collections
import itertools
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

import plan_staged_reachable as planner
from crosspargen.audit import utc_timestamp
from crosspargen.v5_balanced_selector import build_site_inventory


GUIDE_POLICY = "final_extensible_all_distance_guide_v1"
MATERIALIZED_POLICY = "guided_dynamic_reachable_xlink_10_20A_v1"


def all_distance_candidates(
    source_gro: Path,
    selector_config: Path,
    prior: list[dict[str, Any]],
    *,
    per_group_limit: int = 20,
) -> tuple[list[dict[str, Any]], list[float]]:
    definition = planner.site_definition(selector_config)
    sites, _residues, box_a = build_site_inventory(
        source_gro,
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    used = {
        planner.endpoint_key(edge[side])
        for edge in prior
        for side in ("site_a", "site_b")
    }
    grouped: dict[tuple[int, int, int, int], list[dict[str, Any]]] = (
        collections.defaultdict(list)
    )
    order = 0
    for site_a, site_b in itertools.combinations(sites, 2):
        chain_a = int(site_a["chain_index"])
        chain_b = int(site_b["chain_index"])
        if chain_a == chain_b:
            continue
        key_a = planner.endpoint_key(site_a)
        key_b = planner.endpoint_key(site_b)
        if key_a in used or key_b in used:
            continue
        branch_a = planner.branch_index(site_a)
        branch_b = planner.branch_index(site_b)
        if (
            branch_a not in planner.TARGET_BRANCHES
            or branch_b not in planner.TARGET_BRANCHES
        ):
            continue
        if chain_a > chain_b:
            site_a, site_b = site_b, site_a
            chain_a, chain_b = chain_b, chain_a
            branch_a, branch_b = branch_b, branch_a
        dx = float(site_b["x_A"]) - float(site_a["x_A"])
        dy = float(site_b["y_A"]) - float(site_a["y_A"])
        dz = float(site_b["z_A"]) - float(site_a["z_A"])
        dx -= round(dx / float(box_a[0])) * float(box_a[0])
        dy -= round(dy / float(box_a[1])) * float(box_a[1])
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        grouped[(chain_a, chain_b, branch_a, branch_b)].append(
            {
                "candidate_order": order,
                "site_a": dict(site_a),
                "site_b": dict(site_b),
                "distance_A": distance,
                "z_gap_A": abs(dz),
                "distance_strain_A": abs(
                    distance - planner.IDEAL_ENDPOINT_DISTANCE_A
                ),
            }
        )
        order += 1
    reduced: list[dict[str, Any]] = []
    for edges in grouped.values():
        edges.sort(
            key=lambda edge: (
                float(edge["distance_A"]),
                int(edge["candidate_order"]),
            )
        )
        reduced.extend(edges[:per_group_limit])
    reduced.sort(key=lambda edge: int(edge["candidate_order"]))
    for order, edge in enumerate(reduced):
        edge["candidate_order"] = order
    return reduced, [float(value) for value in box_a]


def stage_contract_failures(
    edges: list[dict[str, Any]], target_crosslinks: int
) -> list[str]:
    targets = planner.stage_targets(target_crosslinks)
    metrics = planner.topology_metrics(edges)
    counts = planner.accumulated_counts(edges)
    failures: list[str] = []
    if len(edges) != target_crosslinks:
        failures.append("crosslink_count")
    lower, upper = targets["per_chain_bounds"]
    if any(not lower <= counts["chain"][chain] <= upper for chain in range(10)):
        failures.append("chain_endpoint_counts")
    for branch, (branch_lower, branch_upper) in targets[
        "per_branch_bounds"
    ].items():
        if not branch_lower <= counts["branch"][branch] <= branch_upper:
            failures.append("branch_endpoint_counts")
            break
    if any(count > planner.MAX_SEQUENCE_BIN_COUNT for count in counts["seq_bin"].values()):
        failures.append("sequence_bin_count")
    if metrics["pair_coverage"] < targets["pair_coverage"]:
        failures.append("pair_coverage")
    if metrics["maximum_pair_count"] > targets["pair_max"]:
        failures.append("pair_max")
    if min(metrics["partner_degrees"].values()) < targets["partner_degree"]:
        failures.append("partner_degree")
    if not metrics["chain_graph_connected"]:
        failures.append("chain_graph_connected")
    endpoint_counts = collections.Counter(
        planner.endpoint_key(edge[side])
        for edge in edges
        for side in ("site_a", "site_b")
    )
    if any(count != 1 for count in endpoint_counts.values()):
        failures.append("endpoint_uniqueness")
    return failures


def endpoint_pair(edge: dict[str, Any]) -> tuple[tuple[int, int], tuple[int, int]]:
    return planner.endpoint_key(edge["site_a"]), planner.endpoint_key(edge["site_b"])


def guide(source_gro: Path, selector_config: Path, prior_plan: Path, out: Path) -> None:
    prior = planner.load_prior(prior_plan)
    if len(prior) != 110:
        raise ValueError("Final-extensible guide requires a 110-link prior plan")
    candidates, box_a = all_distance_candidates(source_gro, selector_config, prior)
    final_additions, solver = planner.select_additions(
        candidates, prior, planner.FINAL_CROSSLINKS
    )
    valid_subsets: list[tuple[tuple[float, float], tuple[dict[str, Any], ...]]] = []
    for subset in itertools.combinations(final_additions, 5):
        failures = stage_contract_failures(prior + list(subset), 115)
        if not failures:
            distances = [float(edge["distance_A"]) for edge in subset]
            valid_subsets.append(((max(distances), sum(distances)), subset))
    if not valid_subsets:
        raise RuntimeError("Final solution has no stage-115-compatible five-edge subset")
    _score, selected_subset = min(valid_subsets, key=lambda row: row[0])
    selected_keys = {endpoint_pair(edge) for edge in selected_subset}
    remaining = [
        edge for edge in final_additions if endpoint_pair(edge) not in selected_keys
    ]
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_final_extensible_crosslink_guide",
        "policy_version": GUIDE_POLICY,
        "accepted": False,
        "guide_only": True,
        "reason_not_accepted": (
            "All-distance edges guide precontact only; every edge must be materialized "
            "at 10-20 A before covalent construction"
        ),
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "prior_plan": str(prior_plan),
        "prior_plan_sha256": planner.sha256(prior_plan),
        "box_A": box_a,
        "candidate_count": len(candidates),
        "solver": solver,
        "stage_115_additions": list(selected_subset),
        "stage_120_additions": remaining,
        "final_metrics": planner.topology_metrics(prior + final_additions),
        "stage_115_metrics": planner.topology_metrics(prior + list(selected_subset)),
    }
    planner.write_json(out, payload)
    print(
        f"guide=True candidates={len(candidates)} "
        f"stage115_max_A={max(float(e['distance_A']) for e in selected_subset):.3f} "
        f"final_max_A={max(float(e['distance_A']) for e in final_additions):.3f} "
        f"out={out}"
    )


def stage_guide(
    source_gro: Path,
    selector_config: Path,
    prior_plan: Path,
    target_crosslinks: int,
    out: Path,
) -> None:
    prior = planner.load_prior(prior_plan)
    if target_crosslinks - len(prior) != 5:
        raise ValueError("A staged guide must add exactly five crosslinks")
    candidates, box_a = all_distance_candidates(source_gro, selector_config, prior)
    additions, solver = planner.select_additions(candidates, prior, target_crosslinks)
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_all_distance_stage_guide",
        "policy_version": GUIDE_POLICY,
        "accepted": False,
        "guide_only": True,
        "reason_not_accepted": (
            "All-distance edges guide precontact only; every edge must be materialized "
            "at 10-20 A before covalent construction"
        ),
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "prior_plan": str(prior_plan),
        "prior_plan_sha256": planner.sha256(prior_plan),
        "prior_crosslink_count": len(prior),
        "target_crosslink_count": target_crosslinks,
        "box_A": box_a,
        "candidate_count": len(candidates),
        "solver": solver,
        "stage_additions": additions,
        "stage_metrics": planner.topology_metrics(prior + additions),
    }
    planner.write_json(out, payload)
    print(
        f"guide=True target={target_crosslinks} candidates={len(candidates)} "
        f"addition_max_A={max(float(e['distance_A']) for e in additions):.3f} "
        f"out={out}"
    )


def materialize(
    source_gro: Path,
    selector_config: Path,
    prior_plan: Path,
    guide_path: Path,
    target_crosslinks: int,
    out: Path,
) -> None:
    prior = planner.load_prior(prior_plan)
    guide_payload = planner.read_json(guide_path)
    key = (
        "stage_additions"
        if "stage_additions" in guide_payload
        else f"stage_{target_crosslinks}_additions"
    )
    guided = guide_payload[key]
    definition = planner.site_definition(selector_config)
    sites, _residues, box_a = build_site_inventory(
        source_gro,
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    by_endpoint = {planner.endpoint_key(site): site for site in sites}
    additions: list[dict[str, Any]] = []
    for order, old_edge in enumerate(guided):
        endpoint_a, endpoint_b = endpoint_pair(old_edge)
        site_a = by_endpoint[endpoint_a]
        site_b = by_endpoint[endpoint_b]
        dx = float(site_b["x_A"]) - float(site_a["x_A"])
        dy = float(site_b["y_A"]) - float(site_a["y_A"])
        dz = float(site_b["z_A"]) - float(site_a["z_A"])
        dx -= round(dx / float(box_a[0])) * float(box_a[0])
        dy -= round(dy / float(box_a[1])) * float(box_a[1])
        distance = math.sqrt(dx * dx + dy * dy + dz * dz)
        additions.append(
            {
                "candidate_order": order,
                "site_a": dict(site_a),
                "site_b": dict(site_b),
                "distance_A": distance,
                "z_gap_A": abs(dz),
                "distance_strain_A": abs(
                    distance - planner.IDEAL_ENDPOINT_DISTANCE_A
                ),
                "guided_from": str(guide_path),
                "coordinates_refreshed_from_current_source": True,
            }
        )
    selected = prior + additions
    for link_id, edge in enumerate(selected):
        edge["link_id"] = link_id
        edge["selected_stage_crosslinks"] = target_crosslinks
    failures = stage_contract_failures(selected, target_crosslinks)
    unreachable = [
        float(edge["distance_A"])
        for edge in additions
        if not planner.MIN_REACHABLE_DISTANCE_A
        <= float(edge["distance_A"])
        <= planner.MAX_REACHABLE_DISTANCE_A
    ]
    if unreachable:
        failures.append("reachable_distance")
    accepted = not failures
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_guided_dynamic_reachable_crosslink_plan",
        "policy_version": MATERIALIZED_POLICY,
        "accepted": accepted,
        "failures": failures,
        "source_gro": str(source_gro),
        "source_gro_sha256": planner.sha256(source_gro),
        "selector_config": str(selector_config),
        "selector_config_sha256": planner.sha256(selector_config),
        "prior_plan": str(prior_plan),
        "prior_plan_sha256": planner.sha256(prior_plan),
        "guide": str(guide_path),
        "guide_sha256": planner.sha256(guide_path),
        "prior_crosslink_count": len(prior),
        "target_crosslink_count": target_crosslinks,
        "new_crosslink_count": len(additions),
        "box_A": [float(value) for value in box_a],
        "reachable_distance_A": [
            planner.MIN_REACHABLE_DISTANCE_A,
            planner.MAX_REACHABLE_DISTANCE_A,
        ],
        "metrics": planner.topology_metrics(selected),
        "selected_edges": selected,
    }
    planner.write_json(out, payload)
    planner.write_csv(out.with_suffix(".csv"), selected)
    print(
        f"accepted={accepted} target={target_crosslinks} failures={failures} "
        f"addition_max_A={max(float(e['distance_A']) for e in additions):.3f} "
        f"out={out}"
    )
    if not accepted:
        raise SystemExit(2)


def main() -> int:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    guide_parser = subparsers.add_parser("guide")
    guide_parser.add_argument("--source-gro", type=Path, required=True)
    guide_parser.add_argument("--selector-config", type=Path, required=True)
    guide_parser.add_argument("--prior-plan", type=Path, required=True)
    guide_parser.add_argument("--out", type=Path, required=True)
    stage_guide_parser = subparsers.add_parser("guide-stage")
    stage_guide_parser.add_argument("--source-gro", type=Path, required=True)
    stage_guide_parser.add_argument("--selector-config", type=Path, required=True)
    stage_guide_parser.add_argument("--prior-plan", type=Path, required=True)
    stage_guide_parser.add_argument("--target-crosslinks", type=int, required=True)
    stage_guide_parser.add_argument("--out", type=Path, required=True)
    materialize_parser = subparsers.add_parser("materialize")
    materialize_parser.add_argument("--source-gro", type=Path, required=True)
    materialize_parser.add_argument("--selector-config", type=Path, required=True)
    materialize_parser.add_argument("--prior-plan", type=Path, required=True)
    materialize_parser.add_argument("--guide", type=Path, required=True)
    materialize_parser.add_argument(
        "--target-crosslinks", type=int, choices=range(40, 121, 5), required=True
    )
    materialize_parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "guide":
        guide(
            args.source_gro.resolve(),
            args.selector_config.resolve(),
            args.prior_plan.resolve(),
            args.out.resolve(),
        )
    elif args.command == "guide-stage":
        stage_guide(
            args.source_gro.resolve(),
            args.selector_config.resolve(),
            args.prior_plan.resolve(),
            args.target_crosslinks,
            args.out.resolve(),
        )
    else:
        materialize(
            args.source_gro.resolve(),
            args.selector_config.resolve(),
            args.prior_plan.resolve(),
            args.guide.resolve(),
            args.target_crosslinks,
            args.out.resolve(),
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
