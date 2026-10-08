from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import plan_staged_reachable as planner
from crosspargen.audit import utc_timestamp


ORIGINAL_STAGE_TARGETS = planner.stage_targets


def intermediate_targets(target: int) -> dict[str, Any]:
    if target == 60:
        return {
            "crosslinks": 60,
            "per_chain": 12,
            "per_branch": {branch: 20 for branch in planner.TARGET_BRANCHES},
            "per_chain_bounds": [12, 12],
            "per_branch_bounds": {
                branch: [20, 20] for branch in planner.TARGET_BRANCHES
            },
            "pair_coverage": 25,
            "partner_degree": 4,
            "pair_max": 3,
        }
    return ORIGINAL_STAGE_TARGETS(target)


def edge_identity(edge: dict[str, Any]) -> tuple[tuple[int, int], tuple[int, int]]:
    return tuple(
        sorted(
            (
                planner.endpoint_key(edge["site_a"]),
                planner.endpoint_key(edge["site_b"]),
            )
        )
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--completion-plan", type=Path, required=True)
    parser.add_argument("--prior-plan", type=Path, required=True)
    parser.add_argument("--target-crosslinks", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    completion = planner.read_json(args.completion_plan.resolve())
    prior = planner.load_prior(args.prior_plan.resolve())
    prior_ids = {edge_identity(edge) for edge in prior}
    candidates = [
        edge
        for edge in completion["selected_edges"]
        if edge_identity(edge) not in prior_ids
    ]
    original_stage_targets = planner.stage_targets
    try:
        planner.stage_targets = intermediate_targets
        additions, solver = planner.select_additions(
            candidates, prior, args.target_crosslinks
        )
    finally:
        planner.stage_targets = original_stage_targets
    selected = prior + additions
    for link_id, edge in enumerate(selected):
        edge["link_id"] = link_id
        edge["selected_stage_crosslinks"] = args.target_crosslinks
    metrics = planner.topology_metrics(selected)
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_completion_preserving_stage_plan",
        "policy_version": "completion_preserving_batches_of_20_v1",
        "accepted": len(selected) == args.target_crosslinks,
        "source_gro": completion["source_gro"],
        "source_gro_sha256": completion["source_gro_sha256"],
        "selector_config": completion["selector_config"],
        "selector_config_sha256": completion["selector_config_sha256"],
        "completion_plan": str(args.completion_plan.resolve()),
        "completion_plan_sha256": planner.sha256(args.completion_plan.resolve()),
        "prior_plan": str(args.prior_plan.resolve()),
        "prior_crosslink_count": len(prior),
        "target_crosslink_count": args.target_crosslinks,
        "new_crosslink_count": len(additions),
        "box_A": completion["box_A"],
        "reachable_distance_A": completion["reachable_distance_A"],
        "ideal_endpoint_distance_A": completion["ideal_endpoint_distance_A"],
        "solver": solver,
        "metrics": metrics,
        "selected_edges": selected,
    }
    planner.write_json(args.out.resolve(), payload)
    planner.write_csv(args.out.resolve().with_suffix(".csv"), selected)
    print(
        f"accepted={payload['accepted']} total={len(selected)} "
        f"additions={len(additions)} coverage={metrics['pair_coverage']}"
    )
    return 0 if payload["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
