from __future__ import annotations

import argparse
import json
from pathlib import Path

import plan_staged_reachable as planner


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--selector-config", type=Path, required=True)
    parser.add_argument("--prior-plan", type=Path, required=True)
    args = parser.parse_args()

    prior = planner.load_prior(args.prior_plan.resolve())
    definition = planner.site_definition(args.selector_config.resolve())
    _sites, candidates, _box = planner.candidate_edges(
        args.source_gro.resolve(), definition, prior
    )
    variants = (
        ("quota_only", 0, 0, 10),
        ("quota_pair_cap", 0, 0, 5),
        ("quota_pair_coverage", 40, 0, 5),
        ("quota_partner_degree", 0, 7, 5),
        ("full_contract", 40, 7, 5),
    )
    results = []
    original_stage_targets = planner.stage_targets
    try:
        for name, coverage, degree, pair_max in variants:
            planner.stage_targets = lambda _target, c=coverage, d=degree, p=pair_max: {
                "crosslinks": planner.FINAL_CROSSLINKS,
                "per_chain": planner.FINAL_ENDPOINTS_PER_CHAIN,
                "per_branch": {
                    branch: planner.FINAL_ENDPOINTS_PER_BRANCH
                    for branch in planner.TARGET_BRANCHES
                },
                "per_chain_bounds": [
                    planner.FINAL_ENDPOINTS_PER_CHAIN,
                    planner.FINAL_ENDPOINTS_PER_CHAIN,
                ],
                "per_branch_bounds": {
                    branch: [
                        planner.FINAL_ENDPOINTS_PER_BRANCH,
                        planner.FINAL_ENDPOINTS_PER_BRANCH,
                    ]
                    for branch in planner.TARGET_BRANCHES
                },
                "pair_coverage": c,
                "partner_degree": d,
                "pair_max": p,
            }
            try:
                additions, audit = planner.select_additions(
                    candidates, prior, planner.FINAL_CROSSLINKS
                )
                results.append(
                    {
                        "variant": name,
                        "feasible": True,
                        "addition_count": len(additions),
                        "metrics": planner.topology_metrics(prior + additions),
                        "solver": audit,
                    }
                )
            except RuntimeError as exc:
                results.append(
                    {"variant": name, "feasible": False, "error": str(exc)}
                )
    finally:
        planner.stage_targets = original_stage_targets
    print(json.dumps(results, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
