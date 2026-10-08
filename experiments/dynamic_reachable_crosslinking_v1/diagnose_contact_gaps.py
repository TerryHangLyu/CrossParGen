from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

import plan_staged_reachable as planner
from crosspargen.v5_balanced_selector import build_site_inventory


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--selector-config", type=Path, required=True)
    parser.add_argument("--prior-plan", type=Path, required=True)
    args = parser.parse_args()

    prior = planner.load_prior(args.prior_plan.resolve())
    definition = planner.site_definition(args.selector_config.resolve())
    sites, _residues, box = build_site_inventory(
        args.source_gro.resolve(),
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    used_endpoints = {
        planner.endpoint_key(edge[side])
        for edge in prior
        for side in ("site_a", "site_b")
    }
    by_chain = {
        chain: [
            site
            for site in sites
            if int(site["chain_index"]) == chain
            and planner.branch_index(site) in planner.TARGET_BRANCHES
            and planner.endpoint_key(site) not in used_endpoints
        ]
        for chain in range(planner.CHAIN_COUNT)
    }
    prior_pairs = set(planner.accumulated_counts(prior)["pair"])
    rows = []
    for chain_a in range(planner.CHAIN_COUNT):
        for chain_b in range(chain_a + 1, planner.CHAIN_COUNT):
            minimum = math.inf
            minimum_z_gap = math.inf
            endpoint = None
            for site_a in by_chain[chain_a]:
                for site_b in by_chain[chain_b]:
                    delta = np.array(
                        [
                            float(site_b["x_A"]) - float(site_a["x_A"]),
                            float(site_b["y_A"]) - float(site_a["y_A"]),
                            float(site_b["z_A"]) - float(site_a["z_A"]),
                        ]
                    )
                    delta[0] -= round(delta[0] / float(box[0])) * float(box[0])
                    delta[1] -= round(delta[1] / float(box[1])) * float(box[1])
                    distance = float(np.linalg.norm(delta))
                    if distance < minimum:
                        minimum = distance
                        minimum_z_gap = abs(float(delta[2]))
                        endpoint = {
                            "chain_a_sequence": int(site_a["sequence_index"]),
                            "chain_a_branch": planner.branch_index(site_a),
                            "chain_b_sequence": int(site_b["sequence_index"]),
                            "chain_b_branch": planner.branch_index(site_b),
                        }
            rows.append(
                {
                    "pair": [chain_a, chain_b],
                    "already_covered": (chain_a, chain_b) in prior_pairs,
                    "minimum_distance_A": minimum,
                    "minimum_z_gap_A": minimum_z_gap,
                    "nearest_endpoints": endpoint,
                }
            )
    print(json.dumps(rows, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
