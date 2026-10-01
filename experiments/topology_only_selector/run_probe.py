from __future__ import annotations

import argparse
import dataclasses
import json
from pathlib import Path

from crosspargen.selector_runtime import require_selector_runtime
from crosspargen.v5_balanced_selector import (
    ReactionSiteDefinition,
    V5SelectorConfig,
    run_selector,
)


def _reaction_site_definition(payload: dict[str, object]) -> ReactionSiteDefinition:
    return ReactionSiteDefinition(
        precursor_residue_names=tuple(payload["precursor_residue_names"]),
        product_residue_name=str(payload["product_residue_name"]),
        attachment_atom_name=str(payload["attachment_atom_name"]),
        cu_count_per_cru=int(payload["cu_count_per_cru"]),
        eligible_cu_indices=tuple(int(value) for value in payload["eligible_cu_indices"]),
        attachment_atom_by_precursor=tuple(
            tuple(str(value) for value in row)
            for row in payload["attachment_atom_by_precursor"]
        ),
        product_residue_by_precursor=tuple(
            tuple(str(value) for value in row)
            for row in payload["product_residue_by_precursor"]
        ),
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--quota-trials", type=int, default=80)
    parser.add_argument(
        "--candidate-pool",
        type=int,
        default=0,
        help="Zero keeps the complete cross-chain candidate graph.",
    )
    args = parser.parse_args()

    package_dir = args.package_dir.resolve()
    previous_dir = package_dir / "pinned_v5_selector" / "candidate_00"
    previous = json.loads(
        (previous_dir / "selector_config_effective.json").read_text(encoding="utf-8")
    )
    config_fields = {field.name for field in dataclasses.fields(V5SelectorConfig)}
    config_payload = {
        key: value for key, value in previous.items() if key in config_fields
    }
    config_payload.update(
        {
            "distance_policy": "topology_only_experimental",
            "distance_weight": 0.0,
            "quota_trials": args.quota_trials,
            "candidate_pool": args.candidate_pool,
        }
    )
    config = V5SelectorConfig(**config_payload)
    source_gro = package_dir / "pre_crosslink_source_z_canonical.gro"
    audit = run_selector(
        gro_path=source_gro,
        output_dir=args.output_dir,
        v5_path=require_selector_runtime(),
        chain_count=int(previous["chain_count"]),
        residues_per_chain=int(previous["residues_per_chain"]),
        site_definition=_reaction_site_definition(previous["site_definition"]),
        config=config,
    )
    distances = audit["selected_endpoint_distance_A"]
    print(
        f"accepted={audit['accepted']} links={audit['selected_link_count']} "
        f"pair_coverage={audit['chain_pair_coverage']} "
        f"min_partner_degree={audit['min_partner_degree']} "
        f"distance_min_A={distances['min']} distance_max_A={distances['max']} "
        f"outside_legacy_window={distances['outside_legacy_10_50_A_count']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
