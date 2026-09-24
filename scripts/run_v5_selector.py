#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.v5_balanced_selector import (
    ReactionSiteDefinition,
    V5SelectorConfig,
    run_selector,
)
from crosspargen.selector_runtime import require_selector_runtime


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the generalized balanced xy-only v5 selector")
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--v5", type=Path, default=None)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--chain-count", type=int, default=10)
    parser.add_argument("--residues-per-chain", type=int, default=150)
    parser.add_argument("--precursor-residue", action="append", required=True)
    parser.add_argument("--product-residue", required=True)
    parser.add_argument("--attachment-atom", required=True)
    parser.add_argument("--cu-count-per-cru", type=int, required=True)
    parser.add_argument("--eligible-cu-index", type=int, action="append", required=True)
    parser.add_argument("--crosslinks", type=int, default=120)
    parser.add_argument("--seed", type=int, default=1009179)
    parser.add_argument("--min-distance-A", type=float, default=10.0)
    parser.add_argument("--max-distance-A", type=float, default=50.0)
    args = parser.parse_args()
    audit = run_selector(
        gro_path=args.gro,
        output_dir=args.out,
        v5_path=args.v5 or require_selector_runtime(),
        chain_count=args.chain_count,
        residues_per_chain=args.residues_per_chain,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=tuple(args.precursor_residue),
            product_residue_name=args.product_residue,
            attachment_atom_name=args.attachment_atom,
            cu_count_per_cru=args.cu_count_per_cru,
            eligible_cu_indices=tuple(args.eligible_cu_index),
        ),
        config=V5SelectorConfig(
            crosslinks=args.crosslinks,
            seed=args.seed,
            min_distance_A=args.min_distance_A,
            max_distance_A=args.max_distance_A,
        ),
    )
    print(
        f"accepted={audit['accepted']} selected={audit['selected_link_count']} "
        f"pair_coverage={audit['chain_pair_coverage']}"
    )


if __name__ == "__main__":
    main()
