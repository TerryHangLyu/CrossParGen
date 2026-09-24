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
    parser = argparse.ArgumentParser()
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--v5", type=Path, default=None)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=1009179)
    parser.add_argument("--min-distance-A", type=float, default=10.0)
    args = parser.parse_args()
    audit = run_selector(
        gro_path=args.gro,
        output_dir=args.out,
        v5_path=args.v5 or require_selector_runtime(),
        chain_count=10,
        residues_per_chain=150,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=("N01",),
            product_residue_name="B01",
            attachment_atom_name="N2",
            cu_count_per_cru=10,
            eligible_cu_indices=tuple(range(1, 9)),
        ),
        config=V5SelectorConfig(seed=args.seed, min_distance_A=args.min_distance_A),
    )
    print(f"accepted={audit['accepted']}")
    print(f"selected_link_count={audit['selected_link_count']}")
    print(f"chain_pair_coverage={audit['chain_pair_coverage']}")
    print(f"min_partner_degree={audit['min_partner_degree']}")


if __name__ == "__main__":
    main()
