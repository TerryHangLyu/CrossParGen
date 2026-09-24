#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.reaction_application import (
    ReactionApplicationConfig,
    apply_reactions,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--selected-pairs", type=Path, required=True)
    parser.add_argument("--source-package", type=Path, required=True)
    parser.add_argument("--forcefield", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    audit = apply_reactions(
        source_gro=args.gro,
        selected_pairs_csv=args.selected_pairs,
        source_package=args.source_package,
        forcefield_dir=args.forcefield,
        output_dir=args.out,
        config=ReactionApplicationConfig(
            chain_count=10,
            residues_per_chain=150,
            precursor_residue_name="N01",
            product_residue_name="B01",
            branch_attachment_atom="N2",
            crosslinker_template_state="XLINK",
            crosslinker_residue_name="XLK",
            expected_crosslinks=120,
        ),
    )
    print(f"success={audit['success']}")
    print(f"crosslink_count={audit['crosslink_count']}")
    print(f"special_bond_endpoint_count={audit['special_bond_endpoint_count']}")


if __name__ == "__main__":
    main()
