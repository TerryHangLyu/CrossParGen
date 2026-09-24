#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.reaction_application import ReactionApplicationConfig, apply_reactions


def main() -> None:
    parser = argparse.ArgumentParser(description="Apply selected crosslinks to a generic dry membrane")
    parser.add_argument("--system", required=True)
    parser.add_argument("--gro", type=Path, required=True)
    parser.add_argument("--selected-pairs", type=Path, required=True)
    parser.add_argument("--source-package", type=Path, required=True)
    parser.add_argument("--forcefield", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--chain-count", type=int, default=10)
    parser.add_argument("--residues-per-chain", type=int, default=150)
    parser.add_argument("--precursor-residue", required=True)
    parser.add_argument("--product-residue", required=True)
    parser.add_argument("--attachment-atom", required=True)
    parser.add_argument("--crosslinker-template-state", required=True)
    parser.add_argument("--crosslinker-residue", required=True)
    parser.add_argument("--crosslinks", type=int, default=120)
    parser.add_argument("--linker-arch-height-A", type=float, default=18.0)
    args = parser.parse_args()
    audit = apply_reactions(
        source_gro=args.gro,
        selected_pairs_csv=args.selected_pairs,
        source_package=args.source_package,
        forcefield_dir=args.forcefield,
        output_dir=args.out,
        config=ReactionApplicationConfig(
            chain_count=args.chain_count,
            residues_per_chain=args.residues_per_chain,
            precursor_residue_name=args.precursor_residue,
            product_residue_name=args.product_residue,
            branch_attachment_atom=args.attachment_atom,
            crosslinker_template_state=args.crosslinker_template_state,
            crosslinker_residue_name=args.crosslinker_residue,
            expected_crosslinks=args.crosslinks,
            linker_arch_height_A=args.linker_arch_height_A,
            system_name=args.system,
        ),
    )
    print(
        f"success={audit['success']} crosslinks={audit['crosslink_count']} "
        f"endpoints={audit['special_bond_endpoint_count']}"
    )


if __name__ == "__main__":
    main()
