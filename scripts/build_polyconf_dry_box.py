#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.polyconf_dry_builder import (
    DryBuildConfig,
    build_polyconf_chain,
    pack_polyconf_chains,
    prepare_manifest_ordered_templates,
    prepare_ordered_templates,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build an RTP-ordered PolyConf chain and uncrosslinked dry 2D box"
    )
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--source-template-dir", type=Path)
    parser.add_argument("--template-manifest", type=Path)
    parser.add_argument("--rtp", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--templates-only", action="store_true")
    parser.add_argument("--chain-only", action="store_true")
    parser.add_argument("--pack-only", action="store_true")
    args = parser.parse_args()

    config = DryBuildConfig.from_json(args.config.resolve())
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    template_dir = output_dir / "polyconf_templates_rtp_order"
    sequence = config.residue_sequence()
    if args.template_manifest:
        template_audit = prepare_manifest_ordered_templates(
            template_manifest=args.template_manifest.resolve(),
            rtp_path=args.rtp.resolve(),
            output_dir=template_dir,
            residue_names=sequence,
        )
        port_atoms_by_residue = template_audit["port_atoms_by_residue"]
    else:
        if args.source_template_dir is None:
            parser.error("--source-template-dir is required without --template-manifest")
        template_audit = prepare_ordered_templates(
            source_template_dir=args.source_template_dir.resolve(),
            rtp_path=args.rtp.resolve(),
            output_dir=template_dir,
            residue_names=sequence,
        )
        port_atoms_by_residue = None
    result = {"system": config.system, "template_audit": template_audit}
    chain_pdb = output_dir / f"{config.system}_uncrosslinked_chain_{config.cu_count_per_chain}CU.pdb"
    if not args.templates_only:
        if args.pack_only and not chain_pdb.is_file():
            raise FileNotFoundError(f"pack-only requires existing chain: {chain_pdb}")
        if not args.pack_only:
            result["chain_audit"] = build_polyconf_chain(
                config=config,
                template_dir=template_dir,
                rtp_path=args.rtp.resolve(),
                output_pdb=chain_pdb,
                port_atoms_by_residue=port_atoms_by_residue,
            )
        if not args.chain_only:
            result["packing_audit"] = pack_polyconf_chains(
                config=config,
                chain_pdb=chain_pdb,
                output_gro=output_dir / "box.gro",
            )
    (output_dir / "polyconf_dry_build_audit.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({"system": config.system, "accepted": True, "output_dir": str(output_dir)}, indent=2))


if __name__ == "__main__":
    main()
