#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Map normalized CU chemistry to generic dry-builder residue states"
    )
    parser.add_argument("--system", required=True)
    parser.add_argument("--target-input", type=Path, required=True)
    parser.add_argument("--reference-input", type=Path, required=True)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--source-forcefield", type=Path, required=True)
    parser.add_argument("--source-template-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--cu-count-per-chain", type=int, default=150)
    parser.add_argument("--chain-count", type=int, default=10)
    args = parser.parse_args()

    target_path = args.target_input.resolve()
    reference_path = args.reference_input.resolve()
    registry_path = args.registry.resolve()
    forcefield = args.source_forcefield.resolve()
    template_dir = args.source_template_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    target = load(target_path)
    reference = load(reference_path)
    registry = load(registry_path)
    chemistry = registry["chemistry_states"]
    target_cus = target["ordered_CU"]
    reference_cus = reference["ordered_CU"]
    reference_smiles = {row["normalized"] for row in reference_cus}

    mapped = []
    for row in target_cus:
        smiles = row["normalized"]
        matches = [name for name, value in chemistry.items() if value["normalized_smiles"] == smiles]
        if len(matches) != 1:
            raise ValueError(
                f"Target CU {row['index']} maps to {len(matches)} chemistry states: {matches}"
            )
        chemistry_name = matches[0]
        state = chemistry[chemistry_name]
        mapped.append(
            {
                "cu_index": int(row["index"]),
                "normalized_smiles": smiles,
                "chemistry_state": chemistry_name,
                "normal_residue": state["normal_residue"],
                "branch_eligible": bool(row["branch_eligible"]),
                "present_in_reference": smiles in reference_smiles,
                "net_charge": int(row["net_charge"]),
            }
        )

    target_branch = target["branching_residue"]["normalized"]
    reference_branch = reference["branching_residue"]["normalized"]
    target_crosslinker = target["crosslinker"]["normalized"]
    reference_crosslinker = reference["crosslinker"]["normalized"]
    charge_keys = ("normal_repeat_residue_charge", "crosslinker_charge")
    charge_match = all(
        target["charge_constraints"].get(key) == reference["charge_constraints"].get(key)
        for key in charge_keys
    )
    branch_indices = [row["cu_index"] for row in mapped if row["branch_eligible"]]
    expected_branch_indices = [int(value) for value in target["branching_indices"]]

    required_residues = {
        registry["starting_residue"],
        registry["ending_residue"],
        registry["branch_residue"],
        registry["crosslinker_residue"],
        *(row["normal_residue"] for row in mapped),
    }
    rtp_path = forcefield / "aminoacids.rtp"
    rtp_text = rtp_path.read_text(encoding="utf-8")
    missing_rtp_residues = sorted(
        residue for residue in required_residues if f"[ {residue} ]" not in rtp_text
    )
    missing_templates = sorted(
        residue
        for residue in {
            registry["starting_residue"],
            registry["ending_residue"],
            *(row["normal_residue"] for row in mapped),
        }
        if not (template_dir / f"{residue}.pdb").is_file()
    )

    forcefield_files = [
        forcefield / "aminoacids.rtp",
        forcefield / "ffbonded.itp",
        forcefield / "ffnonbonded.itp",
        forcefield / "specbond.dat",
    ]
    audit = {
        "accepted": (
            all(row["present_in_reference"] for row in mapped)
            and target_branch == reference_branch
            and target_crosslinker == reference_crosslinker
            and charge_match
            and branch_indices == expected_branch_indices
            and not missing_rtp_residues
            and not missing_templates
        ),
        "system": args.system,
        "method": "normalized_SMILES chemistry registry projection",
        "target_input": str(target_path),
        "reference_input": str(reference_path),
        "registry": str(registry_path),
        "mapped_cus": mapped,
        "target_branching_indices": expected_branch_indices,
        "mapped_branching_indices": branch_indices,
        "branching_residue_match": target_branch == reference_branch,
        "crosslinker_match": target_crosslinker == reference_crosslinker,
        "charge_constraints_match": charge_match,
        "required_rtp_residues": sorted(required_residues),
        "missing_rtp_residues": missing_rtp_residues,
        "missing_polyconf_templates": missing_templates,
        "source_forcefield": str(forcefield),
        "source_forcefield_sha256": {
            path.name: sha256(path) for path in forcefield_files
        },
        "source_template_sha256": {
            path.name: sha256(path) for path in sorted(template_dir.glob("*.pdb"))
        },
        "reuse_scope": (
            "Chemically equivalent CU, branch, linker, RESP charge constraints, "
            "RTP states, and bonded/nonbonded parameter tables only; target chain "
            "sequence and all membrane coordinates are rebuilt in this run."
        ),
    }
    audit_path = output_dir / "chemistry_registry_projection_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if not audit["accepted"]:
        raise RuntimeError(f"Chemistry registry projection failed; see {audit_path}")

    config = {
        "system": args.system,
        "cru_residues": [row["normal_residue"] for row in mapped],
        "starting_residue": registry["starting_residue"],
        "ending_residue": registry["ending_residue"],
        "cu_count_per_chain": args.cu_count_per_chain,
        "chain_count": args.chain_count,
        "box_nm": registry.get("box_nm", [34.643224, 34.643224, 12.0]),
        "minimum_interchain_distance_nm": registry.get(
            "minimum_interchain_distance_nm", 0.25
        ),
        "maximum_trials_per_chain": registry.get("maximum_trials_per_chain", 500000),
        "random_seed": registry.get("random_seed", 42),
        "provenance_audit": str(audit_path),
    }
    config_path = output_dir / "dry_build_config.json"
    config_path.write_text(json.dumps(config, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"accepted": True, "system": args.system, "config": str(config_path)}, indent=2))


if __name__ == "__main__":
    main()
