#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare an isolated generalized topology-gate package")
    parser.add_argument("--source-generated-forcefield", type=Path, required=True)
    parser.add_argument("--package", type=Path, required=True)
    parser.add_argument("--forcefield-name", default="10Q5_CROSSPARGEN_VP_DEDUP")
    args = parser.parse_args()
    source = args.source_generated_forcefield.resolve()
    package = args.package.resolve()
    target = package / "generated_forcefield"
    if target.exists():
        raise FileExistsError(f"Refusing to overwrite existing generated force field: {target}")
    package.mkdir(parents=True, exist_ok=True)
    target.mkdir()
    source_forcefields = sorted(source.glob("*.ff"))
    if len(source_forcefields) != 1:
        raise RuntimeError("Source must contain exactly one force-field directory")
    forcefield_target = target / f"{args.forcefield_name}.ff"
    shutil.copytree(source_forcefields[0], forcefield_target)
    metadata_names = (
        "cross_special_bond_improper_templates.json",
        "deduplicated_forcefield_audit.json",
        "residue_atom_migration.csv",
        "residuetypes.dat",
        "specbond.dat",
        "state_to_deduplicated_residue.json",
    )
    for name in metadata_names:
        source_path = source / name
        if source_path.is_file():
            shutil.copy2(source_path, target / name)
    required = [
        target / "cross_special_bond_improper_templates.json",
        target / "residuetypes.dat",
        target / "specbond.dat",
    ]
    forcefields = sorted(target.glob("*.ff"))
    if len(forcefields) != 1 or any(not path.is_file() for path in required):
        raise RuntimeError("Prepared package lacks a unique force field or required topology metadata")
    audit = {
        "accepted": True,
        "source": str(source),
        "package": str(package),
        "forcefield": str(forcefields[0]),
        "critical_sha256": {
            str(path.relative_to(target)): sha256(path)
            for path in [
                forcefields[0] / "aminoacids.rtp",
                forcefields[0] / "ffbonded.itp",
                forcefields[0] / "ffnonbonded.itp",
                forcefields[0] / "specbond.dat",
                *required,
            ]
        },
    }
    (package / "topology_package_preparation_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({"accepted": True, "package": str(package)}, indent=2))


if __name__ == "__main__":
    main()
