#!/usr/bin/env python3
"""Record immutable identifiers for the local BOSS/LigParGen evidence used here."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path


def describe(path: Path) -> dict[str, object]:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    stat = path.stat()
    return {
        "path": str(path),
        "bytes": stat.st_size,
        "sha256": digest.hexdigest(),
        "mtime_ns": stat.st_mtime_ns,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--boss-root",
        type=Path,
        default=os.environ.get("BOSSdir"),
        required="BOSSdir" not in os.environ,
    )
    parser.add_argument(
        "--ligpargen-root",
        type=Path,
        default=os.environ.get("LIGPARGEN_SOURCE_ROOT"),
        required="LIGPARGEN_SOURCE_ROOT" not in os.environ,
    )
    args = parser.parse_args()
    boss_root = args.boss_root.resolve()
    ligpargen_root = args.ligpargen_root.resolve()
    files = [
        boss_root / "BOSS",
        boss_root / "miscexec/typeQLJ",
        boss_root / "autozmat",
        boss_root / "oplsaa.par",
        boss_root / "oplsaa.sb",
        boss_root / "bossman/boss51.pdf",
        boss_root / "scripts/OPLMpar",
        boss_root / "autozmat189/Makefile",
        boss_root / "autozmat189/00README",
        ligpargen_root / "ligpargen.py",
        ligpargen_root / "tools/boss.py",
        ligpargen_root / "topology/Molecule.py",
        ligpargen_root / "inout/gromacs.py",
    ]
    result = {
        "boss_version_evidence": "BOSS output header: BOSS 5.1, Linux Version Apr 2024",
        "ligpargen_version_evidence": "CLI banner: LigParGen2.1",
        "files": [describe(path) for path in files],
        "source_locations": {
            "ligpargen_boss_sequence": "tools/boss.py:133-214",
            "ligpargen_no_charge_par_line": "tools/boss.py:22-52",
            "ligpargen_bond_parser": "topology/Molecule.py:515-574",
            "ligpargen_angle_parser": "topology/Molecule.py:576-639",
            "ligpargen_torsion_parser": "topology/Molecule.py:641-728",
            "boss_manual_limits_text": "/tmp/boss51.txt:1346-1347 (derived from boss51.pdf)",
            "boss_manual_icalc7_text": "/tmp/boss51.txt:778",
            "boss_manual_full_text": "/tmp/boss51.txt:939-942",
            "boss_manual_local_types_text": "/tmp/boss51.txt:1529-1532",
        },
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
