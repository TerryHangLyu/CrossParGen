#!/usr/bin/env python3
"""Expand one repeated molecule into a flat topology for geometry QC only."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path


INTERACTION_WIDTH = {
    "bonds": 2,
    "pairs": 2,
    "constraints": 2,
    "angles": 3,
    "dihedrals": 4,
}


def clean(line: str) -> str:
    return line.split(";", 1)[0].strip()


def read_sections(path: Path) -> dict[str, list[list[str]]]:
    sections: dict[str, list[list[str]]] = defaultdict(list)
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = clean(raw)
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if line.startswith("#"):
            continue
        sections[section].append(line.split())
    return sections


def expand(source: Path, output: Path, chain_count: int) -> dict[str, object]:
    sections = read_sections(source)
    atoms = sections.get("atoms", [])
    if not atoms:
        raise ValueError(f"No [ atoms ] records found in {source}")

    atom_count = max(int(row[0]) for row in atoms)
    residue_count = max(int(row[2]) for row in atoms)
    charge_group_count = max(int(row[5]) for row in atoms)

    lines = [
        "; Flat repeated-molecule topology generated for CrossParGen geometry QC only.",
        "; It is not a production GROMACS topology.",
        "",
        "[ atoms ]",
        "; nr type resnr residue atom cgnr charge mass",
    ]
    for chain_index in range(chain_count):
        atom_offset = chain_index * atom_count
        residue_offset = chain_index * residue_count
        charge_group_offset = chain_index * charge_group_count
        for row in atoms:
            fields = list(row)
            fields[0] = str(int(fields[0]) + atom_offset)
            fields[2] = str(int(fields[2]) + residue_offset)
            fields[5] = str(int(fields[5]) + charge_group_offset)
            lines.append(" ".join(fields))

    interaction_counts: dict[str, int] = {}
    for section, width in INTERACTION_WIDTH.items():
        records = sections.get(section, [])
        if not records:
            continue
        lines.extend(["", f"[ {section} ]"])
        for chain_index in range(chain_count):
            atom_offset = chain_index * atom_count
            for row in records:
                fields = list(row)
                for index in range(width):
                    fields[index] = str(int(fields[index]) + atom_offset)
                lines.append(" ".join(fields))
        interaction_counts[section] = len(records) * chain_count

    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "accepted": True,
        "purpose": "geometry_qc_only_not_production_topology",
        "source_topology": str(source.resolve()),
        "output_topology": str(output.resolve()),
        "chain_count": chain_count,
        "single_chain_atom_count": atom_count,
        "expanded_atom_count": atom_count * chain_count,
        "single_chain_residue_count": residue_count,
        "expanded_residue_count": residue_count * chain_count,
        "interaction_counts": interaction_counts,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--chain-count", type=int, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    audit = expand(args.source, args.output, args.chain_count)
    args.audit.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
