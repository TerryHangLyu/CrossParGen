#!/usr/bin/env python3
"""Remove coordinate-defining ZMAT torsions that are not bonded 1-2-3-4 paths."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


ATOM_LINE = re.compile(r"^\s*(\d+)\s+(\S+)\s+(-?\d+)\s+(-?\d+)\s+(\d+)\s+")


def expand_index_line(line: str) -> list[int]:
    stripped = line.strip()
    if not stripped:
        return []
    if "-" in stripped and re.fullmatch(r"\d+\s*-\s*\d+", stripped):
        first, last = (int(value) for value in stripped.split("-"))
        return list(range(first, last + 1))
    if re.fullmatch(r"\d+", stripped):
        return [int(stripped)]
    fields = stripped.split()
    return [int(fields[0])] if fields and fields[0].isdigit() else []


def filter_torsions(path: Path, audit_path: Path) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    atoms: dict[int, tuple[str, int, int, int]] = {}
    for line in lines[1:]:
        match = ATOM_LINE.match(line)
        if not match:
            break
        fields = line.split()
        atoms[int(fields[0])] = (fields[1], int(fields[4]), int(fields[6]), int(fields[8]))

    bonds: set[tuple[int, int]] = set()
    for index, (symbol, parent, _, _) in atoms.items():
        if symbol.upper() != "X" and parent in atoms and atoms[parent][0].upper() != "X":
            bonds.add(tuple(sorted((index, parent))))

    add_bond_header = next(i for i, line in enumerate(lines) if "Additional Bonds follow" in line)
    harmonic_header = next(i for i, line in enumerate(lines) if "Harmonic Constraints follow" in line)
    for line in lines[add_bond_header + 1 : harmonic_header]:
        fields = line.split()
        if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
            bonds.add(tuple(sorted((int(fields[0]), int(fields[1])))))

    variable_header = next(i for i, line in enumerate(lines) if "Variable Dihedrals follow" in line)
    additional_header = next(i for i, line in enumerate(lines) if "Additional Dihedrals follow" in line)
    requested: list[int] = []
    for line in lines[variable_header + 1 : additional_header]:
        requested.extend(expand_index_line(line))

    kept: list[int] = []
    removed: list[dict[str, object]] = []
    for index in requested:
        symbol, j, k, l = atoms[index]
        quartet = (index, j, k, l)
        is_real = all(value in atoms and atoms[value][0].upper() != "X" for value in quartet)
        is_path = is_real and all(
            tuple(sorted(pair)) in bonds for pair in ((index, j), (j, k), (k, l))
        )
        if is_path:
            kept.append(index)
        else:
            removed.append({"atom_index": index, "coordinate_quartet": list(quartet), "symbol": symbol})

    # For MM, BOSS only triggers automatic torsion-type assignment when a
    # hyphenated range is used; a bare atom index is QM/MM syntax and leaves
    # the torsion type at zero. A one-member range is therefore intentional.
    lines[variable_header + 1 : additional_header] = [
        f"{index:04d}-{index:04d}" for index in kept
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit_path.write_text(
        json.dumps(
            {
                "requested_variable_torsions": len(requested),
                "kept_bonded_variable_torsions": len(kept),
                "removed_coordinate_only_torsions": removed,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("zmat", type=Path)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    filter_torsions(args.zmat, args.audit)


if __name__ == "__main__":
    main()
