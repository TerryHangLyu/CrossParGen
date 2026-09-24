#!/usr/bin/env python3
"""Inject no-QM typeQLJ classes/LJ values into a BOSS Z-matrix."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


ATOM_LINE = re.compile(r"^\s*(\d+)\s+(\S+)\s+(-?\d+)\s+(-?\d+)\s+")
TYPE_ROW = re.compile(
    r"^\s*(\d+)\s+(\S+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s*$"
)


def parse_typeqlj(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    in_table = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.strip().startswith("Atom") and "Type" in line and "Sigma" in line:
            in_table = True
            continue
        if not in_table:
            continue
        match = TYPE_ROW.match(line)
        if match:
            rows.append(
                {
                    "source_index": int(match.group(1)),
                    "atom_class": match.group(2),
                    "charge": float(match.group(3)),
                    "sigma_angstrom": float(match.group(4)),
                    "epsilon_kcal_mol": float(match.group(5)),
                }
            )
        elif rows and line.strip():
            break
    if not rows:
        raise ValueError(f"No typeQLJ atom table found in {path}")
    return rows


def rewrite_zmat(raw_path: Path, typeqlj_path: Path, output_path: Path, audit_path: Path) -> None:
    lines = raw_path.read_text(encoding="utf-8").splitlines()
    typed = parse_typeqlj(typeqlj_path)
    zmat_atom_indices: list[int] = []
    atom_line_positions: list[int] = []
    for position, line in enumerate(lines[1:], start=1):
        match = ATOM_LINE.match(line)
        if not match:
            break
        if match.group(2).upper() != "X":
            zmat_atom_indices.append(int(match.group(1)))
            atom_line_positions.append(position)
    if len(zmat_atom_indices) != len(typed):
        raise ValueError(
            f"ZMAT/typeQLJ atom-count mismatch: {len(zmat_atom_indices)} != {len(typed)}"
        )

    custom_rows: list[str] = []
    audit_rows: list[dict[str, object]] = []
    for offset, (zmat_index, position, type_row) in enumerate(
        zip(zmat_atom_indices, atom_line_positions, typed)
    ):
        custom_type = 9500 + offset
        if custom_type > 9999:
            raise ValueError("Molecule-local BOSS type range 9500-9999 exhausted")
        original_line = lines[position]
        original_match = ATOM_LINE.match(original_line)
        fields = original_line.split()
        if len(fields) < 10:
            raise ValueError(f"Malformed ZMAT atom line: {lines[position]}")
        fields[2] = str(custom_type)
        fields[3] = str(custom_type)
        lines[position] = (
            f"{int(fields[0]):4d} {fields[1]:<2s}{int(fields[2]):6d}{int(fields[3]):5d}"
            f"{int(fields[4]):5d}{float(fields[5]):12.6f}"
            f"{int(fields[6]):4d}{float(fields[7]):12.5f}"
            f"{int(fields[8]):4d}{float(fields[9]):12.5f}"
        )
        atom_class = str(type_row["atom_class"])
        atomic_number = int(original_match.group(3))
        custom_rows.append(
            f"{custom_type:4d} {atomic_number:2d} {atom_class:<2s} "
            f"{float(type_row['charge']):10.6f} "
            f"{float(type_row['sigma_angstrom']):9.6f} "
            f"{float(type_row['epsilon_kcal_mol']):9.6f}"
        )
        audit_rows.append(
            {
                **type_row,
                "zmat_atom_index": zmat_index,
                "boss_local_type": custom_type,
                "atomic_number": atomic_number,
            }
        )

    while lines and not lines[-1].strip():
        lines.pop()
    lines.extend(
        [
            "",
            " Final Non-Bonded Parameters for externally supplied RESP-ready atoms:",
            "",
            *custom_rows,
            "",
        ]
    )
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit = {
        "atom_count": len(audit_rows),
        "charge_source": "typeQLJ no-QM placeholder; intended for later RESP replacement",
        "typing_source": "BOSS 5.1 typeQLJ with QM charges disabled",
        "local_type_range": [audit_rows[0]["boss_local_type"], audit_rows[-1]["boss_local_type"]],
        "atoms": audit_rows,
    }
    audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-zmat", type=Path, required=True)
    parser.add_argument("--typeqlj", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    rewrite_zmat(args.raw_zmat, args.typeqlj, args.output, args.audit)


if __name__ == "__main__":
    main()
