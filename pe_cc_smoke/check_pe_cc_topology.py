#!/usr/bin/env python3
"""Check the direct C-C crosslinked PE smoke-test topology."""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def strip_comment(line: str) -> str:
    return line.split(";", 1)[0].strip()


def parse_topology(top: Path) -> tuple[dict[int, dict[str, str]], set[tuple[int, int]]]:
    atoms: dict[int, dict[str, str]] = {}
    bonds: set[tuple[int, int]] = set()
    section = None
    with top.open(encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = strip_comment(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 5:
                try:
                    nr = int(parts[0])
                except ValueError:
                    continue
                atoms[nr] = {
                    "type": parts[1],
                    "resnr": parts[2],
                    "residue": parts[3],
                    "atom": parts[4],
                }
            elif section == "bonds" and len(parts) >= 2:
                try:
                    a = int(parts[0])
                    b = int(parts[1])
                except ValueError:
                    continue
                bonds.add(tuple(sorted((a, b))))
    return atoms, bonds


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--expected", default="expected_crosslinks.json")
    parser.add_argument("--out", default="pe_cc_topology_check.csv")
    args = parser.parse_args()

    top = Path(args.top)
    expected_path = Path(args.expected)
    expected = json.loads(expected_path.read_text(encoding="utf-8"))
    atoms, bonds = parse_topology(top)

    pex_c1 = [
        nr
        for nr, rec in atoms.items()
        if rec["residue"] == "PEX" and rec["atom"] == "C1"
    ]
    pex_c1.sort()
    graph = defaultdict(set)
    for a, b in bonds:
        graph[a].add(b)
        graph[b].add(a)

    rows = []
    status = "PASS"
    reasons = []

    expected_atom_count = int(expected["expected_atom_count"])
    if len(atoms) != expected_atom_count:
        status = "FAIL"
        reasons.append(f"atom_count={len(atoms)} expected={expected_atom_count}")

    expected_pairs = [
        tuple(sorted((int(row["pdb_serial_a"]), int(row["pdb_serial_b"]))))
        for row in expected["expected_crosslinks"]
    ]
    expected_pex_count = 2 * len(expected_pairs)

    if len(pex_c1) != expected_pex_count:
        status = "FAIL"
        reasons.append(f"pex_c1_count={len(pex_c1)} expected={expected_pex_count}")

    missing_pairs = []
    for crosslink_pair in expected_pairs:
        if crosslink_pair not in bonds:
            status = "FAIL"
            missing_pairs.append(crosslink_pair)
    crosslinks_found = len(expected_pairs) - len(missing_pairs)
    if missing_pairs:
        reasons.append(f"missing_crosslink_pairs={missing_pairs}")

    for atom_nr in pex_c1:
        degree = len(graph[atom_nr])
        if degree != 4:
            status = "FAIL"
            reasons.append(f"PEX:C1 atom {atom_nr} has degree {degree}, expected 4")
        rows.append(
            {
                "check": "pex_c1_degree",
                "atom_nr": atom_nr,
                "residue": atoms[atom_nr]["residue"],
                "atom": atoms[atom_nr]["atom"],
                "value": degree,
                "expected": 4,
                "pass": degree == 4,
            }
        )

    for atom_nr, rec in atoms.items():
        if rec["atom"].startswith("C"):
            degree = len(graph[atom_nr])
            if degree > 4:
                status = "FAIL"
                reasons.append(f"carbon atom {atom_nr} {rec['residue']}:{rec['atom']} has degree {degree}")

    rows.append(
        {
            "check": "atom_count",
            "atom_nr": "",
            "residue": "",
            "atom": "",
            "value": len(atoms),
            "expected": expected_atom_count,
            "pass": len(atoms) == expected_atom_count,
        }
    )
    rows.append(
        {
            "check": "expected_crosslinks",
            "atom_nr": "",
            "residue": "PEX-PEX",
            "atom": "C1-C1",
            "value": crosslinks_found,
            "expected": len(expected_pairs),
            "pass": crosslinks_found == len(expected_pairs),
        }
    )

    with Path(args.out).open("w", newline="", encoding="utf-8") as fh:
        fieldnames = ["check", "atom_nr", "residue", "atom", "value", "expected", "pass"]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"status={status}")
    print(f"atoms={len(atoms)} expected_atoms={expected_atom_count}")
    print(f"pex_c1_count={len(pex_c1)} expected_pex_c1_count={expected_pex_count}")
    print(f"expected_crosslinks={crosslinks_found}/{len(expected_pairs)}")
    if reasons:
        print("reasons:")
        for reason in reasons:
            print(f"  - {reason}")
    print(f"wrote={args.out}")
    raise SystemExit(0 if status == "PASS" else 2)


if __name__ == "__main__":
    main()
