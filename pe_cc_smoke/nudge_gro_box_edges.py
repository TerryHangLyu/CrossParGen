#!/usr/bin/env python3
"""Move atoms that sit exactly on orthorhombic GRO box edges slightly inward."""

from __future__ import annotations

import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gro", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--eps-nm", type=float, default=0.001)
    args = parser.parse_args()

    path = Path(args.gro)
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atom_count = int(lines[1].strip())
    box = [float(item) for item in lines[atom_count + 2].split()[:3]]
    out_lines = [lines[0], lines[1]]
    nudged = 0
    for line in lines[2 : atom_count + 2]:
        coords = [float(line[20:28]), float(line[28:36]), float(line[36:44])]
        changed = False
        for axis in range(3):
            low = args.eps_nm
            high = box[axis] - args.eps_nm
            if coords[axis] < low:
                coords[axis] = low
                changed = True
            elif coords[axis] > high:
                coords[axis] = high
                changed = True
        if changed:
            nudged += 1
        out_lines.append(f"{line[:20]}{coords[0]:8.3f}{coords[1]:8.3f}{coords[2]:8.3f}{line[44:]}")
    out_lines.append(lines[atom_count + 2])
    Path(args.out).write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    print(f"nudged_atoms={nudged} out={args.out}")


if __name__ == "__main__":
    main()
