#!/usr/bin/env python3
"""Adjust a GRO file z box like the 20260702 MDAnalysis helper.

The original workflow uses MDAnalysis to find min/max z, add a 1.5 A margin on
both sides, shift all atoms so the lower margin starts at z=0, and update only
the z box length while preserving x/y.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from lammps_soft_relax import GroAtom, parse_gro


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: tuple[float, float, float]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname[:5]:>5s}"
                f"{atom.atomname[:5]:>5s}{atom.atomid % 100000:5d}"
                f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_gro")
    parser.add_argument("output_gro")
    parser.add_argument("--margin-a", type=float, default=1.5)
    parser.add_argument("--no-shift", action="store_true")
    args = parser.parse_args()

    title, atoms, box = parse_gro(Path(args.input_gro))
    margin_nm = args.margin_a / 10.0
    z_values = [atom.z for atom in atoms]
    z_min = min(z_values)
    z_max = max(z_values)
    new_z_min = z_min - margin_nm
    new_z_max = z_max + margin_nm
    new_box_z = new_z_max - new_z_min
    if args.no_shift:
        shifted = atoms
    else:
        shifted = [
            GroAtom(
                resid=atom.resid,
                resname=atom.resname,
                atomname=atom.atomname,
                atomid=atom.atomid,
                x=atom.x,
                y=atom.y,
                z=atom.z - new_z_min,
            )
            for atom in atoms
        ]
    write_gro(Path(args.output_gro), f"{title} z adjusted", shifted, (box[0], box[1], new_box_z))
    print(f"Input: {args.input_gro}")
    print(f"Output: {args.output_gro}")
    print(f"old_z_min_nm={z_min:.6f} old_z_max_nm={z_max:.6f}")
    print(f"new_box_z_nm={new_box_z:.6f} margin_a={args.margin_a:.3f}")


if __name__ == "__main__":
    main()
