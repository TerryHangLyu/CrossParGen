#!/usr/bin/env python3
"""Interpolate two GRO coordinate sets with minimum-image displacements."""
from __future__ import annotations

import argparse
from pathlib import Path

from bond_length_param_qc import GroAtom, parse_gro


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def write_gro(path: Path, title: str, atoms: dict[int, GroAtom], box: tuple[float, float, float]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom_id in sorted(atoms):
            atom = atoms[atom_id]
            x, y, z = atom.xyz_nm
            out.write(
                f"{atom.residue_id % 100000:5d}{atom.residue:<5.5}{atom.atom:>5.5}"
                f"{atom.atom_id % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--a", required=True, help="alpha=0 endpoint")
    parser.add_argument("--b", required=True, help="alpha=1 endpoint")
    parser.add_argument("--alpha", type=float, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--atom-ids", default=None, help="Optional comma-separated atom ids to move; others stay at A.")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    atoms_a, box_a = parse_gro(workdir / args.a)
    atoms_b, box_b = parse_gro(workdir / args.b)
    if set(atoms_a) != set(atoms_b):
        raise SystemExit("Atom ids differ between GRO files")
    selected = None
    if args.atom_ids:
        selected = {int(item) for item in args.atom_ids.split(",") if item.strip()}

    out_atoms: dict[int, GroAtom] = {}
    for atom_id, atom_a in atoms_a.items():
        atom_b = atoms_b[atom_id]
        if selected is not None and atom_id not in selected:
            out_atoms[atom_id] = atom_a
            continue
        coords = []
        for axis in range(3):
            delta = mic_delta(atom_b.xyz_nm[axis] - atom_a.xyz_nm[axis], box_a[axis])
            coords.append((atom_a.xyz_nm[axis] + args.alpha * delta) % box_a[axis])
        out_atoms[atom_id] = GroAtom(
            atom_id=atom_id,
            residue_id=atom_a.residue_id,
            residue=atom_a.residue,
            atom=atom_a.atom,
            xyz_nm=(coords[0], coords[1], coords[2]),
        )
    write_gro(workdir / args.out, f"interpolate {args.a} -> {args.b} alpha={args.alpha}", out_atoms, box_a)
    print(f"wrote {workdir / args.out}")


if __name__ == "__main__":
    main()
