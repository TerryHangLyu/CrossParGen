#!/usr/bin/env python3
"""Relieve long external bonds around 2C5 crosslink residues.

This is a targeted preconditioner for the 20260702 membrane system.  It moves a
whole 2C5 residue rigidly according to the long bonds between its external
anchor atoms (C01/C02/C03/C04) and the connected chain atoms.  Moving the whole
2C5 residue preserves its internal geometry better than atom-wise or generic
residue-pair pulling.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from lammps_soft_relax import GroAtom, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a: Vec3) -> float:
    return math.sqrt(dot(a, a))


def normalize(a: Vec3) -> Vec3:
    length = norm(a)
    if length < 1e-12:
        return (1.0, 0.0, 0.0)
    return (a[0] / length, a[1] / length, a[2] / length)


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(b[0] - a[0], box[0]),
        mic_delta(b[1] - a[1], box[1]),
        mic_delta(b[2] - a[2], box[2]),
    )


def wrap(value: float, box_len: float) -> float:
    while value < 0.0:
        value += box_len
    while value >= box_len:
        value -= box_len
    return value


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return (atom.resid, atom.resname)


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname:<5.5}{atom.atomname:>5.5}"
                f"{atom.atomid % 100000:5d}{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def is_anchor_pair(atom_i: GroAtom, atom_j: GroAtom, anchor_names: set[str]) -> tuple[GroAtom, GroAtom] | None:
    if atom_i.resname == "2C5" and atom_i.atomname in anchor_names and atom_j.resname != "2C5":
        return atom_i, atom_j
    if atom_j.resname == "2C5" and atom_j.atomname in anchor_names and atom_i.resname != "2C5":
        return atom_j, atom_i
    return None


def relieve(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    atom_by_id = {atom.atomid: atom for atom in atoms}
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault(residue_key(atom), []).append(atom.atomid)

    threshold_nm = args.threshold_a / 10.0
    target_nm = args.target_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    anchor_names = {name.strip() for name in args.anchor_atoms.split(",") if name.strip()}
    cycle_rows: list[dict[str, float | int]] = []

    for cycle in range(args.max_cycles + 1):
        coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
        long_anchor_bonds: list[tuple[float, GroAtom, GroAtom]] = []
        for atom_i, atom_j in bonds:
            pair = is_anchor_pair(atom_by_id[atom_i], atom_by_id[atom_j], anchor_names)
            if pair is None:
                continue
            anchor_atom, external_atom = pair
            vector = mic_vector(coords[external_atom.atomid], coords[anchor_atom.atomid], box)
            distance = norm(vector)
            if distance > threshold_nm:
                long_anchor_bonds.append((distance, anchor_atom, external_atom))
        long_anchor_bonds.sort(reverse=True, key=lambda item: item[0])
        row: dict[str, float | int] = {
            "cycle": cycle,
            "long_anchor_bond_count": len(long_anchor_bonds),
            "max_anchor_bond_A": long_anchor_bonds[0][0] * 10.0 if long_anchor_bonds else 0.0,
        }
        if not long_anchor_bonds or cycle == args.max_cycles:
            cycle_rows.append(row)
            break

        residue_displacements: dict[tuple[int, str], Vec3] = {}
        residue_weights: dict[tuple[int, str], float] = {}
        for distance, anchor_atom, external_atom in long_anchor_bonds[: args.max_bonds_per_cycle]:
            direction = normalize(mic_vector(coords[external_atom.atomid], coords[anchor_atom.atomid], box))
            needed = max(distance - target_nm, 0.0)
            step = min(max_step_nm, needed * args.step_fraction)
            key = residue_key(anchor_atom)
            # Move the crosslink residue toward the external endpoint.
            delta = scale(direction, -step)
            residue_displacements[key] = add(residue_displacements.get(key, (0.0, 0.0, 0.0)), delta)
            residue_weights[key] = residue_weights.get(key, 0.0) + 1.0

        capped_displacements: dict[tuple[int, str], Vec3] = {}
        for key, displacement in residue_displacements.items():
            weight = max(residue_weights.get(key, 1.0), 1.0)
            displacement = scale(displacement, 1.0 / weight)
            length = norm(displacement)
            if length > max_step_nm:
                displacement = scale(normalize(displacement), max_step_nm)
            capped_displacements[key] = displacement

        moved_atoms: list[GroAtom] = []
        for atom in atoms:
            displacement = capped_displacements.get(residue_key(atom), (0.0, 0.0, 0.0))
            moved_atoms.append(
                GroAtom(
                    resid=atom.resid,
                    resname=atom.resname,
                    atomname=atom.atomname,
                    atomid=atom.atomid,
                    x=wrap(atom.x + displacement[0], box[0]),
                    y=wrap(atom.y + displacement[1], box[1]),
                    z=wrap(atom.z + displacement[2], box[2]),
                )
            )
        atoms = moved_atoms
        atom_by_id = {atom.atomid: atom for atom in atoms}
        row["moved_residues"] = len(capped_displacements)
        row["max_displacement_A"] = max((norm(value) for value in capped_displacements.values()), default=0.0) * 10.0
        cycle_rows.append(row)

    write_gro(workdir / args.out, f"{title} xlink-anchor-relieved", atoms, box)
    with (workdir / args.cycles_tsv).open("w", encoding="utf-8") as out:
        out.write("cycle\tlong_anchor_bond_count\tmax_anchor_bond_A\tmoved_residues\tmax_displacement_A\n")
        for row in cycle_rows:
            out.write(
                f"{row['cycle']}\t{row['long_anchor_bond_count']}\t{row['max_anchor_bond_A']:.6f}\t"
                f"{row.get('moved_residues', 0)}\t{row.get('max_displacement_A', 0.0):.6f}\n"
            )
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "threshold_a": args.threshold_a,
        "target_a": args.target_a,
        "anchor_atoms": sorted(anchor_names),
        "initial_long_anchor_bond_count": cycle_rows[0]["long_anchor_bond_count"],
        "final_long_anchor_bond_count": cycle_rows[-1]["long_anchor_bond_count"],
        "final_max_anchor_bond_A": cycle_rows[-1]["max_anchor_bond_A"],
        "cycles_tsv": args.cycles_tsv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        "relieve_xlink_anchor_bonds_complete "
        f"initial={summary['initial_long_anchor_bond_count']} "
        f"final={summary['final_long_anchor_bond_count']} "
        f"max_A={summary['final_max_anchor_bond_A']:.6f} out={args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", required=True)
    parser.add_argument("--out", default="xlink_anchor_relieved.gro")
    parser.add_argument("--summary", default="xlink_anchor_relief_summary.json")
    parser.add_argument("--cycles-tsv", default="xlink_anchor_relief_cycles.tsv")
    parser.add_argument("--anchor-atoms", default="C01,C02,C03,C04")
    parser.add_argument("--threshold-a", type=float, default=3.0)
    parser.add_argument("--target-a", type=float, default=1.6)
    parser.add_argument("--max-step-a", type=float, default=0.3)
    parser.add_argument("--step-fraction", type=float, default=0.5)
    parser.add_argument("--max-cycles", type=int, default=20)
    parser.add_argument("--max-bonds-per-cycle", type=int, default=100)
    args = parser.parse_args()
    relieve(args)


if __name__ == "__main__":
    main()
