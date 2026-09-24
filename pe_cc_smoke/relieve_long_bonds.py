#!/usr/bin/env python3
"""Relieve overly long topology bonds by translating residue groups closer."""

from __future__ import annotations

import argparse
import json
import math
from collections import deque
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


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return (atom.resid, atom.resname)


def find_long_bonds(
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    box: Vec3,
    threshold_nm: float,
) -> list[tuple[float, int, int]]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    long_bonds: list[tuple[float, int, int]] = []
    for atom_i, atom_j in bonds:
        vector = mic_vector(coords[atom_i], coords[atom_j], box)
        distance = norm(vector)
        if distance > threshold_nm:
            long_bonds.append((distance, atom_i, atom_j))
    return sorted(long_bonds, reverse=True)


def build_residue_adjacency(
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
) -> dict[tuple[int, str], set[tuple[int, str]]]:
    atom_by_id = {atom.atomid: atom for atom in atoms}
    adjacency: dict[tuple[int, str], set[tuple[int, str]]] = {}
    for atom_i, atom_j in bonds:
        key_i = residue_key(atom_by_id[atom_i])
        key_j = residue_key(atom_by_id[atom_j])
        if key_i == key_j:
            continue
        adjacency.setdefault(key_i, set()).add(key_j)
        adjacency.setdefault(key_j, set()).add(key_i)
    return adjacency


def build_atom_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for atom_i, atom_j in bonds:
        adjacency.setdefault(atom_i, set()).add(atom_j)
        adjacency.setdefault(atom_j, set()).add(atom_i)
    return adjacency


def residue_neighborhood_weights(
    start: tuple[int, str],
    excluded: tuple[int, str],
    adjacency: dict[tuple[int, str], set[tuple[int, str]]],
    max_depth: int,
    decay: float,
) -> dict[tuple[int, str], float]:
    weights: dict[tuple[int, str], float] = {}
    queue: deque[tuple[tuple[int, str], int]] = deque([(start, 0)])
    seen: set[tuple[int, str]] = set()
    while queue:
        key, depth = queue.popleft()
        if key in seen or key == excluded or depth > max_depth:
            continue
        seen.add(key)
        weights[key] = max(weights.get(key, 0.0), decay**depth)
        for neighbor in adjacency.get(key, set()):
            queue.append((neighbor, depth + 1))
    return weights


def same_residue_atom_weights(
    start_atom: int,
    excluded_atom: int,
    atom_by_id: dict[int, GroAtom],
    atom_adjacency: dict[int, set[int]],
    max_depth: int,
    decay: float,
) -> dict[int, float]:
    start_key = residue_key(atom_by_id[start_atom])
    weights: dict[int, float] = {}
    queue: deque[tuple[int, int]] = deque([(start_atom, 0)])
    seen: set[int] = set()
    while queue:
        atom_id, depth = queue.popleft()
        if atom_id in seen or atom_id == excluded_atom or depth > max_depth:
            continue
        if residue_key(atom_by_id[atom_id]) != start_key:
            continue
        seen.add(atom_id)
        weights[atom_id] = max(weights.get(atom_id, 0.0), decay**depth)
        for neighbor in atom_adjacency.get(atom_id, set()):
            queue.append((neighbor, depth + 1))
    return weights


def relieve(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    threshold_nm = args.threshold_a / 10.0
    target_nm = args.target_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    atom_by_id = {atom.atomid: atom for atom in atoms}
    residue_adjacency = build_residue_adjacency(atoms, bonds)
    atom_adjacency = build_atom_adjacency(bonds)
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault(residue_key(atom), []).append(atom.atomid)
    cycle_rows: list[dict[str, float | int]] = []

    for cycle in range(args.max_cycles + 1):
        coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
        long_bonds = find_long_bonds(atoms, bonds, box, threshold_nm)
        row: dict[str, float | int] = {
            "cycle": cycle,
            "long_bond_count": len(long_bonds),
            "max_bond_A": long_bonds[0][0] * 10.0 if long_bonds else 0.0,
        }
        if not long_bonds or cycle == args.max_cycles:
            cycle_rows.append(row)
            break

        residue_displacements: dict[tuple[int, str], Vec3] = {}
        atom_displacements: dict[int, Vec3] = {}
        for distance, atom_i, atom_j in long_bonds[: args.max_bonds_per_cycle]:
            ai = atom_by_id[atom_i]
            aj = atom_by_id[atom_j]
            key_i = residue_key(ai)
            key_j = residue_key(aj)
            direction = normalize(mic_vector(coords[atom_i], coords[atom_j], box))
            needed = max(distance - target_nm, 0.0)
            step = min(max_step_nm, needed * 0.5)
            if key_i == key_j:
                weights_i = same_residue_atom_weights(
                    atom_i,
                    atom_j,
                    atom_by_id,
                    atom_adjacency,
                    args.same_residue_depth,
                    args.decay,
                )
                weights_j = same_residue_atom_weights(
                    atom_j,
                    atom_i,
                    atom_by_id,
                    atom_adjacency,
                    args.same_residue_depth,
                    args.decay,
                )
                for atom_id, weight in weights_i.items():
                    atom_displacements[atom_id] = add(
                        atom_displacements.get(atom_id, (0.0, 0.0, 0.0)),
                        scale(direction, step * weight),
                    )
                for atom_id, weight in weights_j.items():
                    atom_displacements[atom_id] = add(
                        atom_displacements.get(atom_id, (0.0, 0.0, 0.0)),
                        scale(direction, -step * weight),
                    )
                continue
            weights_i = residue_neighborhood_weights(
                key_i,
                key_j,
                residue_adjacency,
                args.group_depth,
                args.decay,
            )
            weights_j = residue_neighborhood_weights(
                key_j,
                key_i,
                residue_adjacency,
                args.group_depth,
                args.decay,
            )
            for key, weight in weights_i.items():
                residue_displacements[key] = add(
                    residue_displacements.get(key, (0.0, 0.0, 0.0)),
                    scale(direction, step * weight),
                )
            for key, weight in weights_j.items():
                residue_displacements[key] = add(
                    residue_displacements.get(key, (0.0, 0.0, 0.0)),
                    scale(direction, -step * weight),
                )

        capped_residue_displacements: dict[tuple[int, str], Vec3] = {}
        for key, displacement in residue_displacements.items():
            length = norm(displacement)
            if length > max_step_nm:
                displacement = scale(normalize(displacement), max_step_nm)
            capped_residue_displacements[key] = displacement
        capped_atom_displacements: dict[int, Vec3] = {}
        for atom_id, displacement in atom_displacements.items():
            length = norm(displacement)
            if length > max_step_nm:
                displacement = scale(normalize(displacement), max_step_nm)
            capped_atom_displacements[atom_id] = displacement

        moved_atoms: list[GroAtom] = []
        for atom in atoms:
            displacement = add(
                capped_residue_displacements.get(residue_key(atom), (0.0, 0.0, 0.0)),
                capped_atom_displacements.get(atom.atomid, (0.0, 0.0, 0.0)),
            )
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
        row["moved_residues"] = len(capped_residue_displacements)
        row["moved_atoms"] = len(capped_atom_displacements)
        row["max_displacement_A"] = max(
            [norm(value) for value in capped_residue_displacements.values()]
            + [norm(value) for value in capped_atom_displacements.values()]
            + [0.0]
        ) * 10.0
        cycle_rows.append(row)

    write_gro(workdir / args.out, f"{title} long-bond-relieved", atoms, box)
    with (workdir / args.cycles_tsv).open("w", encoding="utf-8") as out:
        out.write("cycle\tlong_bond_count\tmax_bond_A\tmoved_residues\tmoved_atoms\tmax_displacement_A\n")
        for row in cycle_rows:
            out.write(
                f"{row['cycle']}\t{row['long_bond_count']}\t{row['max_bond_A']:.6f}\t"
                f"{row.get('moved_residues', 0)}\t{row.get('moved_atoms', 0)}\t"
                f"{row.get('max_displacement_A', 0.0):.6f}\n"
            )
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "threshold_a": args.threshold_a,
        "target_a": args.target_a,
        "initial_long_bond_count": cycle_rows[0]["long_bond_count"],
        "final_long_bond_count": cycle_rows[-1]["long_bond_count"],
        "final_max_bond_A": cycle_rows[-1]["max_bond_A"],
        "cycles_tsv": args.cycles_tsv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        "relieve_long_bonds_complete "
        f"initial={summary['initial_long_bond_count']} final={summary['final_long_bond_count']} "
        f"max_A={summary['final_max_bond_A']:.6f} out={args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", required=True)
    parser.add_argument("--out", default="long_bonds_relieved.gro")
    parser.add_argument("--summary", default="long_bond_relief_summary.json")
    parser.add_argument("--cycles-tsv", default="long_bond_relief_cycles.tsv")
    parser.add_argument("--threshold-a", type=float, default=3.0)
    parser.add_argument("--target-a", type=float, default=1.6)
    parser.add_argument("--max-step-a", type=float, default=0.5)
    parser.add_argument("--max-cycles", type=int, default=8)
    parser.add_argument("--max-bonds-per-cycle", type=int, default=200)
    parser.add_argument("--group-depth", type=int, default=1, help="Residue graph depth moved on each side of a cross-residue long bond.")
    parser.add_argument("--same-residue-depth", type=int, default=1, help="Atom graph depth moved on each side of a same-residue long bond.")
    parser.add_argument("--decay", type=float, default=0.5, help="Displacement weight decay per graph depth.")
    args = parser.parse_args()
    relieve(args)


if __name__ == "__main__":
    main()
