#!/usr/bin/env python3
"""Repair crosslink endpoint bonds by rigidly translating whole 2C5 residues."""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

from bond_length_param_qc import (
    AtomRec,
    GroAtom,
    parse_atom_bond_types,
    parse_bondtypes,
    parse_gro,
    parse_topology,
    resolve_forcefield_parameter_paths,
)


Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class EndpointBond:
    bond_id: int
    fixed_atom: int
    movable_atom: int
    movable_resid: int
    movable_resname: str
    distance_nm: float
    b0_nm: float
    delta_nm: float
    correction_nm: Vec3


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


def cap(a: Vec3, max_len: float) -> Vec3:
    length = norm(a)
    if length <= max_len or length < 1e-12:
        return a
    return scale(a, max_len / length)


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(b[0] - a[0], box[0]),
        mic_delta(b[1] - a[1], box[1]),
        mic_delta(b[2] - a[2], box[2]),
    )


def wrap(value: float, box_len: float) -> float:
    return value % box_len if box_len > 0 else value


def write_gro(path: Path, title: str, atoms: dict[int, GroAtom], box: Vec3) -> None:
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


def resolve_b0(
    ai: int,
    aj: int,
    explicit_b0: float | None,
    atoms: dict[int, AtomRec],
    bonded_type: dict[str, str],
    bondtypes: dict[tuple[str, str], tuple[float, float]],
) -> float | None:
    if explicit_b0 is not None:
        return explicit_b0
    atom_i = atoms[ai]
    atom_j = atoms[aj]
    bi = bonded_type.get(atom_i.atom_type, atom_i.atom_type)
    bj = bonded_type.get(atom_j.atom_type, atom_j.atom_type)
    param = bondtypes.get(tuple(sorted((bi, bj))))
    return None if param is None else param[0]


def collect_endpoint_bonds(
    gro_atoms: dict[int, GroAtom],
    top_atoms: dict[int, AtomRec],
    bonds: list[tuple[int, int, float | None, float | None]],
    bonded_type: dict[str, str],
    bondtypes: dict[tuple[str, str], tuple[float, float]],
    box: Vec3,
    threshold_nm: float,
    movable_resname: str,
    fixed_resnames: set[str],
) -> list[EndpointBond]:
    rows: list[EndpointBond] = []
    for bond_id, (ai, aj, explicit_b0, _kb) in enumerate(bonds, 1):
        if ai not in gro_atoms or aj not in gro_atoms or ai not in top_atoms or aj not in top_atoms:
            continue
        ti = top_atoms[ai]
        tj = top_atoms[aj]
        if ti.residue == movable_resname and tj.residue in fixed_resnames:
            movable_atom, fixed_atom = ai, aj
            movable_top = ti
        elif tj.residue == movable_resname and ti.residue in fixed_resnames:
            movable_atom, fixed_atom = aj, ai
            movable_top = tj
        else:
            continue
        b0 = resolve_b0(ai, aj, explicit_b0, top_atoms, bonded_type, bondtypes)
        if b0 is None:
            continue
        vec = mic_vector(gro_atoms[fixed_atom].xyz_nm, gro_atoms[movable_atom].xyz_nm, box)
        distance = norm(vec)
        delta = distance - b0
        if abs(delta) < threshold_nm:
            continue
        direction = normalize(vec)
        correction = scale(direction, b0 - distance)
        rows.append(
            EndpointBond(
                bond_id=bond_id,
                fixed_atom=fixed_atom,
                movable_atom=movable_atom,
                movable_resid=movable_top.residue_id,
                movable_resname=movable_top.residue,
                distance_nm=distance,
                b0_nm=b0,
                delta_nm=delta,
                correction_nm=correction,
            )
        )
    rows.sort(key=lambda row: abs(row.delta_nm), reverse=True)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", default="rigid_endpoint_repaired.gro")
    parser.add_argument("--summary", default="rigid_endpoint_repair.json")
    parser.add_argument("--moves-csv", default="rigid_endpoint_repair_moves.csv")
    parser.add_argument("--threshold-a", type=float, default=0.25)
    parser.add_argument("--max-step-a", type=float, default=0.08)
    parser.add_argument("--move-scale", type=float, default=0.5)
    parser.add_argument("--max-residues", type=int, default=999999)
    parser.add_argument("--movable-resname", default="2C5")
    parser.add_argument("--fixed-resnames", default="2CD,2CU")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    title = (workdir / args.gro).read_text(encoding="utf-8", errors="ignore").splitlines()[0].strip()
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)
    fixed_resnames = {name.strip() for name in args.fixed_resnames.split(",") if name.strip()}
    endpoint_bonds = collect_endpoint_bonds(
        gro_atoms,
        top_atoms,
        bonds,
        bonded_type,
        bondtypes,
        box,
        args.threshold_a / 10.0,
        args.movable_resname,
        fixed_resnames,
    )

    by_residue: dict[tuple[int, str], list[EndpointBond]] = {}
    for row in endpoint_bonds:
        by_residue.setdefault((row.movable_resid, row.movable_resname), []).append(row)

    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in gro_atoms.values():
        residue_atoms.setdefault((atom.residue_id, atom.residue), []).append(atom.atom_id)

    moves: dict[tuple[int, str], Vec3] = {}
    sorted_groups = sorted(
        by_residue.items(),
        key=lambda item: max(abs(row.delta_nm) for row in item[1]),
        reverse=True,
    )[: args.max_residues]
    for key, rows in sorted_groups:
        total = (0.0, 0.0, 0.0)
        total_weight = 0.0
        for row in rows:
            weight = max(abs(row.delta_nm), 1e-6)
            total = add(total, scale(row.correction_nm, weight))
            total_weight += weight
        move = scale(total, args.move_scale / total_weight) if total_weight else total
        moves[key] = cap(move, args.max_step_a / 10.0)

    moved_atoms: dict[int, GroAtom] = dict(gro_atoms)
    for key, move in moves.items():
        for atom_id in residue_atoms.get(key, []):
            atom = moved_atoms[atom_id]
            x, y, z = atom.xyz_nm
            moved_atoms[atom_id] = GroAtom(
                atom_id=atom.atom_id,
                residue_id=atom.residue_id,
                residue=atom.residue,
                atom=atom.atom,
                xyz_nm=(wrap(x + move[0], box[0]), wrap(y + move[1], box[1]), wrap(z + move[2], box[2])),
            )

    with (workdir / args.moves_csv).open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "residue_id",
            "residue",
            "bad_bond_count",
            "move_x_a",
            "move_y_a",
            "move_z_a",
            "move_norm_a",
            "worst_delta_a",
            "bond_ids",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for key, rows in sorted_groups:
            move = moves[key]
            writer.writerow(
                {
                    "residue_id": key[0],
                    "residue": key[1],
                    "bad_bond_count": len(rows),
                    "move_x_a": move[0] * 10.0,
                    "move_y_a": move[1] * 10.0,
                    "move_z_a": move[2] * 10.0,
                    "move_norm_a": norm(move) * 10.0,
                    "worst_delta_a": max(abs(row.delta_nm) for row in rows) * 10.0,
                    "bond_ids": ",".join(str(row.bond_id) for row in rows),
                }
            )
    write_gro(workdir / args.out, f"{title} rigid endpoint repaired", moved_atoms, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "endpoint_bad_bond_count": len(endpoint_bonds),
        "moved_residue_count": len(moves),
        "threshold_a": args.threshold_a,
        "max_step_a": args.max_step_a,
        "move_scale": args.move_scale,
        "moves_csv": args.moves_csv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
