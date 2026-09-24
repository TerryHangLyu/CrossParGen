#!/usr/bin/env python3
"""Relieve crosslink endpoint bond deviations by translating non-2C5 residues."""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class Atom:
    resid: int
    resname: str
    atomname: str
    atomid: int
    xyz: Vec3


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def norm(a: Vec3) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def cap(a: Vec3, max_len: float) -> Vec3:
    length = norm(a)
    if length <= max_len or length < 1e-12:
        return a
    return scale(a, max_len / length)


def mic_delta(delta: float, box: float) -> float:
    return delta - round(delta / box) * box if box else delta


def mic_vec(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return tuple(mic_delta(b[i] - a[i], box[i]) for i in range(3))  # type: ignore[return-value]


def wrap(a: Vec3, box: Vec3) -> Vec3:
    return tuple((a[i] % box[i]) if box[i] > 0 else a[i] for i in range(3))  # type: ignore[return-value]


def parse_gro(path: Path) -> tuple[str, list[Atom], Vec3]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    title = lines[0]
    natoms = int(lines[1].strip())
    atoms = []
    for raw in lines[2 : 2 + natoms]:
        atoms.append(
            Atom(
                resid=int(raw[0:5]),
                resname=raw[5:10].strip(),
                atomname=raw[10:15].strip(),
                atomid=int(raw[15:20]),
                xyz=(float(raw[20:28]), float(raw[28:36]), float(raw[36:44])),
            )
        )
    box = tuple(float(x) for x in lines[2 + natoms].split()[:3])  # type: ignore[assignment]
    return title, atoms, box


def write_gro(path: Path, title: str, atoms: list[Atom], coords: dict[int, Vec3], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title} endpoint-bond-relieved\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            x, y, z = coords.get(atom.atomid, atom.xyz)
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname:<5.5}{atom.atomname:>5.5}"
                f"{atom.atomid % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--bond-qc", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--fixed-resname", default="2C5")
    parser.add_argument("--threshold-a", type=float, default=0.25)
    parser.add_argument("--target-delta-a", type=float, default=0.12)
    parser.add_argument("--max-step-a", type=float, default=0.12)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    by_id = {atom.atomid: atom for atom in atoms}
    by_residue: dict[tuple[int, str], list[int]] = defaultdict(list)
    for atom in atoms:
        by_residue[(atom.resid, atom.resname)].append(atom.atomid)

    max_step_nm = args.max_step_a / 10.0
    target_delta_nm = args.target_delta_a / 10.0
    threshold_a = args.threshold_a
    residue_disp: dict[tuple[int, str], Vec3] = defaultdict(lambda: (0.0, 0.0, 0.0))
    selected = []

    with (workdir / args.bond_qc).open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            abs_delta_a = float(row["abs_delta_a"])
            if abs_delta_a < threshold_a:
                continue
            ai = int(row["atom_i"])
            aj = int(row["atom_j"])
            atom_i = by_id[ai]
            atom_j = by_id[aj]
            i_fixed = atom_i.resname == args.fixed_resname
            j_fixed = atom_j.resname == args.fixed_resname
            if i_fixed == j_fixed:
                continue
            fixed = atom_i if i_fixed else atom_j
            moving = atom_j if i_fixed else atom_i
            moving_key = (moving.resid, moving.resname)
            vec_moving_to_fixed = mic_vec(moving.xyz, fixed.xyz, box)
            distance = norm(vec_moving_to_fixed)
            if distance < 1e-12:
                continue
            direction_to_fixed = scale(vec_moving_to_fixed, 1.0 / distance)
            delta_nm = float(row["delta_a"]) / 10.0
            excess = max(abs(delta_nm) - target_delta_nm, 0.0)
            step = min(max_step_nm, excess)
            if delta_nm > 0.0:
                disp = scale(direction_to_fixed, step)
            else:
                disp = scale(direction_to_fixed, -step)
            residue_disp[moving_key] = add(residue_disp[moving_key], disp)
            selected.append(
                {
                    "bond_id": row["bond_id"],
                    "moving_residue": f"{moving.resname}{moving.resid}",
                    "fixed_atom": fixed.atomid,
                    "moving_atom": moving.atomid,
                    "abs_delta_a": abs_delta_a,
                    "step_a": step * 10.0,
                }
            )

    coords = {atom.atomid: atom.xyz for atom in atoms}
    capped_disp = {key: cap(value, max_step_nm) for key, value in residue_disp.items()}
    for key, disp in capped_disp.items():
        for atom_id in by_residue[key]:
            coords[atom_id] = wrap(add(coords[atom_id], disp), box)

    write_gro(workdir / args.out, title, atoms, coords, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "selected_bonds": selected,
        "moved_residues": [
            {"residue": f"{key[1]}{key[0]}", "disp_a": norm(value) * 10.0}
            for key, value in sorted(capped_disp.items())
        ],
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"endpoint_bond_relief moved_residues={len(capped_disp)} "
        f"selected_bonds={len(selected)} out={args.out}"
    )


if __name__ == "__main__":
    main()
