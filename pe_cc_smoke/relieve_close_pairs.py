#!/usr/bin/env python3
"""Relieve very short explicit [ pairs ] contacts, primarily by moving H atoms."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from lammps_soft_relax import GroAtom, TopAtom, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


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
    return scale(a, 1.0 / length)


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return tuple(mic_delta(b[i] - a[i], box[i]) for i in range(3))  # type: ignore[return-value]


def wrap(a: Vec3, box: Vec3) -> Vec3:
    out = []
    for i, value in enumerate(a):
        out.append(value % box[i] if box[i] > 0 else value)
    return (out[0], out[1], out[2])


def is_hydrogen(atom: GroAtom | TopAtom) -> bool:
    name = atom.atomname if isinstance(atom, GroAtom) else atom.atom
    return name.upper().startswith("H")


def parse_pairs(top: Path) -> list[tuple[int, int]]:
    pairs: list[tuple[int, int]] = []
    section = None
    for line in top.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip()
            continue
        if section != "pairs" or not stripped or stripped.startswith(";"):
            continue
        fields = stripped.split()
        if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
            pairs.append((int(fields[0]), int(fields[1])))
    return pairs


def build_parent_map(atoms: dict[int, GroAtom], bonds: list[tuple[int, int]]) -> dict[int, int]:
    parents: dict[int, int] = {}
    for i, j in bonds:
        ai = atoms.get(i)
        aj = atoms.get(j)
        if ai is None or aj is None:
            continue
        if is_hydrogen(ai) and not is_hydrogen(aj):
            parents[i] = j
        elif is_hydrogen(aj) and not is_hydrogen(ai):
            parents[j] = i
    return parents


def pair_distance(a: int, b: int, coords: dict[int, Vec3], box: Vec3) -> float:
    return norm(mic_vector(coords[a], coords[b], box))


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname:<5.5}{atom.atomname:>5.5}"
                f"{atom.atomid % 100000:5d}{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def atom_label(atom: GroAtom) -> str:
    return f"{atom.resname}{atom.resid}:{atom.atomname}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--cycles-tsv", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--cutoff-a", type=float, default=0.8)
    parser.add_argument("--target-a", type=float, default=1.05)
    parser.add_argument("--max-cycles", type=int, default=80)
    parser.add_argument("--max-pairs-per-cycle", type=int, default=500)
    parser.add_argument("--heavy-action", choices=("ignore", "atomwise"), default="ignore")
    parser.add_argument("--max-heavy-step-a", type=float, default=0.02)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atom_list, box = parse_gro(workdir / args.gro)
    atoms = {atom.atomid: atom for atom in atom_list}
    _top_atoms, bonds = parse_topology(workdir / args.top)
    pairs = parse_pairs(workdir / args.top)
    parents = build_parent_map(atoms, bonds)
    cutoff_nm = args.cutoff_a / 10.0
    target_nm = args.target_a / 10.0
    max_heavy_step_nm = args.max_heavy_step_a / 10.0
    coords: dict[int, Vec3] = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atom_list}
    rows: list[dict[str, int | float]] = []

    for cycle in range(args.max_cycles + 1):
        close = sorted(
            [(pair_distance(i, j, coords, box), i, j) for i, j in pairs],
            key=lambda item: item[0],
        )
        close = [item for item in close if item[0] < cutoff_nm]
        rows.append(
            {
                "cycle": cycle,
                "close_pair_count": len(close),
                "min_pair_distance_A": close[0][0] * 10.0 if close else 0.0,
            }
        )
        if not close or cycle == args.max_cycles:
            break

        moved = 0
        for _distance, i, j in close[: args.max_pairs_per_cycle]:
            candidates = []
            if i in parents:
                candidates.append((i, j))
            if j in parents:
                candidates.append((j, i))
            if not candidates:
                if args.heavy_action == "atomwise":
                    ci = coords[i]
                    cj_near_i = add(ci, mic_vector(ci, coords[j], box))
                    direction = normalize(sub(ci, cj_near_i))
                    current_distance = norm(sub(ci, cj_near_i))
                    step = min(max_heavy_step_nm, max(0.0, target_nm - current_distance) * 0.5)
                    if step > 0.0:
                        coords[i] = wrap(add(ci, scale(direction, step)), box)
                        coords[j] = wrap(add(coords[j], scale(direction, -step)), box)
                        moved += 2
                continue
            for h_atom_id, other_id in candidates:
                parent_id = parents[h_atom_id]
                parent_coord = coords[parent_id]
                other_near_parent = add(parent_coord, mic_vector(parent_coord, coords[other_id], box))
                current_h_near_parent = add(parent_coord, mic_vector(parent_coord, coords[h_atom_id], box))
                bond_len = norm(sub(current_h_near_parent, parent_coord))
                if not (0.07 <= bond_len <= 0.13):
                    bond_len = 0.109
                direction = normalize(sub(parent_coord, other_near_parent))
                new_h = add(parent_coord, scale(direction, max(bond_len, target_nm * 0.9)))
                coords[h_atom_id] = wrap(new_h, box)
                moved += 1
        rows[-1]["moved_hydrogens"] = moved
        if moved == 0:
            break

    final_close = sorted(
        [(pair_distance(i, j, coords, box), i, j) for i, j in pairs if pair_distance(i, j, coords, box) < cutoff_nm],
        key=lambda item: item[0],
    )
    out_atoms: list[GroAtom] = []
    for atom in atom_list:
        coord = coords[atom.atomid]
        out_atoms.append(
            GroAtom(
                resid=atom.resid,
                resname=atom.resname,
                atomname=atom.atomname,
                atomid=atom.atomid,
                x=coord[0],
                y=coord[1],
                z=coord[2],
            )
        )
    write_gro(workdir / args.out, f"{title} close-pairs-relieved", out_atoms, box)
    with (workdir / args.cycles_tsv).open("w", encoding="utf-8") as handle:
        handle.write("cycle\tclose_pair_count\tmin_pair_distance_A\tmoved_hydrogens\n")
        for row in rows:
            handle.write(
                f"{row['cycle']}\t{row['close_pair_count']}\t"
                f"{float(row['min_pair_distance_A']):.6f}\t{row.get('moved_hydrogens', 0)}\n"
            )
    with (workdir / args.report).open("w", encoding="utf-8") as handle:
        handle.write("distance_A\tatom_i\tlabel_i\tatom_j\tlabel_j\n")
        for distance_nm, i, j in final_close[:500]:
            handle.write(f"{distance_nm * 10.0:.6f}\t{i}\t{atom_label(atoms[i])}\t{j}\t{atom_label(atoms[j])}\n")
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "cutoff_a": args.cutoff_a,
        "target_a": args.target_a,
        "pair_count": len(pairs),
        "initial_close_pair_count": int(rows[0]["close_pair_count"]) if rows else 0,
        "final_close_pair_count": len(final_close),
        "final_min_pair_distance_A": final_close[0][0] * 10.0 if final_close else 0.0,
        "cycles": rows,
        "report": args.report,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "relieve_close_pairs_complete "
        f"initial={summary['initial_close_pair_count']} final={summary['final_close_pair_count']} "
        f"min_A={summary['final_min_pair_distance_A']:.6f} out={args.out}"
    )


if __name__ == "__main__":
    main()
