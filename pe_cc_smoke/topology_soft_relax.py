#!/usr/bin/env python3
"""Topology-aware soft coordinate relaxation.

This is a lightweight fallback for cases where a post-crosslink structure has
reasonable bonded geometry and no ring piercings, but still contains many severe
nonbonded close contacts.  It applies short-range soft repulsion to non-excluded
atom pairs while simultaneously pulling bonded pairs toward their force-field
equilibrium lengths.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import deque
from dataclasses import dataclass
from pathlib import Path

from bond_length_param_qc import (
    AtomRec,
    parse_atom_bond_types,
    parse_bondtypes,
    parse_gro,
    parse_topology,
    resolve_forcefield_parameter_paths,
)

Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class OutAtom:
    atom_id: int
    residue_id: int
    residue: str
    atom: str
    xyz_nm: Vec3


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
    return (a[0] / length, a[1] / length, a[2] / length)


def parse_pbc(value: str) -> tuple[bool, bool, bool]:
    if value == "xy":
        return (True, True, False)
    if value == "xyz":
        return (True, True, True)
    if value == "none":
        return (False, False, False)
    raise ValueError(value)


def mic_delta(delta: float, box_len: float, periodic: bool) -> float:
    if not periodic or box_len <= 0:
        return delta
    return delta - round(delta / box_len) * box_len


def mic_vector(a: Vec3, b: Vec3, box: Vec3, pbc: tuple[bool, bool, bool]) -> Vec3:
    return (
        mic_delta(b[0] - a[0], box[0], pbc[0]),
        mic_delta(b[1] - a[1], box[1], pbc[1]),
        mic_delta(b[2] - a[2], box[2], pbc[2]),
    )


def wrap(value: float, box_len: float, periodic: bool) -> float:
    if not periodic or box_len <= 0:
        return value
    return value % box_len


def write_gro(path: Path, title: str, atoms: list[OutAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            x, y, z = atom.xyz_nm
            out.write(
                f"{atom.residue_id % 100000:5d}{atom.residue:<5.5}{atom.atom:>5.5}"
                f"{atom.atom_id % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def build_exclusions(bonds: list[tuple[int, int, float | None, float | None]], depth: int) -> set[tuple[int, int]]:
    graph: dict[int, set[int]] = {}
    for ai, aj, _b0, _kb in bonds:
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)
    excluded: set[tuple[int, int]] = set()
    for start in graph:
        queue: deque[tuple[int, int]] = deque([(start, 0)])
        seen = {start}
        while queue:
            atom_id, level = queue.popleft()
            if level:
                excluded.add((min(start, atom_id), max(start, atom_id)))
            if level == depth:
                continue
            for neighbor in graph.get(atom_id, set()):
                if neighbor in seen:
                    continue
                seen.add(neighbor)
                queue.append((neighbor, level + 1))
    return excluded


def resolve_bond_targets(
    atoms: dict[int, AtomRec],
    bonds: list[tuple[int, int, float | None, float | None]],
    bonded_type: dict[str, str],
    bondtypes: dict[tuple[str, str], tuple[float, float]],
) -> tuple[list[tuple[int, int, float]], int]:
    targets: list[tuple[int, int, float]] = []
    missing = 0
    for ai, aj, explicit_b0, _kb in bonds:
        if ai not in atoms or aj not in atoms:
            continue
        if explicit_b0 is not None:
            targets.append((ai, aj, explicit_b0))
            continue
        ti = bonded_type.get(atoms[ai].atom_type, atoms[ai].atom_type)
        tj = bonded_type.get(atoms[aj].atom_type, atoms[aj].atom_type)
        param = bondtypes.get(tuple(sorted((ti, tj))))
        if param is None:
            missing += 1
            continue
        targets.append((ai, aj, param[0]))
    return targets, missing


def cap(vec: Vec3, max_len: float) -> Vec3:
    length = norm(vec)
    if length <= max_len or length < 1e-12:
        return vec
    return scale(vec, max_len / length)


def add_disp(displacements: dict[int, Vec3], atom_id: int, delta: Vec3) -> None:
    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)


def grid_shape(box: Vec3, pbc: tuple[bool, bool, bool], cutoff_nm: float) -> tuple[tuple[int, int, int], Vec3]:
    ncell = tuple(max(1, int(box[axis] / cutoff_nm)) if pbc[axis] else 0 for axis in range(3))
    actual = tuple((box[axis] / ncell[axis]) if pbc[axis] else cutoff_nm for axis in range(3))
    return ncell, actual


def cell_key(
    coord: Vec3,
    box: Vec3,
    pbc: tuple[bool, bool, bool],
    ncell: tuple[int, int, int],
    cell_len: Vec3,
) -> tuple[int, int, int]:
    key = []
    for axis in range(3):
        value = wrap(coord[axis], box[axis], pbc[axis])
        index = math.floor(value / cell_len[axis])
        if pbc[axis]:
            index = min(ncell[axis] - 1, index)
        key.append(index)
    return key[0], key[1], key[2]


def neighbor_keys(
    key: tuple[int, int, int],
    box: Vec3,
    pbc: tuple[bool, bool, bool],
    ncell: tuple[int, int, int],
) -> list[tuple[int, int, int]]:
    keys: list[tuple[int, int, int]] = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                values = [key[0] + dx, key[1] + dy, key[2] + dz]
                for axis in range(3):
                    if pbc[axis]:
                        values[axis] %= ncell[axis]
                keys.append((values[0], values[1], values[2]))
    return keys


def clash_pass(
    coords: dict[int, Vec3],
    atom_order: list[int],
    box: Vec3,
    pbc: tuple[bool, bool, bool],
    exclusions: set[tuple[int, int]],
    cutoff_nm: float,
    max_pairs: int,
) -> list[tuple[int, int, float, Vec3]]:
    ncell, cell_len = grid_shape(box, pbc, cutoff_nm)
    grid: dict[tuple[int, int, int], list[int]] = {}
    for atom_id in atom_order:
        grid.setdefault(cell_key(coords[atom_id], box, pbc, ncell, cell_len), []).append(atom_id)
    pairs: list[tuple[int, int, float, Vec3]] = []
    seen: set[tuple[int, int]] = set()
    for atom_id in atom_order:
        key = cell_key(coords[atom_id], box, pbc, ncell, cell_len)
        for neigh_key in neighbor_keys(key, box, pbc, ncell):
            for other_id in grid.get(neigh_key, []):
                if other_id <= atom_id:
                    continue
                pair = (atom_id, other_id)
                if pair in seen or pair in exclusions:
                    continue
                seen.add(pair)
                vec = mic_vector(coords[other_id], coords[atom_id], box, pbc)  # other -> atom
                distance = norm(vec)
                if distance < cutoff_nm:
                    pairs.append((atom_id, other_id, distance, vec))
    pairs.sort(key=lambda item: item[2])
    return pairs[:max_pairs]


def bond_deviation_count(
    coords: dict[int, Vec3],
    bond_targets: list[tuple[int, int, float]],
    box: Vec3,
    pbc: tuple[bool, bool, bool],
    fail_nm: float,
) -> tuple[int, float]:
    count = 0
    max_abs = 0.0
    for ai, aj, b0 in bond_targets:
        distance = norm(mic_vector(coords[ai], coords[aj], box, pbc))
        delta = abs(distance - b0)
        max_abs = max(max_abs, delta)
        if delta >= fail_nm:
            count += 1
    return count, max_abs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", default="topology_soft_relaxed.gro")
    parser.add_argument("--summary", default="topology_soft_relax_summary.json")
    parser.add_argument("--cycles-csv", default="topology_soft_relax_cycles.csv")
    parser.add_argument("--pbc", default="xy", choices=["xy", "xyz", "none"])
    parser.add_argument("--exclude-depth", type=int, default=3)
    parser.add_argument("--clash-cutoff-a", type=float, default=1.0)
    parser.add_argument("--max-pairs-per-cycle", type=int, default=5000)
    parser.add_argument("--cycles", type=int, default=500)
    parser.add_argument("--max-step-a", type=float, default=0.05)
    parser.add_argument("--clash-weight", type=float, default=0.40)
    parser.add_argument("--bond-weight", type=float, default=0.20)
    parser.add_argument("--bond-deadzone-a", type=float, default=0.03)
    parser.add_argument("--fail-delta-a", type=float, default=0.25)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    lines = (workdir / args.gro).read_text(encoding="utf-8", errors="ignore").splitlines()
    title = lines[0].strip() if lines else args.gro
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)
    bond_targets, missing = resolve_bond_targets(top_atoms, bonds, bonded_type, bondtypes)
    exclusions = build_exclusions(bonds, args.exclude_depth)
    pbc = parse_pbc(args.pbc)
    atom_order = sorted(gro_atoms)
    coords: dict[int, Vec3] = {atom_id: gro_atoms[atom_id].xyz_nm for atom_id in atom_order}

    cutoff_nm = args.clash_cutoff_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    bond_deadzone_nm = args.bond_deadzone_a / 10.0
    fail_nm = args.fail_delta_a / 10.0
    rows: list[dict[str, object]] = []

    for cycle in range(args.cycles + 1):
        clashes = clash_pass(coords, atom_order, box, pbc, exclusions, cutoff_nm, args.max_pairs_per_cycle)
        bond_fail, max_bond_delta = bond_deviation_count(coords, bond_targets, box, pbc, fail_nm)
        row: dict[str, object] = {
            "cycle": cycle,
            "clash_count_sampled": len(clashes),
            "min_clash_a": clashes[0][2] * 10.0 if clashes else 0.0,
            "bond_fail_count": bond_fail,
            "max_bond_delta_a": max_bond_delta * 10.0,
            "moved_atoms": 0,
            "max_displacement_a": 0.0,
        }
        if cycle == args.cycles or (not clashes and bond_fail == 0):
            rows.append(row)
            break

        displacements: dict[int, Vec3] = {}
        for ai, aj, distance, vec_ji in clashes:
            direction = normalize(vec_ji)
            overlap = max(cutoff_nm - distance, 0.0)
            step = 0.5 * args.clash_weight * overlap
            add_disp(displacements, ai, scale(direction, step))
            add_disp(displacements, aj, scale(direction, -step))

        for ai, aj, b0 in bond_targets:
            vec_ij = mic_vector(coords[ai], coords[aj], box, pbc)
            distance = norm(vec_ij)
            if distance < 1e-12:
                continue
            delta = distance - b0
            if abs(delta) < bond_deadzone_nm:
                continue
            direction = normalize(vec_ij)
            step = 0.5 * args.bond_weight * (abs(delta) - bond_deadzone_nm)
            if delta > 0:
                add_disp(displacements, ai, scale(direction, step))
                add_disp(displacements, aj, scale(direction, -step))
            else:
                add_disp(displacements, ai, scale(direction, -step))
                add_disp(displacements, aj, scale(direction, step))

        capped = {atom_id: cap(delta, max_step_nm) for atom_id, delta in displacements.items()}
        for atom_id, delta in capped.items():
            x, y, z = add(coords[atom_id], delta)
            coords[atom_id] = (
                wrap(x, box[0], pbc[0]),
                wrap(y, box[1], pbc[1]),
                wrap(z, box[2], pbc[2]),
            )
        row["moved_atoms"] = len(capped)
        row["max_displacement_a"] = max((norm(delta) for delta in capped.values()), default=0.0) * 10.0
        rows.append(row)

    with (workdir / args.cycles_csv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    out_atoms = [
        OutAtom(
            atom_id=atom_id,
            residue_id=gro_atoms[atom_id].residue_id,
            residue=gro_atoms[atom_id].residue,
            atom=gro_atoms[atom_id].atom,
            xyz_nm=coords[atom_id],
        )
        for atom_id in atom_order
    ]
    write_gro(workdir / args.out, f"{title} topology-soft-relaxed", out_atoms, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "missing_bond_param_count": missing,
        "pbc": args.pbc,
        "exclude_depth": args.exclude_depth,
        "clash_cutoff_a": args.clash_cutoff_a,
        "initial": rows[0],
        "final": rows[-1],
        "cycles_csv": args.cycles_csv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "topology_soft_relax_complete "
        f"clashes={rows[-1]['clash_count_sampled']} bond_fail={rows[-1]['bond_fail_count']} "
        f"min_clash_A={float(rows[-1]['min_clash_a']):.6f} "
        f"max_bond_delta_A={float(rows[-1]['max_bond_delta_a']):.6f} out={args.out}"
    )


if __name__ == "__main__":
    main()
