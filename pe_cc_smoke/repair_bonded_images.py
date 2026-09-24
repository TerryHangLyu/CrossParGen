#!/usr/bin/env python3
"""Repair residue-local bonded images in a GRO file.

The 20260702 crosslink probe can leave a 2C crosslink residue split over
different periodic images after pdb2gmx.  This script uses the GROMACS topology
bond graph to unwrap atoms within each residue, then translates the residue as a
whole back into the primary box when its span fits.

It is intentionally conservative: it only uses same-residue bonds for the
repair, and it writes a QC summary before/after so failed cases are visible.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict, deque
from pathlib import Path

from lammps_soft_relax import GroAtom, TopAtom, parse_gro, parse_topology


Vec3 = tuple[float, float, float]


def mic_delta(delta: float, box_len: float) -> float:
    if box_len <= 0.0:
        return delta
    return delta - round(delta / box_len) * box_len


def dist_nm(
    a: Vec3,
    b: Vec3,
    box: Vec3 | None = None,
    periodic_axes: tuple[bool, bool, bool] = (True, True, True),
) -> float:
    delta = [b[i] - a[i] for i in range(3)]
    if box is not None:
        delta = [
            mic_delta(delta[i], box[i]) if periodic_axes[i] else delta[i]
            for i in range(3)
        ]
    return math.sqrt(sum(v * v for v in delta))


def atom_coord(atom: GroAtom) -> Vec3:
    return atom.x, atom.y, atom.z


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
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


def topology_residue_key(top_atom: TopAtom) -> tuple[int, str]:
    return top_atom.resnr, top_atom.residue


def build_same_residue_adjacency(
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    target_resnames: set[str] | None,
) -> dict[tuple[int, str], dict[int, set[int]]]:
    top_by_id = {atom.atomid: atom for atom in top_atoms}
    adjacency: dict[tuple[int, str], dict[int, set[int]]] = {}
    for atom in top_atoms:
        if target_resnames is not None and atom.residue not in target_resnames:
            continue
        key = topology_residue_key(atom)
        adjacency.setdefault(key, {}).setdefault(atom.atomid, set())
    for atom_i, atom_j in bonds:
        top_i = top_by_id.get(atom_i)
        top_j = top_by_id.get(atom_j)
        if top_i is None or top_j is None:
            continue
        key_i = topology_residue_key(top_i)
        key_j = topology_residue_key(top_j)
        if key_i != key_j or key_i not in adjacency:
            continue
        adjacency[key_i].setdefault(atom_i, set()).add(atom_j)
        adjacency[key_i].setdefault(atom_j, set()).add(atom_i)
    return adjacency


def translate_group_into_box(
    coords: dict[int, Vec3],
    atom_ids: list[int],
    box: Vec3,
    wrap_axes: tuple[bool, bool, bool],
) -> dict[int, Vec3]:
    shift = [0.0, 0.0, 0.0]
    for axis in range(3):
        if not wrap_axes[axis]:
            continue
        values = [coords[atom_id][axis] for atom_id in atom_ids]
        lo = min(values)
        hi = max(values)
        span = hi - lo
        if box[axis] <= 0.0 or span > box[axis] + 1e-6:
            continue
        if lo < 0.0:
            shift[axis] = math.ceil((-lo) / box[axis]) * box[axis]
        elif hi > box[axis]:
            shift[axis] = -math.ceil((hi - box[axis]) / box[axis]) * box[axis]
        values2 = [v + shift[axis] for v in values]
        lo2 = min(values2)
        hi2 = max(values2)
        if lo2 < -1e-6 or hi2 > box[axis] + 1e-6:
            center = 0.5 * (lo + hi)
            target = 0.5 * box[axis]
            shift[axis] = round((target - center) / box[axis]) * box[axis]
    out = {}
    shift_vec = (shift[0], shift[1], shift[2])
    for atom_id in atom_ids:
        coord = coords[atom_id]
        out[atom_id] = (coord[0] + shift_vec[0], coord[1] + shift_vec[1], coord[2] + shift_vec[2])
    return out


def unwrap_residue_components(
    coords: dict[int, Vec3],
    adjacency: dict[int, set[int]],
    box: Vec3,
    wrap_axes: tuple[bool, bool, bool],
) -> dict[int, Vec3]:
    repaired: dict[int, Vec3] = {}
    visited: set[int] = set()
    for start in sorted(adjacency):
        if start in visited:
            continue
        repaired[start] = coords[start]
        visited.add(start)
        queue: deque[int] = deque([start])
        component = [start]
        while queue:
            atom_i = queue.popleft()
            base = repaired[atom_i]
            for atom_j in sorted(adjacency.get(atom_i, set())):
                if atom_j in visited:
                    continue
                raw_delta = tuple(
                    mic_delta(
                        coords[atom_j][axis] - coords[atom_i][axis], box[axis]
                    )
                    if wrap_axes[axis]
                    else coords[atom_j][axis] - coords[atom_i][axis]
                    for axis in range(3)
                )
                repaired[atom_j] = (base[0] + raw_delta[0], base[1] + raw_delta[1], base[2] + raw_delta[2])
                visited.add(atom_j)
                component.append(atom_j)
                queue.append(atom_j)
        repaired.update(translate_group_into_box(repaired, component, box, wrap_axes))
    return repaired


def bond_qc(
    atoms: list[GroAtom],
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    box: Vec3,
    warn_a: float,
    periodic_axes: tuple[bool, bool, bool],
) -> dict[str, object]:
    coords = {atom.atomid: atom_coord(atom) for atom in atoms}
    top_by_id = {atom.atomid: atom for atom in top_atoms}
    long_rows = []
    max_mic = (0.0, None)
    for bond_id, (atom_i, atom_j) in enumerate(bonds, 1):
        d_a = dist_nm(
            coords[atom_i], coords[atom_j], box, periodic_axes
        ) * 10.0
        if d_a > max_mic[0]:
            max_mic = (d_a, (bond_id, atom_i, atom_j))
        if d_a > warn_a:
            top_i = top_by_id[atom_i]
            top_j = top_by_id[atom_j]
            long_rows.append(
                {
                    "bond_id": bond_id,
                    "atom_i": atom_i,
                    "atom_j": atom_j,
                    "distance_a": d_a,
                    "res_i": f"{top_i.residue}{top_i.resnr}:{top_i.atom}",
                    "res_j": f"{top_j.residue}{top_j.resnr}:{top_j.atom}",
                }
            )
    return {
        "long_bond_warn_a": warn_a,
        "long_bond_count": len(long_rows),
        "max_mic_bond_a": max_mic[0],
        "max_mic_bond": max_mic[1],
        "long_bonds": long_rows[:50],
    }


def repair(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    target_resnames = {part.strip() for part in args.resnames.split(",") if part.strip()} if args.resnames else None
    coords = {atom.atomid: atom_coord(atom) for atom in gro_atoms}
    adjacency_by_residue = build_same_residue_adjacency(top_atoms, bonds, target_resnames)
    repaired_coords = dict(coords)
    repaired_residue_count = 0
    repaired_atom_count = 0
    wrap_axes = tuple(axis in args.wrap_axes for axis in "xyz")
    for _residue, adjacency in adjacency_by_residue.items():
        if len(adjacency) < 2:
            continue
        local = unwrap_residue_components(coords, adjacency, box, wrap_axes)
        changed = [atom_id for atom_id, coord in local.items() if dist_nm(coords[atom_id], coord) > 1e-6]
        if changed:
            repaired_residue_count += 1
            repaired_atom_count += len(changed)
            repaired_coords.update(local)
    repaired_atoms = [
        GroAtom(
            resid=atom.resid,
            resname=atom.resname,
            atomname=atom.atomname,
            atomid=atom.atomid,
            x=repaired_coords[atom.atomid][0],
            y=repaired_coords[atom.atomid][1],
            z=repaired_coords[atom.atomid][2],
        )
        for atom in gro_atoms
    ]
    before = bond_qc(gro_atoms, top_atoms, bonds, box, args.warn_a, wrap_axes)
    after = bond_qc(repaired_atoms, top_atoms, bonds, box, args.warn_a, wrap_axes)
    write_gro(workdir / args.out, f"{title} residue-local bonded image repair", repaired_atoms, box)
    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "out_gro": args.out,
        "target_resnames": sorted(target_resnames) if target_resnames is not None else None,
        "wrap_axes": args.wrap_axes,
        "repaired_residue_count": repaired_residue_count,
        "repaired_atom_count": repaired_atom_count,
        "before": before,
        "after": after,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"repaired_residues={repaired_residue_count} "
        f"before_long={before['long_bond_count']} after_long={after['long_bond_count']} "
        f"out={workdir / args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", default="conf.gro")
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--out", default="bonded_image_repaired.gro")
    parser.add_argument("--summary", default="bonded_image_repair_summary.json")
    parser.add_argument("--resnames", default=None, help="Comma-separated residue names to repair; omit for all residues.")
    parser.add_argument("--warn-a", type=float, default=3.0)
    parser.add_argument(
        "--wrap-axes",
        default="xy",
        help="Axes translated back into the primary box after unwrapping. Use xy for slab systems with nonperiodic z.",
    )
    args = parser.parse_args()
    repair(args)


if __name__ == "__main__":
    main()
