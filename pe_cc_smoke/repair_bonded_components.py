#!/usr/bin/env python3
"""Unwrap whole bonded components so local bonded images are continuous."""
from __future__ import annotations

import argparse
import json
import math
from collections import deque
from pathlib import Path

from lammps_soft_relax import GroAtom, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


def mic_delta(delta: float, box_len: float) -> float:
    if box_len <= 0.0:
        return delta
    return delta - round(delta / box_len) * box_len


def dist(a: Vec3, b: Vec3) -> float:
    return math.sqrt(sum((b[i] - a[i]) ** 2 for i in range(3)))


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname[:5]:>5s}"
                f"{atom.atomname[:5]:>5s}{atom.atomid % 100000:5d}"
                f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def build_graph(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for atom_i, atom_j in bonds:
        graph.setdefault(atom_i, set()).add(atom_j)
        graph.setdefault(atom_j, set()).add(atom_i)
    return graph


def translate_component_into_box(
    coords: dict[int, Vec3],
    atom_ids: list[int],
    box: Vec3,
    wrap_axes: tuple[bool, bool, bool],
) -> None:
    for axis in range(3):
        if not wrap_axes[axis] or box[axis] <= 0.0:
            continue
        values = [coords[atom_id][axis] for atom_id in atom_ids]
        lo = min(values)
        hi = max(values)
        span = hi - lo
        if span > box[axis]:
            continue
        shift = 0.0
        if lo < 0.0:
            shift = math.ceil(-lo / box[axis]) * box[axis]
        elif hi > box[axis]:
            shift = -math.ceil((hi - box[axis]) / box[axis]) * box[axis]
        if shift:
            for atom_id in atom_ids:
                old = coords[atom_id]
                coords[atom_id] = (
                    old[0] + (shift if axis == 0 else 0.0),
                    old[1] + (shift if axis == 1 else 0.0),
                    old[2] + (shift if axis == 2 else 0.0),
                )


def unwrap_components(
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    box: Vec3,
    unwrap_axes: tuple[bool, bool, bool],
    wrap_axes: tuple[bool, bool, bool],
) -> tuple[dict[int, Vec3], list[int]]:
    raw = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    graph = build_graph(bonds)
    repaired: dict[int, Vec3] = {}
    component_sizes: list[int] = []
    visited: set[int] = set()

    for start in sorted(raw):
        if start in visited:
            continue
        repaired[start] = raw[start]
        visited.add(start)
        queue: deque[int] = deque([start])
        component = [start]
        while queue:
            atom_i = queue.popleft()
            base = repaired[atom_i]
            for atom_j in sorted(graph.get(atom_i, ())):
                if atom_j in visited or atom_j not in raw:
                    continue
                delta = []
                for axis in range(3):
                    value = raw[atom_j][axis] - raw[atom_i][axis]
                    if unwrap_axes[axis]:
                        value = mic_delta(value, box[axis])
                    delta.append(value)
                repaired[atom_j] = (base[0] + delta[0], base[1] + delta[1], base[2] + delta[2])
                visited.add(atom_j)
                component.append(atom_j)
                queue.append(atom_j)
        translate_component_into_box(repaired, component, box, wrap_axes)
        component_sizes.append(len(component))
    return repaired, component_sizes


def direct_bond_qc(coords: dict[int, Vec3], bonds: list[tuple[int, int]], warn_a: float) -> dict[str, object]:
    rows = []
    max_distance = 0.0
    max_bond = None
    for bond_id, (atom_i, atom_j) in enumerate(bonds, 1):
        if atom_i not in coords or atom_j not in coords:
            continue
        distance_a = dist(coords[atom_i], coords[atom_j]) * 10.0
        if distance_a > max_distance:
            max_distance = distance_a
            max_bond = (bond_id, atom_i, atom_j)
        if distance_a > warn_a:
            rows.append({"bond_id": bond_id, "atom_i": atom_i, "atom_j": atom_j, "distance_a": distance_a})
    return {
        "warn_a": warn_a,
        "long_direct_bond_count": len(rows),
        "max_direct_bond_a": max_distance,
        "max_direct_bond": max_bond,
        "long_direct_bonds": rows[:100],
    }


def parse_axes(text: str) -> tuple[bool, bool, bool]:
    axes = set(text)
    return ("x" in axes, "y" in axes, "z" in axes)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--unwrap-axes", default="xyz")
    parser.add_argument("--wrap-axes", default="")
    parser.add_argument("--warn-a", type=float, default=3.0)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    before_coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    repaired_coords, component_sizes = unwrap_components(
        atoms,
        bonds,
        box,
        unwrap_axes=parse_axes(args.unwrap_axes),
        wrap_axes=parse_axes(args.wrap_axes),
    )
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
        for atom in atoms
    ]
    before = direct_bond_qc(before_coords, bonds, args.warn_a)
    after = direct_bond_qc(repaired_coords, bonds, args.warn_a)
    write_gro(workdir / args.out, f"{title} bonded-component image repair", repaired_atoms, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "unwrap_axes": args.unwrap_axes,
        "wrap_axes": args.wrap_axes,
        "component_count": len(component_sizes),
        "largest_component_atoms": max(component_sizes) if component_sizes else 0,
        "before": before,
        "after": after,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"components={summary['component_count']} largest={summary['largest_component_atoms']} "
        f"before_long={before['long_direct_bond_count']} after_long={after['long_direct_bond_count']} "
        f"max_direct_after_A={after['max_direct_bond_a']:.3f} out={workdir / args.out}"
    )


if __name__ == "__main__":
    main()
