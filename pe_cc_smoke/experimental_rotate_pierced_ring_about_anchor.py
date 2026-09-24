#!/usr/bin/env python3
"""Rotate a pierced aromatic ring about its substituent anchor bond.

This is a conservative repair for cases where a backbone bond connected to a
ring-bearing atom passes through that same pendant ring.  Translating the whole
ring residue can stretch the backbone; rotating the ring-side component about
the anchor-ring bond preserves the anchor bond and the ring geometry.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import deque
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

from geometry_untangle import (
    GroAtom,
    Vec3,
    add,
    detect_piercings,
    filter_bonds,
    get_rings,
    mic_vector,
    norm,
    scale,
    sub,
    write_gro,
)
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def read_guides(path: Path, max_events: int) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row]
    return rows[:max_events]


def parse_ring_atoms(raw: str) -> list[int]:
    return [int(item) for item in raw.split(",") if item.strip()]


def adjacency_from_bonds(bonds: list[tuple]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for bond in bonds:
        ai, aj = int(bond[0]), int(bond[1])
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)
    return graph


def nearest_image(point: Vec3, reference: Vec3, box: Vec3) -> Vec3:
    return add(reference, mic_vector(reference, point, box))


def unit(v: Vec3) -> Vec3 | None:
    length = norm(v)
    if length < 1e-12:
        return None
    return scale(v, 1.0 / length)


def rotate_about_axis(point: Vec3, origin: Vec3, axis_unit: Vec3, angle_rad: float) -> Vec3:
    rel = sub(point, origin)
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    ux, uy, uz = axis_unit
    x, y, z = rel
    cross = (uy * z - uz * y, uz * x - ux * z, ux * y - uy * x)
    along = scale(axis_unit, (ux * x + uy * y + uz * z) * (1.0 - c))
    rotated = add(add(scale(rel, c), scale(cross, s)), along)
    return add(origin, rotated)


def find_anchor(
    atom_i: int,
    atom_j: int,
    ring_atoms: set[int],
    graph: dict[int, set[int]],
) -> tuple[int, int] | None:
    """Return outside anchor atom and the ring atom bonded to it."""
    for endpoint in (atom_i, atom_j):
        if endpoint in ring_atoms:
            continue
        ring_neighbors = sorted(graph.get(endpoint, set()) & ring_atoms)
        if ring_neighbors:
            return endpoint, ring_neighbors[0]
    return None


def component_from_ring_side(
    anchor_atom: int,
    ring_atom: int,
    graph: dict[int, set[int]],
    max_component_atoms: int,
) -> set[int]:
    visited = {ring_atom}
    queue: deque[int] = deque([ring_atom])
    while queue:
        atom_id = queue.popleft()
        for neighbor in graph.get(atom_id, set()):
            if neighbor == anchor_atom or neighbor in visited:
                continue
            visited.add(neighbor)
            if len(visited) > max_component_atoms:
                return set()
            queue.append(neighbor)
    return visited


def detect_count(atoms: list[GroAtom], bonds: list[tuple], box: Vec3, args: argparse.Namespace) -> int:
    ring_args = SimpleNamespace(
        rings=None,
        auto_rings=True,
        auto_ring_sizes=args.auto_ring_sizes,
        auto_ring_resnames=args.auto_ring_resnames,
        plane_tol_a=args.plane_tol_a,
        edge_tol_a=args.edge_tol_a,
        center_filter_a=args.center_filter_a,
        bond_scope=args.bond_scope,
        long_bond_a=args.long_bond_a,
        heavy_bonds_only=args.heavy_bonds_only,
    )
    top_atoms, _ = parse_topology(Path(args.workdir) / args.top)
    rings = get_rings(ring_args, atoms, top_atoms, bonds)
    candidates = filter_bonds(
        atoms,
        top_atoms,
        bonds,
        box,
        scope=args.bond_scope,
        long_bond_nm=args.long_bond_a / 10.0,
        heavy_bonds_only=args.heavy_bonds_only,
    )
    piercings = detect_piercings(
        atoms,
        candidates,
        rings,
        box,
        plane_tol_nm=args.plane_tol_a / 10.0,
        edge_tol_nm=args.edge_tol_a / 10.0,
        center_filter_nm=args.center_filter_a / 10.0,
        min_segment_t=args.min_segment_t,
        max_segment_t=args.max_segment_t,
        jobs=args.jobs,
    )
    return len(piercings)


def apply_rotation(
    atoms: list[GroAtom],
    coords: dict[int, Vec3],
    box: Vec3,
    moved: set[int],
    anchor_atom: int,
    ring_atom: int,
    angle_deg: float,
) -> tuple[list[GroAtom], float]:
    anchor = coords[anchor_atom]
    ring = nearest_image(coords[ring_atom], anchor, box)
    axis = unit(sub(ring, anchor))
    if axis is None:
        return atoms, 0.0
    angle_rad = math.radians(angle_deg)
    moved_atoms: list[GroAtom] = []
    max_move = 0.0
    for atom in atoms:
        if atom.atomid not in moved:
            moved_atoms.append(atom)
            continue
        old = nearest_image(coords[atom.atomid], anchor, box)
        new = rotate_about_axis(old, anchor, axis, angle_rad)
        delta = sub(new, old)
        max_move = max(max_move, norm(delta) * 10.0)
        moved_atoms.append(
            replace(
                atom,
                x=wrap_nm(new[0], box[0]),
                y=wrap_nm(new[1], box[1]),
                z=wrap_nm(new[2], box[2]),
            )
        )
    return moved_atoms, max_move


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--guide-tsv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--angles-deg", default="-90,-60,-45,-30,-15,15,30,45,60,90")
    parser.add_argument("--max-events", type=int, default=20)
    parser.add_argument("--max-component-atoms", type=int, default=80)
    parser.add_argument("--auto-ring-sizes", default="5,6")
    parser.add_argument("--auto-ring-resnames", default=None)
    parser.add_argument("--plane-tol-a", type=float, default=0.05)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--center-filter-a", type=float, default=20.0)
    parser.add_argument("--bond-scope", choices=("all", "cross-residue", "long", "cross-residue-or-long"), default="all")
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--heavy-bonds-only", action="store_true")
    parser.add_argument("--min-segment-t", type=float, default=0.15)
    parser.add_argument("--max-segment-t", type=float, default=0.85)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    graph = adjacency_from_bonds(bonds)
    angles = [float(item) for item in args.angles_deg.split(",") if item.strip()]

    current = atoms
    events: list[dict] = []
    for row in read_guides(workdir / args.guide_tsv, args.max_events):
        try:
            atom_i = int(row["atom_i"])
            atom_j = int(row["atom_j"])
            ring_atoms = set(parse_ring_atoms(row["ring_atoms"]))
        except (KeyError, ValueError) as exc:
            events.append({"applied": False, "skipped": f"bad_row:{exc}", "row": row})
            continue
        anchor = find_anchor(atom_i, atom_j, ring_atoms, graph)
        event = {
            "bond_id": row.get("bond_id"),
            "atom_i": atom_i,
            "atom_j": atom_j,
            "ring_name": row.get("ring_name"),
            "applied": False,
        }
        if anchor is None:
            event["skipped"] = "no_endpoint_bonded_to_ring_atom"
            events.append(event)
            continue
        anchor_atom, ring_atom = anchor
        moved = component_from_ring_side(anchor_atom, ring_atom, graph, args.max_component_atoms)
        if not moved:
            event["skipped"] = "component_too_large_or_empty"
            event["anchor_atom"] = anchor_atom
            event["ring_atom"] = ring_atom
            events.append(event)
            continue
        coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in current}
        baseline = detect_count(current, bonds, box, args)
        best_atoms = current
        best = {"piercing_count": baseline, "angle_deg": 0.0, "max_move_a": 0.0}
        for angle in angles:
            candidate, max_move = apply_rotation(current, coords, box, moved, anchor_atom, ring_atom, angle)
            count = detect_count(candidate, bonds, box, args)
            score = (count, max_move)
            if score < (int(best["piercing_count"]), float(best["max_move_a"])):
                best_atoms = candidate
                best = {"piercing_count": count, "angle_deg": angle, "max_move_a": max_move}
            if count == 0:
                break
        if int(best["piercing_count"]) < baseline:
            current = best_atoms
            event.update(
                {
                    "applied": True,
                    "anchor_atom": anchor_atom,
                    "ring_atom": ring_atom,
                    "moved_atoms": len(moved),
                    "baseline_piercing_count": baseline,
                    **best,
                }
            )
        else:
            event.update(
                {
                    "skipped": "no_improving_rotation",
                    "anchor_atom": anchor_atom,
                    "ring_atom": ring_atom,
                    "moved_atoms": len(moved),
                    "baseline_piercing_count": baseline,
                    "best_candidate": best,
                }
            )
        events.append(event)

    write_gro(workdir / args.out, f"{title} ring anchor rotation", current, box)
    summary = {
        "source_gro": args.gro,
        "guide_tsv": args.guide_tsv,
        "out_gro": args.out,
        "angles_deg": angles,
        "event_count": len(events),
        "applied_count": sum(1 for event in events if event.get("applied")),
        "events": events,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"ring_anchor_rotation applied={summary['applied_count']} "
        f"events={summary['event_count']} out={workdir / args.out}"
    )


if __name__ == "__main__":
    main()
