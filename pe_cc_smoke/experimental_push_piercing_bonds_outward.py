#!/usr/bin/env python3
"""Push piercing bonds out of ring polygons with a nearest-edge clearance.

This is an experimental geometry preconditioner.  For each detected
bond-through-ring event it projects the ring to its plane, finds the nearest
ring edge to the bond-plane intersection, and translates the piercing bond
outward until the intersection is at least ``--edge-clearance-a`` from that
edge.  Atoms bonded to the piercing bond endpoints are moved with decaying
weights to reduce immediate bond stretching.
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import replace
from pathlib import Path

from geometry_untangle import (
    GroAtom,
    Piercing,
    Vec3,
    add,
    detect_piercings,
    dot,
    filter_bonds,
    get_rings,
    mean,
    mic_vector,
    newell_normal,
    norm,
    normalize,
    parse_optional_resnames,
    scale,
    shift_group_near,
    sub,
    unwrap_group,
    write_gro,
)
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def build_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for atom_i, atom_j in bonds:
        adjacency.setdefault(atom_i, set()).add(atom_j)
        adjacency.setdefault(atom_j, set()).add(atom_i)
    return adjacency


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return atom.resid, atom.resname


def nearest_edge(
    point: tuple[float, float],
    polygon: list[tuple[float, float]],
) -> tuple[float, tuple[float, float], int]:
    best_dist = float("inf")
    best_point = polygon[0]
    best_idx = 0
    px, py = point
    for idx, a in enumerate(polygon):
        b = polygon[(idx + 1) % len(polygon)]
        ex = b[0] - a[0]
        ey = b[1] - a[1]
        denom = ex * ex + ey * ey
        if denom < 1e-20:
            q = a
        else:
            t = max(0.0, min(1.0, ((px - a[0]) * ex + (py - a[1]) * ey) / denom))
            q = (a[0] + t * ex, a[1] + t * ey)
        dist = math.hypot(px - q[0], py - q[1])
        if dist < best_dist:
            best_dist = dist
            best_point = q
            best_idx = idx
    return best_dist, best_point, best_idx


def point_in_polygon(point: tuple[float, float], polygon: list[tuple[float, float]]) -> bool:
    x, y = point
    inside = False
    for i, a in enumerate(polygon):
        b = polygon[(i + 1) % len(polygon)]
        if (a[1] > y) != (b[1] > y):
            x_cross = (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1] + 1e-30) + a[0]
            if x < x_cross:
                inside = not inside
    return inside


def event_push_vector(
    piercing: Piercing,
    coords: dict[int, Vec3],
    box: Vec3,
    edge_clearance_nm: float,
    max_step_nm: float,
) -> tuple[Vec3 | None, dict]:
    ring_points = unwrap_group([coords[atom_id] for atom_id in piercing.ring_atoms], box)
    ring_points = shift_group_near(ring_points, piercing.point, box)
    center = mean(ring_points)
    normal = newell_normal(ring_points)
    if normal is None:
        return None, {"skipped": "no_ring_normal"}
    basis = None
    # Local import avoids exporting another helper from geometry_untangle.
    from geometry_untangle import plane_basis

    basis = plane_basis(normal, ring_points)
    if basis is None:
        return None, {"skipped": "no_ring_basis"}
    u, v = basis
    polygon = [(dot(sub(p, center), u), dot(sub(p, center), v)) for p in ring_points]
    point_2d = (dot(sub(piercing.point, center), u), dot(sub(piercing.point, center), v))
    edge_dist, edge_point, edge_idx = nearest_edge(point_2d, polygon)
    inside = point_in_polygon(point_2d, polygon)

    if inside:
        outward_2d = (edge_point[0] - point_2d[0], edge_point[1] - point_2d[1])
        needed = edge_dist + edge_clearance_nm
    else:
        outward_2d = (point_2d[0] - edge_point[0], point_2d[1] - edge_point[1])
        needed = max(0.0, edge_clearance_nm - edge_dist)
    length = math.hypot(outward_2d[0], outward_2d[1])
    if length < 1e-12:
        radial = (point_2d[0], point_2d[1])
        length = math.hypot(radial[0], radial[1])
        if length < 1e-12:
            return None, {"skipped": "ambiguous_outward_direction"}
        outward_2d = radial
    if needed <= 1e-12:
        return None, {
            "skipped": "already_clear",
            "inside": inside,
            "nearest_edge_distance_A": edge_dist * 10.0,
            "edge_clearance_A": edge_clearance_nm * 10.0,
        }
    unit_2d = (outward_2d[0] / length, outward_2d[1] / length)
    step = min(max_step_nm, needed)
    direction_3d = add(scale(u, unit_2d[0]), scale(v, unit_2d[1]))
    direction_3d = normalize(direction_3d)
    if direction_3d is None:
        return None, {"skipped": "zero_3d_direction"}
    return scale(direction_3d, step), {
        "inside": inside,
        "nearest_edge_index": edge_idx,
        "nearest_edge_distance_A": edge_dist * 10.0,
        "target_clearance_A": edge_clearance_nm * 10.0,
        "needed_A": needed * 10.0,
        "applied_step_A": step * 10.0,
    }


def local_displacement_weights(
    starts: list[int],
    adjacency: dict[int, set[int]],
    excluded: set[int],
    max_depth: int,
    decay: float,
) -> dict[int, float]:
    weights: dict[int, float] = {}
    frontier = [(atom_id, 0) for atom_id in starts if atom_id not in excluded]
    seen: set[int] = set()
    while frontier:
        atom_id, depth = frontier.pop(0)
        if atom_id in seen or atom_id in excluded or depth > max_depth:
            continue
        seen.add(atom_id)
        weights[atom_id] = max(weights.get(atom_id, 0.0), decay**depth)
        for neighbor in adjacency.get(atom_id, set()):
            frontier.append((neighbor, depth + 1))
    return weights


def apply_push_round(atoms: list[GroAtom], bonds: list[tuple[int, int]], piercings: list[Piercing], box: Vec3, args: argparse.Namespace) -> tuple[list[GroAtom], dict]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    atom_by_id = {atom.atomid: atom for atom in atoms}
    adjacency = build_adjacency(bonds)
    rigid_resnames = parse_optional_resnames(args.rigid_resnames)
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault(residue_key(atom), []).append(atom.atomid)

    total_delta: dict[int, Vec3] = {}
    events: list[dict] = []
    applied = 0
    for piercing in piercings[: args.max_events]:
        delta, info = event_push_vector(
            piercing,
            coords,
            box,
            edge_clearance_nm=args.edge_clearance_a / 10.0,
            max_step_nm=args.max_step_a / 10.0,
        )
        event = {
            "bond_id": piercing.bond_id,
            "atom_i": piercing.atom_i,
            "atom_j": piercing.atom_j,
            "ring_name": piercing.ring_name,
            "ring_atoms": piercing.ring_atoms,
            **info,
        }
        if delta is None:
            events.append(event)
            continue
        excluded = set(piercing.ring_atoms)
        atom_weights = local_displacement_weights(
            [piercing.atom_i, piercing.atom_j],
            adjacency,
            excluded,
            args.neighbor_depth,
            args.decay,
        )
        if args.rigid_resnames:
            residue_weights: dict[tuple[int, str], float] = {}
            for atom_id, weight in atom_weights.items():
                atom = atom_by_id.get(atom_id)
                if atom is None:
                    continue
                if atom.resname in rigid_resnames:
                    key = residue_key(atom)
                    residue_weights[key] = max(residue_weights.get(key, 0.0), weight)
                else:
                    total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), scale(delta, weight))
            for key, weight in residue_weights.items():
                for atom_id in residue_atoms.get(key, []):
                    if atom_id in excluded:
                        continue
                    total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), scale(delta, weight))
        else:
            for atom_id, weight in atom_weights.items():
                total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), scale(delta, weight))
        event["moved_weighted_atoms"] = len(atom_weights)
        events.append(event)
        applied += 1

    moved: list[GroAtom] = []
    max_move = 0.0
    for atom in atoms:
        delta = total_delta.get(atom.atomid, (0.0, 0.0, 0.0))
        max_move = max(max_move, norm(delta))
        moved.append(
            replace(
                atom,
                x=wrap_nm(atom.x + delta[0], box[0]),
                y=wrap_nm(atom.y + delta[1], box[1]),
                z=wrap_nm(atom.z + delta[2], box[2]),
            )
        )
    return moved, {
        "initial_piercing_count": len(piercings),
        "applied_events": applied,
        "moved_atoms": len(total_delta),
        "max_move_A": max_move * 10.0,
        "events": events,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--rings", default=None)
    parser.add_argument("--auto-rings", action="store_true")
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
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--max-events", type=int, default=8)
    parser.add_argument("--edge-clearance-a", type=float, default=1.0)
    parser.add_argument("--max-step-a", type=float, default=1.0)
    parser.add_argument("--neighbor-depth", type=int, default=3)
    parser.add_argument("--decay", type=float, default=0.55)
    parser.add_argument("--rigid-resnames", default="2C5,2CD,2CU")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    current = atoms
    rounds = []
    for round_id in range(1, args.rounds + 1):
        rings = get_rings(args, current, top_atoms, bonds)
        candidates = filter_bonds(
            current,
            top_atoms,
            bonds,
            box,
            scope=args.bond_scope,
            long_bond_nm=args.long_bond_a / 10.0,
            heavy_bonds_only=args.heavy_bonds_only,
        )
        piercings = detect_piercings(
            current,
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
        if not piercings:
            rounds.append({"round": round_id, "initial_piercing_count": 0, "applied_events": 0})
            break
        current, summary = apply_push_round(current, bonds, piercings, box, args)
        summary["round"] = round_id
        rounds.append(summary)
        if summary["applied_events"] == 0:
            break

    write_gro(workdir / args.out, f"{title} piercing-bond outward push", current, box)
    (workdir / args.summary).write_text(
        json.dumps(
            {
                "source_gro": args.gro,
                "out_gro": args.out,
                "edge_clearance_a": args.edge_clearance_a,
                "max_step_a": args.max_step_a,
                "neighbor_depth": args.neighbor_depth,
                "decay": args.decay,
                "rounds": rounds,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        f"push_piercing_bonds_complete out={workdir / args.out} "
        f"rounds={len(rounds)} applied={sum(int(r.get('applied_events', 0)) for r in rounds)}"
    )


if __name__ == "__main__":
    main()
