#!/usr/bin/env python3
"""Rotate the distal side of a piercing bond away from a ring.

Unlike ``experimental_push_piercing_bonds_outward.py``, this script keeps the
ring-side anchor atom fixed and moves only the topology component on the distal
side of the piercing bond.  The distal endpoint is placed along a direction
from the anchor toward a point outside the nearest ring edge, while preserving
the current anchor-distal bond length.  This avoids stretching the bond that
anchors the side chain to the aromatic ring.
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import replace
from pathlib import Path

from experimental_push_piercing_bonds_outward import build_adjacency, nearest_edge, point_in_polygon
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


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return atom.resid, atom.resname


def ring_residue_keys(piercing: Piercing, atom_by_id: dict[int, GroAtom]) -> set[tuple[int, str]]:
    return {residue_key(atom_by_id[a]) for a in piercing.ring_atoms if a in atom_by_id}


def choose_anchor(
    piercing: Piercing,
    adjacency: dict[int, set[int]],
    atom_by_id: dict[int, GroAtom],
) -> tuple[int, int, str]:
    ring_atoms = set(piercing.ring_atoms)
    ring_keys = ring_residue_keys(piercing, atom_by_id)
    ai = piercing.atom_i
    aj = piercing.atom_j
    ai_ring_bond = bool(adjacency.get(ai, set()) & ring_atoms)
    aj_ring_bond = bool(adjacency.get(aj, set()) & ring_atoms)
    if ai_ring_bond and not aj_ring_bond:
        return ai, aj, "atom_i_bonded_to_ring"
    if aj_ring_bond and not ai_ring_bond:
        return aj, ai, "atom_j_bonded_to_ring"
    ai_ring_res = residue_key(atom_by_id[ai]) in ring_keys
    aj_ring_res = residue_key(atom_by_id[aj]) in ring_keys
    if ai_ring_res and not aj_ring_res:
        return ai, aj, "atom_i_in_ring_residue"
    if aj_ring_res and not ai_ring_res:
        return aj, ai, "atom_j_in_ring_residue"
    return ai, aj, "fallback_atom_i_anchor"


def distal_component(
    distal: int,
    anchor: int,
    adjacency: dict[int, set[int]],
    excluded: set[int],
    atom_by_id: dict[int, GroAtom],
    rigid_resnames: set[str],
    max_depth: int,
) -> set[int]:
    component: set[int] = set()
    queue = [(distal, 0)]
    while queue:
        atom_id, depth = queue.pop(0)
        if atom_id in component or atom_id == anchor or atom_id in excluded or depth > max_depth:
            continue
        component.add(atom_id)
        for neighbor in adjacency.get(atom_id, set()):
            if neighbor != anchor:
                queue.append((neighbor, depth + 1))

    # If the distal endpoint belongs to a rigid crosslinker residue, move that
    # whole residue except ring atoms; this keeps local residue geometry intact.
    atom = atom_by_id.get(distal)
    if atom is not None and atom.resname in rigid_resnames:
        key = residue_key(atom)
        for candidate in atom_by_id.values():
            if residue_key(candidate) == key and candidate.atomid not in excluded and candidate.atomid != anchor:
                component.add(candidate.atomid)
    return component


def target_direction(
    piercing: Piercing,
    coords: dict[int, Vec3],
    box: Vec3,
    anchor: Vec3,
    edge_clearance_nm: float,
) -> tuple[Vec3 | None, dict]:
    ring_points = unwrap_group([coords[atom_id] for atom_id in piercing.ring_atoms], box)
    ring_points = shift_group_near(ring_points, piercing.point, box)
    center = mean(ring_points)
    normal = newell_normal(ring_points)
    if normal is None:
        return None, {"skipped": "no_ring_normal"}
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
        return None, {"skipped": "ambiguous_outward_direction"}
    unit_2d = (outward_2d[0] / length, outward_2d[1] / length)
    outward = normalize(add(scale(u, unit_2d[0]), scale(v, unit_2d[1])))
    if outward is None:
        return None, {"skipped": "zero_outward"}
    target = add(piercing.point, scale(outward, needed))
    direction = normalize(sub(target, anchor))
    return direction, {
        "inside": inside,
        "nearest_edge_index": edge_idx,
        "nearest_edge_distance_A": edge_dist * 10.0,
        "target_clearance_A": edge_clearance_nm * 10.0,
        "needed_A": needed * 10.0,
    }


def apply_rotate_round(
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    piercings: list[Piercing],
    box: Vec3,
    args: argparse.Namespace,
) -> tuple[list[GroAtom], dict]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    atom_by_id = {atom.atomid: atom for atom in atoms}
    adjacency = build_adjacency(bonds)
    rigid_resnames = parse_optional_resnames(args.rigid_resnames)
    total_delta: dict[int, Vec3] = {}
    events: list[dict] = []
    applied = 0

    for piercing in piercings[: args.max_events]:
        anchor_id, distal_id, anchor_reason = choose_anchor(piercing, adjacency, atom_by_id)
        excluded = set(piercing.ring_atoms)
        component = distal_component(
            distal_id,
            anchor_id,
            adjacency,
            excluded,
            atom_by_id,
            rigid_resnames,
            args.component_depth,
        )
        if not component:
            events.append({"bond_id": piercing.bond_id, "skipped": "empty_component"})
            continue
        anchor_coord = coords[anchor_id]
        distal_coord = add(anchor_coord, mic_vector(anchor_coord, coords[distal_id], box))
        bond_vec = sub(distal_coord, anchor_coord)
        bond_len = norm(bond_vec)
        direction, info = target_direction(
            piercing,
            coords,
            box,
            anchor_coord,
            edge_clearance_nm=args.edge_clearance_a / 10.0,
        )
        event = {
            "bond_id": piercing.bond_id,
            "atom_i": piercing.atom_i,
            "atom_j": piercing.atom_j,
            "anchor": anchor_id,
            "distal": distal_id,
            "anchor_reason": anchor_reason,
            "component_atoms": len(component),
            "ring_name": piercing.ring_name,
            "ring_atoms": piercing.ring_atoms,
            **info,
        }
        if direction is None or bond_len < 1e-8:
            events.append(event)
            continue
        new_distal = add(anchor_coord, scale(direction, bond_len))
        delta = sub(new_distal, distal_coord)
        max_step_nm = args.max_step_a / 10.0
        delta_len = norm(delta)
        if delta_len > max_step_nm:
            delta = scale(delta, max_step_nm / delta_len)
            event["step_limited"] = True
        event["applied_step_A"] = norm(delta) * 10.0
        for atom_id in component:
            total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), delta)
        events.append(event)
        applied += 1

    moved = []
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
    parser.add_argument("--auto-rings", action="store_true")
    parser.add_argument("--auto-ring-sizes", default="5,6")
    parser.add_argument("--auto-ring-resnames", default=None)
    parser.add_argument("--rings", default=None)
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
    parser.add_argument("--max-step-a", type=float, default=2.0)
    parser.add_argument("--component-depth", type=int, default=2)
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
        current, summary = apply_rotate_round(current, bonds, piercings, box, args)
        summary["round"] = round_id
        rounds.append(summary)
        if summary["applied_events"] == 0:
            break

    write_gro(workdir / args.out, f"{title} piercing-sidechain rotate", current, box)
    (workdir / args.summary).write_text(
        json.dumps(
            {
                "source_gro": args.gro,
                "out_gro": args.out,
                "edge_clearance_a": args.edge_clearance_a,
                "max_step_a": args.max_step_a,
                "rounds": rounds,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        f"rotate_piercing_sidechains_complete out={workdir / args.out} "
        f"rounds={len(rounds)} applied={sum(int(r.get('applied_events', 0)) for r in rounds)}"
    )


if __name__ == "__main__":
    main()
