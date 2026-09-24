#!/usr/bin/env python3
"""Move an aromatic substituent anchor back outside its ring.

This targets a specific local defect: a ring-bearing sp3 anchor atom can end up
inside the aromatic ring polygon, so one adjacent backbone bond passes through
the ring.  The repair places the anchor on the outward radial side of the ring
ipso atom and moves only a shallow local neighborhood with decaying weights.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import deque
from dataclasses import replace
from pathlib import Path

from geometry_untangle import GroAtom, Piercing, Vec3, add, mean, norm, scale, sub, unwrap_group, write_gro
from experimental_push_piercing_bonds_outward import event_push_vector
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def read_guides(path: Path, max_events: int) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row][:max_events]


def parse_ring_atoms(raw: str) -> list[int]:
    return [int(item) for item in raw.split(",") if item.strip()]


def adjacency_from_bonds(bonds: list[tuple]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for bond in bonds:
        ai, aj = int(bond[0]), int(bond[1])
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)
    return graph


def find_anchor(atom_i: int, atom_j: int, ring_atoms: set[int], graph: dict[int, set[int]]) -> tuple[int, int] | None:
    for endpoint in (atom_i, atom_j):
        if endpoint in ring_atoms:
            continue
        ring_neighbors = sorted(graph.get(endpoint, set()) & ring_atoms)
        if ring_neighbors:
            return endpoint, ring_neighbors[0]
    return None


def local_weights(
    anchor_atom: int,
    excluded: set[int],
    graph: dict[int, set[int]],
    depth: int,
    decay: float,
) -> dict[int, float]:
    weights: dict[int, float] = {}
    queue: deque[tuple[int, int]] = deque([(anchor_atom, 0)])
    seen: set[int] = set(excluded)
    while queue:
        atom_id, level = queue.popleft()
        if atom_id in seen or level > depth:
            continue
        seen.add(atom_id)
        weights[atom_id] = max(weights.get(atom_id, 0.0), decay**level)
        for neighbor in graph.get(atom_id, set()):
            if neighbor not in seen:
                queue.append((neighbor, level + 1))
    return weights


def local_weights_from_bond(
    atom_i: int,
    atom_j: int,
    excluded: set[int],
    graph: dict[int, set[int]],
    depth: int,
    decay: float,
) -> dict[int, float]:
    """Move an unbound piercing segment with a smooth bonded neighborhood."""
    combined: dict[int, float] = {}
    for endpoint in (atom_i, atom_j):
        for atom_id, weight in local_weights(endpoint, excluded, graph, depth, decay).items():
            combined[atom_id] = max(combined.get(atom_id, 0.0), weight)
    return combined


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--guide-tsv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--max-events", type=int, default=20)
    parser.add_argument("--anchor-distance-a", type=float, default=1.51)
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--decay", type=float, default=0.5)
    parser.add_argument("--only-if-anchor-inside-a", type=float, default=1.2)
    parser.add_argument("--unbonded-fallback", action="store_true")
    parser.add_argument("--fallback-edge-clearance-a", type=float, default=2.0)
    parser.add_argument("--fallback-max-step-a", type=float, default=2.0)
    parser.add_argument("--fallback-depth", type=int, default=8)
    parser.add_argument("--fallback-decay", type=float, default=0.9)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    graph = adjacency_from_bonds(bonds)
    coords: dict[int, Vec3] = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}

    total_delta: dict[int, Vec3] = {}
    events: list[dict] = []
    for row in read_guides(workdir / args.guide_tsv, args.max_events):
        try:
            atom_i = int(row["atom_i"])
            atom_j = int(row["atom_j"])
            ring_atoms = parse_ring_atoms(row["ring_atoms"])
        except (KeyError, ValueError) as exc:
            events.append({"applied": False, "skipped": f"bad_row:{exc}", "row": row})
            continue
        anchor = find_anchor(atom_i, atom_j, set(ring_atoms), graph)
        event = {
            "bond_id": row.get("bond_id"),
            "atom_i": atom_i,
            "atom_j": atom_j,
            "ring_name": row.get("ring_name"),
            "applied": False,
        }
        if anchor is None:
            if not args.unbonded_fallback:
                event["skipped"] = "no_endpoint_bonded_to_ring_atom"
                events.append(event)
                continue
            try:
                piercing = Piercing(
                    bond_id=int(row.get("bond_id", 0)),
                    atom_i=atom_i,
                    atom_j=atom_j,
                    ring_name=str(row.get("ring_name", "")),
                    ring_atoms=ring_atoms,
                    point=(
                        float(row["intersect_x_nm"]),
                        float(row["intersect_y_nm"]),
                        float(row["intersect_z_nm"]),
                    ),
                    radial_distance_nm=float(row.get("radial_distance_A", 0.0)) / 10.0,
                    ring_radius_nm=float(row.get("ring_radius_A", 0.0)) / 10.0,
                    t=float(row.get("segment_t", 0.5)),
                )
            except (KeyError, TypeError, ValueError) as exc:
                event["skipped"] = f"bad_unbonded_guide:{exc}"
                events.append(event)
                continue
            delta, push_info = event_push_vector(
                piercing,
                coords,
                box,
                edge_clearance_nm=args.fallback_edge_clearance_a / 10.0,
                max_step_nm=args.fallback_max_step_a / 10.0,
            )
            if delta is None:
                event.update(push_info)
                events.append(event)
                continue
            weights = local_weights_from_bond(
                atom_i,
                atom_j,
                set(ring_atoms),
                graph,
                args.fallback_depth,
                args.fallback_decay,
            )
            if not weights:
                event["skipped"] = "no_unbonded_local_atoms"
                events.append(event)
                continue
            for atom_id, weight in weights.items():
                total_delta[atom_id] = add(
                    total_delta.get(atom_id, (0.0, 0.0, 0.0)),
                    scale(delta, weight),
                )
            event.update(
                {
                    "applied": True,
                    "repair_mode": "unbonded_piercing_segment",
                    "moved_atoms": len(weights),
                    "depth": args.fallback_depth,
                    "decay": args.fallback_decay,
                    **push_info,
                }
            )
            events.append(event)
            continue
        anchor_atom, ring_atom = anchor
        if anchor_atom not in coords or ring_atom not in coords or any(atom_id not in coords for atom_id in ring_atoms):
            event["skipped"] = "missing_coordinates"
            events.append(event)
            continue
        ring_points = unwrap_group([coords[atom_id] for atom_id in ring_atoms], box)
        center = mean(ring_points)
        ipso = coords[ring_atom]
        radial = sub(ipso, center)
        radial_len = norm(radial)
        anchor_center_dist_a = norm(sub(coords[anchor_atom], center)) * 10.0
        event.update(
            {
                "anchor_atom": anchor_atom,
                "ring_atom": ring_atom,
                "anchor_center_distance_a": anchor_center_dist_a,
            }
        )
        if radial_len < 1e-12:
            event["skipped"] = "zero_radial_vector"
            events.append(event)
            continue
        if anchor_center_dist_a > args.only_if_anchor_inside_a:
            event["skipped"] = "anchor_not_inside_threshold"
            events.append(event)
            continue
        target = add(ipso, scale(radial, (args.anchor_distance_a / 10.0) / radial_len))
        delta = sub(target, coords[anchor_atom])
        weights = local_weights(anchor_atom, set(ring_atoms), graph, args.depth, args.decay)
        if not weights:
            event["skipped"] = "no_local_atoms"
            events.append(event)
            continue
        for atom_id, weight in weights.items():
            total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), scale(delta, weight))
        event.update(
            {
                "applied": True,
                "target_anchor_distance_a": args.anchor_distance_a,
                "anchor_move_a": norm(delta) * 10.0,
                "moved_atoms": len(weights),
                "depth": args.depth,
                "decay": args.decay,
            }
        )
        events.append(event)

    moved_atoms: list[GroAtom] = []
    for atom in atoms:
        delta = total_delta.get(atom.atomid, (0.0, 0.0, 0.0))
        moved_atoms.append(
            replace(
                atom,
                x=wrap_nm(atom.x + delta[0], box[0]),
                y=wrap_nm(atom.y + delta[1], box[1]),
                z=wrap_nm(atom.z + delta[2], box[2]),
            )
        )
    write_gro(workdir / args.out, f"{title} ring anchor outside", moved_atoms, box)
    summary = {
        "source_gro": args.gro,
        "guide_tsv": args.guide_tsv,
        "out_gro": args.out,
        "event_count": len(events),
        "applied_count": sum(1 for event in events if event.get("applied")),
        "moved_atom_count": len(total_delta),
        "events": events,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"ring_anchor_outside applied={summary['applied_count']} "
        f"events={summary['event_count']} moved_atoms={summary['moved_atom_count']} out={workdir / args.out}"
    )


if __name__ == "__main__":
    main()
