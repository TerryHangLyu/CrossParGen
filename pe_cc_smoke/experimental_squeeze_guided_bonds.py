#!/usr/bin/env python3
"""Pre-squeeze bonds that failed in a later final-EM QC report.

This is a targeted post-soft/pre-final repair.  It does not scan the whole
system for direct PBC distances.  Instead, it reads a final bond-QC CSV, selects
only failed bonds, and gently moves the guided endpoints in an earlier clean
structure toward their force-field equilibrium distance.  Leaf hydrogens bonded
to an endpoint move with that endpoint.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import replace
from pathlib import Path

from geometry_untangle import Vec3, add, norm, scale, sub, write_gro
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len > 0.0 else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(b[0] - a[0], box[0]),
        mic_delta(b[1] - a[1], box[1]),
        mic_delta(b[2] - a[2], box[2]),
    )


def unit(v: Vec3) -> Vec3 | None:
    length = norm(v)
    if length < 1e-12:
        return None
    return scale(v, 1.0 / length)


def atom_name(atom) -> str:
    return getattr(atom, "atom", getattr(atom, "atomname", ""))


def guided_bonds(path: Path, min_abs_delta_a: float, max_bonds: int) -> list[dict]:
    rows: list[dict] = []
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            try:
                abs_delta = abs(float(row.get("delta_a") or row.get("abs_delta_a") or 0.0))
                atom_i = int(row["atom_i"])
                atom_j = int(row["atom_j"])
                b0_a = float(row["b0_a"])
            except (KeyError, ValueError):
                continue
            if abs_delta >= min_abs_delta_a:
                rows.append({"atom_i": atom_i, "atom_j": atom_j, "b0_a": b0_a, "abs_delta_a": abs_delta, "row": row})
    rows.sort(key=lambda item: item["abs_delta_a"], reverse=True)
    return rows[:max_bonds]


def endpoint_group(endpoint: int, adjacency: dict[int, set[int]], top_atoms: dict[int, object]) -> set[int]:
    group = {endpoint}
    for neighbor in adjacency.get(endpoint, set()):
        atom = top_atoms.get(neighbor)
        if atom is not None and atom_name(atom).upper().startswith("H") and len(adjacency.get(neighbor, set())) == 1:
            group.add(neighbor)
    return group


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--guide-csv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--min-guide-delta-a", type=float, default=0.25)
    parser.add_argument("--target-extra-a", type=float, default=0.03)
    parser.add_argument("--max-step-a", type=float, default=0.20)
    parser.add_argument("--cycles", type=int, default=4)
    parser.add_argument("--max-bonds", type=int, default=20)
    parser.add_argument(
        "--repair-short-bonds",
        action="store_true",
        help="Also lengthen guided bonds that are shorter than their equilibrium distance.",
    )
    parser.add_argument(
        "--shared-center-only",
        action="store_true",
        help="If guided bonds share an atom, move only shared atoms and their leaf hydrogens toward guided-neighbor centroids.",
    )
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atom_list, bonds = parse_topology(workdir / args.top)
    top_atoms = {atom.atomid: atom for atom in top_atom_list}
    guides = guided_bonds(workdir / args.guide_csv, args.min_guide_delta_a, args.max_bonds)
    atom_by_id = {atom.atomid: atom for atom in atoms}
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    adjacency: dict[int, set[int]] = {}
    for ai, aj in [(ai, aj) for ai, aj, *_rest in bonds]:
        adjacency.setdefault(ai, set()).add(aj)
        adjacency.setdefault(aj, set()).add(ai)

    events: list[dict] = []
    if args.shared_center_only:
        neighbors_by_center: dict[int, set[int]] = {}
        for guide in guides:
            ai = guide["atom_i"]
            aj = guide["atom_j"]
            neighbors_by_center.setdefault(ai, set()).add(aj)
            neighbors_by_center.setdefault(aj, set()).add(ai)
        shared = {atom_id: neigh for atom_id, neigh in neighbors_by_center.items() if len(neigh) >= 2}
        for cycle in range(1, args.cycles + 1):
            applied = 0
            for center_atom, neigh_atoms in shared.items():
                if center_atom not in coords or any(atom_id not in coords for atom_id in neigh_atoms):
                    continue
                center = coords[center_atom]
                near_neighbors = []
                for atom_id in sorted(neigh_atoms):
                    vec = mic_vector(center, coords[atom_id], box)
                    near_neighbors.append(add(center, vec))
                centroid = (
                    sum(p[0] for p in near_neighbors) / len(near_neighbors),
                    sum(p[1] for p in near_neighbors) / len(near_neighbors),
                    sum(p[2] for p in near_neighbors) / len(near_neighbors),
                )
                shift = sub(centroid, center)
                shift_len = norm(shift)
                event = {
                    "cycle": cycle,
                    "center_atom": center_atom,
                    "neighbor_atoms": sorted(neigh_atoms),
                    "proposed_shift_a": shift_len * 10.0,
                    "applied": False,
                    "mode": "shared_center_only",
                }
                if shift_len < 1e-12:
                    events.append(event)
                    continue
                max_step_nm = args.max_step_a / 10.0
                if shift_len > max_step_nm:
                    shift = scale(shift, max_step_nm / shift_len)
                    shift_len = max_step_nm
                for atom_id in endpoint_group(center_atom, adjacency, top_atoms):
                    coords[atom_id] = add(coords[atom_id], shift)
                event["applied"] = True
                event["step_a"] = shift_len * 10.0
                events.append(event)
                applied += 1
            if applied == 0:
                break
    else:
        for cycle in range(1, args.cycles + 1):
            applied = 0
            for guide in guides:
                ai = guide["atom_i"]
                aj = guide["atom_j"]
                if ai not in coords or aj not in coords:
                    continue
                vec = mic_vector(coords[ai], coords[aj], box)
                distance = norm(vec)
                target = (guide["b0_a"] + args.target_extra_a) / 10.0
                signed_error = distance - target
                event = {
                    "cycle": cycle,
                    "atom_i": ai,
                    "atom_j": aj,
                    "distance_a": distance * 10.0,
                    "target_a": target * 10.0,
                    "guide_abs_delta_a": guide["abs_delta_a"],
                    "applied": False,
                }
                if signed_error <= 0.0 and not args.repair_short_bonds:
                    events.append(event)
                    continue
                if abs(signed_error) < 1e-12:
                    events.append(event)
                    continue
                direction = unit(vec)
                if direction is None:
                    event["skipped"] = "zero_distance"
                    events.append(event)
                    continue
                max_step_nm = args.max_step_a / 10.0
                i_is_terminal = len(adjacency.get(ai, set())) == 1
                j_is_terminal = len(adjacency.get(aj, set())) == 1
                if i_is_terminal != j_is_terminal:
                    # A terminal atom can be placed without translating the
                    # heavy-atom endpoint or its other attached hydrogens.
                    step = min(abs(signed_error), max_step_nm)
                    signed_step = math.copysign(step, signed_error)
                    if i_is_terminal:
                        group_i = {ai}
                        group_j = set()
                        shift_i = scale(direction, signed_step)
                        shift_j = (0.0, 0.0, 0.0)
                    else:
                        group_i = set()
                        group_j = {aj}
                        shift_i = (0.0, 0.0, 0.0)
                        shift_j = scale(direction, -signed_step)
                    event["mode"] = "terminal_atom_only"
                else:
                    step = min(abs(signed_error) * 0.5, max_step_nm)
                    signed_step = math.copysign(step, signed_error)
                    group_i = endpoint_group(ai, adjacency, top_atoms) - {aj}
                    group_j = endpoint_group(aj, adjacency, top_atoms) - {ai}
                    shift_i = scale(direction, signed_step)
                    shift_j = scale(direction, -signed_step)
                    event["mode"] = "symmetric_endpoints"
                for atom_id in group_i:
                    coords[atom_id] = add(coords[atom_id], shift_i)
                for atom_id in group_j:
                    coords[atom_id] = add(coords[atom_id], shift_j)
                event["applied"] = True
                event["step_a"] = step * 10.0
                event["group_i_atoms"] = len(group_i)
                event["group_j_atoms"] = len(group_j)
                events.append(event)
                applied += 1
            if applied == 0:
                break

    moved_atoms = []
    for atom in atoms:
        x, y, z = coords[atom.atomid]
        moved_atoms.append(
            replace(
                atom,
                x=wrap_nm(x, box[0]),
                y=wrap_nm(y, box[1]),
                z=wrap_nm(z, box[2]),
            )
        )
    write_gro(workdir / args.out, f"{title} guided bond squeeze", moved_atoms, box)
    summary = {
        "source_gro": args.gro,
        "guide_csv": args.guide_csv,
        "out_gro": args.out,
        "guide_count": len(guides),
        "applied_count": sum(1 for event in events if event.get("applied")),
        "cycles": args.cycles,
        "shared_center_only": args.shared_center_only,
        "repair_short_bonds": args.repair_short_bonds,
        "target_extra_a": args.target_extra_a,
        "max_step_a": args.max_step_a,
        "events": events,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"guided_bond_squeeze guides={summary['guide_count']} applied={summary['applied_count']} "
        f"out={workdir / args.out}"
    )


if __name__ == "__main__":
    main()
