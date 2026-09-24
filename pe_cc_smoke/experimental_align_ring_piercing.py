#!/usr/bin/env python3
"""Experimental rigid ring-residue rotation for bond-through-ring defects.

This is a probe tool, not part of the accepted production workflow.  It tries
one conservative geometric idea: rotate the residue containing a pierced ring
so the ring normal becomes more perpendicular to the piercing bond direction.
That makes the ring plane closer to parallel to the offending bond.
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import replace
from pathlib import Path

from geometry_untangle import (
    GroAtom,
    Vec3,
    add,
    cross,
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
from lammps_soft_relax import TopAtom, parse_gro, parse_topology, wrap_nm


def rotate_vec(v: Vec3, axis: Vec3, angle: float) -> Vec3:
    c = math.cos(angle)
    s = math.sin(angle)
    return add(add(scale(v, c), scale(cross(axis, v), s)), scale(axis, dot(axis, v) * (1.0 - c)))


def angle_between(a: Vec3, b: Vec3) -> float:
    na = normalize(a)
    nb = normalize(b)
    if na is None or nb is None:
        return 0.0
    value = max(-1.0, min(1.0, dot(na, nb)))
    return math.acos(value)


def residue_key_by_atom(atoms: list[GroAtom]) -> dict[int, tuple[int, str]]:
    return {atom.atomid: (atom.resid, atom.resname) for atom in atoms}


def residue_atoms_by_key(atoms: list[GroAtom]) -> dict[tuple[int, str], list[int]]:
    grouped: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        grouped.setdefault((atom.resid, atom.resname), []).append(atom.atomid)
    return grouped


def build_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for atom_i, atom_j in bonds:
        adjacency.setdefault(atom_i, set()).add(atom_j)
        adjacency.setdefault(atom_j, set()).add(atom_i)
    return adjacency


def select_residue_neighborhood(
    start_keys: set[tuple[int, str]],
    atom_to_residue: dict[int, tuple[int, str]],
    residue_to_atoms: dict[tuple[int, str], list[int]],
    adjacency: dict[int, set[int]],
    depth: int,
    rigid_resnames: set[str],
) -> set[int]:
    selected_keys = set(start_keys)
    frontier = set(start_keys)
    for _ in range(depth):
        next_frontier: set[tuple[int, str]] = set()
        for residue_key in frontier:
            for atom_id in residue_to_atoms.get(residue_key, []):
                for neighbor in adjacency.get(atom_id, set()):
                    neighbor_key = atom_to_residue.get(neighbor)
                    if neighbor_key is None or neighbor_key in selected_keys:
                        continue
                    if rigid_resnames and neighbor_key[1] not in rigid_resnames:
                        continue
                    next_frontier.add(neighbor_key)
        selected_keys.update(next_frontier)
        frontier = next_frontier
    selected: set[int] = set()
    for residue_key in selected_keys:
        selected.update(residue_to_atoms.get(residue_key, []))
    return selected


def target_normal_perpendicular_to_bond(normal: Vec3, bond_dir: Vec3) -> Vec3 | None:
    projection = scale(bond_dir, dot(normal, bond_dir))
    target = sub(normal, projection)
    out = normalize(target)
    if out is not None:
        return out
    fallback_axis = cross(bond_dir, (1.0, 0.0, 0.0))
    if normalize(fallback_axis) is None:
        fallback_axis = cross(bond_dir, (0.0, 1.0, 0.0))
    return normalize(fallback_axis)


def apply_alignment_round(
    atoms: list[GroAtom],
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    box: Vec3,
    args: argparse.Namespace,
) -> tuple[list[GroAtom], dict]:
    rings = get_rings(args, atoms, top_atoms, bonds)
    candidate_bonds = filter_bonds(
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
        candidate_bonds,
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
        return atoms, {"initial_piercing_count": 0, "rotated_events": 0, "max_rotation_deg": 0.0}

    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    atom_by_id = {atom.atomid: atom for atom in atoms}
    atom_to_residue = residue_key_by_atom(atoms)
    residue_to_atoms = residue_atoms_by_key(atoms)
    adjacency = build_adjacency(bonds)
    rigid_resnames = parse_optional_resnames(args.rigid_resnames)
    selected_rotations: dict[int, tuple[Vec3, Vec3, float]] = {}
    events = 0
    max_rotation = 0.0

    for piercing in piercings[: args.max_events]:
        raw_ring = [coords[atom_id] for atom_id in piercing.ring_atoms]
        ring_points = shift_group_near(unwrap_group(raw_ring, box), piercing.point, box)
        center = mean(ring_points)
        normal = newell_normal(ring_points)
        if normal is None:
            continue
        atom_i = coords[piercing.atom_i]
        atom_j = add(atom_i, mic_vector(atom_i, coords[piercing.atom_j], box))
        bond_dir = normalize(sub(atom_j, atom_i))
        if bond_dir is None:
            continue
        target = target_normal_perpendicular_to_bond(normal, bond_dir)
        if target is None:
            continue
        axis = normalize(cross(normal, target))
        if axis is None:
            continue
        full_angle = angle_between(normal, target)
        angle = min(math.radians(args.max_rotation_deg), full_angle * args.rotation_fraction)
        if angle < math.radians(0.1):
            continue
        start_keys = {
            atom_to_residue[atom_id]
            for atom_id in piercing.ring_atoms
            if atom_id in atom_to_residue
        }
        selected = select_residue_neighborhood(
            start_keys,
            atom_to_residue,
            residue_to_atoms,
            adjacency,
            args.neighbor_depth,
            rigid_resnames,
        )
        for atom_id in selected:
            selected_rotations[atom_id] = (center, axis, angle)
        events += 1
        max_rotation = max(max_rotation, abs(angle))

    moved: list[GroAtom] = []
    for atom in atoms:
        rotation = selected_rotations.get(atom.atomid)
        if rotation is None:
            moved.append(atom)
            continue
        center, axis, angle = rotation
        coord = (atom.x, atom.y, atom.z)
        shifted = add(center, mic_vector(center, coord, box))
        rotated = add(center, rotate_vec(sub(shifted, center), axis, angle))
        moved.append(
            replace(
                atom,
                x=wrap_nm(rotated[0], box[0]),
                y=wrap_nm(rotated[1], box[1]),
                z=wrap_nm(rotated[2], box[2]),
            )
        )
    return moved, {
        "initial_piercing_count": len(piercings),
        "rotated_events": events,
        "moved_atoms": len(selected_rotations),
        "max_rotation_deg": math.degrees(max_rotation),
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
    parser.add_argument("--edge-tol-a", type=float, default=0.15)
    parser.add_argument("--center-filter-a", type=float, default=20.0)
    parser.add_argument("--bond-scope", choices=("all", "cross-residue", "long", "cross-residue-or-long"), default="all")
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--heavy-bonds-only", action="store_true")
    parser.add_argument("--min-segment-t", type=float, default=0.15)
    parser.add_argument("--max-segment-t", type=float, default=0.85)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--max-events", type=int, default=4)
    parser.add_argument("--neighbor-depth", type=int, default=0)
    parser.add_argument("--rigid-resnames", default="2C5,2CD,2CU,CL")
    parser.add_argument("--max-rotation-deg", type=float, default=12.0)
    parser.add_argument("--rotation-fraction", type=float, default=0.5)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    rounds = []
    current = atoms
    for round_id in range(args.rounds):
        current, summary = apply_alignment_round(current, top_atoms, bonds, box, args)
        summary["round"] = round_id
        rounds.append(summary)
        if summary["initial_piercing_count"] == 0 or summary["rotated_events"] == 0:
            break
    write_gro(workdir / args.out, f"{title} ring-plane alignment experiment", current, box)
    (workdir / args.summary).write_text(
        json.dumps(
            {
                "source_gro": args.gro,
                "out_gro": args.out,
                "rounds": rounds,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"ring_align_experiment_complete out={workdir / args.out} rounds={len(rounds)}")


if __name__ == "__main__":
    main()
