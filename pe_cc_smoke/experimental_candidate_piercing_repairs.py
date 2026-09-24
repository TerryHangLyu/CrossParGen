#!/usr/bin/env python3
"""Generate alternative geometry candidates for bond-through-ring defects.

This script is deliberately experimental and non-destructive.  It reads one
structure, detects all-bonds ring piercing events, and writes one candidate GRO
per requested repair strategy.  LAMMPS/GROMACS evaluation is handled by
``run_candidate_repair_lammps_soft_experiment.py``.
"""
from __future__ import annotations

import argparse
import json
from collections import deque
from dataclasses import replace
from pathlib import Path

from experimental_push_piercing_bonds_outward import event_push_vector, residue_key
from geometry_untangle import (
    GroAtom,
    Piercing,
    Vec3,
    add,
    detect_piercings,
    filter_bonds,
    get_rings,
    norm,
    scale,
    write_gro,
)
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def build_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for atom_i, atom_j in bonds:
        adjacency.setdefault(atom_i, set()).add(atom_j)
        adjacency.setdefault(atom_j, set()).add(atom_i)
    return adjacency


def residue_atoms(atoms: list[GroAtom]) -> dict[tuple[int, str], list[int]]:
    out: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        out.setdefault(residue_key(atom), []).append(atom.atomid)
    return out


def ring_group(
    piercing: Piercing,
    atom_by_id: dict[int, GroAtom],
    by_residue: dict[tuple[int, str], list[int]],
    mode: str,
    allow_bond_atoms: bool,
) -> set[int]:
    atoms = set(piercing.ring_atoms)
    if mode == "same-residue":
        atoms = set()
        for atom_id in piercing.ring_atoms:
            atom = atom_by_id[atom_id]
            atoms.update(by_residue.get(residue_key(atom), []))
    if not allow_bond_atoms:
        atoms.discard(piercing.atom_i)
        atoms.discard(piercing.atom_j)
    return atoms


def bond_fragment_group(
    piercing: Piercing,
    adjacency: dict[int, set[int]],
    ring_atoms: set[int],
    max_depth: int,
    max_atoms: int,
) -> set[int]:
    """Return a bounded bonded neighborhood around the piercing bond."""
    starts = [piercing.atom_i, piercing.atom_j]
    moved: set[int] = set()
    queue: deque[tuple[int, int]] = deque((atom_id, 0) for atom_id in starts if atom_id not in ring_atoms)
    while queue and len(moved) < max_atoms:
        atom_id, depth = queue.popleft()
        if atom_id in moved or atom_id in ring_atoms or depth > max_depth:
            continue
        moved.add(atom_id)
        if depth == max_depth:
            continue
        for neighbor in sorted(adjacency.get(atom_id, set())):
            if neighbor not in moved and neighbor not in ring_atoms:
                queue.append((neighbor, depth + 1))
    return moved


def add_delta(total_delta: dict[int, Vec3], atom_ids: set[int], delta: Vec3) -> None:
    for atom_id in atom_ids:
        total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), delta)


def apply_deltas(atoms: list[GroAtom], total_delta: dict[int, Vec3], box: Vec3) -> tuple[list[GroAtom], float]:
    moved_atoms: list[GroAtom] = []
    max_move = 0.0
    for atom in atoms:
        delta = total_delta.get(atom.atomid, (0.0, 0.0, 0.0))
        max_move = max(max_move, norm(delta))
        moved_atoms.append(
            replace(
                atom,
                x=wrap_nm(atom.x + delta[0], box[0]),
                y=wrap_nm(atom.y + delta[1], box[1]),
                z=wrap_nm(atom.z + delta[2], box[2]),
            )
        )
    return moved_atoms, max_move * 10.0


def candidate_repair(
    method: str,
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    piercings: list[Piercing],
    box: Vec3,
    args: argparse.Namespace,
) -> tuple[list[GroAtom], dict]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    atom_by_id = {atom.atomid: atom for atom in atoms}
    by_residue = residue_atoms(atoms)
    adjacency = build_adjacency(bonds)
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

        ring_atoms = set(piercing.ring_atoms)
        ring_move = ring_group(
            piercing,
            atom_by_id,
            by_residue,
            mode=args.ring_move_mode,
            allow_bond_atoms=args.allow_move_piercing_bond_atoms,
        )
        bond_move = bond_fragment_group(
            piercing,
            adjacency,
            ring_atoms=ring_atoms,
            max_depth=args.fragment_depth,
            max_atoms=args.fragment_max_atoms,
        )

        if method == "move_pierced_ring":
            if not ring_move:
                event["skipped"] = "no_ring_group"
                events.append(event)
                continue
            add_delta(total_delta, ring_move, scale(delta, -1.0))
            event["moved_group"] = "ring"
            event["moved_atoms"] = len(ring_move)
        elif method == "move_piercing_bond_fragment":
            if not bond_move:
                event["skipped"] = "no_bond_fragment"
                events.append(event)
                continue
            add_delta(total_delta, bond_move, delta)
            event["moved_group"] = "bond_fragment"
            event["moved_atoms"] = len(bond_move)
        elif method == "minimal_separating_displacement":
            if not ring_move and not bond_move:
                event["skipped"] = "no_movable_groups"
                events.append(event)
                continue
            if ring_move:
                add_delta(total_delta, ring_move, scale(delta, -0.5))
            if bond_move:
                add_delta(total_delta, bond_move, scale(delta, 0.5))
            event["moved_group"] = "distributed_ring_and_bond_fragment"
            event["moved_atoms"] = len(ring_move | bond_move)
        else:
            raise ValueError(f"unknown method: {method}")
        applied += 1
        events.append(event)

    repaired, max_move_a = apply_deltas(atoms, total_delta, box)
    return repaired, {
        "method": method,
        "initial_piercing_count": len(piercings),
        "applied_events": applied,
        "moved_atom_count": len(total_delta),
        "max_displacement_a": max_move_a,
        "events": events,
    }


def detect_initial_piercings(
    atoms: list[GroAtom],
    top_atoms,
    bonds: list[tuple[int, int]],
    box: Vec3,
    args: argparse.Namespace,
) -> list[Piercing]:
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
    return detect_piercings(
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument(
        "--methods",
        default="move_pierced_ring,move_piercing_bond_fragment,minimal_separating_displacement",
    )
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
    parser.add_argument("--max-events", type=int, default=10000)
    parser.add_argument("--edge-clearance-a", type=float, default=2.0)
    parser.add_argument("--max-step-a", type=float, default=2.0)
    parser.add_argument("--ring-move-mode", choices=("ring-atoms", "same-residue"), default="ring-atoms")
    parser.add_argument("--allow-move-piercing-bond-atoms", action="store_true")
    parser.add_argument("--fragment-depth", type=int, default=2)
    parser.add_argument("--fragment-max-atoms", type=int, default=24)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    out_dir = workdir / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    piercings = detect_initial_piercings(atoms, top_atoms, bonds, box, args)
    methods = [item.strip() for item in args.methods.split(",") if item.strip()]

    candidates = []
    for method in methods:
        candidate_atoms, summary = candidate_repair(method, atoms, bonds, piercings, box, args)
        candidate_id = f"{args.prefix}_{method}"
        gro_name = f"{args.out_dir}/{candidate_id}.gro"
        write_gro(workdir / gro_name, f"{title} candidate {method}", candidate_atoms, box)
        summary.update(
            {
                "candidate_id": candidate_id,
                "candidate_gro": gro_name,
                "source_gro": args.gro,
            }
        )
        candidates.append(summary)

    output = {
        "source_gro": args.gro,
        "prefix": args.prefix,
        "initial_piercing_count": len(piercings),
        "candidate_count": len(candidates),
        "max_events": args.max_events,
        "edge_clearance_a": args.edge_clearance_a,
        "max_step_a": args.max_step_a,
        "fragment_depth": args.fragment_depth,
        "fragment_max_atoms": args.fragment_max_atoms,
        "candidates": candidates,
    }
    summary_path = out_dir / f"{args.prefix}_candidate_repairs.json"
    summary_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(
        f"candidate_repairs source={args.gro} piercings={len(piercings)} "
        f"candidates={len(candidates)} summary={summary_path}"
    )


if __name__ == "__main__":
    main()
