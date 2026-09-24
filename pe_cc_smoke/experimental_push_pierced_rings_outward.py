#!/usr/bin/env python3
"""Move pierced rings away from fixed piercing bonds.

This is the companion experiment to ``experimental_push_piercing_bonds_outward``.
For each bond-through-ring event, it computes the same nearest-edge escape
direction, but applies the opposite displacement to the ring side.  The piercing
bond is left fixed; the ring atoms or the whole ring residue are moved as a
rigid local group.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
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


_RING_PUSH_CTX: dict | None = None


def _init_ring_push_worker(
    coords: dict[int, Vec3],
    atom_by_id: dict[int, GroAtom],
    residue_atoms: dict[tuple[int, str], list[int]],
    box: Vec3,
    edge_clearance_nm: float,
    max_step_nm: float,
    ring_move_mode: str,
    same_residue_policy: str,
    allow_move_piercing_bond_atoms: bool,
) -> None:
    global _RING_PUSH_CTX
    _RING_PUSH_CTX = {
        "coords": coords,
        "atom_by_id": atom_by_id,
        "residue_atoms": residue_atoms,
        "box": box,
        "edge_clearance_nm": edge_clearance_nm,
        "max_step_nm": max_step_nm,
        "ring_move_mode": ring_move_mode,
        "same_residue_policy": same_residue_policy,
        "allow_move_piercing_bond_atoms": allow_move_piercing_bond_atoms,
    }


def _ring_push_proposal(item: tuple[int, Piercing]) -> dict:
    if _RING_PUSH_CTX is None:
        raise RuntimeError("ring push worker context is not initialized")
    idx, piercing = item
    bond_delta, info = event_push_vector(
        piercing,
        _RING_PUSH_CTX["coords"],
        _RING_PUSH_CTX["box"],
        edge_clearance_nm=_RING_PUSH_CTX["edge_clearance_nm"],
        max_step_nm=_RING_PUSH_CTX["max_step_nm"],
    )
    event = {
        "bond_id": piercing.bond_id,
        "atom_i": piercing.atom_i,
        "atom_j": piercing.atom_j,
        "ring_name": piercing.ring_name,
        "ring_atoms": piercing.ring_atoms,
        **info,
    }
    if bond_delta is None:
        return {"idx": idx, "event": event, "moved_atoms": [], "ring_delta": (0.0, 0.0, 0.0)}

    ring_delta = scale(bond_delta, -1.0)
    moved_atoms = ring_move_atoms(
        piercing,
        _RING_PUSH_CTX["atom_by_id"],
        _RING_PUSH_CTX["residue_atoms"],
        _RING_PUSH_CTX["ring_move_mode"],
        _RING_PUSH_CTX["same_residue_policy"],
    )
    if not moved_atoms:
        event["skipped"] = "same_residue_ring_and_piercing_bond"
        return {"idx": idx, "event": event, "moved_atoms": [], "ring_delta": ring_delta}
    if not _RING_PUSH_CTX["allow_move_piercing_bond_atoms"]:
        moved_atoms.discard(piercing.atom_i)
        moved_atoms.discard(piercing.atom_j)
    if not moved_atoms:
        event["skipped"] = "no_ring_atoms_after_excluding_piercing_bond"
        return {"idx": idx, "event": event, "moved_atoms": [], "ring_delta": ring_delta}

    event["moved_atoms"] = len(moved_atoms)
    event["ring_step_A"] = norm(ring_delta) * 10.0
    return {
        "idx": idx,
        "event": event,
        "moved_atoms": sorted(moved_atoms),
        "ring_delta": ring_delta,
    }


def ring_move_atoms(
    piercing: Piercing,
    atom_by_id: dict[int, GroAtom],
    residue_atoms: dict[tuple[int, str], list[int]],
    mode: str,
    same_residue_policy: str,
) -> set[int]:
    ring_atoms = set(piercing.ring_atoms)
    ring_residues = {residue_key(atom_by_id[atom_id]) for atom_id in ring_atoms}
    piercing_residues = {
        residue_key(atom_by_id[piercing.atom_i]),
        residue_key(atom_by_id[piercing.atom_j]),
    }
    if ring_residues & piercing_residues and same_residue_policy == "skip":
        return set()
    if mode == "ring-atoms":
        return ring_atoms
    if mode == "same-residue":
        out: set[int] = set()
        for atom_id in ring_atoms:
            atom = atom_by_id[atom_id]
            out.update(residue_atoms.get(residue_key(atom), []))
        return out
    raise RuntimeError(f"unknown ring move mode: {mode}")


def apply_ring_push_round(
    atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    piercings: list[Piercing],
    box: Vec3,
    args: argparse.Namespace,
) -> tuple[list[GroAtom], dict]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    atom_by_id = {atom.atomid: atom for atom in atoms}
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault(residue_key(atom), []).append(atom.atomid)

    selected = list(enumerate(piercings[: args.max_events]))
    worker_args = (
        coords,
        atom_by_id,
        residue_atoms,
        box,
        args.edge_clearance_a / 10.0,
        args.max_step_a / 10.0,
        args.ring_move_mode,
        args.same_residue_policy,
        args.allow_move_piercing_bond_atoms,
    )
    if args.jobs > 1 and len(selected) > 1:
        with ProcessPoolExecutor(
            max_workers=min(args.jobs, len(selected)),
            initializer=_init_ring_push_worker,
            initargs=worker_args,
        ) as pool:
            proposals = list(pool.map(_ring_push_proposal, selected, chunksize=16))
    else:
        _init_ring_push_worker(*worker_args)
        proposals = [_ring_push_proposal(item) for item in selected]
    proposals.sort(key=lambda item: item["idx"])

    total_delta: dict[int, Vec3] = {}
    events: list[dict] = []
    applied = 0
    for proposal in proposals:
        event = proposal["event"]
        ring_delta = proposal["ring_delta"]
        moved_atoms = proposal["moved_atoms"]
        if not moved_atoms:
            events.append(event)
            continue
        for atom_id in moved_atoms:
            total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), ring_delta)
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
    parser.add_argument("--max-events", type=int, default=10000)
    parser.add_argument("--edge-clearance-a", type=float, default=2.0)
    parser.add_argument("--max-step-a", type=float, default=2.0)
    parser.add_argument("--ring-move-mode", choices=("ring-atoms", "same-residue"), default="same-residue")
    parser.add_argument("--same-residue-policy", choices=("skip", "allow"), default="skip")
    parser.add_argument("--allow-move-piercing-bond-atoms", action="store_true")
    parser.add_argument("--stop-on-stall-rounds", type=int, default=0)
    parser.add_argument("--stall-min-reduction", type=int, default=1)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    current = atoms
    rounds = []
    best_piercing_count: int | None = None
    stalled_rounds = 0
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
        if best_piercing_count is None or len(piercings) <= best_piercing_count - args.stall_min_reduction:
            best_piercing_count = len(piercings)
            stalled_rounds = 0
        else:
            stalled_rounds += 1
            if args.stop_on_stall_rounds and stalled_rounds >= args.stop_on_stall_rounds:
                rounds.append(
                    {
                        "round": round_id,
                        "initial_piercing_count": len(piercings),
                        "applied_events": 0,
                        "stopped": "piercing_count_stalled",
                        "stalled_rounds": stalled_rounds,
                        "best_piercing_count": best_piercing_count,
                    }
                )
                break
        current, summary = apply_ring_push_round(current, bonds, piercings, box, args)
        summary["round"] = round_id
        rounds.append(summary)
        if summary["applied_events"] == 0:
            break

    write_gro(workdir / args.out, f"{title} pierced-ring outward push", current, box)
    (workdir / args.summary).write_text(
        json.dumps(
            {
                "source_gro": args.gro,
                "out_gro": args.out,
                "edge_clearance_a": args.edge_clearance_a,
                "max_step_a": args.max_step_a,
                "ring_move_mode": args.ring_move_mode,
                "stop_on_stall_rounds": args.stop_on_stall_rounds,
                "stall_min_reduction": args.stall_min_reduction,
                "rounds": rounds,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        f"push_pierced_rings_complete out={workdir / args.out} "
        f"rounds={len(rounds)} applied={sum(int(r.get('applied_events', 0)) for r in rounds)}"
    )


if __name__ == "__main__":
    main()
