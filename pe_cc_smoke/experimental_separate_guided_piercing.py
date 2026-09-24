#!/usr/bin/env python3
"""Use a failed final-EM piercing report to pre-separate a clean pre-EM structure.

The standard piercing detector intentionally ignores intersections too close to
bond endpoints.  Some structures are formally clean before final EM, but a bond
endpoint sits almost in a ring plane near the ring center; ordinary EM then pulls
that local motif through the ring.  This script uses the later failed final-EM
TSV as a guide and moves the pierced ring residue in the earlier pre-EM geometry
so the guided piercing bond lies on one side of the ring plane.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import replace
from pathlib import Path

from geometry_untangle import (
    GroAtom,
    Vec3,
    add,
    dot,
    mean,
    newell_normal,
    norm,
    normalize,
    scale,
    sub,
    unwrap_group,
    write_gro,
)
from lammps_soft_relax import parse_gro, parse_topology, wrap_nm


def nearest_image(point: Vec3, reference: Vec3, box: Vec3) -> Vec3:
    out = []
    for value, ref, length in zip(point, reference, box):
        delta = value - ref
        if length > 0.0:
            delta -= round(delta / length) * length
        out.append(ref + delta)
    return (out[0], out[1], out[2])


def atom_residue_key(atom: GroAtom) -> tuple[int, str]:
    return (atom.resid, atom.resname)


def guided_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row]


def parse_ring_atoms(raw: str) -> list[int]:
    return [int(item) for item in raw.split(",") if item.strip()]


def choose_shift(
    ring_points: list[Vec3],
    atom_i: Vec3,
    atom_j: Vec3,
    box: Vec3,
    clearance_nm: float,
    max_step_nm: float,
) -> tuple[Vec3 | None, dict]:
    ring_unwrapped = unwrap_group(ring_points, box)
    center = mean(ring_unwrapped)
    normal = normalize(newell_normal(ring_unwrapped))
    if normal is None:
        return None, {"skipped": "ring_normal_failed"}
    pi = nearest_image(atom_i, center, box)
    pj = nearest_image(atom_j, center, box)
    si = dot(sub(pi, center), normal)
    sj = dot(sub(pj, center), normal)

    # Moving the ring center by d*normal changes signed distances to s-d.
    move_to_negative = max(si, sj) + clearance_nm
    move_to_positive = min(si, sj) - clearance_nm
    d = move_to_positive if abs(move_to_positive) <= abs(move_to_negative) else move_to_negative
    if abs(d) > max_step_nm:
        d = math.copysign(max_step_nm, d)
    shift = scale(normal, d)
    return shift, {
        "signed_i_a": si * 10.0,
        "signed_j_a": sj * 10.0,
        "clearance_a": clearance_nm * 10.0,
        "shift_a": norm(shift) * 10.0,
        "shift_direction": "normal" if d >= 0.0 else "-normal",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--guide-tsv", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--move-mode", choices=("ring-atoms", "same-residue"), default="same-residue")
    parser.add_argument("--clearance-a", type=float, default=2.0)
    parser.add_argument("--max-step-a", type=float, default=4.0)
    parser.add_argument("--max-events", type=int, default=20)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, _bonds = parse_topology(workdir / args.top)
    rows = guided_rows(workdir / args.guide_tsv)[: args.max_events]
    atom_by_id = {atom.atomid: atom for atom in atoms}
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault(atom_residue_key(atom), []).append(atom.atomid)

    total_delta: dict[int, Vec3] = {}
    events: list[dict] = []
    for row in rows:
        try:
            atom_i = int(row["atom_i"])
            atom_j = int(row["atom_j"])
            ring_atoms = parse_ring_atoms(row["ring_atoms"])
        except (KeyError, ValueError) as exc:
            events.append({"applied": False, "skipped": f"bad_row:{exc}", "row": row})
            continue
        if atom_i not in coords or atom_j not in coords or any(atom_id not in coords for atom_id in ring_atoms):
            events.append({"applied": False, "skipped": "missing_atoms", "row": row})
            continue
        shift, info = choose_shift(
            [coords[atom_id] for atom_id in ring_atoms],
            coords[atom_i],
            coords[atom_j],
            box,
            args.clearance_a / 10.0,
            args.max_step_a / 10.0,
        )
        event = {
            "applied": False,
            "bond_id": row.get("bond_id"),
            "atom_i": atom_i,
            "atom_j": atom_j,
            "ring_name": row.get("ring_name"),
            "ring_atoms": ring_atoms,
            **info,
        }
        if shift is None:
            events.append(event)
            continue
        if args.move_mode == "same-residue":
            moved: set[int] = set()
            for atom_id in ring_atoms:
                moved.update(residue_atoms.get(atom_residue_key(atom_by_id[atom_id]), []))
        else:
            moved = set(ring_atoms)
        if not moved:
            event["skipped"] = "no_moved_atoms"
            events.append(event)
            continue
        for atom_id in moved:
            total_delta[atom_id] = add(total_delta.get(atom_id, (0.0, 0.0, 0.0)), shift)
        event["applied"] = True
        event["moved_atoms"] = len(moved)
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
    write_gro(workdir / args.out, f"{title} guided piercing separation", moved_atoms, box)
    summary = {
        "source_gro": args.gro,
        "guide_tsv": args.guide_tsv,
        "out_gro": args.out,
        "move_mode": args.move_mode,
        "clearance_a": args.clearance_a,
        "max_step_a": args.max_step_a,
        "event_count": len(events),
        "applied_count": sum(1 for event in events if event.get("applied")),
        "moved_atom_count": len(total_delta),
        "events": events,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"guided_piercing_separation applied={summary['applied_count']} "
        f"events={summary['event_count']} moved_atoms={summary['moved_atom_count']} out={workdir / args.out}"
    )


if __name__ == "__main__":
    main()
