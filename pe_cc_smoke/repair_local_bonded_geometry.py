#!/usr/bin/env python3
"""Local pre-LAMMPS repair for extreme bonded-geometry defects.

The 20260702-style crosslinked membranes can contain local bonded pairs split
across an inconvenient periodic image or strongly stretched after crosslinker
insertion.  A high-temperature LAMMPS run can then fail with "Bond atoms
missing" before it has a chance to relax the structure.

This repair is deliberately local: for a bad bond it removes that bond from the
topology graph, moves the smaller side of the split component, and places the
bond endpoint near the force-field equilibrium length.  If the edge is part of
a cycle, it only handles leaf-like hydrogen cases.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import deque
from pathlib import Path

from bond_length_param_qc import (
    parse_atom_bond_types,
    parse_bondtypes,
    parse_gro,
    parse_topology,
    resolve_forcefield_parameter_paths,
)

Vec3 = tuple[float, float, float]


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def norm(a: Vec3) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def mic_delta(delta: float, box_len: float) -> float:
    if box_len <= 0.0:
        return delta
    return delta - round(delta / box_len) * box_len


def bonded_vector(a: Vec3, b: Vec3, box: Vec3, pbc_dimensions: str) -> Vec3:
    periodic = set(pbc_dimensions)
    delta = [b[axis] - a[axis] for axis in range(3)]
    return tuple(
        mic_delta(delta[axis], box[axis]) if "xyz"[axis] in periodic else delta[axis]
        for axis in range(3)
    )


def nonperiodic_direct_vector(a: Vec3, b: Vec3, pbc_dimensions: str) -> Vec3:
    periodic = set(pbc_dimensions)
    return tuple(
        0.0 if "xyz"[axis] in periodic else b[axis] - a[axis]
        for axis in range(3)
    )


def unit_or_default(v: Vec3) -> Vec3:
    length = norm(v)
    if length < 1e-12:
        return (1.0, 0.0, 0.0)
    return scale(v, 1.0 / length)


def bonded_repair_shift(
    fixed: Vec3,
    mobile: Vec3,
    box: Vec3,
    pbc_dimensions: str,
    target_length: float,
) -> Vec3:
    """Return the smallest image-aware shift that restores a bond length.

    ``mobile`` can be stored one or more box lengths away from ``fixed``.  The
    repair must alter their minimum-image bond vector, not translate the mobile
    component toward the raw coordinate image of ``fixed``.  Using raw
    coordinates here can create a nearly box-length displacement when the bond
    crosses a periodic boundary.
    """
    current = bonded_vector(fixed, mobile, box, pbc_dimensions)
    desired = scale(unit_or_default(current), target_length)
    return sub(desired, current)


def write_gro(path: Path, title: str, atoms_by_id, coords: dict[int, Vec3], box: Vec3) -> None:
    atoms = [atoms_by_id[atom_id] for atom_id in sorted(atoms_by_id)]
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            x, y, z = coords[atom.atom_id]
            out.write(
                f"{atom.residue_id % 100000:5d}{atom.residue[:5]:>5s}"
                f"{atom.atom[:5]:>5s}{atom.atom_id % 100000:5d}"
                f"{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def graph_from_bonds(bonds: list[tuple[int, int, float | None, float | None]]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for ai, aj, _b0, _kb in bonds:
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)
    return graph


def component_without_edge(graph: dict[int, set[int]], start: int, blocked: tuple[int, int], limit: int) -> set[int]:
    blocked_set = {blocked, (blocked[1], blocked[0])}
    seen = {start}
    queue: deque[int] = deque([start])
    while queue:
        atom_i = queue.popleft()
        for atom_j in graph.get(atom_i, ()):
            if (atom_i, atom_j) in blocked_set or atom_j in seen:
                continue
            seen.add(atom_j)
            if len(seen) > limit:
                return seen
            queue.append(atom_j)
    return seen


def expected_b0_nm(atom_i, atom_j, explicit_b0, bonded_type, bondtypes) -> float | None:
    if explicit_b0 is not None:
        return explicit_b0
    bi = bonded_type.get(atom_i.atom_type, atom_i.atom_type)
    bj = bonded_type.get(atom_j.atom_type, atom_j.atom_type)
    param = bondtypes.get(tuple(sorted((bi, bj))))
    return None if param is None else param[0]


def choose_mobile_side(graph, atoms_by_id, ai: int, aj: int, max_component_atoms: int) -> tuple[set[int] | None, int, int, str]:
    comp_i = component_without_edge(graph, ai, (ai, aj), max_component_atoms + 1)
    if aj not in comp_i:
        comp_j = component_without_edge(graph, aj, (ai, aj), max_component_atoms + 1)
        if len(comp_i) <= len(comp_j) and len(comp_i) <= max_component_atoms:
            return comp_i, ai, aj, "split_component_i"
        if len(comp_j) <= max_component_atoms:
            return comp_j, aj, ai, "split_component_j"
        return None, ai, aj, "split_components_too_large"

    atom_i = atoms_by_id[ai]
    atom_j = atoms_by_id[aj]
    if atom_i.atom.upper().startswith("H") and len(graph.get(ai, ())) == 1:
        return {ai}, ai, aj, "cyclic_leaf_h_i"
    if atom_j.atom.upper().startswith("H") and len(graph.get(aj, ())) == 1:
        return {aj}, aj, ai, "cyclic_leaf_h_j"
    return None, ai, aj, "cyclic_no_small_side"


def repair(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)
    graph = graph_from_bonds(bonds)
    coords: dict[int, Vec3] = {atom_id: atom.xyz_nm for atom_id, atom in gro_atoms.items()}

    trigger_nm = args.trigger_a / 10.0
    direct_trigger_nm = args.direct_trigger_a / 10.0
    fail_delta_nm = args.fail_delta_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    pbc_dimensions = args.pbc_dimensions
    events: list[dict[str, object]] = []
    cycle_rows: list[dict[str, object]] = []

    for cycle in range(1, args.max_cycles + 1):
        bad: list[tuple[float, int, int, float, float, float]] = []
        missing_params = 0
        for ai, aj, explicit_b0, _kb in bonds:
            if ai not in coords or aj not in coords or ai not in top_atoms or aj not in top_atoms:
                continue
            b0 = expected_b0_nm(top_atoms[ai], top_atoms[aj], explicit_b0, bonded_type, bondtypes)
            if b0 is None:
                missing_params += 1
                continue
            distance = norm(bonded_vector(coords[ai], coords[aj], box, pbc_dimensions))
            direct_distance = norm(sub(coords[aj], coords[ai]))
            nonperiodic_direct_distance = norm(
                nonperiodic_direct_vector(coords[ai], coords[aj], pbc_dimensions)
            )
            abs_delta = abs(distance - b0)
            if (
                nonperiodic_direct_distance >= direct_trigger_nm
                or distance >= trigger_nm
                or abs_delta >= fail_delta_nm
            ):
                bad.append((max(direct_distance, distance, abs_delta), ai, aj, distance, b0, direct_distance))
        bad.sort(reverse=True)
        row: dict[str, object] = {
            "cycle": cycle,
            "bad_bond_count": len(bad),
            "missing_param_count": missing_params,
            "max_distance_a": bad[0][3] * 10.0 if bad else 0.0,
            "max_direct_distance_a": bad[0][5] * 10.0 if bad else 0.0,
        }
        if not bad:
            cycle_rows.append(row)
            break

        applied = 0
        skipped = 0
        for _score, ai, aj, distance, b0, direct_distance in bad[: args.max_events_per_cycle]:
            mobile, mobile_anchor, fixed_anchor, reason = choose_mobile_side(
                graph, top_atoms, ai, aj, args.max_component_atoms
            )
            if not mobile:
                skipped += 1
                events.append(
                    {
                        "cycle": cycle,
                        "atom_i": ai,
                        "atom_j": aj,
                        "distance_a": distance * 10.0,
                        "direct_distance_a": direct_distance * 10.0,
                        "b0_a": b0 * 10.0,
                        "applied": False,
                        "reason": reason,
                    }
                )
                continue

            shift = bonded_repair_shift(
                coords[fixed_anchor],
                coords[mobile_anchor],
                box,
                pbc_dimensions,
                b0,
            )
            shift_len = norm(shift)
            if shift_len > max_step_nm:
                shift = scale(shift, max_step_nm / shift_len)
            for atom_id in mobile:
                coords[atom_id] = add(coords[atom_id], shift)
            applied += 1
            events.append(
                {
                    "cycle": cycle,
                    "atom_i": ai,
                    "atom_j": aj,
                    "mobile_anchor": mobile_anchor,
                    "fixed_anchor": fixed_anchor,
                    "mobile_atoms": len(mobile),
                    "distance_a": distance * 10.0,
                    "direct_distance_a": direct_distance * 10.0,
                    "b0_a": b0 * 10.0,
                    "shift_a": norm(shift) * 10.0,
                    "applied": True,
                    "reason": reason,
                }
            )
        row["applied"] = applied
        row["skipped"] = skipped
        cycle_rows.append(row)
        if applied == 0:
            break

    final_bad = []
    for ai, aj, explicit_b0, _kb in bonds:
        if ai not in coords or aj not in coords or ai not in top_atoms or aj not in top_atoms:
            continue
        b0 = expected_b0_nm(top_atoms[ai], top_atoms[aj], explicit_b0, bonded_type, bondtypes)
        if b0 is None:
            continue
        distance = norm(bonded_vector(coords[ai], coords[aj], box, pbc_dimensions))
        direct_distance = norm(sub(coords[aj], coords[ai]))
        nonperiodic_direct_distance = norm(
            nonperiodic_direct_vector(coords[ai], coords[aj], pbc_dimensions)
        )
        abs_delta = abs(distance - b0)
        if (
            nonperiodic_direct_distance >= direct_trigger_nm
            or distance >= trigger_nm
            or abs_delta >= fail_delta_nm
        ):
            final_bad.append((max(direct_distance, distance), distance, abs_delta, ai, aj, b0, direct_distance))
    final_bad.sort(reverse=True)

    write_gro(workdir / args.out, "local bonded geometry repair", gro_atoms, coords, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "top": args.top,
        "trigger_a": args.trigger_a,
        "direct_trigger_a": args.direct_trigger_a,
        "pbc_dimensions": pbc_dimensions,
        "fail_delta_a": args.fail_delta_a,
        "max_component_atoms": args.max_component_atoms,
        "max_step_a": args.max_step_a,
        "max_cycles": args.max_cycles,
        "cycles": cycle_rows,
        "events": events[: args.max_events_in_summary],
        "final_bad_bond_count": len(final_bad),
        "final_max_distance_a": final_bad[0][1] * 10.0 if final_bad else 0.0,
        "final_max_direct_distance_a": final_bad[0][6] * 10.0 if final_bad else 0.0,
        "final_max_abs_delta_a": final_bad[0][2] * 10.0 if final_bad else 0.0,
        "final_worst_bonds": [
            {
                "atom_i": ai,
                "atom_j": aj,
                "distance_a": distance * 10.0,
                "direct_distance_a": direct_distance * 10.0,
                "abs_delta_a": abs_delta * 10.0,
                "b0_a": b0 * 10.0,
            }
            for _score, distance, abs_delta, ai, aj, b0, direct_distance in final_bad[:50]
        ],
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"local_bonded_repair cycles={len(cycle_rows)} "
        f"events={sum(int(row.get('applied', 0)) for row in cycle_rows)} "
        f"final_bad={len(final_bad)} final_max_distance_A={summary['final_max_distance_a']:.3f} "
        f"final_max_direct_A={summary['final_max_direct_distance_a']:.3f} "
        f"out={workdir / args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--trigger-a", type=float, default=2.5)
    parser.add_argument("--direct-trigger-a", type=float, default=8.0)
    parser.add_argument("--pbc-dimensions", choices=("xy", "xyz"), default="xyz")
    parser.add_argument("--fail-delta-a", type=float, default=1.0)
    parser.add_argument("--max-component-atoms", type=int, default=12)
    parser.add_argument("--max-step-a", type=float, default=3.0)
    parser.add_argument("--max-cycles", type=int, default=12)
    parser.add_argument("--max-events-per-cycle", type=int, default=500)
    parser.add_argument("--max-events-in-summary", type=int, default=1000)
    args = parser.parse_args()
    repair(args)


if __name__ == "__main__":
    main()
