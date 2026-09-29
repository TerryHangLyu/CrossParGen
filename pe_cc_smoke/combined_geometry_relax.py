#!/usr/bin/env python3
"""Joint geometry cleanup for hard post-crosslink structures.

This script applies ring-piercing pushes, force-field bond-length springs, and
short-range topology-excluded clash repulsion in the same coordinate update.
It is intended for structures where sequential untangle -> bond repair -> soft
relax oscillates between failure modes.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from types import SimpleNamespace

from bond_length_param_qc import (
    parse_atom_bond_types,
    parse_bondtypes,
    parse_topology as parse_param_topology,
    resolve_forcefield_parameter_paths,
)
from geometry_untangle import (
    GroAtom,
    add,
    build_adjacency,
    choose_push_direction,
    detect_piercings,
    get_rings,
    local_weights,
    norm,
    parse_optional_resnames,
    scale,
    write_gro,
)
from lammps_soft_relax import parse_gro, parse_topology
from topology_soft_relax import (
    build_exclusions,
    clash_pass,
    mic_vector,
    normalize,
    resolve_bond_targets,
    wrap,
)


Vec3 = tuple[float, float, float]


def add_disp(displacements: dict[int, Vec3], atom_id: int, delta: Vec3) -> None:
    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)


def cap(vec: Vec3, max_len: float) -> Vec3:
    length = norm(vec)
    if length <= max_len or length < 1e-12:
        return vec
    return scale(vec, max_len / length)


def current_atoms(template: list[GroAtom], coords: dict[int, Vec3]) -> list[GroAtom]:
    return [
        GroAtom(
            resid=atom.resid,
            resname=atom.resname,
            atomname=atom.atomname,
            atomid=atom.atomid,
            x=coords[atom.atomid][0],
            y=coords[atom.atomid][1],
            z=coords[atom.atomid][2],
        )
        for atom in template
    ]


def bond_stats(
    coords: dict[int, Vec3],
    bond_targets: list[tuple[int, int, float]],
    box: Vec3,
    fail_nm: float,
) -> tuple[int, float]:
    fail = 0
    max_delta = 0.0
    for ai, aj, b0 in bond_targets:
        distance = norm(mic_vector(coords[ai], coords[aj], box, (True, True, True)))
        delta = abs(distance - b0)
        max_delta = max(max_delta, delta)
        if delta >= fail_nm:
            fail += 1
    return fail, max_delta


def add_piercing_displacements(
    displacements: dict[int, Vec3],
    atoms: list[GroAtom],
    coords: dict[int, Vec3],
    bonds: list[tuple[int, int]],
    piercings,
    box: Vec3,
    mode: str,
    rigid_resnames: set[str],
    neighbor_depth: int,
    margin_nm: float,
    weight: float,
) -> None:
    atom_by_id = {atom.atomid: atom for atom in atoms}
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in atoms:
        residue_atoms.setdefault((atom.resid, atom.resname), []).append(atom.atomid)
    adjacency = build_adjacency(bonds)

    for piercing in piercings:
        direction = choose_push_direction(piercing, coords, box)
        if direction is None:
            continue
        target = piercing.ring_radius_nm + margin_nm
        needed = max(target - piercing.radial_distance_nm, margin_nm * 0.5)
        step = needed * weight
        excluded_atoms = set(piercing.ring_atoms)
        excluded_residues = {
            (atom_by_id[atom_id].resid, atom_by_id[atom_id].resname)
            for atom_id in excluded_atoms
            if atom_id in atom_by_id
        }

        if mode == "ring-residue":
            for atom_id in piercing.ring_atoms:
                atom = atom_by_id.get(atom_id)
                if atom is None:
                    continue
                for rid in residue_atoms[(atom.resid, atom.resname)]:
                    add_disp(displacements, rid, scale(direction, -step))
            continue

        weights = local_weights([piercing.atom_i, piercing.atom_j], adjacency, excluded_atoms, neighbor_depth)
        if mode in {"residue", "local"}:
            residue_weights: dict[tuple[int, str], float] = {}
            for atom_id, atom_weight in weights.items():
                atom = atom_by_id[atom_id]
                key = (atom.resid, atom.resname)
                if key in excluded_residues:
                    continue
                if mode == "local" and atom.resname not in rigid_resnames:
                    add_disp(displacements, atom_id, scale(direction, step * atom_weight))
                else:
                    residue_weights[key] = max(residue_weights.get(key, 0.0), atom_weight)
            for key, atom_weight in residue_weights.items():
                for atom_id in residue_atoms[key]:
                    add_disp(displacements, atom_id, scale(direction, step * atom_weight))
        else:
            for atom_id in (piercing.atom_i, piercing.atom_j):
                atom = atom_by_id.get(atom_id)
                if atom is None:
                    continue
                key = (atom.resid, atom.resname)
                if key in excluded_residues:
                    continue
                for rid in residue_atoms[key]:
                    add_disp(displacements, rid, scale(direction, step))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", default="combined_relaxed.gro")
    parser.add_argument("--summary", default="combined_relax_summary.json")
    parser.add_argument("--cycles-csv", default="combined_relax_cycles.csv")
    parser.add_argument("--report-prefix", default="combined_relax_detect")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--cycles", type=int, default=120)
    parser.add_argument("--max-step-a", type=float, default=0.02)
    parser.add_argument("--clash-cutoff-a", type=float, default=1.0)
    parser.add_argument("--exclude-depth", type=int, default=3)
    parser.add_argument("--max-pairs-per-cycle", type=int, default=6000)
    parser.add_argument("--bond-weight", type=float, default=0.65)
    parser.add_argument("--clash-weight", type=float, default=0.30)
    parser.add_argument("--pierce-weight", type=float, default=0.45)
    parser.add_argument("--bond-deadzone-a", type=float, default=0.02)
    parser.add_argument("--fail-delta-a", type=float, default=0.25)
    parser.add_argument("--pierce-margin-a", type=float, default=0.30)
    parser.add_argument("--move-mode", choices=["local", "residue", "ring-residue", "bond-residue"], default="residue")
    parser.add_argument("--neighbor-depth", type=int, default=2)
    parser.add_argument("--rigid-resnames", default="2C5,2CD,2CU,CL")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, simple_bonds = parse_topology(workdir / args.top)
    param_atoms, param_bonds = parse_param_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)
    bond_targets, missing = resolve_bond_targets(param_atoms, param_bonds, bonded_type, bondtypes)
    exclusions = build_exclusions(param_bonds, args.exclude_depth)
    atom_order = sorted(atom.atomid for atom in atoms)
    coords: dict[int, Vec3] = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    ring_args = SimpleNamespace(
        rings=None,
        auto_rings=True,
        auto_ring_sizes="5,6",
        auto_ring_resnames=None,
    )
    rings = get_rings(ring_args, atoms, top_atoms, simple_bonds)
    rigid_resnames = parse_optional_resnames(args.rigid_resnames)

    max_step_nm = args.max_step_a / 10.0
    cutoff_nm = args.clash_cutoff_a / 10.0
    bond_deadzone_nm = args.bond_deadzone_a / 10.0
    fail_nm = args.fail_delta_a / 10.0
    margin_nm = args.pierce_margin_a / 10.0
    rows: list[dict[str, object]] = []

    for cycle in range(args.cycles + 1):
        atoms_now = current_atoms(atoms, coords)
        piercings = detect_piercings(
            atoms_now,
            simple_bonds,
            rings,
            box,
            plane_tol_nm=0.005,
            edge_tol_nm=0.003,
            center_filter_nm=2.0,
            min_segment_t=0.15,
            max_segment_t=0.85,
            jobs=args.jobs,
        )
        clashes = clash_pass(coords, atom_order, box, (True, True, True), exclusions, cutoff_nm, args.max_pairs_per_cycle)
        bond_fail, max_bond_delta = bond_stats(coords, bond_targets, box, fail_nm)
        row = {
            "cycle": cycle,
            "piercing_count": len(piercings),
            "clash_count_sampled": len(clashes),
            "min_clash_a": clashes[0][2] * 10.0 if clashes else 0.0,
            "bond_fail_count": bond_fail,
            "max_bond_delta_a": max_bond_delta * 10.0,
            "moved_atoms": 0,
            "max_displacement_a": 0.0,
        }
        rows.append(row)
        if cycle % 5 == 0 or (not piercings and not clashes and bond_fail == 0):
            print(
                "cycle "
                f"{cycle}: pierce={len(piercings)} clash={len(clashes)} "
                f"bond_fail={bond_fail} max_bond_delta_A={max_bond_delta * 10.0:.4f}",
                flush=True,
            )
        if not piercings and not clashes and bond_fail == 0:
            break
        if cycle == args.cycles:
            break

        displacements: dict[int, Vec3] = {}
        add_piercing_displacements(
            displacements,
            atoms_now,
            coords,
            simple_bonds,
            piercings,
            box,
            args.move_mode,
            rigid_resnames,
            args.neighbor_depth,
            margin_nm,
            args.pierce_weight,
        )
        for ai, aj, distance, vec_ji in clashes:
            direction = normalize(vec_ji)
            overlap = max(cutoff_nm - distance, 0.0)
            step = 0.5 * args.clash_weight * overlap
            add_disp(displacements, ai, scale(direction, step))
            add_disp(displacements, aj, scale(direction, -step))
        for ai, aj, b0 in bond_targets:
            vec_ij = mic_vector(coords[ai], coords[aj], box, (True, True, True))
            distance = norm(vec_ij)
            if distance < 1e-12:
                continue
            delta = distance - b0
            if abs(delta) < bond_deadzone_nm:
                continue
            direction = normalize(vec_ij)
            step = 0.5 * args.bond_weight * (abs(delta) - bond_deadzone_nm)
            if delta > 0:
                add_disp(displacements, ai, scale(direction, step))
                add_disp(displacements, aj, scale(direction, -step))
            else:
                add_disp(displacements, ai, scale(direction, -step))
                add_disp(displacements, aj, scale(direction, step))

        capped = {atom_id: cap(delta, max_step_nm) for atom_id, delta in displacements.items()}
        for atom_id, delta in capped.items():
            x, y, z = add(coords[atom_id], delta)
            coords[atom_id] = (wrap(x, box[0], True), wrap(y, box[1], True), wrap(z, box[2], True))
        row["moved_atoms"] = len(capped)
        row["max_displacement_a"] = max((norm(delta) for delta in capped.values()), default=0.0) * 10.0

    out_atoms = current_atoms(atoms, coords)
    write_gro(workdir / args.out, f"{title} combined geometry relaxed", out_atoms, box)
    with (workdir / args.cycles_csv).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    final = rows[-1]
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "missing_bond_param_count": missing,
        "ring_count": len(rings),
        "final": final,
        "accepted_premin": (
            missing == 0
            and final["piercing_count"] == 0
            and final["clash_count_sampled"] == 0
            and final["bond_fail_count"] == 0
        ),
        "cycles_csv": args.cycles_csv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if summary["accepted_premin"] else 2)


if __name__ == "__main__":
    main()
