#!/usr/bin/env python3
"""Relieve bond-length deviations relative to force-field equilibrium lengths."""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import deque
from dataclasses import dataclass
from pathlib import Path

from bond_length_param_qc import (
    AtomRec,
    parse_atom_bond_types,
    parse_bondtypes,
    parse_gro,
    parse_topology,
    resolve_forcefield_parameter_paths,
)

Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class OutAtom:
    atom_id: int
    residue_id: int
    residue: str
    atom: str
    xyz_nm: Vec3


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a: Vec3) -> float:
    return math.sqrt(dot(a, a))


def normalize(a: Vec3) -> Vec3:
    length = norm(a)
    if length < 1e-12:
        return (1.0, 0.0, 0.0)
    return (a[0] / length, a[1] / length, a[2] / length)


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(b[0] - a[0], box[0]),
        mic_delta(b[1] - a[1], box[1]),
        mic_delta(b[2] - a[2], box[2]),
    )


def wrap(value: float, box_len: float) -> float:
    if box_len <= 0:
        return value
    return value % box_len


def residue_key(atom: AtomRec) -> tuple[int, str]:
    return (atom.residue_id, atom.residue)


def write_gro(path: Path, title: str, atoms: list[OutAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            x, y, z = atom.xyz_nm
            out.write(
                f"{atom.residue_id % 100000:5d}{atom.residue:<5.5}{atom.atom:>5.5}"
                f"{atom.atom_id % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def read_gro_title(path: Path) -> str:
    with path.open(encoding="utf-8", errors="ignore") as handle:
        return handle.readline().strip() or path.name


def build_atom_graph(bonds: list[tuple[int, int, float | None, float | None]]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for ai, aj, _b0, _kb in bonds:
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)
    return graph


def build_residue_graph(
    atoms: dict[int, AtomRec],
    bonds: list[tuple[int, int, float | None, float | None]],
) -> dict[tuple[int, str], set[tuple[int, str]]]:
    graph: dict[tuple[int, str], set[tuple[int, str]]] = {}
    for ai, aj, _b0, _kb in bonds:
        if ai not in atoms or aj not in atoms:
            continue
        ki = residue_key(atoms[ai])
        kj = residue_key(atoms[aj])
        if ki == kj:
            continue
        graph.setdefault(ki, set()).add(kj)
        graph.setdefault(kj, set()).add(ki)
    return graph


def atom_neighborhood(
    start_atom: int,
    blocked_atom: int,
    atoms: dict[int, AtomRec],
    graph: dict[int, set[int]],
    depth: int,
    decay: float,
    same_residue_only: bool,
) -> dict[int, float]:
    weights: dict[int, float] = {}
    start_key = residue_key(atoms[start_atom])
    queue: deque[tuple[int, int]] = deque([(start_atom, 0)])
    seen: set[int] = set()
    while queue:
        atom_id, level = queue.popleft()
        if atom_id in seen or atom_id == blocked_atom or level > depth:
            continue
        if same_residue_only and residue_key(atoms[atom_id]) != start_key:
            continue
        seen.add(atom_id)
        weights[atom_id] = max(weights.get(atom_id, 0.0), decay**level)
        for neighbor in graph.get(atom_id, set()):
            queue.append((neighbor, level + 1))
    return weights


def residue_neighborhood(
    start_key: tuple[int, str],
    blocked_key: tuple[int, str],
    graph: dict[tuple[int, str], set[tuple[int, str]]],
    depth: int,
    decay: float,
) -> dict[tuple[int, str], float]:
    weights: dict[tuple[int, str], float] = {}
    queue: deque[tuple[tuple[int, str], int]] = deque([(start_key, 0)])
    seen: set[tuple[int, str]] = set()
    while queue:
        key, level = queue.popleft()
        if key in seen or key == blocked_key or level > depth:
            continue
        seen.add(key)
        weights[key] = max(weights.get(key, 0.0), decay**level)
        for neighbor in graph.get(key, set()):
            queue.append((neighbor, level + 1))
    return weights


def resolve_b0(
    ai: int,
    aj: int,
    explicit_b0: float | None,
    atoms: dict[int, AtomRec],
    bonded_type: dict[str, str],
    bondtypes: dict[tuple[str, str], tuple[float, float]],
) -> tuple[float | None, float | None, str, str, str]:
    atom_i = atoms[ai]
    atom_j = atoms[aj]
    bi = bonded_type.get(atom_i.atom_type, atom_i.atom_type)
    bj = bonded_type.get(atom_j.atom_type, atom_j.atom_type)
    if explicit_b0 is not None:
        return explicit_b0, None, bi, bj, "explicit"
    param = bondtypes.get(tuple(sorted((bi, bj))))
    if param is None:
        return None, None, bi, bj, "missing"
    return param[0], param[1], bi, bj, "bondtypes"


def find_deviations(
    coords: dict[int, Vec3],
    box: Vec3,
    atoms: dict[int, AtomRec],
    bonds: list[tuple[int, int, float | None, float | None]],
    bonded_type: dict[str, str],
    bondtypes: dict[tuple[str, str], tuple[float, float]],
    threshold_nm: float,
    focus_resnames: set[str] | None,
    focus_bond_ids: set[int] | None,
    positive_only: bool = False,
    negative_only: bool = False,
) -> tuple[list[dict[str, object]], int]:
    rows: list[dict[str, object]] = []
    missing = 0
    for bond_id, (ai, aj, explicit_b0, explicit_kb) in enumerate(bonds, 1):
        if focus_bond_ids and bond_id not in focus_bond_ids:
            continue
        if ai not in coords or aj not in coords or ai not in atoms or aj not in atoms:
            continue
        atom_i = atoms[ai]
        atom_j = atoms[aj]
        if focus_resnames and atom_i.residue not in focus_resnames and atom_j.residue not in focus_resnames:
            continue
        b0, kb, bi, bj, source = resolve_b0(ai, aj, explicit_b0, atoms, bonded_type, bondtypes)
        if b0 is None:
            missing += 1
            continue
        vec = mic_vector(coords[ai], coords[aj], box)
        distance = norm(vec)
        delta = distance - b0
        if positive_only and delta <= threshold_nm:
            continue
        if negative_only and delta >= -threshold_nm:
            continue
        if abs(delta) < threshold_nm:
            continue
        rows.append(
            {
                "bond_id": bond_id,
                "atom_i": ai,
                "atom_j": aj,
                "distance_nm": distance,
                "b0_nm": b0,
                "delta_nm": delta,
                "abs_delta_nm": abs(delta),
                "vector": vec,
                "bonded_type_i": bi,
                "bonded_type_j": bj,
                "kb": explicit_kb if explicit_kb is not None else kb,
                "param_source": source,
            }
        )
    rows.sort(key=lambda row: float(row["abs_delta_nm"]), reverse=True)
    return rows, missing


def add_displacement(displacements: dict[int, Vec3], atom_id: int, displacement: Vec3) -> None:
    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), displacement)


def cap_displacement(displacement: Vec3, max_step_nm: float) -> Vec3:
    length = norm(displacement)
    if length <= max_step_nm or length < 1e-12:
        return displacement
    return scale(displacement, max_step_nm / length)


def append_csv(path: Path, rows: list[dict[str, object]]) -> None:
    fieldnames = [
        "cycle",
        "bad_bond_count",
        "max_abs_delta_a",
        "moved_atoms",
        "max_displacement_a",
        "missing_param_count",
    ]
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", default="bond_param_relieved.gro")
    parser.add_argument("--summary", default="bond_param_relief_summary.json")
    parser.add_argument("--cycles-csv", default="bond_param_relief_cycles.csv")
    parser.add_argument("--threshold-a", type=float, default=0.25)
    parser.add_argument("--target-delta-a", type=float, default=0.05)
    parser.add_argument(
        "--target-signed-delta-a",
        type=float,
        default=None,
        help="If set, move selected bonds toward this signed delta instead of an absolute residual delta.",
    )
    parser.add_argument("--max-step-a", type=float, default=0.08)
    parser.add_argument("--max-cycles", type=int, default=30)
    parser.add_argument("--max-bonds-per-cycle", type=int, default=300)
    parser.add_argument("--same-residue-depth", type=int, default=2)
    parser.add_argument(
        "--same-residue-cross-depth",
        type=int,
        default=0,
        help="For same-residue bad bonds, optionally include bonded atoms outside the residue up to this depth.",
    )
    parser.add_argument("--cross-residue-depth", type=int, default=0)
    parser.add_argument("--atom-depth-cross", type=int, default=1)
    parser.add_argument("--decay", type=float, default=0.5)
    parser.add_argument("--focus-resnames", default="", help="Comma-separated residue names to repair; empty means all.")
    parser.add_argument("--focus-bond-ids", default="", help="Comma-separated 1-based bond ids to repair; empty means all.")
    parser.add_argument("--positive-only", action="store_true", help="Only repair bonds longer than b0 by threshold-a.")
    parser.add_argument("--negative-only", action="store_true", help="Only repair bonds shorter than b0 by threshold-a.")
    parser.add_argument("--no-wrap", action="store_true")
    args = parser.parse_args()
    if args.positive_only and args.negative_only:
        raise SystemExit("--positive-only and --negative-only are mutually exclusive")

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    title = read_gro_title(workdir / args.gro)
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)
    focus_resnames = {x.strip() for x in args.focus_resnames.split(",") if x.strip()} or None
    focus_bond_ids = {int(x.strip()) for x in args.focus_bond_ids.split(",") if x.strip()} or None

    atom_order = sorted(gro_atoms)
    coords: dict[int, Vec3] = {atom_id: gro_atoms[atom_id].xyz_nm for atom_id in atom_order}
    atom_graph = build_atom_graph(bonds)
    residue_graph = build_residue_graph(top_atoms, bonds)
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom_id, rec in top_atoms.items():
        if atom_id in coords:
            residue_atoms.setdefault(residue_key(rec), []).append(atom_id)

    threshold_nm = args.threshold_a / 10.0
    target_delta_nm = args.target_delta_a / 10.0
    target_signed_delta_nm = None if args.target_signed_delta_a is None else args.target_signed_delta_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    cycle_rows: list[dict[str, object]] = []

    for cycle in range(args.max_cycles + 1):
        bad_bonds, missing = find_deviations(
            coords,
            box,
            top_atoms,
            bonds,
            bonded_type,
            bondtypes,
            threshold_nm,
            focus_resnames,
            focus_bond_ids,
            args.positive_only,
            args.negative_only,
        )
        max_abs_delta = float(bad_bonds[0]["abs_delta_nm"]) if bad_bonds else 0.0
        cycle_row: dict[str, object] = {
            "cycle": cycle,
            "bad_bond_count": len(bad_bonds),
            "max_abs_delta_a": max_abs_delta * 10.0,
            "moved_atoms": 0,
            "max_displacement_a": 0.0,
            "missing_param_count": missing,
        }
        if not bad_bonds or cycle == args.max_cycles:
            cycle_rows.append(cycle_row)
            break

        displacements: dict[int, Vec3] = {}
        for row in bad_bonds[: args.max_bonds_per_cycle]:
            ai = int(row["atom_i"])
            aj = int(row["atom_j"])
            delta = float(row["delta_nm"])
            distance = float(row["distance_nm"])
            if distance < 1e-12:
                continue
            direction = normalize(row["vector"])  # i -> j under MIC
            if target_signed_delta_nm is None:
                excess = max(abs(delta) - target_delta_nm, 0.0)
                step = min(max_step_nm, excess * 0.5)
                shorten = delta > 0.0
            else:
                error = delta - target_signed_delta_nm
                step = min(max_step_nm, abs(error) * 0.5)
                shorten = error > 0.0
            if shorten:
                disp_i = scale(direction, step)
                disp_j = scale(direction, -step)
            else:
                disp_i = scale(direction, -step)
                disp_j = scale(direction, step)

            key_i = residue_key(top_atoms[ai])
            key_j = residue_key(top_atoms[aj])
            if key_i == key_j:
                if args.same_residue_cross_depth > 0:
                    weights_i = atom_neighborhood(
                        ai, aj, top_atoms, atom_graph, args.same_residue_cross_depth, args.decay, False
                    )
                    weights_j = atom_neighborhood(
                        aj, ai, top_atoms, atom_graph, args.same_residue_cross_depth, args.decay, False
                    )
                else:
                    weights_i = atom_neighborhood(
                        ai, aj, top_atoms, atom_graph, args.same_residue_depth, args.decay, True
                    )
                    weights_j = atom_neighborhood(
                        aj, ai, top_atoms, atom_graph, args.same_residue_depth, args.decay, True
                    )
                for atom_id, weight in weights_i.items():
                    add_displacement(displacements, atom_id, scale(disp_i, weight))
                for atom_id, weight in weights_j.items():
                    add_displacement(displacements, atom_id, scale(disp_j, weight))
            else:
                res_weights_i = residue_neighborhood(
                    key_i, key_j, residue_graph, args.cross_residue_depth, args.decay
                )
                res_weights_j = residue_neighborhood(
                    key_j, key_i, residue_graph, args.cross_residue_depth, args.decay
                )
                atom_weights_i = atom_neighborhood(
                    ai, aj, top_atoms, atom_graph, args.atom_depth_cross, args.decay, True
                )
                atom_weights_j = atom_neighborhood(
                    aj, ai, top_atoms, atom_graph, args.atom_depth_cross, args.decay, True
                )
                for key, weight in res_weights_i.items():
                    for atom_id in residue_atoms.get(key, []):
                        add_displacement(displacements, atom_id, scale(disp_i, weight))
                for key, weight in res_weights_j.items():
                    for atom_id in residue_atoms.get(key, []):
                        add_displacement(displacements, atom_id, scale(disp_j, weight))
                for atom_id, weight in atom_weights_i.items():
                    add_displacement(displacements, atom_id, scale(disp_i, weight))
                for atom_id, weight in atom_weights_j.items():
                    add_displacement(displacements, atom_id, scale(disp_j, weight))

        capped: dict[int, Vec3] = {atom_id: cap_displacement(value, max_step_nm) for atom_id, value in displacements.items()}
        max_displacement = max([norm(value) for value in capped.values()] + [0.0])
        for atom_id, displacement in capped.items():
            x, y, z = add(coords[atom_id], displacement)
            if not args.no_wrap:
                x, y, z = wrap(x, box[0]), wrap(y, box[1]), wrap(z, box[2])
            coords[atom_id] = (x, y, z)
        cycle_row["moved_atoms"] = len(capped)
        cycle_row["max_displacement_a"] = max_displacement * 10.0
        cycle_rows.append(cycle_row)

    out_atoms = [
        OutAtom(
            atom_id=atom_id,
            residue_id=gro_atoms[atom_id].residue_id,
            residue=gro_atoms[atom_id].residue,
            atom=gro_atoms[atom_id].atom,
            xyz_nm=coords[atom_id],
        )
        for atom_id in atom_order
    ]
    write_gro(workdir / args.out, f"{title} bond-param-relieved", out_atoms, box)
    append_csv(workdir / args.cycles_csv, cycle_rows)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "threshold_a": args.threshold_a,
        "target_delta_a": args.target_delta_a,
        "target_signed_delta_a": args.target_signed_delta_a,
        "max_step_a": args.max_step_a,
        "max_cycles": args.max_cycles,
        "max_bonds_per_cycle": args.max_bonds_per_cycle,
        "same_residue_depth": args.same_residue_depth,
        "same_residue_cross_depth": args.same_residue_cross_depth,
        "cross_residue_depth": args.cross_residue_depth,
        "atom_depth_cross": args.atom_depth_cross,
        "decay": args.decay,
        "focus_resnames": sorted(focus_resnames) if focus_resnames else [],
        "focus_bond_ids": sorted(focus_bond_ids) if focus_bond_ids else [],
        "positive_only": args.positive_only,
        "negative_only": args.negative_only,
        "initial_bad_bond_count": cycle_rows[0]["bad_bond_count"],
        "initial_max_abs_delta_a": cycle_rows[0]["max_abs_delta_a"],
        "final_bad_bond_count": cycle_rows[-1]["bad_bond_count"],
        "final_max_abs_delta_a": cycle_rows[-1]["max_abs_delta_a"],
        "cycles_csv": args.cycles_csv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "relieve_bond_param_deviations_complete "
        f"initial={summary['initial_bad_bond_count']} final={summary['final_bad_bond_count']} "
        f"max_delta_A={float(summary['final_max_abs_delta_a']):.6f} out={args.out}"
    )
    raise SystemExit(0 if int(summary["final_bad_bond_count"]) == 0 else 2)


if __name__ == "__main__":
    main()
