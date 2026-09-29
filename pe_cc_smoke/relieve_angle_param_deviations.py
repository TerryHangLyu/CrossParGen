#!/usr/bin/env python3
"""Relieve large angle deviations relative to force-field equilibrium angles."""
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
    clean,
    mic_delta,
    parse_atom_bond_types,
    parse_gro,
    parse_topology,
    resolve_forcefield_parameter_paths,
)
from relieve_bond_param_deviations import OutAtom, Vec3, build_atom_graph, normalize, scale, write_gro


@dataclass(frozen=True)
class AngleRec:
    angle_id: int
    ai: int
    aj: int
    ak: int
    theta_deg: float
    ktheta: float | None
    source: str


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a: Vec3) -> float:
    return math.sqrt(dot(a, a))


def mic_vector(center: Vec3, other: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(other[0] - center[0], box[0]),
        mic_delta(other[1] - center[1], box[1]),
        mic_delta(other[2] - center[2], box[2]),
    )


def wrap_coord(a: Vec3, box: Vec3) -> Vec3:
    return tuple((a[i] % box[i]) if box[i] > 0 else a[i] for i in range(3))  # type: ignore[return-value]


def parse_angletypes(ffbonded: Path) -> dict[tuple[str, str, str], tuple[float, float]]:
    angletypes: dict[tuple[str, str, str], tuple[float, float]] = {}
    section = None
    with ffbonded.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = clean(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "angletypes":
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            try:
                func = int(parts[3])
                theta = float(parts[4])
                ktheta = float(parts[5])
            except ValueError:
                continue
            if func != 1:
                continue
            key = (parts[0], parts[1], parts[2])
            angletypes[key] = (theta, ktheta)
            angletypes[(parts[2], parts[1], parts[0])] = (theta, ktheta)
    return angletypes


def parse_angles(
    top: Path,
    atoms: dict[int, AtomRec],
    bonded_type: dict[str, str],
    angletypes: dict[tuple[str, str, str], tuple[float, float]],
) -> tuple[list[AngleRec], int]:
    angles: list[AngleRec] = []
    missing = 0
    section = None
    angle_id = 0
    with top.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = clean(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "angles":
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                ai, aj, ak = int(parts[0]), int(parts[1]), int(parts[2])
            except ValueError:
                continue
            angle_id += 1
            theta = None
            ktheta = None
            source = "angletypes"
            if len(parts) >= 6:
                try:
                    theta = float(parts[4])
                    ktheta = float(parts[5])
                    source = "explicit"
                except ValueError:
                    theta = None
            if theta is None:
                if ai not in atoms or aj not in atoms or ak not in atoms:
                    continue
                key = (
                    bonded_type.get(atoms[ai].atom_type, atoms[ai].atom_type),
                    bonded_type.get(atoms[aj].atom_type, atoms[aj].atom_type),
                    bonded_type.get(atoms[ak].atom_type, atoms[ak].atom_type),
                )
                param = angletypes.get(key)
                if param is None:
                    missing += 1
                    continue
                theta, ktheta = param
            angles.append(AngleRec(angle_id, ai, aj, ak, theta, ktheta, source))
    return angles, missing


def current_angle(coords: dict[int, Vec3], box: Vec3, angle: AngleRec) -> tuple[float, Vec3, Vec3, float, float] | None:
    if angle.ai not in coords or angle.aj not in coords or angle.ak not in coords:
        return None
    v1 = mic_vector(coords[angle.aj], coords[angle.ai], box)
    v2 = mic_vector(coords[angle.aj], coords[angle.ak], box)
    n1 = norm(v1)
    n2 = norm(v2)
    if n1 < 1e-8 or n2 < 1e-8:
        return None
    e1 = scale(v1, 1.0 / n1)
    e2 = scale(v2, 1.0 / n2)
    cosine = max(-1.0, min(1.0, dot(e1, e2)))
    return math.degrees(math.acos(cosine)), e1, e2, n1, n2


def neighborhood(start: int, blocked: int, graph: dict[int, set[int]], depth: int, decay: float) -> dict[int, float]:
    weights: dict[int, float] = {}
    queue: deque[tuple[int, int]] = deque([(start, 0)])
    seen: set[int] = set()
    while queue:
        atom, level = queue.popleft()
        if atom in seen or atom == blocked or level > depth:
            continue
        seen.add(atom)
        weights[atom] = max(weights.get(atom, 0.0), decay**level)
        for neighbor in graph.get(atom, set()):
            queue.append((neighbor, level + 1))
    return weights


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--out", default="angle_relief.gro")
    parser.add_argument("--summary", default="angle_relief_summary.json")
    parser.add_argument("--cycles-csv", default="angle_relief_cycles.csv")
    parser.add_argument("--threshold-deg", type=float, default=18.0)
    parser.add_argument("--target-deg", type=float, default=8.0)
    parser.add_argument("--max-step-a", type=float, default=0.12)
    parser.add_argument("--max-cycles", type=int, default=80)
    parser.add_argument("--max-angles-per-cycle", type=int, default=80)
    parser.add_argument("--neighbor-depth", type=int, default=1)
    parser.add_argument("--decay", type=float, default=0.5)
    parser.add_argument("--focus-resids", default=None, help="Comma-separated residue ids to adjust; empty means all.")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    angletypes = parse_angletypes(ffbonded)
    angles, missing = parse_angles(workdir / args.top, top_atoms, bonded_type, angletypes)
    graph = build_atom_graph(bonds)
    coords = {atom_id: atom.xyz_nm for atom_id, atom in gro_atoms.items()}
    focus_resids = {int(x) for x in args.focus_resids.split(",")} if args.focus_resids else None
    cycles: list[dict[str, float | int]] = []

    def deviations() -> list[tuple[float, float, AngleRec, float, Vec3, Vec3, float, float]]:
        rows = []
        for angle in angles:
            if focus_resids and not any(top_atoms[a].residue_id in focus_resids for a in (angle.ai, angle.aj, angle.ak) if a in top_atoms):
                continue
            current = current_angle(coords, box, angle)
            if current is None:
                continue
            theta, e1, e2, n1, n2 = current
            delta = theta - angle.theta_deg
            if abs(delta) >= args.threshold_deg:
                rows.append((abs(delta), delta, angle, theta, e1, e2, n1, n2))
        rows.sort(reverse=True, key=lambda item: item[0])
        return rows

    for cycle in range(args.max_cycles):
        bad = deviations()
        max_abs = bad[0][0] if bad else 0.0
        cycles.append({"cycle": cycle, "bad_angle_count": len(bad), "max_abs_delta_deg": max_abs})
        if not bad:
            break
        for abs_delta, delta, angle, _theta, e1, e2, n1, n2 in bad[: args.max_angles_per_cycle]:
            desired = max(0.0, abs_delta - args.target_deg)
            step_nm = min(args.max_step_a / 10.0, math.radians(desired) * min(n1, n2) * 0.25)
            if step_nm <= 0:
                continue
            cos12 = max(-1.0, min(1.0, dot(e1, e2)))
            toward_i = normalize(sub(e2, scale(e1, cos12)))
            toward_k = normalize(sub(e1, scale(e2, cos12)))
            sign = 1.0 if delta > 0 else -1.0
            wi = neighborhood(angle.ai, angle.aj, graph, args.neighbor_depth, args.decay)
            wk = neighborhood(angle.ak, angle.aj, graph, args.neighbor_depth, args.decay)
            for atom_id, weight in wi.items():
                coords[atom_id] = wrap_coord(add(coords[atom_id], scale(toward_i, sign * step_nm * weight)), box)
            for atom_id, weight in wk.items():
                coords[atom_id] = wrap_coord(add(coords[atom_id], scale(toward_k, sign * step_nm * weight)), box)

    final_bad = deviations()
    out_atoms = [
        OutAtom(
            atom_id=atom.atom_id,
            residue_id=atom.residue_id,
            residue=atom.residue,
            atom=atom.atom,
            xyz_nm=coords[atom.atom_id],
        )
        for atom in sorted(gro_atoms.values(), key=lambda a: a.atom_id)
    ]
    write_gro(workdir / args.out, f"{args.gro} angle-param-relieved", out_atoms, box)
    with (workdir / args.cycles_csv).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["cycle", "bad_angle_count", "max_abs_delta_deg"])
        writer.writeheader()
        writer.writerows(cycles)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "angle_count": len(angles),
        "missing_param_count": missing,
        "initial_bad_count": cycles[0]["bad_angle_count"] if cycles else 0,
        "final_bad_count": len(final_bad),
        "final_max_abs_delta_deg": final_bad[0][0] if final_bad else 0.0,
        "threshold_deg": args.threshold_deg,
        "target_deg": args.target_deg,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "relieve_angle_param_deviations_complete "
        f"initial={summary['initial_bad_count']} final={summary['final_bad_count']} "
        f"max_delta_deg={summary['final_max_abs_delta_deg']:.3f} out={args.out}"
    )


if __name__ == "__main__":
    main()
