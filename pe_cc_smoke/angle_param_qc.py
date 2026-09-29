#!/usr/bin/env python3
"""Check bonded angles against force-field equilibrium angles."""
from __future__ import annotations

import argparse
import csv
import json
import math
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
from relieve_angle_param_deviations import AngleRec, parse_angles, parse_angletypes


def dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a: tuple[float, float, float]) -> float:
    return math.sqrt(dot(a, a))


def mic_vector(center: tuple[float, float, float], other: tuple[float, float, float], box: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        mic_delta(other[0] - center[0], box[0]),
        mic_delta(other[1] - center[1], box[1]),
        mic_delta(other[2] - center[2], box[2]),
    )


def current_angle_deg(
    coords: dict[int, tuple[float, float, float]],
    box: tuple[float, float, float],
    angle: AngleRec,
) -> float | None:
    if angle.ai not in coords or angle.aj not in coords or angle.ak not in coords:
        return None
    v1 = mic_vector(coords[angle.aj], coords[angle.ai], box)
    v2 = mic_vector(coords[angle.aj], coords[angle.ak], box)
    n1 = norm(v1)
    n2 = norm(v2)
    if n1 < 1e-10 or n2 < 1e-10:
        return None
    cosine = max(-1.0, min(1.0, dot(v1, v2) / (n1 * n2)))
    return math.degrees(math.acos(cosine))


def atom_label(atoms: dict[int, AtomRec], atom_id: int) -> str:
    atom = atoms.get(atom_id)
    if atom is None:
        return str(atom_id)
    return f"{atom.residue_id}:{atom.residue}:{atom.atom}:{atom.atom_type}:{atom_id}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--warn-delta-deg", type=float, default=25.0)
    parser.add_argument("--fail-delta-deg", type=float, default=45.0)
    parser.add_argument("--out", default="angle_param_qc.csv")
    parser.add_argument("--summary", default="angle_param_qc.json")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir, Path(args.top), args.ffnonbonded, args.ffbonded
    )
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, _bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    angletypes = parse_angletypes(ffbonded)
    angles, missing_params = parse_angles(workdir / args.top, top_atoms, bonded_type, angletypes)
    coords = {atom_id: atom.xyz_nm for atom_id, atom in gro_atoms.items()}

    rows: list[dict[str, str | int | float]] = []
    warn_count = 0
    fail_count = 0
    max_abs_delta = -1.0
    max_row: dict[str, str | int | float] | None = None
    checked = 0
    skipped = 0

    for angle in angles:
        theta = current_angle_deg(coords, box, angle)
        if theta is None:
            skipped += 1
            continue
        checked += 1
        delta = theta - angle.theta_deg
        abs_delta = abs(delta)
        if abs_delta >= args.warn_delta_deg:
            warn_count += 1
        if abs_delta >= args.fail_delta_deg:
            fail_count += 1

        row: dict[str, str | int | float] = {
            "angle_id": angle.angle_id,
            "atom_i": angle.ai,
            "atom_j": angle.aj,
            "atom_k": angle.ak,
            "label_i": atom_label(top_atoms, angle.ai),
            "label_j": atom_label(top_atoms, angle.aj),
            "label_k": atom_label(top_atoms, angle.ak),
            "theta_deg": theta,
            "theta0_deg": angle.theta_deg,
            "delta_deg": delta,
            "abs_delta_deg": abs_delta,
            "ktheta": "" if angle.ktheta is None else angle.ktheta,
            "param_source": angle.source,
        }
        rows.append(row)
        if abs_delta > max_abs_delta:
            max_abs_delta = abs_delta
            max_row = row

    rows.sort(key=lambda row: float(row["abs_delta_deg"]), reverse=True)
    with (workdir / args.out).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "angle_id",
                "atom_i",
                "atom_j",
                "atom_k",
                "label_i",
                "label_j",
                "label_k",
                "theta_deg",
                "theta0_deg",
                "delta_deg",
                "abs_delta_deg",
                "ktheta",
                "param_source",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "source_gro": args.gro,
        "top": args.top,
        "ffnonbonded": str(ffnonbonded),
        "ffbonded": str(ffbonded),
        "checked": checked,
        "skipped": skipped,
        "missing_params": missing_params,
        "warn_delta_deg": args.warn_delta_deg,
        "fail_delta_deg": args.fail_delta_deg,
        "warn_count": warn_count,
        "fail_count": fail_count,
        "max_abs_delta_deg": max_abs_delta if max_abs_delta >= 0 else None,
        "max_row": max_row,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"checked={checked} missing_params={missing_params} warn={warn_count} "
        f"fail={fail_count} max_abs_delta_deg={summary['max_abs_delta_deg']}"
    )


if __name__ == "__main__":
    main()
