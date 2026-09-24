#!/usr/bin/env python3
"""Restore residue internal geometry from a reference GRO by rigid fitting."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from lammps_soft_relax import GroAtom, parse_gro


def is_hydrogen(name: str) -> bool:
    return name.upper().startswith("H")


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def unwrap_points(points: dict[str, np.ndarray], box: tuple[float, float, float], ref_name: str) -> dict[str, np.ndarray]:
    ref = points[ref_name]
    out = {ref_name: ref.copy()}
    for name, coord in points.items():
        if name == ref_name:
            continue
        delta = coord - ref
        delta = np.array([mic_delta(float(delta[i]), box[i]) for i in range(3)], dtype=float)
        out[name] = ref + delta
    return out


def wrap_coord(coord: np.ndarray, box: tuple[float, float, float]) -> np.ndarray:
    out = coord.copy()
    for i, length in enumerate(box):
        if length > 0:
            out[i] = out[i] % length
    return out


def kabsch(source: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    source_center = source.mean(axis=0)
    target_center = target.mean(axis=0)
    source0 = source - source_center
    target0 = target - target_center
    cov = source0.T @ target0
    u, _s, vt = np.linalg.svd(cov)
    correction = np.eye(3)
    correction[2, 2] = np.sign(np.linalg.det(u @ vt))
    rotation = u @ correction @ vt
    translation = target_center - source_center @ rotation
    return rotation, translation


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return atom.resid, atom.resname


def group_by_residue(atoms: list[GroAtom]) -> dict[tuple[int, str], list[GroAtom]]:
    grouped: dict[tuple[int, str], list[GroAtom]] = {}
    for atom in atoms:
        grouped.setdefault(residue_key(atom), []).append(atom)
    return grouped


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: tuple[float, float, float]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname:<5.5}{atom.atomname:>5.5}"
                f"{atom.atomid % 100000:5d}{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--reference-gro", required=True)
    parser.add_argument("--resnames", required=True, help="Comma-separated residue names to restore.")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--min-anchors", type=int, default=3)
    parser.add_argument("--max-anchor-rmsd-a", type=float, default=50.0)
    parser.add_argument("--include-h", action="store_true")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _ref_title, ref_atoms, ref_box = parse_gro(workdir / args.reference_gro)
    resnames = {x.strip() for x in args.resnames.split(",") if x.strip()}

    current_by_res = group_by_residue(atoms)
    ref_by_res = group_by_residue(ref_atoms)
    new_coords: dict[int, np.ndarray] = {}
    restored = 0
    skipped: list[str] = []
    rmsds: list[float] = []

    for key, current_atoms in current_by_res.items():
        resid, resname = key
        if resname not in resnames:
            continue
        ref_res_atoms = ref_by_res.get(key)
        if not ref_res_atoms:
            skipped.append(f"{resid}:{resname}:missing_reference_residue")
            continue

        current_by_name = {atom.atomname: atom for atom in current_atoms}
        ref_by_name = {atom.atomname: atom for atom in ref_res_atoms}
        common_names = [name for name in ref_by_name if name in current_by_name]
        anchor_names = [name for name in common_names if args.include_h or not is_hydrogen(name)]
        if len(anchor_names) < args.min_anchors:
            skipped.append(f"{resid}:{resname}:anchors={len(anchor_names)}")
            continue

        ref_points = {
            name: np.array([ref_by_name[name].x, ref_by_name[name].y, ref_by_name[name].z], dtype=float)
            for name in common_names
        }
        cur_points = {
            name: np.array([current_by_name[name].x, current_by_name[name].y, current_by_name[name].z], dtype=float)
            for name in common_names
        }
        ref_unwrapped = unwrap_points(ref_points, ref_box, anchor_names[0])
        cur_unwrapped = unwrap_points(cur_points, box, anchor_names[0])

        source = np.stack([ref_unwrapped[name] for name in anchor_names])
        target = np.stack([cur_unwrapped[name] for name in anchor_names])
        rotation, translation = kabsch(source, target)
        fitted = source @ rotation + translation
        rmsd_a = float(np.sqrt(np.mean(np.sum((fitted - target) ** 2, axis=1))) * 10.0)
        if rmsd_a > args.max_anchor_rmsd_a:
            skipped.append(f"{resid}:{resname}:anchor_rmsd={rmsd_a:.3f}")
            continue

        for name in common_names:
            atom = current_by_name[name]
            coord = ref_unwrapped[name] @ rotation + translation
            new_coords[atom.atomid] = wrap_coord(coord, box)
        restored += 1
        rmsds.append(rmsd_a)

    out_atoms: list[GroAtom] = []
    for atom in atoms:
        coord = new_coords.get(atom.atomid)
        if coord is None:
            out_atoms.append(atom)
        else:
            out_atoms.append(
                GroAtom(
                    resid=atom.resid,
                    resname=atom.resname,
                    atomname=atom.atomname,
                    atomid=atom.atomid,
                    x=float(coord[0]),
                    y=float(coord[1]),
                    z=float(coord[2]),
                )
            )
    write_gro(workdir / args.out, f"{title} restored-from-reference", out_atoms, box)
    summary = {
        "source_gro": args.gro,
        "reference_gro": args.reference_gro,
        "out_gro": args.out,
        "resnames": sorted(resnames),
        "restored_residues": restored,
        "skipped_residues": skipped,
        "max_anchor_rmsd_A": max(rmsds) if rmsds else 0.0,
        "mean_anchor_rmsd_A": float(np.mean(rmsds)) if rmsds else 0.0,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "restore_residue_geometry_from_gro_complete "
        f"restored={restored} skipped={len(skipped)} "
        f"max_anchor_rmsd_A={summary['max_anchor_rmsd_A']:.6f} out={args.out}"
    )


if __name__ == "__main__":
    main()
