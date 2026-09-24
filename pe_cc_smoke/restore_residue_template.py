#!/usr/bin/env python3
"""Restore selected residue internal geometry from a template by rigid fitting."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from lammps_soft_relax import GroAtom, parse_gro


def parse_pdb_template(path: Path) -> dict[str, np.ndarray]:
    coords: dict[str, np.ndarray] = {}
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        coords[name] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])],
            dtype=float,
        ) / 10.0
    return coords


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def unwrap_points(points: dict[str, np.ndarray], box: tuple[float, float, float], reference_name: str) -> dict[str, np.ndarray]:
    reference = points[reference_name]
    unwrapped = {reference_name: reference.copy()}
    for name, coord in points.items():
        if name == reference_name:
            continue
        delta = coord - reference
        delta = np.array([mic_delta(float(delta[i]), box[i]) for i in range(3)], dtype=float)
        unwrapped[name] = reference + delta
    return unwrapped


def wrap_coord(coord: np.ndarray, box: tuple[float, float, float]) -> np.ndarray:
    wrapped = coord.copy()
    for i, length in enumerate(box):
        while wrapped[i] < 0.0:
            wrapped[i] += length
        while wrapped[i] >= length:
            wrapped[i] -= length
    return wrapped


def kabsch_fit(source: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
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


def restore(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    template = parse_pdb_template(workdir / args.template)
    anchors = [name.strip() for name in args.anchor_atoms.split(",") if name.strip()]
    missing_template_anchors = [name for name in anchors if name not in template]
    if missing_template_anchors:
        raise SystemExit(f"Template is missing anchor atoms: {missing_template_anchors}")

    template_names = set(template)
    by_residue: dict[tuple[int, str], list[GroAtom]] = {}
    for atom in atoms:
        by_residue.setdefault((atom.resid, atom.resname), []).append(atom)

    restored_residues = 0
    skipped_residues: list[str] = []
    rmsd_values: list[float] = []
    new_coords: dict[int, np.ndarray] = {}

    for residue_key, residue_atoms in by_residue.items():
        resid, resname = residue_key
        if resname != args.resname:
            continue
        residue_by_name = {atom.atomname: atom for atom in residue_atoms}
        missing_template_atoms = [atom.atomname for atom in residue_atoms if atom.atomname not in template_names]
        missing_residue_anchors = [name for name in anchors if name not in residue_by_name]
        if missing_template_atoms or missing_residue_anchors:
            skipped_residues.append(f"{resid}:{resname}")
            continue
        current_points = {
            atom.atomname: np.array([atom.x, atom.y, atom.z], dtype=float)
            for atom in residue_atoms
        }
        current_unwrapped = unwrap_points(current_points, box, anchors[0])
        source = np.stack([template[name] for name in anchors])
        target = np.stack([current_unwrapped[name] for name in anchors])
        rotation, translation = kabsch_fit(source, target)
        fitted_anchors = source @ rotation + translation
        rmsd = float(np.sqrt(np.mean(np.sum((fitted_anchors - target) ** 2, axis=1))) * 10.0)
        if rmsd > args.max_anchor_rmsd_a:
            skipped_residues.append(f"{resid}:{resname}:anchor_rmsd={rmsd:.3f}")
            continue
        for atom in residue_atoms:
            fitted = template[atom.atomname] @ rotation + translation
            new_coords[atom.atomid] = wrap_coord(fitted, box)
        restored_residues += 1
        rmsd_values.append(rmsd)

    restored_atoms: list[GroAtom] = []
    for atom in atoms:
        coord = new_coords.get(atom.atomid)
        if coord is None:
            restored_atoms.append(atom)
        else:
            restored_atoms.append(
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
    write_gro(workdir / args.out, f"{title} template-restored {args.resname}", restored_atoms, box)
    summary = {
        "source_gro": args.gro,
        "template": args.template,
        "resname": args.resname,
        "anchor_atoms": anchors,
        "restored_residues": restored_residues,
        "skipped_residues": skipped_residues,
        "max_anchor_rmsd_A": max(rmsd_values) if rmsd_values else 0.0,
        "mean_anchor_rmsd_A": float(np.mean(rmsd_values)) if rmsd_values else 0.0,
        "out_gro": args.out,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        "restore_template_complete "
        f"resname={args.resname} restored={restored_residues} skipped={len(skipped_residues)} "
        f"max_anchor_rmsd_A={summary['max_anchor_rmsd_A']:.6f} out={args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--template", required=True)
    parser.add_argument("--resname", required=True)
    parser.add_argument("--anchor-atoms", default="C01,C02,C03,C04")
    parser.add_argument("--max-anchor-rmsd-a", type=float, default=5.0)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()
    restore(args)


if __name__ == "__main__":
    main()
