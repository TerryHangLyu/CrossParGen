#!/usr/bin/env python3
"""Restore residue hydrogen positions from a template using local heavy-atom fits."""

from __future__ import annotations

import argparse
import json
from collections import deque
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


def parse_rtp_bonds(path: Path) -> dict[str, set[str]]:
    section = None
    adjacency: dict[str, set[str]] = {}
    for line in path.read_text().splitlines():
        stripped = line.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("["):
            section = stripped.strip("[]").strip()
            continue
        if section != "bonds":
            continue
        parts = stripped.split()
        if len(parts) < 2:
            continue
        a, b = parts[0], parts[1]
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    return adjacency


def is_hydrogen(name: str) -> bool:
    return name.startswith("H")


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def unwrap_points(
    points: dict[str, np.ndarray],
    box: tuple[float, float, float],
    reference_name: str,
) -> dict[str, np.ndarray]:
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


def kabsch_rotation_centered(source: np.ndarray, target: np.ndarray) -> np.ndarray:
    cov = source.T @ target
    u, _s, vt = np.linalg.svd(cov)
    correction = np.eye(3)
    correction[2, 2] = np.sign(np.linalg.det(u @ vt))
    return u @ correction @ vt


def local_heavy_anchors(
    hydrogen_name: str,
    adjacency: dict[str, set[str]],
    template: dict[str, np.ndarray],
    current_names: set[str],
    depth: int,
) -> list[str]:
    anchors: list[str] = []
    queue: deque[tuple[str, int]] = deque([(hydrogen_name, 0)])
    seen = {hydrogen_name}
    while queue:
        name, level = queue.popleft()
        if level > 0 and not is_hydrogen(name) and name in template and name in current_names:
            anchors.append(name)
        if level == depth:
            continue
        for neighbor in sorted(adjacency.get(name, set())):
            if neighbor in seen:
                continue
            seen.add(neighbor)
            queue.append((neighbor, level + 1))
    return anchors


def hydrogen_parent(hydrogen_name: str, adjacency: dict[str, set[str]]) -> str | None:
    parents = [name for name in adjacency.get(hydrogen_name, set()) if not is_hydrogen(name)]
    if len(parents) != 1:
        return None
    return parents[0]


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
    adjacency = parse_rtp_bonds(workdir / args.rtp)
    hydrogen_names = sorted(name for name in template if is_hydrogen(name))

    by_residue: dict[tuple[int, str], list[GroAtom]] = {}
    for atom in atoms:
        by_residue.setdefault((atom.resid, atom.resname), []).append(atom)

    new_coords: dict[int, np.ndarray] = {}
    restored = 0
    skipped: list[str] = []
    rmsd_values: list[float] = []

    for (resid, resname), residue_atoms in by_residue.items():
        if resname != args.resname:
            continue
        residue_by_name = {atom.atomname: atom for atom in residue_atoms}
        current_names = set(residue_by_name)
        current_points = {
            atom.atomname: np.array([atom.x, atom.y, atom.z], dtype=float)
            for atom in residue_atoms
            if atom.atomname in template
        }
        if not current_points:
            continue
        reference_name = next((name for name in current_points if not is_hydrogen(name)), None)
        if reference_name is None:
            continue
        current_unwrapped = unwrap_points(current_points, box, reference_name)

        for hydrogen_name in hydrogen_names:
            atom = residue_by_name.get(hydrogen_name)
            if atom is None:
                continue
            parent = hydrogen_parent(hydrogen_name, adjacency)
            if parent is None or parent not in template or parent not in current_unwrapped:
                skipped.append(f"{resid}:{resname}:{hydrogen_name}:parent")
                continue
            anchors = local_heavy_anchors(hydrogen_name, adjacency, template, current_names, args.depth)
            if len(anchors) < args.min_anchors:
                skipped.append(f"{resid}:{resname}:{hydrogen_name}:anchors={len(anchors)}")
                continue
            source = np.stack([template[name] - template[parent] for name in anchors])
            target = np.stack([current_unwrapped[name] - current_unwrapped[parent] for name in anchors])
            rotation = kabsch_rotation_centered(source, target)
            fitted = source @ rotation + current_unwrapped[parent]
            target_abs = np.stack([current_unwrapped[name] for name in anchors])
            rmsd = float(np.sqrt(np.mean(np.sum((fitted - target_abs) ** 2, axis=1))) * 10.0)
            if rmsd > args.max_anchor_rmsd_a:
                skipped.append(f"{resid}:{resname}:{hydrogen_name}:rmsd={rmsd:.3f}")
                continue
            hydrogen_coord = current_unwrapped[parent] + (template[hydrogen_name] - template[parent]) @ rotation
            new_coords[atom.atomid] = wrap_coord(hydrogen_coord, box)
            restored += 1
            rmsd_values.append(rmsd)

    restored_atoms: list[GroAtom] = []
    for atom in atoms:
        coord = new_coords.get(atom.atomid)
        if coord is None:
            restored_atoms.append(atom)
            continue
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

    write_gro(workdir / args.out, f"{title} {args.resname} hydrogens restored", restored_atoms, box)
    summary = {
        "source_gro": args.gro,
        "template": args.template,
        "rtp": args.rtp,
        "resname": args.resname,
        "restored_hydrogens": restored,
        "skipped": skipped,
        "mean_anchor_rmsd_A": float(np.mean(rmsd_values)) if rmsd_values else 0.0,
        "max_anchor_rmsd_A": max(rmsd_values) if rmsd_values else 0.0,
        "out_gro": args.out,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        "restore_residue_hydrogens_complete "
        f"restored={restored} skipped={len(skipped)} "
        f"max_anchor_rmsd_A={summary['max_anchor_rmsd_A']:.6f} out={args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--template", required=True)
    parser.add_argument("--rtp", required=True)
    parser.add_argument("--resname", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--depth", type=int, default=3)
    parser.add_argument("--min-anchors", type=int, default=3)
    parser.add_argument("--max-anchor-rmsd-a", type=float, default=2.5)
    args = parser.parse_args()
    restore(args)


if __name__ == "__main__":
    main()
