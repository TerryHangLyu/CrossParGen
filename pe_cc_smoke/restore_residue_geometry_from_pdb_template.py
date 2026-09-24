#!/usr/bin/env python3
"""Restore selected residues from an atom-name matched PDB template."""

from __future__ import annotations

import argparse
import json
import math
from collections import deque
from pathlib import Path

import numpy as np

from lammps_soft_relax import GroAtom, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


def mic_delta(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len if box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return tuple(mic_delta(b[i] - a[i], box[i]) for i in range(3))  # type: ignore[return-value]


def wrap_coord(coord: np.ndarray, box: Vec3) -> np.ndarray:
    out = coord.copy()
    for i, length in enumerate(box):
        if length > 0.0:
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


def parse_pdb_template(path: Path) -> tuple[dict[str, np.ndarray], dict[str, set[str]]]:
    serial_to_name: dict[int, str] = {}
    coords: dict[str, np.ndarray] = {}
    adjacency: dict[str, set[str]] = {}
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            serial = int(line[6:11])
            name = line[12:16].strip()
            serial_to_name[serial] = name
            coords[name] = np.array(
                [float(line[30:38]) / 10.0, float(line[38:46]) / 10.0, float(line[46:54]) / 10.0],
                dtype=float,
            )
            adjacency.setdefault(name, set())
        elif line.startswith("CONECT"):
            items = line.split()
            if len(items) < 3:
                continue
            try:
                atom = int(items[1])
                bonded = [int(x) for x in items[2:]]
            except ValueError:
                continue
            name = serial_to_name.get(atom)
            if name is None:
                continue
            for other_serial in bonded:
                other = serial_to_name.get(other_serial)
                if other is None:
                    continue
                adjacency.setdefault(name, set()).add(other)
                adjacency.setdefault(other, set()).add(name)
    return coords, adjacency


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return (atom.resid, atom.resname)


def group_atoms(atoms: list[GroAtom]) -> dict[tuple[int, str], list[GroAtom]]:
    grouped: dict[tuple[int, str], list[GroAtom]] = {}
    for atom in atoms:
        grouped.setdefault(residue_key(atom), []).append(atom)
    return grouped


def build_topology_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for i, j in bonds:
        adjacency.setdefault(i, set()).add(j)
        adjacency.setdefault(j, set()).add(i)
    return adjacency


def unwrap_residue_by_graph(
    residue_atoms: list[GroAtom],
    adjacency: dict[int, set[int]],
    box: Vec3,
    root_name: str,
) -> dict[str, np.ndarray]:
    by_id = {atom.atomid: atom for atom in residue_atoms}
    by_name = {atom.atomname: atom for atom in residue_atoms}
    root = by_name.get(root_name) or residue_atoms[0]
    unwrapped_by_id: dict[int, np.ndarray] = {
        root.atomid: np.array([root.x, root.y, root.z], dtype=float)
    }
    queue: deque[int] = deque([root.atomid])
    residue_ids = set(by_id)
    while queue:
        atom_id = queue.popleft()
        atom = by_id[atom_id]
        atom_unwrapped = unwrapped_by_id[atom_id]
        for neighbor_id in sorted(adjacency.get(atom_id, set()) & residue_ids):
            if neighbor_id in unwrapped_by_id:
                continue
            neighbor = by_id[neighbor_id]
            delta = np.array(mic_vector((atom.x, atom.y, atom.z), (neighbor.x, neighbor.y, neighbor.z), box), dtype=float)
            unwrapped_by_id[neighbor_id] = atom_unwrapped + delta
            queue.append(neighbor_id)
    # Fallback for disconnected residue fragments.
    for atom in residue_atoms:
        if atom.atomid not in unwrapped_by_id:
            root_coord = np.array([root.x, root.y, root.z], dtype=float)
            delta = np.array(mic_vector((root.x, root.y, root.z), (atom.x, atom.y, atom.z), box), dtype=float)
            unwrapped_by_id[atom.atomid] = root_coord + delta
    return {by_id[atom_id].atomname: coord for atom_id, coord in unwrapped_by_id.items()}


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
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
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--template-pdb", required=True)
    parser.add_argument("--resnames", default="2C5")
    parser.add_argument("--anchor-names", default="C01,C02,C03,C04")
    parser.add_argument("--root-name", default="O00")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--restore-hydrogens-only", action="store_true")
    parser.add_argument("--max-anchor-rmsd-a", type=float, default=3.0)
    parser.add_argument("--allow-large-anchor-rmsd", action="store_true")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    template_coords, _template_adjacency = parse_pdb_template(workdir / args.template_pdb)
    resnames = {item.strip() for item in args.resnames.split(",") if item.strip()}
    anchor_names = [item.strip() for item in args.anchor_names.split(",") if item.strip()]
    adjacency = build_topology_adjacency(bonds)
    by_residue = group_atoms(atoms)

    replacements: dict[int, np.ndarray] = {}
    restored = 0
    skipped: list[str] = []
    rmsds: list[float] = []
    per_residue: list[dict[str, object]] = []

    for key, residue_atoms in by_residue.items():
        resid, resname = key
        if resname not in resnames:
            continue
        current_by_name = {atom.atomname: atom for atom in residue_atoms}
        missing = [name for name in anchor_names if name not in current_by_name or name not in template_coords]
        if missing:
            skipped.append(f"{resid}:{resname}:missing_anchor={','.join(missing)}")
            continue
        current_unwrapped = unwrap_residue_by_graph(residue_atoms, adjacency, box, args.root_name)
        try:
            source = np.stack([template_coords[name] for name in anchor_names])
            target = np.stack([current_unwrapped[name] for name in anchor_names])
        except KeyError as exc:
            skipped.append(f"{resid}:{resname}:missing_unwrapped={exc}")
            continue
        rotation, translation = kabsch(source, target)
        fitted = source @ rotation + translation
        rmsd_a = float(np.sqrt(np.mean(np.sum((fitted - target) ** 2, axis=1))) * 10.0)
        per_residue.append({"resid": resid, "resname": resname, "anchor_rmsd_A": rmsd_a})
        if rmsd_a > args.max_anchor_rmsd_a and not args.allow_large_anchor_rmsd:
            skipped.append(f"{resid}:{resname}:anchor_rmsd={rmsd_a:.3f}")
            continue
        for atom in residue_atoms:
            if args.restore_hydrogens_only and not atom.atomname.upper().startswith("H"):
                continue
            coord = template_coords.get(atom.atomname)
            if coord is None:
                continue
            replacements[atom.atomid] = wrap_coord(coord @ rotation + translation, box)
        restored += 1
        rmsds.append(rmsd_a)

    out_atoms: list[GroAtom] = []
    for atom in atoms:
        coord = replacements.get(atom.atomid)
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
    write_gro(workdir / args.out, f"{title} restored-from-pdb-template", out_atoms, box)
    summary = {
        "source_gro": args.gro,
        "template_pdb": args.template_pdb,
        "out_gro": args.out,
        "resnames": sorted(resnames),
        "anchor_names": anchor_names,
        "restore_hydrogens_only": args.restore_hydrogens_only,
        "restored_residues": restored,
        "skipped_residues": skipped,
        "max_anchor_rmsd_A": max(rmsds) if rmsds else 0.0,
        "mean_anchor_rmsd_A": float(np.mean(rmsds)) if rmsds else 0.0,
        "per_residue": per_residue,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "restore_residue_geometry_from_pdb_template_complete "
        f"restored={restored} skipped={len(skipped)} "
        f"max_anchor_rmsd_A={summary['max_anchor_rmsd_A']:.6f} out={args.out}"
    )


if __name__ == "__main__":
    main()
