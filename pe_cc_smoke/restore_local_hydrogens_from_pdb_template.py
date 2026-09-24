#!/usr/bin/env python3
"""Restore hydrogens from a PDB template using local heavy-atom fits."""

from __future__ import annotations

import argparse
import json
from collections import deque
from pathlib import Path

import numpy as np

from lammps_soft_relax import GroAtom, parse_gro, parse_topology
from restore_residue_geometry_from_pdb_template import (
    build_topology_adjacency,
    kabsch,
    parse_pdb_template,
    residue_key,
    unwrap_residue_by_graph,
    wrap_coord,
    write_gro,
)


def is_hydrogen(name: str) -> bool:
    return name.upper().startswith("H")


def local_heavy_anchors(
    template_adjacency: dict[str, set[str]],
    parent: str,
    max_depth: int,
) -> list[str]:
    anchors: list[str] = []
    queue: deque[tuple[str, int]] = deque([(parent, 0)])
    seen = {parent}
    while queue:
        name, depth = queue.popleft()
        if not is_hydrogen(name):
            anchors.append(name)
        if depth == max_depth:
            continue
        for neighbor in sorted(template_adjacency.get(name, set())):
            if neighbor in seen:
                continue
            seen.add(neighbor)
            queue.append((neighbor, depth + 1))
    return anchors


def hydrogen_parent(template_adjacency: dict[str, set[str]], h_name: str) -> str | None:
    for neighbor in sorted(template_adjacency.get(h_name, set())):
        if not is_hydrogen(neighbor):
            return neighbor
    return None


def group_atoms(atoms: list[GroAtom]) -> dict[tuple[int, str], list[GroAtom]]:
    grouped: dict[tuple[int, str], list[GroAtom]] = {}
    for atom in atoms:
        grouped.setdefault(residue_key(atom), []).append(atom)
    return grouped


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--template-pdb", required=True)
    parser.add_argument("--resnames", default="2C5")
    parser.add_argument("--root-name", default="O00")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--anchor-depth", type=int, default=3)
    parser.add_argument("--min-anchors", type=int, default=3)
    parser.add_argument("--max-local-rmsd-a", type=float, default=1.2)
    parser.add_argument("--allow-large-local-rmsd", action="store_true")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    template_coords, template_adjacency = parse_pdb_template(workdir / args.template_pdb)
    topology_adjacency = build_topology_adjacency(bonds)
    resnames = {item.strip() for item in args.resnames.split(",") if item.strip()}
    by_residue = group_atoms(atoms)

    h_names = sorted(name for name in template_coords if is_hydrogen(name))
    replacements: dict[int, np.ndarray] = {}
    restored_h = 0
    skipped: list[str] = []
    local_rmsds: list[float] = []
    worst: dict[str, object] | None = None

    for (resid, resname), residue_atoms in by_residue.items():
        if resname not in resnames:
            continue
        current_by_name = {atom.atomname: atom for atom in residue_atoms}
        current_unwrapped = unwrap_residue_by_graph(residue_atoms, topology_adjacency, box, args.root_name)
        for h_name in h_names:
            h_atom = current_by_name.get(h_name)
            if h_atom is None:
                continue
            parent = hydrogen_parent(template_adjacency, h_name)
            if parent is None:
                skipped.append(f"{resid}:{resname}:{h_name}:missing_parent")
                continue
            anchors = [
                name
                for name in local_heavy_anchors(template_adjacency, parent, args.anchor_depth)
                if name in template_coords and name in current_unwrapped
            ]
            if len(anchors) < args.min_anchors:
                skipped.append(f"{resid}:{resname}:{h_name}:anchors={len(anchors)}")
                continue
            source = np.stack([template_coords[name] for name in anchors])
            target = np.stack([current_unwrapped[name] for name in anchors])
            rotation, translation = kabsch(source, target)
            fitted = source @ rotation + translation
            rmsd_a = float(np.sqrt(np.mean(np.sum((fitted - target) ** 2, axis=1))) * 10.0)
            local_rmsds.append(rmsd_a)
            if worst is None or rmsd_a > float(worst["local_rmsd_A"]):
                worst = {"resid": resid, "resname": resname, "atom": h_name, "parent": parent, "local_rmsd_A": rmsd_a, "anchors": anchors}
            if rmsd_a > args.max_local_rmsd_a and not args.allow_large_local_rmsd:
                skipped.append(f"{resid}:{resname}:{h_name}:local_rmsd={rmsd_a:.3f}")
                continue
            replacements[h_atom.atomid] = wrap_coord(template_coords[h_name] @ rotation + translation, box)
            restored_h += 1

    out_atoms: list[GroAtom] = []
    for atom in atoms:
        coord = replacements.get(atom.atomid)
        if coord is None:
            out_atoms.append(atom)
            continue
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
    write_gro(workdir / args.out, f"{title} local-template-hydrogens", out_atoms, box)
    summary = {
        "source_gro": args.gro,
        "template_pdb": args.template_pdb,
        "out_gro": args.out,
        "resnames": sorted(resnames),
        "anchor_depth": args.anchor_depth,
        "min_anchors": args.min_anchors,
        "restored_hydrogens": restored_h,
        "skipped": skipped[:500],
        "skipped_count": len(skipped),
        "max_local_rmsd_A": max(local_rmsds) if local_rmsds else 0.0,
        "mean_local_rmsd_A": float(np.mean(local_rmsds)) if local_rmsds else 0.0,
        "worst": worst,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "restore_local_hydrogens_from_pdb_template_complete "
        f"restored_h={restored_h} skipped={len(skipped)} "
        f"max_local_rmsd_A={summary['max_local_rmsd_A']:.6f} out={args.out}"
    )


if __name__ == "__main__":
    main()
