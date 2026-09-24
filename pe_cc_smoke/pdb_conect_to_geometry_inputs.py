#!/usr/bin/env python3
"""Convert a PDB with CONECT records to minimal GRO/TOP geometry-QC inputs."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path


@dataclass
class PdbAtom:
    serial: int
    atomname: str
    resname: str
    chain: str
    resseq: str
    x_a: float
    y_a: float
    z_a: float
    element: str


MASS_BY_ELEMENT = {
    "H": 1.008,
    "C": 12.011,
    "N": 14.0067,
    "O": 15.9994,
    "S": 32.06,
    "CL": 35.45,
}


def parse_pdb(path: Path) -> tuple[list[PdbAtom], set[tuple[int, int]], tuple[float, float, float]]:
    atoms: list[PdbAtom] = []
    bonds: set[tuple[int, int]] = set()
    box_a = (0.0, 0.0, 0.0)
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("CRYST1"):
            box_a = (float(line[6:15]), float(line[15:24]), float(line[24:33]))
        elif line.startswith(("ATOM", "HETATM")):
            serial = int(line[6:11])
            atomname = line[12:16].strip()
            resname = line[17:21].strip()
            chain = line[21].strip()
            resseq = line[22:26].strip()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not element:
                element = atomname[0].upper()
            atoms.append(
                PdbAtom(
                    serial=serial,
                    atomname=atomname,
                    resname=resname,
                    chain=chain,
                    resseq=resseq,
                    x_a=float(line[30:38]),
                    y_a=float(line[38:46]),
                    z_a=float(line[46:54]),
                    element=element,
                )
            )
        elif line.startswith("CONECT"):
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                atom_i = int(parts[1])
            except ValueError:
                continue
            for item in parts[2:]:
                try:
                    atom_j = int(item)
                except ValueError:
                    continue
                if atom_i != atom_j:
                    bonds.add(tuple(sorted((atom_i, atom_j))))
    if not atoms:
        raise ValueError(f"No PDB atoms parsed from {path}")
    if box_a == (0.0, 0.0, 0.0):
        mins = [min((a.x_a, a.y_a, a.z_a)[i] for a in atoms) for i in range(3)]
        maxs = [max((a.x_a, a.y_a, a.z_a)[i] for a in atoms) for i in range(3)]
        box_a = tuple(maxs[i] - mins[i] + 20.0 for i in range(3))  # type: ignore[assignment]
    return atoms, bonds, box_a


def write_gro(path: Path, atoms: list[PdbAtom], box_a: tuple[float, float, float]) -> None:
    residue_ids: dict[tuple[str, str, str], int] = {}
    with path.open("w", encoding="utf-8") as out:
        out.write("PDB CONECT converted for geometry QC\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            key = (atom.chain, atom.resseq, atom.resname)
            if key not in residue_ids:
                residue_ids[key] = len(residue_ids) + 1
            out.write(
                f"{residue_ids[key] % 100000:5d}{atom.resname[:5]:>5s}"
                f"{atom.atomname[:5]:>5s}{atom.serial % 100000:5d}"
                f"{atom.x_a / 10.0:8.3f}{atom.y_a / 10.0:8.3f}{atom.z_a / 10.0:8.3f}\n"
            )
        out.write(f"{box_a[0] / 10.0:10.5f}{box_a[1] / 10.0:10.5f}{box_a[2] / 10.0:10.5f}\n")


def write_top(path: Path, atoms: list[PdbAtom], bonds: set[tuple[int, int]]) -> None:
    residue_ids: dict[tuple[str, str, str], int] = {}
    with path.open("w", encoding="utf-8") as out:
        out.write("[ moleculetype ]\n")
        out.write("; name nrexcl\n")
        out.write("GeometryProbe 3\n\n")
        out.write("[ atoms ]\n")
        out.write("; nr type resnr residue atom cgnr charge mass\n")
        for atom in atoms:
            key = (atom.chain, atom.resseq, atom.resname)
            if key not in residue_ids:
                residue_ids[key] = len(residue_ids) + 1
            element = atom.element.upper()
            mass = MASS_BY_ELEMENT.get(element, MASS_BY_ELEMENT.get(element[:1], 12.011))
            out.write(
                f"{atom.serial:8d} {element:>8s} {residue_ids[key]:6d} {atom.resname:>6s} "
                f"{atom.atomname:>6s} {residue_ids[key]:6d} {0.0:10.6f} {mass:10.4f}\n"
            )
        out.write("\n[ bonds ]\n")
        out.write("; ai aj\n")
        for atom_i, atom_j in sorted(bonds):
            out.write(f"{atom_i:8d} {atom_j:8d}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--gro", default="geometry_probe.gro")
    parser.add_argument("--top", default="geometry_probe.top")
    args = parser.parse_args()

    atoms, bonds, box_a = parse_pdb(Path(args.pdb))
    write_gro(Path(args.gro), atoms, box_a)
    write_top(Path(args.top), atoms, bonds)
    print(f"atoms={len(atoms)} bonds={len(bonds)} gro={args.gro} top={args.top}")


if __name__ == "__main__":
    main()
