#!/usr/bin/env python3
"""Relieve severe nonbonded clashes by rigidly translating residues."""

from __future__ import annotations

import argparse
import json
import math
from collections import deque
from dataclasses import dataclass
from pathlib import Path

from lammps_soft_relax import GroAtom, TopAtom, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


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


def parse_pbc(value: str) -> tuple[bool, bool, bool]:
    normalized = value.lower()
    if normalized == "none":
        return (False, False, False)
    if normalized == "xy":
        return (True, True, False)
    if normalized == "xyz":
        return (True, True, True)
    raise ValueError(f"Unsupported --pbc value: {value}")


def mic_delta(delta: float, box_len: float, periodic: bool = True) -> float:
    return delta - round(delta / box_len) * box_len if periodic and box_len else delta


def mic_vector(a: Vec3, b: Vec3, box: Vec3, pbc: tuple[bool, bool, bool]) -> Vec3:
    return (
        mic_delta(a[0] - b[0], box[0], pbc[0]),
        mic_delta(a[1] - b[1], box[1], pbc[1]),
        mic_delta(a[2] - b[2], box[2], pbc[2]),
    )


def wrap(value: float, box_len: float, periodic: bool) -> float:
    if not periodic or box_len <= 0.0:
        return value
    while value < 0.0:
        value += box_len
    while value >= box_len:
        value -= box_len
    return value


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


def build_excluded_pairs(bonds: list[tuple[int, int]], depth: int) -> set[tuple[int, int]]:
    adjacency: dict[int, set[int]] = {}
    for i, j in bonds:
        adjacency.setdefault(i, set()).add(j)
        adjacency.setdefault(j, set()).add(i)
    excluded: set[tuple[int, int]] = set()
    for start in adjacency:
        queue: deque[tuple[int, int]] = deque([(start, 0)])
        seen = {start}
        while queue:
            atom_id, level = queue.popleft()
            if level > 0:
                excluded.add((min(start, atom_id), max(start, atom_id)))
            if level == depth:
                continue
            for neighbor in adjacency.get(atom_id, set()):
                if neighbor in seen:
                    continue
                seen.add(neighbor)
                queue.append((neighbor, level + 1))
    return excluded


@dataclass(frozen=True)
class Clash:
    atom_i: int
    atom_j: int
    distance_nm: float


def residue_key(atom: GroAtom) -> tuple[int, str]:
    return (atom.resid, atom.resname)


def find_clashes(
    atoms: list[GroAtom],
    box: Vec3,
    pbc: tuple[bool, bool, bool],
    excluded_pairs: set[tuple[int, int]],
    cutoff_nm: float,
    include_same_residue_h: bool,
) -> list[Clash]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    cell = max(cutoff_nm, 1e-6)
    ncell = tuple(max(1, int(box[axis] / cell)) if pbc[axis] else 0 for axis in range(3))
    cell_len = tuple((box[axis] / ncell[axis]) if pbc[axis] else cell for axis in range(3))

    def cell_index(coord: float, axis: int) -> int:
        if pbc[axis]:
            wrapped = wrap(coord, box[axis], True)
            return min(ncell[axis] - 1, int(wrapped / cell_len[axis]))
        return math.floor(coord / cell_len[axis])

    grid: dict[tuple[int, int, int], list[int]] = {}
    for atom in atoms:
        key = (cell_index(atom.x, 0), cell_index(atom.y, 1), cell_index(atom.z, 2))
        grid.setdefault(key, []).append(atom.atomid)

    clashes: list[Clash] = []
    atom_by_id = {atom.atomid: atom for atom in atoms}
    seen_pairs: set[tuple[int, int]] = set()
    for atom in atoms:
        key = (cell_index(atom.x, 0), cell_index(atom.y, 1), cell_index(atom.z, 2))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbor_key = []
                    for axis, offset in enumerate((dx, dy, dz)):
                        value = key[axis] + offset
                        if pbc[axis]:
                            value %= ncell[axis]
                        neighbor_key.append(value)
                    for other_id in grid.get((neighbor_key[0], neighbor_key[1], neighbor_key[2]), []):
                        if other_id <= atom.atomid:
                            continue
                        pair = (atom.atomid, other_id)
                        if pair in seen_pairs:
                            continue
                        seen_pairs.add(pair)
                        if pair in excluded_pairs:
                            continue
                        other = atom_by_id[other_id]
                        same_residue = residue_key(atom) == residue_key(other)
                        atom_h = atom.atomname.startswith("H")
                        other_h = other.atomname.startswith("H")
                        if same_residue and not (include_same_residue_h and (atom_h or other_h)):
                            continue
                        distance_nm = norm(mic_vector(coords[atom.atomid], coords[other_id], box, pbc))
                        if distance_nm < cutoff_nm:
                            clashes.append(Clash(atom.atomid, other_id, distance_nm))
    return sorted(clashes, key=lambda item: item.distance_nm)


def write_clash_report(
    path: Path,
    clashes: list[Clash],
    atoms: list[GroAtom],
    top_atoms: list[TopAtom],
) -> list[dict[str, object]]:
    atom_by_id = {atom.atomid: atom for atom in atoms}
    top_by_id = {atom.atomid: atom for atom in top_atoms}
    rows: list[dict[str, object]] = []
    for clash in clashes:
        atom_i = atom_by_id[clash.atom_i]
        atom_j = atom_by_id[clash.atom_j]
        top_i = top_by_id.get(clash.atom_i)
        top_j = top_by_id.get(clash.atom_j)
        rows.append(
            {
                "atom_i": clash.atom_i,
                "atom_j": clash.atom_j,
                "distance_A": clash.distance_nm * 10.0,
                "gro_i": f"{atom_i.resname}{atom_i.resid}:{atom_i.atomname}",
                "gro_j": f"{atom_j.resname}{atom_j.resid}:{atom_j.atomname}",
                "top_i": "" if top_i is None else f"{top_i.residue}{top_i.resnr}:{top_i.atom}:{top_i.atomtype}",
                "top_j": "" if top_j is None else f"{top_j.residue}{top_j.resnr}:{top_j.atom}:{top_j.atomtype}",
            }
        )
    with path.open("w", encoding="utf-8") as out:
        out.write("atom_i\tatom_j\tdistance_A\tgro_i\tgro_j\ttop_i\ttop_j\n")
        for row in rows:
            out.write(
                f"{row['atom_i']}\t{row['atom_j']}\t{row['distance_A']:.6f}\t"
                f"{row['gro_i']}\t{row['gro_j']}\t{row['top_i']}\t{row['top_j']}\n"
            )
    return rows


def relieve(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    pbc = parse_pbc(args.pbc)
    atom_by_id = {atom.atomid: atom for atom in atoms}
    excluded_pairs = build_excluded_pairs(bonds, args.exclude_depth)
    mobile_resnames = {item.strip() for item in args.mobile_resnames.split(",") if item.strip()}
    cutoff_nm = args.cutoff_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
    cycle_rows: list[dict[str, int | float]] = []

    for cycle in range(args.max_cycles + 1):
        clashes = find_clashes(atoms, box, pbc, excluded_pairs, cutoff_nm, args.include_same_residue_h)
        row: dict[str, int | float] = {
            "cycle": cycle,
            "clash_count": len(clashes),
            "min_distance_A": clashes[0].distance_nm * 10.0 if clashes else 0.0,
        }
        if not clashes or cycle == args.max_cycles:
            cycle_rows.append(row)
            break

        residue_displacements: dict[tuple[int, str], Vec3] = {}
        atom_displacements: dict[int, Vec3] = {}
        for clash in clashes[: args.max_clashes_per_cycle]:
            atom_i = atom_by_id[clash.atom_i]
            atom_j = atom_by_id[clash.atom_j]
            key_i = residue_key(atom_i)
            key_j = residue_key(atom_j)
            direction = normalize(mic_vector(coords[atom_i.atomid], coords[atom_j.atomid], box, pbc))
            needed = max(cutoff_nm - clash.distance_nm, cutoff_nm * 0.25)
            step = min(max_step_nm, needed * 0.5)
            if args.atomwise:
                atom_displacements[atom_i.atomid] = add(
                    atom_displacements.get(atom_i.atomid, (0.0, 0.0, 0.0)),
                    scale(direction, step),
                )
                atom_displacements[atom_j.atomid] = add(
                    atom_displacements.get(atom_j.atomid, (0.0, 0.0, 0.0)),
                    scale(direction, -step),
                )
                continue
            if args.atomwise_h and (atom_i.atomname.startswith("H") or atom_j.atomname.startswith("H")):
                if atom_i.atomname.startswith("H") and not atom_j.atomname.startswith("H"):
                    atom_displacements[atom_i.atomid] = add(
                        atom_displacements.get(atom_i.atomid, (0.0, 0.0, 0.0)),
                        scale(direction, step * 2.0),
                    )
                elif atom_j.atomname.startswith("H") and not atom_i.atomname.startswith("H"):
                    atom_displacements[atom_j.atomid] = add(
                        atom_displacements.get(atom_j.atomid, (0.0, 0.0, 0.0)),
                        scale(direction, -step * 2.0),
                    )
                else:
                    atom_displacements[atom_i.atomid] = add(
                        atom_displacements.get(atom_i.atomid, (0.0, 0.0, 0.0)),
                        scale(direction, step),
                    )
                    atom_displacements[atom_j.atomid] = add(
                        atom_displacements.get(atom_j.atomid, (0.0, 0.0, 0.0)),
                        scale(direction, -step),
                    )
                continue
            if key_i == key_j and args.include_same_residue_h:
                if atom_i.atomname.startswith("H") and not atom_j.atomname.startswith("H"):
                    atom_displacements[atom_i.atomid] = add(atom_displacements.get(atom_i.atomid, (0.0, 0.0, 0.0)), scale(direction, step * 2.0))
                elif atom_j.atomname.startswith("H") and not atom_i.atomname.startswith("H"):
                    atom_displacements[atom_j.atomid] = add(atom_displacements.get(atom_j.atomid, (0.0, 0.0, 0.0)), scale(direction, -step * 2.0))
                elif atom_i.atomname.startswith("H") and atom_j.atomname.startswith("H"):
                    atom_displacements[atom_i.atomid] = add(atom_displacements.get(atom_i.atomid, (0.0, 0.0, 0.0)), scale(direction, step))
                    atom_displacements[atom_j.atomid] = add(atom_displacements.get(atom_j.atomid, (0.0, 0.0, 0.0)), scale(direction, -step))
                continue
            mobile_i = not mobile_resnames or atom_i.resname in mobile_resnames
            mobile_j = not mobile_resnames or atom_j.resname in mobile_resnames
            if mobile_i and mobile_j:
                residue_displacements[key_i] = add(residue_displacements.get(key_i, (0.0, 0.0, 0.0)), scale(direction, step))
                residue_displacements[key_j] = add(residue_displacements.get(key_j, (0.0, 0.0, 0.0)), scale(direction, -step))
            elif mobile_i:
                residue_displacements[key_i] = add(residue_displacements.get(key_i, (0.0, 0.0, 0.0)), scale(direction, step * 2.0))
            elif mobile_j:
                residue_displacements[key_j] = add(residue_displacements.get(key_j, (0.0, 0.0, 0.0)), scale(direction, -step * 2.0))

        capped_displacements: dict[tuple[int, str], Vec3] = {}
        for key, displacement in residue_displacements.items():
            length = norm(displacement)
            if length > max_step_nm:
                displacement = scale(normalize(displacement), max_step_nm)
            capped_displacements[key] = displacement
        capped_atom_displacements: dict[int, Vec3] = {}
        for atom_id, displacement in atom_displacements.items():
            length = norm(displacement)
            if length > max_step_nm:
                displacement = scale(normalize(displacement), max_step_nm)
            capped_atom_displacements[atom_id] = displacement

        moved_atoms: list[GroAtom] = []
        for atom in atoms:
            displacement = add(
                capped_displacements.get(residue_key(atom), (0.0, 0.0, 0.0)),
                capped_atom_displacements.get(atom.atomid, (0.0, 0.0, 0.0)),
            )
            moved_atoms.append(
                GroAtom(
                    resid=atom.resid,
                    resname=atom.resname,
                    atomname=atom.atomname,
                    atomid=atom.atomid,
                    x=wrap(atom.x + displacement[0], box[0], pbc[0]),
                    y=wrap(atom.y + displacement[1], box[1], pbc[1]),
                    z=wrap(atom.z + displacement[2], box[2], pbc[2]),
                )
            )
        atoms = moved_atoms
        atom_by_id = {atom.atomid: atom for atom in atoms}
        coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in atoms}
        row["moved_residues"] = len(capped_displacements)
        max_residue_displacement = max((norm(value) for value in capped_displacements.values()), default=0.0)
        max_atom_displacement = max((norm(value) for value in capped_atom_displacements.values()), default=0.0)
        row["moved_atoms"] = len(capped_atom_displacements)
        row["max_displacement_A"] = max(max_residue_displacement, max_atom_displacement) * 10.0
        cycle_rows.append(row)

    final_clashes = find_clashes(atoms, box, pbc, excluded_pairs, cutoff_nm, args.include_same_residue_h)
    report_rows = write_clash_report(workdir / args.report, final_clashes[: args.report_limit], atoms, top_atoms)
    write_gro(workdir / args.out, f"{title} clash-relieved", atoms, box)
    with (workdir / args.cycles_tsv).open("w", encoding="utf-8") as out:
        out.write("cycle\tclash_count\tmin_distance_A\tmoved_residues\tmoved_atoms\tmax_displacement_A\n")
        for row in cycle_rows:
            out.write(
                f"{row['cycle']}\t{row['clash_count']}\t{row['min_distance_A']:.6f}\t"
                f"{row.get('moved_residues', 0)}\t{row.get('moved_atoms', 0)}\t"
                f"{row.get('max_displacement_A', 0.0):.6f}\n"
            )
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "cutoff_a": args.cutoff_a,
        "exclude_depth": args.exclude_depth,
        "pbc": args.pbc,
        "mobile_resnames": sorted(mobile_resnames),
        "initial_clash_count": cycle_rows[0]["clash_count"],
        "final_clash_count": len(final_clashes),
        "final_min_distance_A": final_clashes[0].distance_nm * 10.0 if final_clashes else 0.0,
        "cycles_tsv": args.cycles_tsv,
        "report": args.report,
        "top_clashes": report_rows[:20],
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        "relieve_clashes_complete "
        f"initial={summary['initial_clash_count']} final={summary['final_clash_count']} "
        f"min_A={summary['final_min_distance_A']:.6f} out={args.out}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", required=True)
    parser.add_argument("--out", default="clash_relieved.gro")
    parser.add_argument("--summary", default="clash_relief_summary.json")
    parser.add_argument("--cycles-tsv", default="clash_relief_cycles.tsv")
    parser.add_argument("--cutoff-a", type=float, default=0.5)
    parser.add_argument("--max-step-a", type=float, default=0.4)
    parser.add_argument("--max-cycles", type=int, default=5)
    parser.add_argument("--max-clashes-per-cycle", type=int, default=200)
    parser.add_argument("--exclude-depth", type=int, default=2)
    parser.add_argument("--include-same-residue-h", action="store_true")
    parser.add_argument("--atomwise-h", action="store_true", help="Move H atoms directly for H-containing clashes, including cross-residue pairs.")
    parser.add_argument("--atomwise", action="store_true", help="Move the two clashing atoms directly instead of translating whole residues.")
    parser.add_argument("--mobile-resnames", default="", help="Comma-separated residue names allowed to move during residue clash relief.")
    parser.add_argument("--pbc", default="xy", choices=["xy", "xyz", "none"])
    parser.add_argument("--report", default="clash_report.tsv")
    parser.add_argument("--report-limit", type=int, default=200)
    args = parser.parse_args()
    relieve(args)


if __name__ == "__main__":
    main()
