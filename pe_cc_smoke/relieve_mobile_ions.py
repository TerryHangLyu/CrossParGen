#!/usr/bin/env python3
"""Move unbonded mobile ions away from close polymer contacts."""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from itertools import product


@dataclass
class GroAtom:
    resid: int
    resname: str
    atom: str
    atomid: int
    xyz: list[float]


def parse_gro(path: Path) -> tuple[str, list[GroAtom], list[float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    title = lines[0].rstrip()
    natoms = int(lines[1].strip())
    atoms = []
    for line in lines[2 : 2 + natoms]:
        atoms.append(
            GroAtom(
                resid=int(line[0:5]),
                resname=line[5:10].strip(),
                atom=line[10:15].strip(),
                atomid=int(line[15:20]),
                xyz=[float(line[20:28]), float(line[28:36]), float(line[36:44])],
            )
        )
    box = [float(x) for x in lines[2 + natoms].split()[:3]]
    return title, atoms, box


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: list[float]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f"{title}\n")
        handle.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            handle.write(
                f"{atom.resid % 100000:5d}{atom.resname:<5.5s}{atom.atom:>5.5s}"
                f"{atom.atomid % 100000:5d}"
                f"{atom.xyz[0]:8.3f}{atom.xyz[1]:8.3f}{atom.xyz[2]:8.3f}\n"
            )
        handle.write("".join(f"{v:10.5f}" for v in box) + "\n")


def mic_delta(delta: float, box_len: float) -> float:
    if box_len <= 0:
        return delta
    return delta - round(delta / box_len) * box_len


def deterministic_unit(idx: int) -> list[float]:
    seed = (idx + 1) * 1103515245 + 12345
    vals = []
    for shift in (0, 11, 22):
        value = ((seed >> shift) & 1023) / 511.5 - 1.0
        vals.append(value)
    norm = math.sqrt(sum(v * v for v in vals)) or 1.0
    return [v / norm for v in vals]


def cell_key(xyz: list[float], box: list[float], ncell: list[int]) -> tuple[int, int, int]:
    key = []
    for k in range(3):
        if box[k] <= 0 or ncell[k] <= 1:
            key.append(0)
        else:
            key.append(int(math.floor((xyz[k] % box[k]) / box[k] * ncell[k])) % ncell[k])
    return (key[0], key[1], key[2])


def build_cells(
    atoms: list[GroAtom],
    indices: list[int],
    box: list[float],
    ncell: list[int],
) -> dict[tuple[int, int, int], list[int]]:
    cells: dict[tuple[int, int, int], list[int]] = {}
    for idx in indices:
        cells.setdefault(cell_key(atoms[idx].xyz, box, ncell), []).append(idx)
    return cells


def neighbor_cells(key: tuple[int, int, int], ncell: list[int]):
    ranges = []
    for k in range(3):
        if ncell[k] <= 1:
            ranges.append([0])
        else:
            ranges.append([-1, 0, 1])
    for delta in product(*ranges):
        yield tuple((key[k] + delta[k]) % ncell[k] for k in range(3))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--mobile-resnames", default="CL")
    parser.add_argument("--cutoff-a", type=float, default=3.0)
    parser.add_argument("--target-a", type=float, default=3.2)
    parser.add_argument("--max-step-a", type=float, default=0.5)
    parser.add_argument("--max-cycles", type=int, default=80)
    parser.add_argument("--relaxation", type=float, default=0.5)
    parser.add_argument("--contact-scope", choices=["nonmobile", "all"], default="nonmobile")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    title, atoms, box = parse_gro(workdir / args.gro)
    mobile_resnames = {x.strip() for x in args.mobile_resnames.split(",") if x.strip()}
    mobile = [i for i, atom in enumerate(atoms) if atom.resname in mobile_resnames]
    mobile_set = set(mobile)
    nonmobile = [i for i in range(len(atoms)) if i not in mobile_set]
    cutoff_nm = args.cutoff_a / 10.0
    target_nm = args.target_a / 10.0
    max_step_nm = args.max_step_a / 10.0
    ncell = [max(1, int(box[k] / cutoff_nm)) if cutoff_nm > 0 else 1 for k in range(3)]
    static_cells = build_cells(atoms, nonmobile, box, ncell)
    cycles = []

    for cycle in range(args.max_cycles):
        moved = 0
        min_dist = None
        updates: dict[int, list[float]] = {}
        if args.contact_scope == "all":
            search_indices = list(range(len(atoms)))
            cells = build_cells(atoms, search_indices, box, ncell)
        else:
            cells = static_cells
        for idx in mobile:
            atom = atoms[idx]
            displacement = [0.0, 0.0, 0.0]
            contact_count = 0
            candidates: list[int] = []
            key = cell_key(atom.xyz, box, ncell)
            for ckey in neighbor_cells(key, ncell):
                candidates.extend(cells.get(ckey, []))
            for j in candidates:
                other = atoms[j]
                if j == idx:
                    continue
                if args.contact_scope == "nonmobile" and j in mobile_set:
                    continue
                vec = [mic_delta(atom.xyz[k] - other.xyz[k], box[k]) for k in range(3)]
                dist = math.sqrt(sum(v * v for v in vec))
                min_dist = dist if min_dist is None else min(min_dist, dist)
                if dist >= cutoff_nm:
                    continue
                if dist < 1e-8:
                    unit = deterministic_unit(idx)
                    overlap = target_nm
                else:
                    unit = [v / dist for v in vec]
                    overlap = max(0.0, target_nm - dist)
                if overlap <= 0:
                    continue
                weight = overlap / max(target_nm, 1e-8)
                for k in range(3):
                    displacement[k] += unit[k] * overlap * weight
                contact_count += 1
            norm = math.sqrt(sum(v * v for v in displacement))
            if contact_count == 0 or norm <= 0:
                continue
            step = min(max_step_nm, norm * args.relaxation)
            if step <= 0:
                continue
            updates[idx] = [(displacement[k] / norm) * step for k in range(3)]
            moved += 1
        for idx, delta in updates.items():
            atom = atoms[idx]
            for k in range(3):
                atom.xyz[k] = (atom.xyz[k] + delta[k]) % box[k]
        cycles.append({"cycle": cycle, "moved_ions": moved, "min_distance_a": None if min_dist is None else min_dist * 10.0})
        if moved == 0:
            break

    final_min = cycles[-1]["min_distance_a"] if cycles else None
    write_gro(workdir / args.out, f"{title} mobile-ion-relieved", atoms, box)
    summary = {
        "source_gro": args.gro,
        "out_gro": args.out,
        "mobile_resnames": sorted(mobile_resnames),
        "mobile_count": len(mobile),
        "cutoff_a": args.cutoff_a,
        "target_a": args.target_a,
        "max_step_a": args.max_step_a,
        "relaxation": args.relaxation,
        "contact_scope": args.contact_scope,
        "cycles": cycles,
        "final_min_distance_a": final_min,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"relieve_mobile_ions_complete mobile={len(mobile)} final_min_A={final_min} out={args.out}", flush=True)


if __name__ == "__main__":
    main()
