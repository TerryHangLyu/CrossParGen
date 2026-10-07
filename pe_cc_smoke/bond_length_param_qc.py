#!/usr/bin/env python3
"""Check bonded distances against force-field equilibrium bond lengths."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AtomRec:
    atom_id: int
    atom_type: str
    residue_id: int
    residue: str
    atom: str


@dataclass(frozen=True)
class GroAtom:
    atom_id: int
    residue_id: int
    residue: str
    atom: str
    xyz_nm: tuple[float, float, float]


def clean(line: str) -> str:
    return line.split(";", 1)[0].strip()


def parse_gro(path: Path) -> tuple[dict[int, GroAtom], tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    natoms = int(lines[1].strip())
    atoms: dict[int, GroAtom] = {}
    for raw in lines[2 : 2 + natoms]:
        atom_id = int(raw[15:20])
        atoms[atom_id] = GroAtom(
            atom_id=atom_id,
            residue_id=int(raw[0:5]),
            residue=raw[5:10].strip(),
            atom=raw[10:15].strip(),
            xyz_nm=(float(raw[20:28]), float(raw[28:36]), float(raw[36:44])),
        )
    box_parts = [float(x) for x in lines[2 + natoms].split()]
    if len(box_parts) != 3:
        raise ValueError(f"Only orthorhombic .gro boxes are supported: {path}")
    return atoms, (box_parts[0], box_parts[1], box_parts[2])


def parse_topology(path: Path) -> tuple[dict[int, AtomRec], list[tuple[int, int, float | None, float | None]]]:
    atoms: dict[int, AtomRec] = {}
    bonds: list[tuple[int, int, float | None, float | None]] = []
    section = None
    with path.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = clean(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 5:
                try:
                    atom_id = int(parts[0])
                    residue_id = int(parts[2])
                except ValueError:
                    continue
                atoms[atom_id] = AtomRec(
                    atom_id=atom_id,
                    atom_type=parts[1],
                    residue_id=residue_id,
                    residue=parts[3],
                    atom=parts[4],
                )
            elif section == "bonds" and len(parts) >= 2:
                try:
                    ai = int(parts[0])
                    aj = int(parts[1])
                except ValueError:
                    continue
                b0 = None
                kb = None
                if len(parts) >= 5:
                    try:
                        b0 = float(parts[3])
                        kb = float(parts[4])
                    except ValueError:
                        b0 = None
                        kb = None
                bonds.append((ai, aj, b0, kb))
    return atoms, bonds


def parse_atom_bond_types(ffnonbonded: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    section = None
    with ffnonbonded.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = clean(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "atomtypes":
                continue
            parts = line.split()
            if len(parts) >= 2:
                mapping[parts[0]] = parts[1]
    return mapping


def parse_bondtypes(ffbonded: Path) -> dict[tuple[str, str], tuple[float, float]]:
    bondtypes: dict[tuple[str, str], tuple[float, float]] = {}
    section = None
    with ffbonded.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = clean(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "bondtypes":
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            try:
                func = int(parts[2])
                b0 = float(parts[3])
                kb = float(parts[4])
            except ValueError:
                continue
            if func != 1:
                continue
            key = tuple(sorted((parts[0], parts[1])))
            bondtypes[key] = (b0, kb)
    return bondtypes


def resolve_forcefield_parameter_paths(
    workdir: Path,
    topology: Path,
    ffnonbonded: str | Path | None = None,
    ffbonded: str | Path | None = None,
) -> tuple[Path, Path]:
    """Resolve bonded parameter files from explicit paths or the topology include."""

    workdir = workdir.resolve()
    topology = topology if topology.is_absolute() else workdir / topology
    topology = topology.resolve()

    if (ffnonbonded is None) != (ffbonded is None):
        raise ValueError("--ffnonbonded and --ffbonded must be provided together")
    if ffnonbonded is not None and ffbonded is not None:
        paths = []
        for value in (ffnonbonded, ffbonded):
            path = Path(value)
            paths.append((path if path.is_absolute() else workdir / path).resolve())
        missing = [str(path) for path in paths if not path.is_file()]
        if missing:
            raise FileNotFoundError(
                "Explicit force-field parameter files do not exist: "
                + ", ".join(missing)
            )
        return paths[0], paths[1]

    if not topology.is_file():
        raise FileNotFoundError(f"Topology does not exist: {topology}")

    candidates: list[tuple[Path, Path]] = []
    include_pattern = re.compile(r'^\s*#include\s+["<]([^">]+)[">]')
    for raw in topology.read_text(encoding="utf-8", errors="replace").splitlines():
        match = include_pattern.match(raw)
        if not match or not match.group(1).endswith("/forcefield.itp"):
            continue
        forcefield = Path(match.group(1))
        if not forcefield.is_absolute():
            forcefield = topology.parent / forcefield
        forcefield_dir = forcefield.resolve().parent
        pair = (
            forcefield_dir / "ffnonbonded.itp",
            forcefield_dir / "ffbonded.itp",
        )
        if all(path.is_file() for path in pair) and pair not in candidates:
            candidates.append(pair)

    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) > 1:
        raise RuntimeError(
            "Topology declares multiple force fields with complete bonded parameter "
            "files: " + ", ".join(str(pair[0].parent) for pair in candidates)
        )
    raise FileNotFoundError(
        "Could not resolve ffnonbonded.itp and ffbonded.itp from topology include: "
        f"{topology}"
    )


def mic_delta(delta: float, box: float) -> float:
    if box <= 0:
        return delta
    return delta - box * round(delta / box)


def mic_distance(a: tuple[float, float, float], b: tuple[float, float, float], box: tuple[float, float, float]) -> float:
    dx = mic_delta(a[0] - b[0], box[0])
    dy = mic_delta(a[1] - b[1], box[1])
    dz = mic_delta(a[2] - b[2], box[2])
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--ffnonbonded", default=None)
    parser.add_argument("--ffbonded", default=None)
    parser.add_argument("--warn-delta-a", type=float, default=0.15)
    parser.add_argument("--fail-delta-a", type=float, default=0.25)
    parser.add_argument("--out", default="bond_length_param_qc.csv")
    parser.add_argument("--summary", default="bond_length_param_qc.json")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    ffnonbonded, ffbonded = resolve_forcefield_parameter_paths(
        workdir,
        Path(args.top),
        args.ffnonbonded,
        args.ffbonded,
    )
    gro_atoms, box_nm = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    bonded_type = parse_atom_bond_types(ffnonbonded)
    bondtypes = parse_bondtypes(ffbonded)

    rows: list[dict[str, str | int | float]] = []
    missing_params = 0
    warn_count = 0
    fail_count = 0
    max_abs_delta_a = -1.0
    max_row: dict[str, str | int | float] | None = None
    minimum_bond_distance_a = math.inf
    maximum_bond_distance_a = -math.inf
    minimum_distance_row: dict[str, str | int | float] | None = None
    maximum_distance_row: dict[str, str | int | float] | None = None

    for bond_id, (ai, aj, explicit_b0, explicit_kb) in enumerate(bonds, 1):
        if ai not in gro_atoms or aj not in gro_atoms or ai not in top_atoms or aj not in top_atoms:
            continue
        atom_i = top_atoms[ai]
        atom_j = top_atoms[aj]
        bi = bonded_type.get(atom_i.atom_type, atom_i.atom_type)
        bj = bonded_type.get(atom_j.atom_type, atom_j.atom_type)

        b0_nm = explicit_b0
        kb = explicit_kb
        param_source = "explicit"
        if b0_nm is None:
            param = bondtypes.get(tuple(sorted((bi, bj))))
            if param is None:
                missing_params += 1
                continue
            b0_nm, kb = param
            param_source = "bondtypes"

        distance_nm = mic_distance(gro_atoms[ai].xyz_nm, gro_atoms[aj].xyz_nm, box_nm)
        delta_a = (distance_nm - b0_nm) * 10.0
        abs_delta_a = abs(delta_a)
        if abs_delta_a >= args.warn_delta_a:
            warn_count += 1
        if abs_delta_a >= args.fail_delta_a:
            fail_count += 1

        row: dict[str, str | int | float] = {
            "bond_id": bond_id,
            "atom_i": ai,
            "atom_j": aj,
            "residue_i": atom_i.residue,
            "residue_id_i": atom_i.residue_id,
            "name_i": atom_i.atom,
            "type_i": atom_i.atom_type,
            "bonded_type_i": bi,
            "residue_j": atom_j.residue,
            "residue_id_j": atom_j.residue_id,
            "name_j": atom_j.atom,
            "type_j": atom_j.atom_type,
            "bonded_type_j": bj,
            "distance_a": distance_nm * 10.0,
            "b0_a": b0_nm * 10.0,
            "delta_a": delta_a,
            "abs_delta_a": abs_delta_a,
            "kb": "" if kb is None else kb,
            "param_source": param_source,
        }
        rows.append(row)
        if abs_delta_a > max_abs_delta_a:
            max_abs_delta_a = abs_delta_a
            max_row = row
        distance_a = distance_nm * 10.0
        if distance_a < minimum_bond_distance_a:
            minimum_bond_distance_a = distance_a
            minimum_distance_row = row
        if distance_a > maximum_bond_distance_a:
            maximum_bond_distance_a = distance_a
            maximum_distance_row = row

    rows.sort(key=lambda r: float(r["abs_delta_a"]), reverse=True)
    with (workdir / args.out).open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "bond_id",
            "atom_i",
            "atom_j",
            "residue_i",
            "residue_id_i",
            "name_i",
            "type_i",
            "bonded_type_i",
            "residue_j",
            "residue_id_j",
            "name_j",
            "type_j",
            "bonded_type_j",
            "distance_a",
            "b0_a",
            "delta_a",
            "abs_delta_a",
            "kb",
            "param_source",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "ffnonbonded": str(ffnonbonded),
        "ffbonded": str(ffbonded),
        "bond_count_checked": len(rows),
        "missing_param_count": missing_params,
        "warn_delta_a": args.warn_delta_a,
        "fail_delta_a": args.fail_delta_a,
        "warn_count": warn_count,
        "fail_count": fail_count,
        "max_abs_delta_a": max_abs_delta_a,
        "max_row": max_row,
        "minimum_bond_distance_a": (
            minimum_bond_distance_a if rows else None
        ),
        "minimum_distance_row": minimum_distance_row,
        "maximum_bond_distance_a": (
            maximum_bond_distance_a if rows else None
        ),
        "maximum_distance_row": maximum_distance_row,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"checked={len(rows)} missing_params={missing_params} "
        f"warn={warn_count} fail={fail_count} max_abs_delta_A={max_abs_delta_a:.6f} "
        f"min_bond_A={summary['minimum_bond_distance_a']} "
        f"max_bond_A={summary['maximum_bond_distance_a']}"
    )
    raise SystemExit(2 if fail_count else 0)


if __name__ == "__main__":
    main()
