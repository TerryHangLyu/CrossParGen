#!/usr/bin/env python3
"""Detect and locally untangle bond-through-ring geometry defects.

This module is intentionally geometry-only.  It does not decide whether a
structure is chemically valid; it detects line-segment crossings through user
defined aromatic ring polygons and can apply a bounded local coordinate nudge
before a short soft-potential LAMMPS relaxation.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from lammps_soft_relax import GroAtom, TopAtom, parse_gro, parse_topology, wrap_nm


Vec3 = tuple[float, float, float]


@dataclass
class Ring:
    name: str
    atoms: list[int]


@dataclass
class Piercing:
    bond_id: int
    atom_i: int
    atom_j: int
    ring_name: str
    ring_atoms: list[int]
    point: Vec3
    radial_distance_nm: float
    ring_radius_nm: float
    t: float


_WORKER_COORDS: dict[int, Vec3] | None = None
_WORKER_INDEXED_BONDS: list[tuple[int, int, int]] | None = None
_WORKER_BOX: Vec3 | None = None
_WORKER_PARAMS: tuple[float, float, float, float, float] | None = None


def add(a: Vec3, b: Vec3) -> Vec3:
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def sub(a: Vec3, b: Vec3) -> Vec3:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def scale(a: Vec3, s: float) -> Vec3:
    return a[0] * s, a[1] * s, a[2] * s


def dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a: Vec3) -> float:
    return math.sqrt(dot(a, a))


def normalize(a: Vec3) -> Vec3 | None:
    n = norm(a)
    if n < 1e-12:
        return None
    return scale(a, 1.0 / n)


def mean(points: Iterable[Vec3]) -> Vec3:
    pts = list(points)
    if not pts:
        raise ValueError("Cannot average an empty point set")
    total = (0.0, 0.0, 0.0)
    for p in pts:
        total = add(total, p)
    return scale(total, 1.0 / len(pts))


def mic_delta(delta: float, box_len: float) -> float:
    if box_len <= 0.0:
        return delta
    return delta - round(delta / box_len) * box_len


def mic_vector(a: Vec3, b: Vec3, box: Vec3) -> Vec3:
    return tuple(mic_delta(b[i] - a[i], box[i]) for i in range(3))  # type: ignore[return-value]


def unwrap_group(coords: list[Vec3], box: Vec3) -> list[Vec3]:
    if not coords:
        return []
    unwrapped = [coords[0]]
    ref = coords[0]
    for coord in coords[1:]:
        unwrapped.append(add(ref, mic_vector(ref, coord, box)))
    return unwrapped


def shift_group_near(points: list[Vec3], reference: Vec3, box: Vec3) -> list[Vec3]:
    center = mean(points)
    shift = []
    for i in range(3):
        if box[i] <= 0.0:
            shift.append(0.0)
        else:
            shift.append(round((reference[i] - center[i]) / box[i]) * box[i])
    shift_vec = (shift[0], shift[1], shift[2])
    return [add(p, shift_vec) for p in points]


def newell_normal(points: list[Vec3]) -> Vec3 | None:
    n = (0.0, 0.0, 0.0)
    for i, p in enumerate(points):
        q = points[(i + 1) % len(points)]
        n = (
            n[0] + (p[1] - q[1]) * (p[2] + q[2]),
            n[1] + (p[2] - q[2]) * (p[0] + q[0]),
            n[2] + (p[0] - q[0]) * (p[1] + q[1]),
        )
    return normalize(n)


def plane_basis(normal: Vec3, points: list[Vec3]) -> tuple[Vec3, Vec3] | None:
    center = mean(points)
    u = None
    for p in points:
        candidate = sub(p, center)
        candidate = sub(candidate, scale(normal, dot(candidate, normal)))
        u = normalize(candidate)
        if u is not None:
            break
    if u is None:
        return None
    v = normalize(cross(normal, u))
    if v is None:
        return None
    return u, v


def polygon_contains_2d(point: tuple[float, float], polygon: list[tuple[float, float]], tol: float) -> bool:
    x, y = point
    inside = False
    n = len(polygon)
    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]
        edge = (x2 - x1, y2 - y1)
        rel = (x - x1, y - y1)
        edge_len_sq = edge[0] * edge[0] + edge[1] * edge[1]
        edge_len = math.sqrt(edge_len_sq)
        if edge_len > 1e-12:
            cross_abs = abs(edge[0] * rel[1] - edge[1] * rel[0]) / edge_len
            dot_rel = rel[0] * edge[0] + rel[1] * edge[1]
            if cross_abs <= tol and -tol * edge_len <= dot_rel <= edge_len_sq + tol * edge_len:
                return True
        intersects = ((y1 > y) != (y2 > y)) and (
            x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-30) + x1
        )
        if intersects:
            inside = not inside
    return inside


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: Vec3) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(f"{title[:160]}\n")
        out.write(f"{len(atoms):5d}\n")
        for atom in atoms:
            out.write(
                f"{atom.resid % 100000:5d}{atom.resname[:5]:>5s}"
                f"{atom.atomname[:5]:>5s}{atom.atomid % 100000:5d}"
                f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}\n"
            )
        out.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")


def load_ring_specs(path: Path | None, gro_atoms: list[GroAtom]) -> list[Ring]:
    if path is None:
        return []
    raw = json.loads(path.read_text(encoding="utf-8"))
    specs = raw["rings"] if isinstance(raw, dict) else raw
    atom_by_id = {atom.atomid: atom for atom in gro_atoms}
    atoms_by_residue: dict[tuple[int, str], dict[str, int]] = {}
    for atom in gro_atoms:
        atoms_by_residue.setdefault((atom.resid, atom.resname), {})[atom.atomname] = atom.atomid

    rings: list[Ring] = []
    for idx, spec in enumerate(specs, 1):
        name = str(spec.get("name", f"ring_{idx}"))
        if "atoms" in spec:
            atoms = [int(v) for v in spec["atoms"]]
            missing = [atom_id for atom_id in atoms if atom_id not in atom_by_id]
            if missing:
                raise ValueError(f"Ring {name} references missing atom ids: {missing}")
            rings.append(Ring(name=name, atoms=atoms))
            continue

        atomnames = [str(v) for v in spec.get("atomnames", [])]
        if len(atomnames) < 3:
            raise ValueError(f"Ring {name} needs either atoms or at least 3 atomnames")
        resname = spec.get("resname")
        resid = spec.get("resid")
        for (candidate_resid, candidate_resname), atom_map in atoms_by_residue.items():
            if resname is not None and candidate_resname != str(resname):
                continue
            if resid is not None and candidate_resid != int(resid):
                continue
            if all(atomname in atom_map for atomname in atomnames):
                ring_name = name
                if resid is None:
                    ring_name = f"{name}:{candidate_resname}{candidate_resid}"
                rings.append(Ring(name=ring_name, atoms=[atom_map[atomname] for atomname in atomnames]))
    return rings


def is_hydrogen_atom(atom_name: str, atom_type: str) -> bool:
    return atom_name.upper().startswith("H") or atom_type.upper().startswith("H")


def canonical_cycle(cycle: list[int]) -> tuple[int, ...]:
    variants = []
    n = len(cycle)
    for seq in (cycle, list(reversed(cycle))):
        for i in range(n):
            rotated = tuple(seq[i:] + seq[:i])
            variants.append(rotated)
    return min(variants)


def has_cycle_chord(cycle: tuple[int, ...], adjacency: dict[int, set[int]]) -> bool:
    n = len(cycle)
    for i, atom_i in enumerate(cycle):
        for j, atom_j in enumerate(cycle):
            if j <= i:
                continue
            if (j - i) % n in {1, n - 1}:
                continue
            if atom_j in adjacency.get(atom_i, set()):
                return True
    return False


def infer_rings_from_topology(
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    sizes: set[int],
    resnames: set[str] | None,
) -> list[Ring]:
    atom_by_id = {atom.atomid: atom for atom in top_atoms}
    residue_atoms: dict[tuple[int, str], set[int]] = {}
    for atom in top_atoms:
        if is_hydrogen_atom(atom.atom, atom.atomtype):
            continue
        if resnames and atom.residue not in resnames:
            continue
        residue_atoms.setdefault((atom.resnr, atom.residue), set()).add(atom.atomid)

    residue_adj: dict[tuple[int, str], dict[int, set[int]]] = {
        key: {atom_id: set() for atom_id in atom_ids} for key, atom_ids in residue_atoms.items()
    }
    for atom_i, atom_j in bonds:
        top_i = atom_by_id.get(atom_i)
        top_j = atom_by_id.get(atom_j)
        if top_i is None or top_j is None:
            continue
        key_i = (top_i.resnr, top_i.residue)
        key_j = (top_j.resnr, top_j.residue)
        if key_i != key_j or key_i not in residue_adj:
            continue
        if atom_i not in residue_adj[key_i] or atom_j not in residue_adj[key_i]:
            continue
        residue_adj[key_i][atom_i].add(atom_j)
        residue_adj[key_i][atom_j].add(atom_i)

    rings: list[Ring] = []
    seen: set[tuple[int, ...]] = set()
    max_size = max(sizes) if sizes else 0

    for (resnr, resname), adjacency in residue_adj.items():
        for start in sorted(adjacency):
            stack: list[tuple[int, list[int]]] = [(start, [start])]
            while stack:
                current, path = stack.pop()
                for neighbor in sorted(adjacency[current]):
                    if neighbor == start and len(path) in sizes:
                        cyc = canonical_cycle(path)
                        if cyc not in seen and not has_cycle_chord(cyc, adjacency):
                            seen.add(cyc)
                            ring_atom_names = "-".join(atom_by_id[atom_id].atom for atom_id in cyc)
                            rings.append(Ring(name=f"auto:{resname}{resnr}:{ring_atom_names}", atoms=list(cyc)))
                        continue
                    if neighbor in path or neighbor < start or len(path) >= max_size:
                        continue
                    stack.append((neighbor, path + [neighbor]))
    return rings


def parse_ring_sizes(text: str) -> set[int]:
    sizes = {int(part) for part in text.split(",") if part.strip()}
    if not sizes:
        raise ValueError("At least one ring size must be provided")
    if any(size < 3 for size in sizes):
        raise ValueError(f"Unsupported ring sizes: {sorted(sizes)}")
    return sizes


def parse_resnames(text: str | None) -> set[str] | None:
    if not text:
        return None
    values = {part.strip() for part in text.split(",") if part.strip()}
    return values or None


def parse_optional_resnames(text: str | None) -> set[str]:
    return {part.strip() for part in text.split(",") if part.strip()} if text else set()


def get_rings(args: argparse.Namespace, gro_atoms: list[GroAtom], top_atoms: list[TopAtom], bonds: list[tuple[int, int]]) -> list[Ring]:
    rings = load_ring_specs(Path(args.rings) if args.rings else None, gro_atoms)
    if args.auto_rings:
        rings.extend(
            infer_rings_from_topology(
                top_atoms,
                bonds,
                sizes=parse_ring_sizes(args.auto_ring_sizes),
                resnames=parse_resnames(args.auto_ring_resnames),
            )
        )
    seen: set[tuple[int, ...]] = set()
    unique: list[Ring] = []
    for ring in rings:
        key = tuple(sorted(ring.atoms))
        if key in seen:
            continue
        seen.add(key)
        unique.append(ring)
    return unique


def _detect_piercings_for_rings(
    coords: dict[int, Vec3],
    indexed_bonds: list[tuple[int, int, int]],
    rings: list[Ring],
    box: Vec3,
    plane_tol_nm: float,
    edge_tol_nm: float,
    center_filter_nm: float,
    min_segment_t: float,
    max_segment_t: float,
) -> list[Piercing]:
    piercings: list[Piercing] = []
    for ring in rings:
        ring_set = set(ring.atoms)
        raw_ring = [coords[atom_id] for atom_id in ring.atoms]
        ring_points = unwrap_group(raw_ring, box)
        ring_center = mean(ring_points)
        normal = newell_normal(ring_points)
        basis = plane_basis(normal, ring_points) if normal is not None else None
        if normal is None or basis is None:
            continue
        u, v = basis
        ring_radius = max(norm(sub(p, ring_center)) for p in ring_points)
        polygon_2d = [(dot(sub(p, ring_center), u), dot(sub(p, ring_center), v)) for p in ring_points]

        for bond_id, atom_i, atom_j in indexed_bonds:
            if atom_i in ring_set or atom_j in ring_set:
                continue
            a = coords[atom_i]
            b = add(a, mic_vector(a, coords[atom_j], box))
            midpoint = scale(add(a, b), 0.5)
            shifted_ring_points = shift_group_near(ring_points, midpoint, box)
            shifted_center = mean(shifted_ring_points)
            distance_to_center = norm(sub(midpoint, shifted_center))
            if center_filter_nm > 0.0 and distance_to_center > center_filter_nm + ring_radius:
                continue

            denom = dot(normal, sub(b, a))
            if abs(denom) < 1e-12:
                continue
            t = dot(normal, sub(shifted_center, a)) / denom
            if t <= plane_tol_nm or t >= 1.0 - plane_tol_nm:
                continue
            if t < min_segment_t or t > max_segment_t:
                continue
            point = add(a, scale(sub(b, a), t))
            plane_distance = abs(dot(normal, sub(point, shifted_center)))
            if plane_distance > plane_tol_nm:
                continue
            point_2d = (dot(sub(point, shifted_center), u), dot(sub(point, shifted_center), v))
            if not polygon_contains_2d(point_2d, polygon_2d, edge_tol_nm):
                continue
            radial = math.hypot(point_2d[0], point_2d[1])
            if radial > ring_radius + edge_tol_nm:
                continue
            piercings.append(
                Piercing(
                    bond_id=bond_id,
                    atom_i=atom_i,
                    atom_j=atom_j,
                    ring_name=ring.name,
                    ring_atoms=ring.atoms,
                    point=point,
                    radial_distance_nm=radial,
                    ring_radius_nm=ring_radius,
                    t=t,
                )
            )
    return piercings


def _init_detect_worker(
    coords: dict[int, Vec3],
    indexed_bonds: list[tuple[int, int, int]],
    box: Vec3,
    params: tuple[float, float, float, float, float],
) -> None:
    global _WORKER_COORDS, _WORKER_INDEXED_BONDS, _WORKER_BOX, _WORKER_PARAMS
    _WORKER_COORDS = coords
    _WORKER_INDEXED_BONDS = indexed_bonds
    _WORKER_BOX = box
    _WORKER_PARAMS = params


def _detect_worker_chunk(rings: list[Ring]) -> list[Piercing]:
    if _WORKER_COORDS is None or _WORKER_INDEXED_BONDS is None or _WORKER_BOX is None or _WORKER_PARAMS is None:
        raise RuntimeError("detect worker was not initialized")
    plane_tol_nm, edge_tol_nm, center_filter_nm, min_segment_t, max_segment_t = _WORKER_PARAMS
    return _detect_piercings_for_rings(
        _WORKER_COORDS,
        _WORKER_INDEXED_BONDS,
        rings,
        _WORKER_BOX,
        plane_tol_nm=plane_tol_nm,
        edge_tol_nm=edge_tol_nm,
        center_filter_nm=center_filter_nm,
        min_segment_t=min_segment_t,
        max_segment_t=max_segment_t,
    )


def chunked(items: list[Ring], chunks: int) -> list[list[Ring]]:
    if chunks <= 1 or len(items) <= 1:
        return [items]
    chunk_size = max(1, math.ceil(len(items) / chunks))
    return [items[i : i + chunk_size] for i in range(0, len(items), chunk_size)]


def detect_piercings(
    gro_atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    rings: list[Ring],
    box: Vec3,
    plane_tol_nm: float,
    edge_tol_nm: float,
    center_filter_nm: float,
    min_segment_t: float,
    max_segment_t: float,
    jobs: int = 1,
) -> list[Piercing]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in gro_atoms}
    indexed_bonds = [(bond_id, atom_i, atom_j) for bond_id, (atom_i, atom_j) in enumerate(bonds, 1)]
    if jobs <= 1 or len(rings) <= 1:
        return _detect_piercings_for_rings(
            coords,
            indexed_bonds,
            rings,
            box,
            plane_tol_nm=plane_tol_nm,
            edge_tol_nm=edge_tol_nm,
            center_filter_nm=center_filter_nm,
            min_segment_t=min_segment_t,
            max_segment_t=max_segment_t,
        )
    params = (plane_tol_nm, edge_tol_nm, center_filter_nm, min_segment_t, max_segment_t)
    ring_chunks = chunked(rings, min(jobs, len(rings)))
    with mp.Pool(
        processes=min(jobs, len(ring_chunks)),
        initializer=_init_detect_worker,
        initargs=(coords, indexed_bonds, box, params),
    ) as pool:
        chunk_results = pool.map(_detect_worker_chunk, ring_chunks)
    piercings: list[Piercing] = []
    for result in chunk_results:
        piercings.extend(result)
    return piercings


def filter_bonds(
    gro_atoms: list[GroAtom],
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    box: Vec3,
    scope: str,
    long_bond_nm: float,
    heavy_bonds_only: bool,
) -> list[tuple[int, int]]:
    if scope == "all":
        return bonds
    gro_by_id = {atom.atomid: atom for atom in gro_atoms}
    top_by_id = {atom.atomid: atom for atom in top_atoms}
    selected: list[tuple[int, int]] = []
    for atom_i, atom_j in bonds:
        top_i = top_by_id.get(atom_i)
        top_j = top_by_id.get(atom_j)
        gro_i = gro_by_id.get(atom_i)
        gro_j = gro_by_id.get(atom_j)
        if top_i is None or top_j is None or gro_i is None or gro_j is None:
            continue
        if heavy_bonds_only and (
            is_hydrogen_atom(top_i.atom, top_i.atomtype) or is_hydrogen_atom(top_j.atom, top_j.atomtype)
        ):
            continue
        cross_residue = top_i.resnr != top_j.resnr
        delta = mic_vector((gro_i.x, gro_i.y, gro_i.z), (gro_j.x, gro_j.y, gro_j.z), box)
        long_bond = norm(delta) >= long_bond_nm
        if scope == "cross-residue" and cross_residue:
            selected.append((atom_i, atom_j))
        elif scope == "long" and long_bond:
            selected.append((atom_i, atom_j))
        elif scope == "cross-residue-or-long" and (cross_residue or long_bond):
            selected.append((atom_i, atom_j))
    return selected


def write_piercing_report(path: Path, piercings: list[Piercing]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write(
            "bond_id\tatom_i\tatom_j\tring_name\tring_atoms\t"
            "intersect_x_nm\tintersect_y_nm\tintersect_z_nm\t"
            "radial_distance_A\tring_radius_A\tsegment_t\n"
        )
        for p in piercings:
            out.write(
                f"{p.bond_id}\t{p.atom_i}\t{p.atom_j}\t{p.ring_name}\t"
                f"{','.join(str(v) for v in p.ring_atoms)}\t"
                f"{p.point[0]:.6f}\t{p.point[1]:.6f}\t{p.point[2]:.6f}\t"
                f"{p.radial_distance_nm * 10.0:.6f}\t{p.ring_radius_nm * 10.0:.6f}\t{p.t:.6f}\n"
            )


def build_adjacency(bonds: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for a, b in bonds:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    return adjacency


def local_weights(
    starts: list[int],
    adjacency: dict[int, set[int]],
    excluded: set[int],
    max_depth: int,
) -> dict[int, float]:
    weights_by_depth = {0: 1.0, 1: 0.6, 2: 0.3}
    weights: dict[int, float] = {}
    queue: deque[tuple[int, int]] = deque()
    for atom_id in starts:
        if atom_id not in excluded:
            queue.append((atom_id, 0))
    visited: set[int] = set()
    while queue:
        atom_id, depth = queue.popleft()
        if atom_id in visited or atom_id in excluded or depth > max_depth:
            continue
        visited.add(atom_id)
        weights[atom_id] = max(weights.get(atom_id, 0.0), weights_by_depth.get(depth, 0.15))
        for neighbor in adjacency.get(atom_id, set()):
            queue.append((neighbor, depth + 1))
    return weights


def choose_push_direction(piercing: Piercing, coords: dict[int, Vec3], box: Vec3) -> Vec3 | None:
    ring_points = unwrap_group([coords[atom_id] for atom_id in piercing.ring_atoms], box)
    ring_points = shift_group_near(ring_points, piercing.point, box)
    center = mean(ring_points)
    normal = newell_normal(ring_points)
    if normal is None:
        return None
    radial = sub(piercing.point, center)
    radial = sub(radial, scale(normal, dot(radial, normal)))
    direction = normalize(radial)
    if direction is not None:
        return direction
    a = coords[piercing.atom_i]
    b = add(a, mic_vector(a, coords[piercing.atom_j], box))
    fallback = cross(normal, sub(b, a))
    direction = normalize(fallback)
    if direction is not None:
        return direction
    basis = plane_basis(normal, ring_points)
    if basis is None:
        return None
    return basis[0]


def apply_untangle_step(
    gro_atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    piercings: list[Piercing],
    box: Vec3,
    margin_nm: float,
    max_step_nm: float,
    neighbor_depth: int,
    move_mode: str,
    rigid_resnames: set[str],
) -> tuple[list[GroAtom], dict[str, float | int]]:
    coords = {atom.atomid: (atom.x, atom.y, atom.z) for atom in gro_atoms}
    atom_by_id = {atom.atomid: atom for atom in gro_atoms}
    residue_atoms: dict[tuple[int, str], list[int]] = {}
    for atom in gro_atoms:
        residue_atoms.setdefault((atom.resid, atom.resname), []).append(atom.atomid)
    adjacency = build_adjacency(bonds)
    displacements: dict[int, Vec3] = {}
    applied_events = 0
    max_displacement = 0.0

    for piercing in piercings:
        direction = choose_push_direction(piercing, coords, box)
        if direction is None:
            continue
        target = piercing.ring_radius_nm + margin_nm
        needed = max(target - piercing.radial_distance_nm, margin_nm * 0.5)
        step = min(max_step_nm, needed)
        excluded = set(piercing.ring_atoms)
        weights = local_weights([piercing.atom_i, piercing.atom_j], adjacency, excluded, neighbor_depth)
        if not weights:
            continue
        if move_mode == "bond-residue":
            excluded_residues = {
                (atom_by_id[atom_id].resid, atom_by_id[atom_id].resname)
                for atom_id in excluded
                if atom_id in atom_by_id
            }
            bond_residue_weights: dict[tuple[int, str], float] = {}
            for atom_id in (piercing.atom_i, piercing.atom_j):
                atom = atom_by_id.get(atom_id)
                if atom is None:
                    continue
                residue_key = (atom.resid, atom.resname)
                if residue_key in excluded_residues:
                    continue
                bond_residue_weights[residue_key] = 1.0
            for residue_key, weight in bond_residue_weights.items():
                delta = scale(direction, step * weight)
                for atom_id in residue_atoms[residue_key]:
                    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)
                    max_displacement = max(max_displacement, norm(displacements[atom_id]))
        elif move_mode == "ring-residue":
            ring_residue_weights: dict[tuple[int, str], float] = {}
            for atom_id in piercing.ring_atoms:
                atom = atom_by_id.get(atom_id)
                if atom is None:
                    continue
                ring_residue_weights[(atom.resid, atom.resname)] = 1.0
            for residue_key, weight in ring_residue_weights.items():
                delta = scale(direction, -step * weight)
                for atom_id in residue_atoms[residue_key]:
                    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)
                    max_displacement = max(max_displacement, norm(displacements[atom_id]))
        elif move_mode == "residue":
            excluded_residues = {
                (atom_by_id[atom_id].resid, atom_by_id[atom_id].resname)
                for atom_id in excluded
                if atom_id in atom_by_id
            }
            residue_weights: dict[tuple[int, str], float] = {}
            for atom_id, weight in weights.items():
                atom = atom_by_id[atom_id]
                residue_key = (atom.resid, atom.resname)
                if residue_key in excluded_residues:
                    continue
                residue_weights[residue_key] = max(residue_weights.get(residue_key, 0.0), weight)
            for residue_key, weight in residue_weights.items():
                delta = scale(direction, step * weight)
                for atom_id in residue_atoms[residue_key]:
                    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)
                    max_displacement = max(max_displacement, norm(displacements[atom_id]))
        else:
            excluded_residues = {
                (atom_by_id[atom_id].resid, atom_by_id[atom_id].resname)
                for atom_id in excluded
                if atom_id in atom_by_id
            }
            rigid_weights: dict[tuple[int, str], float] = {}
            for atom_id, weight in weights.items():
                atom = atom_by_id[atom_id]
                residue_key = (atom.resid, atom.resname)
                if atom.resname in rigid_resnames and residue_key not in excluded_residues:
                    rigid_weights[residue_key] = max(rigid_weights.get(residue_key, 0.0), weight)
                    continue
                delta = scale(direction, step * weight)
                displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)
                max_displacement = max(max_displacement, norm(displacements[atom_id]))
            for residue_key, weight in rigid_weights.items():
                delta = scale(direction, step * weight)
                for atom_id in residue_atoms[residue_key]:
                    displacements[atom_id] = add(displacements.get(atom_id, (0.0, 0.0, 0.0)), delta)
                    max_displacement = max(max_displacement, norm(displacements[atom_id]))
        applied_events += 1

    moved_atoms: list[GroAtom] = []
    for atom in gro_atoms:
        delta = displacements.get(atom.atomid, (0.0, 0.0, 0.0))
        moved_atoms.append(
            GroAtom(
                resid=atom.resid,
                resname=atom.resname,
                atomname=atom.atomname,
                atomid=atom.atomid,
                x=wrap_nm(atom.x + delta[0], box[0]),
                y=wrap_nm(atom.y + delta[1], box[1]),
                z=wrap_nm(atom.z + delta[2], box[2]),
            )
        )
    return moved_atoms, {
        "applied_events": applied_events,
        "moved_atoms": len(displacements),
        "max_displacement_A": max_displacement * 10.0,
    }


def detect_command(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    rings = get_rings(args, gro_atoms, top_atoms, bonds)
    candidate_bonds = filter_bonds(
        gro_atoms,
        top_atoms,
        bonds,
        box,
        scope=args.bond_scope,
        long_bond_nm=args.long_bond_a / 10.0,
        heavy_bonds_only=args.heavy_bonds_only,
    )
    piercings = detect_piercings(
        gro_atoms,
        candidate_bonds,
        rings,
        box,
        plane_tol_nm=args.plane_tol_a / 10.0,
        edge_tol_nm=args.edge_tol_a / 10.0,
        center_filter_nm=args.center_filter_a / 10.0,
        min_segment_t=args.min_segment_t,
        max_segment_t=args.max_segment_t,
        jobs=args.jobs,
    )
    write_piercing_report(workdir / args.out, piercings)
    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "ring_count": len(rings),
        "bond_count": len(bonds),
        "candidate_bond_count": len(candidate_bonds),
        "bond_scope": args.bond_scope,
        "long_bond_a": args.long_bond_a,
        "heavy_bonds_only": args.heavy_bonds_only,
        "jobs": args.jobs,
        "min_segment_t": args.min_segment_t,
        "max_segment_t": args.max_segment_t,
        "piercing_count": len(piercings),
        "report": args.out,
        "title": title,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"ring_count={len(rings)} piercing_count={len(piercings)} report={workdir / args.out}")


def untangle_command(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds = parse_topology(workdir / args.top)
    rings = get_rings(args, gro_atoms, top_atoms, bonds)
    cycle_rows = []
    current_atoms = gro_atoms
    final_piercings: list[Piercing] = []
    initial_candidate_bond_count = 0

    for cycle in range(args.max_cycles + 1):
        candidate_bonds = filter_bonds(
            current_atoms,
            top_atoms,
            bonds,
            box,
            scope=args.bond_scope,
            long_bond_nm=args.long_bond_a / 10.0,
            heavy_bonds_only=args.heavy_bonds_only,
        )
        if cycle == 0:
            initial_candidate_bond_count = len(candidate_bonds)
        piercings = detect_piercings(
            current_atoms,
            candidate_bonds,
            rings,
            box,
            plane_tol_nm=args.plane_tol_a / 10.0,
            edge_tol_nm=args.edge_tol_a / 10.0,
            center_filter_nm=args.center_filter_a / 10.0,
            min_segment_t=args.min_segment_t,
            max_segment_t=args.max_segment_t,
            jobs=args.jobs,
        )
        final_piercings = piercings
        write_piercing_report(workdir / f"{args.report_prefix}_cycle_{cycle}.tsv", piercings)
        row: dict[str, float | int | str] = {"cycle": cycle, "piercing_count": len(piercings)}
        if not piercings or cycle == args.max_cycles:
            cycle_rows.append(row)
            break
        current_atoms, step_summary = apply_untangle_step(
            current_atoms,
            bonds,
            piercings,
            box,
            margin_nm=args.margin_a / 10.0,
            max_step_nm=args.max_step_a / 10.0,
            neighbor_depth=args.neighbor_depth,
            move_mode=args.move_mode,
            rigid_resnames=parse_optional_resnames(args.rigid_resnames),
        )
        row.update(step_summary)
        cycle_rows.append(row)
        if args.write_cycles:
            write_gro(workdir / f"{args.out_prefix}_cycle_{cycle + 1}.gro", f"{title} untangle cycle {cycle + 1}", current_atoms, box)

    write_gro(workdir / args.out, f"{title} after geometry untangle", current_atoms, box)
    with (workdir / args.cycles_tsv).open("w", encoding="utf-8") as out:
        out.write("cycle\tpiercing_count\tapplied_events\tmoved_atoms\tmax_displacement_A\n")
        for row in cycle_rows:
            out.write(
                f"{row.get('cycle', '')}\t{row.get('piercing_count', '')}\t"
                f"{row.get('applied_events', 0)}\t{row.get('moved_atoms', 0)}\t"
                f"{float(row.get('max_displacement_A', 0.0)):.6f}\n"
            )
    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "out_gro": args.out,
        "ring_count": len(rings),
        "bond_scope": args.bond_scope,
        "jobs": args.jobs,
        "initial_candidate_bond_count": initial_candidate_bond_count,
        "initial_piercing_count": int(cycle_rows[0]["piercing_count"]) if cycle_rows else 0,
        "final_piercing_count": len(final_piercings),
        "max_cycles": args.max_cycles,
        "cycles_tsv": args.cycles_tsv,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "untangle_complete "
        f"ring_count={len(rings)} initial={summary['initial_piercing_count']} "
        f"final={summary['final_piercing_count']} out={workdir / args.out}"
    )


def add_common_geometry_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", default="conf.gro")
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--rings", default=None, help="JSON ring definitions. If omitted, zero rings are checked.")
    parser.add_argument("--auto-rings", action="store_true", help="Infer 5/6-member heavy-atom rings from same-residue topology bonds.")
    parser.add_argument("--auto-ring-sizes", default="5,6")
    parser.add_argument("--auto-ring-resnames", default=None, help="Comma-separated residue names to include during auto-ring inference.")
    parser.add_argument("--plane-tol-a", type=float, default=0.05)
    parser.add_argument("--edge-tol-a", type=float, default=0.15)
    parser.add_argument("--center-filter-a", type=float, default=20.0)
    parser.add_argument(
        "--bond-scope",
        choices=("all", "cross-residue", "long", "cross-residue-or-long"),
        default="all",
    )
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--heavy-bonds-only", action="store_true", help="Ignore bonds that contain hydrogen atoms.")
    parser.add_argument("--min-segment-t", type=float, default=0.0, help="Ignore intersections before this bond fraction.")
    parser.add_argument("--max-segment-t", type=float, default=1.0, help="Ignore intersections after this bond fraction.")
    parser.add_argument("--jobs", type=int, default=1, help="Number of worker processes for ring-piercing detection.")


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(required=True)

    p_detect = sub.add_parser("detect")
    add_common_geometry_args(p_detect)
    p_detect.add_argument("--out", default="ring_piercing_qc.tsv")
    p_detect.add_argument("--summary", default="ring_piercing_summary.json")
    p_detect.set_defaults(func=detect_command)

    p_untangle = sub.add_parser("untangle")
    add_common_geometry_args(p_untangle)
    p_untangle.add_argument("--out", default="untangled.gro")
    p_untangle.add_argument("--summary", default="geometry_untangle_summary.json")
    p_untangle.add_argument("--cycles-tsv", default="geometry_untangle_cycles.tsv")
    p_untangle.add_argument("--report-prefix", default="ring_piercing_qc")
    p_untangle.add_argument("--out-prefix", default="untangled")
    p_untangle.add_argument("--max-cycles", type=int, default=3)
    p_untangle.add_argument("--margin-a", type=float, default=0.7)
    p_untangle.add_argument("--max-step-a", type=float, default=1.0)
    p_untangle.add_argument("--neighbor-depth", type=int, default=2)
    p_untangle.add_argument("--move-mode", choices=["local", "residue", "ring-residue", "bond-residue"], default="local")
    p_untangle.add_argument("--rigid-resnames", default=None, help="Comma-separated residue names moved as rigid residues in local mode.")
    p_untangle.add_argument("--write-cycles", action="store_true")
    p_untangle.set_defaults(func=untangle_command)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
