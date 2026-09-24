#!/usr/bin/env python3
"""Local orientation and geometric topology QC for post-crosslink structures."""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from bond_length_param_qc import AtomRec, GroAtom, mic_delta, parse_gro, parse_topology

Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class BondRec:
    bond_id: int
    ai: int
    aj: int


def add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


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


def mic_vector(center: Vec3, other: Vec3, box: Vec3) -> Vec3:
    return (
        mic_delta(other[0] - center[0], box[0]),
        mic_delta(other[1] - center[1], box[1]),
        mic_delta(other[2] - center[2], box[2]),
    )


def distance(a: Vec3, b: Vec3, box: Vec3) -> float:
    return norm(mic_vector(a, b, box))


def angle_deg(center: Vec3, a: Vec3, b: Vec3, box: Vec3) -> float | None:
    v1 = mic_vector(center, a, box)
    v2 = mic_vector(center, b, box)
    n1 = norm(v1)
    n2 = norm(v2)
    if n1 < 1e-10 or n2 < 1e-10:
        return None
    return math.degrees(math.acos(max(-1.0, min(1.0, dot(v1, v2) / (n1 * n2)))))


def dihedral_deg(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3, box: Vec3) -> float | None:
    b0 = scale(mic_vector(p1, p0, box), -1.0)
    b1 = mic_vector(p1, p2, box)
    b2 = mic_vector(p2, p3, box)
    b1n = norm(b1)
    if b1n < 1e-10:
        return None
    b1u = scale(b1, 1.0 / b1n)
    v = sub(b0, scale(b1u, dot(b0, b1u)))
    w = sub(b2, scale(b1u, dot(b2, b1u)))
    nv = norm(v)
    nw = norm(w)
    if nv < 1e-10 or nw < 1e-10:
        return None
    x = dot(v, w)
    y = dot(cross(b1u, v), w)
    return math.degrees(math.atan2(y, x))


def atom_label(atoms: dict[int, AtomRec], atom_id: int) -> str:
    atom = atoms[atom_id]
    return f"{atom.residue_id}:{atom.residue}:{atom.atom}:{atom.atom_type}:{atom_id}"


def build_graph(bonds: list[tuple[int, int, float | None, float | None]]) -> tuple[dict[int, set[int]], list[BondRec]]:
    graph: dict[int, set[int]] = defaultdict(set)
    recs: list[BondRec] = []
    for bond_id, (ai, aj, _b0, _kb) in enumerate(bonds, 1):
        graph[ai].add(aj)
        graph[aj].add(ai)
        recs.append(BondRec(bond_id, ai, aj))
    return graph, recs


def segment_distance(p1: Vec3, q1: Vec3, p2: Vec3, q2: Vec3) -> tuple[float, float, float]:
    # Closest distance between 3D segments. Returns distance, s, t.
    # Adapted from the standard clamp-based segment-segment formula.
    u = sub(q1, p1)
    v = sub(q2, p2)
    w = sub(p1, p2)
    a = dot(u, u)
    b = dot(u, v)
    c = dot(v, v)
    d = dot(u, w)
    e = dot(v, w)
    small = 1e-12
    denom = a * c - b * b
    sN: float
    sD = denom
    tN: float
    tD = denom
    if denom < small:
        sN = 0.0
        sD = 1.0
        tN = e
        tD = c
    else:
        sN = b * e - c * d
        tN = a * e - b * d
        if sN < 0.0:
            sN = 0.0
            tN = e
            tD = c
        elif sN > sD:
            sN = sD
            tN = e + b
            tD = c
    if tN < 0.0:
        tN = 0.0
        if -d < 0.0:
            sN = 0.0
        elif -d > a:
            sN = sD
        else:
            sN = -d
            sD = a
    elif tN > tD:
        tN = tD
        if -d + b < 0.0:
            sN = 0.0
        elif -d + b > a:
            sN = sD
        else:
            sN = -d + b
            sD = a
    sc = 0.0 if abs(sN) < small else sN / sD
    tc = 0.0 if abs(tN) < small else tN / tD
    dP = add(w, sub(scale(u, sc), scale(v, tc)))
    return norm(dP), sc, tc


def connected_within_two(graph: dict[int, set[int]], a: int, b: int) -> bool:
    if a == b or b in graph.get(a, set()):
        return True
    return any(b in graph.get(n, set()) for n in graph.get(a, set()))


def cross_residue_orientation_rows(
    gro_atoms: dict[int, GroAtom],
    top_atoms: dict[int, AtomRec],
    graph: dict[int, set[int]],
    bonds: list[BondRec],
    box: Vec3,
    warn_angle_low: float,
    warn_angle_high: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for bond in bonds:
        ai, aj = bond.ai, bond.aj
        if ai not in top_atoms or aj not in top_atoms or ai not in gro_atoms or aj not in gro_atoms:
            continue
        atom_i = top_atoms[ai]
        atom_j = top_atoms[aj]
        if atom_i.residue_id == atom_j.residue_id:
            continue
        angles_i: list[float] = []
        angles_j: list[float] = []
        dihedrals: list[float] = []
        for ni in graph.get(ai, set()) - {aj}:
            theta = angle_deg(gro_atoms[ai].xyz_nm, gro_atoms[ni].xyz_nm, gro_atoms[aj].xyz_nm, box)
            if theta is not None:
                angles_i.append(theta)
        for nj in graph.get(aj, set()) - {ai}:
            theta = angle_deg(gro_atoms[aj].xyz_nm, gro_atoms[ai].xyz_nm, gro_atoms[nj].xyz_nm, box)
            if theta is not None:
                angles_j.append(theta)
        for ni in graph.get(ai, set()) - {aj}:
            for nj in graph.get(aj, set()) - {ai}:
                phi = dihedral_deg(gro_atoms[ni].xyz_nm, gro_atoms[ai].xyz_nm, gro_atoms[aj].xyz_nm, gro_atoms[nj].xyz_nm, box)
                if phi is not None:
                    dihedrals.append(phi)
        all_angles = angles_i + angles_j
        min_angle = min(all_angles) if all_angles else None
        max_angle = max(all_angles) if all_angles else None
        warn = (
            min_angle is not None
            and max_angle is not None
            and (min_angle < warn_angle_low or max_angle > warn_angle_high)
        )
        classification = "crosslink_or_nonadjacent" if abs(atom_i.residue_id - atom_j.residue_id) > 1 else "adjacent_residue"
        rows.append(
            {
                "bond_id": bond.bond_id,
                "atom_i": ai,
                "atom_j": aj,
                "label_i": atom_label(top_atoms, ai),
                "label_j": atom_label(top_atoms, aj),
                "residue_delta": atom_j.residue_id - atom_i.residue_id,
                "classification": classification,
                "distance_a": distance(gro_atoms[ai].xyz_nm, gro_atoms[aj].xyz_nm, box) * 10.0,
                "degree_i": len(graph.get(ai, set())),
                "degree_j": len(graph.get(aj, set())),
                "min_endpoint_angle_deg": "" if min_angle is None else min_angle,
                "max_endpoint_angle_deg": "" if max_angle is None else max_angle,
                "min_abs_dihedral_deg": "" if not dihedrals else min(abs(x) for x in dihedrals),
                "warn_orientation": int(warn),
            }
        )
    rows.sort(key=lambda row: (int(row["warn_orientation"]), row["classification"] == "crosslink_or_nonadjacent"), reverse=True)
    return rows


def sp3_shape_rows(
    gro_atoms: dict[int, GroAtom],
    top_atoms: dict[int, AtomRec],
    graph: dict[int, set[int]],
    box: Vec3,
    warn_angle_low: float,
    warn_angle_high: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for atom_id, neigh in graph.items():
        if len(neigh) != 4 or atom_id not in gro_atoms or atom_id not in top_atoms:
            continue
        angles = []
        for a, b in combinations(sorted(neigh), 2):
            if a not in gro_atoms or b not in gro_atoms:
                continue
            theta = angle_deg(gro_atoms[atom_id].xyz_nm, gro_atoms[a].xyz_nm, gro_atoms[b].xyz_nm, box)
            if theta is not None:
                angles.append(theta)
        if not angles:
            continue
        min_angle = min(angles)
        max_angle = max(angles)
        warn = min_angle < warn_angle_low or max_angle > warn_angle_high
        rows.append(
            {
                "atom": atom_id,
                "label": atom_label(top_atoms, atom_id),
                "min_angle_deg": min_angle,
                "max_angle_deg": max_angle,
                "span_deg": max_angle - min_angle,
                "warn_sp3_shape": int(warn),
            }
        )
    rows.sort(key=lambda row: (int(row["warn_sp3_shape"]), float(row["span_deg"])), reverse=True)
    return rows


def segment_near_crossing_rows(
    gro_atoms: dict[int, GroAtom],
    top_atoms: dict[int, AtomRec],
    graph: dict[int, set[int]],
    bonds: list[BondRec],
    box: Vec3,
    cutoff_a: float,
    interior_min: float,
    interior_max: float,
) -> list[dict[str, object]]:
    cutoff_nm = cutoff_a / 10.0
    cell = max(0.35, cutoff_nm + 0.25)
    bins: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    segs: list[tuple[BondRec, Vec3, Vec3, Vec3]] = []
    for idx, bond in enumerate(bonds):
        if bond.ai not in gro_atoms or bond.aj not in gro_atoms:
            continue
        p = gro_atoms[bond.ai].xyz_nm
        q = add(p, mic_vector(p, gro_atoms[bond.aj].xyz_nm, box))
        mid = scale(add(p, q), 0.5)
        segs.append((bond, p, q, mid))
        key = (math.floor(mid[0] / cell), math.floor(mid[1] / cell), math.floor(mid[2] / cell))
        bins[key].append(idx)
    rows: list[dict[str, object]] = []
    seen_pairs: set[tuple[int, int]] = set()
    for key, idxs in bins.items():
        neighbor_idxs: list[int] = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbor_idxs.extend(bins.get((key[0] + dx, key[1] + dy, key[2] + dz), []))
        for i in idxs:
            b1, p1, q1, m1 = segs[i]
            for j in neighbor_idxs:
                if j <= i:
                    continue
                pair = (i, j)
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                b2, p2, q2, m2 = segs[j]
                if connected_within_two(graph, b1.ai, b2.ai) or connected_within_two(graph, b1.ai, b2.aj):
                    continue
                if connected_within_two(graph, b1.aj, b2.ai) or connected_within_two(graph, b1.aj, b2.aj):
                    continue
                # Fast reject by midpoint distance.
                if norm(sub(m1, m2)) > 0.45:
                    continue
                d, s, t = segment_distance(p1, q1, p2, q2)
                if d <= cutoff_nm and interior_min <= s <= interior_max and interior_min <= t <= interior_max:
                    rows.append(
                        {
                            "bond1_id": b1.bond_id,
                            "bond2_id": b2.bond_id,
                            "bond1": f"{atom_label(top_atoms, b1.ai)}--{atom_label(top_atoms, b1.aj)}",
                            "bond2": f"{atom_label(top_atoms, b2.ai)}--{atom_label(top_atoms, b2.aj)}",
                            "distance_a": d * 10.0,
                            "s": s,
                            "t": t,
                        }
                    )
    rows.sort(key=lambda row: float(row["distance_a"]))
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if rows:
        fields = list(rows[0])
    else:
        fields = ["empty"]
        rows = [{"empty": 1}]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--prefix", default="orientation_topology_qc")
    parser.add_argument("--warn-angle-low", type=float, default=75.0)
    parser.add_argument("--warn-angle-high", type=float, default=145.0)
    parser.add_argument("--segment-crossing-cutoff-a", type=float, default=0.30)
    parser.add_argument("--segment-interior-min", type=float, default=0.08)
    parser.add_argument("--segment-interior-max", type=float, default=0.92)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds_raw = parse_topology(workdir / args.top)
    graph, bonds = build_graph(bonds_raw)

    orient = cross_residue_orientation_rows(
        gro_atoms,
        top_atoms,
        graph,
        bonds,
        box,
        args.warn_angle_low,
        args.warn_angle_high,
    )
    sp3 = sp3_shape_rows(gro_atoms, top_atoms, graph, box, args.warn_angle_low, args.warn_angle_high)
    crossing = segment_near_crossing_rows(
        gro_atoms,
        top_atoms,
        graph,
        bonds,
        box,
        args.segment_crossing_cutoff_a,
        args.segment_interior_min,
        args.segment_interior_max,
    )

    write_csv(workdir / f"{args.prefix}_cross_residue_orientation.csv", orient)
    write_csv(workdir / f"{args.prefix}_sp3_shape.csv", sp3)
    write_csv(workdir / f"{args.prefix}_segment_near_crossings.csv", crossing)
    summary = {
        "source_gro": args.gro,
        "cross_residue_bond_count": len(orient),
        "cross_residue_orientation_warn_count": sum(int(row["warn_orientation"]) for row in orient),
        "crosslink_or_nonadjacent_bond_count": sum(row["classification"] == "crosslink_or_nonadjacent" for row in orient),
        "crosslink_or_nonadjacent_orientation_warn_count": sum(
            int(row["warn_orientation"]) for row in orient if row["classification"] == "crosslink_or_nonadjacent"
        ),
        "sp3_center_count": len(sp3),
        "sp3_shape_warn_count": sum(int(row["warn_sp3_shape"]) for row in sp3),
        "segment_near_crossing_count": len(crossing),
        "segment_crossing_cutoff_a": args.segment_crossing_cutoff_a,
        "worst_orientation": orient[0] if orient else None,
        "worst_sp3_shape": sp3[0] if sp3 else None,
        "worst_segment_crossing": crossing[0] if crossing else None,
    }
    (workdir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
