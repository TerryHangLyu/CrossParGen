from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


CHAIN_COUNT = 10
DP = 150
CROSSLINK_COUNT = 120
CHAIN_IDS = "ABCDEFGHIJ"
BOND_A = 1.53
PARA_BRIDGE_A = 2 * 1.51 + 2 * 1.40
RING_RADIUS_A = 1.40
X_STEP_A = 1.26
ZIGZAG_A = math.sqrt(BOND_A * BOND_A - X_STEP_A * X_STEP_A) / 2.0
# Calibrated so inward tetrahedral branch sites on adjacent chains leave a
# 2.80 A gap for the para carbon pair X1-X4.
EFFECTIVE_RADIUS_A = 7.40356181006179
BASE_RADIUS_A = EFFECTIVE_RADIUS_A - ZIGZAG_A
BRANCH_SITE_DISTANCE_A = 2.0 * EFFECTIVE_RADIUS_A * math.sin(math.pi / CHAIN_COUNT)


@dataclass(frozen=True)
class Link:
    link_id: int
    chain_a: int
    chain_b: int
    repeat: int


@dataclass
class Atom:
    serial: int
    name: str
    resname: str
    chain: str
    resseq: int
    x: float
    y: float
    z: float
    element: str


def plan_links() -> list[Link]:
    positions_a = [5 + 12 * idx for idx in range(12)]
    positions_b = [11 + 12 * idx for idx in range(12)]
    links: list[Link] = []
    link_id = 1
    for chain_a in range(CHAIN_COUNT):
        chain_b = (chain_a + 1) % CHAIN_COUNT
        positions = positions_a if chain_a % 2 == 0 else positions_b
        for repeat in positions:
            links.append(Link(link_id, chain_a, chain_b, repeat))
            link_id += 1
    if len(links) != CROSSLINK_COUNT:
        raise AssertionError(len(links))
    return links


def _basis(chain_index: int) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    angle = 2.0 * math.pi * chain_index / CHAIN_COUNT
    radial = (0.0, math.cos(angle), math.sin(angle))
    tangent = (0.0, -math.sin(angle), math.cos(angle))
    return radial, tangent


def backbone_coordinate(chain_index: int, carbon_index: int) -> tuple[float, float, float]:
    radial, _tangent = _basis(chain_index)
    radius = BASE_RADIUS_A + (ZIGZAG_A if carbon_index % 2 == 0 else -ZIGZAG_A)
    return (
        5.0 + X_STEP_A * carbon_index,
        15.0 + radius * radial[1],
        15.0 + radius * radial[2],
    )


def _add(v: tuple[float, float, float], w: tuple[float, float, float], scale: float = 1.0) -> tuple[float, float, float]:
    return (v[0] + scale * w[0], v[1] + scale * w[1], v[2] + scale * w[2])


def _sub(v: tuple[float, float, float], w: tuple[float, float, float]) -> tuple[float, float, float]:
    return (v[0] - w[0], v[1] - w[1], v[2] - w[2])


def _scale(v: tuple[float, float, float], scale: float) -> tuple[float, float, float]:
    return (scale * v[0], scale * v[1], scale * v[2])


def _norm(v: tuple[float, float, float]) -> float:
    return math.sqrt(sum(value * value for value in v))


def _unit(v: tuple[float, float, float]) -> tuple[float, float, float]:
    length = _norm(v)
    return tuple(value / length for value in v)  # type: ignore[return-value]


def _cross(v: tuple[float, float, float], w: tuple[float, float, float]) -> tuple[float, float, float]:
    return (v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0])


def _tetrahedral_hydrogens(
    center: tuple[float, float, float],
    heavy_neighbors: list[tuple[float, float, float]],
    bond_length_a: float = 1.09,
) -> list[tuple[float, float, float]]:
    """Place the missing H atoms around an sp3 carbon from its heavy-atom directions."""
    directions = [_unit(_sub(point, center)) for point in heavy_neighbors]
    hydrogen_count = 4 - len(directions)
    tetra_cos = -1.0 / 3.0
    vectors: list[tuple[float, float, float]] = []
    if len(directions) == 1:
        axis = directions[0]
        reference = min(
            ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
            key=lambda candidate: abs(sum(a * b for a, b in zip(axis, candidate))),
        )
        perpendicular_1 = _unit(_cross(axis, reference))
        perpendicular_2 = _unit(_cross(axis, perpendicular_1))
        radial = math.sqrt(1.0 - tetra_cos * tetra_cos)
        for index in range(3):
            phi = 2.0 * math.pi * index / 3.0
            transverse = _add(
                _scale(perpendicular_1, math.cos(phi)),
                _scale(perpendicular_2, math.sin(phi)),
            )
            vectors.append(_add(_scale(axis, tetra_cos), _scale(transverse, radial)))
    elif len(directions) == 2:
        first, second = directions
        bisector = _unit(_add(first, second))
        normal = _unit(_cross(first, second))
        projection = sum(a * b for a, b in zip(bisector, first))
        axial = max(-1.0, min(1.0, tetra_cos / projection))
        transverse = math.sqrt(max(0.0, 1.0 - axial * axial))
        vectors = [
            _add(_scale(bisector, axial), _scale(normal, transverse)),
            _add(_scale(bisector, axial), _scale(normal, -transverse)),
        ]
    elif len(directions) == 3:
        summed = (0.0, 0.0, 0.0)
        for direction in directions:
            summed = _add(summed, direction)
        vectors = [_scale(_unit(summed), -1.0)]
    else:
        raise ValueError(f"Expected 1-3 heavy neighbours for sp3 H placement, got {len(directions)}")
    if len(vectors) != hydrogen_count:
        raise AssertionError((len(vectors), hydrogen_count))
    return [_add(center, vector, bond_length_a) for vector in vectors]


def _residue_name(repeat: int, selected: set[int]) -> str | None:
    if repeat in selected:
        return None
    if repeat == 1:
        return "PEH"
    if repeat == DP:
        return "PET"
    if repeat + 1 in selected:
        return "PEU"
    if repeat - 1 in selected:
        return "PED"
    return "PE"


def _ordinary_atom_coordinates(chain_index: int, repeat: int, resname: str) -> list[tuple[str, str, tuple[float, float, float]]]:
    c1 = backbone_coordinate(chain_index, 2 * (repeat - 1))
    c2 = backbone_coordinate(chain_index, 2 * (repeat - 1) + 1)
    atoms = [("C1", "C", c1), ("C2", "C", c2)]
    c1_heavy = [c2]
    if repeat > 1:
        c1_heavy.append(backbone_coordinate(chain_index, 2 * (repeat - 1) - 1))
    c2_heavy = [c1]
    if repeat < DP:
        c2_heavy.append(backbone_coordinate(chain_index, 2 * (repeat - 1) + 2))
    h1 = _tetrahedral_hydrogens(c1, c1_heavy)
    h2 = _tetrahedral_hydrogens(c2, c2_heavy)
    atoms.extend((f"C1H{idx}", "H", point) for idx, point in enumerate(h1, start=1))
    atoms.extend((f"C2H{idx}", "H", point) for idx, point in enumerate(h2, start=1))
    return atoms


def _pxa_coordinates(link: Link) -> dict[str, tuple[float, float, float]]:
    a1 = backbone_coordinate(link.chain_a, 2 * (link.repeat - 1))
    a2 = backbone_coordinate(link.chain_a, 2 * (link.repeat - 1) + 1)
    b1 = backbone_coordinate(link.chain_b, 2 * (link.repeat - 1))
    b2 = backbone_coordinate(link.chain_b, 2 * (link.repeat - 1) + 1)
    upstream_a = backbone_coordinate(link.chain_a, 2 * (link.repeat - 1) - 1)
    downstream_a = backbone_coordinate(link.chain_a, 2 * (link.repeat - 1) + 2)
    upstream_b = backbone_coordinate(link.chain_b, 2 * (link.repeat - 1) - 1)
    downstream_b = backbone_coordinate(link.chain_b, 2 * (link.repeat - 1) + 2)
    branch_axis = _unit(_sub(b1, a1))
    a_sites = _tetrahedral_hydrogens(a1, [a2, upstream_a], bond_length_a=1.0)
    b_sites = _tetrahedral_hydrogens(b1, [b2, upstream_b], bond_length_a=1.0)
    a_ring_site = max(a_sites, key=lambda point: sum(x * y for x, y in zip(_sub(point, a1), branch_axis)))
    b_ring_site = min(b_sites, key=lambda point: sum(x * y for x, y in zip(_sub(point, b1), branch_axis)))
    a_h_site = next(point for point in a_sites if point is not a_ring_site)
    b_h_site = next(point for point in b_sites if point is not b_ring_site)
    a_ring_direction = _unit(_sub(a_ring_site, a1))
    b_ring_direction = _unit(_sub(b_ring_site, b1))
    ring_endpoint_a = _add(a1, a_ring_direction, 1.51)
    ring_endpoint_b = _add(b1, b_ring_direction, 1.51)
    bridge_axis = _unit(_sub(ring_endpoint_b, ring_endpoint_a))
    if abs(_norm(_sub(ring_endpoint_b, ring_endpoint_a)) - 2.0 * RING_RADIUS_A) > 1.0e-6:
        raise AssertionError("Calibrated para-phenylene endpoint distance drifted")
    x_axis = (1.0, 0.0, 0.0)
    center = _scale(_add(ring_endpoint_a, ring_endpoint_b), 0.5)
    x1 = _add(center, bridge_axis, -RING_RADIUS_A)
    x2 = _add(_add(center, bridge_axis, -0.5 * RING_RADIUS_A), x_axis, math.sqrt(3.0) * RING_RADIUS_A / 2.0)
    x3 = _add(_add(center, bridge_axis, 0.5 * RING_RADIUS_A), x_axis, math.sqrt(3.0) * RING_RADIUS_A / 2.0)
    x4 = _add(center, bridge_axis, RING_RADIUS_A)
    x5 = _add(_add(center, bridge_axis, 0.5 * RING_RADIUS_A), x_axis, -math.sqrt(3.0) * RING_RADIUS_A / 2.0)
    x6 = _add(_add(center, bridge_axis, -0.5 * RING_RADIUS_A), x_axis, -math.sqrt(3.0) * RING_RADIUS_A / 2.0)
    coords = {"A1": a1, "A2": a2, "B1": b1, "B2": b2, "X1": x1, "X2": x2, "X3": x3, "X4": x4, "X5": x5, "X6": x6}
    coords["A1H1"] = _add(a1, _unit(_sub(a_h_site, a1)), 1.09)
    a2_hydrogens = _tetrahedral_hydrogens(a2, [a1, downstream_a])
    coords["A2H1"], coords["A2H2"] = a2_hydrogens
    coords["B1H1"] = _add(b1, _unit(_sub(b_h_site, b1)), 1.09)
    b2_hydrogens = _tetrahedral_hydrogens(b2, [b1, downstream_b])
    coords["B2H1"], coords["B2H2"] = b2_hydrogens
    for idx in (2, 3, 5, 6):
        ring_atom = coords[f"X{idx}"]
        outward = _unit(_sub(ring_atom, center))
        coords[f"X{idx}H1"] = _add(ring_atom, outward, 1.08)
    return coords


def _pdb_atom_line(atom: Atom) -> str:
    return (
        f"ATOM  {atom.serial:5d} {atom.name:^4s} {atom.resname:>3s} {atom.chain:1s}{atom.resseq:4d}    "
        f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}  1.00  0.00          {atom.element:>2s}"
    )


def build_target_structure(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    forcefield_audit = json.loads((package_dir / "forcefield_generation_audit.json").read_text(encoding="utf-8"))
    if not forcefield_audit.get("success"):
        raise ValueError("Force-field generation is not successful")
    links = plan_links()
    selected_by_chain: dict[int, set[int]] = {idx: set() for idx in range(CHAIN_COUNT)}
    for link in links:
        selected_by_chain[link.chain_a].add(link.repeat)
        selected_by_chain[link.chain_b].add(link.repeat)
    if any(len(selected) != 24 for selected in selected_by_chain.values()):
        raise AssertionError({idx: len(selected) for idx, selected in selected_by_chain.items()})

    workdir = package_dir / "target_10x150_x120"
    workdir.mkdir(parents=True, exist_ok=True)
    atoms: list[Atom] = []
    serial = 1
    endpoint_serials: dict[tuple[int, int, str], int] = {}
    for chain_index, chain_id in enumerate(CHAIN_IDS):
        selected = selected_by_chain[chain_index]
        for repeat in range(1, DP + 1):
            resname = _residue_name(repeat, selected)
            if resname is None:
                continue
            for name, element, xyz in _ordinary_atom_coordinates(chain_index, repeat, resname):
                atoms.append(Atom(serial, name, resname, chain_id, repeat, *xyz, element))
                if (resname, name) in {("PEU", "C2"), ("PED", "C1")}:
                    endpoint_serials[(chain_index, repeat, name)] = serial
                serial += 1

    insertion_rows: list[dict[str, Any]] = []
    pxa_order = [
        "A1", "A2", "B1", "B2", "X1", "X2", "X3", "X4", "X5", "X6",
        "A1H1", "A2H1", "A2H2", "B1H1", "B2H1", "B2H2", "X2H1", "X3H1", "X5H1", "X6H1",
    ]
    for link in links:
        coords = _pxa_coordinates(link)
        pxa_serials: dict[str, int] = {}
        for name in pxa_order:
            element = "H" if "H" in name else "C"
            xyz = coords[name]
            atoms.append(Atom(serial, name, "PXA", "X", link.link_id, *xyz, element))
            pxa_serials[name] = serial
            serial += 1
        endpoint_specs = [
            (link.chain_a, link.repeat - 1, "C2", "A1", "upstream_A"),
            (link.chain_a, link.repeat + 1, "C1", "A2", "downstream_A"),
            (link.chain_b, link.repeat - 1, "C2", "B1", "upstream_B"),
            (link.chain_b, link.repeat + 1, "C1", "B2", "downstream_B"),
        ]
        for chain_index, repeat, pe_atom, pxa_atom, role in endpoint_specs:
            left_serial = endpoint_serials[(chain_index, repeat, pe_atom)]
            left_xyz = next(atom for atom in atoms if atom.serial == left_serial)
            distance = _norm(_sub((left_xyz.x, left_xyz.y, left_xyz.z), coords[pxa_atom]))
            insertion_rows.append(
                {
                    "crosslink_id": link.link_id,
                    "endpoint_role": role,
                    "polymer_chain": CHAIN_IDS[chain_index],
                    "polymer_repeat": repeat,
                    "polymer_residue": "PEU" if pe_atom == "C2" else "PED",
                    "polymer_atom": pe_atom,
                    "polymer_pdb_serial": left_serial,
                    "pxa_resseq": link.link_id,
                    "pxa_atom": pxa_atom,
                    "pxa_pdb_serial": pxa_serials[pxa_atom],
                    "initial_distance_A": f"{distance:.6f}",
                }
            )

    pdb = workdir / "raw_pe_aromatic_x120.pdb"
    lines = ["TITLE     XPOLY PE AROMATIC CROSSLINK TARGET", "CRYST1  390.000   30.000   30.000  90.00  90.00  90.00 P 1           1"]
    last_chain = None
    for atom in atoms:
        if last_chain is not None and atom.chain != last_chain:
            lines.append("TER")
        lines.append(_pdb_atom_line(atom))
        last_chain = atom.chain
    lines.extend(["TER", "END"])
    pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")

    selection_rows = []
    for link in links:
        distance = _norm(_sub(
            backbone_coordinate(link.chain_a, 2 * (link.repeat - 1)),
            backbone_coordinate(link.chain_b, 2 * (link.repeat - 1)),
        ))
        selection_rows.append(
            {
                "crosslink_id": link.link_id,
                "chain_a": CHAIN_IDS[link.chain_a],
                "repeat_a": link.repeat,
                "chain_b": CHAIN_IDS[link.chain_b],
                "repeat_b": link.repeat,
                "branch_site_distance_A": f"{distance:.6f}",
            }
        )
    with (package_dir / "crosslink_selection_report.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(selection_rows[0]))
        writer.writeheader()
        writer.writerows(selection_rows)
    with (package_dir / "crosslink_insertion_map.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(insertion_rows[0]))
        writer.writeheader()
        writer.writerows(insertion_rows)

    per_chain = {CHAIN_IDS[idx]: len(selected) for idx, selected in selected_by_chain.items()}
    min_spacing = {
        CHAIN_IDS[idx]: min(b - a for a, b in zip(sorted(selected), sorted(selected)[1:]))
        for idx, selected in selected_by_chain.items()
    }
    selection_audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_crosslink_selection",
        "target": {"chain_count": CHAIN_COUNT, "degree_of_polymerization": DP, "crosslinker_count": CROSSLINK_COUNT},
        "selector": "balanced deterministic adjacent-chain ring arrangement",
        "different_chain_only": True,
        "per_chain_selected_repeat_count": per_chain,
        "minimum_repeat_spacing_per_chain": min_spacing,
        "branch_site_target_distance_A": BRANCH_SITE_DISTANCE_A,
        "crosslink_contour_length_A": PARA_BRIDGE_A,
        "selection_csv": str(package_dir / "crosslink_selection_report.csv"),
        "accepted": len(selection_rows) == CROSSLINK_COUNT and set(per_chain.values()) == {24} and min(min_spacing.values()) >= 6,
    }
    write_json(package_dir / "crosslink_selection_report.json", selection_audit)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_fragment_replacement_build",
        "success": selection_audit["accepted"] and len(insertion_rows) == 4 * CROSSLINK_COUNT,
        "raw_pdb": str(pdb),
        "atom_count": len(atoms),
        "ordinary_residue_count": CHAIN_COUNT * DP - 2 * CROSSLINK_COUNT,
        "crosslinked_residue_count": CROSSLINK_COUNT,
        "original_repeat_slots": CHAIN_COUNT * DP,
        "replaced_repeat_slots": 2 * CROSSLINK_COUNT,
        "special_bond_endpoint_count": len(insertion_rows),
        "box_A": [390.0, 30.0, 30.0],
        "insertion_map": str(package_dir / "crosslink_insertion_map.csv"),
    }
    write_json(workdir / "raw_build_audit.json", audit)
    return audit
