from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_json
from .copolymer_schema import load_copolymer_schema


@dataclass(frozen=True)
class Link:
    link_id: int
    site_ordinal: int
    cru_index: int
    chain_a: int
    chain_b: int


@dataclass
class PdbAtom:
    serial: int
    name: str
    residue: str
    residue_number: int
    chain: str
    element: str
    xyz: np.ndarray


def plan_links(
    *, chain_count: int, crus_per_chain: int, crosslink_count: int
) -> list[Link]:
    if chain_count < 2 or chain_count % 2:
        raise ValueError("The balanced selector currently requires an even chain count >= 2")
    if crus_per_chain < 5:
        raise ValueError("Each chain requires at least five CRUs for a two-residue terminal margin")
    endpoint_count = 2 * crosslink_count
    if endpoint_count % chain_count:
        raise ValueError(
            "Balanced selection requires 2*crosslink_count to be divisible by chain_count"
        )
    endpoints_per_chain = endpoint_count // chain_count
    if endpoints_per_chain > crus_per_chain - 4:
        raise ValueError("Requested crosslinks exceed CRUs outside the two-residue terminal margins")
    if endpoints_per_chain == 1:
        positions = [crus_per_chain // 2]
    else:
        positions = [
            round(2 + ordinal * ((crus_per_chain - 5) / (endpoints_per_chain - 1)))
            for ordinal in range(endpoints_per_chain)
        ]
    if len(set(positions)) != endpoints_per_chain:
        raise ValueError(f"Branch-position planning produced duplicates: {positions}")
    links: list[Link] = []
    for ordinal, cru_index in enumerate(positions):
        if ordinal % 2 == 0:
            pairs = tuple((chain, chain + 1) for chain in range(0, chain_count, 2))
        else:
            pairs = tuple(
                (chain, (chain + 1) % chain_count)
                for chain in range(1, chain_count, 2)
            )
        for chain_a, chain_b in pairs:
            links.append(
                Link(
                    link_id=len(links),
                    site_ordinal=ordinal,
                    cru_index=cru_index,
                    chain_a=chain_a,
                    chain_b=chain_b,
                )
            )
    if len(links) != crosslink_count:
        raise ValueError(f"Expected {crosslink_count} links, generated {len(links)}")
    return links


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _rotation_from_vectors(source: np.ndarray, target: np.ndarray) -> np.ndarray:
    source = source / np.linalg.norm(source)
    target = target / np.linalg.norm(target)
    cross = np.cross(source, target)
    dot = float(np.clip(np.dot(source, target), -1.0, 1.0))
    if np.linalg.norm(cross) < 1.0e-12:
        if dot > 0:
            return np.eye(3)
        trial = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(source, trial)) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        axis = np.cross(source, trial)
        axis /= np.linalg.norm(axis)
        return 2.0 * np.outer(axis, axis) - np.eye(3)
    skew = np.array(
        [
            [0.0, -cross[2], cross[1]],
            [cross[2], 0.0, -cross[0]],
            [-cross[1], cross[0], 0.0],
        ]
    )
    return np.eye(3) + skew + skew @ skew * ((1.0 - dot) / np.dot(cross, cross))


def _kabsch(source: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    source_center = source.mean(axis=0)
    target_center = target.mean(axis=0)
    covariance = (source - source_center).T @ (target - target_center)
    left, _singular, right_t = np.linalg.svd(covariance)
    rotation = left @ right_t
    if np.linalg.det(rotation) < 0:
        left[:, -1] *= -1
        rotation = left @ right_t
    translation = target_center - source_center @ rotation
    return rotation, translation


def _chemical_key(row: dict[str, str], branching_index: int) -> str:
    prefix = f"{row['element']}_{row['component_instance_id']}_"
    source = row["source_atom"]
    if not source.startswith(prefix):
        raise ValueError(f"Cannot derive chemical key from {source} using {prefix}")
    component = (
        f"CU{branching_index}"
        if row["component_id"] == "branching_residue"
        else row["component_id"]
    )
    return f"{component}_{source[len(prefix):]}"


def _state_templates(package_dir: Path, schema: dict[str, Any]) -> tuple[
    dict[str, list[dict[str, str]]],
    dict[str, dict[str, np.ndarray]],
]:
    ordinary_rows = _read_csv(package_dir / "ordinary_residue_atom_types.csv")
    cross_rows = _read_csv(package_dir / "crosslinked_residue_atom_types.csv")
    rows_by_rtp: dict[str, list[dict[str, str]]] = {
        name: [] for name in schema["rtp_order"]
    }
    for row in ordinary_rows + cross_rows:
        rtp = schema["state_to_rtp"][row["residue_state"]]
        if row["residue_instance_id"] == schema["representative_instance"][rtp]:
            rows_by_rtp[rtp].append(row)

    ordinary_graph = json.loads(
        (package_dir / "ordinary_typing_model_graph.json").read_text(encoding="utf-8")
    )
    cross_graph = json.loads(
        (package_dir / "crosslinked_typing_model_graph.json").read_text(encoding="utf-8")
    )
    coordinate_by_source = {
        node["mol2_name"]: np.array([node["x"], node["y"], node["z"]], dtype=float)
        for node in ordinary_graph["nodes"] + cross_graph["nodes"]
    }

    raw_by_rtp: dict[str, dict[str, np.ndarray]] = {}
    key_by_name: dict[str, dict[str, str]] = {}
    for rtp, rows in rows_by_rtp.items():
        raw_by_rtp[rtp] = {
            row["rtp_atom_name"]: coordinate_by_source[row["source_atom"]]
            for row in rows
        }
        key_by_name[rtp] = {
            row["rtp_atom_name"]: _chemical_key(row, schema["branching_index"])
            for row in rows
        }

    normal_key_coords = {
        key_by_name["CRN"][name]: xyz for name, xyz in raw_by_rtp["CRN"].items()
    }
    normal_heavy_keys = {
        _chemical_key(row, schema["branching_index"])
        for row in rows_by_rtp["CRN"]
        if row["element"] != "H"
    }
    templates: dict[str, dict[str, np.ndarray]] = {"CRN": raw_by_rtp["CRN"]}
    for rtp in ("CRS", "CRE", "CRB"):
        state_key_coords = {
            key_by_name[rtp][name]: xyz for name, xyz in raw_by_rtp[rtp].items()
        }
        common_heavy = sorted(normal_heavy_keys & set(state_key_coords))
        source = np.array([state_key_coords[key] for key in common_heavy])
        target = np.array([normal_key_coords[key] for key in common_heavy])
        rotation, translation = _kabsch(source, target)
        transformed = {
            key: xyz @ rotation + translation for key, xyz in state_key_coords.items()
        }
        templates[rtp] = {
            name: normal_key_coords.get(key_by_name[rtp][name], transformed[key_by_name[rtp][name]])
            for name in raw_by_rtp[rtp]
        }
    templates["XLK"] = raw_by_rtp["XLK"]

    normal = templates["CRN"]
    axis_rotation = _rotation_from_vectors(
        normal[schema["backbone"]["tail_atom"]]
        - normal[schema["backbone"]["head_atom"]],
        np.array([1.0, 0.0, 0.0]),
    )
    origin = normal[schema["backbone"]["head_atom"]].copy()
    for rtp in ("CRS", "CRN", "CRE", "CRB"):
        templates[rtp] = {
            name: axis_rotation @ (xyz - origin) for name, xyz in templates[rtp].items()
        }
    return rows_by_rtp, templates


def _rotate_about_x(xyz: np.ndarray, angle: float) -> np.ndarray:
    cosine, sine = math.cos(angle), math.sin(angle)
    rotation = np.array(
        [[1.0, 0.0, 0.0], [0.0, cosine, -sine], [0.0, sine, cosine]]
    )
    return rotation @ xyz


def _pdb_atom_line(atom: PdbAtom) -> str:
    x, y, z = atom.xyz
    return (
        f"ATOM  {atom.serial:5d} {atom.name:>4s} {atom.residue:>3s} "
        f"{atom.chain:1s}{atom.residue_number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom.element:>2s}"
    )


def _write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def build_copolymer_target(
    package_dir: Path,
    *,
    chain_count: int = 10,
    crus_per_chain: int = 50,
    crosslink_count: int = 100,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    schema = load_copolymer_schema(package_dir, write_audit=True)
    rows_by_rtp, templates = _state_templates(package_dir, schema)
    links = plan_links(
        chain_count=chain_count,
        crus_per_chain=crus_per_chain,
        crosslink_count=crosslink_count,
    )
    selected = {
        (chain, link.cru_index)
        for link in links
        for chain in (link.chain_a, link.chain_b)
    }
    selected_per_chain = {
        chain: sum((chain, cru) in selected for cru in range(crus_per_chain))
        for chain in range(chain_count)
    }
    endpoints_per_chain = 2 * crosslink_count // chain_count
    if set(selected_per_chain.values()) != {endpoints_per_chain}:
        raise ValueError(f"Unbalanced branch endpoints: {selected_per_chain}")

    normal_span = float(
        templates["CRN"][schema["backbone"]["tail_atom"]][0]
        - templates["CRN"][schema["backbone"]["head_atom"]][0]
    )
    residue_step = normal_span + 1.53
    linker_a = schema["special_bonds"][0]["linker_atom"]
    linker_b = schema["special_bonds"][1]["linker_atom"]
    branch_atom = schema["special_bonds"][0]["branch_atom"]
    special_bond_length_a = float(schema["target_distance_A"])
    linker_vector = templates["XLK"][linker_b] - templates["XLK"][linker_a]
    linker_oxygen_distance = float(np.linalg.norm(linker_vector))
    track_neighbor_distance = linker_oxygen_distance + 2 * special_bond_length_a
    track_radius = track_neighbor_distance / (2 * math.sin(math.pi / chain_count))
    track_offsets = [
        np.array(
            [
                0.0,
                track_radius * math.cos(2 * math.pi * chain / chain_count),
                track_radius * math.sin(2 * math.pi * chain / chain_count),
            ]
        )
        for chain in range(chain_count)
    ]

    chain_alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    if chain_count + 1 > len(chain_alphabet):
        raise ValueError("PDB output supports at most 61 polymer chains plus one linker chain")
    chain_ids = tuple(chain_alphabet[:chain_count])
    linker_chain_id = chain_alphabet[chain_count]

    atoms: list[PdbAtom] = []
    branch_serial: dict[tuple[int, int], int] = {}
    branch_xyz: dict[tuple[int, int], np.ndarray] = {}
    residue_rows: list[dict[str, Any]] = []
    serial = 1
    residue_number = 1
    for chain in range(chain_count):
        for cru_index in range(crus_per_chain):
            if cru_index == 0:
                residue = "CRS"
            elif cru_index == crus_per_chain - 1:
                residue = "CRE"
            elif (chain, cru_index) in selected:
                residue = "CRB"
            else:
                residue = "CRN"
            angle = (cru_index % 3) * (2 * math.pi / 3)
            shift = np.array([cru_index * residue_step, 0.0, 0.0]) + track_offsets[chain]
            atom_start = serial
            element_by_name = {
                row["rtp_atom_name"]: row["element"] for row in rows_by_rtp[residue]
            }
            for row in rows_by_rtp[residue]:
                name = row["rtp_atom_name"]
                xyz = _rotate_about_x(templates[residue][name], angle) + shift
                atoms.append(
                    PdbAtom(
                        serial,
                        name,
                        residue,
                        residue_number,
                        chain_ids[chain],
                        element_by_name[name],
                        xyz,
                    )
                )
                if residue == "CRB" and name == branch_atom:
                    branch_serial[(chain, cru_index)] = serial
                    branch_xyz[(chain, cru_index)] = xyz
                serial += 1
            residue_rows.append(
                {
                    "residue_number": residue_number,
                    "chain_index": chain,
                    "chain_id": chain_ids[chain],
                    "cru_index": cru_index,
                    "residue": residue,
                    "atom_start": atom_start,
                    "atom_end": serial - 1,
                    "atom_count": serial - atom_start,
                }
            )
            residue_number += 1

    insertion_rows: list[dict[str, Any]] = []
    linker_residue_rows: list[dict[str, Any]] = []
    for link in links:
        point_a = branch_xyz[(link.chain_a, link.cru_index)]
        point_b = branch_xyz[(link.chain_b, link.cru_index)]
        direction = point_b - point_a
        distance = float(np.linalg.norm(direction))
        unit = direction / distance
        target_ox1 = point_a + special_bond_length_a * unit
        target_ox4 = point_b - special_bond_length_a * unit
        source_ox1 = templates["XLK"][linker_a]
        source_ox4 = templates["XLK"][linker_b]
        rotation = _rotation_from_vectors(
            source_ox4 - source_ox1, target_ox4 - target_ox1
        )
        translation = target_ox1 - rotation @ source_ox1
        atom_start = serial
        endpoint_serials: dict[str, int] = {}
        for row in rows_by_rtp["XLK"]:
            name = row["rtp_atom_name"]
            xyz = rotation @ templates["XLK"][name] + translation
            atoms.append(
                PdbAtom(
                    serial,
                    name,
                    "XLK",
                    residue_number,
                    linker_chain_id,
                    row["element"],
                    xyz,
                )
            )
            if name in {linker_a, linker_b}:
                endpoint_serials[name] = serial
            serial += 1
        linker_residue_rows.append(
            {
                "residue_number": residue_number,
                "link_id": link.link_id,
                "atom_start": atom_start,
                "atom_end": serial - 1,
                "atom_count": serial - atom_start,
            }
        )
        insertion_rows.extend(
            [
                {
                    "link_id": link.link_id,
                    "side": "A",
                    "site_ordinal": link.site_ordinal,
                    "polymer_chain_index": link.chain_a,
                    "polymer_chain_id": chain_ids[link.chain_a],
                    "polymer_cru_index": link.cru_index,
                    "polymer_residue_number": link.chain_a * crus_per_chain
                    + link.cru_index
                    + 1,
                    "polymer_atom_name": branch_atom,
                    "polymer_atom_serial": branch_serial[(link.chain_a, link.cru_index)],
                    "linker_residue_number": residue_number,
                    "linker_atom_name": linker_a,
                    "linker_atom_serial": endpoint_serials[linker_a],
                    "pre_pdb2gmx_distance_A": special_bond_length_a,
                },
                {
                    "link_id": link.link_id,
                    "side": "B",
                    "site_ordinal": link.site_ordinal,
                    "polymer_chain_index": link.chain_b,
                    "polymer_chain_id": chain_ids[link.chain_b],
                    "polymer_cru_index": link.cru_index,
                    "polymer_residue_number": link.chain_b * crus_per_chain
                    + link.cru_index
                    + 1,
                    "polymer_atom_name": branch_atom,
                    "polymer_atom_serial": branch_serial[(link.chain_b, link.cru_index)],
                    "linker_residue_number": residue_number,
                    "linker_atom_name": linker_b,
                    "linker_atom_serial": endpoint_serials[linker_b],
                    "pre_pdb2gmx_distance_A": special_bond_length_a,
                },
            ]
        )
        residue_number += 1

    coordinate_array = np.array([atom.xyz for atom in atoms])
    minimum = coordinate_array.min(axis=0)
    shift = np.array([10.0, 10.0, 10.0]) - minimum
    for atom in atoms:
        atom.xyz += shift
    coordinate_array += shift
    maximum = coordinate_array.max(axis=0)
    box_a = maximum + np.array([10.0, 10.0, 10.0])

    target_label = f"target_{chain_count}x{crus_per_chain}_x{crosslink_count}"
    target_dir = package_dir / target_label
    target_dir.mkdir(parents=True, exist_ok=True)
    pdb_path = target_dir / f"raw_{chain_count}x{crus_per_chain}_x{crosslink_count}.pdb"
    pdb_lines = [
        (
            f"CRYST1{box_a[0]:9.3f}{box_a[1]:9.3f}{box_a[2]:9.3f}"
            "  90.00  90.00  90.00 P 1           1"
        )
    ]
    previous_chain = atoms[0].chain
    previous_serial = 0
    for atom in atoms:
        if atom.chain != previous_chain:
            pdb_lines.append(f"TER   {previous_serial + 1:5d}")
            previous_chain = atom.chain
        pdb_lines.append(_pdb_atom_line(atom))
        previous_serial = atom.serial
    pdb_lines.extend([f"TER   {previous_serial + 1:5d}", "END"])
    pdb_path.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")

    selection_rows = [
        {
            "link_id": link.link_id,
            "site_ordinal": link.site_ordinal,
            "cru_index": link.cru_index,
            "chain_a": link.chain_a,
            "chain_b": link.chain_b,
            "interchain": link.chain_a != link.chain_b,
        }
        for link in links
    ]
    _write_csv(
        package_dir / "crosslink_selection_report.csv",
        selection_rows,
        list(selection_rows[0]),
    )
    _write_csv(
        package_dir / "crosslink_insertion_map.csv",
        insertion_rows,
        list(insertion_rows[0]),
    )
    _write_csv(
        package_dir / "target_residue_inventory.csv",
        residue_rows + linker_residue_rows,
        sorted(set().union(*(row.keys() for row in residue_rows + linker_residue_rows))),
    )

    residue_counts = {
        residue: sum(row["residue"] == residue for row in residue_rows)
        for residue in ("CRS", "CRN", "CRE", "CRB")
    }
    residue_counts["XLK"] = len(linker_residue_rows)
    expected_atom_count = sum(
        residue_counts[residue] * int(schema["expected_atom_counts"][residue])
        for residue in residue_counts
    )
    total_crus = chain_count * crus_per_chain
    ordinary_precursor_count = total_crus - 2 * crosslink_count
    precursor_count = ordinary_precursor_count + crosslink_count
    chain_edges = {
        tuple(sorted((link.chain_a, link.chain_b))) for link in links
    }
    visited = {0}
    changed = True
    while changed:
        changed = False
        for left, right in chain_edges:
            if left in visited and right not in visited:
                visited.add(right)
                changed = True
            if right in visited and left not in visited:
                visited.add(left)
                changed = True
    audit = {
        "created_at": utc_timestamp(),
        "phase": "general_copolymer_raw_structure",
        "success": (
            len(atoms) == expected_atom_count
            and residue_counts
            == {
                "CRS": chain_count,
                "CRN": chain_count * crus_per_chain - 2 * chain_count - 2 * crosslink_count,
                "CRE": chain_count,
                "CRB": 2 * crosslink_count,
                "XLK": crosslink_count,
            }
            and len(insertion_rows) == 2 * crosslink_count
            and all(
                abs(row["pre_pdb2gmx_distance_A"] - special_bond_length_a) < 1.0e-8
                for row in insertion_rows
            )
            and len(visited) == chain_count
        ),
        "raw_pdb": str(pdb_path),
        "atom_count": len(atoms),
        "expected_atom_count": expected_atom_count,
        "polymer_chain_count": chain_count,
        "crus_per_chain": crus_per_chain,
        "total_crus": total_crus,
        "total_cus": total_crus * int(schema["ordered_cu_count"]),
        "crosslinker_count": len(links),
        "composition_metrics": {
            "branch_endpoint_fraction": 2 * crosslink_count / total_crus,
            "ordinary_precursor_equivalent_count": ordinary_precursor_count,
            "difunctional_crosslinker_precursor_count": crosslink_count,
            "precursor_molecule_count": precursor_count,
            "difunctional_crosslinker_precursor_mole_fraction": (
                crosslink_count / precursor_count
            ),
            "interpretation": (
                "For vinyl copolymerization, each difunctional crosslinker contributes "
                "two backbone repeat endpoints while each ordinary monomer contributes one."
            ),
        },
        "special_bond_endpoint_count": len(insertion_rows),
        "selected_endpoints_per_chain": selected_per_chain,
        "residue_counts": residue_counts,
        "expected_residue_counts": {
            "CRS": chain_count,
            "CRN": chain_count * crus_per_chain - 2 * chain_count - 2 * crosslink_count,
            "CRE": chain_count,
            "CRB": 2 * crosslink_count,
            "XLK": crosslink_count,
        },
        "chain_graph_edges": [list(edge) for edge in sorted(chain_edges)],
        "chain_graph_connected": len(visited) == chain_count,
        "linker_oxygen_distance_A": linker_oxygen_distance,
        "track_neighbor_distance_A": track_neighbor_distance,
        "box_A": box_a.tolist(),
        "all_atoms_inside_box": bool(
            np.all(coordinate_array >= 0.0) and np.all(coordinate_array <= box_a)
        ),
        "selection_report": str(package_dir / "crosslink_selection_report.csv"),
        "insertion_map": str(package_dir / "crosslink_insertion_map.csv"),
        "target_label": target_label,
        "target_dir": str(target_dir),
        "raw_pdb": str(pdb_path),
    }
    write_json(package_dir / "packing_audit.json", audit)
    write_json(package_dir / "raw_structure_audit.json", audit)
    return audit
