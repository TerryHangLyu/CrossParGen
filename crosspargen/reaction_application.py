from __future__ import annotations

import csv
import hashlib
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_csv_rows, write_json
from .membrane_builder import (
    _dedup_projected_rows,
    _load_template_coordinates,
    _read_csv,
    _rotation_from_vectors,
    _rtp_canonical_projected_rows,
)
from .v5_balanced_selector import _read_gro
from .periodic_geometry import mic_delta


@dataclass(frozen=True)
class ReactionApplicationConfig:
    chain_count: int
    residues_per_chain: int
    precursor_residue_name: str
    product_residue_name: str
    branch_attachment_atom: str
    crosslinker_template_state: str
    crosslinker_residue_name: str
    expected_crosslinks: int
    linker_arch_height_A: float = 18.0
    system_name: str = "CrossParGen"
    pbc_dimensions: str = "xy"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_rtp_atom_orders(path: Path) -> dict[str, list[str]]:
    section_names = {
        "atoms",
        "bonds",
        "angles",
        "dihedrals",
        "impropers",
        "exclusions",
        "cmap",
    }
    residues: dict[str, list[str]] = {}
    current_residue: str | None = None
    current_section: str | None = None
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            name = line[1:-1].strip()
            lowered = name.lower()
            if lowered in section_names:
                current_section = lowered
            else:
                current_residue = name
                current_section = None
                residues.setdefault(name, [])
            continue
        if current_residue and current_section == "atoms":
            residues[current_residue].append(line.split()[0])
    return residues


def _parse_specbond_endpoints(
    path: Path,
    *,
    branch_residue: str,
    branch_atom: str,
    linker_residue: str,
) -> list[dict[str, Any]]:
    endpoints: list[dict[str, Any]] = []
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 9:
            continue
        if (
            fields[0] == branch_residue
            and fields[1] == branch_atom
            and fields[3] == linker_residue
        ):
            endpoints.append(
                {
                    "branch_residue": fields[0],
                    "branch_atom": fields[1],
                    "linker_residue": fields[3],
                    "linker_atom": fields[4],
                    "reference_distance_A": 10.0 * float(fields[6]),
                    "product_branch_residue": fields[7],
                    "product_linker_residue": fields[8],
                }
            )
    unique: dict[str, dict[str, Any]] = {}
    for endpoint in endpoints:
        unique[endpoint["linker_atom"]] = endpoint
    return list(unique.values())


def _infer_element(atom_name: str) -> str:
    stripped = "".join(character for character in atom_name if character.isalpha())
    if not stripped:
        return "X"
    if stripped.upper().startswith("CL"):
        return "Cl"
    return stripped[0].upper()


def _pdb_atom_line(
    serial: int,
    atom_name: str,
    residue_name: str,
    chain_id: str,
    residue_number: int,
    xyz: np.ndarray,
    element: str,
) -> str:
    return (
        f"ATOM  {serial:5d} {atom_name:>4s} {residue_name:>3s} "
        f"{chain_id:1s}{residue_number:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        f"  1.00  0.00          {element:>2s}"
    )


def _crosslink_arch_direction(
    site_unit: np.ndarray, *, pbc_dimensions: str
) -> np.ndarray:
    if pbc_dimensions == "xy":
        return np.array([0.0, 0.0, 1.0], dtype=float)
    axes = np.eye(3)
    reference = min(axes, key=lambda axis: abs(float(np.dot(axis, site_unit))))
    perpendicular = np.cross(site_unit, reference)
    norm = float(np.linalg.norm(perpendicular))
    if norm <= 1.0e-12:
        raise ValueError("Cannot define a bulk3d linker arch direction")
    return perpendicular / norm


def _residue_blocks(atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    residues: list[dict[str, Any]] = []
    for atom in atoms:
        key = (atom["residue_number"], atom["residue_name"])
        if not residues or residues[-1]["input_key"] != key:
            residues.append(
                {
                    "input_key": key,
                    "residue_number": atom["residue_number"],
                    "residue_name": atom["residue_name"],
                    "atoms": [],
                }
            )
        residues[-1]["atoms"].append(atom)
    return residues


def _template_coordinates(
    source_package: Path,
    linker_state: str,
) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    projected = _rtp_canonical_projected_rows(source_package)
    grouped = _dedup_projected_rows(projected)
    templates = _load_template_coordinates(source_package, grouped)
    if linker_state not in templates:
        raise ValueError(f"No {linker_state} template state in {source_package}")
    element_by_name = {
        row["rtp_atom_name"]: row["element"] for row in grouped[linker_state]
    }
    return templates[linker_state], element_by_name


def apply_reactions(
    *,
    source_gro: Path,
    selected_pairs_csv: Path,
    source_package: Path,
    forcefield_dir: Path,
    output_dir: Path,
    config: ReactionApplicationConfig,
) -> dict[str, Any]:
    source_gro = source_gro.resolve()
    selected_pairs_csv = selected_pairs_csv.resolve()
    source_package = source_package.resolve()
    forcefield_dir = forcefield_dir.resolve()
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    atoms, box_values = _read_gro(source_gro)
    box_A = np.array(box_values, dtype=float)
    residues = _residue_blocks(atoms)
    expected_residues = config.chain_count * config.residues_per_chain
    if len(residues) != expected_residues:
        raise ValueError(f"Expected {expected_residues} residues, found {len(residues)}")

    with selected_pairs_csv.open(encoding="utf-8", newline="") as handle:
        selected_pairs = list(csv.DictReader(handle))
    if len(selected_pairs) != config.expected_crosslinks:
        raise ValueError(
            f"Expected {config.expected_crosslinks} selected pairs, found {len(selected_pairs)}"
        )
    selected_global_indices: set[int] = set()
    for row in selected_pairs:
        selected_global_indices.add(int(row["residue_global_index_a"]))
        selected_global_indices.add(int(row["residue_global_index_b"]))
    if len(selected_global_indices) != 2 * config.expected_crosslinks:
        raise ValueError("Reaction application received duplicate selected endpoints")

    rtp_path = forcefield_dir / "aminoacids.rtp"
    rtp_orders = _parse_rtp_atom_orders(rtp_path)
    precursor_order = rtp_orders.get(config.precursor_residue_name, [])
    product_order = rtp_orders.get(config.product_residue_name, [])
    linker_order = rtp_orders.get(config.crosslinker_residue_name, [])
    if not precursor_order or not product_order or not linker_order:
        raise ValueError("Required precursor/product/linker RTP residue is missing")
    if set(precursor_order) != set(product_order):
        raise ValueError(
            "The current state-conversion path requires precursor and product residues "
            "to have identical atom-name sets"
        )

    specbond_path = forcefield_dir / "specbond.dat"
    endpoint_rules = _parse_specbond_endpoints(
        specbond_path,
        branch_residue=config.product_residue_name,
        branch_atom=config.branch_attachment_atom,
        linker_residue=config.crosslinker_residue_name,
    )
    if len(endpoint_rules) != 2:
        raise ValueError(f"Expected two linker endpoint rules, found {endpoint_rules}")
    endpoint_rules.sort(key=lambda row: row["linker_atom"])
    endpoint_names = [row["linker_atom"] for row in endpoint_rules]
    if len(set(endpoint_names)) != 2:
        raise ValueError("Crosslinker endpoint atom names are not unique")
    reference_distances = [float(row["reference_distance_A"]) for row in endpoint_rules]

    linker_template, linker_elements = _template_coordinates(
        source_package, config.crosslinker_template_state
    )
    if set(linker_template) != set(linker_order):
        missing = sorted(set(linker_order) - set(linker_template))
        extra = sorted(set(linker_template) - set(linker_order))
        raise ValueError(f"Linker template/RTP atom mismatch: missing={missing}, extra={extra}")

    chain_ids = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    if config.chain_count + 1 > len(chain_ids):
        raise ValueError("PDB chain-ID capacity exceeded")
    output_atoms: list[dict[str, Any]] = []
    branch_atoms: dict[int, dict[str, Any]] = {}
    residue_audit_rows: list[dict[str, Any]] = []
    serial = 1
    for global_index, residue in enumerate(residues):
        chain_index, sequence_index = divmod(global_index, config.residues_per_chain)
        selected = global_index in selected_global_indices
        input_residue_name = residue["residue_name"]
        output_residue_name = input_residue_name
        if selected:
            if input_residue_name != config.precursor_residue_name:
                raise ValueError(
                    f"Selected residue {global_index} is {input_residue_name}, expected "
                    f"{config.precursor_residue_name}"
                )
            output_residue_name = config.product_residue_name
        input_atom_names = [atom["atom_name"] for atom in residue["atoms"]]
        if selected and set(input_atom_names) != set(product_order):
            raise ValueError(f"Selected residue {global_index} atom names do not match product RTP")
        for atom in residue["atoms"]:
            record = {
                "serial": serial,
                "atom_name": atom["atom_name"],
                "residue_name": output_residue_name,
                "chain_id": chain_ids[chain_index],
                "chain_index": chain_index,
                "sequence_index": sequence_index,
                "residue_number": global_index + 1,
                "xyz": np.array([atom["x_A"], atom["y_A"], atom["z_A"]]),
                "element": _infer_element(atom["atom_name"]),
            }
            output_atoms.append(record)
            if selected and atom["atom_name"] == config.branch_attachment_atom:
                branch_atoms[global_index] = record
            serial += 1
        residue_audit_rows.append(
            {
                "residue_global_index": global_index,
                "chain_index": chain_index,
                "sequence_index": sequence_index,
                "input_residue_name": input_residue_name,
                "output_residue_name": output_residue_name,
                "selected_branch_state": selected,
            }
        )
    if set(branch_atoms) != selected_global_indices:
        raise ValueError("Not all selected product residues expose the attachment atom")

    source_a = linker_template[endpoint_names[0]]
    source_b = linker_template[endpoint_names[1]]
    source_vector = source_b - source_a
    source_length = float(np.linalg.norm(source_vector))
    if source_length <= 1.0e-12:
        raise ValueError("Crosslinker endpoint coordinates are degenerate")
    source_unit = source_vector / source_length
    source_midpoint = 0.5 * (source_a + source_b)
    linker_chain_id = chain_ids[config.chain_count]
    insertion_rows: list[dict[str, Any]] = []
    linker_residue_rows: list[dict[str, Any]] = []
    all_branch_points = {
        global_index: atom["xyz"] for global_index, atom in branch_atoms.items()
    }

    for link_index, pair in enumerate(selected_pairs):
        global_a = int(pair["residue_global_index_a"])
        global_b = int(pair["residue_global_index_b"])
        branch_a = branch_atoms[global_a]
        branch_b = branch_atoms[global_b]
        point_a = branch_a["xyz"]
        point_b_image = point_a + mic_delta(
            point_a,
            branch_b["xyz"],
            box_A,
            dimensions=config.pbc_dimensions,
        )
        site_vector = point_b_image - point_a
        site_distance = float(np.linalg.norm(site_vector))
        if site_distance <= sum(reference_distances):
            raise ValueError(f"Link {link_index} branch sites are too close: {site_distance:.3f} A")
        site_unit = site_vector / site_distance
        arch_direction = _crosslink_arch_direction(
            site_unit, pbc_dimensions=config.pbc_dimensions
        )
        target_a = point_a + reference_distances[0] * site_unit
        target_b = point_b_image - reference_distances[1] * site_unit
        target_vector = target_b - target_a
        target_length = float(np.linalg.norm(target_vector))
        rotation = _rotation_from_vectors(source_vector, target_vector)
        target_midpoint = 0.5 * (target_a + target_b)
        linker_residue_number = expected_residues + link_index + 1
        linker_atom_serials: dict[str, int] = {}
        for atom_name in linker_order:
            source_xyz = linker_template[atom_name]
            progress = float(np.dot(source_xyz - source_a, source_unit) / source_length)
            rotated = rotation @ (source_xyz - source_midpoint)
            axial_correction = (progress - 0.5) * (target_length - source_length) * site_unit
            xyz = target_midpoint + rotated + axial_correction
            if atom_name not in endpoint_names:
                xyz = xyz + arch_direction * (
                    config.linker_arch_height_A
                    * math.sin(math.pi * np.clip(progress, 0.0, 1.0))
                )
            if atom_name == endpoint_names[0]:
                xyz = target_a.copy()
            elif atom_name == endpoint_names[1]:
                xyz = target_b.copy()
            output_atoms.append(
                {
                    "serial": serial,
                    "atom_name": atom_name,
                    "residue_name": config.crosslinker_residue_name,
                    "chain_id": linker_chain_id,
                    "chain_index": config.chain_count,
                    "sequence_index": link_index,
                    "residue_number": linker_residue_number,
                    "xyz": xyz,
                    "element": linker_elements.get(atom_name, _infer_element(atom_name)),
                }
            )
            linker_atom_serials[atom_name] = serial
            serial += 1
        linker_residue_rows.append(
            {
                "link_id": int(pair["link_id"]),
                "linker_residue_number": linker_residue_number,
                "linker_residue_name": config.crosslinker_residue_name,
                "site_distance_A": round(site_distance, 6),
                "template_endpoint_distance_A": round(source_length, 6),
                "placed_endpoint_distance_A": round(target_length, 6),
                "axial_scale": round(target_length / source_length, 6),
            }
        )
        for side, global_index, branch, endpoint_name, target, reference_distance in (
            ("A", global_a, branch_a, endpoint_names[0], target_a, reference_distances[0]),
            ("B", global_b, branch_b, endpoint_names[1], target_b, reference_distances[1]),
        ):
            mic_distance = float(
                np.linalg.norm(
                    mic_delta(
                        branch["xyz"],
                        target,
                        box_A,
                        dimensions=config.pbc_dimensions,
                    )
                )
            )
            wrong_distances = [
                float(
                    np.linalg.norm(
                        mic_delta(
                            target,
                            point,
                            box_A,
                            dimensions=config.pbc_dimensions,
                        )
                    )
                )
                for other_global, point in all_branch_points.items()
                if other_global != global_index
            ]
            insertion_rows.append(
                {
                    "link_id": int(pair["link_id"]),
                    "side": side,
                    "polymer_chain_index": branch["chain_index"],
                    "polymer_sequence_index": branch["sequence_index"],
                    "polymer_residue_global_index": global_index,
                    "polymer_residue_number": branch["residue_number"],
                    "polymer_residue_name": config.product_residue_name,
                    "polymer_atom_name": config.branch_attachment_atom,
                    "polymer_atom_serial": branch["serial"],
                    "linker_residue_number": linker_residue_number,
                    "linker_residue_name": config.crosslinker_residue_name,
                    "linker_atom_name": endpoint_name,
                    "linker_atom_serial": linker_atom_serials[endpoint_name],
                    "reference_distance_A": round(reference_distance, 6),
                    "placed_mic_distance_A": round(mic_distance, 6),
                    "nearest_wrong_branch_distance_A": round(min(wrong_distances), 6),
                }
            )

    raw_pdb = output_dir / f"system{config.system_name}_v5_selected_raw.pdb"
    pdb_lines = [
        f"CRYST1{box_A[0]:9.3f}{box_A[1]:9.3f}{box_A[2]:9.3f}  90.00  90.00  90.00 P 1           1"
    ]
    previous_chain = output_atoms[0]["chain_id"]
    previous_serial = 0
    for atom in output_atoms:
        if atom["chain_id"] != previous_chain:
            pdb_lines.append(f"TER   {previous_serial + 1:5d}")
            previous_chain = atom["chain_id"]
        pdb_lines.append(
            _pdb_atom_line(
                atom["serial"],
                atom["atom_name"],
                atom["residue_name"],
                atom["chain_id"],
                atom["residue_number"],
                atom["xyz"],
                atom["element"],
            )
        )
        previous_serial = atom["serial"]
    pdb_lines.extend([f"TER   {previous_serial + 1:5d}", "END"])
    raw_pdb.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")

    insertion_csv = output_dir / "crosslink_insertion_map.csv"
    write_csv_rows(insertion_csv, insertion_rows)
    write_csv_rows(output_dir / "reaction_residue_state_changes.csv", residue_audit_rows)
    write_csv_rows(output_dir / "linker_placement_audit.csv", linker_residue_rows)
    max_distance_error = max(
        abs(float(row["placed_mic_distance_A"]) - float(row["reference_distance_A"]))
        for row in insertion_rows
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "metadata_driven_reaction_application",
        "success": (
            len(selected_global_indices) == 2 * config.expected_crosslinks
            and len(linker_residue_rows) == config.expected_crosslinks
            and len(insertion_rows) == 2 * config.expected_crosslinks
            and max_distance_error <= 1.0e-5
        ),
        "source_gro": str(source_gro),
        "source_gro_sha256": _sha256(source_gro),
        "selected_pairs": str(selected_pairs_csv),
        "selected_pairs_sha256": _sha256(selected_pairs_csv),
        "forcefield": str(forcefield_dir),
        "rtp": str(rtp_path),
        "specbond": str(specbond_path),
        "precursor_residue": config.precursor_residue_name,
        "product_residue": config.product_residue_name,
        "branch_attachment_atom": config.branch_attachment_atom,
        "crosslinker_residue": config.crosslinker_residue_name,
        "crosslinker_template_state": config.crosslinker_template_state,
        "crosslinker_endpoint_atoms": endpoint_names,
        "crosslink_count": len(linker_residue_rows),
        "crosslinks": len(linker_residue_rows),
        "state_change_count": len(selected_global_indices),
        "special_bond_endpoint_count": len(insertion_rows),
        "max_endpoint_distance_error_A": max_distance_error,
        "minimum_wrong_branch_distance_A": min(
            float(row["nearest_wrong_branch_distance_A"]) for row in insertion_rows
        ),
        "raw_pdb": str(raw_pdb),
        "crosslink_insertion_map": str(insertion_csv),
        "atom_count": len(output_atoms),
        "polymer_residue_count": expected_residues,
        "linker_residue_count": len(linker_residue_rows),
        "box_A": box_A.tolist(),
        "pbc_dimensions": config.pbc_dimensions,
        "physical_coordinate_policy": (
            "Polymer coordinates are unchanged; branch states are residue renames with identical atom sets; "
            f"whole linker templates are aligned in the {config.pbc_dimensions}-MIC image "
            "with distributed axial adjustment and a perpendicular arch."
        ),
    }
    write_json(output_dir / "reaction_application_audit.json", audit)
    if not audit["success"]:
        raise ValueError("Reaction application failed its hard gates")
    return audit
