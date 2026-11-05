from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import random
import re
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from scipy.spatial import cKDTree

from .audit import read_json, utc_timestamp, write_json
from .backbone_ports import derive_backbone_interface
from .boss_linear_nitrile_topology import suppress_boss_linear_nitrile_dihedrals
from .copolymer_input import normalize_backbone_component
from .cu_state_forcefield import state_to_gromacs_residue
from .multi_edge_chain import build_multi_edge_chain
from .polymer_architecture import architecture_cu_sequence
from .port_naming import polymer_port_name
from .periodic_geometry import mic_delta, periodic_axes, wrap_coordinates


RTP_SUBSECTIONS = {
    "atoms",
    "bonds",
    "angles",
    "dihedrals",
    "impropers",
    "exclusions",
    "bondedtypes",
}

CHAIN_SOURCE_SCHEMA = "crosspargen.uncrosslinked_chain_source/v2"
INITIAL_PACKING_POLICY_VERSION = "crosspargen_initial_packing_v2"
DEFAULT_INITIAL_PACKING_ATOM_DENSITY_NM3 = 2.5
MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD = 0.55
DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM = 0.25
DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN = 500_000
DEFAULT_PACKING_RANDOM_SEED = 42


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_uncrosslinked_chain_source(package_dir: Path) -> dict[str, Any]:
    """Load a portable, package-local validated chain-source contract."""
    source_dir = package_dir.resolve() / "uncrosslinked_chain_source"
    contract_path = source_dir / "source.json"
    if not contract_path.is_file():
        raise FileNotFoundError(
            "dry2d-build requires package/uncrosslinked_chain_source/source.json; "
            "the deprecated synthetic-coordinate builder is not a valid fallback"
        )
    contract = read_json(contract_path)
    if not contract.get("accepted"):
        raise RuntimeError(f"Uncrosslinked chain-source contract is not accepted: {contract_path}")

    chain_pdb = (source_dir / str(contract.get("chain_pdb", "chain.pdb"))).resolve()
    chain_audit = (source_dir / str(contract.get("chain_audit", "chain.audit.json"))).resolve()
    for path in (chain_pdb, chain_audit):
        if source_dir not in path.parents or not path.is_file():
            raise FileNotFoundError(f"Invalid package-local chain-source path: {path}")

    expected_pdb_hash = str(contract.get("chain_pdb_sha256", ""))
    expected_audit_hash = str(contract.get("chain_audit_sha256", ""))
    actual_pdb_hash = _sha256(chain_pdb)
    actual_audit_hash = _sha256(chain_audit)
    if expected_pdb_hash and expected_pdb_hash != actual_pdb_hash:
        raise RuntimeError(f"Chain PDB hash mismatch: {chain_pdb}")
    if expected_audit_hash and expected_audit_hash != actual_audit_hash:
        raise RuntimeError(f"Chain audit hash mismatch: {chain_audit}")

    chain_audit_payload = read_json(chain_audit)
    if not chain_audit_payload.get("accepted"):
        raise RuntimeError(f"Chain audit is not accepted: {chain_audit}")
    legacy_box_nm = contract.get("box_nm")
    box_provenance = contract.get("box_provenance")
    if legacy_box_nm is None and box_provenance is not None:
        legacy_box_nm = box_provenance.get("legacy_box_nm")
    if box_provenance is None and legacy_box_nm is not None:
        box_provenance = {
            "source": "legacy_unclassified_build_context",
            "geometry_mode": "not_recorded",
            "chain_count": "not_recorded",
            "calculation_method": "not_recorded",
            "usable_as_build_default": False,
            "legacy_box_nm": legacy_box_nm,
        }
    return {
        **contract,
        "contract": str(contract_path),
        "chain_pdb_path": str(chain_pdb),
        "chain_audit_path": str(chain_audit),
        "chain_pdb_sha256": actual_pdb_hash,
        "chain_audit_sha256": actual_audit_hash,
        "chain_audit_payload": chain_audit_payload,
        "box_provenance": box_provenance,
        "legacy_box_nm": legacy_box_nm,
    }


def _select_generated_forcefield(package_dir: Path) -> Path:
    """Select the active generated force field from backend audit evidence."""

    package_dir = package_dir.resolve()
    generated_root = package_dir / "generated_forcefield"
    audit_paths = (
        package_dir / "ligpargen_full/ligpargen_full_audit.json",
        package_dir / "cu_state_gromacs_forcefield_package_audit.json",
    )
    for audit_path in audit_paths:
        if not audit_path.is_file():
            continue
        audit = read_json(audit_path)
        if not audit.get("success") or not audit.get("forcefield_dir"):
            continue
        candidate = generated_root / Path(str(audit["forcefield_dir"])).name
        if candidate.is_dir():
            return candidate.resolve()

    forcefields = sorted(path for path in generated_root.glob("*.ff") if path.is_dir())
    if len(forcefields) != 1:
        raise RuntimeError(
            "Could not select one active generated force field from backend audits; "
            f"found {[path.name for path in forcefields]}"
        )
    return forcefields[0].resolve()


def _read_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        raise ValueError(f"Empty XYZ file: {path}")
    atom_count = int(lines[0].strip())
    atom_lines = lines[2 : 2 + atom_count]
    if len(atom_lines) != atom_count:
        raise ValueError(f"Incomplete XYZ file: {path}")
    elements: list[str] = []
    coordinates: list[list[float]] = []
    for line in atom_lines:
        fields = line.split()
        if len(fields) < 4:
            raise ValueError(f"Invalid XYZ atom line in {path}: {line}")
        elements.append(fields[0])
        coordinates.append([float(value) for value in fields[1:4]])
    return elements, np.asarray(coordinates, dtype=float)


def _optimized_model_geometry_path(package_dir: Path, model_id: str) -> Path:
    """Resolve optimized RESP geometry across supported QM backends."""

    execution_audit = package_dir / "cu_state_qm" / model_id / "model_execution_audit.json"
    if execution_audit.is_file():
        payload = read_json(execution_audit)
        recorded = payload.get("optimized_geometry")
        if recorded:
            candidate = Path(str(recorded)).expanduser()
            if not candidate.is_absolute():
                candidate = execution_audit.parent / candidate
            candidate = candidate.resolve()
            if candidate.is_file():
                return candidate

    legacy = package_dir / "cu_state_resp_models" / f"{model_id}_optfreq.xyz"
    if legacy.is_file():
        return legacy

    raise FileNotFoundError(
        f"No optimized RESP geometry found for {model_id}; checked "
        f"{execution_audit} and {legacy}"
    )


def _model_boundary_side(
    retained_node: dict[str, Any], external_node: dict[str, Any]
) -> str:
    """Identify which polymer side an external model atom represents."""

    external_instance = str(external_node.get("instance_id", ""))
    match = re.search(r"_CAP([12])(?:_|$)", external_instance)
    if match:
        return "left" if match.group(1) == "1" else "right"
    return (
        "left"
        if int(external_node.get("residue_index", 0))
        < int(retained_node.get("residue_index", 0))
        else "right"
    )


def _resolve_state_port_atom_ids(
    graph: dict[str, Any],
    retained_atom_ids: set[str],
    port_local_atom_names: dict[str, str],
) -> dict[str, str]:
    """Resolve CU-local port names to atom ids in one state-specific graph."""

    matches: dict[str, list[str]] = {}
    for node in graph["nodes"]:
        atom_id = str(node["atom_id"])
        if atom_id not in retained_atom_ids:
            continue
        local_name = str(node.get("local_atom_name", ""))
        matches.setdefault(local_name, []).append(atom_id)

    resolved: dict[str, str] = {}
    for side, local_name in port_local_atom_names.items():
        candidates = matches.get(local_name, [])
        if len(candidates) != 1:
            raise ValueError(
                f"State graph has {len(candidates)} retained atoms named "
                f"{local_name!r} for the {side} polymer port"
            )
        resolved[side] = candidates[0]
    if set(resolved) != {"left", "right"}:
        raise ValueError(f"Expected left/right polymer ports, found {sorted(resolved)}")
    return resolved


def _write_polyconf_template(
    path: Path,
    *,
    residue_name: str,
    target_state: str,
    rtp_atom_order: list[str],
    atom_id_to_rtp_name: dict[str, str],
    provenance_rows: list[dict[str, str]],
    graph: dict[str, Any],
    coordinates: np.ndarray,
    elements: list[str],
    port_local_atom_names: dict[str, str],
) -> dict[str, Any]:
    """Write an RTP-ordered PolyConf template from an audited model geometry."""

    provenance_by_id = {str(row["atom_id"]): row for row in provenance_rows}
    node_by_mol2 = {str(node["mol2_name"]): node for node in graph["nodes"]}
    atom_id_by_mol2 = {
        name: str(node["atom_id"]) for name, node in node_by_mol2.items()
    }
    selected_ids = set(atom_id_to_rtp_name)
    if not selected_ids <= set(provenance_by_id):
        raise ValueError(f"Model provenance does not cover {target_state}")

    # Port ids may originate from the NORMAL instance. Transfer their local
    # names to the selected START/NORMAL/END instance.
    resolved_ports = _resolve_state_port_atom_ids(
        graph, selected_ids, port_local_atom_names
    )
    port_atoms = {
        side: atom_id_to_rtp_name[atom_id]
        for side, atom_id in resolved_ports.items()
    }

    graph_edges: set[tuple[str, str]] = set()
    boundary: dict[str, str] = {}
    for edge in graph["edges"]:
        left = atom_id_by_mol2[str(edge["a"])]
        right = atom_id_by_mol2[str(edge["b"])]
        graph_edges.add(tuple(sorted((left, right))))
        if (left in selected_ids) == (right in selected_ids):
            continue
        retained, external = (left, right) if left in selected_ids else (right, left)
        retained_node = next(node for node in graph["nodes"] if str(node["atom_id"]) == retained)
        external_node = next(node for node in graph["nodes"] if str(node["atom_id"]) == external)
        side = _model_boundary_side(retained_node, external_node)
        boundary[side] = external

    role = (
        "starting" if target_state.endswith("_START")
        else "ending" if target_state.endswith("_END")
        else "normal"
    )
    expected_sides = {
        "starting": {"right"},
        "normal": {"left", "right"},
        "ending": {"left"},
    }[role]
    if set(boundary) != expected_sides:
        raise ValueError(
            f"Model boundaries for {target_state} are {sorted(boundary)}, "
            f"expected {sorted(expected_sides)}"
        )

    rtp_name_to_id = {
        name: atom_id for atom_id, name in atom_id_to_rtp_name.items()
    }
    if set(rtp_name_to_id) != set(rtp_atom_order):
        raise ValueError(f"RTP/model atom mismatch for {target_state}")
    ordered: list[tuple[str, str, str]] = []
    for rtp_name in rtp_atom_order:
        atom_id = rtp_name_to_id[rtp_name]
        output_name = (
            "C1" if port_atoms["left"] == rtp_name
            else "C2" if port_atoms["right"] == rtp_name
            else rtp_name
        )
        ordered.append((atom_id, output_name, "real"))
    for side, guide_name in (("right", "Cx"), ("left", "Cy")):
        if side in boundary:
            ordered.append((boundary[side], guide_name, f"{side}_guide"))

    serial_by_id = {
        atom_id: serial
        for serial, (atom_id, _name, _kind) in enumerate(ordered, start=1)
    }
    output = [
        f"COMPND    CrossParGen audited model geometry template for {residue_name}",
        "REMARK    C1/C2 are real ports; Cx/Cy are removable neighboring-CU guides",
    ]
    for serial, (atom_id, atom_name, _kind) in enumerate(ordered, start=1):
        row = provenance_by_id[atom_id]
        atom_index = int(row["atom_index"])
        element = elements[atom_index]
        x, y, z = coordinates[atom_index]
        # A complete oligomer gives adjacent templates exactly parallel guide
        # vectors. PolyConf's rotation routine cannot normalize a zero cross
        # product even though no physical rotation is required. Perturb only
        # the disposable guide atom by 0.01 A; real atom coordinates are intact.
        if _kind.endswith("_guide"):
            z += 0.01
        output.append(
            f"ATOM  {serial:5d} {atom_name:>4s} {residue_name:>3s} A{1:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}"
        )
    included = set(serial_by_id)
    adjacency = {atom_id: set() for atom_id in included}
    for left, right in graph_edges:
        if left in included and right in included:
            adjacency[left].add(right)
            adjacency[right].add(left)
    for atom_id, _name, _kind in ordered:
        neighbors = sorted(serial_by_id[value] for value in adjacency[atom_id])
        if neighbors:
            output.append(
                "CONECT"
                + f"{serial_by_id[atom_id]:5d}"
                + "".join(f"{value:5d}" for value in neighbors)
            )
    output.append("END")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(output) + "\n", encoding="ascii")
    return {
        "target_state": target_state,
        "residue_name": residue_name,
        "template_pdb": str(path.resolve()),
        "template_pdb_sha256": _sha256(path),
        "geometry_source": "audited_complete_neighborhood_model_geometry",
        "real_atom_count": len(rtp_atom_order),
        "guide_atom_count": len(boundary),
        "port_atoms": port_atoms,
        "rtp_atom_order": rtp_atom_order,
        "accepted": True,
    }


def _mature_polyconf_registry() -> tuple[Path, list[dict[str, Any]]]:
    data_root = Path(__file__).resolve().parent / "data" / "mature_polyconf"
    registry_path = data_root / "registry.json"
    registry = read_json(registry_path)
    return data_root, list(registry.get("entries", []))


def _write_mapped_mature_template(
    path: Path,
    *,
    source_template: Path,
    residue_name: str,
    target_state: str,
    rtp_atom_order: list[str],
    atom_id_to_rtp_name: dict[str, str],
    graph: dict[str, Any],
    port_local_atom_names: dict[str, str],
    validation: str,
) -> dict[str, Any]:
    """Project a validated mature-polymer geometry onto a current CU graph."""

    try:
        import networkx as nx
    except ImportError as exc:  # pragma: no cover - PolyConf depends on networkx.
        raise RuntimeError("networkx is required for mature template projection") from exc

    atom_lines, source_edges, _prefix = _pdb_atoms_and_edges(source_template)
    source_atoms = {
        int(line[6:11]): {
            "name": line[12:16].strip(),
            "element": line[76:78].strip()
            or re.sub(r"[^A-Za-z]", "", line[12:16]).strip()[:1],
            "xyz": np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                dtype=float,
            ),
        }
        for line in atom_lines
    }
    guide_serials = {
        serial for serial, atom in source_atoms.items() if atom["name"] in {"Cx", "Cy"}
    }
    source_real = set(source_atoms) - guide_serials

    node_by_mol2 = {str(node["mol2_name"]): node for node in graph["nodes"]}
    retained_ids = {
        str(node["atom_id"])
        for node in graph["nodes"]
        if node["project_role"] == "retained"
    }
    if retained_ids != set(atom_id_to_rtp_name):
        raise ValueError(f"Mature template target atom mismatch for {target_state}")
    port_atom_ids = _resolve_state_port_atom_ids(
        graph, retained_ids, port_local_atom_names
    )

    source_graph = nx.Graph()
    for serial in source_real:
        name = source_atoms[serial]["name"]
        port = "left" if name == "C1" else "right" if name == "C2" else ""
        source_graph.add_node(
            serial,
            element=str(source_atoms[serial]["element"]).upper(),
            port=port,
        )
    for left in source_real:
        for right in source_edges.get(left, set()):
            if right in source_real:
                source_graph.add_edge(left, right)

    target_graph = nx.Graph()
    target_port = {atom_id: side for side, atom_id in port_atom_ids.items()}
    for node in graph["nodes"]:
        atom_id = str(node["atom_id"])
        if atom_id in retained_ids:
            target_graph.add_node(
                atom_id,
                element=str(node["element"]).upper(),
                port=target_port.get(atom_id, ""),
            )
    for edge in graph["edges"]:
        left_node = node_by_mol2[str(edge["a"])]
        right_node = node_by_mol2[str(edge["b"])]
        left = str(left_node["atom_id"])
        right = str(right_node["atom_id"])
        if left in retained_ids and right in retained_ids:
            target_graph.add_edge(left, right)

    matcher = nx.algorithms.isomorphism.GraphMatcher(
        source_graph,
        target_graph,
        node_match=lambda left, right: (
            left["element"] == right["element"] and left["port"] == right["port"]
        ),
    )
    try:
        source_to_target = next(matcher.isomorphisms_iter())
    except StopIteration as exc:
        raise ValueError(
            f"Validated mature template graph does not match {target_state}: {source_template}"
        ) from exc
    target_to_source = {target: source for source, target in source_to_target.items()}
    rtp_name_to_id = {name: atom_id for atom_id, name in atom_id_to_rtp_name.items()}
    if set(rtp_name_to_id) != set(rtp_atom_order):
        raise ValueError(f"Mature template/RTP order mismatch for {target_state}")
    port_atoms = {
        side: atom_id_to_rtp_name[atom_id] for side, atom_id in port_atom_ids.items()
    }

    ordered: list[tuple[int, str, str]] = []
    for rtp_name in rtp_atom_order:
        atom_id = rtp_name_to_id[rtp_name]
        output_name = rtp_name
        if port_atoms["left"] == rtp_name:
            output_name = "C1"
        elif port_atoms["right"] == rtp_name:
            output_name = "C2"
        ordered.append((target_to_source[atom_id], output_name, "real"))
    for guide_name in ("Cx", "Cy"):
        matches = [
            serial for serial in guide_serials if source_atoms[serial]["name"] == guide_name
        ]
        if matches:
            ordered.append((matches[0], guide_name, "guide"))

    new_serial = {source_serial: index for index, (source_serial, _name, _kind) in enumerate(ordered, 1)}
    output = [
        f"COMPND    CrossParGen mature-polymer geometry template for {residue_name}",
        f"REMARK    graph-projected from {source_template.name}; {validation}",
    ]
    for serial, (source_serial, atom_name, _kind) in enumerate(ordered, 1):
        atom = source_atoms[source_serial]
        x, y, z = atom["xyz"]
        output.append(
            f"ATOM  {serial:5d} {atom_name:>4s} {residue_name:>3s} A{1:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom['element']:>2s}"
        )
    for source_serial, _name, _kind in ordered:
        neighbors = sorted(
            new_serial[value]
            for value in source_edges.get(source_serial, set())
            if value in new_serial
        )
        if neighbors:
            output.append(
                "CONECT"
                + f"{new_serial[source_serial]:5d}"
                + "".join(f"{value:5d}" for value in neighbors)
            )
    output.append("END")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(output) + "\n", encoding="ascii")
    return {
        "target_state": target_state,
        "residue_name": residue_name,
        "template_pdb": str(path.resolve()),
        "template_pdb_sha256": _sha256(path),
        "geometry_source": "validated_mature_polymer_template_registry",
        "source_template": str(source_template.resolve()),
        "source_template_sha256": _sha256(source_template),
        "validation": validation,
        "graph_isomorphism_verified": True,
        "real_atom_count": len(rtp_atom_order),
        "guide_atom_count": len(guide_serials),
        "port_atoms": port_atoms,
        "rtp_atom_order": rtp_atom_order,
        "accepted": True,
    }
def materialize_uncrosslinked_chain_source(
    package_dir: Path,
    *,
    system: str,
    cus_per_chain: int,
    box_nm: tuple[float, float, float] = (34.643224, 34.643224, 12.0),
    minimum_interchain_distance_nm: float = 0.25,
    maximum_trials_per_chain: int = 500_000,
    random_seed: int = 42,
) -> dict[str, Any]:
    """Create the package-local PolyConf chain contract required by dry2d-build.

    Template geometry comes from the completed dedicated CU/state RESP models,
    while atom inventory and order come from the active generated RTP.
    """

    package_dir = package_dir.resolve()
    source_dir = package_dir / "uncrosslinked_chain_source"
    contract_path = source_dir / "source.json"
    forcefield = _select_generated_forcefield(package_dir)
    rtp_path = forcefield / "aminoacids.rtp"
    active_rtp_sha256 = _sha256(rtp_path)
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else None
    cached_components = (
        [
            normalize_backbone_component(
                row["input"], component_id=f"CU{row['index']}"
            )
            for row in normalized["ordered_CU"]
        ]
        if normalized is not None
        else []
    )
    cached_interface_widths = {
        derive_backbone_interface(component.port_count).width
        for component in cached_components
    }
    if len(cached_interface_widths) > 1:
        raise ValueError(
            "Chain materialization found incompatible backbone-interface widths: "
            f"{sorted(cached_interface_widths)}"
        )
    requested_interface_width = (
        next(iter(cached_interface_widths)) if cached_interface_widths else None
    )
    if contract_path.is_file():
        try:
            existing = load_uncrosslinked_chain_source(package_dir)
            if (
                int(existing["chain_audit_payload"].get("residue_count", -1))
                == cus_per_chain
                and existing.get("active_forcefield") == forcefield.name
                and existing.get("active_rtp_sha256") == active_rtp_sha256
                and existing.get("physical_ending_cap", "H")
                    == ((normalized or {}).get("physical_caps") or {}).get("ending", {}).get("input", "H")
                and (
                    requested_interface_width is None
                    or int(existing.get("backbone_interface_width", 1))
                    == requested_interface_width
                )
            ):
                return existing
        except (FileNotFoundError, RuntimeError, ValueError, KeyError):
            pass

    resp_audit = read_json(package_dir / "cu_state_resp_fit_audit.json")
    if not resp_audit.get("production_ready"):
        raise RuntimeError("PolyConf source generation requires production-ready CU/state RESP")
    if normalized is None:
        normalized = read_json(normalized_path)
        cached_components = [
            normalize_backbone_component(
                row["input"], component_id=f"CU{row['index']}"
            )
            for row in normalized["ordered_CU"]
        ]
    cu_count = len(normalized["ordered_CU"])
    architecture_sequence = architecture_cu_sequence(normalized)
    if (normalized.get("architecture") or {}).get("mode") == "legacy_single_cru":
        # Legacy --CRU input describes a repeatable CRU, not one immutable
        # finite chain. The build-time DP may therefore be changed as long as
        # it remains an integer multiple of the CRU size.
        architecture_sequence = []
    if architecture_sequence and len(architecture_sequence) != cus_per_chain:
        raise ValueError(
            f"Explicit architecture contains {len(architecture_sequence)} CUs, "
            f"not requested --cus-per-chain {cus_per_chain}"
        )
    if not architecture_sequence and cus_per_chain % cu_count:
        raise ValueError("--cus-per-chain must be an integer multiple of the CRU CU count")

    rtp_orders = read_rtp_atom_order(rtp_path)
    components = cached_components
    interface_widths = {
        derive_backbone_interface(component.port_count).width
        for component in components
    }
    if len(interface_widths) != 1:
        raise ValueError(
            "Chain materialization found incompatible backbone-interface widths: "
            f"{sorted(interface_widths)}"
        )
    interface_width = next(iter(interface_widths))
    if interface_width > 1:
        if normalized.get("polymer_mode") != "ordinary_polymer":
            raise ValueError(
                "multi_edge_backbone_with_crosslinking_not_supported: chain "
                "materialization accepts ordinary polymers only."
            )
        component_sequence = (
            list(architecture_sequence)
            if architecture_sequence
            else [index % cu_count for index in range(cus_per_chain)]
        )
        residue_states = [
            f"CU{component_index}_NORMAL"
            for component_index in component_sequence
        ]
        residue_states[0] = f"CU{component_sequence[0]}_START"
        residue_states[-1] = f"CU{component_sequence[-1]}_END"
        residue_names = [
            state_to_gromacs_residue(state) for state in residue_states
        ]
        source_dir.mkdir(parents=True, exist_ok=True)
        chain_pdb = source_dir / "chain.pdb"
        chain_audit = build_multi_edge_chain(
            components=components,
            component_sequence=component_sequence,
            residue_names=residue_names,
            rtp_atom_orders=rtp_orders,
            output_pdb=chain_pdb,
            random_seed=random_seed,
            ending_cap=str(
                (normalized.get("physical_caps") or {}).get("ending", {}).get("input", "H")
            ),
        )
        chain_audit_path = chain_pdb.with_suffix(".audit.json")
        template_audit_path = source_dir / "template_generation_audit.json"
        template_payload = {
            "accepted": True,
            "phase": "multi_edge_direct_chain_generation",
            "selection_policy": (
                "Multi-edge ordinary backbones are assembled from the mapped "
                "CRU graph and generated RTP atom contract; PolyConf is not used."
            ),
            "rtp": str(rtp_path.resolve()),
            "interface_width": interface_width,
            "templates": [],
        }
        write_json(template_audit_path, template_payload)
        contract = {
            "schema": CHAIN_SOURCE_SCHEMA,
            "accepted": bool(chain_audit.get("accepted")),
            "phase": "package_local_uncrosslinked_chain_source",
            "source_role": "portable_single_chain_geometry",
            "system": system,
            "chain_pdb": chain_pdb.name,
            "chain_audit": chain_audit_path.name,
            "template_audit": template_audit_path.name,
            "chain_pdb_sha256": _sha256(chain_pdb),
            "chain_audit_sha256": _sha256(chain_audit_path),
            "cus_per_chain": cus_per_chain,
            "architecture_mode": (normalized.get("architecture") or {}).get("mode"),
            "residue_sequence": residue_names,
            "chain_generation_context": {
                "legacy_box_nm": list(box_nm),
                "note": (
                    "Retained only as chain-generation context; not a dry2d or "
                    "bulk3d packing default."
                ),
            },
            "box_provenance": {
                "source": "chain_materialization_context",
                "geometry_mode": "single_chain_generation",
                "chain_count": 1,
                "calculation_method": "rdkit_multi_edge_graph_axis_folded_2d_layout",
                "usable_as_build_default": False,
            },
            "geometry_sources": ["rdkit_multi_edge_graph_axis_folded_2d_layout"],
            "active_forcefield": forcefield.name,
            "active_rtp_sha256": active_rtp_sha256,
            "physical_ending_cap": (
                (normalized.get("physical_caps") or {}).get("ending", {}).get("input", "H")
            ),
            "backbone_interface_width": interface_width,
            "geometry_provenance": (
                "The full ordinary-chain graph was assembled from mapped CRU "
                "ports and reconciled against generated RTP atom names/order."
            ),
        }
        write_json(contract_path, contract)
        if not contract["accepted"]:
            raise RuntimeError(
                f"Generated multi-edge chain source was not accepted: {contract_path}"
            )
        return load_uncrosslinked_chain_source(package_dir)

    mature_data_root, mature_registry = _mature_polyconf_registry()

    with (package_dir / "cu_state_residue_charge_table.csv").open(
        encoding="utf-8", newline=""
    ) as handle:
        charge_rows = list(csv.DictReader(handle))
    by_target: dict[str, list[dict[str, str]]] = {}
    for row in charge_rows:
        if row["target_state"].endswith(("_START", "_NORMAL", "_END")):
            by_target.setdefault(row["target_state"], []).append(row)

    source_dir.mkdir(parents=True, exist_ok=True)
    template_dir = source_dir / "templates"
    template_dir.mkdir(parents=True, exist_ok=True)
    template_audits: list[dict[str, Any]] = []
    port_atoms_by_residue: dict[str, dict[str, str]] = {}
    cru_residues: list[str] = []
    required_states: list[str] = []
    for cu_index in range(cu_count):
        state = f"CU{cu_index}_NORMAL"
        required_states.append(state)
        cru_residues.append(state_to_gromacs_residue(state))
    start_cu_index = architecture_sequence[0] if architecture_sequence else 0
    end_cu_index = architecture_sequence[-1] if architecture_sequence else cu_count - 1
    required_states.extend(
        [f"CU{start_cu_index}_START", f"CU{end_cu_index}_END"]
    )

    model_cache: dict[str, tuple[list[dict[str, str]], dict[str, Any], list[str], np.ndarray]] = {}

    def load_model(model_id: str) -> tuple[list[dict[str, str]], dict[str, Any], list[str], np.ndarray]:
        if model_id not in model_cache:
            model_root = package_dir / "cu_state_resp_models" / model_id
            provenance_path = model_root.with_name(model_root.name + "_atom_provenance.csv")
            with provenance_path.open(encoding="utf-8", newline="") as handle:
                provenance = list(csv.DictReader(handle))
            graph = read_json(model_root.with_name(model_root.name + "_graph.json"))
            xyz_path = _optimized_model_geometry_path(package_dir, model_id)
            elements, coordinates = _read_xyz(xyz_path)
            if len(provenance) != len(elements):
                raise ValueError(f"RESP provenance/XYZ atom count mismatch for {model_id}")
            model_cache[model_id] = (provenance, graph, elements, coordinates)
        return model_cache[model_id]

    port_local_atom_names_by_cu: dict[int, dict[str, str]] = {}
    for cu_index in range(cu_count):
        normal_state = f"CU{cu_index}_NORMAL"
        rows = by_target.get(normal_state, [])
        model_ids = {row["model_id"] for row in rows}
        if len(model_ids) != 1:
            raise ValueError(f"Expected one normal RESP model for {normal_state}: {model_ids}")
        _provenance, graph, _elements, _coordinates = load_model(next(iter(model_ids)))
        node_by_mol2 = {node["mol2_name"]: node for node in graph["nodes"]}
        ports: dict[str, str] = {}
        for edge in graph["edges"]:
            left = node_by_mol2[str(edge["a"])]
            right = node_by_mol2[str(edge["b"])]
            if {left["project_role"], right["project_role"]} != {"retained", "resp_cap"}:
                continue
            retained = left if left["project_role"] == "retained" else right
            cap = right if retained is left else left
            match = re.search(r"_CAP([12])$", str(cap["instance_id"]))
            if not match:
                continue
            side = "left" if match.group(1) == "1" else "right"
            ports[side] = str(retained["local_atom_name"])
        if set(ports) != {"left", "right"}:
            # LigParGen-full uses the complete start-normal-end typing model,
            # not RESP-cap models. Recover the two continuation atoms directly
            # from graph edges crossing the retained residue boundary.
            for edge in graph["edges"]:
                left = node_by_mol2[str(edge["a"])]
                right = node_by_mol2[str(edge["b"])]
                if left.get("residue_instance_id") == right.get("residue_instance_id"):
                    continue
                retained = None
                external = None
                if left.get("residue_instance_id") == f"R1_CRU":
                    retained, external = left, right
                elif right.get("residue_instance_id") == f"R1_CRU":
                    retained, external = right, left
                if retained is None:
                    continue
                external_index = int(external.get("residue_index", 0))
                side = "left" if external_index < 2 else "right"
                ports[side] = str(retained["local_atom_name"])
        if set(ports) != {"left", "right"}:
            raise ValueError(f"Could not identify both normal CU ports for {normal_state}")
        port_local_atom_names_by_cu[cu_index] = ports

    for target_state in required_states:
        rows = by_target.get(target_state, [])
        model_ids = {row["model_id"] for row in rows}
        if len(model_ids) != 1:
            raise ValueError(f"Expected one RESP geometry model for {target_state}: {model_ids}")
        model_id = next(iter(model_ids))
        provenance, graph, elements, coordinates = load_model(model_id)
        atom_id_to_rtp_name = {row["atom_id"]: row["rtp_atom_name"] for row in rows}
        cu_index = int(target_state[2:].split("_", 1)[0])
        residue_name = state_to_gromacs_residue(target_state)
        if residue_name not in rtp_orders:
            raise KeyError(f"RTP residue {residue_name} for {target_state} is absent")
        state_role = (
            "starting" if target_state.endswith("_START")
            else "ending" if target_state.endswith("_END")
            else "normal"
        )
        normalized_smiles = normalized["ordered_CU"][cu_index]["normalized"]
        mature_matches = [
            entry
            for entry in mature_registry
            if entry["normalized_cu_smiles"] == normalized_smiles
            and entry["state_role"] == state_role
        ]
        if len(mature_matches) > 1:
            raise ValueError(
                f"Multiple mature geometry templates match {target_state}: {mature_matches}"
            )
        if mature_matches:
            mature = mature_matches[0]
            template_audit = _write_mapped_mature_template(
                template_dir / f"{residue_name}.pdb",
                source_template=mature_data_root / str(mature["template"]),
                residue_name=residue_name,
                target_state=target_state,
                rtp_atom_order=rtp_orders[residue_name],
                atom_id_to_rtp_name=atom_id_to_rtp_name,
                graph=graph,
                port_local_atom_names=port_local_atom_names_by_cu[cu_index],
                validation=str(mature["validation"]),
            )
        else:
            template_audit = _write_polyconf_template(
                template_dir / f"{residue_name}.pdb",
                residue_name=residue_name,
                target_state=target_state,
                rtp_atom_order=rtp_orders[residue_name],
                atom_id_to_rtp_name=atom_id_to_rtp_name,
                provenance_rows=provenance,
                graph=graph,
                coordinates=coordinates,
                elements=elements,
                port_local_atom_names=port_local_atom_names_by_cu[cu_index],
            )
        template_audit["resp_model"] = model_id
        template_audits.append(template_audit)
        port_atoms_by_residue[residue_name] = template_audit["port_atoms"]

    explicit_residue_sequence: tuple[str, ...] = ()
    if architecture_sequence:
        residue_states = [
            f"CU{cu_index}_NORMAL" for cu_index in architecture_sequence
        ]
        residue_states[0] = f"CU{start_cu_index}_START"
        residue_states[-1] = f"CU{end_cu_index}_END"
        explicit_residue_sequence = tuple(
            state_to_gromacs_residue(state) for state in residue_states
        )

    config = DryBuildConfig(
        system=system,
        cru_residues=tuple(cru_residues),
        starting_residue=state_to_gromacs_residue(f"CU{start_cu_index}_START"),
        ending_residue=state_to_gromacs_residue(f"CU{end_cu_index}_END"),
        cu_count_per_chain=cus_per_chain,
        chain_count=1,
        box_nm=box_nm,
        minimum_interchain_distance_nm=minimum_interchain_distance_nm,
        maximum_trials_per_chain=maximum_trials_per_chain,
        random_seed=random_seed,
        residue_sequence_override=explicit_residue_sequence,
    )
    chain_pdb = source_dir / "chain.pdb"
    chain_audit = build_polyconf_chain(
        config=config,
        template_dir=template_dir,
        rtp_path=rtp_path,
        output_pdb=chain_pdb,
        port_atoms_by_residue=port_atoms_by_residue,
    )
    chain_audit_path = chain_pdb.with_suffix(".audit.json")
    template_audit_path = source_dir / "template_generation_audit.json"
    template_payload = {
        "accepted": all(row["accepted"] for row in template_audits),
        "phase": "audited_polyconf_template_generation",
        "selection_policy": (
            "Prefer exact normalized-CU/state-role matches from the validated "
            "mature-polymer registry; otherwise use dedicated CU/state RESP-optimized geometry."
        ),
        "rtp": str(rtp_path.resolve()),
        "templates": template_audits,
    }
    template_audit_path.write_text(
        json.dumps(template_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    geometry_sources = sorted({row["geometry_source"] for row in template_audits})
    contract = {
        "schema": CHAIN_SOURCE_SCHEMA,
        "accepted": bool(chain_audit.get("accepted") and template_payload["accepted"]),
        "phase": "package_local_uncrosslinked_chain_source",
        "source_role": "portable_single_chain_geometry",
        "system": system,
        "chain_pdb": chain_pdb.name,
        "chain_audit": chain_audit_path.name,
        "template_audit": template_audit_path.name,
        "chain_pdb_sha256": _sha256(chain_pdb),
        "chain_audit_sha256": _sha256(chain_audit_path),
        "cus_per_chain": cus_per_chain,
        "architecture_mode": (normalized.get("architecture") or {}).get("mode"),
        "residue_sequence": config.residue_sequence(),
        "chain_generation_context": {
            "legacy_box_nm": list(box_nm),
            "note": (
                "Retained only to reproduce historical PolyConf chain generation; "
                "not a default for dry2d or bulk3d packing."
            ),
        },
        "box_provenance": {
            "source": "chain_materialization_context",
            "geometry_mode": "single_chain_generation",
            "chain_count": 1,
            "calculation_method": "legacy_DryBuildConfig_context",
            "usable_as_build_default": False,
        },
        "geometry_sources": geometry_sources,
        "active_forcefield": forcefield.name,
        "active_rtp_sha256": active_rtp_sha256,
        "backbone_interface_width": 1,
        "geometry_provenance": (
            "Template-level provenance is recorded in template_generation_audit.json. "
            "Exact normalized-CU/state-role matches use graph-projected, validated "
            "mature-polymer templates; unmatched states use dedicated CU/state "
            "RESP-optimized geometries. Cap boundary atoms are removable PolyConf "
            "guide atoms only."
        ),
    }
    contract_path.write_text(
        json.dumps(contract, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if not contract["accepted"]:
        raise RuntimeError(f"Generated chain-source contract was not accepted: {contract_path}")
    return load_uncrosslinked_chain_source(package_dir)


_POLYCONF_TOPOLOGY_PROBE_MDP = """; PolyConf single-chain parameter-completeness probe.
integrator              = steep
emtol                   = 500.0
emstep                  = 0.001
nsteps                  = 0
nstlist                 = 1
cutoff-scheme           = Verlet
rlist                   = 1.0
coulombtype             = Cut-off
rcoulomb                = 1.0
vdwtype                 = Cut-off
rvdw                    = 1.0
pbc                     = xyz
constraints             = none
"""


def _parse_molecule_topology(
    path: Path,
) -> tuple[dict[int, dict[str, Any]], set[tuple[int, int]]]:
    atoms: dict[int, dict[str, Any]] = {}
    bonds: set[tuple[int, int]] = set()
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[] ").lower()
            continue
        fields = line.split()
        if section == "atoms" and len(fields) >= 7:
            try:
                atom_index = int(fields[0])
                residue_index = int(fields[2])
                charge = float(fields[6])
            except ValueError:
                continue
            atoms[atom_index] = {
                "residue_index": residue_index,
                "residue_name": fields[3],
                "atom_name": fields[4],
                "charge": charge,
            }
        elif section == "bonds" and len(fields) >= 2:
            try:
                left, right = int(fields[0]), int(fields[1])
            except ValueError:
                continue
            bonds.add(tuple(sorted((left, right))))
    return atoms, bonds


def _gro_atom_identity(path: Path) -> list[tuple[int, str, str]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atom_count = int(lines[1].strip())
    return [
        (int(line[:5]), line[5:10].strip(), line[10:15].strip())
        for line in lines[2 : 2 + atom_count]
    ]


def run_polyconf_topology_probe(
    package_dir: Path,
    *,
    gmx_executable: str = "gmx",
    system: str | None = None,
    cus_per_chain: int | None = None,
) -> dict[str, Any]:
    """Build one audited PolyConf chain and exercise pdb2gmx plus grompp."""

    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    architecture_sequence = architecture_cu_sequence(normalized)
    if (normalized.get("architecture") or {}).get("mode") == "legacy_single_cru":
        architecture_sequence = []
    derived_cus = len(architecture_sequence)
    requested_cus = int(cus_per_chain or derived_cus)
    if requested_cus < 2:
        raise ValueError("Could not derive a valid CU count for the topology probe")
    if derived_cus and requested_cus != derived_cus:
        raise ValueError(
            f"Explicit architecture contains {derived_cus} CUs, not {requested_cus}"
        )
    chemical_input = read_json(package_dir / "chemical_input_audit.json")
    system_label = system or str(chemical_input.get("name") or package_dir.name)
    source = materialize_uncrosslinked_chain_source(
        package_dir,
        system=system_label,
        cus_per_chain=requested_cus,
    )

    generated_root = package_dir / "generated_forcefield"
    forcefield = _select_generated_forcefield(package_dir)
    work = package_dir / "uncrosslinked_chain_topology_probe"
    work.mkdir(parents=True, exist_ok=True)
    mdp = work / "parameter_check.mdp"
    mdp.write_text(_POLYCONF_TOPOLOGY_PROBE_MDP, encoding="ascii")
    env = dict(os.environ)
    env["GMXLIB"] = str(generated_root.resolve())
    pdb2gmx_command = [
        gmx_executable,
        "pdb2gmx",
        "-f",
        str(Path(source["chain_pdb_path"])),
        "-o",
        "conf.gro",
        "-p",
        "topol.top",
        "-ff",
        forcefield.name.removesuffix(".ff"),
        "-water",
        "none",
        "-merge",
        "all",
    ]
    pdb2gmx_log = work / "pdb2gmx.log"
    with pdb2gmx_log.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            pdb2gmx_command,
            cwd=work,
            env=env,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    pdb2gmx_returncode = completed.returncode

    topology_paths = [work / "topol.top", *sorted(work.glob("topol_*.itp"))]
    linear_nitrile_filter: dict[str, Any] = {
        "applied": False,
        "reason": "not_boss_direct_or_pdb2gmx_failed",
    }
    if pdb2gmx_returncode == 0 and normalized.get("force_field_backend") == "boss-direct":
        linear_nitrile_filter = suppress_boss_linear_nitrile_dihedrals(
            topology_paths, work / "boss_linear_nitrile_torsion_audit.json"
        )
        linear_nitrile_filter["applied"] = True
    parsed = [
        (path, *_parse_molecule_topology(path))
        for path in topology_paths
        if path.is_file()
    ]
    molecule_path, topology_atoms, topology_bonds = max(
        parsed,
        key=lambda row: len(row[1]),
        default=(work / "topol.top", {}, set()),
    )

    ligpargen_gate: dict[str, Any] = {
        "applied": False,
        "accepted": True,
        "reason": "package_is_not_ligpargen_full",
    }
    full_audit_path = package_dir / "ligpargen_full/ligpargen_full_audit.json"
    if pdb2gmx_returncode == 0 and full_audit_path.is_file():
        from .ligpargen_full import enforce_explicit_ligpargen_topology

        try:
            ligpargen_gate = enforce_explicit_ligpargen_topology(
                [path for path, atoms, _bonds in parsed if atoms],
                rtp_path=forcefield / "aminoacids.rtp",
                bonded_path=forcefield / "ffbonded.itp",
                atom_projection_path=(
                    package_dir / "ligpargen_full/crosslinked_atom_projection.csv"
                ),
                audit_path=work / "ligpargen_full_explicit_topology_gate.json",
            )
            ligpargen_gate["applied"] = True
            molecule_path, topology_atoms, topology_bonds = max(
                [
                    (path, *_parse_molecule_topology(path))
                    for path in topology_paths
                    if path.is_file()
                ],
                key=lambda row: len(row[1]),
            )
        except Exception as exc:
            ligpargen_gate = {
                "applied": True,
                "accepted": False,
                "reason": f"{type(exc).__name__}: {exc}",
            }

    chain_atoms, _chain_bonds = _read_pdb(Path(source["chain_pdb_path"]))
    chain_lookup = {
        (int(row["residue_number"]), str(row["name"])): int(row["serial"])
        for row in chain_atoms
    }
    chain_audit = source["chain_audit_payload"]
    junction_rows = chain_audit.get("cross_residue_bonds")
    if junction_rows is None:
        junction_rows = chain_audit.get("junctions", [])
    expected_junctions = {
        tuple(
            sorted(
                (
                    chain_lookup[(int(row["left_residue"]), str(row["left_atom"]))],
                    chain_lookup[(int(row["right_residue"]), str(row["right_atom"]))],
                )
            )
        )
        for row in junction_rows
    }
    interface_width = int(chain_audit.get("interface_width", 1))
    expected_junction_count = interface_width * (requested_cus - 1)
    missing_junctions = sorted(expected_junctions - topology_bonds)
    expected_identity = [
        (int(row["residue_number"]), str(row["residue_name"]), str(row["name"]))
        for row in chain_atoms
    ]
    observed_identity = (
        _gro_atom_identity(work / "conf.gro")
        if (work / "conf.gro").is_file()
        else []
    )
    charge = sum(float(row["charge"]) for row in topology_atoms.values())
    integer_charge = abs(charge - round(charge)) <= 1.0e-6

    boxed_gro = work / "conf_parameter_check.gro"
    editconf_command = [
        gmx_executable,
        "editconf",
        "-f",
        "conf.gro",
        "-o",
        boxed_gro.name,
        "-d",
        "1.2",
        "-bt",
        "cubic",
    ]
    editconf_log = work / "editconf.log"
    editconf_returncode = 99
    if pdb2gmx_returncode == 0 and ligpargen_gate.get("accepted"):
        with editconf_log.open("w", encoding="utf-8") as handle:
            completed = subprocess.run(
                editconf_command,
                cwd=work,
                env=env,
                text=True,
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
        editconf_returncode = completed.returncode
    else:
        editconf_log.write_text(
            "Skipped because pdb2gmx or the LigParGen explicit-topology gate failed.\n",
            encoding="utf-8",
        )

    grompp_command = [
        gmx_executable,
        "grompp",
        "-f",
        mdp.name,
        "-c",
        boxed_gro.name,
        "-p",
        "topol.top",
        "-o",
        "parameter_check.tpr",
        "-po",
        "parameter_check_processed.mdp",
    ]
    grompp_log = work / "grompp.log"
    grompp_returncode = 99
    if editconf_returncode == 0:
        with grompp_log.open("w", encoding="utf-8") as handle:
            completed = subprocess.run(
                grompp_command,
                cwd=work,
                env=env,
                text=True,
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
        grompp_returncode = completed.returncode
    else:
        grompp_log.write_text(
            "Skipped because pdb2gmx or the LigParGen explicit-topology gate failed.\n",
            encoding="utf-8",
        )
    grompp_text = grompp_log.read_text(encoding="utf-8", errors="ignore")
    missing_parameter_message = bool(
        re.search(
            r"No default .*types?|Atomtype .* not found|Unknown bond_atomtype",
            grompp_text,
            re.IGNORECASE,
        )
    )
    accepted = bool(
        source.get("accepted")
        and pdb2gmx_returncode == 0
        and ligpargen_gate.get("accepted")
        and editconf_returncode == 0
        and len(topology_atoms) == len(chain_atoms)
        and observed_identity == expected_identity
        and len(expected_junctions) == expected_junction_count
        and not missing_junctions
        and integer_charge
        and grompp_returncode == 0
        and not missing_parameter_message
        and (work / "parameter_check.tpr").is_file()
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "polyconf_single_chain_pdb2gmx_grompp_probe",
        "accepted": accepted,
        "system": system_label,
        "architecture_mode": (normalized.get("architecture") or {}).get("mode"),
        "cus_per_chain": requested_cus,
        "chain_source": source["contract"],
        "chain_pdb": source["chain_pdb_path"],
        "forcefield": str(forcefield),
        "boss_linear_nitrile_torsion_filter": linear_nitrile_filter,
        "molecule_topology": str(molecule_path),
        "pdb2gmx": {
            "command": pdb2gmx_command,
            "returncode": pdb2gmx_returncode,
            "log": str(pdb2gmx_log),
        },
        "parameter_check_box": {
            "command": editconf_command,
            "returncode": editconf_returncode,
            "log": str(editconf_log),
            "gro": str(boxed_gro),
            "minimum_solute_distance_to_box_nm": 1.2,
        },
        "ligpargen_full_explicit_topology_gate": ligpargen_gate,
        "atom_count": len(topology_atoms),
        "expected_atom_count": len(chain_atoms),
        "atom_and_residue_order_matches": observed_identity == expected_identity,
        "expected_inter_residue_bond_count": len(expected_junctions),
        "backbone_interface_width": interface_width,
        "required_inter_residue_bond_count": expected_junction_count,
        "written_inter_residue_bond_count": len(expected_junctions - set(missing_junctions)),
        "missing_inter_residue_bonds": [list(pair) for pair in missing_junctions],
        "chain_charge": charge,
        "integer_chain_charge": integer_charge,
        "grompp": {
            "command": grompp_command,
            "returncode": grompp_returncode,
            "log": str(grompp_log),
            "missing_parameter_message_found": missing_parameter_message,
            "tpr": str(work / "parameter_check.tpr"),
        },
    }
    write_json(package_dir / "polyconf_topology_probe_audit.json", audit)
    return audit


@dataclass(frozen=True)
class DryBuildConfig:
    system: str
    cru_residues: tuple[str, ...]
    starting_residue: str
    ending_residue: str
    cu_count_per_chain: int = 150
    chain_count: int = 10
    box_nm: tuple[float, float, float] = (34.643224, 34.643224, 12.0)
    minimum_interchain_distance_nm: float = 0.25
    maximum_trials_per_chain: int = 500_000
    random_seed: int = 42
    residue_sequence_override: tuple[str, ...] = ()

    def validate(self) -> None:
        if not self.system:
            raise ValueError("system must not be empty")
        if not self.cru_residues:
            raise ValueError("cru_residues must not be empty")
        if self.cu_count_per_chain < 2:
            raise ValueError("cu_count_per_chain must be at least two")
        if self.residue_sequence_override and len(self.residue_sequence_override) != self.cu_count_per_chain:
            raise ValueError(
                "residue_sequence_override length must equal cu_count_per_chain"
            )
        if not self.residue_sequence_override and self.cu_count_per_chain % len(self.cru_residues):
            raise ValueError(
                "cu_count_per_chain must be an integer multiple of the CRU CU count"
            )
        if self.chain_count < 1:
            raise ValueError("chain_count must be positive")
        if any(length <= 0 for length in self.box_nm):
            raise ValueError("all box lengths must be positive")
        if self.minimum_interchain_distance_nm <= 0:
            raise ValueError("minimum_interchain_distance_nm must be positive")

    def residue_sequence(self) -> list[str]:
        self.validate()
        if self.residue_sequence_override:
            return list(self.residue_sequence_override)
        repeats = self.cu_count_per_chain // len(self.cru_residues)
        sequence = list(self.cru_residues) * repeats
        sequence[0] = self.starting_residue
        sequence[-1] = self.ending_residue
        return sequence

    @classmethod
    def from_json(cls, path: Path) -> "DryBuildConfig":
        data = json.loads(path.read_text(encoding="utf-8"))
        config = cls(
            system=str(data["system"]),
            cru_residues=tuple(str(value) for value in data["cru_residues"]),
            starting_residue=str(data["starting_residue"]),
            ending_residue=str(data["ending_residue"]),
            cu_count_per_chain=int(data.get("cu_count_per_chain", 150)),
            chain_count=int(data.get("chain_count", 10)),
            box_nm=tuple(float(value) for value in data.get("box_nm", (34.643224, 34.643224, 12.0))),
            minimum_interchain_distance_nm=float(
                data.get("minimum_interchain_distance_nm", 0.25)
            ),
            maximum_trials_per_chain=int(data.get("maximum_trials_per_chain", 500_000)),
            random_seed=int(data.get("random_seed", 42)),
            residue_sequence_override=tuple(
                str(value) for value in data.get("residue_sequence_override", [])
            ),
        )
        config.validate()
        return config


def read_rtp_atom_order(path: Path) -> dict[str, list[str]]:
    residues: dict[str, list[str]] = {}
    current: str | None = None
    subsection: str | None = None
    header = re.compile(r"^\[\s*([^\]]+?)\s*\]$")
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        match = header.match(line)
        if match:
            name = match.group(1).strip()
            if name in RTP_SUBSECTIONS:
                subsection = name
            else:
                current = name
                subsection = None
                residues.setdefault(name, [])
            continue
        if current and subsection == "atoms" and line and not line.startswith(";"):
            residues[current].append(line.split()[0])
    return residues


def _pdb_atoms_and_edges(path: Path) -> tuple[list[str], dict[int, set[int]], list[str]]:
    atom_lines: list[str] = []
    edges: dict[int, set[int]] = {}
    prefix: list[str] = []
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atom_lines.append(line)
            edges.setdefault(int(line[6:11]), set())
        elif line.startswith("CONECT"):
            values = [int(value) for value in line.split()[1:]]
            if values:
                edges.setdefault(values[0], set()).update(values[1:])
                for other in values[1:]:
                    edges.setdefault(other, set()).add(values[0])
        elif line != "END":
            prefix.append(line)
    return atom_lines, edges, prefix


def reorder_polyconf_template(
    source: Path,
    destination: Path,
    *,
    residue_name: str,
    rtp_atom_order: Iterable[str],
) -> dict[str, Any]:
    atom_lines, edges, prefix = _pdb_atoms_and_edges(source)
    by_name = {line[12:16].strip(): line for line in atom_lines}
    if len(by_name) != len(atom_lines):
        raise ValueError(f"Duplicate atom name in PolyConf template {source}")

    expected_aliases = []
    for atom_name in rtp_atom_order:
        if atom_name.endswith("PL"):
            expected_aliases.append("C1")
        elif atom_name.endswith("PR"):
            expected_aliases.append("C2")
        else:
            expected_aliases.append(atom_name)
    real_names = set(by_name) - {"Cx", "Cy"}
    if set(expected_aliases) != real_names:
        raise ValueError(
            f"Template/RTP atom mismatch for {residue_name}: "
            f"missing={sorted(set(expected_aliases) - real_names)}, "
            f"extra={sorted(real_names - set(expected_aliases))}"
        )

    ordered_names = expected_aliases + [name for name in ("Cx", "Cy") if name in by_name]
    old_to_new = {
        int(by_name[name][6:11]): index for index, name in enumerate(ordered_names, start=1)
    }
    output = [*prefix]
    for new_serial, name in enumerate(ordered_names, start=1):
        line = by_name[name]
        output.append(line[:6] + f"{new_serial:5d}" + line[11:])
    for name in ordered_names:
        old_serial = int(by_name[name][6:11])
        new_serial = old_to_new[old_serial]
        neighbors = sorted(old_to_new[value] for value in edges.get(old_serial, set()))
        if neighbors:
            output.append("CONECT" + f"{new_serial:5d}" + "".join(f"{value:5d}" for value in neighbors))
    output.append("END")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text("\n".join(output) + "\n", encoding="ascii")
    return {
        "source": str(source.resolve()),
        "destination": str(destination.resolve()),
        "residue_name": residue_name,
        "real_atom_count": len(expected_aliases),
        "guide_atom_count": len(ordered_names) - len(expected_aliases),
        "real_atom_order_matches_rtp": True,
    }


def prepare_ordered_templates(
    *, source_template_dir: Path, rtp_path: Path, output_dir: Path, residue_names: Iterable[str]
) -> dict[str, Any]:
    orders = read_rtp_atom_order(rtp_path)
    rows = []
    for residue_name in sorted(set(residue_names)):
        if residue_name not in orders:
            raise KeyError(f"RTP residue {residue_name} is absent from {rtp_path}")
        rows.append(
            reorder_polyconf_template(
                source_template_dir / f"{residue_name}.pdb",
                output_dir / f"{residue_name}.pdb",
                residue_name=residue_name,
                rtp_atom_order=orders[residue_name],
            )
        )
    audit = {
        "accepted": all(row["real_atom_order_matches_rtp"] for row in rows),
        "rtp": str(rtp_path.resolve()),
        "source_template_dir": str(source_template_dir.resolve()),
        "output_template_dir": str(output_dir.resolve()),
        "templates": rows,
    }
    (output_dir.parent / "ordered_template_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return audit


def prepare_manifest_ordered_templates(
    *,
    template_manifest: Path,
    rtp_path: Path,
    output_dir: Path,
    residue_names: Iterable[str],
) -> dict[str, Any]:
    """Adapt validated construction geometries to a newly generated RTP snapshot.

    The manifest maps stable source-atom identities onto RTP atom names. This lets
    equivalent CU states share geometry without assuming that PDB and RTP rows have
    the same order.
    """
    manifest = json.loads(template_manifest.read_text(encoding="utf-8"))
    mapping_path = Path(manifest["atom_name_mapping_csv"])
    with mapping_path.open(encoding="utf-8", newline="") as handle:
        mapping_rows = list(csv.DictReader(handle))
    template_rows = {row["template_name"]: row for row in manifest["templates"]}
    rtp_orders = read_rtp_atom_order(rtp_path)
    output_dir.mkdir(parents=True, exist_ok=True)

    state_rows: list[dict[str, Any]] = []
    port_atoms_by_residue: dict[str, dict[str, str]] = {}
    for residue_name in sorted(set(residue_names)):
        if residue_name not in rtp_orders:
            raise KeyError(f"RTP residue {residue_name} is absent from {rtp_path}")
        template_name = manifest["rtp_state_to_template"][residue_name]
        template = template_rows[template_name]
        source = Path(template["template_pdb"])
        atom_lines, edges, prefix = _pdb_atoms_and_edges(source)
        source_by_name = {line[12:16].strip(): line for line in atom_lines}
        if len(source_by_name) != len(atom_lines):
            raise ValueError(f"Duplicate atom name in construction template {source}")

        rows = [
            row
            for row in mapping_rows
            if row["template_name"] == template_name
            and row["rtp_state"] == residue_name
            and row["final_rtp_atom_name"]
        ]
        by_final_name = {row["final_rtp_atom_name"]: row for row in rows}
        expected_order = rtp_orders[residue_name]
        if set(by_final_name) != set(expected_order):
            raise ValueError(
                f"Manifest/RTP atom mismatch for {residue_name}: "
                f"missing={sorted(set(expected_order) - set(by_final_name))}, "
                f"extra={sorted(set(by_final_name) - set(expected_order))}"
            )

        ordered: list[tuple[str, str]] = []
        ports: dict[str, str] = {}
        for final_name in expected_order:
            row = by_final_name[final_name]
            role = row["role"]
            if role == "left_real_attachment":
                output_name = "C1"
                ports["left"] = final_name
            elif role == "right_real_attachment":
                output_name = "C2"
                ports["right"] = final_name
            else:
                output_name = final_name
            ordered.append((row["polyconf_atom_name"], output_name))
        for dummy_name in ("Cx", "Cy"):
            if dummy_name in source_by_name:
                ordered.append((dummy_name, dummy_name))
        if set(ports) != {"left", "right"}:
            raise ValueError(f"Manifest does not define both ports for {residue_name}")

        old_to_new = {
            int(source_by_name[source_name][6:11]): serial
            for serial, (source_name, _output_name) in enumerate(ordered, start=1)
        }
        output = [*prefix]
        for serial, (source_name, output_name) in enumerate(ordered, start=1):
            line = source_by_name[source_name]
            line = line[:6] + f"{serial:5d}" + line[11:12] + f"{output_name:>4s}" + line[16:17] + f"{residue_name:>3s}" + line[20:]
            output.append(line)
        for source_name, _output_name in ordered:
            old_serial = int(source_by_name[source_name][6:11])
            neighbors = sorted(
                old_to_new[value]
                for value in edges.get(old_serial, set())
                if value in old_to_new
            )
            if neighbors:
                output.append(
                    "CONECT"
                    + f"{old_to_new[old_serial]:5d}"
                    + "".join(f"{value:5d}" for value in neighbors)
                )
        output.append("END")
        destination = output_dir / f"{residue_name}.pdb"
        destination.write_text("\n".join(output) + "\n", encoding="ascii")
        port_atoms_by_residue[residue_name] = ports
        state_rows.append(
            {
                "residue_name": residue_name,
                "construction_template": template_name,
                "source": str(source.resolve()),
                "destination": str(destination.resolve()),
                "real_atom_count": len(expected_order),
                "left_port_atom": ports["left"],
                "right_port_atom": ports["right"],
                "rtp_atom_set_matches": True,
                "template_real_atom_order_matches_rtp": True,
            }
        )

    audit = {
        "accepted": True,
        "mode": "manifest_atom_identity_mapping",
        "coordinate_geometry_only": True,
        "forcefield_or_charge_reused_from_manifest": False,
        "template_manifest": str(template_manifest.resolve()),
        "rtp": str(rtp_path.resolve()),
        "output_template_dir": str(output_dir.resolve()),
        "port_atoms_by_residue": port_atoms_by_residue,
        "templates": state_rows,
    }
    (output_dir.parent / "manifest_ordered_template_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return audit


def _rename_polyconf_output(source: Path, destination: Path) -> None:
    output = []
    for line in source.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atom_name = line[12:16].strip()
            if atom_name == "C1":
                element = line[76:78].strip() or "C"
                atom_name = polymer_port_name(element, "left")
            elif atom_name == "C2":
                element = line[76:78].strip() or "C"
                atom_name = polymer_port_name(element, "right")
            line = line[:12] + f"{atom_name:>4s}" + line[16:]
        output.append(line)
    destination.write_text("\n".join(output) + "\n", encoding="ascii")


def _restore_manifest_polyconf_output(
    source: Path,
    destination: Path,
    *,
    sequence: list[str],
    port_atoms_by_residue: dict[str, dict[str, str]],
) -> None:
    output = []
    for line in source.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            residue_number = int(line[22:26])
            residue_name = sequence[residue_number - 1]
            atom_name = line[12:16].strip()
            if atom_name == "C1":
                atom_name = port_atoms_by_residue[residue_name]["left"]
            elif atom_name == "C2":
                atom_name = port_atoms_by_residue[residue_name]["right"]
            line = (
                line[:12]
                + f"{atom_name:>4s}"
                + line[16:17]
                + f"{residue_name:>3s}"
                + line[20:]
            )
        output.append(line)
    destination.write_text("\n".join(output) + "\n", encoding="ascii")


def _read_pdb(path: Path) -> tuple[list[dict[str, Any]], set[tuple[int, int]]]:
    atoms = []
    bonds: set[tuple[int, int]] = set()
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "serial": int(line[6:11]),
                    "name": line[12:16].strip(),
                    "residue_name": line[17:20].strip(),
                    "residue_number": int(line[22:26]),
                    "element": (
                        line[76:78].strip()
                        or re.sub(r"[^A-Za-z]", "", line[12:16]).strip()[:1]
                    ),
                    "xyz": np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                    ),
                }
            )
        elif line.startswith("CONECT"):
            values = [int(value) for value in line.split()[1:]]
            if values:
                bonds.update(tuple(sorted((values[0], other))) for other in values[1:])
    return atoms, bonds


def build_polyconf_chain(
    *,
    config: DryBuildConfig,
    template_dir: Path,
    rtp_path: Path,
    output_pdb: Path,
    port_atoms_by_residue: dict[str, dict[str, str]] | None = None,
) -> dict[str, Any]:
    try:
        from polyconf.Monomer import Monomer
        from polyconf.PDB import PDB
        from polyconf.Polymer import Polymer
    except ImportError as exc:
        raise RuntimeError("PolyConf is required to build the polymer chain") from exc

    sequence = config.residue_sequence()
    names = {
        "P": "C1", "Q": "Cx", "R": "Cy", "S": "C2",
        "V1": "C1", "V2": "C2",
    }

    def assemble(*, linearise: bool) -> Any:
        result = Polymer(Monomer(str(template_dir / f"{sequence[0]}.pdb")))
        for residue_name in sequence[1:]:
            result.extend(
                Monomer(str(template_dir / f"{residue_name}.pdb")),
                n=result.maxresid(),
                nn=result.newresid(),
                names=names,
                joins=[("C2", "C1")],
                linearise=linearise,
                ortho=[1, 0, 0],
            )
        return result

    random.seed(config.random_seed)
    np.random.seed(config.random_seed)
    polymer = assemble(linearise=False)
    pairlist = polymer.gen_pairlist(
        J="C2", K="C1", first_resid=1, last_resid=polymer.maxresid() - 1,
        mult=6, same_res=False,
    )
    conformer = polymer.copy()
    conformer.shuffler(pairlist, dummies="Cx Cy")
    solver_pairs = conformer.gen_pairlist(
        J="C2",
        K="C1",
        first_resid=1,
        last_resid=conformer.maxresid() - 1,
        mult=5,
        same_res=False,
    )
    strategy = "dense_random_polyconf"
    randomized_bond_count = len(pairlist)
    if conformer.dihedral_solver(solver_pairs, dummies="Cx Cy", cutoff=0.9):
        # Bulky side groups can make a fully randomized long chain
        # combinatorially difficult for PolyConf's backtracking solver. Start
        # from its documented pseudolinear geometry and introduce broad folds
        # at evenly spaced bonds while retaining the strict clash cutoff.
        random.seed(config.random_seed + 1_000_003)
        np.random.seed(config.random_seed + 1_000_003)
        conformer = assemble(linearise=True)
        fold_step = max(8, len(sequence) // 10)
        sparse_pairs = conformer.gen_pairlist(
            J="C2",
            K="C1",
            first_resid=max(2, fold_step // 2),
            last_resid=max(1, conformer.maxresid() - fold_step // 2),
            resid_step=fold_step,
            mult=12,
            same_res=False,
        )
        conformer.shuffler(
            sparse_pairs,
            dummies="Cx Cy",
            cutoff=0.9,
            clashcheck=True,
        )
        solver_pairs = conformer.gen_pairlist(
            J="C2", K="C1", first_resid=1,
            last_resid=conformer.maxresid() - 1, mult=6,
            same_res=False,
        )
        if conformer.dihedral_solver(
            solver_pairs, dummies="Cx Cy", cutoff=0.9
        ):
            raise RuntimeError(f"PolyConf could not resolve the {config.system} chain")
        strategy = "pseudolinear_sparse_fold_polyconf"
        randomized_bond_count = len(sparse_pairs)

    alias_base = output_pdb.with_name(output_pdb.stem + "_aliases")
    writer = PDB(conformer)
    writer.cleanup()
    writer.save(dummies="Cx Cy", fname=str(alias_base))
    alias_pdb = alias_base.with_suffix(".pdb")
    if port_atoms_by_residue is None:
        _rename_polyconf_output(alias_pdb, output_pdb)
    else:
        _restore_manifest_polyconf_output(
            alias_pdb,
            output_pdb,
            sequence=sequence,
            port_atoms_by_residue=port_atoms_by_residue,
        )

    atoms, bonds = _read_pdb(output_pdb)
    by_residue: dict[int, list[dict[str, Any]]] = {}
    for atom in atoms:
        by_residue.setdefault(atom["residue_number"], []).append(atom)
    rtp_orders = read_rtp_atom_order(rtp_path)
    residue_checks = []
    lookup = {(atom["residue_number"], atom["name"]): atom for atom in atoms}
    for residue_number, residue_name in enumerate(sequence, start=1):
        observed = [atom["name"] for atom in by_residue.get(residue_number, [])]
        expected = rtp_orders[residue_name]
        residue_checks.append(
            {
                "residue_number": residue_number,
                "residue_name": residue_name,
                "atom_count": len(observed),
                "atom_order_matches_rtp": observed == expected,
                "missing_atoms": sorted(set(expected) - set(observed)),
                "extra_atoms": sorted(set(observed) - set(expected)),
            }
        )
    junctions = []
    for residue_number in range(1, len(sequence)):
        left_state = sequence[residue_number - 1]
        right_state = sequence[residue_number]
        if port_atoms_by_residue is None:
            left_name = polymer_port_name("C", "right")
            right_name = polymer_port_name("C", "left")
        else:
            left_name = port_atoms_by_residue[left_state]["right"]
            right_name = port_atoms_by_residue[right_state]["left"]
        left = lookup[(residue_number, left_name)]
        right = lookup[(residue_number + 1, right_name)]
        distance = float(np.linalg.norm(left["xyz"] - right["xyz"]))
        edge = tuple(sorted((left["serial"], right["serial"])))
        junctions.append(
            {
                "left_residue": residue_number,
                "left_atom": left_name,
                "right_residue": residue_number + 1,
                "right_atom": right_name,
                "distance_A": round(distance, 6),
                "conect_bond_present": edge in bonds,
                "accepted": 1.2 <= distance <= 1.8 and edge in bonds,
            }
        )
    audit = {
        "accepted": (
            len(by_residue) == config.cu_count_per_chain
            and all(not row["missing_atoms"] and not row["extra_atoms"] for row in residue_checks)
            and all(row["atom_order_matches_rtp"] for row in residue_checks)
            and all(row["accepted"] for row in junctions)
        ),
        "system": config.system,
        "chain_pdb": str(output_pdb.resolve()),
        "residue_count": len(by_residue),
        "atom_count": len(atoms),
        "junction_count": len(junctions),
        "conformer_strategy": strategy,
        "randomized_backbone_bond_count": randomized_bond_count,
        "clash_cutoff_A": 0.9,
        "sequence": sequence,
        "residue_counts": {
            name: sequence.count(name) for name in sorted(set(sequence))
        },
        "residue_checks": residue_checks,
        "junctions": junctions,
        "dummy_atom_count": sum(atom["name"] in {"Cx", "Cy"} for atom in atoms),
    }
    output_pdb.with_suffix(".audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if not audit["accepted"]:
        raise RuntimeError(f"PolyConf chain audit failed for {config.system}")
    return audit


def _random_rotation_matrix(rng: random.Random) -> np.ndarray:
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    q1 = math.sqrt(1 - u1) * math.sin(2 * math.pi * u2)
    q2 = math.sqrt(1 - u1) * math.cos(2 * math.pi * u2)
    q3 = math.sqrt(u1) * math.sin(2 * math.pi * u3)
    q4 = math.sqrt(u1) * math.cos(2 * math.pi * u3)
    return np.array(
        [
            [1 - 2 * (q3*q3 + q4*q4), 2 * (q2*q3 - q1*q4), 2 * (q2*q4 + q1*q3)],
            [2 * (q2*q3 + q1*q4), 1 - 2 * (q2*q2 + q4*q4), 2 * (q3*q4 - q1*q2)],
            [2 * (q2*q4 - q1*q3), 2 * (q3*q4 + q1*q2), 1 - 2 * (q2*q2 + q3*q3)],
        ],
        dtype=float,
    )


def _periodic_overlap(
    candidate: np.ndarray,
    existing: np.ndarray,
    box: np.ndarray,
    cutoff: float,
    *,
    pbc_dimensions: str,
) -> bool:
    if not len(existing):
        return False
    cutoff2 = cutoff * cutoff
    chunk = 256
    for start in range(0, len(candidate), chunk):
        delta = existing[None, :, :] - candidate[start:start + chunk, None, :]
        for axis in periodic_axes(pbc_dimensions):
            delta[:, :, axis] -= (
                np.round(delta[:, :, axis] / box[axis]) * box[axis]
            )
        if np.any(np.einsum("ijk,ijk->ij", delta, delta) < cutoff2):
            return True
    return False


def _periodic_overlap_tree(
    existing: np.ndarray,
    box: np.ndarray,
    *,
    pbc_dimensions: str,
) -> cKDTree | None:
    if not len(existing):
        return None
    if pbc_dimensions == "xyz":
        return cKDTree(existing % box, boxsize=box)
    if pbc_dimensions == "xy":
        shifts = np.array(
            [
                [dx, dy, 0.0]
                for dx in (-box[0], 0.0, box[0])
                for dy in (-box[1], 0.0, box[1])
            ],
            dtype=float,
        )
        images = (existing[None, :, :] + shifts[:, None, :]).reshape(-1, 3)
        return cKDTree(images)
    raise ValueError(f"Unsupported packing PBC dimensions: {pbc_dimensions}")


def _tree_overlap(candidate: np.ndarray, tree: cKDTree | None, cutoff: float) -> bool:
    if tree is None:
        return False
    distances, _indices = tree.query(
        candidate,
        k=1,
        distance_upper_bound=cutoff,
        workers=1,
    )
    return bool(np.any(np.isfinite(distances)))


def initial_packing_box_preflight(
    *,
    chain_pdb: Path,
    chain_count: int,
    box_height_nm: float,
    pbc_dimensions: str,
    z_wall_clearance_nm: float,
    minimum_interchain_distance_nm: float = (
        DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM
    ),
    requested_box_nm: tuple[float, float, float] | None = None,
    target_atom_density_nm3: float = DEFAULT_INITIAL_PACKING_ATOM_DENSITY_NM3,
    box_source: str | None = None,
) -> dict[str, Any]:
    """Resolve and reject clearly infeasible rigid-chain packing boxes."""

    atoms, _bonds = _read_pdb(chain_pdb.resolve())
    if not atoms:
        raise ValueError(f"No atoms found in chain source: {chain_pdb}")
    if chain_count < 1:
        raise ValueError("chain_count must be positive")
    if box_height_nm <= 0.0:
        raise ValueError("box_height_nm must be positive")
    if target_atom_density_nm3 <= 0.0:
        raise ValueError("target_atom_density_nm3 must be positive")
    periodic_axes(pbc_dimensions)

    coordinates = np.array([atom["xyz"] for atom in atoms], dtype=float) / 10.0
    centered = coordinates - coordinates.mean(axis=0)
    molecular_diameter_nm = 2.0 * float(
        np.linalg.norm(centered, axis=1).max(initial=0.0)
    )
    usable_height_nm = (
        box_height_nm - 2.0 * z_wall_clearance_nm
        if pbc_dimensions == "xy"
        else box_height_nm
    )
    if usable_height_nm <= 0.0:
        raise ValueError("z wall clearances leave no usable packing height")

    total_atom_count = len(atoms) * chain_count
    density_side_nm = math.sqrt(
        total_atom_count / (target_atom_density_nm3 * usable_height_nm)
    )
    geometry_side_nm = molecular_diameter_nm + 2.0 * minimum_interchain_distance_nm
    calculated_side_nm = math.ceil(max(density_side_nm, geometry_side_nm) * 1000.0) / 1000.0
    if requested_box_nm is None:
        if pbc_dimensions != "xy":
            raise ValueError("periodic 3D packing requires an explicit box")
        box_nm = (calculated_side_nm, calculated_side_nm, float(box_height_nm))
        source = box_source or "calculated_initial_packing"
        calculation_method = (
            "max(atom_count_density_side, molecular_diameter_plus_clearance)"
        )
    else:
        if len(requested_box_nm) != 3 or any(value <= 0.0 for value in requested_box_nm):
            raise ValueError("requested_box_nm must contain three positive lengths")
        box_nm = tuple(float(value) for value in requested_box_nm)
        source = box_source or "explicit_build_box"
        calculation_method = "explicit"

    packing_volume_nm3 = box_nm[0] * box_nm[1] * (
        box_nm[2] - 2.0 * z_wall_clearance_nm
        if pbc_dimensions == "xy"
        else box_nm[2]
    )
    atom_density_nm3 = total_atom_count / packing_volume_nm3
    excluded_volume_load = atom_density_nm3 * (
        4.0 * math.pi * minimum_interchain_distance_nm**3 / 3.0
    )
    warnings: list[str] = []
    if min(box_nm[0], box_nm[1]) < molecular_diameter_nm:
        warnings.append(
            "At least one xy box length is smaller than the chain bounding diameter; "
            "periodic self-image proximity may reduce packing acceptance."
        )
    failures: list[str] = []
    if excluded_volume_load > MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD:
        failures.append(
            "interchain excluded-volume load "
            f"{excluded_volume_load:.3f} exceeds the packing safety limit "
            f"{MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD:.3f}"
        )

    return {
        "accepted": not failures,
        "phase": "uncrosslinked_initial_packing_preflight",
        "packing_policy_version": INITIAL_PACKING_POLICY_VERSION,
        "chain_pdb": str(chain_pdb.resolve()),
        "chain_count": chain_count,
        "atoms_per_chain": len(atoms),
        "total_atom_count": total_atom_count,
        "pbc_dimensions": pbc_dimensions,
        "box_nm": list(box_nm),
        "box_provenance": {
            "source": source,
            "geometry_mode": (
                "dry_2d_membrane" if pbc_dimensions == "xy" else "periodic_3d_bulk"
            ),
            "chain_count": chain_count,
            "calculation_method": calculation_method,
            "source_contract_box_used": False,
        },
        "target_atom_density_nm3": target_atom_density_nm3,
        "effective_atom_density_nm3": atom_density_nm3,
        "minimum_interchain_distance_nm": minimum_interchain_distance_nm,
        "interchain_excluded_volume_load": excluded_volume_load,
        "maximum_interchain_excluded_volume_load": (
            MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD
        ),
        "molecular_bounding_diameter_nm": molecular_diameter_nm,
        "density_required_xy_side_nm": density_side_nm,
        "geometry_required_xy_side_nm": geometry_side_nm,
        "usable_height_nm": usable_height_nm,
        "warnings": warnings,
        "failures": failures,
    }


def _write_gro(path: Path, atoms: list[dict[str, Any]], coords: np.ndarray, box: np.ndarray) -> None:
    lines = ["CrossParGen PolyConf dry uncrosslinked membrane", str(len(atoms))]
    for atom_number, (atom, xyz) in enumerate(zip(atoms, coords, strict=True), start=1):
        lines.append(
            f"{int(atom['resid']) % 100000:5d}{str(atom['resname'])[:5]:>5s}"
            f"{str(atom['atomname'])[:5]:>5s}{atom_number % 100000:5d}"
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        )
    lines.append(f"{box[0]:10.6f} {box[1]:10.6f} {box[2]:10.6f}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _write_packed_pdb(
    path: Path,
    atoms: list[dict[str, Any]],
    coords_nm: np.ndarray,
    box_nm: np.ndarray,
) -> None:
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    chain_count = 1 + max(int(atom["chain_index"]) for atom in atoms)
    if chain_count > len(alphabet):
        raise ValueError(f"PDB output supports at most {len(alphabet)} chains")
    lines = [
        f"CRYST1{10.0 * box_nm[0]:9.3f}{10.0 * box_nm[1]:9.3f}"
        f"{10.0 * box_nm[2]:9.3f}  90.00  90.00  90.00 P 1           1"
    ]
    previous_chain = -1
    for serial, (atom, xyz_nm) in enumerate(zip(atoms, coords_nm, strict=True), start=1):
        chain_index = int(atom["chain_index"])
        if previous_chain >= 0 and chain_index != previous_chain:
            lines.append(f"TER   {serial:5d}")
        xyz_a = 10.0 * xyz_nm
        lines.append(
            f"ATOM  {serial:5d} {str(atom['atomname'])[:4]:>4s} "
            f"{str(atom['resname'])[:3]:>3s} {alphabet[chain_index]}"
            f"{int(atom['resid']) % 10000:4d}    "
            f"{xyz_a[0]:8.3f}{xyz_a[1]:8.3f}{xyz_a[2]:8.3f}"
            f"  1.00  0.00          {str(atom.get('element', ''))[:2]:>2s}"
        )
        previous_chain = chain_index
    lines.extend([f"TER   {len(atoms) + 1:5d}", "END"])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _minimum_interchain_distance(
    placed_coords: list[np.ndarray],
    box: np.ndarray,
    *,
    pbc_dimensions: str,
) -> float | None:
    if len(placed_coords) < 2:
        return None
    minima = []
    for left in range(len(placed_coords)):
        for right in range(left + 1, len(placed_coords)):
            a = placed_coords[left]
            b = placed_coords[right]
            local = float("inf")
            for start in range(0, len(a), 256):
                delta = b[None, :, :] - a[start:start + 256, None, :]
                for axis in periodic_axes(pbc_dimensions):
                    delta[:, :, axis] -= (
                        np.round(delta[:, :, axis] / box[axis]) * box[axis]
                    )
                local = min(
                    local,
                    float(np.sqrt(np.einsum("ijk,ijk->ij", delta, delta).min())),
                )
            minima.append(local)
    return min(minima)


def pack_uncrosslinked_chains(
    *,
    system: str,
    chain_pdb: Path,
    output_gro: Path,
    output_pdb: Path | None = None,
    chain_count: int,
    cus_per_chain: int,
    box_nm: tuple[float, float, float] = (34.643224, 34.643224, 12.0),
    minimum_interchain_distance_nm: float = DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM,
    maximum_trials_per_chain: int = DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN,
    random_seed: int = DEFAULT_PACKING_RANDOM_SEED,
    chain_audit: Path | None = None,
    require_chain_audit: bool = True,
    pbc_dimensions: str = "xy",
    z_wall_clearance_nm: float = 0.0,
    progress_interval_trials: int = 10_000,
) -> dict[str, Any]:
    """Pack rigid copies of one validated uncrosslinked chain into a dry box."""
    chain_pdb = chain_pdb.resolve()
    output_gro = output_gro.resolve()
    output_pdb = output_pdb.resolve() if output_pdb is not None else None
    if not system:
        raise ValueError("system must not be empty")
    if chain_count < 1 or cus_per_chain < 2:
        raise ValueError("chain_count must be positive and cus_per_chain at least two")
    if len(box_nm) != 3 or any(length <= 0 for length in box_nm):
        raise ValueError("box_nm must contain three positive lengths")
    if minimum_interchain_distance_nm <= 0:
        raise ValueError("minimum_interchain_distance_nm must be positive")
    if maximum_trials_per_chain < 1:
        raise ValueError("maximum_trials_per_chain must be positive")
    if progress_interval_trials < 1:
        raise ValueError("progress_interval_trials must be positive")
    if z_wall_clearance_nm < 0.0:
        raise ValueError("z_wall_clearance_nm must not be negative")
    if pbc_dimensions == "xy" and 2.0 * z_wall_clearance_nm >= box_nm[2]:
        raise ValueError("z wall clearances leave no usable packing height")
    periodic_axes(pbc_dimensions)

    atoms, bonds = _read_pdb(chain_pdb)
    residue_numbers = sorted({int(atom["residue_number"]) for atom in atoms})
    dummy_atom_count = sum(atom["name"] in {"Cx", "Cy"} for atom in atoms)
    selected_chain_audit = (chain_audit or chain_pdb.with_suffix(".audit.json")).resolve()
    source_audit = read_json(selected_chain_audit) if selected_chain_audit.exists() else None
    chain_audit_accepted = bool(
        source_audit
        and source_audit.get("accepted")
        and int(source_audit.get("atom_count", -1)) == len(atoms)
        and int(source_audit.get("residue_count", -1)) == len(residue_numbers)
    )
    if require_chain_audit and not chain_audit_accepted:
        raise RuntimeError(
            "Uncrosslinked packing requires an accepted chain audit whose atom and "
            f"residue counts match {chain_pdb}; expected {selected_chain_audit}"
        )
    if len(residue_numbers) != cus_per_chain:
        raise ValueError(
            f"chain PDB contains {len(residue_numbers)} residues, not {cus_per_chain}"
        )
    if dummy_atom_count:
        raise ValueError(f"chain PDB retains {dummy_atom_count} PolyConf guide atoms")

    preflight = initial_packing_box_preflight(
        chain_pdb=chain_pdb,
        chain_count=chain_count,
        box_height_nm=float(box_nm[2]),
        pbc_dimensions=pbc_dimensions,
        z_wall_clearance_nm=z_wall_clearance_nm,
        minimum_interchain_distance_nm=minimum_interchain_distance_nm,
        requested_box_nm=tuple(float(value) for value in box_nm),
        box_source="resolved_build_box",
    )
    preflight_path = output_gro.with_suffix(".packing_preflight.json")
    write_json(preflight_path, preflight)
    if not preflight["accepted"]:
        raise ValueError(
            "Initial packing preflight rejected the requested box: "
            + "; ".join(str(value) for value in preflight["failures"])
        )

    serial_to_index = {int(atom["serial"]): index for index, atom in enumerate(atoms)}
    if len(serial_to_index) != len(atoms):
        raise ValueError("chain PDB contains duplicate atom serials")
    adjacency = {serial: set() for serial in serial_to_index}
    for left, right in bonds:
        if left not in adjacency or right not in adjacency:
            raise ValueError("chain PDB CONECT record refers to an absent atom")
        adjacency[left].add(right)
        adjacency[right].add(left)
    unseen = set(adjacency)
    connected_component_count = 0
    while unseen:
        connected_component_count += 1
        stack = [unseen.pop()]
        while stack:
            for neighbor in adjacency[stack.pop()]:
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    stack.append(neighbor)

    template_coords = np.array([atom["xyz"] for atom in atoms], dtype=float) / 10.0
    template_coords -= template_coords.mean(axis=0)
    box = np.array(box_nm, dtype=float)
    rng = random.Random(random_seed)
    placed_coords: list[np.ndarray] = []
    output_atoms: list[dict[str, Any]] = []
    trials_used = []
    total_trials = 0
    packing_started = time.monotonic()
    print(
        "CrossParGen packing: "
        f"chains={chain_count} atoms_per_chain={len(atoms)} "
        f"box_nm={tuple(float(value) for value in box)} "
        f"seed={random_seed}",
        flush=True,
    )
    for chain_index in range(chain_count):
        existing = np.vstack(placed_coords) if placed_coords else np.empty((0, 3))
        overlap_tree = _periodic_overlap_tree(
            existing,
            box,
            pbc_dimensions=pbc_dimensions,
        )
        placed = None
        chain_started = time.monotonic()
        print(
            f"CrossParGen packing: chain={chain_index + 1}/{chain_count} "
            f"status=searching existing_atoms={len(existing)}",
            flush=True,
        )
        for trial in range(1, maximum_trials_per_chain + 1):
            total_trials += 1
            if trial % progress_interval_trials == 0:
                print(
                    f"CrossParGen packing: chain={chain_index + 1}/{chain_count} "
                    f"trial={trial} accepted=0 "
                    f"elapsed_s={time.monotonic() - chain_started:.1f}",
                    flush=True,
                )
            rotated = template_coords @ _random_rotation_matrix(rng).T
            if pbc_dimensions == "xyz":
                translated = wrap_coordinates(
                    rotated + np.array([rng.random() * length for length in box]),
                    box,
                    dimensions="xyz",
                )
            else:
                z_low = z_wall_clearance_nm - float(rotated[:, 2].min())
                z_high = float(
                    box[2] - z_wall_clearance_nm - rotated[:, 2].max()
                )
                if z_low > z_high:
                    continue
                translated = rotated + np.array(
                    [
                        rng.random() * box[0],
                        rng.random() * box[1],
                        rng.uniform(z_low, z_high),
                    ]
                )
                translated[:, :2] %= box[:2]
            if _tree_overlap(
                translated, overlap_tree, minimum_interchain_distance_nm
            ):
                continue
            rounded = np.round(translated, 3)
            if _tree_overlap(rounded, overlap_tree, minimum_interchain_distance_nm):
                continue
            placed = rounded
            trials_used.append(trial)
            break
        if placed is None:
            raise RuntimeError(
                f"Could not place chain {chain_index + 1} after "
                f"{maximum_trials_per_chain} trials"
            )
        print(
            f"CrossParGen packing: chain={chain_index + 1}/{chain_count} "
            f"accepted_trial={trials_used[-1]} "
            f"chain_elapsed_s={time.monotonic() - chain_started:.3f} "
            f"cumulative_acceptance_rate={(chain_index + 1) / total_trials:.6f}",
            flush=True,
        )
        placed_coords.append(placed)
        residue_offset = chain_index * cus_per_chain
        for atom in atoms:
            output_atoms.append(
                {
                    "resid": atom["residue_number"] + residue_offset,
                    "resname": atom["residue_name"],
                    "atomname": atom["name"],
                    "element": atom["element"],
                    "chain_index": chain_index,
                }
            )
    coordinates = np.vstack(placed_coords)
    output_gro.parent.mkdir(parents=True, exist_ok=True)
    _write_gro(output_gro, output_atoms, coordinates, box)
    if output_pdb is not None:
        _write_packed_pdb(output_pdb, output_atoms, coordinates, box)
    source_coords = np.array([atom["xyz"] for atom in atoms], dtype=float) / 10.0
    source_bond_lengths = {
        edge: float(
            np.linalg.norm(
                source_coords[serial_to_index[edge[0]]]
                - source_coords[serial_to_index[edge[1]]]
            )
        )
        for edge in bonds
    }
    maximum_bond_length_deviation = 0.0
    for placed in placed_coords:
        for edge, source_length in source_bond_lengths.items():
            delta = mic_delta(
                placed[serial_to_index[edge[0]]],
                placed[serial_to_index[edge[1]]],
                box,
                dimensions=pbc_dimensions,
            )
            maximum_bond_length_deviation = max(
                maximum_bond_length_deviation,
                abs(float(np.linalg.norm(delta)) - source_length),
            )
    residue_records = {
        (int(atom["residue_number"]), str(atom["residue_name"])) for atom in atoms
    }
    residue_name_counts = {
        name: sum(residue_name == name for _number, residue_name in residue_records)
        * chain_count
        for name in sorted({residue_name for _number, residue_name in residue_records})
    }
    minimum_distance = _minimum_interchain_distance(
        placed_coords, box, pbc_dimensions=pbc_dimensions
    )
    audit = {
        "accepted": (
            len(output_atoms) == len(atoms) * chain_count
            and coordinates[:, 2].min() >= z_wall_clearance_nm - 1.0e-6
            and coordinates[:, 2].max() <= box[2] - z_wall_clearance_nm + 1.0e-6
            and (minimum_distance is None or minimum_distance >= minimum_interchain_distance_nm)
            and residue_name_counts.get("CL", 0) == 0
            and (chain_audit_accepted or not require_chain_audit)
            and bool(bonds)
            and connected_component_count == 1
            and maximum_bond_length_deviation <= 0.002
        ),
        "phase": "uncrosslinked_rigid_chain_box_packing",
        "system": system,
        "chain_pdb": str(chain_pdb),
        "chain_audit": str(selected_chain_audit),
        "chain_audit_exists": selected_chain_audit.exists(),
        "chain_audit_accepted": chain_audit_accepted,
        "unvalidated_chain_override": not require_chain_audit,
        "output_gro": str(output_gro.resolve()),
        "output_pdb": str(output_pdb) if output_pdb is not None else None,
        "chain_count": chain_count,
        "cus_per_chain": cus_per_chain,
        "atoms_per_chain": len(atoms),
        "source_conect_bond_count": len(bonds),
        "source_connected_component_count": connected_component_count,
        "rigid_transform_only": True,
        "maximum_written_bond_length_deviation_nm": maximum_bond_length_deviation,
        "maximum_allowed_bond_length_deviation_nm": 0.002,
        "atom_count": len(output_atoms),
        "residue_count": chain_count * cus_per_chain,
        "residue_name_counts": residue_name_counts,
        "chloride_residue_count": residue_name_counts.get("CL", 0),
        "box_nm": list(box_nm),
        "pbc_dimensions": pbc_dimensions,
        "periodic_overlap_axes": list(pbc_dimensions),
        "direct_boundary_axis": "z" if pbc_dimensions == "xy" else None,
        "z_wall_clearance_nm": z_wall_clearance_nm,
        "z_wall_clearance_source": (
            "dry2d initial rigid-chain packing margin"
            if pbc_dimensions == "xy" and z_wall_clearance_nm > 0.0
            else None
        ),
        "coordinate_precision_nm": 0.001,
        "minimum_interchain_distance_nm": minimum_distance,
        "required_minimum_interchain_distance_nm": minimum_interchain_distance_nm,
        "z_min_nm": float(coordinates[:, 2].min()),
        "z_max_nm": float(coordinates[:, 2].max()),
        "trials_per_chain": trials_used,
        "random_seed": random_seed,
        "packing_preflight": preflight,
        "packing_preflight_audit": str(preflight_path),
        "overlap_search": "scipy_cKDTree_periodic_images",
        "total_trials": total_trials,
        "packing_elapsed_s": time.monotonic() - packing_started,
    }
    output_gro.with_suffix(".audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if not audit["accepted"]:
        raise RuntimeError(f"Dry-box packing audit failed for {system}")
    return audit


def pack_polyconf_chains(
    *, config: DryBuildConfig, chain_pdb: Path, output_gro: Path
) -> dict[str, Any]:
    return pack_uncrosslinked_chains(
        system=config.system,
        chain_pdb=chain_pdb,
        output_gro=output_gro,
        chain_count=config.chain_count,
        cus_per_chain=config.cu_count_per_chain,
        box_nm=config.box_nm,
        minimum_interchain_distance_nm=config.minimum_interchain_distance_nm,
        maximum_trials_per_chain=config.maximum_trials_per_chain,
        random_seed=config.random_seed,
        pbc_dimensions="xy",
    )
