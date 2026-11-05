from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .backbone_ports import (
    adjacent_backbone_connections,
    derive_backbone_interface,
)
from .chemical_input import attempt_foyer_atom_typing_for_mol2
from .chemical_input import find_foyer_forcefield_xml
from .forcefield_suitability import write_forcefield_suitability_reports
from .polymer_architecture import (
    build_explicit_architecture,
    build_legacy_architecture,
    make_block_specs,
)
from .port_naming import polymer_port_name
from .opls_counterions import boss51_counterion_model, resolve_counterion_species
from .target_system import build_target_system, write_target_system
from .capabilities import (
    capability_matrix,
    evaluate_capability,
    selection_from_input,
)


PORT_RE = re.compile(r"\[\*(:\d+)?\]")


@dataclass(frozen=True)
class ComponentSpec:
    component_id: str
    input_smiles: str
    normalized_smiles: str
    port_count: int


@dataclass(frozen=True)
class InstanceSpec:
    instance_id: str
    component: ComponentSpec
    residue_state: str
    residue_index: int
    project_role: str | None = None
    residue_instance_id: str | None = None
    component_slot: int | None = None


@dataclass(frozen=True)
class BranchPortRoles:
    previous: int
    next: int
    crosslinker: int


@dataclass(frozen=True)
class RespCapSpec:
    cu_index: int
    input_token: str
    left_resp_cap: str
    right_resp_cap: str
    port_resp_caps: tuple[tuple[int, str], ...] = ()
    paired_resp_caps: tuple[tuple[str, str], ...] = ()

    def cap_for_port(self, port: int, *, left: bool) -> str:
        return dict(self.port_resp_caps).get(
            port, self.left_resp_cap if left else self.right_resp_cap
        )


def _rdkit() -> tuple[Any, Any, Any]:
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.rdchem import BondType
    except ImportError as exc:
        raise RuntimeError(
            "The generalized copolymer input path requires RDKit. "
            "Install it in the CrossParGen environment before using copolymer-input."
        ) from exc
    return Chem, AllChem, BondType


def _quiet_mol_from_smiles(Chem: Any, smiles: str) -> Any:
    """Parse user input without letting expected validation failures spam stderr."""
    from rdkit import rdBase

    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles)


def normalize_ports(smiles: str, *, expected_ports: int, component_id: str) -> ComponentSpec:
    matches = list(PORT_RE.finditer(smiles))
    if len(matches) != expected_ports:
        raise ValueError(
            f"{component_id} requires exactly {expected_ports} [*] ports; "
            f"found {len(matches)} in {smiles!r}."
        )
    explicit = [match.group(1) is not None for match in matches]
    if any(explicit) and not all(explicit):
        raise ValueError(
            f"{component_id} mixes mapped and unmapped ports. Map every port or none of them."
        )
    if all(explicit):
        maps = [int(match.group(1)[1:]) for match in matches]
        if sorted(maps) != list(range(1, expected_ports + 1)):
            raise ValueError(
                f"{component_id} requires unique port maps 1..{expected_ports}; found {maps}."
            )
        normalized = smiles
    else:
        next_port = iter(range(1, expected_ports + 1))
        normalized = PORT_RE.sub(lambda _match: f"[*:{next(next_port)}]", smiles)

    Chem, _AllChem, _BondType = _rdkit()
    mol = _quiet_mol_from_smiles(Chem, normalized)
    if mol is None:
        correction = (
            " The aromatic token 'c1cccccc1' contains seven ring carbons; "
            "for a phenyl ring, use 'c1ccccc1'."
            if "c1cccccc1" in normalized
            else ""
        )
        raise ValueError(
            f"RDKit could not parse normalized {component_id}: {normalized!r}."
            f"{correction}"
        )
    dummy_maps = sorted(
        atom.GetAtomMapNum() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0
    )
    if dummy_maps != list(range(1, expected_ports + 1)):
        raise ValueError(
            f"{component_id} RDKit graph has port maps {dummy_maps}, expected 1..{expected_ports}."
        )
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0 and atom.GetDegree() != 1:
            raise ValueError(
                f"{component_id} port [*:{atom.GetAtomMapNum()}] must have exactly one neighbor."
            )
    return ComponentSpec(component_id, smiles, normalized, expected_ports)


def normalize_backbone_component(smiles: str, *, component_id: str) -> ComponentSpec:
    """Normalize one ordinary CRU/CU backbone component.

    Two-port inputs retain the historical mapped-or-unmapped behavior. Wider
    interfaces must be explicitly mapped because textual left-to-right order
    is not a reliable chemical-side definition for a ladder CRU.
    """

    matches = list(PORT_RE.finditer(smiles))
    port_count = len(matches)
    derive_backbone_interface(port_count)
    if port_count > 2 and not all(match.group(1) is not None for match in matches):
        raise ValueError(
            f"{component_id} has {port_count} backbone ports. Multi-edge CRUs "
            "must explicitly map every port as [*:1]..[*:N]."
        )
    return normalize_ports(
        smiles,
        expected_ports=port_count,
        component_id=component_id,
    )


def normalize_branching_residue(smiles: str) -> ComponentSpec:
    if smiles == "[*]C[*]C[*]":
        smiles = "[*:1]C([*:2])C[*:3]"
    return normalize_ports(smiles, expected_ports=3, component_id="branching_residue")


def _canonicalize_cap(cap: str) -> str:
    cap = cap.strip()
    if not cap:
        raise ValueError("RESP cap entries must not be empty.")
    if cap.upper() == "CH3":
        return "C[*]"
    if cap.upper() == "H":
        return "H"
    return cap


def _assembly_cap(cap: str) -> str:
    canonical = _canonicalize_cap(cap)
    if canonical in {"C[*]", "[*]C"}:
        return "C[*]"
    if canonical == "H":
        return "H"
    _validate_cap_graph(canonical, component_id="assembled_resp_cap")
    return canonical


def _validate_cap_graph(cap: str, *, component_id: str) -> None:
    canonical = _canonicalize_cap(cap)
    if canonical == "H":
        return
    normalize_ports(canonical, expected_ports=1, component_id=component_id)


def normalize_physical_cap(cap: str, *, component_id: str) -> ComponentSpec | None:
    canonical = _canonicalize_cap(cap)
    if canonical == "H":
        return None
    return normalize_ports(canonical, expected_ports=1, component_id=component_id)


def add_multi_edge_fluoro_end(
    instances: list[InstanceSpec],
    connections: list[tuple[str, int, str, int, str]],
    *,
    terminal_instance: str,
    terminal_component: ComponentSpec,
) -> None:
    """Attach one retained F atom to each right-side ladder port."""

    interface = derive_backbone_interface(terminal_component.port_count)
    if interface.width < 2:
        raise ValueError("paired_fluoro_end_requires_multi_edge_backbone")
    for port in interface.right_ports:
        environment = _port_attachment_environment(terminal_component, port)
        if not environment or not (
            environment["attachment_element"] == "C"
            and environment["attachment_aromatic"]
        ):
            raise ValueError(
                "paired_fluoro_end_requires_aromatic_carbon_right_ports"
            )
    parent = next(row for row in instances if row.instance_id == terminal_instance)
    for port in interface.right_ports:
        cap_id = f"{terminal_instance}_END_F{port}"
        instances.append(
            InstanceSpec(
                cap_id,
                normalize_ports("F[*:1]", expected_ports=1, component_id=cap_id),
                parent.residue_state,
                parent.residue_index,
                "physical_cap",
                parent.residue_instance_id,
                -1,
            )
        )
        connections.append(
            (terminal_instance, port, cap_id, 1, "physical fluoro end-cap bond")
        )


def component_formal_charge(component: ComponentSpec | None) -> int:
    if component is None:
        return 0
    Chem, _AllChem, _BondType = _rdkit()
    mol = Chem.MolFromSmiles(component.normalized_smiles)
    if mol is None:
        raise ValueError(f"Could not parse {component.input_smiles!r}.")
    return int(sum(atom.GetFormalCharge() for atom in mol.GetAtoms()))


def parse_resp_cap_specs(resp_cap: str | list[str], cu_count: int) -> list[RespCapSpec]:
    """Parse one CrossParGen RESP-cap list token per CU.

    Canonical tokens:
      [C[*]]          -> left=C[*], right=C[*]
      [N[*],O[*]]     -> left=N[*], right=O[*]

    The legacy single token CH3 is expanded to all CUs for backward
    compatibility.
    """
    tokens = [resp_cap] if isinstance(resp_cap, str) else list(resp_cap)
    if not tokens:
        raise ValueError("At least one --resp-cap entry is required.")
    if len(tokens) == 1 and tokens[0].upper() in {"CH3", "H", "C[*]", "[*]C"}:
        tokens = [tokens[0]] * cu_count
    if len(tokens) != cu_count:
        raise ValueError(
            f"--resp-cap has {len(tokens)} entries but --CRU has {cu_count} components."
        )

    specs: list[RespCapSpec] = []
    for index, token in enumerate(tokens):
        raw = token.strip()
        if raw.startswith("[") and raw.endswith("]"):
            inner = raw[1:-1].strip()
            if not inner:
                raise ValueError(f"--resp-cap entry {index} is empty: {token!r}")
            parts = [part.strip() for part in inner.split(",")]
        else:
            parts = [raw]
        if len(parts) == 1:
            left = right = _canonicalize_cap(parts[0])
        elif len(parts) == 2:
            left = _canonicalize_cap(parts[0])
            right = _canonicalize_cap(parts[1])
        else:
            raise ValueError(
                f"--resp-cap entry {index} must contain one or two caps; got {token!r}."
            )
        _validate_cap_graph(left, component_id=f"resp_cap_CU{index}_left")
        _validate_cap_graph(right, component_id=f"resp_cap_CU{index}_right")
        specs.append(RespCapSpec(index, token, left, right))
    return specs


def _port_neighbor_local_names(component: ComponentSpec) -> dict[int, str]:
    Chem, _AllChem, _BondType = _rdkit()
    mol = Chem.MolFromSmiles(component.normalized_smiles)
    if mol is None:
        raise ValueError(f"Could not parse {component.normalized_smiles!r}.")
    local_names: dict[int, str] = {}
    element_counts: Counter[str] = Counter()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue
        symbol = atom.GetSymbol()
        element_counts[symbol] += 1
        local_names[atom.GetIdx()] = f"{symbol}{element_counts[symbol]:02d}"
    roles: dict[int, str] = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        neighbor = atom.GetNeighbors()[0]
        roles[atom.GetAtomMapNum()] = local_names[neighbor.GetIdx()]
    return roles


def _port_attachment_environment(
    component: ComponentSpec | None, port_number: int = 1
) -> dict[str, Any] | None:
    if component is None:
        return None
    Chem, _AllChem, _BondType = _rdkit()
    mol = Chem.MolFromSmiles(component.normalized_smiles)
    if mol is None:
        raise ValueError(f"Could not parse {component.normalized_smiles!r}.")
    ports = [
        atom
        for atom in mol.GetAtoms()
        if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum() == port_number
    ]
    if len(ports) != 1:
        raise ValueError(
            f"Expected one [*:{port_number}] in {component.normalized_smiles!r}."
        )
    neighbor = ports[0].GetNeighbors()[0]
    heavy_neighbors = sorted(
        atom.GetSymbol()
        for atom in neighbor.GetNeighbors()
        if atom.GetAtomicNum() not in (0, 1)
    )
    attachment_bonds = sorted(
        (
            atom.GetSymbol(),
            round(float(mol.GetBondBetweenAtoms(neighbor.GetIdx(), atom.GetIdx()).GetBondTypeAsDouble()), 3),
        )
        for atom in neighbor.GetNeighbors()
        if atom.GetAtomicNum() != 0
    )
    return {
        "component": component.component_id,
        "normalized_smiles": component.normalized_smiles,
        "port": port_number,
        "attachment_element": neighbor.GetSymbol(),
        "attachment_formal_charge": neighbor.GetFormalCharge(),
        "attachment_hybridization": str(neighbor.GetHybridization()),
        "attachment_aromatic": neighbor.GetIsAromatic(),
        "attachment_heavy_neighbor_elements": heavy_neighbors,
        "attachment_bonds": attachment_bonds,
    }


def _attachment_environment_signature(
    environment: dict[str, Any] | None,
) -> tuple[Any, ...] | None:
    """Return the local chemistry that a directional cap must reproduce."""

    if environment is None:
        return None
    return (
        environment["attachment_element"],
        int(environment["attachment_formal_charge"]),
        environment["attachment_hybridization"],
        bool(environment["attachment_aromatic"]),
        tuple(environment["attachment_heavy_neighbor_elements"]),
        tuple(tuple(item) for item in environment["attachment_bonds"]),
    )


def _resp_cap_matches_neighbor_first_shell(
    cap: ComponentSpec,
    neighbor: ComponentSpec,
    *,
    cap_port: int = 1,
    neighbor_port: int,
) -> bool:
    return _attachment_environment_signature(
        _port_attachment_environment(cap, cap_port)
    ) == _attachment_environment_signature(
        _port_attachment_environment(neighbor, neighbor_port)
    )


def _minimal_hydrocarbon_resp_cap_compatible(
    component: ComponentSpec,
    cap_environment: dict[str, Any] | None,
    neighbor_environments: list[dict[str, Any]],
) -> bool:
    """Accept an explicit one-carbon truncation only at a saturated C-C boundary."""

    if cap_environment is None or not neighbor_environments:
        return False
    if (
        cap_environment["attachment_element"] != "C"
        or int(cap_environment["attachment_formal_charge"]) != 0
        or cap_environment["attachment_hybridization"] != "SP3"
        or bool(cap_environment["attachment_aromatic"])
        or cap_environment["attachment_bonds"]
    ):
        return False

    Chem, _AllChem, _BondType = _rdkit()
    mol = _quiet_mol_from_smiles(Chem, component.normalized_smiles)
    if mol is None:
        return False
    retained_heavy_atoms = [
        atom for atom in mol.GetAtoms() if atom.GetAtomicNum() not in (0, 1)
    ]
    dummy_atoms = [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]
    if len(retained_heavy_atoms) != 1 or len(dummy_atoms) != 1:
        return False
    port_bond = mol.GetBondBetweenAtoms(
        retained_heavy_atoms[0].GetIdx(), dummy_atoms[0].GetIdx()
    )
    if port_bond is None or abs(port_bond.GetBondTypeAsDouble() - 1.0) > 1.0e-6:
        return False

    return all(
        row["attachment_element"] == "C"
        and int(row["attachment_formal_charge"]) == 0
        and row["attachment_hybridization"] == "SP3"
        and not bool(row["attachment_aromatic"])
        and bool(row["attachment_bonds"])
        and all(
            element == "C" and abs(float(order) - 1.0) <= 1.0e-6
            for element, order in row["attachment_bonds"]
        )
        for row in neighbor_environments
    )


def _subgraph_resp_cap(
    component: ComponentSpec, port_number: int
) -> tuple[str, dict[str, Any]]:
    """Build the smallest valid cap retaining the port atom's first shell."""

    Chem, _AllChem, _BondType = _rdkit()
    source = _quiet_mol_from_smiles(Chem, component.normalized_smiles)
    if source is None:
        raise ValueError(f"Could not parse {component.component_id} for RESP-cap inference.")
    dummy = next(
        (
            atom
            for atom in source.GetAtoms()
            if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum() == port_number
        ),
        None,
    )
    if dummy is None or len(dummy.GetNeighbors()) != 1:
        raise ValueError(
            f"{component.component_id} port {port_number} is not a one-bond port."
        )
    attachment = dummy.GetNeighbors()[0]
    distances = Chem.GetDistanceMatrix(source)
    rings = [set(int(index) for index in ring) for ring in source.GetRingInfo().AtomRings()]
    last_error = "no valid radius attempted"
    for radius in range(1, source.GetNumAtoms() + 1):
        keep = {
            atom.GetIdx()
            for atom in source.GetAtoms()
            if atom.GetAtomicNum() != 0
            and float(distances[attachment.GetIdx(), atom.GetIdx()]) <= radius
        }
        keep.add(dummy.GetIdx())
        complete_ring_atoms: set[int] = set()
        if attachment.GetIsAromatic():
            changed = True
            for ring in rings:
                if attachment.GetIdx() in ring:
                    complete_ring_atoms.update(ring)
            while changed:
                changed = False
                for ring in rings:
                    if complete_ring_atoms.intersection(ring) and not ring.issubset(
                        complete_ring_atoms
                    ):
                        complete_ring_atoms.update(ring)
                        changed = True
            keep.update(complete_ring_atoms)

        fragment = Chem.RWMol(source)
        for atom in fragment.GetAtoms():
            atom.SetIntProp("_xpoly_source_index", atom.GetIdx())
        for index in sorted(
            (index for index in range(source.GetNumAtoms()) if index not in keep),
            reverse=True,
        ):
            fragment.RemoveAtom(index)
        candidate = fragment.GetMol()
        for atom in candidate.GetAtoms():
            source_index = atom.GetIntProp("_xpoly_source_index")
            if atom.GetIsAromatic() and source_index not in complete_ring_atoms:
                atom.SetIsAromatic(False)
            if atom.GetAtomicNum() == 0:
                atom.SetAtomMapNum(1)
            else:
                atom.SetAtomMapNum(0)
        for bond in candidate.GetBonds():
            if not bond.GetIsAromatic():
                continue
            left = bond.GetBeginAtom().GetIntProp("_xpoly_source_index")
            right = bond.GetEndAtom().GetIntProp("_xpoly_source_index")
            if left not in complete_ring_atoms or right not in complete_ring_atoms:
                bond.SetIsAromatic(False)
                bond.SetBondType(Chem.BondType.SINGLE)
        try:
            Chem.SanitizeMol(candidate)
        except Exception as exc:  # RDKit reports the useful detail in the audit below.
            last_error = f"radius {radius}: {exc}"
            continue
        smiles = Chem.MolToSmiles(candidate, canonical=True)
        normalized = normalize_physical_cap(
            smiles,
            component_id=f"auto_resp_cap_{component.component_id}_port{port_number}",
        )
        generated_environment = _port_attachment_environment(normalized)
        source_environment = _port_attachment_environment(component, port_number)
        if not _resp_cap_matches_neighbor_first_shell(
            normalized, component, neighbor_port=port_number
        ):
            last_error = f"radius {radius}: generated first shell differs from source"
            continue
        return smiles, {
            "source_component": component.component_id,
            "source_port": port_number,
            "source_attachment_atom": _port_neighbor_local_names(component)[port_number],
            "radius": radius,
            "atom_count": candidate.GetNumHeavyAtoms(),
            "source_environment": source_environment,
            "generated_environment": generated_environment,
        }
    raise ValueError(
        f"Could not infer a valid first-shell RESP cap from {component.component_id} "
        f"port {port_number}: {last_error}"
    )


def infer_multi_edge_resp_caps(
    component: ComponentSpec,
) -> tuple[RespCapSpec, dict[str, Any]]:
    """Infer compact, first-shell-compatible caps for each ladder port."""

    interface = derive_backbone_interface(component.port_count)
    if interface.width < 2:
        raise ValueError("Multi-edge RESP inference requires paired interfaces")
    port_caps: dict[int, str] = {}
    records: list[dict[str, Any]] = []
    for right_port, left_port in interface.connection_pairs:
        for target_port, neighbor_port in (
            (left_port, right_port),
            (right_port, left_port),
        ):
            environment = _port_attachment_environment(component, neighbor_port)
            if environment is None:
                raise ValueError(f"Missing neighboring port {neighbor_port}")
            if (
                environment["attachment_element"] == "O"
                and environment["attachment_heavy_neighbor_elements"] == ["C"]
                and environment["attachment_bonds"] == [("C", 1.0)]
            ):
                cap = "c1ccccc1O[*:1]"
                policy = "minimal_phenoxy_first_shell"
            elif (
                environment["attachment_element"] == "C"
                and environment["attachment_aromatic"]
                and environment["attachment_bonds"] == [("C", 1.5), ("C", 1.5)]
            ):
                cap = "c1ccccc1[*:1]"
                policy = "minimal_phenyl_first_shell"
            else:
                cap, fragment = _subgraph_resp_cap(component, neighbor_port)
                if fragment["atom_count"] > 18:
                    raise ValueError(
                        "multi_edge_auto_resp_cap_too_large: "
                        f"port={neighbor_port} atoms={fragment['atom_count']}"
                    )
                policy = "bounded_source_subgraph"
            normalized_cap = normalize_physical_cap(
                cap, component_id=f"auto_resp_cap_port{target_port}"
            )
            if not _resp_cap_matches_neighbor_first_shell(
                normalized_cap, component, neighbor_port=neighbor_port
            ):
                raise ValueError(
                    "multi_edge_auto_resp_first_shell_mismatch: "
                    f"target_port={target_port} neighbor_port={neighbor_port}"
                )
            port_caps[target_port] = cap
            records.append(
                {
                    "target_port": target_port,
                    "neighbor_port": neighbor_port,
                    "cap": cap,
                    "policy": policy,
                    "source_environment": environment,
                    "source_attachment_atom": _port_neighbor_local_names(component)[neighbor_port],
                    "source_port": neighbor_port,
                    "neighbor_cu_library_indices": [0],
                    "accepted": True,
                }
            )
    paired_caps: list[tuple[str, str]] = []
    if interface.width == 2:
        Chem, _AllChem, _BondType = _rdkit()
        source = Chem.MolFromSmiles(component.normalized_smiles)

        def attachments(ports: tuple[int, ...]) -> list[Any]:
            return [
                next(
                    atom for atom in source.GetAtoms()
                    if atom.GetAtomicNum() == 0 and atom.GetAtomMapNum() == port
                ).GetNeighbors()[0]
                for port in ports
            ]

        right_atoms = attachments(interface.right_ports)
        left_atoms = attachments(interface.left_ports)
        left_aryl_pair = bool(
            all(port_caps[port] == "c1ccccc1[*:1]" for port in interface.left_ports)
            and all(atom.GetIsAromatic() for atom in right_atoms)
            and source.GetBondBetweenAtoms(right_atoms[0].GetIdx(), right_atoms[1].GetIdx())
        )
        left_oxygen_neighbors = [
            next(neighbor for neighbor in atom.GetNeighbors() if neighbor.GetAtomicNum() != 0)
            for atom in left_atoms
            if atom.GetSymbol() == "O" and len(atom.GetNeighbors()) == 2
        ]
        right_phenoxy_pair = bool(
            all(port_caps[port] == "c1ccccc1O[*:1]" for port in interface.right_ports)
            and len(left_oxygen_neighbors) == 2
            and source.GetBondBetweenAtoms(
                left_oxygen_neighbors[0].GetIdx(), left_oxygen_neighbors[1].GetIdx()
            )
        )
        for side, eligible, smiles, source_ports in (
            ("left", left_aryl_pair, "[*:1]c1c([*:2])cccc1", interface.right_ports),
            ("right", right_phenoxy_pair, "[*:1]Oc1c(O[*:2])cccc1", interface.left_ports),
        ):
            if not eligible:
                continue
            cap = normalize_ports(
                smiles, expected_ports=2, component_id=f"{side}_paired_resp_cap"
            )
            if any(
                not _resp_cap_matches_neighbor_first_shell(
                    cap, component, cap_port=i, neighbor_port=source_port
                )
                for i, source_port in enumerate(source_ports, start=1)
            ):
                raise ValueError(f"multi_edge_paired_resp_cap_mismatch: {side}")
            paired_caps.append((side, smiles))
    ordered = tuple(sorted(port_caps.items()))
    spec = RespCapSpec(
        0,
        "AUTO_MULTI_EDGE_FIRST_SHELL",
        port_caps[interface.left_ports[0]],
        port_caps[interface.right_ports[0]],
        ordered,
        tuple(paired_caps),
    )
    return spec, {
        "cu_library_index": 0,
        "cu_smiles": component.normalized_smiles,
        "ports": sorted(records, key=lambda row: row["target_port"]),
        "paired_caps": dict(paired_caps),
        "inference_policy": "single_cu_bounded_per_port_first_shell_v1",
        "accepted": True,
    }


def infer_directional_resp_caps(
    components: list[ComponentSpec], architecture: dict[str, Any]
) -> tuple[list[str], list[dict[str, Any]]]:
    """Infer one unambiguous left/right first-shell cap for every CU library row."""

    expanded = list(architecture.get("expanded_sequence", []))
    if not expanded:
        if architecture.get("mode") != "legacy_single_cru":
            raise ValueError(
                "Automatic RESP-cap inference requires an expanded chain sequence."
            )
        expanded = [
            {
                "cu_library_index": index,
                "left_neighbor_cu_library_index": (index - 1) % len(components),
                "right_neighbor_cu_library_index": (index + 1) % len(components),
                "terminal_state": "NORMAL",
            }
            for index in range(len(components))
        ]

    tokens: list[str] = []
    audits: list[dict[str, Any]] = []
    for cu_index in range(len(components)):
        occurrences = [
            row
            for row in expanded
            if int(row["cu_library_index"]) == cu_index
        ]
        side_results: dict[str, dict[str, Any]] = {}
        for side, neighbor_key, neighbor_port, excluded_terminal in (
            ("left", "left_neighbor_cu_library_index", 2, "START"),
            ("right", "right_neighbor_cu_library_index", 1, "END"),
        ):
            neighbor_indices = sorted(
                {
                    int(row[neighbor_key])
                    for row in occurrences
                    if row.get("terminal_state") != excluded_terminal
                    and row.get(neighbor_key) is not None
                }
            )
            if not neighbor_indices:
                raise ValueError(
                    f"CU{cu_index} {side} has no nonterminal neighbor from which "
                    "to infer a RESP cap; supply --resp-cap explicitly."
                )
            environments = [
                _port_attachment_environment(components[index], neighbor_port)
                for index in neighbor_indices
            ]
            signatures = {
                _attachment_environment_signature(environment)
                for environment in environments
            }
            if len(signatures) != 1:
                raise ValueError(
                    f"CU{cu_index} {side} occurs next to chemically different "
                    f"first-shell environments at CU indices {neighbor_indices}; "
                    "supply a directional --resp-cap explicitly or split the CU state."
                )
            cap, cap_audit = _subgraph_resp_cap(
                components[neighbor_indices[0]], neighbor_port
            )
            side_results[side] = {
                "cap": cap,
                "neighbor_cu_library_indices": neighbor_indices,
                **cap_audit,
            }
        token = f"[{side_results['left']['cap']},{side_results['right']['cap']}]"
        tokens.append(token)
        audits.append(
            {
                "cu_library_index": cu_index,
                "cu_smiles": components[cu_index].normalized_smiles,
                "left": side_results["left"],
                "right": side_results["right"],
                "input_token": token,
            }
        )
    return tokens, audits


def _same_local_atom_token(left: str, right: str) -> bool:
    def normalize(value: str) -> tuple[str, int] | None:
        match = re.fullmatch(r"([A-Za-z]+)0*(\d+)", value)
        if match is None:
            return None
        return match.group(1).upper(), int(match.group(2))

    return normalize(left) is not None and normalize(left) == normalize(right)


def confirm_automatic_resp_caps_after_ligpargen(
    package_dir: Path,
) -> dict[str, Any]:
    """Confirm that every environment used for an inferred cap received a BOSS type."""

    package_dir = package_dir.resolve()
    audit_path = package_dir / "automatic_resp_cap_assignment_audit.json"
    if not audit_path.is_file():
        return {
            "accepted": True,
            "requested": False,
            "performed": False,
            "typing_confirmation_status": "not_required_legacy_package",
            "typing_confirmation_accepted": True,
            "audit_path": None,
        }
    audit = read_json(audit_path)
    if not audit.get("requested"):
        audit.update(
            {
                "typing_confirmation_status": "not_required_for_user_caps",
                "typing_confirmation_accepted": True,
            }
        )
        write_json(audit_path, audit)
        return audit

    candidates = (
        package_dir / "boss_direct_full/crosslinked_atom_projection.csv",
        package_dir / "boss_direct_full/atom_projection.csv",
        package_dir / "ligpargen_full/crosslinked_atom_projection.csv",
        package_dir / "ligpargen_full/atom_projection.csv",
    )
    projection_path = next((path for path in candidates if path.is_file()), None)
    if projection_path is None:
        raise FileNotFoundError(
            "Academic-OPLS atom projection is unavailable for automatic RESP-cap confirmation."
        )
    with projection_path.open(newline="", encoding="utf-8") as handle:
        projection = list(csv.DictReader(handle))

    confirmations: list[dict[str, Any]] = []
    all_confirmed = True
    for entry in audit.get("entries", []):
        side_rows = (
            [
                (
                    "left" if int(row["target_port"]) <= len(entry["ports"]) // 2 else "right",
                    row,
                )
                for row in entry["ports"]
            ]
            if entry.get("ports")
            else [(side, entry[side]) for side in ("left", "right")]
        )
        for side, row in side_rows:
            atom_name = str(row["source_attachment_atom"])
            source_port = int(row["source_port"])
            attachment_element = str(
                row["source_environment"]["attachment_element"]
            )
            projected_atom_name = polymer_port_name(
                attachment_element, "left" if source_port == 1 else "right"
            )
            accepted_atom_names = {atom_name, projected_atom_name}
            for cu_index in row["neighbor_cu_library_indices"]:
                state_prefix = f"CU{int(cu_index)}_"
                matches = [
                    item
                    for item in projection
                    if str(
                        item.get("state", item.get("target_state", ""))
                    ).startswith(state_prefix)
                    and (
                        str(
                            item.get(
                                "rtp_atom_name", item.get("local_atom_name", "")
                            )
                        )
                        in accepted_atom_names
                        or _same_local_atom_token(
                            str(item.get("source_atom", "")).rsplit("_", 1)[-1],
                            atom_name,
                        )
                    )
                ]
                typed = sorted(
                    {
                        str(
                            item.get(
                                "source_ligpargen_type",
                                item.get("ligpargen_type", item.get("type", "")),
                            )
                        )
                        for item in matches
                        if item.get(
                            "source_ligpargen_type",
                            item.get("ligpargen_type", item.get("type", "")),
                        )
                    }
                )
                accepted = bool(matches) and bool(typed)
                all_confirmed = all_confirmed and accepted
                confirmations.append(
                    {
                        "target_cu_library_index": entry["cu_library_index"],
                        "side": side,
                        "target_port": row.get("target_port"),
                        "neighbor_cu_library_index": int(cu_index),
                        "source_attachment_atom": atom_name,
                        "projected_attachment_atom": projected_atom_name,
                        "inferred_cap": row["cap"],
                        "ligpargen_atom_types": typed,
                        "projection_occurrence_count": len(matches),
                        "accepted": accepted,
                    }
                )
    audit.update(
        {
            "typing_confirmation_status": (
                "confirmed_after_ligpargen_atom_typing"
                if all_confirmed
                else "failed_after_ligpargen_atom_typing"
            ),
            "typing_confirmation_accepted": all_confirmed,
            "ligpargen_atom_projection": str(projection_path),
            "typing_confirmations": confirmations,
            "inference_accepted": bool(audit.get("inference_accepted", True)),
            "accepted": bool(audit.get("inference_accepted", True))
            and all_confirmed,
        }
    )
    write_json(audit_path, audit)
    return audit


def infer_branch_port_roles(
    ordinary: ComponentSpec, branching: ComponentSpec
) -> BranchPortRoles:
    ordinary_ports = _port_neighbor_local_names(ordinary)
    branch_ports = _port_neighbor_local_names(branching)
    previous_candidates = [
        port
        for port, local_name in branch_ports.items()
        if local_name == ordinary_ports[1]
    ]
    next_candidates = [
        port
        for port, local_name in branch_ports.items()
        if local_name == ordinary_ports[2]
    ]
    if 1 in previous_candidates:
        previous_candidates = [1]
    if len(previous_candidates) != 1 or len(next_candidates) != 1:
        raise ValueError(
            "Could not infer branching-residue backbone ports from the ordinary "
            f"CU. ordinary_ports={ordinary_ports}, branch_ports={branch_ports}"
        )
    previous = previous_candidates[0]
    next_port = next_candidates[0]
    if previous == next_port:
        raise ValueError(
            "Branching-residue previous and next ports resolve to the same port; "
            f"ordinary_ports={ordinary_ports}, branch_ports={branch_ports}"
        )
    crosslink_ports = sorted(set(branch_ports) - {previous, next_port})
    if len(crosslink_ports) != 1:
        raise ValueError(
            "Could not infer the unique crosslinker port for the branching "
            f"residue. ordinary_ports={ordinary_ports}, branch_ports={branch_ports}"
        )
    return BranchPortRoles(previous, next_port, crosslink_ports[0])


def _set_instance_properties(mol: Any, instance: InstanceSpec) -> None:
    element_counts: Counter[str] = Counter()
    for atom in mol.GetAtoms():
        atom.SetProp("_xpoly_instance", instance.instance_id)
        atom.SetProp("_xpoly_component", instance.component.component_id)
        atom.SetProp(
            "_xpoly_component_smiles", instance.component.normalized_smiles
        )
        atom.SetProp("_xpoly_state", instance.residue_state)
        atom.SetIntProp("_xpoly_residue_index", instance.residue_index)
        atom.SetProp(
            "_xpoly_residue_instance",
            instance.residue_instance_id or instance.instance_id,
        )
        atom.SetIntProp(
            "_xpoly_component_slot",
            instance.component_slot if instance.component_slot is not None else -1,
        )
        atom.SetProp("_xpoly_project_role", instance.project_role or "")
        if atom.GetAtomicNum() == 0:
            atom.SetProp("_xpoly_atom_id", f"{instance.instance_id}_PORT{atom.GetAtomMapNum()}")
            atom.SetProp("_xpoly_local_name", f"PORT{atom.GetAtomMapNum()}")
            continue
        symbol = atom.GetSymbol()
        element_counts[symbol] += 1
        local_name = f"{symbol}{element_counts[symbol]}"
        atom.SetProp("_xpoly_local_name", local_name)
        atom.SetProp("_xpoly_atom_id", f"{instance.instance_id}_{local_name}")


def _combine_instances(instances: list[InstanceSpec]) -> Any:
    Chem, _AllChem, _BondType = _rdkit()
    combined = None
    for instance in instances:
        mol = Chem.MolFromSmiles(instance.component.normalized_smiles)
        if mol is None:
            raise ValueError(f"Could not parse {instance.component.normalized_smiles!r}.")
        _set_instance_properties(mol, instance)
        combined = mol if combined is None else Chem.CombineMols(combined, mol)
    if combined is None:
        raise ValueError("No molecular instances were supplied.")
    return Chem.RWMol(combined)


def _port_table(rw: Any) -> dict[tuple[str, int], tuple[int, int, Any]]:
    table: dict[tuple[str, int], tuple[int, int, Any]] = {}
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        key = (atom.GetProp("_xpoly_instance"), atom.GetAtomMapNum())
        neighbor = atom.GetNeighbors()[0]
        bond = rw.GetBondBetweenAtoms(atom.GetIdx(), neighbor.GetIdx())
        table[key] = (atom.GetIdx(), neighbor.GetIdx(), bond.GetBondType())
    return table


def mark_polymer_port_atoms(
    rw: Any,
    instances: list[InstanceSpec],
    connections: list[tuple[str, int, str, int, str]],
    ports: dict[tuple[str, int], tuple[int, int, Any]],
    *,
    explicit_roles: dict[tuple[str, int], str] | None = None,
) -> None:
    """Mark real left/right continuation atoms before dummy-port removal."""

    instance_lookup = {instance.instance_id: instance for instance in instances}
    def is_polymer_instance(instance: InstanceSpec) -> bool:
        return instance.component_slot is not None and instance.component_slot >= 0

    resolved = dict(explicit_roles or {})
    for instance in instances:
        # Ordinary CU components expose an even, left/right-symmetric port
        # interface. A reacted three-port branch residue keeps its historical
        # positional role inference below; its third port belongs to XLINK.
        if is_polymer_instance(instance) and instance.component.port_count % 2 == 0:
            interface = derive_backbone_interface(instance.component.port_count)
            for port in interface.left_ports:
                resolved.setdefault((instance.instance_id, port), "left")
            for port in interface.right_ports:
                resolved.setdefault((instance.instance_id, port), "right")

    # A three-port branch residue is resolved from its two ordered polymer
    # neighbors; the remaining port belongs to the crosslinker.
    for left_id, left_port, right_id, right_port, _source in connections:
        left = instance_lookup[left_id]
        right = instance_lookup[right_id]
        if not is_polymer_instance(left) or not is_polymer_instance(right):
            continue
        left_position = (left.residue_index, left.component_slot or 0)
        right_position = (right.residue_index, right.component_slot or 0)
        if left_position == right_position:
            continue
        if left_position < right_position:
            resolved.setdefault((left_id, left_port), "right")
            resolved.setdefault((right_id, right_port), "left")
        else:
            resolved.setdefault((left_id, left_port), "left")
            resolved.setdefault((right_id, right_port), "right")

    for (instance_id, port_number), side in resolved.items():
        if side not in {"left", "right"}:
            raise ValueError(
                f"Invalid polymer port side {side!r} for {(instance_id, port_number)}"
            )
        instance = instance_lookup.get(instance_id)
        if instance is None or not is_polymer_instance(instance):
            raise ValueError(
                "Polymer port roles may only reference retained component instances: "
                f"{(instance_id, port_number)}"
            )
        try:
            _dummy, neighbor_index, _bond_type = ports[(instance_id, port_number)]
        except KeyError as exc:
            raise ValueError(
                f"Polymer port role references a missing port: {(instance_id, port_number)}"
            ) from exc
        neighbor = rw.GetAtomWithIdx(neighbor_index)
        side_port_property = f"_xpoly_polymer_{side}_port_maps"
        existing_ports = (
            neighbor.GetProp(side_port_property).split(",")
            if neighbor.HasProp(side_port_property)
            else []
        )
        if str(port_number) not in existing_ports:
            neighbor.SetProp(
                side_port_property,
                ",".join([*existing_ports, str(port_number)]),
            )
        if neighbor.HasProp("_xpoly_polymer_port_side"):
            existing = neighbor.GetProp("_xpoly_polymer_port_side")
            if existing != side:
                # A one-atom repeat such as [*]C[*] has one real atom at both
                # boundaries and therefore cannot carry two distinct PDB names.
                neighbor.SetProp("_xpoly_polymer_port_side", "shared")
        else:
            neighbor.SetProp("_xpoly_polymer_port_side", side)


def assemble_model(
    instances: list[InstanceSpec],
    connections: list[tuple[str, int, str, int, str]],
    *,
    model_name: str,
    random_seed: int = 20260724,
    port_caps: dict[tuple[str, int], str] | None = None,
    polymer_port_roles: dict[tuple[str, int], str] | None = None,
    embed_geometry: bool = True,
) -> Any:
    Chem, AllChem, _BondType = _rdkit()
    preserve_multi_edge_bond_contract = any(
        instance.component_slot is not None
        and instance.component_slot >= 0
        and instance.component.port_count > 2
        for instance in instances
    )
    expanded_instances = list(instances)
    expanded_connections = list(connections)
    instance_lookup = {instance.instance_id: instance for instance in instances}
    for (parent_id, parent_port), raw_cap in (port_caps or {}).items():
        cap = _assembly_cap(raw_cap)
        if cap == "H":
            continue
        if parent_id not in instance_lookup:
            raise ValueError(f"RESP cap references missing instance {parent_id!r}.")
        parent = instance_lookup[parent_id]
        cap_id = f"{parent_id}_CAP{parent_port}"
        cap_component = normalize_ports(
            cap, expected_ports=1, component_id=f"resp_cap_{parent_id}_{parent_port}"
        )
        expanded_instances.append(
            InstanceSpec(
                cap_id,
                cap_component,
                parent.residue_state,
                parent.residue_index,
                "resp_cap",
                parent.residue_instance_id,
                -1,
            )
        )
        expanded_connections.append(
            (parent_id, parent_port, cap_id, 1, "RESP boundary cap")
        )

    rw = _combine_instances(expanded_instances)
    ports = _port_table(rw)
    mark_polymer_port_atoms(
        rw,
        expanded_instances,
        expanded_connections,
        ports,
        explicit_roles=polymer_port_roles,
    )
    consumed: set[tuple[str, int]] = set()
    for left_instance, left_port, right_instance, right_port, _source in expanded_connections:
        left_key = (left_instance, left_port)
        right_key = (right_instance, right_port)
        if left_key in consumed or right_key in consumed:
            raise ValueError(f"A molecular port was consumed more than once: {left_key}, {right_key}.")
        try:
            _left_dummy, left_neighbor, left_bond_type = ports[left_key]
            _right_dummy, right_neighbor, right_bond_type = ports[right_key]
        except KeyError as exc:
            raise ValueError(f"Connection references a missing port: {exc.args[0]}.") from exc
        if left_bond_type != right_bond_type:
            raise ValueError(
                f"Connection {left_key}->{right_key} has incompatible port bond types "
                f"{left_bond_type} and {right_bond_type}."
            )
        rw.AddBond(left_neighbor, right_neighbor, left_bond_type)
        consumed.update((left_key, right_key))

    # Remaining unconsumed ports become real-chain H caps after AddHs.
    dummy_indices = sorted(
        (atom.GetIdx() for atom in rw.GetAtoms() if atom.GetAtomicNum() == 0),
        reverse=True,
    )
    for atom_index in dummy_indices:
        rw.RemoveAtom(atom_index)
    mol = rw.GetMol()
    declared_atom_aromaticity = {
        atom.GetIdx(): atom.GetIsAromatic() for atom in mol.GetAtoms()
    }
    declared_bond_states = {
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()): (
            bond.GetBondType(),
            bond.GetIsAromatic(),
            bond.GetIsConjugated(),
        )
        for bond in mol.GetBonds()
    }
    Chem.SanitizeMol(mol)
    if preserve_multi_edge_bond_contract:
        # Closing two or more ports at one residue boundary creates rings. RDKit
        # may then apply a different aromaticity model than the mapped input
        # graph, for example turning PIM-1's aryl-ether C-O single bonds and
        # ether oxygens into aromatic atoms. The mapped CRU and its port bond
        # orders are the chemical contract, so retain the successfully
        # sanitized graph but restore those declared atom/bond states.
        for atom_index, is_aromatic in declared_atom_aromaticity.items():
            mol.GetAtomWithIdx(atom_index).SetIsAromatic(is_aromatic)
        for (begin, end), (bond_type, is_aromatic, is_conjugated) in (
            declared_bond_states.items()
        ):
            bond = mol.GetBondBetweenAtoms(begin, end)
            if bond is None:
                raise RuntimeError(
                    "A declared multi-edge bond disappeared during sanitization: "
                    f"{begin}-{end}."
                )
            bond.SetBondType(bond_type)
            bond.SetIsAromatic(is_aromatic)
            bond.SetIsConjugated(is_conjugated)
        mol.UpdatePropertyCache(strict=False)
    mol = Chem.AddHs(mol)

    hydrogen_counts: dict[str, int] = defaultdict(int)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1 or atom.HasProp("_xpoly_atom_id"):
            continue
        parent = atom.GetNeighbors()[0]
        parent_id = parent.GetProp("_xpoly_atom_id")
        hydrogen_counts[parent_id] += 1
        local_name = f"H{parent.GetProp('_xpoly_local_name')}{hydrogen_counts[parent_id]}"
        atom.SetProp("_xpoly_instance", parent.GetProp("_xpoly_instance"))
        atom.SetProp("_xpoly_component", parent.GetProp("_xpoly_component"))
        atom.SetProp("_xpoly_state", parent.GetProp("_xpoly_state"))
        atom.SetIntProp("_xpoly_residue_index", parent.GetIntProp("_xpoly_residue_index"))
        atom.SetProp(
            "_xpoly_residue_instance", parent.GetProp("_xpoly_residue_instance")
        )
        atom.SetIntProp(
            "_xpoly_component_slot", parent.GetIntProp("_xpoly_component_slot")
        )
        atom.SetProp("_xpoly_project_role", parent.GetProp("_xpoly_project_role"))
        atom.SetProp("_xpoly_local_name", local_name)
        atom.SetProp("_xpoly_atom_id", f"{parent.GetProp('_xpoly_instance')}_{local_name}")

    _assign_residue_local_names(mol)
    if not embed_geometry:
        mol.SetProp("_Name", model_name)
        return mol
    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    params.useRandomCoords = True
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise RuntimeError(f"RDKit embedding failed for {model_name}.")
    try:
        AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    except Exception:
        # Coordinates are used only to serialize the graph for Foyer.
        pass
    mol.SetProp("_Name", model_name)
    return mol


def _assign_residue_local_names(mol: Any) -> None:
    """Assign unique, compact atom names within each whole-CRU residue."""

    def component_name_key(atom: Any, slot: int) -> str:
        if atom.HasProp("_xpoly_component_smiles"):
            return atom.GetProp("_xpoly_component_smiles")
        if atom.HasProp("_xpoly_component"):
            return atom.GetProp("_xpoly_component")
        return f"slot:{slot}"

    def pdb_safe_name(
        candidate: str, residue: str, used_by_residue: dict[str, set[str]]
    ) -> str:
        used = used_by_residue[residue]
        if len(candidate) <= 4 and candidate not in used:
            used.add(candidate)
            return candidate
        # PDB atom names have four columns. Preserve readable legacy names
        # whenever possible and compact only overflow/collision cases. The
        # digest input is the chemistry-stable local identity, not a model-
        # specific atom id, so START/NORMAL/END projections remain aligned.
        for salt in range(4096):
            digest = hashlib.sha1(
                f"{candidate}:{salt}".encode("ascii")
            ).hexdigest().upper()
            compact = f"{candidate[0].upper()}{digest[:3]}"
            if compact not in used:
                used.add(compact)
                return compact
        raise ValueError(f"Could not allocate a PDB-safe atom name for {candidate}")

    # Equivalent CU graphs must expose the same atom names even when they have
    # different flattened CU indices.  Otherwise an RTP entry owned by residue
    # A can refer to +O01 while an equivalent next residue at a block junction
    # calls the same atom O161.  Use the first component slot carrying each
    # normalized graph as its chemistry-stable naming namespace.
    canonical_slot_by_smiles: dict[str, int] = {}
    for atom in mol.GetAtoms():
        slot = atom.GetIntProp("_xpoly_component_slot")
        if slot < 0:
            continue
        smiles = component_name_key(atom, slot)
        canonical_slot_by_smiles[smiles] = min(
            slot, canonical_slot_by_smiles.get(smiles, slot)
        )

    heavy_counts: dict[tuple[str, str, int], int] = defaultdict(int)
    hydrogen_counts: dict[tuple[str, str], int] = defaultdict(int)
    used_by_residue: dict[str, set[str]] = defaultdict(set)
    # Reserve stable, element-aware names for the real atoms attached to the
    # polymer continuation ports. Cross-residue RTP references must not depend
    # on which CU happens to be adjacent in a multiblock architecture.
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1 or not atom.HasProp("_xpoly_polymer_port_side"):
            continue
        side = atom.GetProp("_xpoly_polymer_port_side")
        if side == "shared":
            continue
        residue = atom.GetProp("_xpoly_residue_instance")
        atom.SetProp(
            "_xpoly_local_name",
            pdb_safe_name(
                polymer_port_name(atom.GetSymbol(), side), residue, used_by_residue
            ),
        )
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        if (
            atom.HasProp("_xpoly_local_name")
            and atom.HasProp("_xpoly_polymer_port_side")
            and atom.GetProp("_xpoly_polymer_port_side") != "shared"
        ):
            continue
        residue = atom.GetProp("_xpoly_residue_instance")
        role = atom.GetProp("_xpoly_project_role")
        slot = atom.GetIntProp("_xpoly_component_slot")
        symbol = atom.GetSymbol()
        if role == "resp_cap":
            namespace = "Q"
        elif role == "physical_cap":
            namespace = "T"
        elif slot >= 0:
            namespace = str(
                canonical_slot_by_smiles.get(
                    component_name_key(atom, slot), slot
                )
            )
        else:
            namespace = "X"
        key = (
            residue,
            symbol,
            -2
            if role == "resp_cap"
            else -3
            if role == "physical_cap"
            else int(namespace)
            if slot >= 0
            else slot,
        )
        heavy_counts[key] += 1
        candidate = (
            f"Q{symbol}{heavy_counts[key]}"
            if namespace == "Q"
            else f"T{symbol}{heavy_counts[key]}"
            if namespace == "T"
            else f"{symbol}{namespace}{heavy_counts[key]}"
        )
        atom.SetProp(
            "_xpoly_local_name",
            pdb_safe_name(candidate, residue, used_by_residue),
        )
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        residue = atom.GetProp("_xpoly_residue_instance")
        role = atom.GetProp("_xpoly_project_role")
        namespace = "Q" if role == "resp_cap" else "T" if role == "physical_cap" else "H"
        key = (residue, namespace)
        hydrogen_counts[key] += 1
        candidate = (
            f"QH{hydrogen_counts[key]}"
            if namespace == "Q"
            else f"TH{hydrogen_counts[key]}"
            if namespace == "T"
            else f"H{hydrogen_counts[key]:02d}"
        )
        atom.SetProp(
            "_xpoly_local_name",
            pdb_safe_name(candidate, residue, used_by_residue),
        )


def _sybyl_atom_type(atom: Any) -> str:
    symbol = atom.GetSymbol()
    if symbol == "C":
        if atom.GetIsAromatic():
            return "C.ar"
        if any(bond.GetBondTypeAsDouble() == 2.0 for bond in atom.GetBonds()):
            return "C.2"
        return "C.3"
    if symbol == "O":
        return "O.2" if any(bond.GetBondTypeAsDouble() == 2.0 for bond in atom.GetBonds()) else "O.3"
    if symbol == "N":
        return "N.ar" if atom.GetIsAromatic() else "N.3"
    return symbol


def write_model(mol: Any, out_dir: Path, *, prefix: str) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    out_dir.mkdir(parents=True, exist_ok=True)
    conformer = mol.GetConformer()
    positive_aromatic_ring_atoms: set[int] = set()
    positive_ring_descriptors: dict[int, set[tuple[int, int]]] = {}
    for ring in mol.GetRingInfo().AtomRings():
        if any(
            mol.GetAtomWithIdx(atom_index).GetIsAromatic()
            and mol.GetAtomWithIdx(atom_index).GetSymbol() == "N"
            and mol.GetAtomWithIdx(atom_index).GetFormalCharge() > 0
            for atom_index in ring
        ):
            positive_aromatic_ring_atoms.update(ring)
            descriptor = (
                len(ring),
                sum(
                    mol.GetAtomWithIdx(atom_index).GetSymbol() == "N"
                    for atom_index in ring
                ),
            )
            for atom_index in ring:
                positive_ring_descriptors.setdefault(atom_index, set()).add(descriptor)
    positive_aromatic_ring_context = set(positive_aromatic_ring_atoms)
    for atom_index in positive_aromatic_ring_atoms:
        for neighbor in mol.GetAtomWithIdx(atom_index).GetNeighbors():
            if neighbor.GetAtomicNum() == 1:
                positive_aromatic_ring_context.add(neighbor.GetIdx())
                positive_ring_descriptors.setdefault(neighbor.GetIdx(), set()).update(
                    positive_ring_descriptors.get(atom_index, set())
                )
    atom_names: dict[int, str] = {}
    provenance_rows: list[dict[str, Any]] = []
    for atom in mol.GetAtoms():
        atom_id = atom.GetProp("_xpoly_atom_id")
        mol2_name = f"{atom.GetSymbol()}_{atom_id}"
        atom_names[atom.GetIdx()] = mol2_name
        position = conformer.GetAtomPosition(atom.GetIdx())
        provenance_rows.append(
            {
                "atom_index": atom.GetIdx(),
                "mol2_name": mol2_name,
                "atom_id": atom_id,
                "element": atom.GetSymbol(),
                "formal_charge": atom.GetFormalCharge(),
                "positive_aromatic_ring_context": (
                    atom.GetIdx() in positive_aromatic_ring_context
                ),
                "positive_aromatic_ring_member": (
                    atom.GetIdx() in positive_aromatic_ring_atoms
                ),
                "positive_aromatic_ring_sizes": ",".join(
                    str(size)
                    for size, _nitrogen_count in sorted(
                        positive_ring_descriptors.get(atom.GetIdx(), set())
                    )
                ),
                "positive_aromatic_ring_nitrogen_counts": ",".join(
                    str(nitrogen_count)
                    for _size, nitrogen_count in sorted(
                        positive_ring_descriptors.get(atom.GetIdx(), set())
                    )
                ),
                "component_id": atom.GetProp("_xpoly_component"),
                "instance_id": atom.GetProp("_xpoly_instance"),
                "residue_instance_id": atom.GetProp("_xpoly_residue_instance"),
                "residue_state": atom.GetProp("_xpoly_state"),
                "residue_index": atom.GetIntProp("_xpoly_residue_index"),
                "local_atom_name": atom.GetProp("_xpoly_local_name"),
                "project_role": atom.GetProp("_xpoly_project_role"),
                "x": position.x,
                "y": position.y,
                "z": position.z,
            }
        )

    residue_ids = {
        residue_instance: index
        for index, residue_instance in enumerate(
            dict.fromkeys(row["residue_instance_id"] for row in provenance_rows), start=1
        )
    }
    mol2_path = out_dir / f"{prefix}.mol2"
    lines = [
        "@<TRIPOS>MOLECULE",
        mol.GetProp("_Name") if mol.HasProp("_Name") else prefix,
        f"{mol.GetNumAtoms()} {mol.GetNumBonds()} {len(residue_ids)} 0 0",
        "SMALL",
        "USER_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for row in provenance_rows:
        atom = mol.GetAtomWithIdx(row["atom_index"])
        lines.append(
            f"{row['atom_index'] + 1:>7} {row['mol2_name']:<28} "
            f"{row['x']:>11.5f} {row['y']:>11.5f} {row['z']:>11.5f} "
            f"{_sybyl_atom_type(atom):<6} {residue_ids[row['residue_instance_id']]:>4} "
            f"{row['residue_state'][:16]:<16} 0.0000"
        )
    lines.append("@<TRIPOS>BOND")
    for index, bond in enumerate(mol.GetBonds(), start=1):
        order = "ar" if bond.GetIsAromatic() else str(int(bond.GetBondTypeAsDouble()))
        lines.append(
            f"{index:>6} {bond.GetBeginAtomIdx() + 1:>5} "
            f"{bond.GetEndAtomIdx() + 1:>5} {order}"
        )
    lines.append("@<TRIPOS>SUBSTRUCTURE")
    for residue_instance, residue_id in residue_ids.items():
        first_atom = next(
            row["atom_index"] + 1
            for row in provenance_rows
            if row["residue_instance_id"] == residue_instance
        )
        lines.append(
            f"{residue_id:>6} {residue_instance[:16]:<16} "
            f"{first_atom:>5} RESIDUE 0 **** **** 0 ROOT"
        )
    mol2_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    provenance_path = out_dir / f"{prefix}_atom_provenance.csv"
    with provenance_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(provenance_rows[0]))
        writer.writeheader()
        writer.writerows(provenance_rows)

    graph_path = out_dir / f"{prefix}_graph.json"
    write_json(
        graph_path,
        {
            "nodes": provenance_rows,
            "edges": [
                {
                    "a": atom_names[bond.GetBeginAtomIdx()],
                    "b": atom_names[bond.GetEndAtomIdx()],
                    "order": "ar" if bond.GetIsAromatic() else bond.GetBondTypeAsDouble(),
                }
                for bond in mol.GetBonds()
            ],
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "model": mol.GetProp("_Name"),
        "atom_count": mol.GetNumAtoms(),
        "bond_count": mol.GetNumBonds(),
        "component_instance_count": len(
            {row["instance_id"] for row in provenance_rows}
        ),
        "residue_instance_count": len(residue_ids),
        "dummy_atoms_present": any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()),
        "mol2": str(mol2_path),
        "provenance_csv": str(provenance_path),
        "graph_json": str(graph_path),
        "accepted": mol.GetNumAtoms() > 0 and not any(
            atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()
        ),
    }
    write_json(out_dir / f"{prefix}_audit.json", audit)
    return audit


def _ordinary_instances(
    name: str,
    components: list[ComponentSpec],
    *,
    cru_copies: int = 3,
    chain_cu_sequence: list[int] | None = None,
    starting_cap_component: ComponentSpec | None = None,
    ending_cap_component: ComponentSpec | None = None,
    multi_edge_ending_cap: str = "H",
) -> tuple[list[InstanceSpec], list[tuple[str, int, str, int, str]], dict[str, str]]:
    if chain_cu_sequence:
        instances: list[InstanceSpec] = []
        projections: dict[str, str] = {}
        cu_instance_ids: list[str] = []
        for chain_index, component_index in enumerate(chain_cu_sequence):
            component = components[component_index]
            state_role = (
                "START"
                if chain_index == 0
                else "END"
                if chain_index == len(chain_cu_sequence) - 1
                else "NORMAL"
            )
            state = f"{name}_CRU_{state_role}"
            instance_id = f"P{chain_index}_CU{component_index}"
            residue_instance = f"P{chain_index}_RES"
            instances.append(
                InstanceSpec(
                    instance_id,
                    component,
                    state,
                    chain_index + 1,
                    state_role.lower(),
                    residue_instance,
                    component_index,
                )
            )
            cu_instance_ids.append(instance_id)
        instance_by_id = {row.instance_id: row for row in instances}
        connections: list[tuple[str, int, str, int, str]] = []
        for left_id, right_id in zip(cu_instance_ids, cu_instance_ids[1:]):
            left = instance_by_id[left_id]
            right = instance_by_id[right_id]
            connections.extend(
                adjacent_backbone_connections(
                    left_id,
                    left.component.port_count,
                    right_id,
                    right.component.port_count,
                    "expanded architecture CU bond",
                )
            )
        if starting_cap_component is not None:
            instances.insert(
                0,
                InstanceSpec(
                    "CAP_START",
                    starting_cap_component,
                    f"{name}_CRU_START",
                    1,
                    "physical_cap",
                    "P0_RES",
                    -1,
                ),
            )
            connections.insert(
                0,
                ("CAP_START", 1, cu_instance_ids[0], 1, "physical starting-cap bond"),
            )
        if ending_cap_component is not None:
            last_position = len(chain_cu_sequence) - 1
            instances.append(
                InstanceSpec(
                    "CAP_END",
                    ending_cap_component,
                    f"{name}_CRU_END",
                    last_position + 1,
                    "physical_cap",
                    f"P{last_position}_RES",
                    -1,
                )
            )
            connections.append(
                (cu_instance_ids[-1], 2, "CAP_END", 1, "physical ending-cap bond")
            )
        if multi_edge_ending_cap == "F":
            add_multi_edge_fluoro_end(
                instances,
                connections,
                terminal_instance=cu_instance_ids[-1],
                terminal_component=instance_by_id[cu_instance_ids[-1]].component,
            )
        return instances, connections, projections

    if cru_copies < 3:
        raise ValueError("An ordinary neighborhood model requires at least 3 CRUs")
    instances: list[InstanceSpec] = []
    projections: dict[str, str] = {}
    for cru_copy in range(cru_copies):
        residue_index = cru_copy + 1
        residue_instance_id = f"R{cru_copy}_CRU"
        if cru_copy == 0:
            state = f"{name}_CRU_START"
            role = "starting"
        elif cru_copy == cru_copies - 1:
            state = f"{name}_CRU_END"
            role = "ending"
        else:
            state = f"{name}_CRU_NORMAL"
            role = "normal"
        for cu_index, component in enumerate(components):
            instance_id = f"R{cru_copy}_CU{cu_index}"
            instances.append(
                InstanceSpec(
                    instance_id,
                    component,
                    state,
                    residue_index,
                    role,
                    residue_instance_id,
                    cu_index,
                )
            )
        projections[state] = residue_instance_id
    connections: list[tuple[str, int, str, int, str]] = []
    for left, right in zip(instances, instances[1:]):
        connections.extend(
            adjacent_backbone_connections(
                left.instance_id,
                left.component.port_count,
                right.instance_id,
                right.component.port_count,
                "ordered CU polymer bond",
            )
        )
    if multi_edge_ending_cap == "F":
        terminal = instances[-1]
        add_multi_edge_fluoro_end(
            instances,
            connections,
            terminal_instance=terminal.instance_id,
            terminal_component=terminal.component,
        )
    return instances, connections, projections


def _crosslinked_instances(
    name: str,
    components: list[ComponentSpec],
    branching: ComponentSpec,
    branching_index: int,
    crosslinker: ComponentSpec,
    branch_ports: BranchPortRoles,
) -> tuple[list[InstanceSpec], list[tuple[str, int, str, int, str]], dict[str, str]]:
    instances: list[InstanceSpec] = []
    connections: list[tuple[str, int, str, int, str]] = []
    branch_instances: dict[str, str] = {}
    residue_index = 0
    for chain in ("A", "B"):
        chain_instances: list[InstanceSpec] = []
        for cru_copy in range(3):
            residue_index += 1
            residue_instance_id = (
                f"{chain}_R1_CRU_BRANCH" if cru_copy == 1 else f"{chain}_R{cru_copy}_CRU"
            )
            if cru_copy == 0:
                state = f"{name}_CRU_START"
                role = None
            elif cru_copy == 1:
                state = f"{name}_CRU_BRANCH"
                role = "branch_A" if chain == "A" else "branch_B"
            else:
                state = f"{name}_CRU_END"
                role = None
            for cu_index, component in enumerate(components):
                is_branch = cru_copy == 1 and cu_index == branching_index
                instance_id = (
                    f"{chain}_R{cru_copy}_CU{cu_index}_BR"
                    if is_branch
                    else f"{chain}_R{cru_copy}_CU{cu_index}"
                )
                if is_branch:
                    instance = InstanceSpec(
                        instance_id,
                        branching,
                        state,
                        residue_index,
                        role,
                        residue_instance_id,
                        cu_index,
                    )
                    branch_instances[chain] = instance_id
                else:
                    instance = InstanceSpec(
                        instance_id,
                        component,
                        state,
                        residue_index,
                        role,
                        residue_instance_id,
                        cu_index,
                    )
                chain_instances.append(instance)
                instances.append(instance)

        for left, right in zip(chain_instances, chain_instances[1:]):
            left_port = (
                branch_ports.next
                if left.instance_id == branch_instances.get(chain)
                else 2
            )
            connections.append(
                (
                    left.instance_id,
                    left_port,
                    right.instance_id,
                    1,
                    f"chain {chain} ordered CU polymer bond",
                )
            )
    residue_index += 1
    linker = InstanceSpec(
        "XL",
        crosslinker,
        f"{name}_XLINK",
        residue_index,
        "crosslinker",
        "XL",
        None,
    )
    instances.append(linker)
    connections.extend(
        [
            (
                branch_instances["A"],
                branch_ports.crosslinker,
                "XL",
                1,
                "chain A branch to crosslinker",
            ),
            (
                branch_instances["B"],
                branch_ports.crosslinker,
                "XL",
                2,
                "chain B branch to crosslinker",
            ),
        ]
    )
    return instances, connections, {
        f"{name}_CRU_BRANCH": "A_R1_CRU_BRANCH",
        f"{name}_XLINK": "XL",
    }


def _project_atom_types(
    provenance_csv: Path,
    typing_audit: dict[str, Any],
    projections: dict[str, str],
    output_csv: Path,
) -> dict[str, Any]:
    typed_by_name = {
        row["name"]: row.get("type", "")
        for row in typing_audit.get("assigned_atom_types", [])
    }
    provenance = list(csv.DictReader(provenance_csv.open(encoding="utf-8")))
    rows: list[dict[str, Any]] = []
    for state, residue_instance_id in projections.items():
        for atom in provenance:
            if atom["residue_instance_id"] != residue_instance_id:
                continue
            atom_type = typed_by_name.get(atom["mol2_name"], "")
            rows.append(
                {
                    "residue_state": state,
                    "residue_instance_id": residue_instance_id,
                    "component_instance_id": atom["instance_id"],
                    "component_id": atom["component_id"],
                    "rtp_atom_name": atom["local_atom_name"],
                    "element": atom["element"],
                    "source_atom": atom["mol2_name"],
                    "atom_type": atom_type,
                    "typing_status": "foyer_assigned" if atom_type else "foyer_missing",
                }
            )
    with output_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else [
            "residue_state", "residue_instance_id", "component_instance_id",
            "component_id", "rtp_atom_name", "element", "source_atom",
            "atom_type", "typing_status",
        ])
        writer.writeheader()
        writer.writerows(rows)
    return {
        "projected_state_count": len(projections),
        "projected_atom_count": len(rows),
        "missing_atom_type_count": sum(not row["atom_type"] for row in rows),
        "output_csv": str(output_csv),
        "success": bool(rows) and all(row["atom_type"] for row in rows),
    }


def prepare_copolymer_foyer_xml(
    base_xml: Path,
    out_dir: Path,
    *,
    atom_types: set[str] | None = None,
) -> tuple[Path, dict[str, Any]]:
    """Add audited SMARTS overlays only when bundled definitions are insufficient.

    Older Foyer OPLS-AA XML files contain nonbonded entries for these atom
    types but no chemical definitions. Modern Foyer releases already provide
    reviewed definitions, which must be preserved unchanged. Some validated
    polymer test cases also expose narrow missing environments in the bundled
    definitions; those overlays are written to the run directory and audited
    explicitly instead of editing the source force field.
    """
    all_replacements = {
        "opls_186": (
            '<Type name="opls_186" class="OS" element="O" mass="15.9994" '
            'def="[O;X2](C)[C;%opls_193](O)(C)H" overrides="opls_180" '
            'desc="O in acetal ether, explicitly bonded to two carbons; '
            'audited CrossParGen SMARTS correction"/>'
        ),
        "opls_193": (
            '<Type name="opls_193" class="CO" element="C" mass="12.011" '
            'def="[C;X4](O)(O)(C)H" overrides="opls_158" '
            'desc="C(HCO2), acetal OCHRO; audited CrossParGen precedence correction"/>'
        ),
        "opls_137": (
            '<Type name="opls_137" class="CT" element="C" mass="12.01100" '
            'def="[C;X4](C)(C)([C,N])H" '
            'desc="alkane CH or polymer-backbone CH bonded to a five-membered '
            'aromatic N; audited CrossParGen SMARTS extension"/>'
        ),
        "opls_908": (
            '<Type name="opls_908" class="CT" element="C" mass="12.011" '
            'def="[C;X4]([H])([H])([C;X4])([N;X3]([C;X4])([C;X4]))" '
            'desc="CH2(N) tertiary aliphatic amines" '
            'doi="10.1021/ct200731v"/>'
        ),
        "opls_542": (
            '<Type name="opls_542" class="NA" element="N" mass="14.0067" '
            'def="[N;X3;r5]1[C;X3;r5][C;X3;r5][C;X3;r5][C;X3;r5]1" '
            'desc="N in N-H or N-substituted pyrrole; audited CrossParGen SMARTS '
            'extension"/>'
        ),
        "opls_557": (
            '<Type name="opls_557" class="NA" element="N" mass="14.0067" '
            'def="[N;X3;r5]1([C;X4](C)(C)H)[C;X3;r5]'
            '[N;X2,X3;r5][C;X3;r5][C;X3;r5]1" '
            'desc="N1 in N-H or N-substituted imidazole; native GROMACS '
            'OPLS-AA type with audited CrossParGen SMARTS"/>'
        ),
        "opls_558": (
            '<Type name="opls_558" class="CR" element="C" mass="12.011" '
            'def="[C;X3;r5]([N;%opls_557,%xpoly_opls_557_terminal])'
            '([N;%opls_559])" '
            'desc="C2 in imidazole; native GROMACS OPLS-AA type with audited '
            'CrossParGen SMARTS"/>'
        ),
        "opls_559": (
            '<Type name="opls_559" class="NB" element="N" mass="14.0067" '
            'def="[N;X2,X3;r5;!%opls_557;!%xpoly_opls_557_terminal]1'
            '[C;X3;r5][C;X3;r5]'
            '[N;%opls_557,%xpoly_opls_557_terminal][C;X3;r5]1" '
            'desc="N3 in neutral or substituted imidazolium environment; '
            'native GROMACS OPLS-AA imidazole analog with audited CrossParGen SMARTS"/>'
        ),
        "opls_560": (
            '<Type name="opls_560" class="CV" element="C" mass="12.011" '
            'def="[C;X3;r5]([N;%opls_559])([C;X3;r5])" '
            'desc="C4 in imidazole; native GROMACS OPLS-AA type with audited '
            'CrossParGen SMARTS"/>'
        ),
        "opls_561": (
            '<Type name="opls_561" class="CW" element="C" mass="12.011" '
            'def="[C;X3;r5]([N;%opls_557,%xpoly_opls_557_terminal])'
            '([C;X3;r5])" '
            'desc="C5 in imidazole; native GROMACS OPLS-AA type with audited '
            'CrossParGen SMARTS"/>'
        ),
        "opls_562": (
            '<Type name="opls_562" class="H" element="H" mass="1.008" '
            'def="H[N;%opls_557]" desc="H1 in imidazole; native GROMACS '
            'OPLS-AA type with audited CrossParGen SMARTS"/>'
        ),
        "opls_563": (
            '<Type name="opls_563" class="HA" element="H" mass="1.008" '
            'def="H[C;%opls_558]" overrides="opls_144" '
            'desc="H2 in imidazole; native GROMACS '
            'OPLS-AA type with audited CrossParGen SMARTS"/>'
        ),
        "opls_564": (
            '<Type name="opls_564" class="HA" element="H" mass="1.008" '
            'def="H[C;%opls_560]" overrides="opls_144" '
            'desc="H4 in imidazole; native GROMACS '
            'OPLS-AA type with audited CrossParGen SMARTS"/>'
        ),
        "opls_565": (
            '<Type name="opls_565" class="HA" element="H" mass="1.008" '
            'def="H[C;%opls_561]" overrides="opls_144" '
            'desc="H5 in imidazole; native GROMACS '
            'OPLS-AA type with audited CrossParGen SMARTS"/>'
        ),
        "opls_474": (
            '<Type name="opls_474" class="SY" element="S" mass="32.06" '
            'def="[S;X4]([C;X4])([O;X1])([O;X1])([O;X1])" '
            'desc="S in alkyl sulfonate mapped to native SY OPLS-AA class; '
            'audited CrossParGen chemical-analog SMARTS"/>'
        ),
        "opls_475": (
            '<Type name="opls_475" class="OY" element="O" mass="15.9994" '
            'def="[O;X1][S;%opls_474]" desc="resonance-equivalent O in alkyl '
            'sulfonate mapped to native OY OPLS-AA class; audited CrossParGen '
            'chemical-analog SMARTS"/>'
        ),
        "opls_471": (
            '<Type name="opls_471" class="C" element="C" mass="12.011" '
            'def="[C;X3]([O;X1])([O;X2])[C;X3;r6]" '
            'desc="carbonyl C in aryl ester; audited CrossParGen SMARTS overlay"/>'
        ),
        "opls_466": (
            '<Type name="opls_466" class="O_2" element="O" mass="15.9994" '
            'def="[O;X1][C;%opls_471]" '
            'desc="carbonyl O in ester; audited CrossParGen SMARTS overlay"/>'
        ),
        "opls_467": (
            '<Type name="opls_467" class="OS" element="O" mass="15.9994" '
            'def="[O;X2]([C;%opls_471])[C;X4]" overrides="opls_180" '
            'desc="single-bond O in alkyl aryl ester; audited CrossParGen SMARTS overlay"/>'
        ),
        "opls_244": (
            '<Type name="opls_244" class="CT" element="C" mass="12.011" '
            'def="[C;X4](H)(H)([N;%opls_238])([N;%opls_238])" '
            'desc="methylene C between two secondary amide N atoms; '
            'audited CrossParGen MBAA overlay"/>'
        ),
        "opls_246": (
            '<Type name="opls_246" class="opls_246" element="C" mass="12.011" '
            'def="[C;X4](C)(C)(H)[N;%opls_239]" overrides="opls_137" '
            'desc="tertiary-amide N-CHR2 carbon; native GROMACS OPLS-AA '
            'type with audited CrossParGen SMARTS"/>'
        ),
    }
    replacements = {
        atom_type: replacement
        for atom_type, replacement in all_replacements.items()
        if atom_types is None or atom_type in atom_types
    }
    source = base_xml.read_text(encoding="utf-8")
    updated = source
    replace_existing_types = {
        "opls_137", "opls_186", "opls_193", "opls_542", "opls_908"
    }
    matched_counts: dict[str, int] = {}
    applied_counts: dict[str, int] = {}
    for atom_type, replacement in replacements.items():
        pattern = re.compile(rf'<Type name="{atom_type}"[^>]*/>')
        matches = list(pattern.finditer(updated))
        matched_counts[atom_type] = len(matches)
        if len(matches) != 1:
            raise ValueError(
                f"Expected exactly one {atom_type} AtomTypes entry in {base_xml}; "
                f"found {len(matches)}."
            )
        existing = matches[0].group(0)
        if (
            re.search(r"\bdef\s*=", existing)
            and atom_type not in replace_existing_types
        ):
            applied_counts[atom_type] = 0
            continue
        updated, count = pattern.subn(replacement, updated, count=1)
        applied_counts[atom_type] = count

    alias_definitions: dict[str, dict[str, str]] = {}
    if atom_types is None or "opls_557" in atom_types:
        alias_name = "xpoly_opls_557_terminal"
        alias_type = (
            f'<Type name="{alias_name}" class="NA" element="N" mass="14.0067" '
            'def="[N;X3;r5]1([C;X4](H)(H)[C;X4](H)(H)'
            '[C;X4]([N;r5]))[C;X3;r5][N;X2,X3;r5]'
            '[C;X3;r5][C;X3;r5]1" '
            'desc="terminal-CU N1 context alias for native GROMACS opls_557; '
            'audited CrossParGen SMARTS"/>'
        )
        alias_nonbonded = (
            f'<Atom type="{alias_name}" charge="-0.257" sigma="0.325" '
            'epsilon="0.71128"/>'
        )
        if f'name="{alias_name}"' not in updated:
            if updated.count("</AtomTypes>") != 1 or updated.count("</NonbondedForce>") != 1:
                raise ValueError(
                    f"Could not install {alias_name} into malformed Foyer XML {base_xml}."
                )
            updated = updated.replace(
                "</AtomTypes>", f"  {alias_type}\n </AtomTypes>", 1
            )
            updated = updated.replace(
                "</NonbondedForce>", f"  {alias_nonbonded}\n </NonbondedForce>", 1
            )
            alias_definitions[alias_name] = {
                "foyer_type": alias_name,
                "gromacs_atom_type": "opls_557",
                "gromacs_bonded_class": "NA",
                "scope": "terminal_CU_N1_context_only",
            }

    if atom_types is None or "opls_908" in atom_types:
        for ring_size in (5, 6):
            ring_carbon_alias = f"xpoly_opls_908_aromatic_ring{ring_size}_n"
            ring_hydrogen_alias = f"xpoly_opls_911_aromatic_ring{ring_size}_n"
            ring_carbon_type = (
                f'<Type name="{ring_carbon_alias}" class="CT" element="C" '
                'mass="12.011" '
                f'def="[C;X4](H)(H)(C)[N;X3;r{ring_size}]'
                f'([C;X3;r{ring_size}])([C;X3;r{ring_size}])" '
                f'desc="CH2 attached to an aromatic {ring_size}-membered-ring N '
                'with two ring X3 neighbors; audited CrossParGen context alias"/>'
            )
            ring_carbon_nonbonded = (
                f'<Atom type="{ring_carbon_alias}" charge="0.09" '
                'sigma="0.35" epsilon="0.276144"/>'
            )
            ring_hydrogen_type = (
                f'<Type name="{ring_hydrogen_alias}" class="HC" element="H" '
                'mass="1.008" '
                f'def="H[C;%{ring_carbon_alias}]" overrides="opls_140" '
                'desc="H on the aromatic-ring-N-adjacent CH2 context alias"/>'
            )
            ring_hydrogen_nonbonded = (
                f'<Atom type="{ring_hydrogen_alias}" charge="0.06" '
                'sigma="0.25" epsilon="0.06276"/>'
            )
            for alias_type, alias_nonbonded in (
                (ring_carbon_type, ring_carbon_nonbonded),
                (ring_hydrogen_type, ring_hydrogen_nonbonded),
            ):
                alias_name_match = re.search(r'name="([^"]+)"', alias_type)
                if alias_name_match is None:
                    raise ValueError("Malformed Foyer context alias definition.")
                current_alias_name = alias_name_match.group(1)
                if f'name="{current_alias_name}"' not in updated:
                    if updated.count("</AtomTypes>") != 1 or updated.count(
                        "</NonbondedForce>"
                    ) != 1:
                        raise ValueError(
                            f"Could not install {current_alias_name} into malformed "
                            f"Foyer XML {base_xml}."
                        )
                    updated = updated.replace(
                        "</AtomTypes>", f"  {alias_type}\n </AtomTypes>", 1
                    )
                    updated = updated.replace(
                        "</NonbondedForce>",
                        f"  {alias_nonbonded}\n </NonbondedForce>",
                        1,
                    )
            alias_definitions[ring_carbon_alias] = {
                "foyer_type": ring_carbon_alias,
                "gromacs_atom_type": "opls_908",
                "gromacs_bonded_class": "CT",
                "scope": f"aromatic_ring{ring_size}_N_adjacent_CH2_only",
            }
            alias_definitions[ring_hydrogen_alias] = {
                "foyer_type": ring_hydrogen_alias,
                "gromacs_atom_type": "opls_911",
                "gromacs_bonded_class": "HC",
                "scope": (
                    f"hydrogen_on_aromatic_ring{ring_size}_N_adjacent_CH2_only"
                ),
            }

    # Stock Foyer OPLS-AA definitions overlap for O-C(=O)-N carbamate
    # junctions: the carbonyl carbon satisfies both the amide and ester
    # SMARTS, and the stock amide oxygen SMARTS does not require X1.  Keep
    # the force-field parameters native by using narrow run-local context
    # aliases that project back to exact GROMACS OPLS-AA atom-type rows.
    if atom_types is None or "opls_235" in atom_types:
        context_aliases = (
            (
                "xpoly_opls_235_carbamate",
                "C",
                "C",
                "12.011",
                '[C;X3]([O;X1])([O;X2])([N;X3])',
                "opls_235,opls_465,opls_277",
                "0.500",
                "0.375",
                "0.43932",
                "opls_235",
                "O-C(=O)-N carbamate carbonyl carbon",
            ),
            (
                "xpoly_opls_236_carbamate",
                "O",
                "O",
                "15.9994",
                '[O;X1][C;%xpoly_opls_235_carbamate]',
                "opls_236,opls_466,opls_278",
                "-0.500",
                "0.296",
                "0.87864",
                "opls_236",
                "O-C(=O)-N carbamate carbonyl oxygen",
            ),
            (
                "xpoly_opls_467_carbamate",
                "OS",
                "O",
                "15.9994",
                '[O;X2]([C;%xpoly_opls_235_carbamate])([C])',
                "opls_180,opls_236,opls_467",
                "-0.330",
                "0.300",
                "0.71128",
                "opls_467",
                "single-bond oxygen in an O-C(=O)-N carbamate junction",
            ),
            (
                "xpoly_opls_242_secondary_amide_ch2",
                "CT",
                "C",
                "12.011",
                '[C;X4](H)(H)(C)[N;%opls_238]',
                "opls_135,opls_136,opls_242,opls_245",
                "0.020",
                "0.350",
                "0.276144",
                "opls_242",
                "methylene attached to a secondary amide nitrogen",
            ),
        )
        for (
            alias_name,
            alias_class,
            element,
            mass,
            smarts,
            overrides,
            charge,
            sigma,
            epsilon,
            gromacs_type,
            description,
        ) in context_aliases:
            alias_type = (
                f'<Type name="{alias_name}" class="{alias_class}" '
                f'element="{element}" mass="{mass}" def="{smarts}" '
                f'overrides="{overrides}" desc="{description}; audited '
                'CrossParGen context alias"/>'
            )
            alias_nonbonded = (
                f'<Atom type="{alias_name}" charge="{charge}" '
                f'sigma="{sigma}" epsilon="{epsilon}"/>'
            )
            if f'name="{alias_name}"' not in updated:
                if updated.count("</AtomTypes>") != 1 or updated.count(
                    "</NonbondedForce>"
                ) != 1:
                    raise ValueError(
                        f"Could not install {alias_name} into malformed Foyer "
                        f"XML {base_xml}."
                    )
                updated = updated.replace(
                    "</AtomTypes>", f"  {alias_type}\n </AtomTypes>", 1
                )
                updated = updated.replace(
                    "</NonbondedForce>",
                    f"  {alias_nonbonded}\n </NonbondedForce>",
                    1,
                )
            alias_definitions[alias_name] = {
                "foyer_type": alias_name,
                "gromacs_atom_type": gromacs_type,
                "scope": description,
                "parameter_source": "native_gromacs_parameter",
                "assignment_source": "generated_smarts_context_alias",
            }

    overlay_dir = out_dir / "foyer_overlay"
    overlay_dir.mkdir(parents=True, exist_ok=True)
    applied = any(applied_counts.values()) or bool(alias_definitions)
    if applied:
        output = overlay_dir / "oplsaa_xpoly_overlays.xml"
        output.write_text(updated, encoding="utf-8")
    else:
        output = base_xml
    audit = {
        "created_at": utc_timestamp(),
        "phase": "copolymer_foyer_overlay",
        "base_xml": str(base_xml),
        "output_xml": str(output),
        "base_sha256": hashlib.sha256(source.encode("utf-8")).hexdigest(),
        "output_sha256": hashlib.sha256(updated.encode("utf-8")).hexdigest(),
        "modified_atom_types": replacements,
        "candidate_atom_types": replacements,
        "applied_atom_types": sorted(
            [atom_type for atom_type, count in applied_counts.items() if count]
            + list(alias_definitions)
        ),
        "matched_counts": matched_counts,
        "replacement_counts": applied_counts,
        "foyer_context_aliases": alias_definitions,
        "overlay_classifications": {
            atom_type: (
                "native_gromacs_parameter/generated_smarts_assignment"
                if atom_type.startswith("opls_55")
                or atom_type
                in {"opls_137", "opls_186", "opls_193", "opls_542", "opls_908"}
                else "native_gromacs_parameter/chemical_analog_smarts_assignment"
                if atom_type in {"opls_474", "opls_475"}
                else "native_gromacs_parameter/generated_smarts_assignment"
            )
            for atom_type, count in applied_counts.items()
            if count
        }
        | {
            alias_name: "native_gromacs_parameter/context_alias_assignment"
            for alias_name in alias_definitions
        },
        "applied": applied,
        "validation_level": "provisional" if applied else "not_applied",
        "scope": (
            "Run-local OPLS-AA AtomType SMARTS overlays only; existing "
            "nonbonded values and bonded parameters are preserved. Overlay "
            "usage remains visible in force-field suitability audits."
        ),
        "accepted": all(count == 1 for count in matched_counts.values()),
    }
    write_json(overlay_dir / "aryl_ester_overlay_audit.json", audit)
    write_json(overlay_dir / "copolymer_foyer_overlay_audit.json", audit)
    return output, audit


def prepare_aryl_ester_foyer_xml(base_xml: Path, out_dir: Path) -> tuple[Path, dict[str, Any]]:
    return prepare_copolymer_foyer_xml(
        base_xml,
        out_dir,
        atom_types={"opls_466", "opls_467", "opls_471"},
    )


def _residue_state_plan(
    name: str,
    components: list[ComponentSpec],
    branching_index: int | None,
    *,
    starting_cap: str,
    ending_cap: str,
    resp_cap: str,
) -> dict[str, Any]:
    composition = [
        {
            "component_index": index,
            "component_smiles": component.normalized_smiles,
        }
        for index, component in enumerate(components)
    ]
    states = [
        {
            "state": f"{name}_CRU_START",
            "role": "starting",
            "composition": composition,
            "cap": starting_cap,
        },
        {
            "state": f"{name}_CRU_NORMAL",
            "role": "normal",
            "composition": composition,
        },
        {
            "state": f"{name}_CRU_END",
            "role": "ending",
            "composition": composition,
            "cap": ending_cap,
        },
    ]
    if branching_index is not None:
        states.extend(
            [
                {
                    "state": f"{name}_CRU_BRANCH",
                    "role": "post_reaction_branching",
                    "composition": [
                        {
                            "component_index": index,
                            "component_smiles": (
                                "branching_residue"
                                if index == branching_index
                                else component.normalized_smiles
                            ),
                        }
                        for index, component in enumerate(components)
                    ],
                    "replaced_component_index": branching_index,
                },
                {
                    "state": f"{name}_XLINK",
                    "role": "post_reaction_crosslinker",
                },
            ]
        )
    return {
        "created_at": utc_timestamp(),
        "polymer": name,
        "ordered_cu_count": len(components),
        "real_caps": {"starting": starting_cap, "ending": ending_cap},
        "resp_cap": resp_cap,
        "residue_state_count": len(states),
        "residue_states": states,
    }


def _write_xyz_and_orca_input(
    mol: Any,
    out_dir: Path,
    *,
    model_id: str,
    net_charge: int,
    multiplicity: int = 1,
) -> tuple[Path, Path, Path, dict[str, Any]]:
    conformer = mol.GetConformer()
    xyz_path = out_dir / f"{model_id}_initial.xyz"
    xyz_lines = [str(mol.GetNumAtoms()), model_id]
    for atom in mol.GetAtoms():
        point = conformer.GetAtomPosition(atom.GetIdx())
        xyz_lines.append(
            f"{atom.GetSymbol():<2} {point.x:>16.8f} {point.y:>16.8f} {point.z:>16.8f}"
        )
    xyz_path.write_text("\n".join(xyz_lines) + "\n", encoding="utf-8")

    formal_negative_atoms = [
        {
            "atom_index": atom.GetIdx(),
            "element": atom.GetSymbol(),
            "formal_charge": atom.GetFormalCharge(),
            "atom_id": atom.GetProp("_xpoly_atom_id"),
        }
        for atom in mol.GetAtoms()
        if atom.GetFormalCharge() < 0
    ]
    diffuse_opt_basis_required = bool(formal_negative_atoms)
    opt_basis = "6-31+G(d,p)" if diffuse_opt_basis_required else "6-31G(d,p)"
    opt_inp_path = out_dir / f"{model_id}_optfreq.inp"
    optimized_xyz_path = out_dir / f"{model_id}_optfreq.xyz"
    opt_inp_path.write_text(
        "\n".join(
            [
                "# Generated by crosspargen RESP model builder.",
                "# Gas-phase geometry optimization and harmonic frequency gate.",
                f"! B3LYP {opt_basis} Opt Freq TightSCF",
                "%pal nprocs 8 end",
                "%maxcore 1200",
                "%geom",
                "  MaxIter 300",
                "end",
                "",
                f"* xyzfile {net_charge} {multiplicity} {xyz_path.name}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    resp_inp_path = out_dir / f"{model_id}_resp.inp"
    resp_inp_path.write_text(
        "\n".join(
            [
                "# Generated by crosspargen RESP model builder.",
                "# Gas-phase RESP single point on the optimized geometry.",
                "! B3LYP 6-311++G(d,p) RESP TightSCF",
                "%pal nprocs 8 end",
                "%maxcore 1200",
                "%chelpg",
                "  RESPPENALTY HYPERBOLIC",
                "  RESPWA 0.0005",
                "  RESPWB 0.1",
                "end",
                "",
                f"* xyzfile {net_charge} {multiplicity} {optimized_xyz_path.name}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    protocol = {
        "version": "xpoly_resp_gas_b3lyp_v2",
        "functional": "B3LYP",
        "solvent_model": None,
        "phase": "gas",
        "formal_negative_center_present": diffuse_opt_basis_required,
        "formal_negative_atoms": formal_negative_atoms,
        "opt_freq": {
            "basis": opt_basis,
            "route": f"B3LYP/{opt_basis} Opt Freq TightSCF",
            "input": str(opt_inp_path),
            "output": str(out_dir / f"{model_id}_optfreq.out"),
            "optimized_geometry": str(optimized_xyz_path),
        },
        "resp": {
            "basis": "6-311++G(d,p)",
            "route": "B3LYP/6-311++G(d,p) RESP TightSCF",
            "input": str(resp_inp_path),
            "output": str(out_dir / f"{model_id}_resp.out"),
            "geometry_source": str(optimized_xyz_path),
            "resp_penalty": "HYPERBOLIC",
            "respwa": 0.0005,
            "respwb": 0.1,
        },
    }
    return xyz_path, opt_inp_path, resp_inp_path, protocol


def _formula_from_mol(mol: Any) -> str:
    counts = Counter(atom.GetSymbol() for atom in mol.GetAtoms())
    order = ["C", "H"] + sorted(symbol for symbol in counts if symbol not in {"C", "H"})
    return "".join(
        symbol + (str(counts[symbol]) if counts[symbol] != 1 else "")
        for symbol in order
        if counts[symbol]
    )


def _canonical_component_smiles(component: ComponentSpec) -> str:
    Chem, _AllChem, _BondType = _rdkit()
    mol = Chem.MolFromSmiles(component.normalized_smiles)
    if mol is None:
        raise ValueError(f"Could not parse {component.normalized_smiles!r}.")
    return Chem.MolToSmiles(mol, canonical=True)


def _resp_equivalence_key(
    *,
    component: ComponentSpec,
    left_cap: str,
    right_cap: str,
    charge: int,
    state_type: str,
    related_components: tuple[ComponentSpec, ...] = (),
    port_resp_caps: tuple[tuple[int, str], ...] = (),
    paired_resp_caps: tuple[tuple[str, str], ...] = (),
    physical_end_cap: str = "H",
) -> str:
    payload = {
        "canonical_structure": _canonical_component_smiles(component),
        "left_resp_cap": _canonicalize_cap(left_cap),
        "right_resp_cap": _canonicalize_cap(right_cap),
        "charge": charge,
        "state_type": state_type,
        "related_structures": [
            _canonical_component_smiles(item) for item in related_components
        ],
    }
    if port_resp_caps:
        payload["port_resp_caps"] = port_resp_caps
    if paired_resp_caps:
        payload["paired_resp_caps"] = paired_resp_caps
    if physical_end_cap != "H":
        payload["physical_end_cap"] = physical_end_cap
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:16]


def _embedding_seed_from_equivalence_key(key: str) -> int:
    """Return a stable positive RDKit seed for one chemical RESP model."""
    digest = hashlib.sha256(f"CrossParGen-resp-embedding:{key}".encode("utf-8")).hexdigest()
    return 1 + int(digest[:8], 16) % 2_147_483_646


def _equivalence_suggestions(mol: Any) -> list[dict[str, Any]]:
    Chem, _AllChem, _BondType = _rdkit()
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    groups: dict[tuple[int, str], list[str]] = defaultdict(list)
    for atom, rank in zip(mol.GetAtoms(), ranks):
        role = (
            "resp_cap"
            if atom.GetProp("_xpoly_project_role") == "resp_cap"
            else "retained"
        )
        groups[(rank, role)].append(atom.GetProp("_xpoly_atom_id"))
    suggestions = []
    for index, ((_rank, role), atom_ids) in enumerate(
        sorted(groups.items(), key=lambda item: (item[0][1], item[0][0])), start=1
    ):
        if len(atom_ids) < 2:
            continue
        suggestions.append(
            {
                "group_id": f"EQ{index:03d}",
                "region": role,
                "atom_ids": sorted(atom_ids),
                "constraint": "equal_charge",
                "status": "automatic_suggestion_user_overridable",
            }
        )
    return suggestions


def _ordinary_resp_instances(
    name: str,
    components: list[ComponentSpec],
    *,
    state: str,
    residue_group: str,
) -> tuple[list[InstanceSpec], list[tuple[str, int, str, int, str]]]:
    instances = [
        InstanceSpec(
            f"{residue_group}_CU{cu_index}",
            component,
            state,
            1,
            "retained",
            residue_group,
            cu_index,
        )
        for cu_index, component in enumerate(components)
    ]
    connections: list[tuple[str, int, str, int, str]] = []
    for left, right in zip(instances, instances[1:]):
        connections.extend(
            adjacent_backbone_connections(
                left.instance_id,
                left.component.port_count,
                right.instance_id,
                right.component.port_count,
                "internal CU-to-CU bond within RESP CRU",
            )
        )
    return instances, connections


def _cu_state_resp_instances(
    component: ComponentSpec,
    *,
    state: str,
    residue_group: str,
) -> list[InstanceSpec]:
    return [
        InstanceSpec(
            f"{residue_group}_CU",
            component,
            state,
            1,
            "retained",
            residue_group,
            0,
        )
    ]


def _branch_state_resp_instances(
    name: str,
    branching: ComponentSpec,
    crosslinker: ComponentSpec,
    branch_ports: BranchPortRoles,
    *,
    left_cap: str,
    right_cap: str,
) -> tuple[
    list[InstanceSpec],
    list[tuple[str, int, str, int, str]],
    dict[tuple[str, int], str],
]:
    instances = [
        InstanceSpec(
            "A_BRANCH",
            branching,
            f"{name}_VP_BRANCH",
            1,
            "retained",
            "A_VP_BRANCH",
            0,
        ),
        InstanceSpec(
            "B_BRANCH",
            branching,
            f"{name}_VP_BRANCH",
            2,
            "retained",
            "B_VP_BRANCH",
            0,
        ),
        InstanceSpec(
            "XL",
            crosslinker,
            f"{name}_XLINK",
            3,
            "retained",
            "XL",
            None,
        ),
    ]
    connections = [
        (
            "A_BRANCH",
            branch_ports.crosslinker,
            "XL",
            1,
            "branch A to linker",
        ),
        (
            "B_BRANCH",
            branch_ports.crosslinker,
            "XL",
            2,
            "branch B to linker",
        ),
    ]
    port_caps = {
        ("A_BRANCH", branch_ports.previous): _assembly_cap(left_cap),
        ("A_BRANCH", branch_ports.next): _assembly_cap(right_cap),
        ("B_BRANCH", branch_ports.previous): _assembly_cap(left_cap),
        ("B_BRANCH", branch_ports.next): _assembly_cap(right_cap),
    }
    return instances, connections, port_caps


def write_cu_state_resp_models(
    out_dir: Path,
    *,
    name: str,
    components: list[ComponentSpec],
    branching: ComponentSpec | None,
    branching_indices: list[int],
    crosslinker: ComponentSpec | None,
    branch_ports_by_index: dict[int, BranchPortRoles],
    cu_charge: list[int],
    resp_cap_specs: list[RespCapSpec],
    starting_cap: str,
    ending_cap: str,
    crosslinker_charge: int,
    starting_cap_component: ComponentSpec | None = None,
    ending_cap_component: ComponentSpec | None = None,
    starting_cap_charge: int = 0,
    ending_cap_charge: int = 0,
    multi_edge_ending_cap: str = "H",
) -> dict[str, Any]:
    resp_dir = out_dir / "cu_state_resp_models"
    resp_dir.mkdir(parents=True, exist_ok=True)
    model_audits: list[dict[str, Any]] = []
    equivalence_rows: list[dict[str, Any]] = []
    charge_constraints: list[dict[str, Any]] = []
    model_by_key: dict[str, str] = {}

    def add_ordinary_model(
        index: int,
        *,
        state_type: str,
        target_state: str,
        left_cap: str,
        right_cap: str,
        physical_cap: ComponentSpec | None = None,
        physical_cap_side: str | None = None,
        physical_cap_charge: int = 0,
    ) -> None:
        component = components[index]
        interface = derive_backbone_interface(component.port_count)
        cap_spec = resp_cap_specs[index]
        retained_charge = cu_charge[index] + physical_cap_charge
        key = _resp_equivalence_key(
            component=component,
            left_cap=left_cap,
            right_cap=right_cap,
            charge=retained_charge,
            state_type=state_type,
            related_components=(physical_cap,) if physical_cap is not None else (),
            port_resp_caps=cap_spec.port_resp_caps,
            paired_resp_caps=cap_spec.paired_resp_caps,
            physical_end_cap=(
                multi_edge_ending_cap if state_type == "ending" else "H"
            ),
        )
        model_id = model_by_key.setdefault(key, f"cu_state_{len(model_by_key):03d}_resp")
        equivalence_rows.append(
            {
                "cu_index": index,
                "state_type": state_type,
                "target_state": target_state,
                "input_smiles": component.input_smiles,
                "normalized_smiles": component.normalized_smiles,
                "left_resp_cap": left_cap,
                "right_resp_cap": right_cap,
                "port_resp_caps": {
                    str(port): cap for port, cap in cap_spec.port_resp_caps
                },
                "paired_resp_caps": dict(cap_spec.paired_resp_caps),
                "charge": retained_charge,
                "physical_cap": None if physical_cap is None else physical_cap.input_smiles,
                "equivalence_key": key,
                "model_id": model_id,
            }
        )
        if any(model["model"] == model_id for model in model_audits):
            return
        instances = _cu_state_resp_instances(
            component, state=target_state, residue_group=f"CU{index}"
        )
        connections: list[tuple[str, int, str, int, str]] = []
        if physical_cap is not None:
            cap_id = "CAP_START" if physical_cap_side == "left" else "CAP_END"
            cap_instance = InstanceSpec(
                cap_id,
                physical_cap,
                target_state,
                1,
                "physical_cap",
                f"CU{index}",
                -1,
            )
            if physical_cap_side == "left":
                instances.insert(0, cap_instance)
                connections.append(
                    (cap_id, 1, f"CU{index}_CU", 1, "physical starting-cap bond")
                )
            elif physical_cap_side == "right":
                instances.append(cap_instance)
                connections.append(
                    (f"CU{index}_CU", 2, cap_id, 1, "physical ending-cap bond")
                )
            else:
                raise ValueError("A physical cap requires side='left' or side='right'.")
        if state_type == "ending" and multi_edge_ending_cap == "F":
            add_multi_edge_fluoro_end(
                instances,
                connections,
                terminal_instance=f"CU{index}_CU",
                terminal_component=component,
            )
        paired = dict(cap_spec.paired_resp_caps)
        for side, ports in (
            ("left", interface.left_ports),
            ("right", interface.right_ports),
        ):
            if side not in paired or physical_cap_side == side:
                continue
            cap_id = f"CU{index}_RESP_{side.upper()}"
            instances.append(
                InstanceSpec(
                    cap_id,
                    normalize_ports(
                        paired[side],
                        expected_ports=interface.width,
                        component_id=cap_id,
                    ),
                    target_state,
                    1,
                    "resp_cap",
                    f"CU{index}",
                    -1,
                )
            )
            for cap_port, target_port in enumerate(ports, start=1):
                connections.append(
                    (
                        (cap_id, cap_port, f"CU{index}_CU", target_port, "paired RESP cap")
                        if side == "left"
                        else (f"CU{index}_CU", target_port, cap_id, cap_port, "paired RESP cap")
                    )
                )
        port_caps: dict[tuple[str, int], str] = {}
        if physical_cap_side != "left" and "left" not in paired:
            for port in interface.left_ports:
                port_caps[(f"CU{index}_CU", port)] = _assembly_cap(
                    dict(cap_spec.port_resp_caps).get(port, left_cap)
                )
        if physical_cap_side != "right" and "right" not in paired:
            for port in interface.right_ports:
                port_caps[(f"CU{index}_CU", port)] = _assembly_cap(
                    dict(cap_spec.port_resp_caps).get(port, right_cap)
                )
        mol = assemble_model(
            instances,
            connections,
            model_name=model_id,
            random_seed=_embedding_seed_from_equivalence_key(key),
            port_caps=port_caps,
        )
        model_audit = write_model(mol, resp_dir, prefix=model_id)
        xyz_path, opt_inp_path, resp_inp_path, protocol = _write_xyz_and_orca_input(
            mol, resp_dir, model_id=model_id, net_charge=retained_charge
        )
        provenance = list(
            csv.DictReader(Path(model_audit["provenance_csv"]).open(encoding="utf-8"))
        )
        retained = [row["atom_id"] for row in provenance if row["project_role"] != "resp_cap"]
        caps_atoms = [row["atom_id"] for row in provenance if row["project_role"] == "resp_cap"]
        model_audit.update(
            {
                "formula": _formula_from_mol(mol),
                "xyz": str(xyz_path),
                "orca_input": str(opt_inp_path),
                "orca_inputs": {
                    "opt_freq": str(opt_inp_path),
                    "resp": str(resp_inp_path),
                },
                "orca_protocol": protocol,
                "equivalence_key": key,
                "state_type": state_type,
                "target_state": target_state,
                "target_retained_charge": retained_charge,
                "physical_cap_charge": physical_cap_charge,
                "physical_cap": None if physical_cap is None else physical_cap.input_smiles,
                "left_resp_cap": left_cap,
                "right_resp_cap": right_cap,
                "port_resp_caps": {
                    str(port): cap for port, cap in cap_spec.port_resp_caps
                },
                "paired_resp_caps": dict(cap_spec.paired_resp_caps),
                "retained_atom_count": len(retained),
                "resp_cap_atom_count": len(caps_atoms),
            }
        )
        model_audits.append(model_audit)
        charge_constraints.append(
            {
                "model_id": model_id,
                "target_charge": retained_charge,
                "model_total_charge": retained_charge,
                "retained_atom_ids": retained,
                "excluded_resp_cap_atom_ids": caps_atoms,
                "constraint": f"sum(q[{target_state}_retained_atoms]) = {retained_charge}",
            }
        )

    first_caps = resp_cap_specs[0]
    add_ordinary_model(
        0,
        state_type="starting",
        target_state="CU0_START",
        left_cap=starting_cap,
        right_cap=first_caps.right_resp_cap,
        physical_cap=starting_cap_component,
        physical_cap_side=(
            "left"
            if starting_cap_component is not None
            or derive_backbone_interface(components[0].port_count).width > 1
            else None
        ),
        physical_cap_charge=starting_cap_charge,
    )
    for index, caps in enumerate(resp_cap_specs):
        add_ordinary_model(
            index,
            state_type="ordinary",
            target_state=f"CU{index}_NORMAL",
            left_cap=caps.left_resp_cap,
            right_cap=caps.right_resp_cap,
        )
    last_index = len(components) - 1
    last_caps = resp_cap_specs[last_index]
    add_ordinary_model(
        last_index,
        state_type="ending",
        target_state=f"CU{last_index}_END",
        left_cap=last_caps.left_resp_cap,
        right_cap=ending_cap,
        physical_cap=ending_cap_component,
        physical_cap_side=(
            "right"
            if ending_cap_component is not None
            or derive_backbone_interface(components[last_index].port_count).width > 1
            else None
        ),
        physical_cap_charge=ending_cap_charge,
    )

    branch_model_seen: set[str] = set()
    for branch_index in branching_indices:
        if branching is None or crosslinker is None:
            raise ValueError(
                "Crosslinked RESP models require branching_residue and crosslinker."
            )
        caps = resp_cap_specs[branch_index]
        key = _resp_equivalence_key(
            component=branching,
            left_cap=caps.left_resp_cap,
            right_cap=caps.right_resp_cap,
            charge=crosslinker_charge,
            state_type="branch_crosslink_product",
            related_components=(crosslinker,),
        )
        model_id = model_by_key.setdefault(key, f"branch_state_{len(model_by_key):03d}_resp")
        equivalence_rows.append(
            {
                "cu_index": branch_index,
                "state_type": "branch_crosslink_product",
                "target_state": f"CU{branch_index}_BRANCH",
                "input_smiles": branching.input_smiles,
                "normalized_smiles": branching.normalized_smiles,
                "left_resp_cap": caps.left_resp_cap,
                "right_resp_cap": caps.right_resp_cap,
                "charge": crosslinker_charge,
                "equivalence_key": key,
                "model_id": model_id,
            }
        )
        if key in branch_model_seen:
            continue
        branch_model_seen.add(key)
        instances, connections, port_caps = _branch_state_resp_instances(
            name,
            branching,
            crosslinker,
            branch_ports_by_index[branch_index],
            left_cap=caps.left_resp_cap,
            right_cap=caps.right_resp_cap,
        )
        mol = assemble_model(
            instances,
            connections,
            model_name=model_id,
            random_seed=_embedding_seed_from_equivalence_key(key),
            port_caps=port_caps,
            polymer_port_roles={
                ("A_BRANCH", branch_ports_by_index[branch_index].previous): "left",
                ("A_BRANCH", branch_ports_by_index[branch_index].next): "right",
                ("B_BRANCH", branch_ports_by_index[branch_index].previous): "left",
                ("B_BRANCH", branch_ports_by_index[branch_index].next): "right",
            },
        )
        model_audit = write_model(mol, resp_dir, prefix=model_id)
        xyz_path, opt_inp_path, resp_inp_path, protocol = _write_xyz_and_orca_input(
            mol, resp_dir, model_id=model_id, net_charge=crosslinker_charge
        )
        provenance = list(
            csv.DictReader(Path(model_audit["provenance_csv"]).open(encoding="utf-8"))
        )
        retained = [row["atom_id"] for row in provenance if row["project_role"] != "resp_cap"]
        caps_atoms = [row["atom_id"] for row in provenance if row["project_role"] == "resp_cap"]
        model_audit.update(
            {
                "formula": _formula_from_mol(mol),
                "xyz": str(xyz_path),
                "orca_input": str(opt_inp_path),
                "orca_inputs": {
                    "opt_freq": str(opt_inp_path),
                    "resp": str(resp_inp_path),
                },
                "orca_protocol": protocol,
                "equivalence_key": key,
                "state_type": "branch_crosslink_product",
                "target_state": "BRANCH_TEMPLATE+XLINK",
                "target_retained_charge": crosslinker_charge,
                "left_resp_cap": caps.left_resp_cap,
                "right_resp_cap": caps.right_resp_cap,
                "retained_atom_count": len(retained),
                "resp_cap_atom_count": len(caps_atoms),
            }
        )
        model_audits.append(model_audit)
        charge_constraints.append(
            {
                "model_id": model_id,
                "target_charge": crosslinker_charge,
                "model_total_charge": crosslinker_charge,
                "retained_atom_ids": retained,
                "excluded_resp_cap_atom_ids": caps_atoms,
                "constraint": (
                    "sum(q[VP_BRANCH_A + XLINK + VP_BRANCH_B]) "
                    f"= {crosslinker_charge}"
                ),
            }
        )

    with (out_dir / "resp_equivalence_audit.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(equivalence_rows[0]))
        writer.writeheader()
        writer.writerows(equivalence_rows)
    write_json(
        out_dir / "resp_equivalence_audit.json",
        {
            "created_at": utc_timestamp(),
            "granularity": "CU_state",
            "policy": (
                "Equivalence key = canonical CU/branch graph + directional "
                "RESP caps + charge + state type"
            ),
            "rows": equivalence_rows,
            "unique_model_count": len(model_audits),
        },
    )
    write_json(
        out_dir / "resp_charge_constraints.json",
        {
            "created_at": utc_timestamp(),
            "granularity": "CU_state",
            "crosslinked_product_charge": crosslinker_charge,
            "constraints": charge_constraints,
        },
    )
    summary = {
        "created_at": utc_timestamp(),
        "granularity": "CU_state",
        "resp_protocol": {
            "version": "xpoly_resp_gas_b3lyp_v2",
            "functional": "B3LYP",
            "phase": "gas",
            "opt_freq_basis_policy": (
                "6-31+G(d,p) when any atom has formal charge < 0; "
                "otherwise 6-31G(d,p)"
            ),
            "resp_basis": "6-311++G(d,p)",
            "multi_conformer": False,
        },
        "terminal_model_policy": "dedicated_start_normal_end_models",
        "model_count": len(model_audits),
        "models": model_audits,
        "resp_equivalence_audit": str(out_dir / "resp_equivalence_audit.json"),
        "resp_charge_constraints": str(out_dir / "resp_charge_constraints.json"),
        "execution_status": "inputs_generated_not_executed",
        "accepted": bool(model_audits),
    }
    write_json(out_dir / "cu_state_resp_model_plan.json", summary)
    return summary


def _crosslinked_resp_instances(
    name: str,
    components: list[ComponentSpec],
    branching: ComponentSpec,
    branching_index: int,
    crosslinker: ComponentSpec,
    branch_ports: BranchPortRoles,
) -> tuple[
    list[InstanceSpec],
    list[tuple[str, int, str, int, str]],
    dict[tuple[str, int], str],
]:
    instances: list[InstanceSpec] = []
    connections: list[tuple[str, int, str, int, str]] = []
    port_caps: dict[tuple[str, int], str] = {}
    branch_instances: dict[str, str] = {}
    for chain_index, chain in enumerate(("A", "B"), start=1):
        residue_group = f"{chain}_CRU_BRANCH"
        chain_instances: list[InstanceSpec] = []
        for cu_index, component in enumerate(components):
            is_branch = cu_index == branching_index
            instance_id = (
                f"{chain}_CU{cu_index}_BR" if is_branch else f"{chain}_CU{cu_index}"
            )
            instance = InstanceSpec(
                instance_id,
                branching if is_branch else component,
                f"{name}_CRU_BRANCH",
                chain_index,
                "retained",
                residue_group,
                cu_index,
            )
            chain_instances.append(instance)
            instances.append(instance)
            if is_branch:
                branch_instances[chain] = instance_id
        for left, right in zip(chain_instances, chain_instances[1:]):
            connections.append(
                (
                    left.instance_id,
                    (
                        branch_ports.next
                        if left.instance_id == branch_instances.get(chain)
                        else 2
                    ),
                    right.instance_id,
                    1,
                    f"chain {chain} internal CRU bond in crosslinked RESP model",
                )
            )
        port_caps[(chain_instances[0].instance_id, 1)] = "CH3"
        tail_port = (
            branch_ports.next
            if chain_instances[-1].instance_id == branch_instances.get(chain)
            else 2
        )
        port_caps[(chain_instances[-1].instance_id, tail_port)] = "CH3"

    linker = InstanceSpec(
        "XL",
        crosslinker,
        f"{name}_XLINK",
        3,
        "retained",
        "XL",
        None,
    )
    instances.append(linker)
    connections.extend(
        [
            (
                branch_instances["A"],
                branch_ports.crosslinker,
                "XL",
                1,
                "branch A to linker",
            ),
            (
                branch_instances["B"],
                branch_ports.crosslinker,
                "XL",
                2,
                "branch B to linker",
            ),
        ]
    )
    return instances, connections, port_caps


def write_whole_cru_resp_models(
    out_dir: Path,
    *,
    name: str,
    components: list[ComponentSpec],
    branching: ComponentSpec,
    branching_index: int,
    crosslinker: ComponentSpec,
    branch_ports: BranchPortRoles,
    cu_charge: list[int],
    crosslinker_charge: int,
) -> dict[str, Any]:
    resp_dir = out_dir / "resp_models"
    resp_dir.mkdir(parents=True, exist_ok=True)
    cru_charge = sum(cu_charge)
    specifications = [
        ("cru_start_resp", f"{name}_CRU_START", "H", "CH3", cru_charge),
        ("cru_normal_resp", f"{name}_CRU_NORMAL", "CH3", "CH3", cru_charge),
        ("cru_end_resp", f"{name}_CRU_END", "CH3", "H", cru_charge),
    ]
    model_audits: list[dict[str, Any]] = []
    all_equivalence: dict[str, Any] = {}
    charge_constraints: list[dict[str, Any]] = []

    for model_index, (model_id, state, head_cap, tail_cap, target) in enumerate(
        specifications, start=1
    ):
        residue_group = model_id.upper()
        instances, connections = _ordinary_resp_instances(
            name, components, state=state, residue_group=residue_group
        )
        port_caps: dict[tuple[str, int], str] = {}
        if head_cap == "CH3":
            port_caps[(instances[0].instance_id, 1)] = "CH3"
        if tail_cap == "CH3":
            port_caps[(instances[-1].instance_id, 2)] = "CH3"
        mol = assemble_model(
            instances,
            connections,
            model_name=model_id,
            random_seed=20260730 + model_index,
            port_caps=port_caps,
        )
        model_audit = write_model(mol, resp_dir, prefix=model_id)
        xyz_path, opt_inp_path, resp_inp_path, protocol = _write_xyz_and_orca_input(
            mol, resp_dir, model_id=model_id, net_charge=target
        )
        provenance = list(
            csv.DictReader(Path(model_audit["provenance_csv"]).open(encoding="utf-8"))
        )
        retained = [
            row["atom_id"] for row in provenance if row["project_role"] != "resp_cap"
        ]
        caps = [
            row["atom_id"] for row in provenance if row["project_role"] == "resp_cap"
        ]
        model_audit.update(
            {
                "formula": _formula_from_mol(mol),
                "xyz": str(xyz_path),
                "orca_input": str(opt_inp_path),
                "orca_inputs": {
                    "opt_freq": str(opt_inp_path),
                    "resp": str(resp_inp_path),
                },
                "orca_protocol": protocol,
                "retained_atom_count": len(retained),
                "resp_cap_atom_count": len(caps),
                "target_retained_charge": target,
                "head_cap": head_cap,
                "tail_cap": tail_cap,
            }
        )
        model_audits.append(model_audit)
        all_equivalence[model_id] = _equivalence_suggestions(mol)
        charge_constraints.append(
            {
                "model_id": model_id,
                "target_charge": target,
                "model_total_charge": target,
                "retained_atom_ids": retained,
                "excluded_resp_cap_atom_ids": caps,
                "constraint": f"sum(q[retained_atoms]) = {target}",
            }
        )

    cross_instances, cross_connections, cross_caps = _crosslinked_resp_instances(
        name, components, branching, branching_index, crosslinker, branch_ports
    )
    cross_id = "cru_branch_crosslink_resp"
    cross_mol = assemble_model(
        cross_instances,
        cross_connections,
        model_name=cross_id,
        random_seed=20260740,
        port_caps=cross_caps,
    )
    cross_audit = write_model(cross_mol, resp_dir, prefix=cross_id)
    xyz_path, opt_inp_path, resp_inp_path, protocol = _write_xyz_and_orca_input(
        cross_mol,
        resp_dir,
        model_id=cross_id,
        net_charge=crosslinker_charge,
    )
    cross_provenance = list(
        csv.DictReader(Path(cross_audit["provenance_csv"]).open(encoding="utf-8"))
    )
    retained = [
        row["atom_id"]
        for row in cross_provenance
        if row["project_role"] != "resp_cap"
    ]
    caps = [
        row["atom_id"]
        for row in cross_provenance
        if row["project_role"] == "resp_cap"
    ]
    cross_audit.update(
        {
            "formula": _formula_from_mol(cross_mol),
            "xyz": str(xyz_path),
            "orca_input": str(opt_inp_path),
            "orca_inputs": {
                "opt_freq": str(opt_inp_path),
                "resp": str(resp_inp_path),
            },
            "orca_protocol": protocol,
            "retained_atom_count": len(retained),
            "resp_cap_atom_count": len(caps),
            "target_retained_charge": crosslinker_charge,
            "head_cap": "CH3 on both branch CRUs",
            "tail_cap": "CH3 on both branch CRUs",
        }
    )
    model_audits.append(cross_audit)
    all_equivalence[cross_id] = _equivalence_suggestions(cross_mol)
    charge_constraints.append(
        {
            "model_id": cross_id,
            "target_charge": crosslinker_charge,
            "model_total_charge": crosslinker_charge,
            "retained_atom_ids": retained,
            "excluded_resp_cap_atom_ids": caps,
            "constraint": (
                "sum(q[CRU_BRANCH_A + XLINK + CRU_BRANCH_B]) "
                f"= {crosslinker_charge}"
            ),
        }
    )

    write_json(
        out_dir / "resp_equivalent_atoms.json",
        {
            "created_at": utc_timestamp(),
            "policy": (
                "RDKit graph-symmetry suggestions separated into retained and "
                "RESP-cap regions; every group is user-overridable"
            ),
            "models": all_equivalence,
        },
    )
    write_json(
        out_dir / "resp_charge_constraints.json",
        {
            "created_at": utc_timestamp(),
            "CU_charge": cu_charge,
            "CRU_charge": cru_charge,
            "branching_port_semantics": {
                str(branch_ports.previous): "previous CU",
                str(branch_ports.next): "next CU",
                str(branch_ports.crosslinker): "crosslinker",
            },
            "CU_subsum_policy": "report_only_unless_user_requests_strict_subconstraints",
            "crosslinker_charge": crosslinker_charge,
            "constraints": charge_constraints,
        },
    )
    summary = {
        "created_at": utc_timestamp(),
        "model_count": len(model_audits),
        "models": model_audits,
        "resp_equivalent_atoms": str(out_dir / "resp_equivalent_atoms.json"),
        "resp_charge_constraints": str(out_dir / "resp_charge_constraints.json"),
        "orca_method": (
            "Gas-phase B3LYP/6-31G(d,p) Opt/Freq, upgraded to "
            "B3LYP/6-31+G(d,p) when a formal negative center is present; "
            "B3LYP/6-311++G(d,p) native ORCA RESP single point with "
            "RESPWA=0.0005 and RESPWB=0.1"
        ),
        "execution_status": "inputs_generated_not_executed",
        "accepted": len(model_audits) == 4
        and all(model["accepted"] for model in model_audits),
    }
    write_json(out_dir / "resp_model_plan.json", summary)
    return summary


def write_copolymer_input_package(
    out_dir: Path,
    *,
    name: str,
    cru: list[str],
    branching_residue: str | None = None,
    branching_index: int | list[int] | None = None,
    crosslinker: str | None = None,
    cu_charge: list[int],
    starting_cap: str = "H",
    ending_cap: str = "H",
    resp_cap: str | list[str] | None = "CH3",
    auto_resp_cap: bool = False,
    crosslinker_charge: int = 0,
    counterion_species: str = "AUTO",
    chains: int | None = None,
    cus_per_chain: int | None = None,
    crosslinks: int | None = None,
    box_height_nm: float = 12.0,
    geometry_mode: str = "dry2d",
    box_nm: tuple[float, float, float] | None = None,
    force_field_backend: str = "gromacs-oplsaa",
    run_foyer: bool = False,
    foyer_python: str = sys.executable,
    foyer_xml: str | None = None,
    architecture_spec: dict[str, Any] | None = None,
) -> dict[str, Any]:
    requested_counterion_species = str(counterion_species).strip().upper()
    crosslink_fields = (
        branching_residue is not None,
        branching_index is not None,
        crosslinker is not None,
    )
    if any(crosslink_fields) and not all(crosslink_fields):
        raise ValueError(
            "--branching-residue, --branching-index, and --crosslinker must be "
            "supplied together, or all omitted for an ordinary polymer."
        )
    crosslinked_mode = all(crosslink_fields)
    counterion_species = resolve_counterion_species(
        crosslinker_charge if crosslinked_mode else 0,
        requested_counterion_species,
    )
    counterion_charge_e = (
        float(boss51_counterion_model(counterion_species)["charge"])
        if counterion_species != "NONE"
        else None
    )
    scale_values = (chains, cus_per_chain, crosslinks)
    supplied_scale_count = sum(value is not None for value in scale_values)
    if crosslinked_mode:
        if architecture_spec is None and supplied_scale_count not in (0, 3):
            raise ValueError(
                "--chains, --cus-per-chain, and --crosslinks must be supplied together."
            )
        if architecture_spec is not None and sum(
            value is not None for value in (chains, crosslinks)
        ) not in (0, 2):
            raise ValueError(
                "Indexed multiblock crosslinked input requires --chains and "
                "--crosslinks together; --cus-per-chain is derived."
            )
    if not crosslinked_mode:
        if crosslinker_charge != 0:
            raise ValueError(
                "Ordinary-polymer mode requires --crosslinker-charge 0 or omission."
            )
        if crosslinks not in (None, 0):
            raise ValueError("Ordinary-polymer mode requires --crosslinks 0 or omission.")
        if chains is not None and chains < 1:
            raise ValueError("Ordinary-polymer mode requires --chains >= 1.")
        if chains is not None and cus_per_chain is None:
            raise ValueError("--chains requires --cus-per-chain in ordinary-polymer mode.")
    if not cru:
        raise ValueError("At least one CU must be supplied.")
    if not 0.0 < float(box_height_nm) < 1000.0:
        raise ValueError("--box-height-nm must be greater than 0 and less than 1000.")
    geometry_aliases = {
        "dry2d": "dry_2d_membrane",
        "dry_2d_membrane": "dry_2d_membrane",
        "bulk3d": "periodic_3d_bulk",
        "periodic_3d_bulk": "periodic_3d_bulk",
    }
    if geometry_mode not in geometry_aliases:
        raise ValueError(f"Unsupported --geometry-mode {geometry_mode!r}.")
    normalized_geometry = geometry_aliases[geometry_mode]
    if normalized_geometry == "periodic_3d_bulk":
        if box_nm is None or len(box_nm) != 3 or any(
            not 0.0 < float(value) < 1000.0 for value in box_nm
        ):
            raise ValueError(
                "--geometry-mode bulk3d requires --box-nm X Y Z with three "
                "positive lengths below 1000 nm."
            )
    if len(cu_charge) != len(cru):
        raise ValueError(
            f"--CU-charge has {len(cu_charge)} values but --CRU has {len(cru)} components."
        )
    branching_indices = (
        []
        if branching_index is None
        else [branching_index]
        if isinstance(branching_index, int)
        else list(branching_index)
    )
    if crosslinked_mode and not branching_indices:
        raise ValueError("At least one --branching-index value is required.")
    duplicate_branch_indices = [
        index for index, count in Counter(branching_indices).items() if count > 1
    ]
    if duplicate_branch_indices:
        raise ValueError(f"Duplicate --branching-index values: {duplicate_branch_indices}.")
    for index in branching_indices:
        if not 0 <= index < len(cru):
            raise ValueError(
                f"--branching-index {index} is outside zero-based CU range 0..{len(cru) - 1}."
            )
    out_dir.mkdir(parents=True, exist_ok=True)
    components = [
        normalize_backbone_component(smiles, component_id=f"CU{index}")
        for index, smiles in enumerate(cru)
    ]
    interface_widths = {
        derive_backbone_interface(component.port_count).width
        for component in components
    }
    if len(interface_widths) != 1:
        raise ValueError(
            "All CU components in one polymer architecture must expose the "
            f"same backbone-interface width; found {sorted(interface_widths)}."
        )
    multi_edge_backbone = next(iter(interface_widths)) > 1
    if multi_edge_backbone and len(components) != 1:
        raise ValueError(
            "multi_edge_multicomponent_not_supported: the first multi-edge "
            "implementation supports one repeating CU graph only."
        )
    if multi_edge_backbone and crosslinked_mode:
        raise ValueError(
            "multi_edge_backbone_with_crosslinking_not_supported: the first "
            "multi-port implementation supports ordinary polymers only."
        )
    branching = (
        normalize_branching_residue(branching_residue)
        if branching_residue is not None
        else None
    )
    branch_ports_by_index = {
        index: infer_branch_port_roles(components[index], branching)
        for index in branching_indices
    }
    primary_branching_index = branching_indices[0] if branching_indices else None
    branch_ports = (
        branch_ports_by_index[primary_branching_index]
        if primary_branching_index is not None
        else None
    )
    linker = (
        normalize_ports(crosslinker, expected_ports=2, component_id="crosslinker")
        if crosslinker is not None
        else None
    )
    multi_edge_ending_fluoro = multi_edge_backbone and ending_cap == "F"
    starting_cap_component = normalize_physical_cap(
        starting_cap, component_id="starting_cap"
    )
    ending_cap_component = (
        None
        if multi_edge_ending_fluoro
        else normalize_physical_cap(ending_cap, component_id="ending_cap")
    )
    if multi_edge_backbone and (
        starting_cap_component is not None or ending_cap_component is not None
    ):
        raise ValueError(
            "Multi-edge backbones currently support H starting caps and H or "
            "paired aromatic-carbon F ending caps only; other multi-port "
            "molecular terminal caps are not yet supported."
        )
    if multi_edge_ending_fluoro:
        add_multi_edge_fluoro_end(
            [InstanceSpec("VALIDATE", components[-1], "END", 1)],
            [],
            terminal_instance="VALIDATE",
            terminal_component=components[-1],
        )
    starting_cap_charge = component_formal_charge(starting_cap_component)
    ending_cap_charge = component_formal_charge(ending_cap_component)

    ordered_cu_rows = [
        {
            "index": index,
            "input": component.input_smiles,
            "normalized": component.normalized_smiles,
            "net_charge": cu_charge[index],
            "port_count": component.port_count,
            "backbone_interface": derive_backbone_interface(
                component.port_count
            ).to_payload(),
            "port_semantics": {
                str(port): "previous/left CU interface"
                for port in derive_backbone_interface(component.port_count).left_ports
            }
            | {
                str(port): "next/right CU interface"
                for port in derive_backbone_interface(component.port_count).right_ports
            },
            "resp_cap": None,
            "branch_eligible": index in branching_indices,
        }
        for index, component in enumerate(components)
    ]
    if architecture_spec is None:
        architecture = build_legacy_architecture(
            cu_rows=ordered_cu_rows, cus_per_chain=cus_per_chain
        )
    else:
        block_specs = make_block_specs(
            architecture_spec["cru_groups"], architecture_spec["repeat_counts"]
        )
        architecture = build_explicit_architecture(
            block_specs, cu_rows=ordered_cu_rows
        )
        architecture["branching_index_input_mode"] = architecture_spec.get(
            "branching_index_input_mode", "flattened_cu_library"
        )
        architecture["branching_index_groups"] = architecture_spec.get(
            "branching_index_groups", []
        )
        architecture["resolved_branching_cu_library_indices"] = branching_indices
        if cus_per_chain != architecture["cus_per_chain"]:
            raise ValueError(
                "Internal multiblock CU-count mismatch: "
                f"{cus_per_chain} != {architecture['cus_per_chain']}"
            )

    inferred_resp_cap_rows: list[dict[str, Any]] = []
    if auto_resp_cap:
        if resp_cap is not None:
            raise ValueError(
                "Automatic RESP-cap inference cannot be combined with explicit "
                "--resp-cap values."
            )
        if multi_edge_backbone:
            multi_edge_spec, multi_edge_audit = infer_multi_edge_resp_caps(
                components[0]
            )
            resp_cap_specs = [multi_edge_spec]
            inferred_resp_cap_rows = [multi_edge_audit]
            resp_cap_source = "automatic_multi_edge_bounded_first_shell"
        else:
            resolved_resp_cap, inferred_resp_cap_rows = infer_directional_resp_caps(
                components, architecture
            )
            resp_cap_specs = parse_resp_cap_specs(resolved_resp_cap, len(components))
            resp_cap_source = "automatic_first_shell_from_chain_connectivity"
    else:
        resolved_resp_cap = resp_cap if resp_cap is not None else "CH3"
        resp_cap_source = "user" if resp_cap is not None else "legacy_default_CH3"
        resp_cap_specs = parse_resp_cap_specs(resolved_resp_cap, len(components))
    for index, spec in enumerate(resp_cap_specs):
        ordered_cu_rows[index]["resp_cap"] = {
            "input": spec.input_token,
            "left_resp_cap": spec.left_resp_cap,
            "right_resp_cap": spec.right_resp_cap,
            "port_resp_caps": {str(port): cap for port, cap in spec.port_resp_caps},
            "paired_resp_caps": dict(spec.paired_resp_caps),
        }

    normalized = {
        "created_at": utc_timestamp(),
        "name": name,
        "polymer_mode": "crosslinked_polymer" if crosslinked_mode else "ordinary_polymer",
        "reaction_mode": (
            "residue_replacement_specbond" if crosslinked_mode else "non_crosslinked"
        ),
        "force_field_backend": force_field_backend,
        "geometry_mode": (
            normalized_geometry
            if crosslinked_mode
            else "periodic_3d_uncrosslinked_bulk"
            if normalized_geometry == "periodic_3d_bulk"
            else "dry_2d_uncrosslinked_membrane"
        ),
        "resp_cap_assignment": {
            "source": resp_cap_source,
            "automatic": bool(auto_resp_cap),
            "resolved_tokens": [spec.input_token for spec in resp_cap_specs],
        },
        "backbone_interface": {
            "schema": "crosspargen.polymer_backbone_interface/v1",
            "interface_width": next(iter(interface_widths)),
            "multi_edge": multi_edge_backbone,
            "pairing_policy": "ordered_half_offset",
            "component_interfaces": [
                derive_backbone_interface(component.port_count).to_payload()
                for component in components
            ],
        },
        "ordered_CU": ordered_cu_rows,
        "architecture": architecture,
        "physical_caps": {
            "starting": {
                "input": starting_cap,
                "normalized": (
                    None
                    if starting_cap_component is None
                    else starting_cap_component.normalized_smiles
                ),
                "formal_charge": starting_cap_charge,
                "connects_to": "previous/left port of first chain CU",
            },
            "ending": {
                "input": ending_cap,
                "normalized": (
                    None
                    if ending_cap_component is None
                    else ending_cap_component.normalized_smiles
                ),
                "formal_charge": ending_cap_charge,
                "connects_to": "next/right port of final chain CU",
                "paired_port_cap": (
                    "F on each aromatic-carbon right port"
                    if multi_edge_ending_fluoro
                    else None
                ),
            },
        },
        "branching_index": (
            None
            if not branching_indices
            else primary_branching_index
            if len(branching_indices) == 1
            else branching_indices
        ),
        "branching_indices": branching_indices,
        "branching_residue": None if branching is None else {
            "input": branching_residue,
            "normalized": branching.normalized_smiles,
            "port_semantics": {
                str(branch_ports.previous): "previous CU",
                str(branch_ports.next): "next CU",
                str(branch_ports.crosslinker): "crosslinker",
            },
            "inference_basis": {
                "ordinary_port_neighbors": _port_neighbor_local_names(
                    components[primary_branching_index]
                ),
                "branching_port_neighbors": _port_neighbor_local_names(branching),
            },
            "port_semantics_by_branching_index": {
                str(index): {
                    str(roles.previous): "previous CU",
                    str(roles.next): "next CU",
                    str(roles.crosslinker): "crosslinker",
                }
                for index, roles in branch_ports_by_index.items()
            },
        },
        "crosslinker": None if linker is None else {
            "input": crosslinker,
            "normalized": linker.normalized_smiles,
            "port_semantics": {"1": "chain A branch", "2": "chain B branch"},
        },
        "charge_constraints": {
            "CU_charge": cu_charge,
            "crosslinker_charge_semantics": (
                "target net charge of retained branch_A + crosslinker + branch_B "
                "product, excluding RESP caps"
            ),
            "crosslinked_product_target_charge": (
                crosslinker_charge if crosslinked_mode else None
            ),
            "counterion_species": (
                counterion_species
                if crosslinked_mode and crosslinker_charge != 0
                else "none"
            ),
            "counterion_charge_e": (
                counterion_charge_e
                if crosslinked_mode and crosslinker_charge != 0
                else None
            ),
        },
        "system_scale": (
            {
                "chains": chains,
                "cus_per_chain": cus_per_chain,
                "crosslinks": crosslinks,
                "box_height_nm": float(box_height_nm),
                **({"box_nm": list(box_nm)} if box_nm is not None else {}),
            }
            if crosslinked_mode and supplied_scale_count == 3
            else {
                "chains": chains or 1,
                "cus_per_chain": cus_per_chain,
                "crosslinks": 0,
                "box_height_nm": float(box_height_nm),
                **({"box_nm": list(box_nm)} if box_nm is not None else {}),
            }
            if not crosslinked_mode and cus_per_chain is not None
            else None
        ),
        "ordinary_chain_target": (
            {
                "chains": chains or 1,
                "cus_per_chain": cus_per_chain,
                "crosslinks": 0,
                "box_height_nm": float(box_height_nm),
                **({"box_nm": list(box_nm)} if box_nm is not None else {}),
            }
            if not crosslinked_mode and cus_per_chain is not None
            else None
        ),
    }
    capability_selection = selection_from_input(
        architecture=str(architecture["mode"]),
        polymer_mode=str(normalized["polymer_mode"]),
        backend=force_field_backend,
        chains=chains,
        cus_per_chain=cus_per_chain,
        geometry=normalized_geometry,
    )
    capability = evaluate_capability(capability_selection)
    capability_payload = {
        "created_at": utc_timestamp(),
        **capability.to_payload(),
        "matrix": capability_matrix(),
    }
    write_json(out_dir / "capability_contract.json", capability_payload)
    if not capability.accepted:
        raise ValueError(
            "Unsupported CrossParGen capability combination: "
            + "; ".join(capability.blockers)
        )
    write_json(out_dir / "normalized_chemical_input.json", normalized)
    write_json(out_dir / "polymer_architecture.json", architecture)
    write_json(
        out_dir / "automatic_resp_cap_assignment_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "automatic_directional_resp_cap_assignment",
            "requested": bool(auto_resp_cap),
            "performed": bool(auto_resp_cap),
            "source": resp_cap_source,
            "typing_confirmation_status": (
                "pending_ligpargen_atom_typing" if auto_resp_cap else "not_required"
            ),
            "entries": inferred_resp_cap_rows,
            "resolved_tokens": [spec.input_token for spec in resp_cap_specs],
            "inference_accepted": True,
            "accepted": True,
        },
    )
    sequence_rows = list(architecture.get("expanded_sequence", []))
    sequence_csv = out_dir / "expanded_chain_sequence.csv"
    with sequence_csv.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "chain_cu_index",
            "block_index",
            "cru_index",
            "cru_repeat_index",
            "cu_index_in_cru",
            "cu_library_index",
            "component_smiles",
            "branch_eligible",
            "terminal_state",
            "left_neighbor_cu_library_index",
            "right_neighbor_cu_library_index",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(
            {
                **{key: row.get(key) for key in fieldnames},
                "component_smiles": ordered_cu_rows[
                    int(row["cu_library_index"])
                ]["normalized"],
            }
            for row in sequence_rows
        )
    first_cu_index = (
        int(sequence_rows[0]["cu_library_index"]) if sequence_rows else None
    )
    last_cu_index = (
        int(sequence_rows[-1]["cu_library_index"]) if sequence_rows else None
    )
    starting_cap_environment = _port_attachment_environment(
        starting_cap_component
    )
    first_cu_environments = (
        [
            _port_attachment_environment(components[first_cu_index], port)
            for port in derive_backbone_interface(
                components[first_cu_index].port_count
            ).left_ports
        ]
        if first_cu_index is not None
        else []
    )
    first_cu_environment = first_cu_environments[0] if first_cu_environments else None
    ending_cap_environment = _port_attachment_environment(ending_cap_component)
    last_cu_environments = (
        [
            _port_attachment_environment(components[last_cu_index], port)
            for port in derive_backbone_interface(
                components[last_cu_index].port_count
            ).right_ports
        ]
        if last_cu_index is not None
        else []
    )
    last_cu_environment = last_cu_environments[0] if last_cu_environments else None

    def carbonyl_carbon(environment: dict[str, Any] | None) -> bool:
        return bool(
            environment
            and environment["attachment_element"] == "C"
            and any(
                element == "O" and abs(float(order) - 2.0) < 1.0e-6
                for element, order in environment["attachment_bonds"]
            )
        )

    carbonyl_carbon_pair = carbonyl_carbon(
        starting_cap_environment
    ) and carbonyl_carbon(first_cu_environment)
    write_json(
        out_dir / "physical_cap_connection_audit.json",
        {
            "created_at": utc_timestamp(),
            "starting": {
                **normalized["physical_caps"]["starting"],
                "first_cu_library_index": (
                    sequence_rows[0]["cu_library_index"] if sequence_rows else None
                ),
                "first_cu_smiles": (
                    ordered_cu_rows[int(sequence_rows[0]["cu_library_index"])][
                        "normalized"
                    ]
                    if sequence_rows
                    else None
                ),
                "cap_attachment_environment": starting_cap_environment,
                "cu_attachment_environment": first_cu_environment,
                "cu_attachment_environments": first_cu_environments,
                "generated_bond_order": 1,
                "chemical_risk": (
                    "The supplied cap and first CU generate a direct "
                    "carbonyl-C(=O)-C(=O)-carbonyl single bond. Confirm that "
                    "this oxalyl-like junction is intended before production "
                    "parameterization."
                    if carbonyl_carbon_pair
                    else None
                ),
            },
            "ending": {
                **normalized["physical_caps"]["ending"],
                "last_cu_library_index": (
                    sequence_rows[-1]["cu_library_index"] if sequence_rows else None
                ),
                "last_cu_smiles": (
                    ordered_cu_rows[int(sequence_rows[-1]["cu_library_index"])][
                        "normalized"
                    ]
                    if sequence_rows
                    else None
                ),
                "cap_attachment_environment": ending_cap_environment,
                "cu_attachment_environment": last_cu_environment,
                "cu_attachment_environments": last_cu_environments,
                "generated_bond_order": 1,
            },
            "policy": (
                "Physical caps are connected exactly as supplied; CrossParGen does not "
                "silently reverse or replace cap chemistry."
            ),
            "accepted": bool(sequence_rows),
            "production_chemistry_confirmation_required": carbonyl_carbon_pair,
        },
    )
    target_payload = None
    if normalized["system_scale"] is not None:
        system_scale = normalized["system_scale"]
        target = build_target_system(
            out_dir,
            chains=int(system_scale["chains"]),
            cus_per_chain=int(system_scale["cus_per_chain"]),
            crosslinks=int(system_scale["crosslinks"]),
            system_label=name,
            box_height_nm=float(system_scale["box_height_nm"]),
            geometry_mode=str(normalized["geometry_mode"]),
            box_lengths_nm=(
                tuple(float(value) for value in system_scale["box_nm"])
                if system_scale.get("box_nm") is not None
                else None
            ),
        )
        target_payload = write_target_system(
            out_dir,
            out_dir,
            target,
            source_package=out_dir,
            original_cli_tokens=(
                    "copolymer-input",
                    "--chains",
                    str(system_scale["chains"]),
                    "--cus-per-chain",
                    str(system_scale["cus_per_chain"]),
                    "--crosslinks",
                    str(system_scale["crosslinks"]),
                    "--box-height-nm",
                    str(system_scale["box_height_nm"]),
                    "--geometry-mode",
                    geometry_mode,
                    *(
                        ("--counterion", counterion_species)
                        if crosslinked_mode and crosslinker_charge != 0
                        else ()
                    ),
                    *(
                        ("--box-nm", *(str(value) for value in box_nm))
                        if box_nm is not None
                        else ()
                    ),
                ),
        )
    state_plan = _residue_state_plan(
        name,
        components,
        primary_branching_index,
        starting_cap=starting_cap,
        ending_cap=ending_cap,
        resp_cap=resp_cap_specs[primary_branching_index or 0].input_token,
    )
    state_plan["branching_indices"] = branching_indices
    state_plan["resp_caps"] = [
        {
            "cu_index": spec.cu_index,
            "input": spec.input_token,
            "left_resp_cap": spec.left_resp_cap,
            "right_resp_cap": spec.right_resp_cap,
            "port_resp_caps": {str(port): cap for port, cap in spec.port_resp_caps},
            "paired_resp_caps": dict(spec.paired_resp_caps),
        }
        for spec in resp_cap_specs
    ]
    write_json(out_dir / "residue_state_plan.json", state_plan)
    write_json(
        out_dir / "resp_cap_audit.json",
        {
            "created_at": utc_timestamp(),
            "syntax": "[cap] or [left_cap,right_cap], one entry per CU",
            "entries": state_plan["resp_caps"],
            "accepted": len(resp_cap_specs) == len(components),
        },
    )
    directional_cap_rows = []
    expanded_sequence = list(architecture.get("expanded_sequence", []))
    for spec in resp_cap_specs:
        occurrences = [
            row
            for row in expanded_sequence
            if int(row["cu_library_index"]) == spec.cu_index
        ]
        side_records = {}
        for side, cap_text, neighbor_key, excluded_terminal in (
            (
                "left",
                spec.left_resp_cap,
                "left_neighbor_cu_library_index",
                "START",
            ),
            (
                "right",
                spec.right_resp_cap,
                "right_neighbor_cu_library_index",
                "END",
            ),
        ):
            cap_component = normalize_physical_cap(
                cap_text, component_id=f"CU{spec.cu_index}_{side}_resp_cap"
            )
            cap_environment = _port_attachment_environment(cap_component)
            neighbor_environments = []
            seen_environments = set()
            for occurrence in occurrences:
                if occurrence.get("terminal_state") == excluded_terminal:
                    continue
                neighbor_index = occurrence.get(neighbor_key)
                if neighbor_index is None:
                    continue
                neighbor = components[int(neighbor_index)]
                neighbor_interface = derive_backbone_interface(neighbor.port_count)
                neighbor_ports = (
                    neighbor_interface.right_ports
                    if side == "left"
                    else neighbor_interface.left_ports
                )
                for neighbor_port in neighbor_ports:
                    environment = _port_attachment_environment(
                        neighbor, neighbor_port
                    )
                    signature = json.dumps(environment, sort_keys=True)
                    if signature not in seen_environments:
                        seen_environments.add(signature)
                        neighbor_environments.append(environment)
            element_matches = bool(cap_environment) and all(
                row["attachment_element"]
                == cap_environment["attachment_element"]
                for row in neighbor_environments
            )
            first_shell_matches = bool(cap_environment) and all(
                _attachment_environment_signature(row)
                == _attachment_environment_signature(cap_environment)
                for row in neighbor_environments
            )
            port_rows: list[dict[str, Any]] = []
            if spec.port_resp_caps:
                interface = derive_backbone_interface(
                    components[spec.cu_index].port_count
                )
                partners = {
                    left: right
                    for right, left in interface.connection_pairs
                }
                partners.update(
                    {right: left for right, left in interface.connection_pairs}
                )
                side_ports = (
                    interface.left_ports if side == "left" else interface.right_ports
                )
                for port in side_ports:
                    per_port_cap = spec.cap_for_port(port, left=side == "left")
                    per_port_environment = _port_attachment_environment(
                        normalize_physical_cap(
                            per_port_cap,
                            component_id=f"CU{spec.cu_index}_RESP_PORT{port}",
                        )
                    )
                    source_environment = _port_attachment_environment(
                        components[spec.cu_index], partners[port]
                    )
                    port_rows.append(
                        {
                            "target_port": port,
                            "source_port": partners[port],
                            "cap": per_port_cap,
                            "first_shell_match": (
                                _attachment_environment_signature(per_port_environment)
                                == _attachment_environment_signature(source_environment)
                            ),
                        }
                    )
                first_shell_matches = all(row["first_shell_match"] for row in port_rows)
                element_matches = first_shell_matches
            minimal_hydrocarbon_cap = (
                not first_shell_matches
                and _minimal_hydrocarbon_resp_cap_compatible(
                    cap_component, cap_environment, neighbor_environments
                )
            )
            side_accepted = bool(cap_environment)
            side_records[side] = {
                "input": cap_text,
                "cap_attachment_environment": cap_environment,
                "neighbor_attachment_environments": neighbor_environments,
                "applied_port_maps": list(
                    derive_backbone_interface(
                        components[spec.cu_index].port_count
                    ).left_ports
                    if side == "left"
                    else derive_backbone_interface(
                        components[spec.cu_index].port_count
                    ).right_ports
                ),
                "per_port": port_rows,
                "paired_cap": dict(spec.paired_resp_caps).get(side),
                "attachment_element_matches_all_used_neighbor_contexts": (
                    element_matches
                ),
                "first_shell_environment_matches_all_used_neighbor_contexts": (
                    first_shell_matches
                ),
                "minimal_hydrocarbon_cap_accepted": minimal_hydrocarbon_cap,
                "validation_mode": (
                    "exact_first_shell"
                    if first_shell_matches
                    else "user_selected_minimal_hydrocarbon_cap"
                    if minimal_hydrocarbon_cap
                    else "user_selected_context_mismatch"
                ),
                "accepted": side_accepted,
                "first_shell_recommendation_met": first_shell_matches,
                "terminal_policy": (
                    f"The artificial {side} RESP cap is not used for the "
                    f"{excluded_terminal} state; the physical chain cap is retained."
                ),
                "rationale": (
                    "A one-carbon neutral sp3 cap is an explicit low-cost "
                    "hydrocarbon truncation and need not reproduce the complete "
                    "neighbor first shell; all other caps must reproduce the "
                    "first-shell functional context. The cap is removed after "
                    "charge projection."
                ),
            }
        directional_cap_rows.append(
            {
                "cu_library_index": spec.cu_index,
                "cu_smiles": components[spec.cu_index].normalized_smiles,
                "occurrence_count": len(occurrences),
                "left": side_records["left"],
                "right": side_records["right"],
                "accepted": (
                    side_records["left"]["accepted"]
                    and side_records["right"]["accepted"]
                ),
                "first_shell_recommendation_met": (
                    side_records["left"]["first_shell_recommendation_met"]
                    and side_records["right"]["first_shell_recommendation_met"]
                ),
            }
        )
    directional_caps_accepted = all(row["accepted"] for row in directional_cap_rows)
    directional_caps_first_shell_recommended = all(
        row["first_shell_recommendation_met"] for row in directional_cap_rows
    )
    write_json(
        out_dir / "directional_resp_cap_design_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "directional_resp_cap_chemical_context_audit",
            "entries": directional_cap_rows,
            "accepted": directional_caps_accepted,
            "first_shell_recommendation_met": (
                directional_caps_first_shell_recommended
            ),
            "context_mismatch_count": sum(
                not row["first_shell_recommendation_met"]
                for row in directional_cap_rows
            ),
            "policy": (
                "RESP caps are artificial boundary models, distinct from retained "
                "physical chain caps. Any syntactically and chemically valid one-port "
                "user cap is accepted. Reproducing the adjacent atom's element, "
                "formal charge, hybridization, aromaticity, bond orders, and heavy-atom "
                "first shell is strongly recommended and audited, but a deliberate "
                "lower-cost truncation remains a user-controlled modeling choice."
            ),
        },
    )

    # Directional automatic caps are represented explicitly only by the
    # CU-state model builder.  The legacy whole-CRU builder uses fixed methyl
    # truncations and must not be selected after auditing different caps.
    cu_state_mode = (
        bool(auto_resp_cap)
        or not crosslinked_mode
        or len(branching_indices) > 1
        or len(components) > 4
    )
    if not cu_state_mode:
        ordinary_instances, ordinary_connections, ordinary_projections = _ordinary_instances(
            name, components
        )
        ordinary_mol = assemble_model(
            ordinary_instances,
            ordinary_connections,
            model_name=f"{name}_THREE_CRU_ORDINARY_TYPING",
        )
        ordinary_model = write_model(ordinary_mol, out_dir, prefix="ordinary_typing_model")

        assert branching is not None and linker is not None and branch_ports is not None
        cross_instances, cross_connections, cross_projections = _crosslinked_instances(
            name, components, branching, primary_branching_index, linker, branch_ports
        )
        crosslinked_mol = assemble_model(
            cross_instances,
            cross_connections,
            model_name=f"{name}_CROSSLINKED_TYPING",
            random_seed=20260725,
        )
        crosslinked_model = write_model(
            crosslinked_mol, out_dir, prefix="crosslinked_typing_model"
        )
        resp_plan = write_whole_cru_resp_models(
            out_dir,
            name=name,
            components=components,
            branching=branching,
            branching_index=primary_branching_index,
            crosslinker=linker,
            branch_ports=branch_ports,
            cu_charge=cu_charge,
            crosslinker_charge=crosslinker_charge,
        )
    else:
        ordinary_projections: dict[str, str] = {}
        cross_projections: dict[str, str] = {}
        ordinary_model = {
            "accepted": True,
            "skipped": True,
            "reason": "CU-state mode avoids large whole-CRU ordinary typing model embedding",
            "residue_instance_count": 0,
            "component_instance_count": 0,
        }
        crosslinked_model = {
            "accepted": True,
            "skipped": True,
            "reason": (
                "ordinary-polymer mode has no crosslinked typing model"
                if not crosslinked_mode
                else "CU-state mode avoids large whole-CRU crosslinked typing model embedding"
            ),
            "residue_instance_count": 0,
            "component_instance_count": 0,
        }
        resp_plan = write_cu_state_resp_models(
            out_dir,
            name=name,
            components=components,
            branching=branching,
            branching_indices=branching_indices,
            crosslinker=linker,
            branch_ports_by_index=branch_ports_by_index,
            cu_charge=cu_charge,
            resp_cap_specs=resp_cap_specs,
            starting_cap=starting_cap,
            ending_cap=ending_cap,
            starting_cap_component=starting_cap_component,
            ending_cap_component=ending_cap_component,
            starting_cap_charge=starting_cap_charge,
            ending_cap_charge=ending_cap_charge,
            multi_edge_ending_cap="F" if multi_edge_ending_fluoro else "H",
            crosslinker_charge=crosslinker_charge,
        )

    foyer_audits: dict[str, Any] = {}
    projections: dict[str, Any] = {}
    overlay_audit: dict[str, Any] | None = None
    if run_foyer and cu_state_mode and crosslinked_mode:
        raise ValueError(
            "Foyer atom typing for CU-state multi-branch packages is not yet implemented; "
            "run copolymer-input without --run-foyer to generate the chemistry/RESP package first."
        )
    if run_foyer and cu_state_mode:
        # Ordinary mode has no crosslinked context. Reuse the same CU-state
        # typing path used by --auto-resp so direct --run-foyer behaves identically.
        from .cu_state_typing import write_cu_state_typing_contexts

        typing_plan = write_cu_state_typing_contexts(
            out_dir,
            run_foyer=True,
            foyer_python=foyer_python,
            foyer_xml=foyer_xml,
        )
        ordinary_typing_path = (
            out_dir
            / "cru_neighborhood_typing"
            / "ordinary_cru_neighborhood_foyer_typing_audit.json"
        )
        projection_path = out_dir / "cu_state_projected_atom_types_audit.json"
        foyer_audits = {"ordinary": read_json(ordinary_typing_path)}
        projections = {"ordinary": read_json(projection_path)}
    elif run_foyer:
        base_xml = (
            Path(foyer_xml).resolve()
            if foyer_xml
            else find_foyer_forcefield_xml(out_dir, python_executable=foyer_python)
        )
        if base_xml is None or not base_xml.exists():
            effective_foyer_xml = foyer_xml
        else:
            effective_xml_path, overlay_audit = prepare_aryl_ester_foyer_xml(
                base_xml, out_dir
            )
            effective_foyer_xml = str(effective_xml_path)
        ordinary_typing = attempt_foyer_atom_typing_for_mol2(
            Path(ordinary_model["mol2"]),
            out_dir,
            audit_name="ordinary_foyer_typing_audit",
            atom_types_csv="ordinary_all_atom_types.csv",
            python_executable=foyer_python,
            forcefield_xml=effective_foyer_xml,
        )
        crosslinked_typing = attempt_foyer_atom_typing_for_mol2(
            Path(crosslinked_model["mol2"]),
            out_dir,
            audit_name="crosslinked_foyer_typing_audit",
            atom_types_csv="crosslinked_all_atom_types.csv",
            python_executable=foyer_python,
            forcefield_xml=effective_foyer_xml,
        )
        foyer_audits = {
            "ordinary": ordinary_typing,
            "crosslinked": crosslinked_typing,
        }
        projections = {
            "ordinary": _project_atom_types(
                Path(ordinary_model["provenance_csv"]),
                ordinary_typing,
                ordinary_projections,
                out_dir / "ordinary_residue_atom_types.csv",
            ),
            "crosslinked": _project_atom_types(
                Path(crosslinked_model["provenance_csv"]),
                crosslinked_typing,
                cross_projections,
                out_dir / "crosslinked_residue_atom_types.csv",
            ),
        }

    atom_typing_ready = (
        run_foyer
        and all(audit.get("success") for audit in foyer_audits.values())
        and all(projection.get("success") for projection in projections.values())
    )
    parameter_audit = {
        "created_at": utc_timestamp(),
        "atom_typing_requested": run_foyer,
        "atom_typing_complete": atom_typing_ready,
        "ordinary_model_foyer_success": foyer_audits.get("ordinary", {}).get("success"),
        "crosslinked_model_foyer_success": foyer_audits.get("crosslinked", {}).get("success"),
        "foyer_overlay": overlay_audit,
        "projected_residue_types_complete": all(
            projection.get("success") for projection in projections.values()
        ) if projections else False,
        "bonded_parameter_completeness": (
            "not_established_by_atom_typing; requires a separate strict parameter audit"
            if atom_typing_ready
            else "not_established"
        ),
        "gromacs_parameter_completeness": "requires generated RTP/ITP and grompp; not inferred from atom typing alone",
        "production_ready": False,
    }
    write_json(out_dir / "parameter_readiness_audit.json", parameter_audit)
    if run_foyer:
        suitability = write_forcefield_suitability_reports(out_dir)
        parameter_audit["forcefield_suitability"] = str(
            out_dir / "forcefield_suitability.json"
        )
        parameter_audit["suitability_status"] = suitability["status"]
        write_json(out_dir / "parameter_readiness_audit.json", parameter_audit)

    input_audit = {
        "created_at": utc_timestamp(),
        "name": name,
        "input": {
            "CRU": cru,
            "branching_residue": branching_residue,
            "polymer_mode": "crosslinked_polymer" if crosslinked_mode else "ordinary_polymer",
            "branching_index": (
                None
                if not branching_indices
                else primary_branching_index
                if len(branching_indices) == 1
                else branching_indices
            ),
            "branching_indices": branching_indices,
            "crosslinker": crosslinker,
            "CU_charge": cu_charge,
            "starting_cap": starting_cap,
            "resp_cap": [spec.input_token for spec in resp_cap_specs],
            "resp_cap_source": resp_cap_source,
            "ending_cap": ending_cap,
            "crosslinker_charge": crosslinker_charge,
            "counterion_species": (
                counterion_species
                if crosslinked_mode and crosslinker_charge != 0
                else "none"
            ),
            "counterion_species_requested": requested_counterion_species,
            "chains": chains,
            "cus_per_chain": cus_per_chain,
            "crosslinks": crosslinks,
            "box_height_nm": float(box_height_nm),
            "force_field_backend": force_field_backend,
        },
        "interpretation": {
            "CRU_order": [f"CU{index}" for index in range(len(cru))],
            "replacement": (
                "none; ordinary polymer contains no post-reaction branching state"
                if not crosslinked_mode
                else
                f"CU{primary_branching_index} -> post-reaction branching residue"
                if len(branching_indices) == 1
                else f"CU{branching_indices} -> post-reaction branching residue"
            ),
            "resp_granularity": "CU_state" if cu_state_mode else "whole_CRU",
            "ordinary_typing_context": (
                "skipped in CU-state mode"
                if cu_state_mode
                else "three complete CRU copies with real H end caps"
            ),
            "crosslinked_typing_context": (
                None
                if not crosslinked_mode
                else
                "resp_cap-VP_BRANCH-resp_cap / XLINK / resp_cap-VP_BRANCH-resp_cap"
                if cu_state_mode
                else "two H-CRU-CRU_BRANCH-CRU-H chains connected through one crosslinker"
            ),
            "crosslinked_chain_expansion": [] if not crosslinked_mode else [
                [
                    (
                        f"CU{cu_index}_BRANCH"
                        if cru_copy == 1 and cu_index in branching_indices
                        else f"CU{cu_index}"
                    )
                    for cru_copy in range(3)
                    for cu_index in range(len(components))
                ]
                for _chain in ("A", "B")
            ],
            "crosslinked_context_residue_instances": (
                0 if cu_state_mode else len(cross_instances)
            ),
            "projected_crosslinked_states": sorted(cross_projections),
        },
        "directional_resp_caps_accepted": directional_caps_accepted,
        "directional_resp_caps_first_shell_recommended": (
            directional_caps_first_shell_recommended
        ),
        "directional_resp_cap_context_mismatch_count": sum(
            not row["first_shell_recommendation_met"]
            for row in directional_cap_rows
        ),
        "accepted": (
            ordinary_model["accepted"]
            and crosslinked_model["accepted"]
            and directional_caps_accepted
        ),
    }
    write_json(out_dir / "chemical_input_audit.json", input_audit)

    summary = {
        "created_at": utc_timestamp(),
        "out_dir": str(out_dir),
        "polymer_mode": "crosslinked_polymer" if crosslinked_mode else "ordinary_polymer",
        "chemical_input_accepted": input_audit["accepted"],
        "directional_resp_caps_first_shell_recommended": (
            directional_caps_first_shell_recommended
        ),
        "directional_resp_cap_context_mismatch_count": sum(
            not row["first_shell_recommendation_met"]
            for row in directional_cap_rows
        ),
        "ordered_cu_count": len(components),
        "residue_state_count": state_plan["residue_state_count"],
        "ordinary_model": ordinary_model,
        "crosslinked_model": crosslinked_model,
        "resp_model_plan": resp_plan,
        "target_system": target_payload,
        "ordinary_chain_target": normalized.get("ordinary_chain_target"),
        "capability_contract": capability_payload,
        "foyer_requested": run_foyer,
        "atom_typing_complete": atom_typing_ready,
        "passed": input_audit["accepted"] and (atom_typing_ready if run_foyer else True),
    }
    write_json(out_dir / "copolymer_input_package_summary.json", summary)
    return summary
