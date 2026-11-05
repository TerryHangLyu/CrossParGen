from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .backbone_ports import adjacent_backbone_connections, derive_backbone_interface
from .copolymer_input import (
    ComponentSpec,
    InstanceSpec,
    add_multi_edge_fluoro_end,
    assemble_model,
)


def build_multi_edge_chain(
    *,
    components: Sequence[ComponentSpec],
    component_sequence: Sequence[int],
    residue_names: Sequence[str],
    rtp_atom_orders: dict[str, list[str]],
    output_pdb: Path,
    random_seed: int,
    ending_cap: str = "H",
) -> dict[str, Any]:
    """Build an H-terminated ordinary ladder chain without PolyConf.

    The chemical graph is authoritative: every adjacent residue pair receives
    all bonds derived from the mapped multi-port interface before RDKit embeds
    and relaxes one conformer.  Atom names and order are then reconciled with
    the generated RTP so pdb2gmx sees the same residue contract.
    """

    if not component_sequence:
        raise ValueError("A multi-edge chain requires at least one residue.")
    if len(component_sequence) != len(residue_names):
        raise ValueError("Component and residue-name sequences have different lengths.")
    if len(set(component_sequence)) != 1:
        raise ValueError(
            "multi_edge_multicomponent_not_supported: the first multi-edge "
            "chain materializer supports one repeating CU graph only."
        )

    interfaces = [
        derive_backbone_interface(components[index].port_count)
        for index in component_sequence
    ]
    widths = {interface.width for interface in interfaces}
    if len(widths) != 1 or next(iter(widths)) <= 1:
        raise ValueError(
            "The direct multi-edge chain builder requires one compatible "
            f"interface width greater than one; found {sorted(widths)}."
        )
    width = next(iter(widths))

    instances: list[InstanceSpec] = []
    for residue_index, (component_index, residue_name) in enumerate(
        zip(component_sequence, residue_names, strict=True), start=1
    ):
        role = (
            "starting"
            if residue_index == 1
            else "ending"
            if residue_index == len(component_sequence)
            else "normal"
        )
        instances.append(
            InstanceSpec(
                instance_id=f"R{residue_index - 1}_CU{component_index}",
                component=components[component_index],
                residue_state=residue_name,
                residue_index=residue_index,
                project_role=role,
                residue_instance_id=f"R{residue_index - 1}_CRU",
                component_slot=component_index,
            )
        )

    connections: list[tuple[str, int, str, int, str]] = []
    for left, right in zip(instances, instances[1:]):
        connections.extend(
            adjacent_backbone_connections(
                left.instance_id,
                left.component.port_count,
                right.instance_id,
                right.component.port_count,
                "multi-edge ordinary-chain junction",
            )
        )
    if ending_cap == "F":
        terminal = instances[-1]
        add_multi_edge_fluoro_end(
            instances,
            connections,
            terminal_instance=terminal.instance_id,
            terminal_component=terminal.component,
        )
    elif ending_cap != "H":
        raise ValueError(f"Unsupported multi-edge ending cap: {ending_cap}")

    molecule = assemble_model(
        instances,
        connections,
        model_name="multi_edge_uncrosslinked_chain",
        random_seed=random_seed,
        embed_geometry=False,
    )
    Chem = __import__("rdkit.Chem", fromlist=["Chem"])

    rd_depictor = __import__("rdkit.Chem.rdDepictor", fromlist=["Compute2DCoords"])
    rd_depictor.Compute2DCoords(molecule, canonOrient=True, clearConfs=True)
    conformer = molecule.GetConformer()
    coordinates = np.array(
        [
            [
                conformer.GetAtomPosition(index).x,
                conformer.GetAtomPosition(index).y,
                conformer.GetAtomPosition(index).z,
            ]
            for index in range(molecule.GetNumAtoms())
        ],
        dtype=float,
    )
    original_bond_lengths = {
        bond.GetIdx(): float(
            np.linalg.norm(
                coordinates[bond.GetBeginAtomIdx()]
                - coordinates[bond.GetEndAtomIdx()]
            )
        )
        for bond in molecule.GetBonds()
    }

    fold_records: list[dict[str, Any]] = []
    if width == 2 and len(residue_names) > 8:
        rng = np.random.default_rng(random_seed)
        fold_interval = 6
        residue_by_atom = np.array(
            [atom.GetIntProp("_xpoly_residue_index") for atom in molecule.GetAtoms()]
        )
        for next_residue in range(fold_interval + 1, len(residue_names), fold_interval):
            axis_atoms = sorted(
                {
                    atom.GetIdx()
                    for atom in molecule.GetAtoms()
                    if atom.GetIntProp("_xpoly_residue_index") == next_residue
                    and atom.HasProp("_xpoly_polymer_left_port_maps")
                }
            )
            if len(axis_atoms) != 2:
                raise ValueError(
                    "A two-edge backbone fold requires two distinct left-interface "
                    f"atoms at residue {next_residue}; found {axis_atoms}."
                )
            origin = coordinates[axis_atoms[0]].copy()
            axis = coordinates[axis_atoms[1]] - origin
            axis_norm = float(np.linalg.norm(axis))
            if axis_norm <= 1.0e-8:
                raise ValueError(
                    f"Degenerate multi-edge fold axis at residue {next_residue}."
                )
            axis /= axis_norm
            angle_degrees = float(rng.uniform(65.0, 115.0))
            if len(fold_records) % 2:
                angle_degrees *= -1.0
            angle = np.deg2rad(angle_degrees)
            selected = np.flatnonzero(residue_by_atom >= next_residue)
            relative = coordinates[selected] - origin
            rotated = (
                relative * np.cos(angle)
                + np.cross(axis, relative) * np.sin(angle)
                + np.outer(relative @ axis, axis) * (1.0 - np.cos(angle))
            )
            coordinates[selected] = rotated + origin
            fold_records.append(
                {
                    "next_residue": next_residue,
                    "axis_atom_indices_zero_based": axis_atoms,
                    "angle_degrees": round(angle_degrees, 6),
                }
            )

    for atom_index, (x, y, z) in enumerate(coordinates):
        conformer.SetAtomPosition(atom_index, (float(x), float(y), float(z)))
    maximum_bond_length_drift = max(
        (
            abs(
                float(
                    np.linalg.norm(
                        coordinates[bond.GetBeginAtomIdx()]
                        - coordinates[bond.GetEndAtomIdx()]
                    )
                )
                - original_bond_lengths[bond.GetIdx()]
            )
            for bond in molecule.GetBonds()
        ),
        default=0.0,
    )

    atom_rows: list[tuple[int, int, str, str]] = []
    for atom in molecule.GetAtoms():
        residue_index = atom.GetIntProp("_xpoly_residue_index")
        residue_name = residue_names[residue_index - 1]
        atom_name = atom.GetProp("_xpoly_local_name")
        atom_rows.append((atom.GetIdx(), residue_index, residue_name, atom_name))

    order_lookup = {
        residue_name: {name: index for index, name in enumerate(rtp_atom_orders[residue_name])}
        for residue_name in set(residue_names)
    }
    missing_names: list[dict[str, Any]] = []
    extra_names: list[dict[str, Any]] = []
    for residue_index, residue_name in enumerate(residue_names, start=1):
        observed = {
            atom_name
            for _atom_index, row_residue, _row_name, atom_name in atom_rows
            if row_residue == residue_index
        }
        expected = set(rtp_atom_orders[residue_name])
        if expected - observed:
            missing_names.append(
                {
                    "residue_index": residue_index,
                    "residue_name": residue_name,
                    "atoms": sorted(expected - observed),
                }
            )
        if observed - expected:
            extra_names.append(
                {
                    "residue_index": residue_index,
                    "residue_name": residue_name,
                    "atoms": sorted(observed - expected),
                }
            )
    if missing_names or extra_names:
        raise ValueError(
            "Multi-edge chain atom names do not match the generated RTP: "
            f"missing={missing_names}, extra={extra_names}"
        )

    permutation = [
        atom_index
        for atom_index, _residue_index, _residue_name, _atom_name in sorted(
            atom_rows,
            key=lambda row: (
                row[1],
                order_lookup[row[2]][row[3]],
            ),
        )
    ]
    molecule = Chem.RenumberAtoms(molecule, permutation)
    for atom in molecule.GetAtoms():
        residue_index = atom.GetIntProp("_xpoly_residue_index")
        residue_name = residue_names[residue_index - 1]
        atom_name = atom.GetProp("_xpoly_local_name")
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f"{atom_name:>4s}"[-4:])
        info.SetResidueName(f"{residue_name:>3s}"[-3:])
        info.SetResidueNumber(residue_index)
        info.SetChainId("A")
        info.SetIsHeteroAtom(False)
        atom.SetMonomerInfo(info)

    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    Chem.MolToPDBFile(molecule, str(output_pdb))

    cross_residue_bonds: list[dict[str, Any]] = []
    for bond in molecule.GetBonds():
        begin = bond.GetBeginAtom()
        end = bond.GetEndAtom()
        begin_residue = begin.GetIntProp("_xpoly_residue_index")
        end_residue = end.GetIntProp("_xpoly_residue_index")
        if begin_residue == end_residue:
            continue
        left, right = (
            (begin, end)
            if begin_residue < end_residue
            else (end, begin)
        )
        left_residue = left.GetIntProp("_xpoly_residue_index")
        right_residue = right.GetIntProp("_xpoly_residue_index")
        cross_residue_bonds.append(
            {
                "left_residue": left_residue,
                "right_residue": right_residue,
                "left_atom": left.GetProp("_xpoly_local_name"),
                "right_atom": right.GetProp("_xpoly_local_name"),
                "bond_order": float(bond.GetBondTypeAsDouble()),
            }
        )

    counts_by_junction = {
        f"{index}-{index + 1}": sum(
            row["left_residue"] == index and row["right_residue"] == index + 1
            for row in cross_residue_bonds
        )
        for index in range(1, len(residue_names))
    }
    expected_cross_residue_bonds = width * (len(residue_names) - 1)
    audit = {
        "schema": "crosspargen.multi_edge_chain/v1",
        "accepted": (
            len(cross_residue_bonds) == expected_cross_residue_bonds
            and all(count == width for count in counts_by_junction.values())
            and not missing_names
            and not extra_names
            and maximum_bond_length_drift <= 1.0e-6
        ),
        "construction_mode": "rdkit_multi_edge_graph_axis_folded_2d_layout",
        "geometry_construction": "full_graph_2d_layout_then_interface_axis_folding",
        "chain_pdb": str(output_pdb.resolve()),
        "residue_count": len(residue_names),
        "atom_count": molecule.GetNumAtoms(),
        "interface_width": width,
        "expected_cross_residue_bond_count": expected_cross_residue_bonds,
        "cross_residue_bond_count": len(cross_residue_bonds),
        "cross_residue_bonds": cross_residue_bonds,
        "junction_bond_counts": counts_by_junction,
        "component_sequence": list(component_sequence),
        "residue_sequence": list(residue_names),
        "random_seed": random_seed,
        "axis_fold_count": len(fold_records),
        "axis_folds": fold_records,
        "maximum_bond_length_drift_A": maximum_bond_length_drift,
        "coordinate_span_A": np.ptp(coordinates, axis=0).tolist(),
        "missing_rtp_atoms": missing_names,
        "extra_rtp_atoms": extra_names,
    }
    audit_path = output_pdb.with_suffix(".audit.json")
    audit_path.write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if not audit["accepted"]:
        raise RuntimeError(f"Multi-edge chain audit failed: {audit_path}")
    return audit
