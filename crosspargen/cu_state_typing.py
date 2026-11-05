from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_csv_rows, write_json
from .chemical_input import attempt_foyer_atom_typing_for_mol2, find_foyer_forcefield_xml
from .clp_ionic_parameter_layer import apply_state_specific_type_remap
from .copolymer_input import (
    BranchPortRoles,
    ComponentSpec,
    InstanceSpec,
    _assign_residue_local_names,
    _combine_instances,
    _crosslinked_instances,
    _ordinary_instances,
    _port_table,
    _rdkit,
    infer_branch_port_roles,
    mark_polymer_port_atoms,
    normalize_backbone_component,
    normalize_branching_residue,
    normalize_physical_cap,
    normalize_ports,
    prepare_copolymer_foyer_xml,
    write_model,
)
from .polymer_architecture import architecture_cu_sequence


def _assemble_model_topology_only(
    instances: list[InstanceSpec],
    connections: list[tuple[str, int, str, int, str]],
    *,
    model_name: str,
) -> Any:
    Chem, _AllChem, _BondType = _rdkit()
    rw = _combine_instances(instances)
    ports = _port_table(rw)
    mark_polymer_port_atoms(rw, instances, connections, ports)
    consumed: set[tuple[str, int]] = set()
    for left_instance, left_port, right_instance, right_port, _source in connections:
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

    dummy_indices = sorted(
        (atom.GetIdx() for atom in rw.GetAtoms() if atom.GetAtomicNum() == 0),
        reverse=True,
    )
    for atom_index in dummy_indices:
        rw.RemoveAtom(atom_index)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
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
        atom.SetProp("_xpoly_residue_instance", parent.GetProp("_xpoly_residue_instance"))
        atom.SetIntProp("_xpoly_component_slot", parent.GetIntProp("_xpoly_component_slot"))
        atom.SetProp("_xpoly_project_role", parent.GetProp("_xpoly_project_role"))
        atom.SetProp("_xpoly_local_name", local_name)
        atom.SetProp("_xpoly_atom_id", f"{parent.GetProp('_xpoly_instance')}_{local_name}")

    _assign_residue_local_names(mol)
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for index, _atom in enumerate(mol.GetAtoms()):
        conformer.SetAtomPosition(
            index,
            (
                float(index % 50) * 0.15,
                float((index // 50) % 20) * 0.15,
                float(index // 1000) * 0.15,
            ),
        )
    mol.AddConformer(conformer)
    mol.SetProp("_Name", model_name)
    return mol


def _package_name(package_dir: Path) -> str:
    audit_path = package_dir / "chemical_input_audit.json"
    if audit_path.exists():
        audit = read_json(audit_path)
        if audit.get("name"):
            return str(audit["name"])
    summary_path = package_dir / "copolymer_input_package_summary.json"
    if summary_path.exists():
        summary = read_json(summary_path)
        if summary.get("name"):
            return str(summary["name"])
    normalized_path = package_dir / "normalized_chemical_input.json"
    if normalized_path.exists():
        normalized = read_json(normalized_path)
        if normalized.get("name"):
            return str(normalized["name"])
    return package_dir.parent.name or "COPOLYMER"


def load_copolymer_specs(package_dir: Path) -> tuple[
    str,
    list[ComponentSpec],
    ComponentSpec | None,
    list[int],
    ComponentSpec | None,
    dict[int, BranchPortRoles],
    int,
]:
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    name = _package_name(package_dir)
    components = [
        normalize_backbone_component(row["input"], component_id=f"CU{row['index']}")
        for row in normalized["ordered_CU"]
    ]
    branching_row = normalized.get("branching_residue")
    branching = (
        normalize_branching_residue(branching_row["input"])
        if branching_row is not None
        else None
    )
    branch_indices = [int(index) for index in normalized["branching_indices"]]
    linker_row = normalized.get("crosslinker")
    linker = (
        normalize_ports(
            linker_row["input"],
            expected_ports=2,
            component_id="crosslinker",
        )
        if linker_row is not None
        else None
    )
    if branch_indices and (branching is None or linker is None):
        raise ValueError("Branch indices require branching_residue and crosslinker.")
    branch_ports_by_index = {
        index: infer_branch_port_roles(components[index], branching)
        for index in branch_indices
    }
    raw_product_charge = normalized["charge_constraints"].get(
        "crosslinked_product_target_charge"
    )
    product_charge = int(raw_product_charge or 0)
    return name, components, branching, branch_indices, linker, branch_ports_by_index, product_charge


# Compatibility alias for historical scripts. Production code uses the generic name.
_load_system181_specs = load_copolymer_specs


def _component_key(component: ComponentSpec) -> str:
    return component.normalized_smiles


def _branch_neighborhood_key(
    *,
    components: list[ComponentSpec],
    branching: ComponentSpec,
    branch_index: int,
    linker: ComponentSpec,
    product_charge: int,
) -> str:
    payload = {
        "branch_index": branch_index,
        "left_neighbor": _component_key(components[branch_index - 1])
        if branch_index > 0
        else None,
        "branching": branching.normalized_smiles,
        "right_neighbor": _component_key(components[branch_index + 1])
        if branch_index + 1 < len(components)
        else None,
        "crosslinker": linker.normalized_smiles,
        "product_charge": product_charge,
        "context": "CRU_start-branch_CRU_normal-CRU_end",
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:16]


def _typed_by_name(typing_audit: dict[str, Any]) -> dict[str, str]:
    aliases = {
        "xpoly_opls_557_terminal": "opls_557",
        "xpoly_opls_908_aromatic_ring5_n": "opls_908",
        "xpoly_opls_911_aromatic_ring5_n": "opls_911",
        "xpoly_opls_908_aromatic_ring6_n": "opls_908",
        "xpoly_opls_911_aromatic_ring6_n": "opls_911",
    }
    def native_type(atom_type: str) -> str:
        if atom_type in aliases:
            return aliases[atom_type]
        match = re.match(r"^xpoly_(opls_\d+)(?:_|$)", atom_type)
        return match.group(1) if match else atom_type

    return {
        str(row.get("name")): native_type(str(row.get("type") or ""))
        for row in typing_audit.get("assigned_atom_types", [])
    }


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _cu_index_from_instance(instance_id: str) -> int:
    match = re.search(r"_CU(\d+)(?:_|$)", instance_id)
    if not match:
        raise ValueError(f"Could not derive CU index from instance_id={instance_id!r}")
    return int(match.group(1))


def _project_ordinary(
    provenance_path: Path,
    typing_audit: dict[str, Any] | None,
    output_rows: list[dict[str, Any]],
    *,
    last_cu_index: int,
    normal_residue_index: int | None = None,
) -> None:
    typed = _typed_by_name(typing_audit or {})
    for row in _read_rows(provenance_path):
        residue_state = row["residue_state"]
        if row["component_id"] == "starting_cap":
            cu_index = 0
            target_state = "CU0_START"
            source_role = "physical_starting_cap"
        elif row["component_id"] == "ending_cap":
            cu_index = last_cu_index
            target_state = f"CU{last_cu_index}_END"
            source_role = "physical_ending_cap"
        else:
            cu_index = _cu_index_from_instance(row["instance_id"])
            target_state = ""
            source_role = ""
        if target_state:
            pass
        elif residue_state.endswith("_CRU_START"):
            if cu_index != 0:
                continue
            target_state = "CU0_START"
            source_role = "CRU_start_leftmost_CU"
        elif residue_state.endswith("_CRU_END"):
            if cu_index != last_cu_index:
                continue
            target_state = f"CU{last_cu_index}_END"
            source_role = "CRU_end_rightmost_CU"
        elif residue_state.endswith("_CRU_NORMAL"):
            if (
                normal_residue_index is not None
                and int(row["residue_index"]) != normal_residue_index
            ):
                continue
            target_state = f"CU{cu_index}_NORMAL"
            source_role = (
                "CRU_internal_center_normal_CU"
                if normal_residue_index is not None
                else "CRU_normal_CU"
            )
        else:
            continue
        atom_type = typed.get(row["mol2_name"], "")
        output_rows.append(
            {
                "target_state": target_state,
                "state_family": "ordinary",
                "cu_index": cu_index,
                "rtp_atom_name": row["local_atom_name"],
                "element": row["element"],
                "formal_charge": row.get("formal_charge", ""),
                "positive_aromatic_ring_context": row.get(
                    "positive_aromatic_ring_context", "False"
                ),
                "positive_aromatic_ring_member": row.get(
                    "positive_aromatic_ring_member", "False"
                ),
                "positive_aromatic_ring_sizes": row.get(
                    "positive_aromatic_ring_sizes", ""
                ),
                "positive_aromatic_ring_nitrogen_counts": row.get(
                    "positive_aromatic_ring_nitrogen_counts", ""
                ),
                "atom_type": atom_type,
                "typing_status": "foyer_assigned" if atom_type else "foyer_missing_or_not_run",
                "source_model": "ordinary_cru_neighborhood_typing_model",
                "source_role": source_role,
                "source_atom": row["mol2_name"],
                "source_residue_instance": row["residue_instance_id"],
                "source_component_instance": row["instance_id"],
            }
        )


def _collapse_projection_consensus(
    rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Collapse repeated architecture occurrences only when their types agree."""

    grouped: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["target_state"]), str(row["rtp_atom_name"]))].append(row)
    collapsed: list[dict[str, Any]] = []
    conflicts: list[dict[str, Any]] = []
    for key in sorted(grouped):
        occurrences = grouped[key]
        signatures = sorted(
            {
                (str(row.get("atom_type", "")), str(row.get("element", "")))
                for row in occurrences
            }
        )
        if len(signatures) != 1:
            conflicts.append(
                {
                    "target_state": key[0],
                    "rtp_atom_name": key[1],
                    "signatures": [list(value) for value in signatures],
                    "source_atoms": [row.get("source_atom") for row in occurrences],
                }
            )
            continue
        representative = dict(occurrences[0])
        representative["architecture_occurrence_count"] = len(occurrences)
        representative["architecture_source_atoms"] = " ".join(
            str(row.get("source_atom", "")) for row in occurrences
        )
        collapsed.append(representative)
    return collapsed, conflicts


def _project_branch(
    provenance_path: Path,
    typing_audit: dict[str, Any] | None,
    *,
    branch_index: int,
    branch_key: str,
    output_rows: list[dict[str, Any]],
) -> None:
    typed = _typed_by_name(typing_audit or {})
    for row in _read_rows(provenance_path):
        atom_type = typed.get(row["mol2_name"], "")
        if row["component_id"] == "branching_residue" and row["instance_id"].startswith("A_R1_"):
            target_state = f"CU{branch_index}_BRANCH"
            source_role = "branch_CRU_normal_chain_A"
        elif row["component_id"] == "crosslinker":
            target_state = "XLINK"
            source_role = "XLINK"
        else:
            continue
        output_rows.append(
            {
                "target_state": target_state,
                "state_family": "crosslinked",
                "cu_index": branch_index if target_state != "XLINK" else "",
                "rtp_atom_name": row["local_atom_name"],
                "element": row["element"],
                "formal_charge": row.get("formal_charge", ""),
                "positive_aromatic_ring_context": row.get(
                    "positive_aromatic_ring_context", "False"
                ),
                "positive_aromatic_ring_member": row.get(
                    "positive_aromatic_ring_member", "False"
                ),
                "positive_aromatic_ring_sizes": row.get(
                    "positive_aromatic_ring_sizes", ""
                ),
                "positive_aromatic_ring_nitrogen_counts": row.get(
                    "positive_aromatic_ring_nitrogen_counts", ""
                ),
                "atom_type": atom_type,
                "typing_status": "foyer_assigned" if atom_type else "foyer_missing_or_not_run",
                "source_model": f"branch_context_{branch_key}_typing_model",
                "source_role": source_role,
                "source_atom": row["mol2_name"],
                "source_residue_instance": row["residue_instance_id"],
                "source_component_instance": row["instance_id"],
            }
        )


def _write_chemical_analog_assignment_audit(
    package_dir: Path, projected_rows: list[dict[str, Any]]
) -> dict[str, Any]:
    analog_rows: list[dict[str, Any]] = []
    imidazole_types = {f"opls_{index}" for index in range(557, 566)}
    clp_layer_applied = (
        package_dir / "clp_ionic_parameter_layer_typing_audit.json"
    ).exists()
    for row in projected_rows:
        atom_type = str(row.get("atom_type", ""))
        positive_ring = str(
            row.get("positive_aromatic_ring_context", "False")
        ).lower() in {"1", "true", "yes"}
        if (
            positive_ring
            and atom_type in {"opls_562", "opls_563", "opls_564", "opls_565"}
            and clp_layer_applied
        ):
            # The H LJ rows are identical to the CL&P source. Their bonded
            # context is selected by the remapped charged-ring heavy classes.
            continue
        if positive_ring and atom_type in imidazole_types:
            classification = (
                "native_gromacs_parameter/chemical_analog_smarts_assignment"
            )
            rationale = (
                "Native GROMACS OPLS-AA labels opls_557-opls_565 for neutral "
                "imidazole; this atom belongs to a positively charged aromatic "
                "imidazolium ring. RESP replaces the stock charge but does not "
                "validate the native LJ or bonded parameters for this ionic state."
            )
        elif atom_type in {"opls_474", "opls_475"}:
            classification = (
                "native_gromacs_parameter/chemical_analog_smarts_assignment"
            )
            rationale = (
                "Alkyl sulfonate was mapped to native GROMACS SY/OY classes by "
                "an audited chemical analogy."
            )
        else:
            continue
        analog_rows.append(
            {
                "target_state": row.get("target_state", ""),
                "rtp_atom_name": row.get("rtp_atom_name", ""),
                "element": row.get("element", ""),
                "formal_charge": row.get("formal_charge", ""),
                "atom_type": atom_type,
                "source_model": row.get("source_model", ""),
                "source_atom": row.get("source_atom", ""),
                "classification": classification,
                "rationale": rationale,
            }
        )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_chemical_analog_atom_type_assignments",
        "policy": (
            "A complete SMARTS match is not proof of force-field coverage. "
            "Assignments that reuse native parameters for a distinct charged "
            "chemical environment remain explicit production caveats."
        ),
        "references": [
            {
                "url": (
                    "https://github.com/gromacs/gromacs/blob/main/share/top/"
                    "oplsaa.ff/atomtypes.atp"
                ),
                "evidence": (
                    "Native GROMACS labels opls_557-opls_565 as imidazole types."
                ),
            },
            {
                "doi": "10.1021/jp0362133",
                "url": "https://doi.org/10.1021/jp0362133",
                "evidence": (
                    "The CL&P work developed and validated additional terms for "
                    "dialkylimidazolium cations in an OPLS-AA/AMBER framework."
                ),
            },
            {
                "doi": "10.1021/acs.jctc.7b00520",
                "url": "https://doi.org/10.1021/acs.jctc.7b00520",
                "evidence": (
                    "OPLS-2009IL imidazolium parameters were revisited and adapted "
                    "for GROMACS molecular dynamics."
                ),
            },
            {
                "doi": "10.1021/jp800281e",
                "url": "https://doi.org/10.1021/jp800281e",
                "evidence": (
                    "The CL&P extension provides OPLS-derived parameters for "
                    "both trialkylimidazolium and alkylsulfonate ions."
                ),
            },
        ],
        "assignment_count": len(analog_rows),
        "assignments": analog_rows,
        "typing_complete": all(bool(row.get("atom_type")) for row in projected_rows),
        "production_ready": not analog_rows,
        "accepted": bool(projected_rows),
        "required_resolution": (
            "Adopt and provenance-audit a validated imidazolium/sulfonate parameter "
            "set, or explicitly accept each chemical analogy before a formal "
            "membrane run."
            if analog_rows
            else None
        ),
    }
    write_json(package_dir / "cu_state_chemical_analog_assignment_audit.json", audit)
    write_csv_rows(
        package_dir / "cu_state_chemical_analog_assignments.csv", analog_rows
    )
    return audit


def _read_rtp_atom_rows(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    in_atoms = False
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(";"):
            continue
        if stripped.startswith("["):
            in_atoms = stripped == "[ atoms ]"
            continue
        if not in_atoms:
            continue
        parts = stripped.split()
        if len(parts) >= 3:
            rows.append(
                {
                    "atom_name": parts[0],
                    "element": _element_from_atom_name(parts[0]),
                    "atom_type": parts[1],
                    "charge": parts[2],
                }
            )
    return rows


def _element_from_atom_name(atom_name: str) -> str:
    if len(atom_name) >= 2 and atom_name[:2].title() in {"Cl", "Br"}:
        return atom_name[:2].title()
    return atom_name[0].upper()


def _assign_reference_rows_by_element(
    rows: list[dict[str, Any]],
    reference: list[dict[str, str]],
    *,
    source: str,
    status: str,
) -> tuple[int, list[dict[str, Any]]]:
    queues: dict[str, list[dict[str, str]]] = defaultdict(list)
    last_by_element: dict[str, dict[str, str]] = {}
    for ref in reference:
        queues[ref["element"]].append(ref)
        last_by_element[ref["element"]] = ref
    assigned = 0
    problems: list[dict[str, Any]] = []
    for row in rows:
        if row.get("atom_type"):
            continue
        element = row["element"]
        if not queues[element]:
            reusable = last_by_element.get(element)
            if reusable is not None:
                row["atom_type"] = reusable["atom_type"]
                row["typing_status"] = f"{status}_reused_element_type"
                row["atom_type_source"] = source + ":reused_element_type"
                row["reference_rtp_atom_name"] = reusable["atom_name"]
                row["reference_rtp_charge"] = reusable["charge"]
                assigned += 1
                problems.append(
                    {
                        "source": source,
                        "element": element,
                        "source_atom": row["source_atom"],
                        "reference_rtp_atom_name": reusable["atom_name"],
                        "reason": "reference_element_queue_exhausted_reused_last_same_element_type",
                        "severity": "production_caveat",
                    }
                )
                continue
            problems.append(
                {
                    "source": source,
                    "element": element,
                    "source_atom": row["source_atom"],
                    "reason": "reference_element_queue_exhausted",
                }
            )
            continue
        ref = queues[element].pop(0)
        row["atom_type"] = ref["atom_type"]
        row["typing_status"] = status
        row["atom_type_source"] = source
        row["reference_rtp_atom_name"] = ref["atom_name"]
        row["reference_rtp_charge"] = ref["charge"]
        assigned += 1
    for element, remaining in sorted(queues.items()):
        if remaining:
            problems.append(
                {
                    "source": source,
                    "element": element,
                    "remaining_reference_atoms": len(remaining),
                    "reason": "reference_atoms_unused",
                    "severity": "production_caveat",
                }
            )
    return assigned, problems


def _source_suffix(source_atom: str) -> str:
    return source_atom.rsplit("_", 1)[-1]


def _reference_by_atom_name(reference: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {row["atom_name"]: row for row in reference}


def _assign_reference_rows_by_role(
    rows: list[dict[str, Any]],
    reference: list[dict[str, str]],
    role_map: dict[str, str],
    *,
    source: str,
    status: str,
) -> tuple[int, list[dict[str, Any]]]:
    reference_by_name = _reference_by_atom_name(reference)
    assigned = 0
    problems: list[dict[str, Any]] = []
    for row in rows:
        if row.get("atom_type"):
            continue
        suffix = _source_suffix(str(row["source_atom"]))
        ref_name = role_map.get(suffix)
        if not ref_name:
            problems.append(
                {
                    "source": source,
                    "source_atom": row["source_atom"],
                    "rtp_atom_name": row["rtp_atom_name"],
                    "reason": "missing_role_mapping",
                    "severity": "error",
                }
            )
            continue
        ref = reference_by_name.get(ref_name)
        if not ref:
            problems.append(
                {
                    "source": source,
                    "source_atom": row["source_atom"],
                    "reference_rtp_atom_name": ref_name,
                    "reason": "mapped_reference_atom_missing",
                    "severity": "error",
                }
            )
            continue
        if ref["element"] != row["element"]:
            problems.append(
                {
                    "source": source,
                    "source_atom": row["source_atom"],
                    "rtp_atom_name": row["rtp_atom_name"],
                    "element": row["element"],
                    "reference_rtp_atom_name": ref_name,
                    "reference_element": ref["element"],
                    "reason": "role_mapping_element_mismatch",
                    "severity": "error",
                }
            )
            continue
        row["atom_type"] = ref["atom_type"]
        row["typing_status"] = status
        row["atom_type_source"] = source
        row["reference_rtp_atom_name"] = ref["atom_name"]
        row["reference_rtp_charge"] = ref["charge"]
        assigned += 1
    return assigned, problems


def _cu0_role_map(*, start: bool) -> dict[str, str]:
    mapping = {
        "C1": "C1",
        "C12": "C2",
        "HC121": "H0K",
        "HC122": "H0M",
        "C2": "C0E",
        "C3": "C0C",
        "HC31": "H0N",
        "C4": "C0A",
        "HC41": "H0P",
        "N1": "N09",
        "C10": "C0B",
        "HC101": "H0Q",
        "C11": "C0D",
        "HC111": "H0O",
        "C5": "C01",
        "HC51": "H0R",
        "HC52": "H0S",
        "C6": "C00",
        "HC61": "H0T",
        "HC62": "H0U",
        "C7": "C02",
        "HC71": "H0V",
        "HC72": "H0W",
        "C8": "C03",
        "HC81": "H0X",
        "HC82": "H0Y",
        "C9": "C04",
        "HC91": "H0Z",
        "HC92": "H10",
        "S1": "S05",
        "O1": "O06",
        "O2": "O07",
        "O3": "O08",
    }
    if start:
        mapping.update(
            {
                "HC11": "H0I",
                "HC12": "H0J",
            }
        )
    else:
        mapping["HC11"] = "H0J"
    return mapping


def _vinylpyridine_normal_role_map() -> dict[str, str]:
    return {
        "C1": "C1",
        "HC11": "H0A",
        "C7": "C2",
        "HC71": "H0B",
        "HC72": "H0C",
        "C2": "C00",
        "C3": "C03",
        "HC31": "H0D",
        "C4": "C05",
        "HC41": "H0F",
        "N1": "N2",
        "C5": "C06",
        "HC51": "H0G",
        "C6": "C04",
        "HC61": "H0E",
    }


def _vinylpyridine_branch_role_map() -> dict[str, str]:
    return {
        "C1": "C01",
        "HC11": "H18",
        "C7": "C02",
        "HC71": "H16",
        "HC72": "H17",
        "C2": "C11",
        "C3": "C0Z",
        "HC31": "H19",
        "C4": "C0X",
        "HC41": "H1B",
        "N1": "N4",
        "C5": "C0Y",
        "HC51": "H1C",
        "C6": "C10",
        "HC61": "H1A",
    }


def _styrene_role_map(*, end: bool) -> dict[str, str]:
    mapping = {
        "C1": "C1",
        "C8": "C2",
        "C2": "C00",
        "C3": "C03",
        "HC31": "H0D",
        "C4": "C05",
        "HC41": "H0F",
        "C5": "C07",
        "HC51": "H0H",
        "C6": "C06",
        "HC61": "H0G",
        "C7": "C04",
        "HC71": "H0E",
    }
    if end:
        mapping.update(
            {
                "HC11": "H09",
                "HC81": "H0A",
                "HC82": "H0B",
                "HC83": "H0C",
            }
        )
    else:
        mapping.update(
            {
                "HC11": "H0A",
                "HC81": "H0B",
                "HC82": "H0C",
            }
        )
    return mapping


def _system181_xlink_opls_rule_atom_types() -> dict[str, str]:
    mapping = {
        # Terminal N+-CH2 groups use the validated 20260702 N-alkyl CT type.
        "C1": "2C5_830",
        "HC11": "2C5_848",
        "HC12": "2C5_849",
        "C16": "2C5_830",
        "HC161": "2C5_848",
        "HC162": "2C5_849",
        # The two C(H)(OH)(OR) linker centers are typed with the OPLS-AA
        # all-atom mono-alcohol CH/O/H classes.  This keeps the bonded class
        # as CT around the N-alkyl terminus, which is covered by the GROMACS
        # OPLS-AA defaults; the alternative hemiacetal CO class lacks several
        # NC-CT-CO terminal parameters in the current force-field files.
        "C2": "opls_158",
        "HC21": "opls_156",
        "O1": "opls_154",
        "HO11": "opls_155",
        "C15": "opls_158",
        "HC151": "opls_156",
        "O9": "opls_154",
        "HO91": "opls_155",
    }
    for suffix in [f"O{index}" for index in range(2, 9)]:
        mapping[suffix] = "opls_180"
    for index in range(3, 15):
        mapping[f"C{index}"] = "opls_182"
        mapping[f"HC{index}1"] = "opls_185"
        mapping[f"HC{index}2"] = "opls_185"
    return mapping


def _assign_system181_xlink_opls_rule(
    rows: list[dict[str, Any]],
) -> tuple[int, list[dict[str, Any]]]:
    type_by_suffix = _system181_xlink_opls_rule_atom_types()
    expected_element = {
        "C": "C",
        "O": "O",
        "H": "H",
    }
    problems: list[dict[str, Any]] = []
    assigned = 0
    for row in rows:
        if row.get("atom_type"):
            continue
        suffix = _source_suffix(str(row["source_atom"]))
        atom_type = type_by_suffix.get(suffix)
        if not atom_type:
            problems.append(
                {
                    "source_atom": row["source_atom"],
                    "rtp_atom_name": row["rtp_atom_name"],
                    "reason": "missing_system181_xlink_rule",
                    "severity": "error",
                }
            )
            continue
        prefix = suffix[:1]
        if expected_element.get(prefix) and row["element"] != expected_element[prefix]:
            problems.append(
                {
                    "source_atom": row["source_atom"],
                    "rtp_atom_name": row["rtp_atom_name"],
                    "element": row["element"],
                    "atom_type": atom_type,
                    "reason": "system181_xlink_rule_element_mismatch",
                    "severity": "error",
                }
            )
            continue
        row["atom_type"] = atom_type
        row["typing_status"] = "gromacs_opls_rule_assigned"
        row["atom_type_source"] = "gromacs_opls_rule:system181_xlink"
        row["reference_rtp_atom_name"] = ""
        row["reference_rtp_charge"] = ""
        assigned += 1
    return assigned, problems


def _role_map_for_state(state: str) -> dict[str, str] | None:
    if state == "CU0_START":
        return _cu0_role_map(start=True)
    if state == "CU0_NORMAL":
        return _cu0_role_map(start=False)
    if state in {f"CU{index}_NORMAL" for index in range(1, 9)}:
        return _vinylpyridine_normal_role_map()
    if state in {f"CU{index}_BRANCH" for index in range(1, 9)}:
        return _vinylpyridine_branch_role_map()
    if state == "CU9_NORMAL":
        return _styrene_role_map(end=False)
    if state == "CU9_END":
        return _styrene_role_map(end=True)
    return None


def _reference_profile_for_state(
    state: str,
    *,
    normalized: dict[str, Any],
) -> tuple[str, dict[str, str] | None, str]:
    """Choose validated reference RTP by CU chemistry, not fixed CU index."""
    cu_match = re.match(r"CU(\d+)_", state)
    if not cu_match:
        raise ValueError(f"Cannot derive CU index from state {state!r}")
    cu_index = int(cu_match.group(1))
    ordered = normalized.get("ordered_CU", [])
    if cu_index >= len(ordered):
        raise ValueError(f"State {state!r} refers to missing CU index {cu_index}")
    smiles = str(ordered[cu_index].get("normalized", ""))
    charged = "[*:1]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*:2]"
    vinylpyridine = "[*:1]C(c1ccncc1)C[*:2]"
    styrene = "[*:1]C(c1ccccc1)C[*:2]"

    if state.endswith("_START"):
        if smiles == charged:
            return "1S5.rtp", _cu0_role_map(start=True), "charged_pyridinium_sulfonate_start"
        if smiles == vinylpyridine:
            return "2R.rtp", _vinylpyridine_normal_role_map(), "vinylpyridine_start_as_normal_reference"
        if smiles == styrene:
            return "3R.rtp", _styrene_role_map(end=False), "styrene_start_as_normal_reference"
    if state.endswith("_END"):
        if smiles == styrene:
            return "3E.rtp", _styrene_role_map(end=True), "styrene_end"
        if smiles == charged:
            return "1R5.rtp", _cu0_role_map(start=False), "charged_pyridinium_sulfonate_end_as_normal_reference"
        if smiles == vinylpyridine:
            return "2R.rtp", _vinylpyridine_normal_role_map(), "vinylpyridine_end_as_normal_reference"
    if state.endswith("_NORMAL"):
        if smiles == charged:
            return "1R5.rtp", _cu0_role_map(start=False), "charged_pyridinium_sulfonate_normal"
        if smiles == vinylpyridine:
            return "2R.rtp", _vinylpyridine_normal_role_map(), "vinylpyridine_normal"
        if smiles == styrene:
            return "3R.rtp", _styrene_role_map(end=False), "styrene_normal"
    if state.endswith("_BRANCH"):
        return "2C5.rtp", _vinylpyridine_branch_role_map(), "vinylpyridine_quaternized_branch"

    legacy = _role_map_for_state(state)
    if legacy is not None:
        if state.endswith("_START"):
            return "1S5.rtp", legacy, "legacy_state_name_start"
        if state.endswith("_END"):
            return "3E.rtp", legacy, "legacy_state_name_end"
        return "2R.rtp", legacy, "legacy_state_name_normal"
    raise ValueError(
        f"No reference RTP profile for {state} with CU{cu_index} normalized SMILES {smiles!r}"
    )


def _apply_reference_rtp_fallback(
    projected_rows: list[dict[str, Any]],
    *,
    package_dir: Path,
    reference_rtp_dir: Path,
) -> dict[str, Any]:
    reference_rtp_dir = reference_rtp_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    mapping = {
        state: _reference_profile_for_state(state, normalized=normalized)
        for state in sorted(
            {
                str(row["target_state"])
                for row in projected_rows
                if str(row["target_state"]) != "XLINK"
                and not str(row["target_state"]).endswith("_BRANCH")
            }
        )
    }
    rtp_cache = {
        filename: _read_rtp_atom_rows(reference_rtp_dir / filename)
        for filename in sorted({profile[0] for profile in mapping.values()} | {"2C5.rtp"})
    }
    applied_groups: list[dict[str, Any]] = []
    problems: list[dict[str, Any]] = []

    by_state: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in projected_rows:
        by_state[str(row["target_state"])].append(row)
        row.setdefault("atom_type_source", "foyer" if row.get("atom_type") else "")

    for state, (filename, role_map, reference_reason) in mapping.items():
        rows = by_state.get(state, [])
        reference = rtp_cache[filename]
        if not rows:
            continue
        if len(rows) != len(reference):
            problems.append(
                {
                    "target_state": state,
                    "reference": filename,
                    "projected_count": len(rows),
                    "reference_count": len(reference),
                }
            )
            continue
        if role_map is not None:
            assigned, element_problems = _assign_reference_rows_by_role(
                rows,
                reference,
                role_map,
                source=f"reference_rtp:{filename}:role_map",
                status="reference_rtp_role_assigned",
            )
            mapping_policy = "source_atom_chemical_role_map"
        else:
            assigned, element_problems = _assign_reference_rows_by_element(
                rows,
                reference,
                source=f"reference_rtp:{filename}",
                status="reference_rtp_assigned",
            )
            mapping_policy = "element_order_based_after_model_provenance_filter"
        problems.extend(
            {
                "target_state": state,
                "reference": filename,
                **problem,
            }
            for problem in element_problems
            if problem.get("reason") != "reference_atoms_unused"
        )
        applied_groups.append(
            {
                "target_state": state,
                "reference": filename,
                "atom_count": assigned,
                "mapping_policy": mapping_policy,
                "reference_reason": reference_reason,
            }
        )

    branch_rows_by_state: dict[str, list[dict[str, Any]]] = defaultdict(list)
    xlink_rows_by_model: dict[str, list[dict[str, Any]]] = defaultdict(list)
    by_branch_model: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in projected_rows:
        if row["state_family"] == "crosslinked":
            if str(row["target_state"]).endswith("_BRANCH"):
                branch_rows_by_state[str(row["target_state"])].append(row)
                continue
            if str(row["target_state"]) == "XLINK":
                xlink_rows_by_model[str(row["source_model"])].append(row)
                continue
            by_branch_model[str(row["source_model"])].append(row)
    branch_reference = rtp_cache["2C5.rtp"]
    for state, rows in sorted(branch_rows_by_state.items()):
        role_map = _role_map_for_state(state)
        assigned, role_problems = _assign_reference_rows_by_role(
            rows,
            branch_reference,
            role_map or {},
            source="reference_rtp:2C5.rtp:branch_role_map",
            status="reference_rtp_role_assigned",
        )
        problems.extend(
            {
                "target_state": state,
                "reference": "2C5.rtp",
                **problem,
            }
            for problem in role_problems
        )
        applied_groups.append(
            {
                "target_state": state,
                "reference": "2C5.rtp",
                "atom_count": assigned,
                "mapping_policy": "source_atom_branch_chemical_role_map",
            }
        )
    for source_model, rows in sorted(xlink_rows_by_model.items()):
        assigned, xlink_problems = _assign_system181_xlink_opls_rule(rows)
        problems.extend(
            {
                "target_state": "XLINK",
                "source_model": source_model,
                **problem,
            }
            for problem in xlink_problems
        )
        applied_groups.append(
            {
                "target_state": "XLINK",
                "source_model": source_model,
                "atom_count": assigned,
                "mapping_policy": (
                    "system181_xlink_gromacs_opls_rule; terminal N-alkyl CT from "
                    "20260702 2C5, internal alcohol/ether/hemiacetal sites from "
                    "GROMACS OPLS-AA atom types"
                ),
            }
        )
    for source_model, rows in sorted(by_branch_model.items()):
        if len(rows) != len(branch_reference):
            if len(rows) < len(branch_reference):
                assigned, element_problems = _assign_reference_rows_by_element(
                    rows,
                    branch_reference,
                    source="reference_rtp:2C5.rtp:element_subset",
                    status="reference_rtp_assigned_provisional",
                )
                applied_groups.append(
                    {
                        "target_state": "crosslinked_branch_plus_xlink",
                        "source_model": source_model,
                        "reference": "2C5.rtp",
                        "atom_count": assigned,
                        "reference_count": len(branch_reference),
                        "mapping_policy": (
                            "provisional_element_subset; current CU-state projection "
                            "contains one branch CU plus XLINK, whereas the 20260702 "
                            "reference residue has a different retained-residue boundary"
                        ),
                    }
                )
                problems.append(
                    {
                        "target_state": "crosslinked_branch_plus_xlink",
                        "source_model": source_model,
                        "reference": "2C5.rtp",
                        "projected_count": len(rows),
                        "reference_count": len(branch_reference),
                        "severity": "production_caveat",
                        "handled_by": "provisional_element_subset",
                        "element_mapping_problems": element_problems,
                    }
                )
                continue
            problems.append(
                {
                    "target_state": "crosslinked_branch_plus_xlink",
                    "source_model": source_model,
                    "reference": "2C5.rtp",
                    "projected_count": len(rows),
                    "reference_count": len(branch_reference),
                }
            )
            continue
        for row, ref in zip(rows, branch_reference, strict=True):
            if not row.get("atom_type"):
                row["atom_type"] = ref["atom_type"]
                row["typing_status"] = "reference_rtp_assigned"
                row["atom_type_source"] = "reference_rtp:2C5.rtp"
                row["reference_rtp_atom_name"] = ref["atom_name"]
                row["reference_rtp_charge"] = ref["charge"]
        applied_groups.append(
            {
                "target_state": "crosslinked_branch_plus_xlink",
                "source_model": source_model,
                "reference": "2C5.rtp",
                "atom_count": len(rows),
                "mapping_policy": "order_based_branch_A_then_XLINK_projection",
            }
        )

    return {
        "created_at": utc_timestamp(),
        "reference_rtp_dir": str(reference_rtp_dir),
        "fallback_type": "system181_reference_rtp",
        "applied_groups": applied_groups,
        "problems": problems,
        "accepted": bool(applied_groups)
        and not any(problem.get("severity") != "production_caveat" for problem in problems),
        "production_ready": not problems,
        "caveat": (
            "This fallback uses the validated local 20260702 residue atom types "
            "after Foyer failed on the charged pyridinium/sulfonate context. "
            "It is explicit and auditable, not a silent replacement for Foyer."
        ),
    }


def write_cu_state_typing_contexts(
    package_dir: Path,
    *,
    run_foyer: bool = False,
    foyer_python: str = sys.executable,
    foyer_xml: str | None = None,
    reference_rtp_dir: Path | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    typing_dir = package_dir / "cru_neighborhood_typing"
    typing_dir.mkdir(parents=True, exist_ok=True)
    (
        name,
        components,
        branching,
        branch_indices,
        linker,
        branch_ports_by_index,
        product_charge,
    ) = load_copolymer_specs(package_dir)

    normalized = read_json(package_dir / "normalized_chemical_input.json")
    chain_sequence = architecture_cu_sequence(normalized)
    multiblock = (normalized.get("architecture") or {}).get("mode") == "ordered_multiblock"
    physical_caps = normalized.get("physical_caps") or {}
    starting_cap_input = (physical_caps.get("starting") or {}).get("input", "H")
    ending_cap_input = (physical_caps.get("ending") or {}).get("input", "H")
    starting_cap_component = normalize_physical_cap(
        str(starting_cap_input), component_id="starting_cap"
    )
    multi_edge_ending_fluoro = bool(
        (normalized.get("backbone_interface") or {}).get("multi_edge")
        and ending_cap_input == "F"
    )
    ending_cap_component = (
        None
        if multi_edge_ending_fluoro
        else normalize_physical_cap(str(ending_cap_input), component_id="ending_cap")
    )

    crosslinked_five_cru_context = (
        normalized.get("polymer_mode") == "crosslinked_polymer" and not multiblock
    )
    ordinary_cru_copies = 5 if crosslinked_five_cru_context else 3
    instances, connections, _projections = _ordinary_instances(
        name,
        components,
        cru_copies=ordinary_cru_copies,
        chain_cu_sequence=chain_sequence if multiblock else None,
        starting_cap_component=starting_cap_component,
        ending_cap_component=ending_cap_component,
        multi_edge_ending_cap="F" if multi_edge_ending_fluoro else "H",
    )
    ordinary_mol = _assemble_model_topology_only(
        instances,
        connections,
        model_name="ordinary_cru_neighborhood_typing_model",
    )
    ordinary_audit = write_model(
        ordinary_mol,
        typing_dir,
        prefix="ordinary_cru_neighborhood_typing_model",
    )

    branch_contexts: list[dict[str, Any]] = []
    branch_model_by_key: dict[str, dict[str, Any]] = {}
    for branch_index in branch_indices:
        if branching is None or linker is None:
            raise ValueError("Crosslinked typing context lacks branch chemistry.")
        key = _branch_neighborhood_key(
            components=components,
            branching=branching,
            branch_index=branch_index,
            linker=linker,
            product_charge=product_charge,
        )
        context = {
            "branch_index": branch_index,
            "equivalence_key": key,
            "left_neighbor_cu": branch_index - 1 if branch_index > 0 else None,
            "right_neighbor_cu": branch_index + 1 if branch_index + 1 < len(components) else None,
            "representative": key not in branch_model_by_key,
        }
        branch_contexts.append(context)
        if key in branch_model_by_key:
            continue
        cross_instances, cross_connections, _cross_projections = _crosslinked_instances(
            name,
            components,
            branching,
            branch_index,
            linker,
            branch_ports_by_index[branch_index],
        )
        branch_mol = _assemble_model_topology_only(
            cross_instances,
            cross_connections,
            model_name=f"branch_context_{key}_typing_model",
        )
        branch_audit = write_model(
            branch_mol,
            typing_dir,
            prefix=f"branch_context_{key}_typing_model",
        )
        branch_audit["branch_index"] = branch_index
        branch_audit["equivalence_key"] = key
        write_json(
            typing_dir / f"branch_context_{key}_typing_model_audit.json",
            branch_audit,
        )
        branch_model_by_key[key] = branch_audit

    foyer_audits: dict[str, Any] = {}
    effective_foyer_xml: str | None = foyer_xml
    if run_foyer:
        base_xml = (
            Path(foyer_xml).resolve()
            if foyer_xml
            else find_foyer_forcefield_xml(typing_dir, python_executable=foyer_python)
        )
        if base_xml is not None and base_xml.exists():
            effective_xml_path, _overlay_audit = prepare_copolymer_foyer_xml(
                base_xml,
                typing_dir,
            )
            effective_foyer_xml = str(effective_xml_path)
        foyer_audits["ordinary"] = attempt_foyer_atom_typing_for_mol2(
            Path(ordinary_audit["mol2"]),
            typing_dir,
            audit_name="ordinary_cru_neighborhood_foyer_typing_audit",
            atom_types_csv="ordinary_cru_neighborhood_all_atom_types.csv",
            python_executable=foyer_python,
            forcefield_xml=effective_foyer_xml,
        )
        for key, branch_audit in branch_model_by_key.items():
            foyer_audits[key] = attempt_foyer_atom_typing_for_mol2(
                Path(branch_audit["mol2"]),
                typing_dir,
                audit_name=f"branch_context_{key}_foyer_typing_audit",
                atom_types_csv=f"branch_context_{key}_all_atom_types.csv",
                python_executable=foyer_python,
                forcefield_xml=effective_foyer_xml,
            )

    projected_rows: list[dict[str, Any]] = []
    _project_ordinary(
        Path(ordinary_audit["provenance_csv"]),
        foyer_audits.get("ordinary"),
        projected_rows,
        last_cu_index=len(components) - 1,
        normal_residue_index=3 if crosslinked_five_cru_context else None,
    )
    for key, branch_audit in branch_model_by_key.items():
        _project_branch(
            Path(branch_audit["provenance_csv"]),
            foyer_audits.get(key),
            branch_index=int(branch_audit["branch_index"]),
            branch_key=key,
            output_rows=projected_rows,
        )

    reference_fallback_audit: dict[str, Any] | None = None
    if reference_rtp_dir is not None:
        reference_fallback_audit = _apply_reference_rtp_fallback(
            projected_rows,
            package_dir=package_dir,
            reference_rtp_dir=reference_rtp_dir,
        )
        write_json(
            package_dir / "cu_state_reference_rtp_fallback_audit.json",
            reference_fallback_audit,
        )

    clp_layer_audit = apply_state_specific_type_remap(projected_rows, package_dir)
    projection_conflicts: list[dict[str, Any]] = []
    if multiblock:
        projected_rows, projection_conflicts = _collapse_projection_consensus(
            projected_rows
        )
        write_json(
            package_dir / "multiblock_atom_type_consensus_audit.json",
            {
                "created_at": utc_timestamp(),
                "phase": "multiblock_atom_type_consensus",
                "expanded_cu_count": len(chain_sequence),
                "projected_unique_atom_count": len(projected_rows),
                "conflicts": projection_conflicts,
                "accepted": not projection_conflicts,
            },
        )
    projection_csv = package_dir / "cu_state_projected_atom_types.csv"
    write_csv_rows(projection_csv, projected_rows)
    analog_audit = _write_chemical_analog_assignment_audit(
        package_dir, projected_rows
    )
    missing_count = sum(not row["atom_type"] for row in projected_rows)
    projection_audit = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_atom_type_projection",
        "run_foyer": run_foyer,
        "reference_rtp_fallback": str(package_dir / "cu_state_reference_rtp_fallback_audit.json")
        if reference_fallback_audit
        else None,
        "reference_rtp_fallback_accepted": reference_fallback_audit.get("accepted")
        if reference_fallback_audit
        else None,
        "projected_atom_count": len(projected_rows),
        "missing_atom_type_count": missing_count,
        "chemical_analog_assignment_count": analog_audit["assignment_count"],
        "chemical_analog_assignment_audit": str(
            package_dir / "cu_state_chemical_analog_assignment_audit.json"
        ),
        "clp_ionic_parameter_layer_applied": bool(
            clp_layer_audit["assignment_count"]
        ),
        "clp_ionic_parameter_layer_assignment_count": clp_layer_audit[
            "assignment_count"
        ],
        "clp_ionic_parameter_layer_typing_audit": str(
            package_dir / "clp_ionic_parameter_layer_typing_audit.json"
        ),
        "multiblock_consensus_audit": (
            str(package_dir / "multiblock_atom_type_consensus_audit.json")
            if multiblock
            else None
        ),
        "multiblock_consensus_conflict_count": len(projection_conflicts),
        "ordinary_parameterization_cru_copies": ordinary_cru_copies,
        "normal_projection_residue_index": (
            3 if crosslinked_five_cru_context else None
        ),
        "production_ready": analog_audit["production_ready"],
        "target_states": sorted({row["target_state"] for row in projected_rows}),
        "projection_csv": str(projection_csv),
        "success": bool(projected_rows) and missing_count == 0 and not projection_conflicts,
    }
    write_json(package_dir / "cu_state_projected_atom_types_audit.json", projection_audit)

    equivalence_audit = {
        "created_at": utc_timestamp(),
        "phase": "branch_neighborhood_equivalence",
        "policy": (
            "Distinctness includes branch index, left/right neighbor CU identity, "
            "branch residue, crosslinker, and retained product charge."
        ),
        "branch_contexts": branch_contexts,
        "unique_context_count": len(branch_model_by_key),
        "accepted": not branch_indices or len(branch_model_by_key) > 0,
    }
    write_json(typing_dir / "branch_neighborhood_equivalence_audit.json", equivalence_audit)

    plan = {
        "created_at": utc_timestamp(),
        "phase": "cru_neighborhood_atom_typing_contexts",
        "ordinary_model": ordinary_audit,
        "ordinary_parameterization_cru_copies": ordinary_cru_copies,
        "normal_projection_residue_index": (
            3 if crosslinked_five_cru_context else None
        ),
        "branch_models": list(branch_model_by_key.values()),
        "branch_neighborhood_equivalence_audit": str(
            typing_dir / "branch_neighborhood_equivalence_audit.json"
        ),
        "foyer_run": run_foyer,
        "reference_rtp_fallback": reference_fallback_audit,
        "foyer_audits": {
            key: {
                "success": audit.get("success"),
                "audit": str(typing_dir / (
                    "ordinary_cru_neighborhood_foyer_typing_audit.json"
                    if key == "ordinary"
                    else f"branch_context_{key}_foyer_typing_audit.json"
                )),
            }
            for key, audit in foyer_audits.items()
        },
        "projection_audit": str(package_dir / "cu_state_projected_atom_types_audit.json"),
        "accepted": (
            ordinary_audit["accepted"]
            and (not branch_indices or bool(branch_model_by_key))
            and (not run_foyer or projection_audit["success"])
        ),
    }
    write_json(typing_dir / "cru_neighborhood_typing_plan.json", plan)
    return plan
