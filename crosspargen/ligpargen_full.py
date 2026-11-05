from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any, Callable

from rdkit import Chem

from .audit import read_json, utc_timestamp, write_csv_rows, write_json
from .academic_opls_parameterization import (
    SUPPORTED_ACADEMIC_OPLS_BACKENDS,
    backend_forcefield_name,
    backend_parameter_source,
    backend_root_name,
    backend_type_prefix,
    parameterize_opls_fragment,
)
from .copolymer_input import _ordinary_instances, write_model
from .cu_state_typing import _assemble_model_topology_only, load_copolymer_specs
from .cu_state_forcefield import state_to_gromacs_residue
from .ligpargen_junction_audit import map_ligpargen_to_molecule, parse_ligpargen_itp
from .ligpargen_provisional import (
    DEFAULTS_REQUIRED,
    _resolve_bossdir,
    _resolve_executable,
    build_local_model,
)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _model_paths(package_dir: Path) -> tuple[str, Path, Path]:
    model = "ordinary_cru_neighborhood_typing_model"
    root = package_dir / "cru_neighborhood_typing"
    return (
        model,
        root / f"{model}_graph.json",
        root / f"{model}_atom_provenance.csv",
    )


def _state_from_provenance(row: dict[str, str], cu_index: int) -> str:
    residue_state = str(row["residue_state"])
    if residue_state.endswith("_CRU_START"):
        return f"CU{cu_index}_START"
    if residue_state.endswith("_CRU_END"):
        return f"CU{cu_index}_END"
    if residue_state.endswith("_CRU_NORMAL"):
        return f"CU{cu_index}_NORMAL"
    raise ValueError(f"Unknown ordinary residue state: {residue_state}")


def _write_five_cru_parameterization_model(
    package_dir: Path,
) -> tuple[str, Path, Path, dict[str, Any]]:
    """Build START-NORMAL-CENTER-NORMAL-END for LigParGen parameters."""

    normalized = read_json(package_dir / "normalized_chemical_input.json")
    name, components, branching, branch_indices, linker, _ports, _charge = (
        load_copolymer_specs(package_dir)
    )
    if branching is not None or branch_indices or linker is not None:
        raise ValueError("ligpargen-full five-CRU v1 supports ordinary polymers only")
    instances, connections, _projections = _ordinary_instances(
        name,
        components,
        cru_copies=5,
        multi_edge_ending_cap=str(
            (normalized.get("physical_caps") or {}).get("ending", {}).get("input", "H")
        ),
    )
    model_name = "ordinary_cru_five_residue_ligpargen_model"
    molecule = _assemble_model_topology_only(
        instances, connections, model_name=model_name
    )
    out_dir = package_dir / "ligpargen_full/parameterization_neighborhood"
    audit = write_model(molecule, out_dir, prefix=model_name)
    audit["state_contract"] = _audit_five_cru_state_contract(
        package_dir, Path(audit["graph_json"]), out_dir
    )
    write_json(out_dir / f"{model_name}_audit.json", audit)
    return (
        model_name,
        Path(audit["graph_json"]),
        Path(audit["provenance_csv"]),
        audit,
    )


def _audit_five_cru_state_contract(
    package_dir: Path, parameter_graph_path: Path, out_dir: Path
) -> dict[str, Any]:
    """Require BOSS's terminal and normal states to match typing exactly."""

    _typing_model, typing_graph_path, _provenance = _model_paths(package_dir)
    typing_graph = read_json(typing_graph_path)
    parameter_graph = read_json(parameter_graph_path)

    def signature(graph: dict[str, Any], residue_index: int) -> dict[str, Any]:
        nodes = {
            str(row["mol2_name"]): row
            for row in graph["nodes"]
            if int(row["residue_index"]) == residue_index
        }
        atoms = Counter(
            (str(row["local_atom_name"]), str(row["element"]))
            for row in nodes.values()
        )
        bonds = Counter()
        for edge in graph["edges"]:
            left = nodes.get(str(edge["a"]))
            right = nodes.get(str(edge["b"]))
            if left is None or right is None:
                continue
            names = tuple(
                sorted((str(left["local_atom_name"]), str(right["local_atom_name"])))
            )
            raw_order = str(edge["order"])
            order = "ar" if raw_order == "ar" else f"{float(raw_order):g}"
            bonds[(names, order)] += 1
        return {
            "atom_inventory": sorted(
                (name, element, count) for (name, element), count in atoms.items()
            ),
            "internal_bonds": sorted(
                (left, right, order, count)
                for ((left, right), order), count in bonds.items()
            ),
        }

    rows = []
    for state, typing_index, parameter_index in (
        ("START", 1, 1),
        ("NORMAL", 2, 3),
        ("END", 3, 5),
    ):
        expected = signature(typing_graph, typing_index)
        actual = signature(parameter_graph, parameter_index)
        rows.append(
            {
                "state": state,
                "accepted": expected == actual,
                "typing": expected,
                "parameterization": actual,
            }
        )
    result = {
        "created_at": utc_timestamp(),
        "schema": "crosspargen.five_cru_state_contract/v1",
        "typing_graph": str(typing_graph_path),
        "parameterization_graph": str(parameter_graph_path),
        "states": rows,
        "accepted": all(row["accepted"] for row in rows),
    }
    write_json(out_dir / "five_cru_state_contract_audit.json", result)
    if not result["accepted"]:
        failed = ", ".join(row["state"] for row in rows if not row["accepted"])
        raise RuntimeError(
            "five_cru_parameterization_state_mismatch: "
            f"typing and BOSS source differ for {failed}"
        )
    return result


def _format_values(values: tuple[float, ...]) -> str:
    return " ".join(f"{value:.10g}" for value in values)


def _quantize_residue_charges_for_gromacs(
    rows: list[dict[str, Any]],
    target_charge: float,
    *,
    decimals: int = 6,
) -> dict[str, Any]:
    """Close one residue charge after GROMACS topology serialization.

    pdb2gmx writes atom charges at approximately six decimal places. Equal
    input charges are adjusted as one group so serialization cannot break an
    equivalence constraint or accumulate a fractional charge in a long chain.
    """

    scale = 10**decimals
    target_units = int(round(target_charge * scale))
    original = {str(row["rtp_atom_name"]): float(row["charge"]) for row in rows}
    if len(original) != len(rows):
        raise ValueError("Duplicate RTP atom names in residue charge closure")
    units = {name: int(round(charge * scale)) for name, charge in original.items()}

    equal_charge_groups: dict[float, list[str]] = defaultdict(list)
    for name, charge in original.items():
        equal_charge_groups[round(charge, 12)].append(name)
    groups = sorted(
        (sorted(group) for group in equal_charge_groups.values()),
        key=lambda group: (len(group), group),
    )

    residual_units = target_units - sum(units.values())
    correction = None
    exact_equal_groups_preserved = True
    maximum_equivalence_split_units = 0
    if residual_units:
        chosen = next(
            (group for group in groups if residual_units % len(group) == 0),
            None,
        )
        adjustments: dict[int, int] = {}
        if chosen is not None:
            group_index = groups.index(chosen)
            adjustments[group_index] = residual_units // len(chosen)
        else:
            # A residual may be impossible to assign to one equivalence group
            # but exactly representable by several groups (for example,
            # 5 microcharge units via groups of sizes two and three).
            max_size = max(len(group) for group in groups)
            bound = abs(residual_units) + 2 * max_size
            queue: deque[int] = deque([0])
            paths: dict[int, tuple[int, int, int] | None] = {0: None}
            while queue and residual_units not in paths:
                value = queue.popleft()
                for group_index, group in enumerate(groups):
                    for direction in (-1, 1):
                        candidate = value + direction * len(group)
                        if abs(candidate) > bound or candidate in paths:
                            continue
                        paths[candidate] = (value, group_index, direction)
                        queue.append(candidate)
            if residual_units not in paths:
                exact_equal_groups_preserved = False
            else:
                value = residual_units
                while value:
                    step = paths[value]
                    if step is None:
                        raise AssertionError("Invalid charge-closure path")
                    previous, group_index, direction = step
                    adjustments[group_index] = (
                        adjustments.get(group_index, 0) + direction
                    )
                    value = previous

        correction_groups = []
        for group_index, per_atom_units in sorted(adjustments.items()):
            group = groups[group_index]
            for name in group:
                units[name] += per_atom_units
            correction_groups.append(
                {
                    "rtp_atom_names": group,
                    "per_atom_correction_e": per_atom_units / scale,
                    "total_correction_e": per_atom_units * len(group) / scale,
                }
            )
        correction = {
            "groups": correction_groups,
            "total_correction_e": residual_units / scale,
        }
        if not exact_equal_groups_preserved:
            # Fixed-width GROMACS charges can make exact group equality and an
            # integer residue charge arithmetically incompatible.  Preserve
            # the unquantized equality and split only the final microcharge
            # unit(s), with the smallest possible within-group difference.
            direction = 1 if residual_units > 0 else -1
            ordered_names = [name for group in groups for name in group]
            quotient, remainder = divmod(abs(residual_units), len(ordered_names))
            if quotient:
                for name in ordered_names:
                    units[name] += direction * quotient
            for name in ordered_names[:remainder]:
                units[name] += direction
            maximum_equivalence_split_units = 1 if remainder else 0
            correction["serialization_equivalence_split"] = {
                "reason": (
                    "integer_charge_not_representable_by_exact_equal_groups_"
                    "at_fixed_decimal_precision"
                ),
                "adjusted_atom_names": ordered_names[:remainder],
                "common_per_atom_correction_e": direction * quotient / scale,
                "additional_single_unit_correction_e": direction / scale,
                "maximum_within_group_split_e": (
                    maximum_equivalence_split_units / scale
                ),
            }

    final_units = sum(units.values())
    if final_units != target_units:
        raise AssertionError(
            f"Serialized residue charge closure failed: {final_units} != {target_units}"
        )
    by_name = {str(row["rtp_atom_name"]): row for row in rows}
    for name, value in units.items():
        by_name[name]["charge"] = value / scale
    return {
        "decimals": decimals,
        "pre_quantization_charge": sum(original.values()),
        "pre_correction_quantized_charge": (
            target_units - residual_units
        )
        / scale,
        "target_charge": target_units / scale,
        "correction": correction,
        "final_quantized_charge": final_units / scale,
        "equal_charge_groups_preserved": exact_equal_groups_preserved,
        "unquantized_equal_charge_groups_preserved": True,
        "maximum_serialized_equivalence_split_e": (
            maximum_equivalence_split_units / scale
        ),
    }


def _crosslinked_resp_component_targets(
    package_dir: Path,
    *,
    model_ids: set[str],
    product_charge: float,
) -> dict[str, Any] | None:
    """Recover branch/linker targets from the unrounded constrained RESP fit.

    The human-readable CU/state charge table is rounded to three decimals per
    atom.  Summing those rows can therefore move a large crosslinked product
    away from its exact formal charge.  The constrained-charge JSON retains
    the values that actually satisfied the RESP model constraint and is the
    authoritative source for final six-decimal RTP serialization.
    """

    constrained_path = package_dir / "cu_state_constrained_resp_charges.json"
    constraints_path = package_dir / "resp_charge_constraints.json"
    if not constrained_path.is_file() or not constraints_path.is_file():
        return None
    if len(model_ids) != 1:
        raise ValueError(
            "Crosslinked RESP projection must originate from one model; "
            f"found {sorted(model_ids)}"
        )
    model_id = next(iter(model_ids))
    constrained_all = read_json(constrained_path)
    constrained = constrained_all.get(model_id)
    if not isinstance(constrained, dict):
        raise ValueError(
            f"No unrounded constrained RESP charges found for {model_id}"
        )
    constraints_doc = read_json(constraints_path)
    constraint_rows = constraints_doc.get("constraints", constraints_doc)
    if not isinstance(constraint_rows, list):
        raise ValueError("RESP charge constraints must be a list")
    matches = [
        row for row in constraint_rows if str(row.get("model_id")) == model_id
    ]
    if len(matches) != 1:
        raise ValueError(
            f"Expected one RESP charge constraint for {model_id}; found {len(matches)}"
        )
    constraint = matches[0]
    retained_atom_ids = [str(atom_id) for atom_id in constraint["retained_atom_ids"]]
    missing = sorted(set(retained_atom_ids) - set(constrained))
    if missing:
        raise ValueError(
            "Unrounded constrained RESP output is missing retained atoms: "
            f"{missing[:10]}"
        )
    component_ids = {
        "branch_a": [atom_id for atom_id in retained_atom_ids if atom_id.startswith("A_BRANCH_")],
        "branch_b": [atom_id for atom_id in retained_atom_ids if atom_id.startswith("B_BRANCH_")],
        "xlink": [atom_id for atom_id in retained_atom_ids if atom_id.startswith("XL_")],
    }
    classified = {atom_id for ids in component_ids.values() for atom_id in ids}
    unclassified = sorted(set(retained_atom_ids) - classified)
    if unclassified or any(not ids for ids in component_ids.values()):
        raise ValueError(
            "Crosslinked RESP retained atoms do not match the CrossParGen "
            "A_BRANCH/B_BRANCH/XL component schema: "
            f"unclassified={unclassified[:10]} counts="
            f"{ {name: len(ids) for name, ids in component_ids.items()} }"
        )
    raw_component_charges = {
        name: sum(float(constrained[atom_id]) for atom_id in ids)
        for name, ids in component_ids.items()
    }
    constrained_total = sum(raw_component_charges.values())
    constraint_target = float(constraint["target_charge"])
    if abs(constraint_target - product_charge) > 1.0e-8:
        raise ValueError(
            "Crosslinked RESP constraint target disagrees with the chemical "
            f"input: {constraint_target} != {product_charge}"
        )
    if abs(constrained_total - product_charge) > 1.0e-8:
        raise ValueError(
            "Unrounded constrained crosslinked RESP charges do not close: "
            f"{constrained_total} != {product_charge}"
        )
    common_branch_target = (
        raw_component_charges["branch_a"] + raw_component_charges["branch_b"]
    ) / 2.0
    xlink_target = raw_component_charges["xlink"]
    return {
        "component_target_source": "constrained_unrounded_crosslinked_resp",
        "model_id": model_id,
        "constraint_target_charge": constraint_target,
        "raw_component_charges": raw_component_charges,
        "raw_constrained_product_charge": constrained_total,
        "common_branch_target_charge": common_branch_target,
        "xlink_target_charge": xlink_target,
    }


_EXPECTED_LIGPARGEN_FUNCTIONS = {
    "bond": 1,
    "angle": 1,
    "proper": 3,
    "improper": 4,
}


def _canonical_interaction_atom_refs(
    kind: str, atom_refs: tuple[str, ...]
) -> tuple[str, ...]:
    """Return a deterministic RTP ordering for one LigParGen interaction.

    LigParGen writes its OPLS periodic impropers with the graph-defined center
    in position two.  The order of the three outer atoms follows input atom
    ordering and can therefore change between otherwise equivalent overlap
    fragments.  Its generated improper is always function 4 with phase 180
    and multiplicity 2, for which permutation of those outer atoms represents
    the same planar restraint.  Keep the center fixed and sort only the outer
    references.  Proper terms retain the stricter forward/reverse rule.
    """

    if kind in {"bond", "angle", "proper"}:
        return min(atom_refs, tuple(reversed(atom_refs)))
    if kind == "improper":
        if len(atom_refs) != 4:
            raise ValueError(
                f"LigParGen improper must contain four atom references: {atom_refs}"
            )
        outer = sorted((atom_refs[0], atom_refs[2], atom_refs[3]))
        return (outer[0], atom_refs[1], outer[1], outer[2])
    return atom_refs


def _interaction_owner_residue(
    kind: str,
    source_atoms: tuple[str, ...],
    atom_meta: dict[str, dict[str, Any]],
    adjacency: dict[str, set[str]],
) -> int:
    residue_indices = [int(atom_meta[name]["residue_index"]) for name in source_atoms]
    if kind == "bond":
        owner = min(residue_indices)
    elif kind == "angle":
        owner = residue_indices[1]
    elif kind == "proper":
        central = residue_indices[1:3]
        owner = central[0] if central[0] == central[1] else min(central)
    elif kind == "improper":
        centers = [
            name
            for name in source_atoms
            if all(other == name or other in adjacency[name] for other in source_atoms)
        ]
        if len(centers) != 1:
            raise ValueError(
                f"Cannot identify one graph-defined center for LigParGen improper "
                f"{source_atoms}: {centers}"
            )
        owner = int(atom_meta[centers[0]]["residue_index"])
    else:
        raise ValueError(f"Unsupported LigParGen interaction kind: {kind}")

    offsets = {index - owner for index in residue_indices}
    if not offsets <= {-1, 0, 1}:
        raise ValueError(
            f"LigParGen {kind} {source_atoms} cannot be represented by one RTP "
            f"entry; residue offsets are {sorted(offsets)}"
        )
    return owner


def _project_explicit_rtp_interactions(
    *,
    parsed: dict[str, Any],
    atom_records: list[dict[str, Any]],
    graph: dict[str, Any],
    lig_to_source: dict[int, str],
    representative_residue_by_state: dict[str, int] | None = None,
) -> tuple[dict[str, dict[str, list[dict[str, Any]]]], list[dict[str, Any]]]:
    """Project every LigParGen numerical interaction onto one RTP residue.

    The source oligomer is the parameter authority. No interaction is collapsed
    by a coarse bonded class; each occurrence keeps its function and numerical
    coefficients and is expressed with local, -previous, or +next atom names.
    """

    atom_meta = {row["source_atom"]: row for row in atom_records}
    state_by_residue: dict[int, str] = {}
    for row in atom_records:
        residue_index = int(row["residue_index"])
        state = str(row["state"])
        prior = state_by_residue.setdefault(residue_index, state)
        if prior != state:
            raise ValueError(
                f"Residue {residue_index} maps to multiple RTP states: {prior}, {state}"
            )

    adjacency: dict[str, set[str]] = {
        str(node["mol2_name"]): set() for node in graph["nodes"]
    }
    for edge in graph["edges"]:
        left, right = str(edge["a"]), str(edge["b"])
        adjacency[left].add(right)
        adjacency[right].add(left)

    projected: dict[str, dict[str, list[dict[str, Any]]]] = {
        state: {kind: [] for kind in _EXPECTED_LIGPARGEN_FUNCTIONS}
        for state in state_by_residue.values()
    }
    audit_rows: list[dict[str, Any]] = []
    source_sections = {
        "bond": "bond_terms",
        "angle": "angles",
        "proper": "propers",
        "improper": "impropers",
    }
    source_ordinal = 0
    consensus: dict[tuple[Any, ...], dict[str, Any]] = {}
    for kind, section_name in source_sections.items():
        expected_function = _EXPECTED_LIGPARGEN_FUNCTIONS[kind]
        for term in parsed[section_name]:
            source_ordinal += 1
            function = int(term["function"])
            if function != expected_function:
                raise ValueError(
                    f"LigParGen {kind} function {function} cannot be represented by "
                    f"the strict OPLS RTP bondedtypes function {expected_function}"
                )
            source_atoms = tuple(lig_to_source[index] for index in term["atoms"])
            owner_residue = _interaction_owner_residue(
                kind,
                source_atoms,
                atom_meta,
                adjacency,
            )
            owner_state = state_by_residue[owner_residue]
            atom_refs = []
            for source_atom in source_atoms:
                row = atom_meta[source_atom]
                offset = int(row["residue_index"]) - owner_residue
                prefix = "-" if offset == -1 else "+" if offset == 1 else ""
                atom_refs.append(prefix + str(row["rtp_atom_name"]))
            canonical_atom_refs = _canonical_interaction_atom_refs(
                kind, tuple(atom_refs)
            )
            record: dict[str, Any] = {
                "kind": kind,
                "source_ordinal": source_ordinal,
                "source_atoms": source_atoms,
                "source_ligpargen_indices": tuple(int(index) for index in term["atoms"]),
                "owner_residue_index": owner_residue,
                "owner_state": owner_state,
                # Preserve LigParGen's directional order for proper terms.
                # Only periodic improper outer-atom order is conventional and
                # normalized for deterministic RTP output.
                "atom_refs": (
                    canonical_atom_refs if kind == "improper" else tuple(atom_refs)
                ),
                "function": function,
                "parameters": tuple(float(value) for value in term["parameters"]),
                "parameter_source": "LigParGen/BOSS",
                "assignment": "explicit_rtp_numerical_override",
            }
            key = (owner_state, kind, canonical_atom_refs, function)
            if representative_residue_by_state is None:
                key = (*key, source_ordinal)
            prior = consensus.get(key)
            if prior is None:
                record["source_ordinals"] = [source_ordinal]
                record["source_occurrences"] = [" ".join(source_atoms)]
                consensus[key] = record
            else:
                if prior["parameters"] != record["parameters"]:
                    raise ValueError(
                        "LigParGen five-CRU contexts disagree for RTP interaction "
                        f"{owner_state}:{kind}:{' '.join(atom_refs)}; "
                        f"{prior['parameters']} != {record['parameters']}"
                    )
                prior["source_ordinals"].append(source_ordinal)
                prior["source_occurrences"].append(" ".join(source_atoms))

    for record in consensus.values():
        state = str(record["owner_state"])
        if representative_residue_by_state is not None:
            record["owner_residue_index"] = representative_residue_by_state[state]
        projected[state][str(record["kind"])].append(record)
        audit_rows.append(
            {
                "kind": record["kind"],
                "source_ordinal": record["source_ordinal"],
                "source_ordinals": " ".join(
                    str(value) for value in record["source_ordinals"]
                ),
                "consensus_occurrence_count": len(record["source_ordinals"]),
                "source_ligpargen_indices_zero_based": " ".join(
                    str(index) for index in record["source_ligpargen_indices"]
                ),
                "source_atoms": " | ".join(record["source_occurrences"]),
                "owner_residue_index": record["owner_residue_index"],
                "owner_state": state,
                "rtp_atom_refs": " ".join(record["atom_refs"]),
                "function": record["function"],
                "parameters": _format_values(record["parameters"]),
                "parameter_source": "LigParGen/BOSS",
                "assignment": "explicit_rtp_numerical_override",
            }
        )

    expected_count = sum(len(parsed[name]) for name in source_sections.values())
    if representative_residue_by_state is None and len(audit_rows) != expected_count:
        raise AssertionError(
            f"Projected {len(audit_rows)} of {expected_count} LigParGen interactions"
        )
    return projected, audit_rows


def _write_xyz(path: Path, molecule: Chem.Mol) -> None:
    conformer = molecule.GetConformer()
    lines = [str(molecule.GetNumAtoms()), "LigParGen-full complete neighborhood model"]
    for index, atom in enumerate(molecule.GetAtoms()):
        point = conformer.GetAtomPosition(index)
        lines.append(f"{atom.GetSymbol():2s} {point.x: .10f} {point.y: .10f} {point.z: .10f}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _write_minimal_forcefield(
    ff_dir: Path,
    *,
    parsed: dict[str, Any],
    atom_records: list[dict[str, Any]],
    projected_interactions: dict[str, dict[str, list[dict[str, Any]]]],
    state_rows: dict[str, list[dict[str, Any]]],
    force_field_backend: str = "ligpargen-full",
) -> dict[str, Any]:
    ff_dir.mkdir(parents=True, exist_ok=True)
    atomtype_by_name = {row["type"]: row for row in parsed["atomtypes"]}
    active_types = sorted({row["final_type"] for row in atom_records})
    source_by_final = {row["final_type"]: row["ligpargen_type"] for row in atom_records}

    nonbonded = ["[ atomtypes ]", "; name  bond_type  mass  charge ptype sigma epsilon"]
    atp = []
    for final_type in active_types:
        source = atomtype_by_name[source_by_final[final_type]]
        nonbonded.append(
            f"{final_type:<14s} {final_type:<14s} {source['mass']:10.5f} "
            f"{source['charge']:10.5f} {source['particle_type']:>2s} "
            f"{source['sigma_nm']:14.8e} {source['epsilon_kj_mol']:14.8e}"
        )
        atp.append(f"{final_type:<14s} {source['mass']:10.5f}")
    (ff_dir / "ffnonbonded.itp").write_text("\n".join(nonbonded) + "\n", encoding="ascii")
    (ff_dir / "atomtypes.atp").write_text("\n".join(atp) + "\n", encoding="ascii")

    (ff_dir / "ffbonded.itp").write_text(
        "; Intentionally contains no global bonded parameter lookup rows.\n"
        f"; Strict {force_field_backend} numerical bonded parameters are assigned to\n"
        "; concrete residue interactions in aminoacids.rtp.\n",
        encoding="ascii",
    )

    rtp = [
        "[ bondedtypes ]",
        "; bonds angles propers impropers all_dihedrals nrexcl HH14 RemoveDih",
        # Every selected-backend proper is written below with explicit numerical
        # coefficients.  Asking pdb2gmx to generate all propers as well would
        # add one lookup-only duplicate for each inter-residue central bond.
        "     1      1       3         4             0      3    1         0",
        "",
    ]
    residue_audit = []
    for state in sorted(state_rows):
        rows = sorted(state_rows[state], key=lambda row: int(row["atom_order"]))
        residue = state_to_gromacs_residue(state)
        rtp.extend([f"[ {residue} ]", "", " [ atoms ]"])
        for row in rows:
            rtp.append(
                f"    {row['rtp_atom_name']:<6s} {row['final_type']:<14s} "
                f"{row['charge']:>11.8f}    1"
            )
        section_labels = {
            "bond": "bonds",
            "angle": "angles",
            "proper": "dihedrals",
            "improper": "impropers",
        }
        state_interactions = projected_interactions[state]
        for kind in ("bond", "angle", "proper", "improper"):
            entries = state_interactions[kind]
            if not entries:
                continue
            rtp.extend(["", f" [ {section_labels[kind]} ]"])
            for entry in entries:
                atom_fields = " ".join(f"{name:<6s}" for name in entry["atom_refs"])
                # RTP interaction functions come from [ bondedtypes ]. Supplying
                # the numerical fields here overrides all type-based lookups.
                rtp.append(f"    {atom_fields} {_format_values(entry['parameters'])}")
        rtp.append("")
        residue_audit.append(
            {
                "state": state,
                "residue": residue,
                "atom_count": len(rows),
                "bond_count": len(state_interactions["bond"]),
                "angle_count": len(state_interactions["angle"]),
                "proper_count": len(state_interactions["proper"]),
                "improper_count": len(state_interactions["improper"]),
                "charge": sum(row["charge"] for row in rows),
            }
        )
    (ff_dir / "aminoacids.rtp").write_text("\n".join(rtp) + "\n", encoding="ascii")
    (ff_dir / "residuetypes.dat").write_text("\n".join(f"{row['residue']:<8s} Protein" for row in residue_audit) + "\n", encoding="ascii")
    for name in ("aminoacids.hdb", "aminoacids.n.tdb", "aminoacids.c.tdb", "specbond.dat"):
        (ff_dir / name).write_text("", encoding="ascii")
    defaults = parsed["defaults"]
    (ff_dir / "forcefield.itp").write_text(
        "[ defaults ]\n; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n"
        f"{defaults['nbfunc']} {defaults['combination_rule']} {defaults['generate_pairs']} "
        f"{defaults['fudge_lj']} {defaults['fudge_qq']}\n\n"
        '#include "ffnonbonded.itp"\n#include "ffbonded.itp"\n', encoding="ascii"
    )
    (ff_dir / "forcefield.doc").write_text(
        f"Strict {backend_parameter_source(force_field_backend)} package "
        "generated by CrossParGen.\n",
        encoding="ascii",
    )
    return {
        "backend": force_field_backend,
        "parameter_source": backend_parameter_source(force_field_backend),
        "active_type_count": len(active_types),
        "residues": residue_audit,
        "bonded_parameter_storage": "explicit_numerical_rtp_entries",
        "pdb2gmx_generate_all_dihedrals": False,
        "global_bonded_parameter_row_count": 0,
        "stock_gromacs_bonded_fallback_allowed": False,
    }


def _multicu_state_metadata(
    provenance: list[dict[str, str]],
) -> tuple[dict[int, str], dict[str, int], dict[str, dict[str, str]]]:
    by_residue: dict[int, list[dict[str, str]]] = defaultdict(list)
    by_source: dict[str, dict[str, str]] = {}
    for row in provenance:
        by_residue[int(row["residue_index"])].append(row)
        by_source[str(row["mol2_name"])] = row

    state_by_residue: dict[int, str] = {}
    residues_by_state: dict[str, list[int]] = defaultdict(list)
    for residue_index, rows in by_residue.items():
        component_rows = [
            row for row in rows if str(row.get("component_id", "")).startswith("CU")
        ]
        if not component_rows:
            raise ValueError(f"Residue {residue_index} has no CU component")
        component_ids = {str(row["component_id"]) for row in component_rows}
        if len(component_ids) != 1:
            raise ValueError(
                f"Residue {residue_index} contains multiple CU components: "
                f"{sorted(component_ids)}"
            )
        cu_index = int(next(iter(component_ids))[2:])
        roles = {str(row.get("project_role", "")) for row in component_rows}
        role = "START" if "start" in roles else "END" if "end" in roles else "NORMAL"
        state = f"CU{cu_index}_{role}"
        state_by_residue[residue_index] = state
        residues_by_state[state].append(residue_index)

    representative: dict[str, int] = {}
    for state, residue_indices in residues_by_state.items():
        ordered = sorted(residue_indices)
        representative[state] = ordered[len(ordered) // 2]
    return state_by_residue, representative, by_source


def _subset_parsed_terms_for_owner(
    parsed: dict[str, Any],
    *,
    lig_to_source: dict[int, str],
    atom_records: list[dict[str, Any]],
    graph: dict[str, Any],
    owner_residue: int,
) -> dict[str, Any]:
    atom_meta = {str(row["source_atom"]): row for row in atom_records}
    adjacency: dict[str, set[str]] = {
        str(node["mol2_name"]): set() for node in graph["nodes"]
    }
    for edge in graph["edges"]:
        left, right = str(edge["a"]), str(edge["b"])
        adjacency[left].add(right)
        adjacency[right].add(left)
    result = {**parsed}
    for kind, section in (
        ("bond", "bond_terms"),
        ("angle", "angles"),
        ("proper", "propers"),
        ("improper", "impropers"),
    ):
        selected = []
        for term in parsed[section]:
            if not all(int(index) in lig_to_source for index in term["atoms"]):
                continue
            source_atoms = tuple(
                lig_to_source[int(index)] for index in term["atoms"]
            )
            if _interaction_owner_residue(
                kind, source_atoms, atom_meta, adjacency
            ) == owner_residue:
                selected.append(term)
        result[section] = selected
    return result


def _interaction_consensus_signature(
    projected: dict[str, list[dict[str, Any]]],
) -> tuple[tuple[Any, ...], ...]:
    rows = []
    for kind in _EXPECTED_LIGPARGEN_FUNCTIONS:
        for row in projected[kind]:
            refs = _canonical_interaction_atom_refs(
                kind, tuple(str(value) for value in row["atom_refs"])
            )
            rows.append(
                (
                    kind,
                    refs,
                    int(row["function"]),
                    tuple(round(float(value), 8) for value in row["parameters"]),
                )
            )
    return tuple(sorted(rows))


def _generate_multicu_ligpargen_full_package(
    package_dir: Path,
    *,
    ligpargen_command: str | None,
    bossdir: str | None,
    charge_model: str,
    max_atoms: int,
    runner: Callable[..., subprocess.CompletedProcess[str]],
    force_field_backend: str = "ligpargen-full",
) -> dict[str, Any]:
    """Generate strict current-academic-OPLS RTP data from CU-state models."""

    normalized = read_json(package_dir / "normalized_chemical_input.json")
    model, graph_path, provenance_path = _model_paths(package_dir)
    graph = read_json(graph_path)
    provenance = _read_csv(provenance_path)
    state_by_residue, representative, provenance_by_source = (
        _multicu_state_metadata(provenance)
    )
    rows_by_residue: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in provenance:
        rows_by_residue[int(row["residue_index"])].append(row)

    if force_field_backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        raise ValueError(f"Unsupported force-field backend: {force_field_backend}")

    root = package_dir / backend_root_name(force_field_backend)
    if root.exists():
        shutil.rmtree(root)
    fragment_root = root / "overlapping_state_fragments"
    fragment_root.mkdir(parents=True, exist_ok=True)
    state_rows: dict[str, list[dict[str, Any]]] = {}
    projected_interactions: dict[str, dict[str, list[dict[str, Any]]]] = {}
    pseudo_atomtypes: list[dict[str, Any]] = []
    all_atom_records: list[dict[str, Any]] = []
    all_projection_rows: list[dict[str, Any]] = []
    fragment_audits: list[dict[str, Any]] = []
    defaults: dict[str, Any] | None = None

    def fail(reason: str) -> None:
        blocker = {
            "created_at": utc_timestamp(),
            "success": False,
            "production_ready": False,
            "backend": force_field_backend,
            "scope": "ordered_multiblock_overlapping_cu_state_fragments",
            "parameter_source": backend_parameter_source(force_field_backend),
            "blocker": reason,
            "maximum_fragment_atom_count": max_atoms,
            "fragments": fragment_audits,
        }
        write_json(root / "overlapping_fragment_audit.json", blocker)
        write_json(root / f"{backend_root_name(force_field_backend)}_audit.json", blocker)
        raise ValueError(reason)

    for state in sorted(representative):
        owner_residue = representative[state]
        target_atoms = tuple(
            str(row["mol2_name"]) for row in rows_by_residue[owner_residue]
        )
        successful: list[dict[str, Any]] = []
        for radius in range(2, 8):
            work = fragment_root / state / f"radius_{radius}"
            work.mkdir(parents=True, exist_ok=True)
            try:
                molecule, source_to_local, extraction = build_local_model(
                    graph, target_atoms, radius=radius, max_atoms=max_atoms
                )
            except ValueError as exc:
                fragment_audits.append(
                    {
                        "state": state,
                        "radius": radius,
                        "accepted": False,
                        "reason": str(exc),
                    }
                )
                if "limit is" in str(exc):
                    break
                continue
            run_name = f"xpf_{state.lower()}_r{radius}"
            try:
                assignment = parameterize_opls_fragment(
                    molecule,
                    work,
                    run_name=run_name,
                    backend=force_field_backend,
                    target_charge=int(extraction["formal_charge"]),
                    bossdir=bossdir,
                    charge_model=charge_model,
                    ligpargen_command=ligpargen_command,
                    runner=runner,
                )
            except Exception as exc:
                fragment_audits.append(
                    {
                        "state": state,
                        "radius": radius,
                        "accepted": False,
                        "reason": f"{type(exc).__name__}: {exc}",
                        "formal_charge": extraction["formal_charge"],
                        "atom_count": extraction["total_atom_count"],
                        "backend": force_field_backend,
                    }
                )
                continue
            parsed = assignment["parsed"]
            if parsed["defaults"] != DEFAULTS_REQUIRED:
                raise ValueError(
                    f"OPLS defaults mismatch for {state}: "
                    f"{parsed['defaults']}"
                )
            defaults = parsed["defaults"] if defaults is None else defaults
            if parsed["defaults"] != defaults:
                raise ValueError("OPLS fragments disagree on [ defaults ]")
            lig_to_local = assignment["backend_to_local"]
            local_to_source = {local: source for source, local in source_to_local.items()}
            lig_to_source = {
                lig: local_to_source[local]
                for lig, local in lig_to_local.items()
                if local in local_to_source
            }
            atom_records = []
            parsed_atoms = {int(row["index"]): row for row in parsed["atoms"]}
            parsed_types = {str(row["type"]): row for row in parsed["atomtypes"]}
            for lig_index, source in lig_to_source.items():
                p = provenance_by_source[source]
                residue_index = int(p["residue_index"])
                atom = parsed_atoms[lig_index]
                atom_records.append(
                    {
                        **atom,
                        "source_atom": source,
                        "state": state_by_residue[residue_index],
                        "residue_index": residue_index,
                        "rtp_atom_name": p["local_atom_name"],
                        "atom_order": int(p["atom_index"]),
                        "ligpargen_type": atom["type"],
                    }
                )
            subset = _subset_parsed_terms_for_owner(
                parsed,
                lig_to_source=lig_to_source,
                atom_records=atom_records,
                graph=graph,
                owner_residue=owner_residue,
            )
            projected, projection_rows = _project_explicit_rtp_interactions(
                parsed=subset,
                atom_records=atom_records,
                graph=graph,
                lig_to_source=lig_to_source,
                representative_residue_by_state={state: owner_residue},
            )
            central = [
                row for row in atom_records if int(row["residue_index"]) == owner_residue
            ]
            if {row["source_atom"] for row in central} != set(target_atoms):
                raise ValueError(
                    f"OPLS fragment {state}/radius_{radius} did not map every "
                    "central residue atom"
                )
            atom_signature = tuple(
                sorted(
                    (
                        str(row["rtp_atom_name"]),
                        str(parsed_types[str(row["ligpargen_type"])]["class"]),
                        round(float(parsed_types[str(row["ligpargen_type"])]["sigma_nm"]), 8),
                        round(float(parsed_types[str(row["ligpargen_type"])]["epsilon_kj_mol"]), 8),
                    )
                    for row in central
                )
            )
            record = {
                "state": state,
                "radius": radius,
                "work_dir": str(work),
                "command": assignment["command"],
                "parameter_source": assignment["parameter_source"],
                "extraction": extraction,
                "parsed": parsed,
                "central": central,
                "atom_signature": atom_signature,
                "projected": projected[state],
                "projection_rows": [
                    row for row in projection_rows if row["owner_state"] == state
                ],
                "interaction_signature": _interaction_consensus_signature(
                    projected[state]
                ),
            }
            successful.append(record)
            fragment_audits.append(
                {
                    "state": state,
                    "radius": radius,
                    "accepted": True,
                    "atom_count": extraction["total_atom_count"],
                    "source_atom_count": extraction["source_atom_count"],
                    "cap_atom_count": extraction["cap_atom_count"],
                    "interaction_count": len(record["interaction_signature"]),
                    "work_dir": str(work),
                }
            )
            if len(successful) >= 2:
                break

        if len(successful) < 2:
            fail(
                f"State {state} has only {len(successful)} successful OPLS "
                "overlap fragments below the atom limit"
            )
        first, second = successful[:2]
        if first["atom_signature"] != second["atom_signature"]:
            fail(
                f"OPLS atom/LJ assignment changed with overlap size for {state}"
            )
        if first["interaction_signature"] != second["interaction_signature"]:
            fail(
                f"OPLS bonded parameters changed with overlap size for {state}"
            )

        selected_rows = []
        parsed_types = {
            str(row["type"]): row for row in first["parsed"]["atomtypes"]
        }
        for row in first["central"]:
            residue = state_to_gromacs_residue(state)
            final_type = (
                f"{backend_type_prefix(force_field_backend)}_"
                f"{residue}_{row['rtp_atom_name']}"
            )
            source_type = f"SRC_{final_type}"
            source = parsed_types[str(row["ligpargen_type"])]
            pseudo_atomtypes.append({**source, "type": source_type})
            selected = {
                **row,
                "source_ligpargen_type": row["ligpargen_type"],
                "ligpargen_type": source_type,
                "final_type": final_type,
            }
            selected_rows.append(selected)
            all_atom_records.append(selected)
        state_rows[state] = selected_rows
        projected_interactions[state] = first["projected"]
        all_projection_rows.extend(first["projection_rows"])

    if defaults is None:
        raise ValueError("No OPLS fragment completed")

    target_by_state = {
        f"CU{int(row['index'])}_{role}": float(row["net_charge"])
        for row in normalized["ordered_CU"]
        for role in ("START", "NORMAL", "END")
    }
    physical_caps = normalized.get("physical_caps", {})
    target_by_state["CU0_START"] = target_by_state.get("CU0_START", 0.0) + float(
        physical_caps.get("starting", {}).get("formal_charge", 0)
    )
    last_cu = len(normalized["ordered_CU"]) - 1
    target_by_state[f"CU{last_cu}_END"] = target_by_state.get(
        f"CU{last_cu}_END", 0.0
    ) + float(physical_caps.get("ending", {}).get("formal_charge", 0))
    physical_caps = normalized.get("physical_caps", {})
    for state, rows in state_rows.items():
        target = target_by_state[state]
        if state.endswith("_START"):
            target += float(physical_caps.get("starting", {}).get("formal_charge", 0))
        if state.endswith("_END"):
            target += float(physical_caps.get("ending", {}).get("formal_charge", 0))
        raw = sum(float(row["charge"]) for row in rows)
        adjustment = (target - raw) / len(rows)
        for row in rows:
            row["raw_charge"] = row["charge"]
            row["charge"] = float(row["charge"]) + adjustment
        _quantize_residue_charges_for_gromacs(rows, target)

    parsed_for_ff = {
        "defaults": defaults,
        "atomtypes": pseudo_atomtypes,
    }
    generated_root = package_dir / "generated_forcefield"
    ff_dir = generated_root / backend_forcefield_name(force_field_backend)
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    ff_audit = _write_minimal_forcefield(
        ff_dir,
        parsed=parsed_for_ff,
        atom_records=all_atom_records,
        projected_interactions=projected_interactions,
        state_rows=state_rows,
        force_field_backend=force_field_backend,
    )
    write_csv_rows(root / "atom_projection.csv", all_atom_records)
    write_csv_rows(
        root / "explicit_rtp_interaction_projection.csv", all_projection_rows
    )
    write_json(root / "overlapping_fragment_audit.json", {
        "created_at": utc_timestamp(),
        "minimum_consistent_fragment_count": 2,
        "maximum_fragment_atom_count": max_atoms,
        "fragments": fragment_audits,
        "accepted": True,
    })
    audit = {
        "created_at": utc_timestamp(),
        "success": True,
        "production_ready": force_field_backend == "ligpargen-full",
        "backend": force_field_backend,
        "scope": "ordered_multiblock_overlapping_cu_state_fragments",
        "charge_model": charge_model,
        "parameter_source": backend_parameter_source(force_field_backend),
        "foyer_used_for_parameterization": False,
        "stock_gromacs_parameters_used": False,
        "qm_resp_performed": False,
        "forcefield_dir": str(ff_dir),
        "state_count": len(state_rows),
        "projected_atom_count": len(all_atom_records),
        "bond_count": sum(len(row["bond"]) for row in projected_interactions.values()),
        "angle_count": sum(len(row["angle"]) for row in projected_interactions.values()),
        "proper_count": sum(len(row["proper"]) for row in projected_interactions.values()),
        "improper_count": sum(len(row["improper"]) for row in projected_interactions.values()),
        "overlap_consensus": str(root / "overlapping_fragment_audit.json"),
        "forcefield": ff_audit,
        "source_isolation_gate": {
            "accepted": True,
            "consumed_parameter_sources": [backend_parameter_source(force_field_backend)],
            "forbidden_consumed_sources": [],
        },
        "caveat": (
            "Overlap consistency establishes stable backend assignment, not "
            "junction-specific QM validation of every torsion."
        ),
    }
    write_json(root / f"{backend_root_name(force_field_backend)}_audit.json", audit)
    write_json(
        package_dir / "cu_state_bonded_coverage.json",
        {
            "created_at": utc_timestamp(),
            "phase": f"{backend_root_name(force_field_backend)}_bonded_parameter_coverage",
            "accepted": True,
            "backend": force_field_backend,
            "parameter_source": backend_parameter_source(force_field_backend),
            "unresolved_unique_requirement_count": 0,
            "unresolved_requirements": [],
            "source_isolation_gate": audit["source_isolation_gate"],
        },
    )
    return audit


def _canonical_type_lookup_key(
    kind: str, atom_types: tuple[str, ...], function: int
) -> tuple[str, tuple[str, ...], int]:
    if kind in {"bond", "angle", "proper"}:
        atom_types = min(atom_types, tuple(reversed(atom_types)))
    return kind, atom_types, function


def _parse_exact_ligpargen_bonded_rows(
    path: Path,
) -> dict[tuple[str, tuple[str, ...], int], set[tuple[float, ...]]]:
    registry: dict[
        tuple[str, tuple[str, ...], int], set[tuple[float, ...]]
    ] = defaultdict(set)
    section = ""
    specs = {
        "bondtypes": ("bond", 2),
        "angletypes": ("angle", 3),
        "dihedraltypes": ("dihedral", 4),
    }
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[] ").lower()
            continue
        if section not in specs or stripped.startswith("#"):
            continue
        generic_kind, atom_count = specs[section]
        fields = stripped.split()
        if len(fields) <= atom_count:
            continue
        atom_types = tuple(fields[:atom_count])
        if any(value in {"X", "*"} for value in atom_types):
            continue
        try:
            function = int(fields[atom_count])
            parameters = tuple(float(value) for value in fields[atom_count + 1 :])
        except ValueError:
            continue
        kind = (
            "proper" if generic_kind == "dihedral" and function == 3
            else "improper" if generic_kind == "dihedral" and function == 4
            else generic_kind
        )
        key = _canonical_type_lookup_key(kind, atom_types, function)
        registry[key].add(parameters)
    return registry


def _resolve_exact_ligpargen_bonded_row(
    registry: dict[tuple[str, tuple[str, ...], int], set[tuple[float, ...]]],
    *,
    kind: str,
    atom_types: tuple[str, ...],
    function: int,
) -> tuple[float, ...] | None:
    if not atom_types or any(not value for value in atom_types):
        return None
    keys = [_canonical_type_lookup_key(kind, atom_types, function)]
    if kind == "improper":
        keys.append(_canonical_type_lookup_key(kind, tuple(reversed(atom_types)), function))
    candidates: set[tuple[float, ...]] = set()
    for key in keys:
        candidates.update(registry.get(key, set()))
    if not candidates:
        return None
    if len(candidates) != 1:
        raise ValueError(
            "Conflicting exact LigParGen bonded rows for "
            f"{kind} {atom_types} function {function}: {sorted(candidates)}"
        )
    return next(iter(candidates))


def _parse_ligpargen_final_type_classes(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for row in _read_csv(path):
        final_type = str(row.get("final_type", ""))
        bonded_class = str(row.get("class", ""))
        if not final_type or not bonded_class:
            continue
        prior = mapping.setdefault(final_type, bonded_class)
        if prior != bonded_class:
            raise ValueError(
                f"LigParGen final type {final_type} maps to conflicting bonded "
                f"classes {prior} and {bonded_class}"
            )
    return mapping


def _build_ligpargen_class_consensus_registry(
    exact_registry: dict[
        tuple[str, tuple[str, ...], int], set[tuple[float, ...]]
    ],
    type_classes: dict[str, str],
) -> dict[tuple[str, tuple[str, ...], int], set[tuple[float, ...]]]:
    registry: dict[
        tuple[str, tuple[str, ...], int], set[tuple[float, ...]]
    ] = defaultdict(set)
    for (kind, atom_types, function), parameter_sets in exact_registry.items():
        if not all(atom_type in type_classes for atom_type in atom_types):
            continue
        classes = tuple(type_classes[atom_type] for atom_type in atom_types)
        key = _canonical_type_lookup_key(kind, classes, function)
        registry[key].update(parameter_sets)
    return registry


def enforce_explicit_ligpargen_topology(
    topology_paths: list[Path],
    *,
    rtp_path: Path | None = None,
    bonded_path: Path | None = None,
    atom_projection_path: Path | None = None,
    audit_path: Path | None = None,
    backend: str = "ligpargen-full",
    allowed_non_rtp_interactions: dict[
        str | Path, list[dict[str, Any]]
    ] | None = None,
) -> dict[str, Any]:
    """Publish and audit a one-row-per-interaction explicit topology.

    pdb2gmx can emit one lookup-only proper for a central bond even when an RTP
    entry spanning both the previous and next residue supplied the numerical RB
    term. The duplicate is removed only when the same atom quartet also has an
    explicit numerical function-3 row. Every other lookup-only bonded row fails
    closed, because resolving it would permit an undeclared parameter source.

    Adjacent RTP residues can also both declare the same physical boundary
    interaction. Those declarations are resolved with chemistry-state-specific
    ownership and the numerical topology is normalized to one row before the
    exact RTP/topology and graph-distance-three pair audits run.
    """

    files = [Path(path).resolve() for path in topology_paths]
    additional_allowed: dict[Path, Counter[tuple[Any, ...]]] = {}
    for raw_path, rows in (allowed_non_rtp_interactions or {}).items():
        path = Path(raw_path).resolve()
        signatures: Counter[tuple[Any, ...]] = Counter()
        for row in rows:
            signatures[
                _interaction_signature(
                    str(row["kind"]),
                    tuple(int(value) for value in row["atom_ids"]),
                    int(row["function"]),
                    tuple(float(value) for value in row["parameters"]),
                )
            ] += 1
        additional_allowed[path] = signatures
    bonded_registry = (
        _parse_exact_ligpargen_bonded_rows(Path(bonded_path))
        if bonded_path is not None and Path(bonded_path).is_file()
        else {}
    )
    final_type_classes = (
        _parse_ligpargen_final_type_classes(Path(atom_projection_path))
        if atom_projection_path is not None
        and Path(atom_projection_path).is_file()
        else {}
    )
    class_registry = _build_ligpargen_class_consensus_registry(
        bonded_registry, final_type_classes
    )
    per_file: list[dict[str, Any]] = []
    unresolved: list[dict[str, Any]] = []
    removed_total = 0
    materialized_total = 0
    explicit_total = 0
    materialized_allowed_by_file: list[Counter[tuple[Any, ...]]] = []
    minimum_fields = {"bonds": 5, "angles": 6}

    for path in files:
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
        section = ""
        atom_types: dict[int, str] = {}
        explicit_propers: set[tuple[int, int, int, int]] = set()
        for raw in lines:
            stripped = raw.split(";", 1)[0].strip()
            if stripped.startswith("[") and stripped.endswith("]"):
                section = stripped.strip("[] ").lower()
                continue
            if section == "atoms" and stripped and not stripped.startswith("#"):
                fields = stripped.split()
                if len(fields) >= 2:
                    try:
                        atom_types[int(fields[0])] = fields[1]
                    except ValueError:
                        pass
                continue
            if section != "dihedrals" or not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split()
            if len(fields) >= 11 and fields[4] == "3":
                atoms = tuple(int(value) for value in fields[:4])
                explicit_propers.add(min(atoms, tuple(reversed(atoms))))

        output: list[str] = []
        section = ""
        removed: list[dict[str, Any]] = []
        materialized: list[dict[str, Any]] = []
        materialized_signatures: Counter[tuple[Any, ...]] = Counter()
        explicit_counts = {"bonds": 0, "angles": 0, "dihedrals": 0}
        file_unresolved: list[dict[str, Any]] = []
        for line_number, raw in enumerate(lines, start=1):
            stripped = raw.split(";", 1)[0].strip()
            if stripped.startswith("[") and stripped.endswith("]"):
                section = stripped.strip("[] ").lower()
                output.append(raw)
                continue
            if (
                section not in {"bonds", "angles", "dihedrals"}
                or not stripped
                or stripped.startswith("#")
            ):
                output.append(raw)
                continue
            fields = stripped.split()
            atom_count = {"bonds": 2, "angles": 3, "dihedrals": 4}[section]
            try:
                tuple(int(value) for value in fields[:atom_count])
                function = int(fields[atom_count])
            except (ValueError, IndexError):
                output.append(raw)
                continue

            required_fields = (
                11 if section == "dihedrals" and function == 3
                else 8 if section == "dihedrals" and function == 4
                else minimum_fields[section]
            )
            if len(fields) >= required_fields:
                explicit_counts[section] += 1
                output.append(raw)
                continue

            if section == "dihedrals" and function == 3 and len(fields) == 5:
                atoms = tuple(int(value) for value in fields[:4])
                key = min(atoms, tuple(reversed(atoms)))
                if key in explicit_propers:
                    removed.append(
                        {
                            "line_number": line_number,
                            "atoms": " ".join(fields[:4]),
                            "function": function,
                            "reason": "pdb2gmx_lookup_only_duplicate_of_explicit_rtp_proper",
                        }
                    )
                    continue

            kind = (
                "bond"
                if section == "bonds"
                else "angle"
                if section == "angles"
                else "proper"
                if function == 3
                else "improper"
                if function == 4
                else "unsupported"
            )
            atom_ids = tuple(int(value) for value in fields[:atom_count])
            type_tuple = tuple(atom_types.get(atom_id, "") for atom_id in atom_ids)
            parameters = _resolve_exact_ligpargen_bonded_row(
                bonded_registry,
                kind=kind,
                atom_types=type_tuple,
                function=function,
            )
            resolution = "exact_final_atom_types"
            if parameters is None and all(
                atom_type in final_type_classes for atom_type in type_tuple
            ):
                class_tuple = tuple(
                    final_type_classes[atom_type] for atom_type in type_tuple
                )
                class_key = _canonical_type_lookup_key(
                    kind, class_tuple, function
                )
                candidates = class_registry.get(class_key, set())
                if len(candidates) > 1:
                    raise ValueError(
                        "Conflicting LigParGen/BOSS parameters for bonded-class "
                        f"consensus {kind} {class_tuple} function {function}: "
                        f"{sorted(candidates)}"
                    )
                if len(candidates) == 1:
                    parameters = next(iter(candidates))
                    resolution = "ligpargen_bonded_class_consensus_extension"
            if parameters is not None:
                rendered = raw.split(";", 1)[0].rstrip()
                rendered += " " + _format_values(parameters)
                rendered += " ; materialized LigParGen/BOSS exact cross-special-bond parameter"
                output.append(rendered)
                signature = _interaction_signature(
                    kind, atom_ids, function, parameters
                )
                materialized_signatures[signature] += 1
                materialized.append(
                    {
                        "line_number": line_number,
                        "section": section,
                        "atom_ids": list(atom_ids),
                        "atom_types": list(type_tuple),
                        "function": function,
                        "parameters": list(parameters),
                        "parameter_source": "LigParGen/BOSS",
                        "resolution": resolution,
                    }
                )
                continue

            issue = {
                "topology": str(path),
                "line_number": line_number,
                "section": section,
                "row": stripped,
                "reason": "lookup_only_bonded_interaction_has_no_explicit_ligpargen_parameters",
            }
            file_unresolved.append(issue)
            unresolved.append(issue)
            output.append(raw)

        if removed or materialized:
            path.write_text("\n".join(output) + "\n", encoding="utf-8")
        removed_total += len(removed)
        materialized_total += len(materialized)
        materialized_signatures.update(additional_allowed.get(path, Counter()))
        materialized_allowed_by_file.append(materialized_signatures)
        explicit_total += sum(explicit_counts.values())
        per_file.append(
            {
                "topology": str(path),
                "explicit_interaction_counts": explicit_counts,
                "removed_lookup_only_duplicate_count": len(removed),
                "removed_lookup_only_duplicates": removed,
                "materialized_exact_ligpargen_count": len(materialized),
                "materialized_exact_ligpargen_rows": materialized,
                "unresolved_lookup_only_count": len(file_unresolved),
            }
        )

    lookup_only_failure_count = len(unresolved)
    normalization_audits: list[dict[str, Any]] = []
    if rtp_path is not None and not unresolved:
        for index, path in enumerate(files):
            normalization = _normalize_topology_against_explicit_rtp(
                path,
                Path(rtp_path),
                allowed_non_rtp=materialized_allowed_by_file[index],
            )
            normalization_audits.append(normalization)
            per_file[index]["physical_interaction_normalization"] = normalization
            if not normalization["accepted"]:
                unresolved.extend(normalization["failures"])

    equivalence_audits = []
    if rtp_path is not None and not unresolved:
        equivalence_audits = [
            _audit_topology_against_explicit_rtp(
                path,
                Path(rtp_path),
                allowed_non_rtp=(
                    materialized_allowed_by_file[index]
                ),
            )
            for index, path in enumerate(files)
        ]
        for row in equivalence_audits:
            if not row["accepted"]:
                unresolved.extend(row["mismatches"])

    if backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")
    parameter_source = backend_parameter_source(backend)
    audit = {
        "created_at": utc_timestamp(),
        "phase": f"{backend_root_name(backend)}_explicit_topology_gate",
        "accepted": not unresolved,
        "backend": backend,
        "parameter_source": parameter_source,
        "explicit_bonded_interaction_count": explicit_total,
        "removed_lookup_only_duplicate_count": removed_total,
        "materialized_exact_ligpargen_count": materialized_total,
        "additional_allowed_non_rtp_count": sum(
            sum(rows.values()) for rows in additional_allowed.values()
        ),
        "unresolved_lookup_only_count": lookup_only_failure_count,
        "topology_equivalence_failure_count": (
            len(unresolved) - lookup_only_failure_count
        ),
        "failure_count": len(unresolved),
        "failures": unresolved,
        "files": per_file,
        "rtp_topology_equivalence": equivalence_audits,
        "physical_interaction_normalization": normalization_audits,
        "duplicate_rtp_declaration_count": sum(
            int(row.get("duplicate_rtp_declaration_count", 0))
            for row in normalization_audits
        ),
        "removed_topology_duplicate_count": sum(
            int(row.get("removed_topology_duplicate_count", 0))
            for row in normalization_audits
        ),
        "replaced_topology_parameter_count": sum(
            int(row.get("replaced_topology_parameter_count", 0))
            for row in normalization_audits
        ),
        "state_incompatible_cross_residue_declaration_count": sum(
            int(
                row.get(
                    "state_incompatible_cross_residue_declaration_count", 0
                )
            )
            for row in normalization_audits
        ),
        "stock_gromacs_bonded_fallback_used": False,
        "exact_bonded_registry": str(bonded_path) if bonded_path else None,
        "atom_projection_registry": (
            str(atom_projection_path) if atom_projection_path else None
        ),
        "bonded_class_consensus_policy": (
            "A missing exact pseudo-type row may be materialized only when all "
            f"{parameter_source} rows for the identical bonded-class tuple and "
            "function have one parameter set; conflicts fail closed."
        ),
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    if unresolved:
        raise RuntimeError(
            f"Strict {backend} topology has {len(unresolved)} parameter "
            "provenance or RTP/topology equivalence failures"
        )
    return audit


def _parse_explicit_rtp(path: Path) -> tuple[dict[str, int], dict[str, dict[str, list[dict[str, Any]]]]]:
    section = ""
    residue = ""
    functions: dict[str, int] = {}
    residues: dict[str, dict[str, list[dict[str, Any]]]] = {}
    interaction_specs = {
        "bonds": ("bond", 2),
        "angles": ("angle", 3),
        "dihedrals": ("proper", 4),
        "impropers": ("improper", 4),
    }
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            label = stripped.strip("[] ")
            lower = label.lower()
            if lower == "bondedtypes" or lower in {"atoms", *interaction_specs}:
                section = lower
            else:
                residue = label
                residues.setdefault(
                    residue,
                    {kind: [] for kind in _EXPECTED_LIGPARGEN_FUNCTIONS},
                )
                section = ""
            continue
        fields = stripped.split()
        if section == "bondedtypes" and not functions:
            functions = {
                "bond": int(fields[0]),
                "angle": int(fields[1]),
                "proper": int(fields[2]),
                "improper": int(fields[3]),
            }
        elif residue and section in interaction_specs:
            kind, atom_count = interaction_specs[section]
            residues[residue][kind].append(
                {
                    "atom_refs": tuple(fields[:atom_count]),
                    "function": functions[kind],
                    "parameters": tuple(float(value) for value in fields[atom_count:]),
                }
            )
    return functions, residues


def _parse_explicit_rtp_atom_names(path: Path) -> dict[str, set[str]]:
    """Return the declared atom-name set for every explicit RTP state."""

    section = ""
    residue = ""
    atoms: dict[str, set[str]] = {}
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            label = stripped.strip("[] ")
            lower = label.lower()
            if lower == "bondedtypes" or lower in {
                "atoms",
                "bonds",
                "angles",
                "dihedrals",
                "impropers",
            }:
                section = lower
            else:
                residue = label
                atoms.setdefault(residue, set())
                section = ""
            continue
        if residue and section == "atoms":
            fields = stripped.split()
            if fields:
                atoms[residue].add(fields[0])
    return atoms


def _interaction_signature(
    kind: str,
    atoms: tuple[int, ...],
    function: int,
    parameters: tuple[float, ...],
) -> tuple[Any, ...]:
    # pdb2gmx is free to emit a bonded interaction in the reverse direction.
    # This also occurs for LigParGen's periodic function-4 impropers: the RTP
    # row i-j-k-l can appear in the topology as l-k-j-i without changing the
    # represented four-atom interaction or its explicit parameters.
    if kind in {"bond", "angle", "proper", "improper"}:
        atoms = min(atoms, tuple(reversed(atoms)))
    return atoms, function, tuple(round(value, 8) for value in parameters)


def _interaction_identity(
    kind: str,
    atoms: tuple[int, ...],
    function: int,
) -> tuple[Any, ...]:
    """Identify one physical bonded interaction independently of parameters."""

    if kind in {"bond", "angle", "proper", "improper"}:
        atoms = min(atoms, tuple(reversed(atoms)))
    return kind, atoms, function


def _topology_atom_layout(topology_path: Path) -> list[dict[str, Any]]:
    section = ""
    atoms: list[dict[str, Any]] = []
    residue_occurrence = 0
    previous_residue_token: tuple[int, str] | None = None
    current_residue_atom_names: set[str] = set()
    for raw in topology_path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[] ").lower()
            continue
        if section != "atoms" or stripped.startswith("#"):
            continue
        fields = stripped.split()
        if len(fields) < 5:
            continue
        residue_token = (int(fields[2]), fields[3])
        atom_name = fields[4]
        if (
            residue_token != previous_residue_token
            or atom_name in current_residue_atom_names
        ):
            residue_occurrence += 1
            previous_residue_token = residue_token
            current_residue_atom_names = set()
        current_residue_atom_names.add(atom_name)
        atoms.append(
            {
                "index": int(fields[0]),
                "residue_index": int(fields[2]),
                "residue_occurrence": residue_occurrence,
                "residue": fields[3],
                "atom_name": atom_name,
            }
        )
    return atoms


def _rtp_residue_priority(residue_name: str) -> int:
    """Prefer chemistry-state-specific RTP rows over reusable NORMAL rows."""

    prefix = residue_name[:1].upper()
    if residue_name.upper() == "XLK" or prefix == "B":
        return 30
    if prefix in {"S", "E"}:
        return 20
    if prefix == "N":
        return 10
    return 0


def _expand_explicit_rtp_expectations(
    topology_path: Path,
    rtp_path: Path,
    *,
    atoms: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Resolve overlapping residue-relative RTP declarations once per site."""

    _functions, rtp_residues = _parse_explicit_rtp(rtp_path)
    rtp_atom_names = _parse_explicit_rtp_atom_names(rtp_path)
    atoms = atoms if atoms is not None else _topology_atom_layout(topology_path)
    atom_by_residue_name = {
        (row["residue_occurrence"], row["atom_name"]): row["index"]
        for row in atoms
    }
    residue_occurrences: dict[int, str] = {}
    topology_atom_names: dict[int, set[str]] = defaultdict(set)
    for row in atoms:
        occurrence = int(row["residue_occurrence"])
        prior = residue_occurrences.setdefault(occurrence, row["residue"])
        if prior != row["residue"]:
            raise ValueError(
                f"Topology residue occurrence {occurrence} has names {prior} and "
                f"{row['residue']}"
            )
        topology_atom_names[occurrence].add(str(row["atom_name"]))

    candidates: dict[tuple[Any, ...], list[dict[str, Any]]] = defaultdict(list)
    construction_errors: list[dict[str, Any]] = []
    state_incompatible_declarations: list[dict[str, Any]] = []
    raw_declaration_count = 0
    for residue_index, residue_name in residue_occurrences.items():
        if residue_name not in rtp_residues:
            continue
        for kind, entries in rtp_residues[residue_name].items():
            for entry in entries:
                raw_declaration_count += 1
                indices = []
                for atom_ref in entry["atom_refs"]:
                    offset = (
                        -1
                        if atom_ref.startswith("-")
                        else 1
                        if atom_ref.startswith("+")
                        else 0
                    )
                    atom_name = atom_ref[1:] if offset else atom_ref
                    key = (residue_index + offset, atom_name)
                    if key not in atom_by_residue_name:
                        target_occurrence = residue_index + offset
                        target_residue = residue_occurrences.get(
                            target_occurrence
                        )
                        target_rtp_atoms = rtp_atom_names.get(target_residue or "")
                        target_topology_atoms = topology_atom_names.get(
                            target_occurrence, set()
                        )
                        if (
                            offset != 0
                            and target_residue is not None
                            and target_rtp_atoms is not None
                            and atom_name not in target_rtp_atoms
                            and target_topology_atoms == target_rtp_atoms
                        ):
                            state_incompatible_declarations.append(
                                {
                                    "topology": str(topology_path),
                                    "reason": (
                                        "cross_residue_reference_not_in_actual_"
                                        "neighbor_state"
                                    ),
                                    "residue_index": residue_index,
                                    "residue": residue_name,
                                    "kind": kind,
                                    "atom_refs": list(entry["atom_refs"]),
                                    "missing_atom_ref": atom_ref,
                                    "target_residue_index": target_occurrence,
                                    "target_residue": target_residue,
                                    "target_rtp_atom_count": len(target_rtp_atoms),
                                    "target_topology_atom_count": len(
                                        target_topology_atoms
                                    ),
                                }
                            )
                            break
                        construction_errors.append(
                            {
                                "topology": str(topology_path),
                                "reason": "rtp_atom_reference_absent_from_topology",
                                "residue_index": residue_index,
                                "residue": residue_name,
                                "kind": kind,
                                "atom_ref": atom_ref,
                            }
                        )
                        break
                    indices.append(atom_by_residue_name[key])
                else:
                    atom_ids = tuple(indices)
                    function = int(entry["function"])
                    parameters = tuple(entry["parameters"])
                    identity = _interaction_identity(kind, atom_ids, function)
                    candidates[identity].append(
                        {
                            "kind": kind,
                            "atom_ids": atom_ids,
                            "function": function,
                            "parameters": parameters,
                            "residue": residue_name,
                            "residue_occurrence": residue_index,
                            "atom_refs": tuple(entry["atom_refs"]),
                            "priority": _rtp_residue_priority(residue_name),
                        }
                    )

    selected: dict[tuple[Any, ...], dict[str, Any]] = {}
    overlaps: list[dict[str, Any]] = []
    precedence_selections: list[dict[str, Any]] = []
    conflicts: list[dict[str, Any]] = []
    for identity, rows in candidates.items():
        highest_priority = max(int(row["priority"]) for row in rows)
        preferred = [row for row in rows if int(row["priority"]) == highest_priority]
        parameter_sets = {
            tuple(round(float(value), 8) for value in row["parameters"])
            for row in preferred
        }
        if len(parameter_sets) != 1:
            kind, atom_ids, function = identity
            conflict = {
                "topology": str(topology_path),
                "reason": "conflicting_same_priority_explicit_rtp_interactions",
                "kind": kind,
                "atom_indices": list(atom_ids),
                "function": function,
                "priority": highest_priority,
                "candidates": [
                    {
                        "residue": row["residue"],
                        "residue_occurrence": row["residue_occurrence"],
                        "atom_refs": list(row["atom_refs"]),
                        "parameters": list(row["parameters"]),
                    }
                    for row in preferred
                ],
            }
            conflicts.append(conflict)
            construction_errors.append(conflict)
            continue
        chosen = sorted(
            preferred,
            key=lambda row: (
                str(row["residue"]),
                int(row["residue_occurrence"]),
                tuple(row["atom_refs"]),
            ),
        )[0]
        selected[identity] = chosen
        if len(rows) > 1:
            overlap = {
                "kind": chosen["kind"],
                "atom_indices": list(identity[1]),
                "function": chosen["function"],
                "declaration_count": len(rows),
                "selected_residue": chosen["residue"],
                "selected_residue_occurrence": chosen["residue_occurrence"],
                "selected_parameters": list(chosen["parameters"]),
                "candidate_residues": [
                    {
                        "residue": row["residue"],
                        "residue_occurrence": row["residue_occurrence"],
                        "priority": row["priority"],
                        "parameters": list(row["parameters"]),
                    }
                    for row in rows
                ],
            }
            overlaps.append(overlap)
            if any(int(row["priority"]) < highest_priority for row in rows):
                precedence_selections.append(overlap)

    expected: Counter[tuple[Any, ...]] = Counter()
    expected_counts = Counter()
    for row in selected.values():
        signature = _interaction_signature(
            row["kind"],
            tuple(row["atom_ids"]),
            int(row["function"]),
            tuple(row["parameters"]),
        )
        expected[signature] = 1
        expected_counts[row["kind"]] += 1
    return {
        "atoms": atoms,
        "expected": expected,
        "expected_counts": expected_counts,
        "selected": selected,
        "construction_errors": construction_errors,
        "overlaps": overlaps,
        "precedence_selections": precedence_selections,
        "conflicts": conflicts,
        "state_incompatible_cross_residue_declarations": (
            state_incompatible_declarations
        ),
        "raw_declaration_count": raw_declaration_count,
    }


def _normalize_topology_against_explicit_rtp(
    topology_path: Path,
    rtp_path: Path,
    *,
    allowed_non_rtp: Counter[tuple[Any, ...]] | None = None,
) -> dict[str, Any]:
    """Publish one explicit topology row per physical RTP interaction."""

    expansion = _expand_explicit_rtp_expectations(topology_path, rtp_path)
    if expansion["construction_errors"]:
        return {
            "topology": str(topology_path),
            "accepted": False,
            "duplicate_rtp_declaration_count": sum(
                max(0, int(row["declaration_count"]) - 1)
                for row in expansion["overlaps"]
            ),
            "overlapping_rtp_interactions": expansion["overlaps"],
            "state_specific_precedence_selections": expansion[
                "precedence_selections"
            ],
            "conflicts": expansion["conflicts"],
            "removed_topology_duplicate_count": 0,
            "replaced_topology_parameter_count": 0,
            "state_incompatible_cross_residue_declaration_count": len(
                expansion["state_incompatible_cross_residue_declarations"]
            ),
            "state_incompatible_cross_residue_declarations": expansion[
                "state_incompatible_cross_residue_declarations"
            ],
            "failures": expansion["construction_errors"],
        }

    allowed_non_rtp = allowed_non_rtp or Counter()
    lines = topology_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    section = ""
    records_by_identity: dict[tuple[Any, ...], list[dict[str, Any]]] = defaultdict(list)
    for line_index, raw in enumerate(lines):
        stripped = raw.split(";", 1)[0].strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[] ").lower()
            continue
        if (
            section not in {"bonds", "angles", "dihedrals"}
            or not stripped
            or stripped.startswith("#")
        ):
            continue
        fields = stripped.split()
        atom_count = 2 if section == "bonds" else 3 if section == "angles" else 4
        try:
            atom_ids = tuple(int(value) for value in fields[:atom_count])
            function = int(fields[atom_count])
            parameters = tuple(float(value) for value in fields[atom_count + 1 :])
        except (ValueError, IndexError):
            continue
        kind = (
            "bond"
            if section == "bonds"
            else "angle"
            if section == "angles"
            else "proper"
            if function == 3
            else "improper"
            if function == 4
            else "unsupported"
        )
        identity = _interaction_identity(kind, atom_ids, function)
        if identity not in expansion["selected"]:
            continue
        signature = _interaction_signature(kind, atom_ids, function, parameters)
        records_by_identity[identity].append(
            {
                "line_index": line_index,
                "raw": raw,
                "atom_ids": atom_ids,
                "function": function,
                "signature": signature,
                "allowed_non_rtp": allowed_non_rtp[signature] > 0,
            }
        )

    remove_indices: set[int] = set()
    replacements: dict[int, str] = {}
    removed: list[dict[str, Any]] = []
    replaced: list[dict[str, Any]] = []
    for identity, selected in expansion["selected"].items():
        records = records_by_identity.get(identity, [])
        if not records:
            continue
        selected_signature = _interaction_signature(
            selected["kind"],
            tuple(selected["atom_ids"]),
            int(selected["function"]),
            tuple(selected["parameters"]),
        )
        managed = [row for row in records if not row["allowed_non_rtp"]]
        if not managed:
            continue
        exact = [row for row in managed if row["signature"] == selected_signature]
        keeper = exact[0] if exact else managed[0]
        if keeper["signature"] != selected_signature:
            comment = (
                " ; normalized explicit RTP interaction; selected owner "
                f"{selected['residue']}:{selected['residue_occurrence']}"
            )
            replacements[int(keeper["line_index"])] = (
                " ".join(str(value) for value in keeper["atom_ids"])
                + f" {int(selected['function'])} "
                + _format_values(tuple(selected["parameters"]))
                + comment
            )
            replaced.append(
                {
                    "line_number": int(keeper["line_index"]) + 1,
                    "kind": selected["kind"],
                    "atom_indices": list(identity[1]),
                    "old_signature": list(keeper["signature"][-1]),
                    "selected_parameters": list(selected["parameters"]),
                    "selected_residue": selected["residue"],
                }
            )
        for row in managed:
            if row is keeper:
                continue
            remove_indices.add(int(row["line_index"]))
            removed.append(
                {
                    "line_number": int(row["line_index"]) + 1,
                    "kind": selected["kind"],
                    "atom_indices": list(identity[1]),
                    "parameters": list(row["signature"][-1]),
                    "reason": "duplicate_physical_explicit_rtp_interaction",
                }
            )

    if remove_indices or replacements:
        output = [
            replacements.get(index, raw)
            for index, raw in enumerate(lines)
            if index not in remove_indices
        ]
        topology_path.write_text("\n".join(output) + "\n", encoding="utf-8")
    return {
        "topology": str(topology_path),
        "accepted": True,
        "raw_rtp_declaration_count": expansion["raw_declaration_count"],
        "selected_physical_interaction_count": len(expansion["selected"]),
        "duplicate_rtp_declaration_count": sum(
            max(0, int(row["declaration_count"]) - 1)
            for row in expansion["overlaps"]
        ),
        "overlapping_rtp_interactions": expansion["overlaps"],
        "state_specific_precedence_selections": expansion[
            "precedence_selections"
        ],
        "conflicts": [],
        "removed_topology_duplicate_count": len(removed),
        "removed_topology_duplicates": removed,
        "replaced_topology_parameter_count": len(replaced),
        "replaced_topology_parameters": replaced,
        "state_incompatible_cross_residue_declaration_count": len(
            expansion["state_incompatible_cross_residue_declarations"]
        ),
        "state_incompatible_cross_residue_declarations": expansion[
            "state_incompatible_cross_residue_declarations"
        ],
        "failures": [],
        "policy": (
            "One numerical topology row per physical RTP interaction; "
            "BRANCH/XLINK > START/END > NORMAL; same-priority parameter "
            "conflicts fail closed."
        ),
    }


def _audit_topology_against_explicit_rtp(
    topology_path: Path,
    rtp_path: Path,
    *,
    allowed_non_rtp: Counter[tuple[Any, ...]] | None = None,
) -> dict[str, Any]:
    """Expand residue-relative RTP rows and compare them with one topology."""

    section = ""
    atoms = _topology_atom_layout(topology_path)
    actual: Counter[tuple[Any, ...]] = Counter()
    actual_counts = Counter()
    actual_pairs: Counter[tuple[int, int]] = Counter()
    topology_bonds: set[tuple[int, int]] = set()
    for raw in topology_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[] ").lower()
            continue
        if stripped.startswith("#"):
            continue
        fields = stripped.split()
        if section == "atoms":
            continue
        if section not in {"bonds", "angles", "dihedrals"}:
            if section == "pairs" and len(fields) >= 3:
                pair = tuple(sorted((int(fields[0]), int(fields[1]))))
                actual_pairs[pair] += 1
            continue
        atom_count = 2 if section == "bonds" else 3 if section == "angles" else 4
        if len(fields) <= atom_count:
            continue
        function = int(fields[atom_count])
        kind = (
            "bond" if section == "bonds"
            else "angle" if section == "angles"
            else "proper" if function == 3
            else "improper" if function == 4
            else "unsupported"
        )
        parameters = tuple(float(value) for value in fields[atom_count + 1 :])
        signature = _interaction_signature(
            kind,
            tuple(int(value) for value in fields[:atom_count]),
            function,
            parameters,
        )
        actual[signature] += 1
        actual_counts[kind] += 1
        if kind == "bond":
            topology_bonds.add(tuple(sorted((int(fields[0]), int(fields[1])))))

    if not atoms:
        return {
            "topology": str(topology_path),
            "accepted": True,
            "not_applicable": True,
            "reason": "topology_file_contains_no_moleculetype_atoms",
            "expected_counts": {},
            "actual_counts": dict(actual_counts),
            "mismatches": [],
        }

    expansion = _expand_explicit_rtp_expectations(
        topology_path, rtp_path, atoms=atoms
    )
    expected = expansion["expected"]
    expected_counts = expansion["expected_counts"]
    construction_errors = expansion["construction_errors"]

    allowed_non_rtp = allowed_non_rtp or Counter()
    missing = expected - actual
    extra_before_allowance = actual - expected
    extra = extra_before_allowance - allowed_non_rtp
    unused_allowance = allowed_non_rtp - extra_before_allowance
    mismatches = construction_errors[:]
    for classification, rows in (("missing", missing), ("extra", extra)):
        for signature, count in rows.items():
            atom_indices, function, parameters = signature
            mismatches.append(
                {
                    "topology": str(topology_path),
                    "reason": f"{classification}_explicit_rtp_interaction",
                    "atom_indices": list(atom_indices),
                    "function": function,
                    "parameters": list(parameters),
                    "count": count,
                }
            )

    # LigParGen uses gen-pairs=yes with nrexcl=3. Its [ pairs ] section is the
    # unique set of atom pairs separated by exactly three graph edges. Verify
    # that pdb2gmx regenerated precisely that set for the extended polymer.
    adjacency: dict[int, set[int]] = {row["index"]: set() for row in atoms}
    for left, right in topology_bonds:
        adjacency[left].add(right)
        adjacency[right].add(left)
    expected_pairs: Counter[tuple[int, int]] = Counter()
    for start in adjacency:
        distance = {start: 0}
        queue = [start]
        for current in queue:
            if distance[current] == 3:
                continue
            for neighbor in adjacency[current]:
                if neighbor not in distance:
                    distance[neighbor] = distance[current] + 1
                    queue.append(neighbor)
        for end, separation in distance.items():
            if separation == 3 and start < end:
                expected_pairs[(start, end)] += 1
    missing_pairs = expected_pairs - actual_pairs
    extra_pairs = actual_pairs - expected_pairs
    for classification, rows in (("missing", missing_pairs), ("extra", extra_pairs)):
        for atom_indices, count in rows.items():
            mismatches.append(
                {
                    "topology": str(topology_path),
                    "reason": f"{classification}_ligpargen_one_four_pair",
                    "atom_indices": list(atom_indices),
                    "count": count,
                }
            )
    return {
        "topology": str(topology_path),
        "accepted": not mismatches,
        "not_applicable": False,
        "expected_counts": dict(expected_counts),
        "actual_counts": dict(actual_counts),
        "missing_count": sum(missing.values()),
        "extra_count": sum(extra.values()),
        "allowed_non_rtp_count": sum(allowed_non_rtp.values()),
        "unused_allowed_non_rtp_count": sum(unused_allowance.values()),
        "expected_pair_count": sum(expected_pairs.values()),
        "actual_pair_count": sum(actual_pairs.values()),
        "missing_pair_count": sum(missing_pairs.values()),
        "extra_pair_count": sum(extra_pairs.values()),
        "pair_policy": "LigParGen gen-pairs=yes; unique graph separation 3",
        "construction_error_count": len(construction_errors),
        "raw_rtp_declaration_count": expansion["raw_declaration_count"],
        "duplicate_rtp_declaration_count": sum(
            max(0, int(row["declaration_count"]) - 1)
            for row in expansion["overlaps"]
        ),
        "state_specific_precedence_selection_count": len(
            expansion["precedence_selections"]
        ),
        "state_incompatible_cross_residue_declaration_count": len(
            expansion["state_incompatible_cross_residue_declarations"]
        ),
        "state_incompatible_cross_residue_declarations": expansion[
            "state_incompatible_cross_residue_declarations"
        ],
        "mismatches": mismatches,
    }


def generate_ligpargen_full_package(
    package_dir: Path,
    *,
    ligpargen_command: str | None = None,
    bossdir: str | None = None,
    charge_model: str = "CM1A-LBCC",
    max_atoms: int = 200,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    force_field_backend: str = "ligpargen-full",
) -> dict[str, Any]:
    """Generate a force field from one coherent current-academic-OPLS backend."""
    package_dir = package_dir.resolve()
    if force_field_backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        raise ValueError(f"Unsupported force-field backend: {force_field_backend}")
    if force_field_backend == "boss-direct":
        charge_model = "RESP-required"
    elif charge_model not in {"CM1A", "CM1A-LBCC"}:
        raise ValueError(f"Unsupported LigParGen charge model: {charge_model}")
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    if normalized.get("polymer_mode") == "crosslinked_polymer":
        # Import lazily so the crosslinked implementation can reuse the strict
        # ordinary-backend parsing and projection primitives without a module
        # initialization cycle.
        from .ligpargen_full_crosslinked import (
            generate_crosslinked_ligpargen_full_package,
        )

        return generate_crosslinked_ligpargen_full_package(
            package_dir,
            ligpargen_command=ligpargen_command,
            bossdir=bossdir,
            charge_model=charge_model,
            max_atoms=max_atoms,
            runner=runner,
            force_field_backend=force_field_backend,
        )
    if normalized.get("polymer_mode") != "ordinary_polymer":
        raise ValueError(
            "Current-academic-OPLS backend requires ordinary_polymer or "
            "crosslinked_polymer mode"
        )
    if len(normalized.get("ordered_CU", [])) != 1:
        return _generate_multicu_ligpargen_full_package(
            package_dir,
            ligpargen_command=ligpargen_command,
            bossdir=bossdir,
            charge_model=charge_model,
            max_atoms=max_atoms,
            runner=runner,
            force_field_backend=force_field_backend,
        )
    compatibility_model, compatibility_graph_path, compatibility_provenance_path = (
        _model_paths(package_dir)
    )
    model, graph_path, provenance_path, parameterization_model_audit = (
        _write_five_cru_parameterization_model(package_dir)
    )
    graph = read_json(graph_path)
    provenance = _read_csv(provenance_path)
    all_names = [str(row["mol2_name"]) for row in graph["nodes"]]
    molecule, source_to_local, model_audit = build_local_model(
        graph, all_names, radius=1, max_atoms=max_atoms
    )
    if not model_audit["covers_complete_source_model"] or model_audit["cap_atom_count"]:
        raise ValueError("Academic OPLS backend requires an uncapped complete neighborhood model")

    root = package_dir / backend_root_name(force_field_backend)
    work = root / "complete_neighborhood"
    work.mkdir(parents=True, exist_ok=True)
    name = "xpoly_full"
    target_charge = int(
        sum(int(row["net_charge"]) for row in normalized["ordered_CU"]) * 5
    )
    assignment = parameterize_opls_fragment(
        molecule,
        work,
        run_name=name,
        backend=force_field_backend,
        target_charge=target_charge,
        bossdir=bossdir,
        charge_model=charge_model,
        ligpargen_command=ligpargen_command,
        runner=runner,
    )
    command = assignment["command"]
    parsed = assignment["parsed"]
    if parsed["defaults"] != DEFAULTS_REQUIRED:
        raise ValueError(f"OPLS defaults mismatch: {parsed['defaults']}")
    lig_to_local = assignment["backend_to_local"]
    local_to_source = {local: source for source, local in source_to_local.items()}
    lig_to_source = {lig: local_to_source[local] for lig, local in lig_to_local.items()}
    provenance_by_source = {row["mol2_name"]: row for row in provenance}

    # Give every projected atom a stable, context-specific bonded type. This
    # preserves LigParGen's explicit terms without ambiguous coarse-class reuse.
    all_atom_records = []
    state_rows: dict[str, list[dict[str, Any]]] = defaultdict(list)
    representative_residue_by_state = {
        "CU0_START": 1,
        "CU0_NORMAL": 3,
        "CU0_END": 5,
    }
    for atom in parsed["atoms"]:
        source = lig_to_source[atom["index"]]
        p = provenance_by_source[source]
        cu_index = int(str(p["instance_id"]).split("_CU", 1)[1].split("_", 1)[0])
        state = _state_from_provenance(p, cu_index)
        final_type = f"{backend_type_prefix(force_field_backend)}{atom['index'] + 1:04d}"
        record = {
            **atom,
            "source_atom": source,
            "state": state,
            "residue_index": int(p["residue_index"]),
            "rtp_atom_name": p["local_atom_name"],
            "atom_order": p["atom_index"],
            "ligpargen_type": atom["type"],
            "final_type": final_type,
        }
        all_atom_records.append(record)
        if int(record["residue_index"]) == representative_residue_by_state[state]:
            state_rows[state].append(record)

    atom_records = [
        row
        for row in all_atom_records
        if int(row["residue_index"])
        == representative_residue_by_state[row["state"]]
    ]
    missing_states = sorted(set(representative_residue_by_state) - set(state_rows))
    if missing_states:
        raise ValueError(
            f"Five-CRU LigParGen model lacks representative states: {missing_states}"
        )

    # Close each residue to its declared integer charge. This is required when
    # the trimer's raw CM1A(-LBCC) charges are reused in a long chain.
    charge_audit = []
    target_by_state = {f"CU{index}_{role}": float(row["net_charge"]) for index, row in enumerate(normalized["ordered_CU"]) for role in ("START", "NORMAL", "END")}
    for state, rows in state_rows.items():
        raw = sum(row["charge"] for row in rows)
        target = target_by_state[state]
        adjustment = (target - raw) / len(rows)
        for row in rows:
            row["raw_charge"] = row["charge"]
            row["charge"] += adjustment
        quantization = _quantize_residue_charges_for_gromacs(rows, target)
        charge_audit.append({"state": state, "raw_charge": raw, "target_charge": target, "total_adjustment": target - raw, "per_atom_adjustment": adjustment, "final_charge": sum(row["charge"] for row in rows), "gromacs_serialization_closure": quantization})

    projected_interactions, interaction_projection_rows = (
        _project_explicit_rtp_interactions(
            parsed=parsed,
            atom_records=all_atom_records,
            graph=graph,
            lig_to_source=lig_to_source,
            representative_residue_by_state=representative_residue_by_state,
        )
    )

    generated_root = package_dir / "generated_forcefield"
    ff_dir = generated_root / backend_forcefield_name(force_field_backend)
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    ff_audit = _write_minimal_forcefield(
        ff_dir,
        parsed=parsed,
        atom_records=atom_records,
        projected_interactions=projected_interactions,
        state_rows=state_rows,
        force_field_backend=force_field_backend,
    )

    # Compatibility records for PolyConf geometry construction. Their source
    # is explicit and is never represented as QM RESP.
    compat = package_dir / "cu_state_resp_models"
    compat.mkdir(parents=True, exist_ok=True)
    compat_model = f"{backend_root_name(force_field_backend)}_ordinary_model"
    compatibility_graph = read_json(compatibility_graph_path)
    compatibility_names = [
        str(row["mol2_name"]) for row in compatibility_graph["nodes"]
    ]
    compatibility_molecule, _mapping, compatibility_extraction_audit = (
        build_local_model(
            compatibility_graph,
            compatibility_names,
            radius=1,
            max_atoms=max_atoms,
        )
    )
    shutil.copy2(
        compatibility_provenance_path,
        compat / f"{compat_model}_atom_provenance.csv",
    )
    shutil.copy2(
        compatibility_graph_path,
        compat / f"{compat_model}_graph.json",
    )
    _write_xyz(compat / f"{compat_model}_optfreq.xyz", compatibility_molecule)
    charge_rows = []
    charge_source = (
        "boss_typeqlj_no_qm_placeholder_requires_resp"
        if force_field_backend == "boss-direct"
        else "ligpargen_"
        + charge_model.lower().replace("-", "_")
        + "_residue_charge_closure"
    )
    for row in atom_records:
        charge_rows.append({"model_id": compat_model, "target_state": row["state"], "rtp_atom_name": row["rtp_atom_name"], "atom_id": provenance_by_source[row["source_atom"]]["atom_id"], "element": row["element"], "project_role": "retained", "rtp_charge_3dp": f"{row['charge']:.8f}", "raw_orca_resp_charge": "", "constrained_resp_charge": f"{row['charge']:.8f}", "charge_source": charge_source})
    resp_table_path = package_dir / "cu_state_residue_charge_table.csv"
    resp_audit_path = package_dir / "cu_state_resp_fit_audit.json"
    existing_resp_audit = (
        read_json(resp_audit_path) if resp_audit_path.is_file() else {}
    )
    preserve_executed_resp = (
        resp_table_path.is_file()
        and existing_resp_audit.get("phase") == "cu_state_qm_resp"
        and existing_resp_audit.get("success") is True
        and existing_resp_audit.get("production_ready") is True
        and existing_resp_audit.get("execute") is True
    )
    if not preserve_executed_resp:
        write_csv_rows(resp_table_path, charge_rows)
        compatibility_audit = {
            "created_at": utc_timestamp(),
            "success": True,
            "production_ready": force_field_backend == "ligpargen-full",
            "backend": force_field_backend,
            "charge_method": charge_model,
            "qm_resp_performed": False,
            "forcefield_dir": str(ff_dir),
            "geometry_model": compat_model,
        }
        write_json(resp_audit_path, compatibility_audit)
    write_csv_rows(root / "atom_projection.csv", atom_records)
    write_csv_rows(root / "residue_charge_closure.csv", charge_audit)
    write_csv_rows(
        root / "explicit_rtp_interaction_projection.csv",
        interaction_projection_rows,
        fieldnames=[
            "kind",
            "source_ordinal",
            "source_ordinals",
            "consensus_occurrence_count",
            "source_ligpargen_indices_zero_based",
            "source_atoms",
            "owner_residue_index",
            "owner_state",
            "rtp_atom_refs",
            "function",
            "parameters",
            "parameter_source",
            "assignment",
        ],
    )
    comparison_rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv") if (package_dir / "cu_state_projected_atom_types.csv").is_file() else []
    projected_counts = {
        kind: sum(
            len(by_kind[kind]) for by_kind in projected_interactions.values()
        )
        for kind in _EXPECTED_LIGPARGEN_FUNCTIONS
    }
    complete_source_counts = {
        "bond": len(parsed["bond_terms"]),
        "angle": len(parsed["angles"]),
        "proper": len(parsed["propers"]),
        "improper": len(parsed["impropers"]),
    }
    source_counts = {
        kind: sum(row["kind"] == kind for row in interaction_projection_rows)
        for kind in _EXPECTED_LIGPARGEN_FUNCTIONS
    }
    consensus_source_occurrence_counts = {
        kind: sum(
            int(row["consensus_occurrence_count"])
            for row in interaction_projection_rows
            if row["kind"] == kind
        )
        for kind in _EXPECTED_LIGPARGEN_FUNCTIONS
    }
    projection_gate = {
        "accepted": (
            projected_counts == source_counts
            and consensus_source_occurrence_counts == complete_source_counts
        ),
        "source_counts": source_counts,
        "projected_counts": projected_counts,
        "complete_five_cru_source_counts": complete_source_counts,
        "consensus_source_occurrence_counts": (
            consensus_source_occurrence_counts
        ),
        "storage": "explicit_numerical_rtp_entries",
        "audit": str(root / "explicit_rtp_interaction_projection.csv"),
    }
    if not projection_gate["accepted"]:
        raise AssertionError(
            f"LigParGen/RTP interaction projection mismatch: {projection_gate}"
        )
    audit = {"created_at": utc_timestamp(), "success": True, "production_ready": force_field_backend == "ligpargen-full", "backend": force_field_backend, "scope": "ordinary_polymer_five_cru_internal_normal_neighborhood", "charge_model": (charge_model if force_field_backend == "ligpargen-full" else "RESP required; BOSS charge generation disabled"), "parameter_source": backend_parameter_source(force_field_backend), "foyer_used_for_parameterization": False, "stock_gromacs_parameters_used": False, "qm_resp_performed": False, "runtime_ligpargen_dependency": force_field_backend == "ligpargen-full", "source_isolation_gate": {"accepted": True, "consumed_parameter_sources": [backend_parameter_source(force_field_backend)], "forbidden_consumed_sources": ([] if force_field_backend == "ligpargen-full" else ["LigParGen executable", "LigParGen Python package"]), "foyer_comparison_rows_available": len(comparison_rows), "comparison_data_consumed": False}, "command": command, "model": model_audit, "parameterization_model": parameterization_model_audit, "compatibility_geometry_model": {"model": compatibility_model, "source_model": compatibility_model, "extraction": compatibility_extraction_audit}, "forcefield_dir": str(ff_dir), "atom_count": len(atom_records), "bond_count": projected_counts["bond"], "angle_count": projected_counts["angle"], "proper_count": projected_counts["proper"], "improper_count": projected_counts["improper"], "pair_count": len(parsed["pairs"]), "projected_atom_count": len(atom_records), "complete_source_atom_count": len(all_atom_records), "complete_source_bond_count": len(parsed["bond_terms"]), "complete_source_angle_count": len(parsed["angles"]), "complete_source_proper_count": len(parsed["propers"]), "complete_source_improper_count": len(parsed["impropers"]), "complete_source_pair_count": len(parsed["pairs"]), "rtp_explicit_parameter_projection_gate": projection_gate, "charge_closure": charge_audit, "forcefield": ff_audit, "caveat": "Source coherence does not by itself validate every novel torsion against QM or experiment."}
    write_json(root / f"{backend_root_name(force_field_backend)}_audit.json", audit)
    write_json(
        package_dir / "cu_state_bonded_coverage.json",
        {
            "created_at": utc_timestamp(),
            "phase": f"{backend_root_name(force_field_backend)}_bonded_parameter_coverage",
            "accepted": True,
            "backend": force_field_backend,
            "parameter_source": backend_parameter_source(force_field_backend),
            "unique_requirement_count": (
                sum(source_counts.values())
            ),
            "unresolved_unique_requirement_count": 0,
            "unresolved_requirements": [],
            "source_isolation_gate": audit["source_isolation_gate"],
        },
    )
    return audit


def _select_resp_projection_forcefield(
    package_dir: Path, force_field_backend: str, full_audit: dict[str, Any]
) -> tuple[Path, list[Path]]:
    """Use the force field named by this run's parameterization audit."""

    generated_root = package_dir / "generated_forcefield"
    declared = str(full_audit.get("forcefield_dir") or "")
    selected_name = Path(declared).name if declared else ""
    if not selected_name:
        candidates = sorted(path for path in generated_root.glob("*.ff") if path.is_dir())
        if len(candidates) == 1:
            return candidates[0], []
        raise ValueError(
            "RESP projection requires an audited force-field directory when "
            f"the package has {len(candidates)} candidates"
        )
    if not selected_name.endswith(".ff"):
        raise ValueError("RESP projection audit has an invalid force-field directory")
    ff_dir = generated_root / selected_name
    if not ff_dir.is_dir():
        raise FileNotFoundError(f"Audited RESP projection force field is missing: {ff_dir}")

    extras = sorted(path for path in generated_root.glob("*.ff") if path != ff_dir)
    if extras:
        source_path = package_dir / "uncrosslinked_chain_source/source.json"
        source = read_json(source_path) if source_path.is_file() else {}
        prior_name = source.get("active_forcefield")
        if (
            selected_name != backend_forcefield_name(force_field_backend)
            or len(extras) != 1
            or extras[0].name != prior_name
        ):
            raise ValueError(
                "RESP projection found unrecognized extra force-field directories: "
                f"{[path.name for path in extras]}"
            )
    return ff_dir, extras


def apply_resp_charges_to_ligpargen_full_package(
    package_dir: Path,
) -> dict[str, Any]:
    """Replace only RTP charges while retaining all selected OPLS parameters."""
    package_dir = package_dir.resolve()
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    force_field_backend = normalized.get("force_field_backend", "ligpargen-full")
    if force_field_backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        raise ValueError(
            "RESP projection applies only to ligpargen-full or boss-direct packages"
        )
    backend_root = package_dir / backend_root_name(force_field_backend)
    resp_audit = read_json(package_dir / "cu_state_resp_fit_audit.json")
    if not resp_audit.get("production_ready"):
        raise ValueError("Constrained CU/state RESP is not production-ready")
    native_execution = bool(
        resp_audit.get("phase") == "cu_state_qm_resp"
        and resp_audit.get("execute") is True
    )
    validated_reuse = bool(
        resp_audit.get("phase") == "cu_state_reused_qm_resp"
        and resp_audit.get("validated_source_execution_reuse") is True
    )
    if not (native_execution or validated_reuse):
        raise ValueError(
            "Compatibility placeholder charges are not executed CU/state RESP; "
            "run the QM RESP stage or an audited source-atom RESP migration "
            "before selecting the RESP charge source"
        )
    full_audit_path = (
        backend_root / f"{backend_root_name(force_field_backend)}_audit.json"
    )
    full_audit = read_json(full_audit_path)
    ff_dir, prior_forcefields = _select_resp_projection_forcefield(
        package_dir, force_field_backend, full_audit
    )
    rtp_path = ff_dir / "aminoacids.rtp"
    charge_rows = _read_csv(package_dir / "cu_state_residue_charge_table.csv")
    invalid_sources = sorted(
        {
            row.get("charge_source", "")
            for row in charge_rows
            if row.get("charge_source", "").startswith("ligpargen_")
        }
    )
    if invalid_sources:
        raise ValueError(
            "LigParGen compatibility charges cannot be relabeled as constrained "
            f"RESP: {invalid_sources}"
        )
    charge_name_overrides: dict[tuple[str, str], str] = {}
    crosslinked_projection_path = backend_root / "crosslinked_atom_projection.csv"
    if crosslinked_projection_path.is_file():
        for row in _read_csv(crosslinked_projection_path):
            key = (str(row["state"]), str(row["context_local_atom_name"]))
            target = str(row["rtp_atom_name"])
            prior = charge_name_overrides.setdefault(key, target)
            if prior != target:
                raise ValueError(
                    "Conflicting canonical RTP names in LigParGen atom "
                    f"projection for {key}: {prior} != {target}"
                )
    charges: dict[tuple[str, str], float] = {}
    renamed_charge_rows: list[dict[str, str]] = []
    for row in charge_rows:
        state = str(row["target_state"])
        source_name = str(row["rtp_atom_name"])
        target_name = charge_name_overrides.get((state, source_name), source_name)
        key = (state, target_name)
        if key in charges:
            raise ValueError(
                "Multiple RESP charge rows map to canonical RTP atom "
                f"{state}:{target_name}"
            )
        charges[key] = float(row["rtp_charge_3dp"])
        if target_name != source_name:
            renamed_charge_rows.append(
                {
                    "state": state,
                    "source_atom_name": source_name,
                    "canonical_rtp_atom_name": target_name,
                }
            )
    target_by_state = {
        f"CU{int(row['index'])}_{role}": float(row["net_charge"])
        for row in normalized["ordered_CU"]
        for role in ("START", "NORMAL", "END")
    }
    physical_caps = normalized.get("physical_caps", {})
    target_by_state["CU0_START"] = target_by_state.get("CU0_START", 0.0) + float(
        physical_caps.get("starting", {}).get("formal_charge", 0)
    )
    last_cu = len(normalized["ordered_CU"]) - 1
    end_state = f"CU{last_cu}_END"
    target_by_state[end_state] = target_by_state.get(end_state, 0.0) + float(
        physical_caps.get("ending", {}).get("formal_charge", 0)
    )
    charge_records_by_state: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for (state, atom_name), charge in charges.items():
        charge_records_by_state[state].append(
            {"rtp_atom_name": atom_name, "charge": charge}
        )
    serialization_closure = []
    crosslinked_component_targets: dict[str, Any] | None = None
    crosslinked_states = sorted(
        state for state in charge_records_by_state if state.endswith("_BRANCH")
    )
    xlink_rows = charge_records_by_state.get("XLINK", [])
    if crosslinked_states or xlink_rows:
        if not crosslinked_states or not xlink_rows:
            raise ValueError(
                "Crosslinked RESP projection requires both BRANCH and XLINK states"
            )
        product_charge = float(
            normalized["charge_constraints"]["crosslinked_product_target_charge"]
        )
        xlink_raw = sum(float(row["charge"]) for row in xlink_rows)
        branch_raw = {
            state: sum(float(row["charge"]) for row in charge_records_by_state[state])
            for state in crosslinked_states
        }
        if max(branch_raw.values()) - min(branch_raw.values()) > 5.0e-5:
            raise ValueError(
                "Equivalent branch-state RESP totals disagree: "
                f"{branch_raw}"
            )
        crosslinked_model_ids = {
            str(row.get("model_id", ""))
            for row in charge_rows
            if row["target_state"] in {*crosslinked_states, "XLINK"}
            and str(row.get("model_id", ""))
        }
        crosslinked_component_targets = _crosslinked_resp_component_targets(
            package_dir,
            model_ids=crosslinked_model_ids,
            product_charge=product_charge,
        )
        rounded_product_totals = {
            state: 2.0 * total + xlink_raw
            for state, total in branch_raw.items()
        }
        if crosslinked_component_targets is None:
            invalid_products = {
                state: total
                for state, total in rounded_product_totals.items()
                if abs(total - product_charge) > 5.0e-5
            }
            if invalid_products:
                raise ValueError(
                    "Crosslinked RESP states do not satisfy "
                    "2*q(branch)+q(XLINK)="
                    f"{product_charge}: {invalid_products}; unrounded constrained "
                    "RESP evidence is unavailable"
                )
            common_branch_target = sum(branch_raw.values()) / len(branch_raw)
            xlink_target = product_charge - 2.0 * common_branch_target
            crosslinked_component_targets = {
                "component_target_source": "rounded_residue_charge_table",
                "model_id": None,
                "constraint_target_charge": product_charge,
                "raw_component_charges": {
                    "branch_a": common_branch_target,
                    "branch_b": common_branch_target,
                    "xlink": xlink_raw,
                },
                "raw_constrained_product_charge": product_charge,
                "common_branch_target_charge": common_branch_target,
                "xlink_target_charge": xlink_target,
            }
        else:
            common_branch_target = float(
                crosslinked_component_targets["common_branch_target_charge"]
            )
            xlink_target = float(
                crosslinked_component_targets["xlink_target_charge"]
            )
        crosslinked_component_targets["rounded_table_component_charges"] = {
            "branch_by_state": branch_raw,
            "xlink": xlink_raw,
        }
        crosslinked_component_targets["rounded_table_product_charges"] = (
            rounded_product_totals
        )
        for state in crosslinked_states:
            closure = _quantize_residue_charges_for_gromacs(
                charge_records_by_state[state], common_branch_target
            )
            serialization_closure.append(
                {
                    "state": state,
                    "constraint_group": "crosslinked_product",
                    **closure,
                }
            )
        # Couple the six-decimal targets so serialization still closes the
        # complete reacted product exactly after the branch A/B average.
        serialized_branch_target = serialization_closure[-1]["target_charge"]
        xlink_target = product_charge - 2.0 * serialized_branch_target
        closure = _quantize_residue_charges_for_gromacs(xlink_rows, xlink_target)
        serialization_closure.append(
            {
                "state": "XLINK",
                "constraint_group": "crosslinked_product",
                **closure,
            }
        )
        target_by_state.update(
            {state: serialized_branch_target for state in crosslinked_states}
        )
        target_by_state["XLINK"] = closure["target_charge"]
        crosslinked_component_targets["serialized_common_branch_target_charge"] = (
            serialized_branch_target
        )
        crosslinked_component_targets["serialized_xlink_target_charge"] = closure[
            "target_charge"
        ]
        crosslinked_component_targets["serialized_product_charge"] = (
            2.0 * serialized_branch_target + closure["target_charge"]
        )

    for state, rows in sorted(charge_records_by_state.items()):
        if state in crosslinked_states or state == "XLINK":
            for row in rows:
                charges[(state, str(row["rtp_atom_name"]))] = float(row["charge"])
            continue
        if state not in target_by_state:
            raise ValueError(f"No declared net charge for RESP state {state}")
        closure = _quantize_residue_charges_for_gromacs(
            rows, target_by_state[state]
        )
        serialization_closure.append({"state": state, **closure})
        for row in rows:
            charges[(state, str(row["rtp_atom_name"]))] = float(row["charge"])
    residue_to_state = {
        state_to_gromacs_residue(state): state
        for state, _atom in charges
    }
    output: list[str] = []
    current_state: str | None = None
    section = ""
    applied: set[tuple[str, str]] = set()
    for raw in rtp_path.read_text(encoding="utf-8").splitlines():
        stripped = raw.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            label = stripped.strip("[]").strip()
            if label in residue_to_state:
                current_state = residue_to_state[label]
                section = ""
            elif label in {"atoms", "bonds", "impropers"}:
                section = label
            else:
                section = ""
        if current_state is not None and section == "atoms" and stripped and not stripped.startswith(("[", ";")):
            fields = stripped.split()
            key = (current_state, fields[0])
            if key not in charges:
                raise ValueError(f"Missing RESP charge for {key[0]}:{key[1]}")
            raw = (
                f"    {fields[0]:<6s} {fields[1]:<14s} "
                f"{charges[key]:>11.8f}    {fields[3]}"
            )
            applied.add(key)
        output.append(raw)
    missing = sorted(set(charges) - applied)
    if missing:
        raise ValueError(f"RESP charge rows were not projected into RTP: {missing[:10]}")
    rtp_path.write_text("\n".join(output) + "\n", encoding="ascii")
    audit = {
        "created_at": utc_timestamp(),
        "success": True,
        "backend": force_field_backend,
        "charge_source": "xpoly_constrained_resp",
        "charge_row_count": len(applied),
        "forcefield_dir": str(ff_dir),
        "prior_forcefields_pending_publication": [
            path.name for path in prior_forcefields
        ],
        "opls_parameter_domains_retained": [
            "atom_types",
            "lennard_jones",
            "bonds",
            "angles",
            "proper_dihedrals",
            "improper_dihedrals",
            "combination_rule",
            "one_four_scaling",
        ],
        "non_charge_opls_rows_modified": 0,
        "canonical_atom_name_projection": {
            "source": (
                str(crosslinked_projection_path)
                if crosslinked_projection_path.is_file()
                else None
            ),
            "renamed_charge_row_count": len(renamed_charge_rows),
            "renamed_charge_rows": renamed_charge_rows,
        },
        "gromacs_serialization_charge_closure": serialization_closure,
        "crosslinked_resp_component_targets": crosslinked_component_targets,
        "classification": (
            f"{backend_root_name(force_field_backend)}_parameters_with_"
            "xpoly_constrained_resp"
        ),
    }
    projection_audit_path = backend_root / "resp_charge_projection_audit.json"
    write_json(projection_audit_path, audit)
    full_audit["active_charge_source"] = "xpoly_constrained_resp"
    full_audit["qm_resp_performed"] = True
    full_audit["production_ready"] = True
    full_audit["charge_projection_audit"] = str(projection_audit_path)
    full_audit["source_isolation_gate"]["consumed_parameter_sources"] = [
        backend_parameter_source(force_field_backend),
        "CrossParGen constrained RESP charges",
    ]
    write_json(full_audit_path, full_audit)
    return audit
