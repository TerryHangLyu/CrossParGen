from __future__ import annotations

import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from itertools import permutations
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
from .cu_state_forcefield import (
    _write_port_and_specbond_audits,
    state_to_gromacs_residue,
)
from .ligpargen_full import (
    _EXPECTED_LIGPARGEN_FUNCTIONS,
    _canonical_interaction_atom_refs,
    _format_values,
    _quantize_residue_charges_for_gromacs,
    _read_csv,
)
from .ligpargen_junction_audit import (
    map_ligpargen_to_molecule,
    parse_ligpargen_itp,
)
from .ligpargen_provisional import (
    DEFAULTS_REQUIRED,
    _resolve_bossdir,
    _resolve_executable,
    build_local_model,
)
from .opls_counterions import (
    ensure_boss51_counterion_forcefield,
    normalize_counterion_species,
    resolve_counterion_species,
)


_INSTANCE_R = re.compile(r"^(?:(?P<chain>[AB])_)?R(?P<repeat>\d+)_CU(?P<cu>\d+)")
_INSTANCE_P = re.compile(r"^P(?P<position>\d+)_CU(?P<cu>\d+)")


def _graph_path(package_dir: Path, model: str) -> Path:
    return package_dir / "cru_neighborhood_typing" / f"{model}_graph.json"


def _provenance_path(package_dir: Path, model: str) -> Path:
    return package_dir / "cru_neighborhood_typing" / f"{model}_atom_provenance.csv"


def _logical_position(
    node: dict[str, Any], *, component_count: int
) -> tuple[str, int] | None:
    component = str(node.get("component_id", ""))
    if component == "crosslinker":
        return None
    instance = str(node.get("instance_id", ""))
    if component == "starting_cap":
        return "P", 0
    if component == "ending_cap":
        residue_index = int(node.get("residue_index", 1))
        return "P", max(0, residue_index - 1)
    match = _INSTANCE_P.match(instance)
    if match:
        return "P", int(match.group("position"))
    match = _INSTANCE_R.match(instance)
    if match:
        chain = match.group("chain") or "P"
        return (
            chain,
            int(match.group("repeat")) * component_count + int(match.group("cu")),
        )
    raise ValueError(f"Cannot derive a logical CU position from {instance!r}")


def _state_for_node(
    node: dict[str, Any], *, model: str, component_count: int
) -> str:
    component = str(node.get("component_id", ""))
    if component == "crosslinker":
        return "XLINK"
    if component == "starting_cap":
        return "CU0_START"
    if component == "ending_cap":
        return f"CU{component_count - 1}_END"
    if component == "branching_residue":
        match = re.search(r"_CU(\d+)_BR", str(node.get("instance_id", "")))
        if match is None:
            raise ValueError(f"Cannot identify branch CU for {node.get('instance_id')}")
        return f"CU{int(match.group(1))}_BRANCH"
    if not component.startswith("CU"):
        raise ValueError(f"Unsupported component in LigParGen model: {component!r}")
    cu_index = int(component[2:])
    if model.startswith("branch_context_"):
        return f"CU{cu_index}_NORMAL"
    role = str(node.get("project_role", "")).lower()
    residue_state = str(node.get("residue_state", ""))
    if (role in {"start", "starting"} or residue_state.endswith("_CRU_START")) and cu_index == 0:
        return "CU0_START"
    if (role in {"end", "ending"} or residue_state.endswith("_CRU_END")) and cu_index == component_count - 1:
        return f"CU{cu_index}_END"
    return f"CU{cu_index}_NORMAL"


def _descriptor_map(
    graph: dict[str, Any],
    *,
    model: str,
    component_count: int,
    canonical_rtp_names: dict[tuple[str, str, str], str] | None = None,
) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for node in graph["nodes"]:
        source = str(node["mol2_name"])
        state = _state_for_node(node, model=model, component_count=component_count)
        component = str(node.get("component_id", ""))
        atom_id = str(node.get("atom_id", ""))
        instance = str(node.get("instance_id", ""))
        prefix = f"{instance}_"
        component_atom_id = (
            atom_id[len(prefix) :] if instance and atom_id.startswith(prefix) else atom_id
        )
        canonical_key = (state, component, component_atom_id)
        local_atom_name = str(node["local_atom_name"])
        if canonical_rtp_names is not None:
            local_atom_name = canonical_rtp_names.get(
                canonical_key, local_atom_name
            )
        result[source] = {
            "state": state,
            "local_atom_name": local_atom_name,
            "context_local_atom_name": str(node["local_atom_name"]),
            "component_atom_id": component_atom_id,
            "atom_index": int(node["atom_index"]),
            "position": _logical_position(node, component_count=component_count),
            "component_id": component,
        }
    return result


def _normal_normal_context_audit(
    package_dir: Path,
    projection: list[dict[str, str]],
    *,
    component_count: int,
    ordered_multiblock: bool,
) -> dict[str, Any]:
    """Prove that repeatable NORMAL states have a real internal interface."""

    ordinary_rows = [
        row
        for row in projection
        if str(row["target_state"]).endswith("_NORMAL")
        and str(row["source_model"]).startswith("ordinary_cru_neighborhood")
    ]
    models = sorted({str(row["source_model"]) for row in ordinary_rows})
    interfaces: list[dict[str, Any]] = []
    projected_residue_indices: set[int] = set()
    internal_projection_failures: list[dict[str, Any]] = []
    for model in models:
        graph = read_json(_graph_path(package_dir, model))
        nodes = {str(row["mol2_name"]): row for row in graph["nodes"]}
        descriptors = _descriptor_map(
            graph,
            model=model,
            component_count=component_count,
        )
        model_rows = [row for row in ordinary_rows if row["source_model"] == model]
        selected_residues = {
            int(nodes[str(row["source_atom"])]["residue_index"])
            for row in model_rows
        }
        projected_residue_indices.update(selected_residues)
        normal_residues = sorted(
            {
                int(node["residue_index"])
                for source, node in nodes.items()
                if str(descriptors[source]["state"]).endswith("_NORMAL")
            }
        )
        if not ordered_multiblock:
            for residue_index in sorted(selected_residues):
                if not (
                    any(value < residue_index for value in normal_residues)
                    and any(value > residue_index for value in normal_residues)
                ):
                    internal_projection_failures.append(
                        {
                            "model": model,
                            "projected_residue_index": residue_index,
                            "normal_residue_indices": normal_residues,
                            "reason": "projected_normal_is_not_bracketed_by_normal_residues",
                        }
                    )
        for edge in graph["edges"]:
            left = str(edge["a"])
            right = str(edge["b"])
            left_node = nodes[left]
            right_node = nodes[right]
            left_descriptor = descriptors[left]
            right_descriptor = descriptors[right]
            if not (
                str(left_descriptor["state"]).endswith("_NORMAL")
                and str(right_descriptor["state"]).endswith("_NORMAL")
            ):
                continue
            left_residue = int(left_node["residue_index"])
            right_residue = int(right_node["residue_index"])
            if left_residue == right_residue:
                continue
            interfaces.append(
                {
                    "model": model,
                    "left_atom": left,
                    "right_atom": right,
                    "left_state": left_descriptor["state"],
                    "right_state": right_descriptor["state"],
                    "left_residue_index": left_residue,
                    "right_residue_index": right_residue,
                }
            )
    accepted = bool(ordinary_rows and interfaces) and not internal_projection_failures
    return {
        "phase": "crosslinked_normal_normal_parameterization_context",
        "accepted": accepted,
        "ordered_multiblock": ordered_multiblock,
        "ordinary_source_models": models,
        "projected_normal_atom_count": len(ordinary_rows),
        "projected_normal_residue_indices": sorted(projected_residue_indices),
        "normal_normal_cross_residue_interface_count": len(interfaces),
        "normal_normal_cross_residue_interfaces": interfaces,
        "internal_projection_failures": internal_projection_failures,
    }


def _normal_normal_interaction_closure_audit(
    interactions: list[dict[str, Any]],
) -> dict[str, Any]:
    """Require the reusable NORMAL interface to carry its bonded shell."""

    rows = [
        row
        for row in interactions
        if row.get("storage") == "explicit_numerical_rtp_entry"
        and str(row.get("owner_state", "")).endswith("_NORMAL")
        and any(
            str(ref).startswith(("+", "-"))
            for ref in row.get("atom_refs", ())
        )
    ]
    counts = Counter(str(row["kind"]) for row in rows)
    required = ("bond", "angle", "proper")
    missing = [kind for kind in required if counts[kind] == 0]
    return {
        "phase": "crosslinked_normal_normal_interaction_closure",
        "accepted": not missing,
        "required_interaction_kinds": list(required),
        "optional_interaction_kinds": ["improper"],
        "interaction_counts": {
            kind: counts[kind]
            for kind in ("bond", "angle", "proper", "improper")
        },
        "missing_required_interaction_kinds": missing,
        "one_four_policy": (
            "gen-pairs=yes with nrexcl=3; every accepted cross-residue proper "
            "defines its graph-distance-three 1-4 pair, verified by the strict "
            "topology equivalence gate"
        ),
    }


def _canonical_rtp_name_registry(
    package_dir: Path,
    projection: list[dict[str, str]],
    *,
    component_count: int,
) -> dict[tuple[str, str, str], str]:
    """Map context-local graph names onto each target state's RTP namespace."""

    graphs: dict[str, dict[str, dict[str, Any]]] = {}
    registry: dict[tuple[str, str, str], str] = {}
    for row in projection:
        model = str(row["source_model"])
        if model not in graphs:
            graph = read_json(_graph_path(package_dir, model))
            graphs[model] = {
                str(node["mol2_name"]): node for node in graph["nodes"]
            }
        source = str(row["source_atom"])
        if source not in graphs[model]:
            raise ValueError(
                f"Projected atom {source} is absent from source model {model}"
            )
        node = graphs[model][source]
        state = str(row["target_state"])
        inferred_state = _state_for_node(
            node, model=model, component_count=component_count
        )
        if inferred_state != state:
            raise ValueError(
                f"Projected state mismatch for {model}:{source}: "
                f"{state} != {inferred_state}"
            )
        component = str(node.get("component_id", ""))
        atom_id = str(node.get("atom_id", ""))
        instance = str(node.get("instance_id", ""))
        prefix = f"{instance}_"
        component_atom_id = (
            atom_id[len(prefix) :] if instance and atom_id.startswith(prefix) else atom_id
        )
        key = (state, component, component_atom_id)
        rtp_name = str(row["rtp_atom_name"])
        prior = registry.setdefault(key, rtp_name)
        if prior != rtp_name:
            raise ValueError(
                "One target-state atom identity maps to conflicting RTP names: "
                f"{key}: {prior} != {rtp_name}"
            )
    # A residue before a reactive CU cannot condition its +next atom references
    # on whether that next CU will later be renamed to a BRANCH state.  Give
    # chemically corresponding atoms in NORMAL and BRANCH states the same RTP
    # atom name.  Branch-only atoms retain their own names.
    for key in list(registry):
        state, component, component_atom_id = key
        if not state.endswith("_BRANCH") or component != "branching_residue":
            continue
        cu_index = int(state[2:].split("_", 1)[0])
        normal_identity = (
            component_atom_id[3:]
            if component_atom_id.startswith("BR_")
            else component_atom_id
        )
        normal_key = (f"CU{cu_index}_NORMAL", f"CU{cu_index}", normal_identity)
        if normal_key in registry:
            registry[key] = registry[normal_key]
    return registry


def _adjacency(graph: dict[str, Any]) -> dict[str, set[str]]:
    result = {str(row["mol2_name"]): set() for row in graph["nodes"]}
    for edge in graph["edges"]:
        left, right = str(edge["a"]), str(edge["b"])
        result[left].add(right)
        result[right].add(left)
    return result


def _improper_center(
    source_atoms: tuple[str, ...], adjacency: dict[str, set[str]]
) -> str:
    centers = [
        atom
        for atom in source_atoms
        if all(other == atom or other in adjacency[atom] for other in source_atoms)
    ]
    if len(centers) != 1:
        raise ValueError(
            f"LigParGen improper {source_atoms} has graph centers {centers}"
        )
    return centers[0]


def _is_special_interaction(descriptors: list[dict[str, Any]]) -> bool:
    states = {str(row["state"]) for row in descriptors}
    return "XLINK" in states and any(state.endswith("_BRANCH") for state in states)


def _owner_descriptor(
    kind: str,
    source_atoms: tuple[str, ...],
    descriptors: list[dict[str, Any]],
    adjacency: dict[str, set[str]],
) -> dict[str, Any] | None:
    if _is_special_interaction(descriptors):
        return None
    states = {str(row["state"]) for row in descriptors}
    if len(states) > 1:
        state_specific = [
            row
            for row in descriptors
            if str(row["state"]).endswith(("_START", "_END", "_BRANCH"))
        ]
        if state_specific:
            # A NORMAL residue cannot condition a +next/-previous RTP entry on
            # whether its neighbour is START, END, or BRANCH.  Store such an
            # interaction on the state-specific residue so chemically distinct
            # boundary parameters retain distinct RTP identities.
            preferred = (
                state_specific
                if kind == "bond"
                else [row for row in descriptors[1:3] if row in state_specific]
            )
            candidates = preferred or state_specific
            positioned = [row for row in candidates if row["position"] is not None]
            if positioned:
                return min(positioned, key=lambda row: row["position"])
    if kind == "angle":
        return descriptors[1]
    if kind == "improper":
        center = _improper_center(source_atoms, adjacency)
        return descriptors[source_atoms.index(center)]
    if states == {"XLINK"}:
        return descriptors[0] if kind == "bond" else descriptors[1]
    candidates = descriptors if kind == "bond" else descriptors[1:3]
    positioned = [row for row in candidates if row["position"] is not None]
    if len(positioned) != len(candidates):
        raise ValueError(
            f"Non-special {kind} contains an unpositioned crosslinker atom"
        )
    return min(positioned, key=lambda row: row["position"])


def _relative_atom_refs(
    owner: dict[str, Any], descriptors: list[dict[str, Any]]
) -> tuple[str, ...]:
    owner_position = owner["position"]
    if owner_position is None:
        if all(row["state"] == owner["state"] for row in descriptors):
            return tuple(str(row["local_atom_name"]) for row in descriptors)
        raise ValueError("An RTP interaction owner must have a chain position")
    owner_chain, owner_index = owner_position
    refs: list[str] = []
    for row in descriptors:
        position = row["position"]
        if position is None:
            if row["state"] == owner["state"]:
                refs.append(str(row["local_atom_name"]))
                continue
            raise ValueError("A special-bond interaction cannot be stored in RTP")
        chain, index = position
        if chain != owner_chain:
            raise ValueError("An ordinary RTP interaction spans two polymer chains")
        offset = index - owner_index
        if offset not in {-1, 0, 1}:
            raise ValueError(
                f"RTP interaction spans unsupported logical residue offset {offset}"
            )
        prefix = "-" if offset == -1 else "+" if offset == 1 else ""
        refs.append(prefix + str(row["local_atom_name"]))
    return tuple(refs)


def _normalized_parameter_record(
    *,
    kind: str,
    source_atoms: tuple[str, ...],
    descriptors: list[dict[str, Any]],
    function: int,
    parameters: tuple[float, ...],
    adjacency: dict[str, set[str]],
) -> dict[str, Any]:
    owner = _owner_descriptor(kind, source_atoms, descriptors, adjacency)
    state_atoms = tuple(
        (str(row["state"]), str(row["local_atom_name"])) for row in descriptors
    )
    if owner is None:
        if kind == "improper":
            center = _improper_center(source_atoms, adjacency)
            center_index = source_atoms.index(center)
            outer = sorted(
                state_atoms[index]
                for index in range(4)
                if index != center_index
            )
            key_atoms = (outer[0], state_atoms[center_index], outer[1], outer[2])
        else:
            key_atoms = min(state_atoms, tuple(reversed(state_atoms)))
        return {
            "storage": "exact_special_bonded_type_lookup",
            "kind": kind,
            "owner_state": None,
            "atom_refs": state_atoms,
            "key_atom_refs": key_atoms,
            "function": function,
            "parameters": parameters,
            "parameter_source": "LigParGen/BOSS",
            "source_atoms": source_atoms,
        }
    refs = _relative_atom_refs(owner, descriptors)
    canonical = _canonical_interaction_atom_refs(kind, refs)
    return {
        "storage": "explicit_numerical_rtp_entry",
        "kind": kind,
        "owner_state": str(owner["state"]),
        "atom_refs": canonical if kind == "improper" else refs,
        "key_atom_refs": canonical,
        "function": function,
        "parameters": parameters,
        "parameter_source": "LigParGen/BOSS",
        "source_atoms": source_atoms,
    }


def _project_fragment_interactions(
    *,
    parsed: dict[str, Any],
    lig_to_source: dict[int, str],
    descriptors: dict[str, dict[str, Any]],
    graph: dict[str, Any],
    target_atoms: set[str],
    valid_state_atoms: set[tuple[str, str]],
) -> list[dict[str, Any]]:
    adjacency = _adjacency(graph)
    sections = {
        "bond": "bond_terms",
        "angle": "angles",
        "proper": "propers",
        "improper": "impropers",
    }
    records: list[dict[str, Any]] = []
    for kind, section in sections.items():
        expected = _EXPECTED_LIGPARGEN_FUNCTIONS[kind]
        for term in parsed[section]:
            if int(term["function"]) != expected:
                raise ValueError(
                    f"Unexpected LigParGen {kind} function {term['function']}"
                )
            if not all(int(index) in lig_to_source for index in term["atoms"]):
                continue
            source_atoms = tuple(
                lig_to_source[int(index)] for index in term["atoms"]
            )
            if not target_atoms.intersection(source_atoms):
                continue
            rows = [descriptors[source] for source in source_atoms]
            if not all(
                (str(row["state"]), str(row["local_atom_name"]))
                in valid_state_atoms
                for row in rows
            ):
                # Capped neighborhood models contain terminal-only atoms that
                # do not exist in an interior NORMAL residue.  They provide
                # context to BOSS but must not become product parameters.
                continue
            records.append(
                _normalized_parameter_record(
                    kind=kind,
                    source_atoms=source_atoms,
                    descriptors=rows,
                    function=int(term["function"]),
                    parameters=tuple(float(value) for value in term["parameters"]),
                    adjacency=adjacency,
                )
            )
    return records


def _record_signature(record: dict[str, Any]) -> tuple[Any, ...]:
    return (
        record["storage"],
        record["kind"],
        record["owner_state"],
        tuple(tuple(value) if isinstance(value, tuple) else value for value in record["key_atom_refs"]),
        int(record["function"]),
        tuple(round(float(value), 8) for value in record["parameters"]),
    )


def _record_identity(record: dict[str, Any]) -> tuple[Any, ...]:
    return (
        record["storage"],
        record["kind"],
        record["owner_state"],
        tuple(
            tuple(value) if isinstance(value, tuple) else value
            for value in record["key_atom_refs"]
        ),
        int(record["function"]),
    )


def _parameter_disagreements(
    left: list[dict[str, Any]], right: list[dict[str, Any]]
) -> list[tuple[dict[str, Any], dict[str, Any]]] | None:
    left_by_identity = {_record_identity(row): row for row in left}
    right_by_identity = {_record_identity(row): row for row in right}
    if len(left_by_identity) != len(left) or len(right_by_identity) != len(right):
        return None
    if set(left_by_identity) != set(right_by_identity):
        return None
    return [
        (left_by_identity[key], right_by_identity[key])
        for key in sorted(left_by_identity, key=str)
        if tuple(left_by_identity[key]["parameters"])
        != tuple(right_by_identity[key]["parameters"])
    ]


def _refine_interaction_assignment(
    *,
    graph: dict[str, Any],
    descriptors: dict[str, dict[str, Any]],
    expected_record: dict[str, Any],
    valid_state_atoms: set[tuple[str, str]],
    work_root: Path,
    run_stem: str,
    executable: Path | None,
    environment: dict[str, str],
    charge_model: str,
    max_atoms: int,
    runner: Callable[..., subprocess.CompletedProcess[str]],
    force_field_backend: str = "ligpargen-full",
    bossdir: str | None = None,
    ligpargen_command: str | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Resolve one context-sensitive interaction with small bond-shell models."""
    source_atoms = tuple(str(value) for value in expected_record["source_atoms"])
    target_atoms = set(source_atoms)
    expected_identity = _record_identity(expected_record)
    attempts: list[dict[str, Any]] = []
    successes: list[dict[str, Any]] = []

    for bond_shell_depth in range(1, 8):
        work = work_root / f"bond_shell_{bond_shell_depth}"
        work.mkdir(parents=True, exist_ok=True)
        try:
            molecule, source_to_local, extraction = build_local_model(
                graph,
                source_atoms,
                radius=bond_shell_depth,
                max_atoms=max_atoms,
            )
        except ValueError as exc:
            attempts.append(
                {
                    "bond_shell_depth": bond_shell_depth,
                    "accepted": False,
                    "reason": str(exc),
                }
            )
            if "limit is" in str(exc):
                break
            continue

        run_name = f"{run_stem}_{bond_shell_depth}"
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
            attempts.append(
                {
                    "bond_shell_depth": bond_shell_depth,
                    "accepted": False,
                    "reason": f"{type(exc).__name__}: {exc}",
                    "atom_count": extraction["total_atom_count"],
                    "backend": force_field_backend,
                }
            )
            continue

        parsed = assignment["parsed"]
        if parsed["defaults"] != DEFAULTS_REQUIRED:
            raise ValueError(
                f"LigParGen OPLS defaults mismatch: {parsed['defaults']}"
            )
        lig_to_local = assignment["backend_to_local"]
        local_to_source = {
            local: source for source, local in source_to_local.items()
        }
        lig_to_source = {
            lig: local_to_source[local]
            for lig, local in lig_to_local.items()
            if local in local_to_source
        }
        parsed_atoms = {int(row["index"]): row for row in parsed["atoms"]}
        parsed_types = {str(row["type"]): row for row in parsed["atomtypes"]}
        central: list[tuple[Any, ...]] = []
        for lig_index, source in lig_to_source.items():
            if source not in target_atoms:
                continue
            atom = parsed_atoms[lig_index]
            atomtype = parsed_types[str(atom["type"])]
            descriptor = descriptors[source]
            central.append(
                (
                    str(descriptor["state"]),
                    str(descriptor["local_atom_name"]),
                    str(atomtype["class"]),
                    round(float(atomtype["sigma_nm"]), 8),
                    round(float(atomtype["epsilon_kj_mol"]), 8),
                )
            )
        if len(central) != len(target_atoms):
            raise ValueError("Interaction refinement did not map every target atom")

        projected = _project_fragment_interactions(
            parsed=parsed,
            lig_to_source=lig_to_source,
            descriptors=descriptors,
            graph=graph,
            target_atoms=target_atoms,
            valid_state_atoms=valid_state_atoms,
        )
        matches = [
            row for row in projected if _record_identity(row) == expected_identity
        ]
        if len(matches) != 1:
            attempts.append(
                {
                    "bond_shell_depth": bond_shell_depth,
                    "accepted": False,
                    "reason": (
                        "Expected interaction occurred "
                        f"{len(matches)} times in projected fragment"
                    ),
                    "atom_count": extraction["total_atom_count"],
                    "work_dir": str(work),
                }
            )
            continue

        result = {
            "bond_shell_depth": bond_shell_depth,
            "atom_signature": tuple(sorted(central)),
            "record": matches[0],
        }
        successes.append(result)
        attempts.append(
            {
                "bond_shell_depth": bond_shell_depth,
                "accepted": True,
                "atom_count": extraction["total_atom_count"],
                "formal_charge": extraction["formal_charge"],
                "parameters": list(matches[0]["parameters"]),
                "work_dir": str(work),
            }
        )
        if (
            len(successes) >= 2
            and successes[-2]["atom_signature"] == successes[-1]["atom_signature"]
            and _record_signature(successes[-2]["record"])
            == _record_signature(successes[-1]["record"])
        ):
            selected = dict(successes[-2]["record"])
            selected["overlap_validation"] = {
                "method": "interaction_centered_bond_shell_consensus",
                "bond_shell_depths": [
                    successes[-2]["bond_shell_depth"],
                    successes[-1]["bond_shell_depth"],
                ],
            }
            return selected, attempts

    raise ValueError(
        "Interaction-centered LigParGen refinement did not converge for "
        f"{expected_identity}"
    )


def _merge_consensus(
    registry: dict[tuple[Any, ...], dict[str, Any]],
    record: dict[str, Any],
    *,
    context: str,
) -> None:
    key = (
        record["storage"],
        record["kind"],
        record["owner_state"],
        tuple(record["key_atom_refs"]),
        int(record["function"]),
    )
    prior = registry.get(key)
    if prior is None:
        registry[key] = {**record, "contexts": [context]}
        return
    if tuple(prior["parameters"]) != tuple(record["parameters"]):
        raise ValueError(
            "LigParGen overlap contexts disagree for "
            f"{record['kind']} {record['key_atom_refs']}: "
            f"{prior['parameters']} != {record['parameters']}; "
            f"prior_contexts={prior['contexts']} current_context={context} "
            f"prior_state_atoms={prior.get('atom_refs')} "
            f"current_state_atoms={record.get('atom_refs')} "
            f"prior_source_atoms={prior.get('source_atoms')} "
            f"current_source_atoms={record.get('source_atoms')}"
        )
    prior["contexts"].append(context)


def _type_name(state: str, atom_name: str, *, prefix: str = "LP") -> str:
    residue = state_to_gromacs_residue(state)
    return f"{prefix}_{residue}_{atom_name}"


def _audited_prior_forcefield(
    package_dir: Path,
    *,
    force_field_backend: str,
) -> Path | None:
    """Resolve only a prior force field owned by this backend and package."""

    backend_root = package_dir / backend_root_name(force_field_backend)
    audit_path = backend_root / f"{backend_root.name}_audit.json"
    if not audit_path.is_file():
        return None
    audit = read_json(audit_path)
    raw_path = audit.get("forcefield_dir")
    if not raw_path:
        return None
    candidate = Path(str(raw_path))
    if not candidate.is_absolute():
        candidate = package_dir / candidate
    candidate = candidate.resolve()
    generated_root = (package_dir / "generated_forcefield").resolve()
    if (
        candidate.suffix != ".ff"
        or not candidate.is_dir()
        or not candidate.is_relative_to(generated_root)
    ):
        return None
    return candidate


def _write_crosslinked_forcefield(
    ff_dir: Path,
    *,
    defaults: dict[str, Any],
    state_rows: dict[str, list[dict[str, Any]]],
    interactions: list[dict[str, Any]],
    package_dir: Path,
    backend_root: Path | None = None,
    parameter_source: str = "LigParGen/BOSS",
) -> dict[str, Any]:
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    ff_dir.mkdir(parents=True, exist_ok=True)
    nonbonded = ["[ atomtypes ]", "; name bond_type mass charge ptype sigma epsilon"]
    atp: list[str] = []
    for state in sorted(state_rows):
        for row in sorted(state_rows[state], key=lambda value: int(value["atom_order"])):
            final_type = str(row["final_type"])
            nonbonded.append(
                f"{final_type:<18s} {final_type:<18s} {float(row['mass']):10.5f} "
                f"0.00000 A {float(row['sigma_nm']):14.8e} "
                f"{float(row['epsilon_kj_mol']):14.8e}"
            )
            atp.append(f"{final_type:<18s} {float(row['mass']):10.5f}")
    (ff_dir / "ffnonbonded.itp").write_text(
        "\n".join(nonbonded) + "\n", encoding="ascii"
    )
    (ff_dir / "atomtypes.atp").write_text("\n".join(atp) + "\n", encoding="ascii")

    final_type = {
        (state, str(row["rtp_atom_name"])): str(row["final_type"])
        for state, rows in state_rows.items()
        for row in rows
    }
    special = [
        row for row in interactions
        if row["storage"] == "exact_special_bonded_type_lookup"
    ]
    bonded_sections: dict[str, list[str]] = defaultdict(list)
    special_audit: list[dict[str, Any]] = []
    emitted: set[tuple[Any, ...]] = set()
    for row in special:
        types = tuple(final_type[tuple(atom)] for atom in row["atom_refs"])
        type_orders = [types]
        if row["kind"] in {"bond", "angle", "proper"}:
            type_orders.append(tuple(reversed(types)))
        elif row["kind"] == "improper":
            center = types[1]
            outer = (types[0], types[2], types[3])
            type_orders = [
                (order[0], center, order[1], order[2])
                for order in permutations(outer)
            ]
        section = {
            "bond": "bondtypes",
            "angle": "angletypes",
            "proper": "dihedraltypes",
            "improper": "dihedraltypes",
        }[str(row["kind"])]
        for order in type_orders:
            key = (section, order, int(row["function"]))
            if key in emitted:
                continue
            emitted.add(key)
            bonded_sections[section].append(
                " ".join(order)
                + f" {int(row['function'])} {_format_values(tuple(row['parameters']))}"
                + f" ; {parameter_source} exact cross-special-bond parameter"
            )
        special_audit.append(
            {
                **row,
                "atom_types": list(types),
                "emitted_lookup_row_count": len(type_orders),
            }
        )
    bonded: list[str] = [
        f"; Exact rows below are exclusively from {parameter_source} "
        "cross-special-bond contexts."
    ]
    for section in ("bondtypes", "angletypes", "dihedraltypes"):
        if bonded_sections[section]:
            bonded.extend(["", f"[ {section} ]", *bonded_sections[section]])
    (ff_dir / "ffbonded.itp").write_text("\n".join(bonded) + "\n", encoding="ascii")

    by_state: dict[str, dict[str, list[dict[str, Any]]]] = {
        state: {kind: [] for kind in _EXPECTED_LIGPARGEN_FUNCTIONS}
        for state in state_rows
    }
    for row in interactions:
        if row["storage"] == "explicit_numerical_rtp_entry":
            by_state[str(row["owner_state"])][str(row["kind"])].append(row)
    rtp = [
        "[ bondedtypes ]",
        "; bonds angles propers impropers all_dihedrals nrexcl HH14 RemoveDih",
        "     1      1       3         4             1      3    1         0",
        "",
    ]
    residue_audit: list[dict[str, Any]] = []
    labels = {
        "bond": "bonds",
        "angle": "angles",
        "proper": "dihedrals",
        "improper": "impropers",
    }
    for state in sorted(state_rows):
        rows = sorted(state_rows[state], key=lambda value: int(value["atom_order"]))
        residue = state_to_gromacs_residue(state)
        rtp.extend([f"[ {residue} ]", "", " [ atoms ]"])
        for row in rows:
            rtp.append(
                f"    {row['rtp_atom_name']:<6s} {row['final_type']:<18s} "
                f"{float(row['charge']):>11.8f}    1"
            )
        counts: dict[str, int] = {}
        for kind in ("bond", "angle", "proper", "improper"):
            entries = sorted(
                by_state[state][kind],
                key=lambda value: (tuple(value["key_atom_refs"]), value["parameters"]),
            )
            counts[kind] = len(entries)
            if not entries:
                continue
            rtp.extend(["", f" [ {labels[kind]} ]"])
            for entry in entries:
                refs = " ".join(f"{value:<6s}" for value in entry["atom_refs"])
                rtp.append(
                    f"    {refs} {_format_values(tuple(entry['parameters']))}"
                )
        rtp.append("")
        residue_audit.append(
            {
                "state": state,
                "residue": residue,
                "atom_count": len(rows),
                **{f"{kind}_count": count for kind, count in counts.items()},
                "charge": sum(float(row["charge"]) for row in rows),
            }
        )
    (ff_dir / "aminoacids.rtp").write_text("\n".join(rtp) + "\n", encoding="ascii")
    (ff_dir / "residuetypes.dat").write_text(
        "\n".join(f"{row['residue']:<8s} Protein" for row in residue_audit) + "\n",
        encoding="ascii",
    )
    for name in ("aminoacids.hdb", "aminoacids.n.tdb", "aminoacids.c.tdb"):
        (ff_dir / name).write_text("", encoding="ascii")
    (ff_dir / "forcefield.itp").write_text(
        "[ defaults ]\n; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n"
        f"{defaults['nbfunc']} {defaults['combination_rule']} "
        f"{defaults['generate_pairs']} {defaults['fudge_lj']} {defaults['fudge_qq']}\n\n"
        '#include "ffnonbonded.itp"\n#include "ffbonded.itp"\n',
        encoding="ascii",
    )
    (ff_dir / "forcefield.doc").write_text(
        f"Strict {parameter_source} crosslinked full-parameter backend generated by CrossParGen.\n",
        encoding="ascii",
    )
    charge_constraints = normalized.get("charge_constraints", {})
    raw_product_charge = charge_constraints.get("crosslinked_product_target_charge")
    product_charge = int(raw_product_charge or 0)
    requested_counterion_species = str(
        charge_constraints.get("counterion_species") or "AUTO"
    )
    contract_counterion_species = (
        normalize_counterion_species(requested_counterion_species)
        if raw_product_charge is None
        and requested_counterion_species.strip().upper() not in {"", "AUTO", "NONE"}
        else resolve_counterion_species(product_charge, requested_counterion_species)
    )
    # Keep a conventional ions.itp in neutral force fields for pdb2gmx
    # compatibility, although no ions are required by the chemistry contract.
    counterion_species = (
        contract_counterion_species
        if contract_counterion_species != "NONE"
        else "CL"
    )
    counterion_audit = ensure_boss51_counterion_forcefield(
        ff_dir,
        species=counterion_species,
        audit_path=(backend_root or package_dir / "ligpargen_full")
        / f"boss51_{counterion_species.lower()}_forcefield_audit.json",
    )
    atom_name_overrides = {
        (state, str(row.get("context_local_atom_name", row["rtp_atom_name"]))): str(
            row["rtp_atom_name"]
        )
        for state, rows in state_rows.items()
        for row in rows
    }
    specbond = _write_port_and_specbond_audits(
        package_dir,
        ff_dir,
        atom_name_overrides=atom_name_overrides,
    )
    output_root = backend_root or package_dir / "ligpargen_full"
    write_json(
        output_root / "cross_special_bond_parameters.json",
        {
            "created_at": utc_timestamp(),
            "parameter_source": parameter_source,
            "rows": special_audit,
            "accepted": bool(special_audit),
        },
    )

    improper_templates: list[dict[str, Any]] = []
    for row in special:
        if row["kind"] != "improper":
            continue
        atom_refs = [tuple(value) for value in row["atom_refs"]]
        branch_atoms = [value for value in atom_refs if value[0].endswith("_BRANCH")]
        linker_atoms = [value for value in atom_refs if value[0] == "XLINK"]
        if len(linker_atoms) != 1 or len(branch_atoms) != 3:
            continue
        center = branch_atoms[0]
        for candidate in branch_atoms:
            if candidate == tuple(row["key_atom_refs"])[1]:
                center = candidate
                break
        improper_templates.append(
            {
                "target_state": center[0],
                "gromacs_residue_name": state_to_gromacs_residue(center[0]),
                "center": center[1],
                "linker_atom_name": linker_atoms[0][1],
                "atoms": [
                    "<SPECIAL_BOND_ATOM>" if value[0] == "XLINK" else value[1]
                    for value in atom_refs
                ],
                "function": int(row["function"]),
                "parameters": list(row["parameters"]),
                "macro": "",
                "chemical_class": "academic_opls_cross_special_bond_improper",
                "parameter_source": parameter_source,
            }
        )
    template_payload = {
        "created_at": utc_timestamp(),
        "count": len(improper_templates),
        "templates": improper_templates,
        "parameter_source": parameter_source,
    }
    write_json(
        package_dir
        / "generated_forcefield/cu_state_cross_special_bond_improper_templates.json",
        template_payload,
    )
    return {
        "active_type_count": len(final_type),
        "residues": residue_audit,
        "bonded_parameter_storage": (
            "explicit_numerical_rtp_entries_plus_exact_cross_special_bond_rows"
        ),
        "special_bond_parameter_count": len(special),
        "special_improper_template_count": len(improper_templates),
        "pdb2gmx_generate_all_dihedrals": True,
        "specbond": specbond,
        "stock_gromacs_bonded_fallback_allowed": False,
        "counterion_forcefield": counterion_audit,
        "counterion_contract_species": contract_counterion_species,
        "counterion_required_for_product": bool(product_charge),
        # Retain the legacy key only for chloride packages consumed by older audits.
        **(
            {"chloride_forcefield": counterion_audit}
            if counterion_species == "CL"
            else {}
        ),
    }


def generate_crosslinked_ligpargen_full_package(
    package_dir: Path,
    *,
    ligpargen_command: str | None,
    bossdir: str | None,
    charge_model: str,
    max_atoms: int,
    runner: Callable[..., subprocess.CompletedProcess[str]],
    force_field_backend: str = "ligpargen-full",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    if normalized.get("polymer_mode") != "crosslinked_polymer":
        raise ValueError("Crosslinked LigParGen backend received a non-crosslinked input")
    if force_field_backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        raise ValueError(f"Unsupported force-field backend: {force_field_backend}")
    if force_field_backend == "boss-direct":
        charge_model = "RESP-required"
    elif charge_model not in {"CM1A", "CM1A-LBCC"}:
        raise ValueError(f"Unsupported LigParGen charge model: {charge_model}")
    projection_path = package_dir / "cu_state_projected_atom_types.csv"
    if not projection_path.is_file():
        raise FileNotFoundError(
            "Generate CRU-neighborhood graphs before LigParGen-full parameterization"
        )
    projection = _read_csv(projection_path)
    valid_state_atoms = {
        (str(row["target_state"]), str(row["rtp_atom_name"]))
        for row in projection
    }
    occurrences: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in projection:
        occurrences[(str(row["target_state"]), str(row["source_model"]))].append(row)
    if not any(state.endswith("_BRANCH") for state, _model in occurrences):
        raise ValueError("No projected branching state was found")
    if not any(state == "XLINK" for state, _model in occurrences):
        raise ValueError("No projected XLINK state was found")
    component_count = len(normalized["ordered_CU"])

    executable = (
        _resolve_executable(ligpargen_command)
        if force_field_backend == "ligpargen-full"
        else None
    )
    boss = _resolve_bossdir(bossdir)
    if force_field_backend == "ligpargen-full" and executable is None:
        raise FileNotFoundError("LigParGen executable was not found")
    if boss is None:
        raise FileNotFoundError("BOSSdir is unset or incomplete")
    environment = dict(os.environ)
    environment["BOSSdir"] = str(boss)
    canonical_rtp_names = _canonical_rtp_name_registry(
        package_dir,
        projection,
        component_count=component_count,
    )
    valid_state_atoms = {
        (state, rtp_name)
        for (state, _component, _component_atom_id), rtp_name
        in canonical_rtp_names.items()
    }
    prior_forcefield = _audited_prior_forcefield(
        package_dir,
        force_field_backend=force_field_backend,
    )
    root = package_dir / backend_root_name(force_field_backend)
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True, exist_ok=True)
    normal_context_audit = _normal_normal_context_audit(
        package_dir,
        projection,
        component_count=component_count,
        ordered_multiblock=(
            (normalized.get("architecture") or {}).get("mode")
            == "ordered_multiblock"
        ),
    )
    normal_context_audit["created_at"] = utc_timestamp()
    write_json(root / "normal_normal_context_audit.json", normal_context_audit)
    if not normal_context_audit["accepted"]:
        raise ValueError(
            "Crosslinked OPLS backend lacks a genuine internal NORMAL-NORMAL "
            "parameterization context; regenerate CU-state typing contexts."
        )
    fragment_root = root / "crosslinked_overlapping_fragments"
    fragment_root.mkdir(parents=True, exist_ok=True)
    fragment_audits: list[dict[str, Any]] = []

    def fail(reason: str) -> None:
        blocker = {
            "created_at": utc_timestamp(),
            "success": False,
            "production_ready": False,
            "backend": force_field_backend,
            "scope": "crosslinked_overlapping_state_fragments",
            "parameter_source": backend_parameter_source(force_field_backend),
            "blocker": reason,
            "maximum_fragment_atom_count": max_atoms,
            "fragments": fragment_audits,
        }
        write_json(root / "crosslinked_overlapping_fragment_audit.json", blocker)
        write_json(root / f"{backend_root_name(force_field_backend)}_audit.json", blocker)
        raise ValueError(reason)
    occurrence_results: list[dict[str, Any]] = []
    defaults: dict[str, Any] | None = None

    for (state, model), target_rows in sorted(occurrences.items()):
        graph = read_json(_graph_path(package_dir, model))
        descriptors = _descriptor_map(
            graph,
            model=model,
            component_count=component_count,
            canonical_rtp_names=canonical_rtp_names,
        )
        target_atoms = {str(row["source_atom"]) for row in target_rows}
        successes: list[dict[str, Any]] = []
        consensus_pair: tuple[dict[str, Any], dict[str, Any]] | None = None
        for radius in range(2, 8):
            work = fragment_root / state / model / f"radius_{radius}"
            work.mkdir(parents=True, exist_ok=True)
            try:
                molecule, source_to_local, extraction = build_local_model(
                    graph, tuple(sorted(target_atoms)), radius=radius, max_atoms=max_atoms
                )
            except ValueError as exc:
                fragment_audits.append(
                    {
                        "state": state,
                        "model": model,
                        "radius": radius,
                        "accepted": False,
                        "reason": str(exc),
                    }
                )
                if "limit is" in str(exc):
                    break
                continue
            run_name = f"xpc_{state.lower()}_{radius}"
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
                        "model": model,
                        "radius": radius,
                        "accepted": False,
                        "reason": f"{type(exc).__name__}: {exc}",
                        "atom_count": extraction["total_atom_count"],
                        "backend": force_field_backend,
                    }
                )
                continue
            parsed = assignment["parsed"]
            if parsed["defaults"] != DEFAULTS_REQUIRED:
                raise ValueError(
                    f"OPLS defaults mismatch: {parsed['defaults']}"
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
            parsed_atoms = {int(row["index"]): row for row in parsed["atoms"]}
            parsed_types = {str(row["type"]): row for row in parsed["atomtypes"]}
            central: list[dict[str, Any]] = []
            for lig_index, source in lig_to_source.items():
                if source not in target_atoms:
                    continue
                atom = parsed_atoms[lig_index]
                atomtype = parsed_types[str(atom["type"])]
                descriptor = descriptors[source]
                central.append(
                    {
                        **atom,
                        **atomtype,
                        "source_atom": source,
                        "state": state,
                        "rtp_atom_name": descriptor["local_atom_name"],
                        "context_local_atom_name": descriptor[
                            "context_local_atom_name"
                        ],
                        "component_atom_id": descriptor["component_atom_id"],
                        "atom_order": descriptor["atom_index"],
                        "source_ligpargen_type": atom["type"],
                    }
                )
            if {row["source_atom"] for row in central} != target_atoms:
                raise ValueError(f"Fragment did not map every atom in {state}/{model}")
            atom_signature = tuple(
                sorted(
                    (
                        row["rtp_atom_name"], row["class"],
                        round(float(row["sigma_nm"]), 8),
                        round(float(row["epsilon_kj_mol"]), 8),
                    )
                    for row in central
                )
            )
            interactions = _project_fragment_interactions(
                parsed=parsed,
                lig_to_source=lig_to_source,
                descriptors=descriptors,
                graph=graph,
                target_atoms=target_atoms,
                valid_state_atoms=valid_state_atoms,
            )
            interaction_signature = tuple(sorted(_record_signature(row) for row in interactions))
            result = {
                "state": state,
                "model": model,
                "radius": radius,
                "central": central,
                "atom_signature": atom_signature,
                "interactions": interactions,
                "interaction_signature": interaction_signature,
                "extraction": extraction,
            }
            successes.append(result)
            fragment_audits.append(
                {
                    "state": state,
                    "model": model,
                    "radius": radius,
                    "accepted": True,
                    "atom_count": extraction["total_atom_count"],
                    "interaction_count": len(interactions),
                    "work_dir": str(work),
                }
            )
            if (
                len(successes) >= 2
                and successes[-2]["atom_signature"] == successes[-1]["atom_signature"]
                and successes[-2]["interaction_signature"]
                == successes[-1]["interaction_signature"]
            ):
                consensus_pair = (successes[-2], successes[-1])
                break
        if consensus_pair is None and len(successes) >= 2:
            left, right = successes[-2], successes[-1]
            disagreements = _parameter_disagreements(
                left["interactions"], right["interactions"]
            )
            if left["atom_signature"] == right["atom_signature"] and disagreements:
                selected = {**right, "interactions": list(right["interactions"])}
                refinement_root = (
                    fragment_root
                    / state
                    / model
                    / "interaction_refinements"
                )
                for conflict_index, (_left_record, right_record) in enumerate(
                    disagreements, start=1
                ):
                    refined, attempts = _refine_interaction_assignment(
                        graph=graph,
                        descriptors=descriptors,
                        expected_record=right_record,
                        valid_state_atoms=valid_state_atoms,
                        work_root=refinement_root / f"interaction_{conflict_index:03d}",
                        run_stem=f"xpir{conflict_index:03d}",
                        executable=executable,
                        environment=environment,
                        charge_model=charge_model,
                        max_atoms=max_atoms,
                        runner=runner,
                        force_field_backend=force_field_backend,
                        bossdir=bossdir,
                        ligpargen_command=ligpargen_command,
                    )
                    identity = _record_identity(right_record)
                    selected["interactions"] = [
                        refined if _record_identity(row) == identity else row
                        for row in selected["interactions"]
                    ]
                    fragment_audits.append(
                        {
                            "state": state,
                            "model": model,
                            "refinement": "interaction_centered_bond_shell_consensus",
                            "interaction_identity": identity,
                            "accepted": True,
                            "attempts": attempts,
                        }
                    )
                selected["interaction_signature"] = tuple(
                    sorted(
                        _record_signature(row) for row in selected["interactions"]
                    )
                )
                consensus_pair = (selected, selected)
        if consensus_pair is None:
            fail(
                f"{state}/{model} did not produce two consecutive overlap "
                "fragments with identical atom/LJ and bonded assignments"
            )
        occurrence_results.append(consensus_pair[0])

    state_occurrences: dict[str, list[dict[str, Any]]] = defaultdict(list)
    interaction_registry: dict[tuple[Any, ...], dict[str, Any]] = {}
    for result in occurrence_results:
        state_occurrences[str(result["state"])].append(result)
        for row in result["interactions"]:
            _merge_consensus(
                interaction_registry,
                row,
                context=f"{result['state']}:{result['model']}:r{result['radius']}",
            )

    state_rows: dict[str, list[dict[str, Any]]] = {}
    for state, results in sorted(state_occurrences.items()):
        signatures = {result["atom_signature"] for result in results}
        if len(signatures) != 1:
            raise ValueError(
                f"OPLS atom/LJ assignment differs across {state} contexts"
            )
        selected: list[dict[str, Any]] = []
        for row in results[0]["central"]:
            selected.append(
                {
                    **row,
                    "final_type": _type_name(
                        state,
                        str(row["rtp_atom_name"]),
                        prefix=backend_type_prefix(force_field_backend),
                    ),
                }
            )
        state_rows[state] = selected

    cu_charges = [float(value) for value in normalized["charge_constraints"]["CU_charge"]]
    product_charge = float(
        normalized["charge_constraints"]["crosslinked_product_target_charge"]
    )
    physical_caps = normalized.get("physical_caps", {})
    for state, rows in state_rows.items():
        if state == "XLINK":
            target = 0.0
        else:
            cu_index = int(state[2:].split("_", 1)[0])
            target = product_charge / 2.0 if state.endswith("_BRANCH") else cu_charges[cu_index]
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

    interactions = list(interaction_registry.values())
    for interaction in interactions:
        interaction["parameter_source"] = backend_parameter_source(
            force_field_backend
        )
    normal_closure_audit = _normal_normal_interaction_closure_audit(interactions)
    normal_closure_audit["created_at"] = utc_timestamp()
    write_json(
        root / "normal_normal_interaction_closure_audit.json",
        normal_closure_audit,
    )
    if not normal_closure_audit["accepted"]:
        raise ValueError(
            "Crosslinked OPLS backend did not publish the complete reusable "
            "NORMAL-NORMAL bonded shell: missing "
            + ", ".join(normal_closure_audit["missing_required_interaction_kinds"])
        )
    if not any(row["storage"] == "exact_special_bonded_type_lookup" for row in interactions):
        raise ValueError("No OPLS cross-special-bond interactions were projected")
    generated_root = package_dir / "generated_forcefield"
    ff_dir = generated_root / backend_forcefield_name(force_field_backend)
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    forcefield_audit = _write_crosslinked_forcefield(
        ff_dir,
        defaults=defaults or DEFAULTS_REQUIRED,
        state_rows=state_rows,
        interactions=interactions,
        package_dir=package_dir,
        backend_root=root,
        parameter_source=backend_parameter_source(force_field_backend),
    )
    retired_prior_forcefield = None
    if (
        prior_forcefield is not None
        and prior_forcefield != ff_dir.resolve()
        and prior_forcefield.is_dir()
    ):
        # The new force field is complete before the prior audited derivative
        # is retired, so an interrupted regeneration never destroys the last
        # usable result. Untracked *.ff directories remain fail-closed.
        retired_prior_forcefield = str(prior_forcefield)
        shutil.rmtree(prior_forcefield)
    # pdb2gmx searches specbond.dat at the GMXLIB root, not only inside the
    # selected *.ff directory.  Keep the conventional in-forcefield copy and
    # install the same audited file at the generated-forcefield root.
    shutil.copy2(ff_dir / "specbond.dat", generated_root / "specbond.dat")
    write_csv_rows(root / "crosslinked_atom_projection.csv", [row for rows in state_rows.values() for row in rows])
    write_csv_rows(root / "crosslinked_interaction_projection.csv", interactions)
    write_json(
        root / "crosslinked_overlapping_fragment_audit.json",
        {
            "created_at": utc_timestamp(),
            "accepted": True,
            "minimum_consistent_fragment_count": 2,
            "maximum_fragment_atom_count": max_atoms,
            "fragments": fragment_audits,
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "success": True,
        "production_ready": force_field_backend == "ligpargen-full",
        "backend": force_field_backend,
        "scope": "crosslinked_overlapping_cu_state_and_special_bond_fragments",
        "parameter_source": backend_parameter_source(force_field_backend),
        "forcefield_dir": str(ff_dir),
        "retired_prior_forcefield": retired_prior_forcefield,
        "state_count": len(state_rows),
        "projected_atom_count": sum(len(rows) for rows in state_rows.values()),
        "interaction_count": len(interactions),
        "special_bond_interaction_count": forcefield_audit["special_bond_parameter_count"],
        "overlap_consensus": str(root / "crosslinked_overlapping_fragment_audit.json"),
        "normal_normal_context_audit": str(
            root / "normal_normal_context_audit.json"
        ),
        "normal_normal_interaction_closure_audit": str(
            root / "normal_normal_interaction_closure_audit.json"
        ),
        "forcefield": forcefield_audit,
        "foyer_used_for_parameterization": False,
        "stock_gromacs_parameters_used": False,
        "qm_resp_performed": False,
        "source_isolation_gate": {
            "accepted": True,
            "consumed_parameter_sources": [backend_parameter_source(force_field_backend)],
            "forbidden_consumed_sources": (
                []
                if force_field_backend == "ligpargen-full"
                else ["LigParGen executable", "LigParGen Python package"]
            ),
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
            "phase": f"{backend_root_name(force_field_backend)}_crosslinked_bonded_parameter_coverage",
            "accepted": True,
            "backend": force_field_backend,
            "parameter_source": backend_parameter_source(force_field_backend),
            "unresolved_unique_requirement_count": 0,
            "unresolved_requirements": [],
            "special_bond_interaction_count": forcefield_audit["special_bond_parameter_count"],
            "source_isolation_gate": audit["source_isolation_gate"],
        },
    )
    return audit
