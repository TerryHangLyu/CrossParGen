from __future__ import annotations

import os
import shutil
import subprocess
import sys
from collections import defaultdict, deque
from pathlib import Path
from typing import Any, Callable, Iterable

import networkx as nx
from rdkit import Chem
from rdkit.Chem import AllChem

from .audit import read_json, utc_timestamp, write_csv_rows, write_json
from .cu_state_bonded_coverage import canonical
from .ligpargen_junction_audit import (
    map_ligpargen_to_molecule,
    parse_ligpargen_itp,
)


SUPPORTED_KINDS = {"bond", "angle", "proper"}
DEFAULTS_REQUIRED = {
    "nbfunc": 1,
    "combination_rule": 3,
    "generate_pairs": "yes",
    "fudge_lj": 0.5,
    "fudge_qq": 0.5,
}

# GROMACS' bundled OPLS-AA and BOSS/LigParGen use different labels for the
# same carbonyl bonded classes.  Keep this table deliberately small: aliases
# are accepted only when the class semantics are unambiguous in both source
# force fields.  Atom types and nonbonded parameters are never transferred by
# the provisional bonded-parameter path.
_AUDITED_CROSS_SOFTWARE_CLASS_EQUIVALENCE = {
    ("C_2", "C"): "gromacs_oplsaa_C_2_to_boss_opls_carbonyl_C",
    ("O_2", "O"): "gromacs_oplsaa_O_2_to_boss_opls_carbonyl_O",
}


def _resolve_executable(requested: str | None) -> Path | None:
    candidates: list[Path] = []
    if requested:
        resolved = shutil.which(requested)
        candidates.append(Path(resolved or requested).expanduser())
    env_value = os.environ.get("CROSSPARGEN_LIGPARGEN")
    if env_value:
        candidates.append(Path(env_value).expanduser())
    for prefix_value in (sys.prefix, os.environ.get("CONDA_PREFIX")):
        if not prefix_value:
            continue
        prefix = Path(prefix_value).resolve()
        candidates.extend(
            [
                prefix / "bin/ligpargen",
                prefix.parent / "ligpargen/bin/ligpargen",
            ]
        )
    on_path = shutil.which("ligpargen")
    if on_path:
        candidates.append(Path(on_path))
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
    return None


def _resolve_bossdir(requested: str | None) -> Path | None:
    value = requested or os.environ.get("BOSSdir")
    if not value:
        return None
    path = Path(value).expanduser().resolve()
    required = (path / "BOSS", path / "oplsaa.par")
    return path if all(item.is_file() for item in required) else None


def _bond_type(order: object) -> Chem.BondType:
    if str(order).lower() == "ar":
        return Chem.BondType.AROMATIC
    numeric = float(order)
    if abs(numeric - 1.0) < 1.0e-6:
        return Chem.BondType.SINGLE
    if abs(numeric - 2.0) < 1.0e-6:
        return Chem.BondType.DOUBLE
    if abs(numeric - 3.0) < 1.0e-6:
        return Chem.BondType.TRIPLE
    raise ValueError(f"Unsupported graph bond order {order!r}")


def _graph_index(graph: dict[str, Any]) -> tuple[dict[str, dict[str, Any]], nx.Graph]:
    nodes = {str(row["mol2_name"]): row for row in graph["nodes"]}
    topology = nx.Graph()
    topology.add_nodes_from(nodes)
    for edge in graph["edges"]:
        topology.add_edge(str(edge["a"]), str(edge["b"]), order=edge["order"])
    return nodes, topology


def _chemical_group_closure(
    nodes: dict[str, dict[str, Any]], topology: nx.Graph, selected: set[str]
) -> tuple[set[str], dict[str, int]]:
    """Complete rings, conjugated/resonant regions, and charged groups."""
    heavy = {
        name for name, row in nodes.items() if str(row.get("element")) != "H"
    }
    heavy_graph = topology.subgraph(heavy).copy()
    ring_sets = [set(cycle) for cycle in nx.cycle_basis(heavy_graph)]

    unsaturated_atoms = {
        atom
        for left, right, data in heavy_graph.edges(data=True)
        if str(data.get("order", "1.0")).lower() == "ar"
        or float(data.get("order", 1.0)) > 1.0
        for atom in (left, right)
    }
    conjugated = nx.Graph()
    conjugated.add_nodes_from(unsaturated_atoms)
    for left, right, data in heavy_graph.edges(data=True):
        order = str(data.get("order", "1.0")).lower()
        if order == "ar" or float(data.get("order", 1.0)) > 1.0:
            conjugated.add_edge(left, right)
        elif left in unsaturated_atoms and right in unsaturated_atoms:
            conjugated.add_edge(left, right)
    conjugated_sets = [set(values) for values in nx.connected_components(conjugated)]

    charged_sets: list[set[str]] = []
    for atom, row in nodes.items():
        if int(row.get("formal_charge", 0)) == 0:
            continue
        group = {atom, *topology.neighbors(atom)}
        for neighbor in tuple(group):
            if neighbor in topology:
                group.update(topology.neighbors(neighbor))
        charged_sets.append(group)

    additions = {"ring": 0, "conjugated_or_resonant": 0, "charged_group": 0}
    groups = (
        ("ring", ring_sets),
        ("conjugated_or_resonant", conjugated_sets),
        ("charged_group", charged_sets),
    )
    changed = True
    while changed:
        changed = False
        for label, collections in groups:
            for group in collections:
                if not selected.intersection(group) or group.issubset(selected):
                    continue
                before = len(selected)
                selected.update(group)
                additions[label] += len(selected) - before
                changed = True

    # Preserve one coordination shell around conjugated/resonant and charged
    # centers so ester/amide/sulfonate substituent identity is not truncated.
    sensitive = set().union(*conjugated_sets, *charged_sets) if (conjugated_sets or charged_sets) else set()
    shell = {
        neighbor
        for atom in selected.intersection(sensitive)
        for neighbor in topology.neighbors(atom)
    }
    before = len(selected)
    selected.update(shell)
    additions["sensitive_group_coordination_shell"] = len(selected) - before
    return selected, additions


def build_local_model(
    graph: dict[str, Any], target_atoms: Iterable[str], *, radius: int = 2,
    max_atoms: int = 200,
) -> tuple[Chem.Mol, dict[str, int], dict[str, Any]]:
    """Expand by chemical-bond hops and H-cap the resulting cut bonds."""
    nodes, topology = _graph_index(graph)
    target = tuple(str(value) for value in target_atoms)
    missing = [name for name in target if name not in nodes]
    if missing:
        raise ValueError(f"Target atoms absent from typing graph: {missing}")

    selected = set(target)
    frontier = deque((name, 0) for name in target)
    while frontier:
        name, depth = frontier.popleft()
        if depth >= radius:
            continue
        for neighbor in topology.neighbors(name):
            if neighbor not in selected:
                selected.add(neighbor)
                frontier.append((neighbor, depth + 1))

    selected, closure_additions = _chemical_group_closure(
        nodes, topology, selected
    )

    # Retain every explicit H attached to selected heavy atoms.
    selected.update(
        neighbor
        for name in tuple(selected)
        for neighbor in topology.neighbors(name)
        if str(nodes[neighbor]["element"]) == "H"
    )
    cut_edges = sorted(
        [
            (left, right, topology.edges[left, right]["order"])
            for left in selected
            for right in topology.neighbors(left)
            if right not in selected
        ],
        key=lambda row: (
            int(nodes[row[0]].get("atom_index", 0)),
            int(nodes[row[1]].get("atom_index", 0)),
            str(row[0]),
            str(row[1]),
        ),
    )
    non_single_cuts = [row for row in cut_edges if str(row[2]) not in {"1", "1.0"}]
    if non_single_cuts:
        raise ValueError(f"Local LigParGen model would cut non-single bonds: {non_single_cuts}")
    projected_total = len(selected) + len(cut_edges)
    if projected_total > max_atoms:
        raise ValueError(
            f"Local LigParGen model has {projected_total} atoms after capping; "
            f"limit is {max_atoms}"
        )

    editable = Chem.RWMol()
    source_to_local: dict[str, int] = {}
    aromatic_atoms: set[str] = set()
    for left, right, data in topology.edges(data=True):
        if str(data.get("order", "")).lower() == "ar":
            aromatic_atoms.update((left, right))
    ordered = sorted(selected, key=lambda name: int(nodes[name].get("atom_index", 0)))
    for name in ordered:
        atom = Chem.Atom(str(nodes[name]["element"]))
        atom.SetFormalCharge(int(nodes[name].get("formal_charge", 0)))
        atom.SetNoImplicit(True)
        if name in aromatic_atoms:
            atom.SetIsAromatic(True)
        atom.SetProp("source_name", name)
        source_to_local[name] = editable.AddAtom(atom)
    for left, right, data in topology.edges(data=True):
        if left not in selected or right not in selected:
            continue
        editable.AddBond(source_to_local[left], source_to_local[right], _bond_type(data["order"]))
    cap_sources: list[str] = []
    for cap_index, (inside, _outside, _order) in enumerate(cut_edges, start=1):
        hydrogen = Chem.Atom("H")
        hydrogen.SetNoImplicit(True)
        local_h = editable.AddAtom(hydrogen)
        editable.AddBond(source_to_local[inside], local_h, Chem.BondType.SINGLE)
        cap_sources.append(f"H_CAP_{cap_index}")

    molecule = editable.GetMol()
    Chem.SanitizeMol(molecule)
    embedded = False
    for seed, use_random_coords in (
        (20260903, False),
        (20260904, False),
        (20260905, True),
        (20260906, True),
    ):
        molecule.RemoveAllConformers()
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.useRandomCoords = use_random_coords
        if AllChem.EmbedMolecule(molecule, params) == 0:
            embedded = True
            break
    if not embedded:
        raise ValueError("RDKit could not embed the local LigParGen model")
    optimization_iterations = 1200 if molecule.GetNumAtoms() >= 200 else 200
    optimization_status = None
    try:
        optimization_status = AllChem.UFFOptimizeMolecule(
            molecule, maxIters=optimization_iterations
        )
    except Exception:
        pass
    return molecule, source_to_local, {
        "target_atoms": list(target),
        "radius": radius,
        "bond_shell_depth": radius,
        "source_atom_count": len(selected),
        "cap_atom_count": len(cap_sources),
        "total_atom_count": molecule.GetNumAtoms(),
        "cut_bond_count": len(cut_edges),
        "formal_charge": Chem.GetFormalCharge(molecule),
        "max_atoms": max_atoms,
        "chemical_group_completion_additions": closure_additions,
        "source_atoms": ordered,
        "source_model_atom_count": len(nodes),
        "covers_complete_source_model": selected == set(nodes),
        "conformer_optimization": {
            "method": "UFF",
            "max_iterations": optimization_iterations,
            "converged": optimization_status == 0,
        },
    }


def _same_path(left: Iterable[int], right: Iterable[int]) -> bool:
    lhs = tuple(left)
    rhs = tuple(right)
    return lhs == rhs or lhs == tuple(reversed(rhs))


def _target_class_compatibility(
    expected: Iterable[str], observed: Iterable[str]
) -> dict[str, Any]:
    """Require LigParGen to preserve the target bonded-class semantics.

    Matching fragment sizes only establish numerical stability. They do not
    make a BOSS analogue chemically transferable when BOSS assigned different
    bonded classes at the interaction being filled.
    """
    expected_classes = tuple(str(value) for value in expected)
    observed_classes = tuple(str(value) for value in observed)
    atom_rows = []
    for index, (xpoly_class, ligpargen_class) in enumerate(
        zip(expected_classes, observed_classes)
    ):
        exact_match = xpoly_class == ligpargen_class
        equivalence_rule = _AUDITED_CROSS_SOFTWARE_CLASS_EQUIVALENCE.get(
            (xpoly_class, ligpargen_class)
        )
        atom_rows.append(
            {
                "position": index + 1,
                "xpoly_bonded_class": xpoly_class,
                "ligpargen_bonded_class": ligpargen_class,
                "exact_match": exact_match,
                "audited_equivalent": bool(exact_match or equivalence_rule),
                "equivalence_rule": equivalence_rule,
            }
        )
    same_length = len(expected_classes) == len(observed_classes)
    accepted = same_length and all(row["audited_equivalent"] for row in atom_rows)
    used_alias = accepted and any(not row["exact_match"] for row in atom_rows)
    return {
        "accepted": accepted,
        "policy": "exact_or_audited_cross_software_bonded_class_match",
        "xpoly_bonded_classes": " ".join(expected_classes),
        "ligpargen_bonded_classes": " ".join(observed_classes),
        "same_length": same_length,
        "atoms": atom_rows,
        "reason": (
            "audited_cross_software_class_equivalence"
            if used_alias
            else "exact_target_bonded_class_match"
            if accepted
            else "ligpargen_target_bonded_class_mismatch"
        ),
    }


def _extract_term(
    parsed: dict[str, Any], lig_to_local: dict[int, int], kind: str,
    local_target: tuple[int, ...],
) -> dict[str, Any]:
    section = {
        "bond": "bond_terms",
        "angle": "angles",
        "proper": "propers",
    }[kind]
    matches = []
    for term in parsed[section]:
        mapped = tuple(lig_to_local[index] for index in term["atoms"])
        if _same_path(mapped, local_target):
            matches.append(term)
    signatures = {(row["function"], tuple(row["parameters"])) for row in matches}
    if not matches:
        raise ValueError(f"LigParGen output has no {kind} term for target path")
    if len(signatures) != 1:
        raise ValueError(f"LigParGen output has conflicting {kind} terms for target path")
    term = matches[-1]
    expected_function = 3 if kind == "proper" else 1
    if term["function"] != expected_function:
        raise ValueError(
            f"LigParGen {kind} function {term['function']} is incompatible with "
            f"required GROMACS function {expected_function}"
        )
    if kind == "proper":
        pair_set = {tuple(sorted(values)) for values in parsed["pairs"]}
        lig_target = tuple(
            next(lig for lig, local in lig_to_local.items() if local == value)
            for value in local_target
        )
        if tuple(sorted((lig_target[0], lig_target[3]))) not in pair_set:
            raise ValueError("LigParGen proper lacks the corresponding explicit 1-4 pair")
    return term


def _find_context_graph(
    package_dir: Path, models: str, target_atoms: tuple[str, ...]
) -> tuple[str, Path]:
    typing_dir = package_dir / "cru_neighborhood_typing"
    for model in str(models).split(";"):
        path = typing_dir / f"{model}_typing_model_graph.json"
        if not path.is_file():
            continue
        names = {str(row["mol2_name"]) for row in read_json(path)["nodes"]}
        if set(target_atoms).issubset(names):
            return model, path
    raise FileNotFoundError(
        f"No listed typing model contains target atoms {' '.join(target_atoms)}"
    )


def generate_ligpargen_provisional_parameters(
    package_dir: Path,
    *,
    coverage: dict[str, Any] | None = None,
    ligpargen_command: str | None = None,
    bossdir: str | None = None,
    radius: int = 2,
    radii: Iterable[int] | None = None,
    max_atoms: int = 200,
    max_contexts: int = 3,
    min_consensus_models: int = 2,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    root = package_dir / "ligpargen_provisional"
    root.mkdir(parents=True, exist_ok=True)
    audit_path = root / "accepted_parameters.json"
    coverage = coverage or read_json(package_dir / "cu_state_bonded_coverage.json")
    executable = _resolve_executable(ligpargen_command)
    boss = _resolve_bossdir(bossdir)
    failures: list[dict[str, Any]] = []
    rows: list[dict[str, Any]] = []
    rejected_candidate_rows: list[dict[str, Any]] = []
    skipped_models: list[dict[str, Any]] = []
    context_consensus_records: list[dict[str, Any]] = []
    overlap_radii = tuple(
        sorted(
            set(
                int(value)
                for value in (radii or range(radius, radius + 7))
            )
        )
    )
    if not overlap_radii or overlap_radii[0] < 1:
        failures.append({"reason": "fragment_radii_must_be_positive"})
    if executable is None:
        failures.append({"reason": "ligpargen_executable_not_found"})
    if boss is None:
        failures.append({"reason": "BOSSdir_missing_or_incomplete"})

    unresolved = list(coverage.get("unresolved_requirements", []))
    unsupported = [row for row in unresolved if row.get("kind") not in SUPPORTED_KINDS]
    for row in unsupported:
        failures.append(
            {
                "kind": row.get("kind"),
                "classes": row.get("bonded_classes"),
                "reason": "unsupported_unresolved_requirement",
            }
        )

    if not failures:
        env = dict(os.environ)
        env["BOSSdir"] = str(boss)
        for number, requirement in enumerate(unresolved, start=1):
            kind = str(requirement.get("kind"))
            if kind not in SUPPORTED_KINDS:
                continue
            if requirement.get("status") != "missing_parameter":
                failures.append(
                    {
                        "kind": kind,
                        "classes": requirement.get("bonded_classes"),
                        "reason": f"not_safe_to_parameterize_status_{requirement.get('status')}",
                    }
                )
                continue
            raw_contexts = requirement.get("contexts") or [
                {
                    "model": str(requirement["model"]).split(";")[0],
                    "atoms": requirement["example_atoms"],
                }
            ]
            contexts = raw_contexts[:max_contexts]
            requirement_rows: list[dict[str, Any]] = []
            seen_fragments: set[tuple[str, tuple[str, ...]]] = set()
            context_consensus: list[dict[str, Any]] = []
            for context_number, context in enumerate(contexts, start=1):
                target_names = tuple(str(context["atoms"]).split())
                model = str(context["model"])
                graph_path = (
                    package_dir / "cru_neighborhood_typing"
                    / f"{model}_typing_model_graph.json"
                )
                if not graph_path.is_file():
                    try:
                        model, graph_path = _find_context_graph(
                            package_dir, str(requirement["model"]), target_names
                        )
                    except Exception as exc:
                        failures.append(
                            {
                                "kind": kind,
                                "classes": requirement.get("bonded_classes"),
                                "target_atoms": " ".join(target_names),
                                "reason": f"{type(exc).__name__}: {exc}",
                            }
                        )
                        continue
                graph = read_json(graph_path)
                context_rows: list[dict[str, Any]] = []
                for overlap_radius in overlap_radii:
                    work = (
                        root / f"requirement_{number:03d}_{kind}"
                        / f"context_{context_number:02d}_radius_{overlap_radius}"
                    )
                    work.mkdir(parents=True, exist_ok=True)
                    try:
                        molecule, source_to_local, fragment_audit = build_local_model(
                            graph, target_names, radius=overlap_radius,
                            max_atoms=max_atoms,
                        )
                    except Exception as exc:
                        record = {
                            "kind": kind,
                            "classes": requirement.get("bonded_classes"),
                            "source_model": model,
                            "target_atoms": " ".join(target_names),
                            "radius": overlap_radius,
                            "work_dir": str(work),
                            "reason": f"{type(exc).__name__}: {exc}",
                        }
                        if "limit is" in str(exc):
                            skipped_models.append({**record, "status": "skipped_size_limit"})
                        else:
                            failures.append(record)
                        continue
                    fragment_key = (model, tuple(fragment_audit["source_atoms"]))
                    if fragment_key in seen_fragments:
                        skipped_models.append(
                            {
                                "kind": kind,
                                "classes": requirement.get("bonded_classes"),
                                "source_model": model,
                                "target_atoms": " ".join(target_names),
                                "radius": overlap_radius,
                                "status": "skipped_duplicate_fragment",
                            }
                        )
                        continue
                    seen_fragments.add(fragment_key)
                    try:
                        mol_path = work / "local_model.mol"
                        Chem.MolToMolFile(molecule, str(mol_path))
                        name = f"xplp{number:03d}c{context_number:02d}r{overlap_radius}"
                        command = [
                            str(executable), "-i", str(mol_path), "-p", str(work),
                            "-n", name, "-r", "MOL", "-c",
                            str(fragment_audit["formal_charge"]), "-o", "0", "-debug",
                        ]
                        completed = runner(
                            command, cwd=work, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            check=False,
                        )
                        (work / "ligpargen.log").write_text(
                            completed.stdout or "", encoding="utf-8"
                        )
                        if completed.returncode != 0:
                            raise RuntimeError(
                                f"LigParGen exited with code {completed.returncode}"
                            )
                        itp = work / f"{name}.gmx.itp"
                        if not itp.is_file():
                            raise FileNotFoundError(
                                f"LigParGen did not create {itp.name}"
                            )
                        parsed = parse_ligpargen_itp(itp)
                        if parsed["defaults"] != DEFAULTS_REQUIRED:
                            raise ValueError(
                                f"LigParGen OPLS defaults mismatch: {parsed['defaults']}"
                            )
                        lig_to_local = map_ligpargen_to_molecule(molecule, parsed)
                        local_target = tuple(
                            source_to_local[name] for name in target_names
                        )
                        term = _extract_term(
                            parsed, lig_to_local, kind, local_target
                        )
                        classes = tuple(
                            str(requirement["bonded_classes"]).split()
                        )
                        local_to_lig = {
                            local: lig for lig, local in lig_to_local.items()
                        }
                        lig_target = tuple(
                            local_to_lig[index] for index in local_target
                        )
                        parsed_atoms = {
                            int(atom["index"]): atom for atom in parsed["atoms"]
                        }
                        ligpargen_classes = tuple(
                            str(parsed_atoms[index]["class"])
                            for index in lig_target
                        )
                        class_compatibility = _target_class_compatibility(
                            classes, ligpargen_classes
                        )
                        candidate = {
                            "kind": kind,
                            "classes": " ".join(classes),
                            "canonical_classes": " ".join(canonical(classes)),
                            "function": term["function"],
                            "parameters": [
                                float(value) for value in term["parameters"]
                            ],
                            "parameter_source": str(itp),
                            "parameter_provenance": "ligpargen_provisional_parameter",
                            "parameter_provenance_subclass": "boss_oplsaa_local_fragment_consensus",
                            "parameter_provenance_detail": (
                                "User-selected provisional LigParGen/BOSS bonded term "
                                "accepted only after overlap-size/context consensus; "
                                "LigParGen atom types and charges were discarded."
                            ),
                            "source_model": model,
                            "source_graph": str(graph_path),
                            "target_atoms": " ".join(target_names),
                            "ligpargen_target_atoms_zero_based": list(lig_target),
                            "target_bonded_class_compatibility": class_compatibility,
                            "fragment": fragment_audit,
                            "ligpargen_charge_sum_discarded": sum(
                                float(atom["charge"])
                                for atom in parsed["atoms"]
                            ),
                        }
                        if not class_compatibility["accepted"]:
                            rejected_candidate_rows.append(candidate)
                            raise ValueError(
                                "LigParGen target bonded classes do not match "
                                f"CrossParGen: expected {' '.join(classes)}, observed "
                                f"{' '.join(ligpargen_classes)}"
                            )
                        rows.append(candidate)
                        requirement_rows.append(candidate)
                        context_rows.append(candidate)
                        if len(context_rows) >= min_consensus_models:
                            break
                    except Exception as exc:
                        failures.append(
                            {
                                "kind": kind,
                                "classes": requirement.get("bonded_classes"),
                                "source_model": model,
                                "target_atoms": " ".join(target_names),
                                "radius": overlap_radius,
                                "work_dir": str(work),
                                "reason": f"{type(exc).__name__}: {exc}",
                            }
                        )

                complete_source = bool(
                    context_rows
                    and context_rows[-1]["fragment"][
                        "covers_complete_source_model"
                    ]
                )
                context_accepted = (
                    len(context_rows) >= min_consensus_models
                    or (len(context_rows) == 1 and complete_source)
                )
                context_consensus.append(
                    {
                        "source_model": model,
                        "target_atoms": " ".join(target_names),
                        "accepted": context_accepted,
                        "distinct_fragment_count": len(context_rows),
                        "complete_source_model": complete_source,
                        "radii": [row["fragment"]["radius"] for row in context_rows],
                        "atom_counts": [
                            row["fragment"]["total_atom_count"]
                            for row in context_rows
                        ],
                    }
                )
                context_consensus_records.append(
                    {
                        "requirement_number": number,
                        "kind": kind,
                        "classes": requirement.get("bonded_classes"),
                        **context_consensus[-1],
                    }
                )
                if not context_accepted:
                    failures.append(
                        {
                            "kind": kind,
                            "classes": requirement.get("bonded_classes"),
                            "source_model": model,
                            "target_atoms": " ".join(target_names),
                            "reason": "insufficient_distinct_overlap_models_for_context",
                            "successful_model_count": len(context_rows),
                            "required_model_count": min_consensus_models,
                        }
                    )

            signatures = {
                (int(row["function"]), tuple(float(v) for v in row["parameters"]))
                for row in requirement_rows
            }
            if not requirement_rows:
                failures.append(
                    {
                        "kind": kind,
                        "classes": requirement.get("bonded_classes"),
                        "reason": "no_successful_overlap_models",
                    }
                )
            elif len(signatures) != 1:
                failures.append(
                    {
                        "kind": kind,
                        "classes": requirement.get("bonded_classes"),
                        "reason": "overlap_or_context_parameter_disagreement",
                        "successful_model_count": len(requirement_rows),
                        "signature_count": len(signatures),
                    }
                )
            requirement["ligpargen_context_consensus"] = context_consensus

    grouped: dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        grouped[(row["kind"], canonical(row["classes"].split()))].append(row)
    accepted_rows: list[dict[str, Any]] = []
    for (kind, classes), candidates in grouped.items():
        signatures = {
            (int(row["function"]), tuple(float(v) for v in row["parameters"]))
            for row in candidates
        }
        if len(signatures) != 1:
            failures.append(
                {
                    "kind": kind,
                    "classes": " ".join(classes),
                    "reason": "conflicting_ligpargen_parameter_signatures",
                    "candidate_count": len(candidates),
                }
            )
        else:
            selected = dict(candidates[0])
            selected["consensus_model_count"] = len(candidates)
            selected["consensus_sources"] = [
                {
                    "source_model": row["source_model"],
                    "target_atoms": row["target_atoms"],
                    "radius": row["fragment"]["radius"],
                    "total_atom_count": row["fragment"]["total_atom_count"],
                    "parameter_source": row["parameter_source"],
                }
                for row in candidates
            ]
            accepted_rows.append(selected)

    accepted = bool(unresolved) and not failures and len(accepted_rows) == len(grouped)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "ligpargen_provisional_missing_bonded_parameters",
        "accepted": accepted,
        "policy": "ligpargen-provisional",
        "production_ready": False,
        "ligpargen_executable": str(executable) if executable else None,
        "bossdir": str(boss) if boss else None,
        "local_fragment_radii": list(overlap_radii),
        "maximum_fragment_atom_count": max_atoms,
        "maximum_contexts_per_requirement": max_contexts,
        "minimum_consensus_models": min_consensus_models,
        "input_unresolved_requirement_count": len(unresolved),
        "applied_row_count": len(accepted_rows) if accepted else 0,
        "rows": accepted_rows if accepted else [],
        "candidate_rows": rows,
        "rejected_candidate_rows": rejected_candidate_rows,
        "skipped_models": skipped_models,
        "context_consensus": context_consensus_records,
        "failures": failures,
        "charges_discarded": True,
        "atom_types_discarded": True,
        "caveat": (
            "These bonded parameters passed local chemical-group completion and "
            "overlap-size/context consensus, but remain provisional LigParGen/BOSS "
            "analogue assignments rather than junction-specific QM fits. CrossParGen "
            "constrained RESP charges remain authoritative."
        ),
    }
    write_csv_rows(root / "accepted_parameters.csv", audit["rows"])
    write_json(audit_path, audit)
    return audit
