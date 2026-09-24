from __future__ import annotations

import argparse
import csv
import fnmatch
import hashlib
import json
from collections import deque
from pathlib import Path
from typing import Any, Iterable, Sequence

from .audit import utc_timestamp, write_json
from .bonded_audit_fields import angle_class_from_audit
from .bonded_parameter_resolution import canonical_types
from .junction_parameter_audit import _parse_topology, _type_classes


BEGIN_MARKER = "; CROSSPARGEN_EFFECTIVE_CENTRAL_BOND_BEGIN"
END_MARKER = "; CROSSPARGEN_EFFECTIVE_CENTRAL_BOND_END"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _central_bond(classes: Sequence[str]) -> tuple[str, str]:
    if len(classes) != 4:
        raise ValueError("A proper-dihedral class tuple must contain four values.")
    return tuple(sorted((str(classes[1]), str(classes[2]))))


def export_effective_parameter_spec(
    fit_audit_path: Path,
    angle_audit_path: Path,
    output_path: Path,
    global_fit_audit_paths: Sequence[Path] = (),
    reference_terminal_atom_names: dict[str, str] | None = None,
    reference_terminal_atom_patterns: dict[str, str] | None = None,
) -> dict[str, Any]:
    fit = json.loads(fit_audit_path.read_text(encoding="utf-8"))
    angle = json.loads(angle_audit_path.read_text(encoding="utf-8"))
    if not fit.get("accepted"):
        raise ValueError(f"Effective periodic fit is not accepted: {fit_audit_path}")
    if not angle.get("accepted"):
        raise ValueError(f"QM angle fit is not accepted: {angle_audit_path}")
    angle_classes = angle_class_from_audit(angle)

    propers = fit["fitted_topology_audit"]["records"]["propers"]
    references: dict[tuple[int, int, int, int], dict[str, Any]] = {}
    covered_by_center: dict[tuple[str, str], set[tuple[str, ...]]] = {}
    for row in propers:
        classes = tuple(str(row["classes"]).split())
        if row["status"] == "qm_fitted_effective_central_bond_periodic":
            key = tuple(int(value) for value in row["atom_indices_zero_based"])
            references[min(key, tuple(reversed(key)))] = row
        if row["status"] in {
            "qm_fitted_effective_central_bond_periodic",
            "covered_by_effective_central_bond_model_no_direct_term",
        }:
            covered_by_center.setdefault(_central_bond(classes), set()).add(
                canonical_types(classes)
            )

    models = []
    for scan_name, quartet in fit["reference_quartets_zero_based"].items():
        key_values = tuple(int(value) for value in quartet)
        reference = references[min(key_values, tuple(reversed(key_values)))]
        reference_classes = tuple(str(reference["classes"]).split())
        center = _central_bond(reference_classes)
        model = {
                "name": scan_name,
                "central_bond_classes": list(center),
                "reference_quartet_classes": list(reference_classes),
                "covered_canonical_classes": [
                    list(values) for values in sorted(covered_by_center[center])
                ],
                "periodic_terms": [
                    {
                        "phase_degrees": float(term["phase_degrees"]),
                        "force_constant_kj_mol": float(
                            term["force_constant_kj_mol"]
                        ),
                        "multiplicity": int(term["multiplicity"]),
                    }
                    for term in fit["selected_coefficients"][scan_name]
                ],
            }
        if reference_terminal_atom_names and scan_name in reference_terminal_atom_names:
            model["reference_terminal_atom_name"] = reference_terminal_atom_names[
                scan_name
            ]
        if (
            reference_terminal_atom_patterns
            and scan_name in reference_terminal_atom_patterns
        ):
            model["reference_terminal_atom_pattern"] = (
                reference_terminal_atom_patterns[scan_name]
            )
        models.append(model)

    global_models = []
    for global_path in global_fit_audit_paths:
        global_fit = json.loads(global_path.read_text(encoding="utf-8"))
        if not global_fit.get("accepted"):
            raise ValueError(f"Global periodic fit is not accepted: {global_path}")
        reference_classes = tuple(str(value) for value in global_fit["target_class"])
        global_models.append(
            {
                "name": global_path.stem,
                "central_bond_classes": list(_central_bond(reference_classes)),
                "reference_quartet_classes": list(reference_classes),
                "covered_canonical_classes": [
                    list(canonical_types(reference_classes))
                ],
                "periodic_terms": [
                    {
                        "phase_degrees": float(term["phase_degrees"]),
                        "force_constant_kj_mol": float(
                            term["force_constant_kj_mol"]
                        ),
                        "multiplicity": int(term["multiplicity"]),
                    }
                    for term in global_fit["selected_coefficients"]["target_torsion"]
                ],
                "source_fit_audit": str(global_path.resolve()),
                "source_fit_selected_iteration": int(
                    global_fit["selected_iteration"]
                ),
                "scope": global_fit["scope"],
            }
        )

    spec = {
        "created_at": utc_timestamp(),
        "phase": "effective_central_bond_parameter_spec",
        "accepted": True,
        "source_fit_audit": str(fit_audit_path.resolve()),
        "source_angle_audit": str(angle_audit_path.resolve()),
        "source_fit_selected_iteration": int(fit["selected_iteration"]),
        "model_policy": fit["model_policy"],
        "angle_overrides": [
            {
                "classes": list(angle_classes),
                "equilibrium_angle_degrees": float(
                    angle["equilibrium_angle_degrees"]
                ),
                "force_constant_kj_mol_rad2": float(
                    angle["force_constant_kj_mol_rad2"]
                ),
            }
        ],
        "proper_models": sorted(models, key=lambda row: row["name"]),
        "global_proper_models": sorted(global_models, key=lambda row: row["name"]),
        "pair_policy": fit["pair_policy"],
        "provenance": "accepted_junction_specific_qm_fit",
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    write_json(output_path, spec)
    return spec


def _graph(bonds: Iterable[dict[str, Any]]) -> dict[int, set[int]]:
    graph: dict[int, set[int]] = {}
    for row in bonds:
        left, right = row["atoms"]
        graph.setdefault(left, set()).add(right)
        graph.setdefault(right, set()).add(left)
    return graph


def _distances(graph: dict[int, set[int]], starts: Sequence[int]) -> dict[int, int]:
    result = {int(value): 0 for value in starts}
    queue = deque(result)
    while queue:
        current = queue.popleft()
        for neighbor in graph.get(current, set()):
            if neighbor not in result:
                result[neighbor] = result[current] + 1
                queue.append(neighbor)
    return result


def _interaction_classes(
    row: dict[str, Any],
    atoms: dict[int, dict[str, Any]],
    classes_by_type: dict[str, str],
) -> tuple[str, ...]:
    return tuple(classes_by_type[atoms[index]["atom_type"]] for index in row["atoms"])


def _format_number(value: float) -> str:
    return f"{float(value):.10f}".rstrip("0").rstrip(".")


def _orient_reference(
    atom_ids: Sequence[int],
    observed_classes: Sequence[str],
    reference_classes: Sequence[str],
) -> tuple[int, int, int, int]:
    atoms = tuple(int(value) for value in atom_ids)
    observed = tuple(str(value) for value in observed_classes)
    reference = tuple(str(value) for value in reference_classes)
    if observed == reference:
        return atoms
    if tuple(reversed(observed)) == reference:
        return tuple(reversed(atoms))
    raise ValueError(
        f"Reference classes {reference} do not match observed classes {observed}."
    )


def install_effective_central_bond_parameters(
    topology_path: Path,
    ffnonbonded_path: Path,
    insertion_csv_path: Path,
    spec_path: Path,
    audit_path: Path,
    *,
    allow_empty_endpoints: bool = False,
) -> dict[str, Any]:
    original = topology_path.read_bytes()
    text = original.decode("utf-8", errors="replace")
    if BEGIN_MARKER in text:
        raise ValueError(f"Effective central-bond terms already installed in {topology_path}")
    parsed = _parse_topology(topology_path)
    atoms = parsed["atoms"]
    classes_by_type = _type_classes(ffnonbonded_path)
    graph = _graph(parsed["bonds"])
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    if not spec.get("accepted"):
        raise ValueError(f"Effective parameter spec is not accepted: {spec_path}")
    insertions = _read_csv(insertion_csv_path)
    if not insertions and not allow_empty_endpoints:
        raise ValueError(f"No special-bond endpoints found in {insertion_csv_path}")

    proper_rows = parsed["propers"]
    angle_rows = parsed["angles"]
    removed_lines: set[int] = set()
    removed_propers: list[dict[str, Any]] = []
    removed_angles: list[dict[str, Any]] = []
    added_propers: list[dict[str, Any]] = []
    added_angles: list[dict[str, Any]] = []
    global_center_counts: dict[str, int] = {}

    for endpoint_index, insertion in enumerate(insertions):
        branch_atom = int(insertion["polymer_atom_serial"])
        linker_atom = int(insertion["linker_atom_serial"])
        if linker_atom not in graph.get(branch_atom, set()):
            raise ValueError(
                f"Insertion endpoint {endpoint_index} is not a topology bond: "
                f"{branch_atom}-{linker_atom}"
            )
        local_distance = _distances(graph, [branch_atom, linker_atom])

        for angle_spec in spec["angle_overrides"]:
            reference_classes = tuple(angle_spec["classes"])
            matches = []
            for row in angle_rows:
                if row["topology_line"] in removed_lines:
                    continue
                if not set((branch_atom, linker_atom)).issubset(row["atoms"]):
                    continue
                classes = _interaction_classes(row, atoms, classes_by_type)
                if canonical_types(classes) == canonical_types(reference_classes):
                    matches.append((row, classes))
            if len(matches) != 1:
                raise ValueError(
                    f"Expected one angle match at endpoint {endpoint_index}; found {len(matches)}."
                )
            row, classes = matches[0]
            atom_ids = tuple(row["atoms"])
            if tuple(classes) == reference_classes:
                oriented = atom_ids
            elif tuple(reversed(classes)) == reference_classes:
                oriented = tuple(reversed(atom_ids))
            else:
                raise ValueError("Angle classes cannot be oriented to the accepted QM model.")
            removed_lines.add(row["topology_line"])
            removed_angles.append(
                {
                    "endpoint_index": endpoint_index,
                    "topology_line": row["topology_line"],
                    "atom_ids": list(row["atoms"]),
                    "classes": list(classes),
                }
            )
            added_angles.append(
                {
                    "endpoint_index": endpoint_index,
                    "atom_ids": list(oriented),
                    "classes": list(reference_classes),
                    "function": 1,
                    "equilibrium_angle_degrees": float(
                        angle_spec["equilibrium_angle_degrees"]
                    ),
                    "force_constant_kj_mol_rad2": float(
                        angle_spec["force_constant_kj_mol_rad2"]
                    ),
                }
            )

        for model in spec["proper_models"]:
            center_classes = tuple(model["central_bond_classes"])
            covered = {
                tuple(values) for values in model["covered_canonical_classes"]
            }
            candidate_edges: set[frozenset[int]] = set()
            for row in proper_rows:
                classes = _interaction_classes(row, atoms, classes_by_type)
                if canonical_types(classes) not in covered:
                    continue
                center = frozenset((row["atoms"][1], row["atoms"][2]))
                left_class = classes_by_type[atoms[row["atoms"][1]]["atom_type"]]
                right_class = classes_by_type[atoms[row["atoms"][2]]["atom_type"]]
                if tuple(sorted((left_class, right_class))) != center_classes:
                    continue
                if min(local_distance.get(value, 10**9) for value in center) <= 2:
                    candidate_edges.add(center)
            if not candidate_edges:
                raise ValueError(
                    f"No {model['name']} central bond found at endpoint {endpoint_index}."
                )
            minimum_distance = min(
                min(local_distance.get(value, 10**9) for value in edge)
                for edge in candidate_edges
            )
            nearest_edges = [
                edge
                for edge in candidate_edges
                if min(local_distance.get(value, 10**9) for value in edge)
                == minimum_distance
            ]
            if len(nearest_edges) != 1:
                raise ValueError(
                    f"Ambiguous {model['name']} central bond at endpoint {endpoint_index}: "
                    f"{[sorted(edge) for edge in nearest_edges]}"
                )
            center_edge = nearest_edges[0]
            local_rows = []
            reference_rows = []
            reference_classes = tuple(model["reference_quartet_classes"])
            for row in proper_rows:
                if frozenset((row["atoms"][1], row["atoms"][2])) != center_edge:
                    continue
                classes = _interaction_classes(row, atoms, classes_by_type)
                if canonical_types(classes) not in covered:
                    continue
                local_rows.append((row, classes))
                if canonical_types(classes) == canonical_types(reference_classes):
                    oriented_atoms = _orient_reference(
                        row["atoms"], classes, reference_classes
                    )
                    reference_rows.append((row, classes, oriented_atoms))
            terminal_name = model.get("reference_terminal_atom_name")
            terminal_pattern = model.get("reference_terminal_atom_pattern")
            if terminal_name:
                reference_rows = [
                    values
                    for values in reference_rows
                    if atoms[values[2][0]]["atom_name"] == terminal_name
                ]
            if terminal_pattern:
                reference_rows = [
                    values
                    for values in reference_rows
                    if fnmatch.fnmatchcase(
                        atoms[values[2][0]]["atom_name"], terminal_pattern
                    )
                ]
            if len(reference_rows) != 1:
                raise ValueError(
                    f"Expected one {model['name']} reference quartet at endpoint "
                    f"{endpoint_index}; found {len(reference_rows)} after applying "
                    f"reference_terminal_atom_name={terminal_name!r}, "
                    f"reference_terminal_atom_pattern={terminal_pattern!r}."
                )
            reference_row, observed_reference_classes, oriented = reference_rows[0]
            for row, classes in local_rows:
                removed_lines.add(row["topology_line"])
                removed_propers.append(
                    {
                        "endpoint_index": endpoint_index,
                        "model": model["name"],
                        "topology_line": row["topology_line"],
                        "atom_ids": list(row["atoms"]),
                        "classes": list(classes),
                        "canonical_classes": list(canonical_types(classes)),
                    }
                )
            for term in model["periodic_terms"]:
                added_propers.append(
                    {
                        "endpoint_index": endpoint_index,
                        "model": model["name"],
                        "atom_ids": list(oriented),
                        "classes": list(reference_classes),
                        "reference_terminal_atom_name": terminal_name,
                        "reference_terminal_atom_pattern": terminal_pattern,
                        "function": 9,
                        "phase_degrees": float(term["phase_degrees"]),
                        "force_constant_kj_mol": float(
                            term["force_constant_kj_mol"]
                        ),
                        "multiplicity": int(term["multiplicity"]),
                    }
                )

    for model in spec.get("global_proper_models", []):
        covered = {tuple(values) for values in model["covered_canonical_classes"]}
        reference_classes = tuple(model["reference_quartet_classes"])
        rows_by_center: dict[frozenset[int], list[tuple[dict[str, Any], tuple[str, ...]]]] = {}
        for row in proper_rows:
            if row["topology_line"] in removed_lines:
                continue
            classes = _interaction_classes(row, atoms, classes_by_type)
            if canonical_types(classes) not in covered:
                continue
            center = frozenset((row["atoms"][1], row["atoms"][2]))
            rows_by_center.setdefault(center, []).append((row, classes))
        if not rows_by_center:
            raise ValueError(f"No occurrences found for global model {model['name']}.")
        global_center_counts[model["name"]] = len(rows_by_center)
        for center_edge, local_rows in sorted(
            rows_by_center.items(), key=lambda item: tuple(sorted(item[0]))
        ):
            references = []
            for row, classes in local_rows:
                if canonical_types(classes) == canonical_types(reference_classes):
                    oriented = _orient_reference(
                        row["atoms"], classes, reference_classes
                    )
                    references.append((oriented, row, classes))
            if not references:
                raise ValueError(
                    f"No reference quartet for global model {model['name']} "
                    f"at central bond {sorted(center_edge)}."
                )
            oriented, _, _ = min(references, key=lambda value: value[0])
            for row, classes in local_rows:
                removed_lines.add(row["topology_line"])
                removed_propers.append(
                    {
                        "endpoint_index": None,
                        "model": model["name"],
                        "topology_line": row["topology_line"],
                        "atom_ids": list(row["atoms"]),
                        "classes": list(classes),
                        "canonical_classes": list(canonical_types(classes)),
                        "scope": "global_proper_model",
                    }
                )
            for term in model["periodic_terms"]:
                added_propers.append(
                    {
                        "endpoint_index": None,
                        "model": model["name"],
                        "atom_ids": list(oriented),
                        "classes": list(reference_classes),
                        "function": 9,
                        "phase_degrees": float(term["phase_degrees"]),
                        "force_constant_kj_mol": float(
                            term["force_constant_kj_mol"]
                        ),
                        "multiplicity": int(term["multiplicity"]),
                        "scope": "global_proper_model",
                    }
                )

    # A junction-local model is intentionally inapplicable to an
    # uncrosslinked topology: there are no special-bond endpoints at which to
    # install it. Treat that state as a successful no-op and leave the
    # topology byte-for-byte unchanged. Global models, when present, are
    # handled above and therefore do not reach this branch without additions.
    if not insertions and not added_angles and not added_propers:
        checks = {
            "empty_endpoints_explicitly_allowed": allow_empty_endpoints,
            "no_applicable_global_models": not spec.get("global_proper_models", []),
            "topology_unchanged": topology_path.read_bytes() == original,
            "pair_policy_unchanged": True,
        }
        audit = {
            "created_at": utc_timestamp(),
            "phase": "effective_central_bond_topology_installation",
            "topology": str(topology_path.resolve()),
            "backup": None,
            "ffnonbonded": str(ffnonbonded_path.resolve()),
            "insertion_csv": str(insertion_csv_path.resolve()),
            "allow_empty_endpoints": allow_empty_endpoints,
            "parameter_spec": str(spec_path.resolve()),
            "source_topology_sha256": _sha256_bytes(original),
            "output_topology_sha256": _sha256_bytes(original),
            "endpoint_count": 0,
            "removed_angle_count": 0,
            "removed_proper_count": 0,
            "added_angle_count": 0,
            "added_periodic_proper_count": 0,
            "global_model_center_counts": {},
            "removed_angles": [],
            "removed_propers": [],
            "added_angles": [],
            "added_propers": [],
            "pair_policy": spec["pair_policy"],
            "applied": False,
            "not_applicable": True,
            "reason": "junction_local_models_not_applicable_without_special_bond_endpoints",
            "checks": checks,
            "accepted": all(checks.values()),
        }
        write_json(audit_path, audit)
        return audit

    lines = text.splitlines()
    retained = [
        line for line_number, line in enumerate(lines, start=1)
        if line_number not in removed_lines
    ]
    block = [BEGIN_MARKER, "; accepted QM angle overrides", "[ angles ]"]
    for row in added_angles:
        block.append(
            "    "
            + "    ".join(str(value) for value in row["atom_ids"])
            + "    1    "
            + _format_number(row["equilibrium_angle_degrees"])
            + "    "
            + _format_number(row["force_constant_kj_mol_rad2"])
        )
    block.extend(["", "; accepted effective periodic central-bond models", "[ dihedrals ]"])
    for row in added_propers:
        block.append(
            "    "
            + "    ".join(str(value) for value in row["atom_ids"])
            + "    9    "
            + _format_number(row["phase_degrees"])
            + "    "
            + _format_number(row["force_constant_kj_mol"])
            + "    "
            + str(row["multiplicity"])
        )
    block.append(END_MARKER)
    system_index = next(
        (index for index, line in enumerate(retained) if line.strip().lower() == "[ system ]"),
        None,
    )
    if system_index is None:
        # Molecule .itp files normally have no [ system ] section. Insert the
        # explicit terms before optional position-restraint preprocessor blocks.
        system_index = next(
            (
                index
                for index, line in enumerate(retained)
                if line.strip().startswith("#ifdef POSRES")
                or line.strip().lower().startswith("; include position restraint")
            ),
            len(retained),
        )
    output_lines = retained[:system_index] + [""] + block + [""] + retained[system_index:]
    output = ("\n".join(output_lines).rstrip() + "\n").encode("utf-8")
    backup = topology_path.with_name(topology_path.stem + "_before_effective_qm.top")
    if not backup.exists():
        backup.write_bytes(original)
    topology_path.write_bytes(output)

    expected_endpoints = len(insertions)
    expected_models = expected_endpoints * len(spec["proper_models"])
    expected_periodic_rows = expected_models * 3
    expected_global_rows = 3 * sum(global_center_counts.values())
    checks = {
        "one_angle_override_per_endpoint": len(added_angles) == expected_endpoints,
        "one_reference_quartet_per_model_per_endpoint": sum(
            row["endpoint_index"] is not None for row in added_propers
        )
        == expected_periodic_rows,
        "three_periodic_terms_per_model": all(
            sum(
                row["endpoint_index"] == endpoint
                and row["model"] == model["name"]
                for row in added_propers
            )
            == 3
            for endpoint in range(expected_endpoints)
            for model in spec["proper_models"]
        ),
        "all_covered_rows_removed": bool(removed_propers),
        "pair_policy_unchanged": len(_parse_topology(topology_path)["pairs"])
        == len(parsed["pairs"]),
        "three_periodic_terms_per_global_center": sum(
            row["endpoint_index"] is None for row in added_propers
        )
        == expected_global_rows,
        "markers_written_once": output.decode("utf-8").count(BEGIN_MARKER) == 1,
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "effective_central_bond_topology_installation",
        "topology": str(topology_path.resolve()),
        "backup": str(backup.resolve()),
        "ffnonbonded": str(ffnonbonded_path.resolve()),
        "insertion_csv": str(insertion_csv_path.resolve()),
        "allow_empty_endpoints": allow_empty_endpoints,
        "parameter_spec": str(spec_path.resolve()),
        "source_topology_sha256": _sha256_bytes(original),
        "output_topology_sha256": _sha256_bytes(output),
        "endpoint_count": expected_endpoints,
        "removed_angle_count": len(removed_angles),
        "removed_proper_count": len(removed_propers),
        "added_angle_count": len(added_angles),
        "added_periodic_proper_count": len(added_propers),
        "global_model_center_counts": global_center_counts,
        "removed_angles": removed_angles,
        "removed_propers": removed_propers,
        "added_angles": added_angles,
        "added_propers": added_propers,
        "pair_policy": spec["pair_policy"],
        "applied": True,
        "not_applicable": False,
        "checks": checks,
        "accepted": all(checks.values()),
    }
    write_json(audit_path, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Install accepted effective central-bond QM terms into a pdb2gmx topology."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    export = subparsers.add_parser("export-spec")
    export.add_argument("--fit-audit", type=Path, required=True)
    export.add_argument("--angle-audit", type=Path, required=True)
    export.add_argument("--global-fit-audit", type=Path, action="append", default=[])
    export.add_argument(
        "--reference-terminal-atom-name",
        nargs=2,
        action="append",
        default=[],
        metavar=("SCAN", "ATOM_NAME"),
    )
    export.add_argument(
        "--reference-terminal-atom-pattern",
        nargs=2,
        action="append",
        default=[],
        metavar=("SCAN", "ATOM_PATTERN"),
    )
    export.add_argument("--output", type=Path, required=True)
    install = subparsers.add_parser("install")
    install.add_argument("--topology", type=Path, required=True)
    install.add_argument("--ffnonbonded", type=Path, required=True)
    install.add_argument("--insertion-csv", type=Path, required=True)
    install.add_argument("--spec", type=Path, required=True)
    install.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "export-spec":
        spec = export_effective_parameter_spec(
            args.fit_audit,
            args.angle_audit,
            args.output,
            args.global_fit_audit,
            dict(args.reference_terminal_atom_name),
            dict(args.reference_terminal_atom_pattern),
        )
        return 0 if spec["accepted"] else 2
    audit = install_effective_central_bond_parameters(
        args.topology, args.ffnonbonded, args.insertion_csv, args.spec, args.audit
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
