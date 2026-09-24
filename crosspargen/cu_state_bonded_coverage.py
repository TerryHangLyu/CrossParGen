from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

from .audit import read_json, utc_timestamp, write_csv_rows, write_json
from .clp_ionic_parameter_layer import (
    ANGLES,
    BONDS,
    FOURIER_DIHEDRALS,
    PYRIDINIUM_SOURCE_DOI,
    SOURCE_DOI,
    external_type_registry,
    opls_fourier_to_rb,
    state_specific_type_remap,
)
from .forcefield_mapping import parse_gromacs_atomtype_rows
from .gromacs_forcefield import resolve_oplsaa_forcefield_path
from .improper_assignments import infer_planarity_impropers
from .junction_parameter_audit import _defaults


def canonical(values: Iterable[str]) -> tuple[str, ...]:
    forward = tuple(values)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)


DOCUMENTED_PYRIDINIUM_TRANSFER = {
    canonical(("XPYN", "CT", "CT", "CT")),
    canonical(("XPYN", "CT", "CT", "HC")),
}


@dataclass(frozen=True)
class ParameterRow:
    kind: str
    classes: tuple[str, ...]
    function: int
    parameters: tuple[float, ...]
    source: str
    line_number: int | None
    provenance_class: str
    provenance_detail: str
    provenance_subclass: str = ""
    source_comment: str = ""
    source_lines: tuple[int, ...] = ()
    wildcard_members: tuple[str, ...] = ()

    @property
    def specificity(self) -> int:
        return sum(value != "X" for value in self.classes)

    @property
    def signature(self) -> tuple[Any, ...]:
        return self.function, self.parameters


def _parse_bonded_rows(path: Path) -> list[ParameterRow]:
    rows: list[ParameterRow] = []
    section = ""
    arity = {"bondtypes": 2, "angletypes": 3, "dihedraltypes": 4}
    kind = {"bondtypes": "bond", "angletypes": "angle", "dihedraltypes": "proper"}
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8", errors="ignore").splitlines(), start=1
    ):
        body, _separator, comment = raw.partition(";")
        body = body.strip()
        comment = comment.strip()
        if not body:
            continue
        if body.startswith("[") and body.endswith("]"):
            section = body.strip("[]").strip().lower()
            continue
        count = arity.get(section)
        if count is None:
            continue
        fields = body.split()
        if len(fields) <= count + 1:
            continue
        try:
            function = int(fields[count])
            parameters = tuple(float(value) for value in fields[count + 1 :])
        except ValueError:
            continue
        if section in {"bondtypes", "angletypes"} and function != 1:
            continue
        if section == "dihedraltypes" and function != 3:
            continue
        is_materialized_extension = "wildcard_class_extension" in comment
        provenance_subclass = (
            "wildcard_class_extension"
            if is_materialized_extension
            else "literal_wildcard" if "X" in fields[:count]
            else "exact_row"
        )
        rows.append(
            ParameterRow(
                kind=kind[section],
                classes=tuple(fields[:count]),
                function=function,
                parameters=parameters,
                source=str(path),
                line_number=line_number,
                provenance_class="native_gromacs_parameter",
                provenance_detail=(
                    "Explicit class row materialized from an accepted native "
                    "GROMACS wildcard family"
                    if is_materialized_extension
                    else "Exact/wildcard row from the selected GROMACS ffbonded.itp"
                ),
                provenance_subclass=provenance_subclass,
                source_comment=comment,
                source_lines=(line_number,),
            )
        )
    return rows


def _infer_expanded_wildcard_rows(
    rows: Sequence[ParameterRow], *, minimum_members: int = 3
) -> tuple[list[ParameterRow], dict[str, Any]]:
    """Recover wildcard families that GROMACS distributed as explicit rows.

    Some OPLS-AA ``ffbonded.itp`` files retain only expanded class rows and mark
    them ``From wildcard`` in comments. A family is accepted only when at least
    ``minimum_members`` rows differ at exactly one class position while every
    other field and every parameter is identical. Conflicting parameter sets
    for the same inferred pattern are retained in the audit but not exposed to
    the resolver.
    """
    marked = [
        row for row in rows
        if "from wildcard" in row.source_comment.lower()
    ]
    buckets: dict[tuple[Any, ...], list[ParameterRow]] = defaultdict(list)
    for row in marked:
        for position in range(len(row.classes)):
            fixed = row.classes[:position] + row.classes[position + 1 :]
            buckets[
                (row.kind, row.function, row.parameters, position, fixed)
            ].append(row)

    candidates: list[ParameterRow] = []
    for (kind, function, parameters, position, _fixed), members in buckets.items():
        varying = sorted({row.classes[position] for row in members})
        if len(varying) < minimum_members:
            continue
        pattern = list(members[0].classes)
        pattern[position] = "X"
        source_lines = tuple(
            sorted(
                line
                for row in members
                for line in (row.source_lines or (() if row.line_number is None else (row.line_number,)))
            )
        )
        candidates.append(
            ParameterRow(
                kind=kind,
                classes=tuple(pattern),
                function=function,
                parameters=parameters,
                source=members[0].source,
                line_number=None,
                provenance_class="native_gromacs_parameter",
                provenance_subclass="wildcard_class_extension",
                provenance_detail=(
                    "Inferred from GROMACS rows explicitly marked 'From wildcard'; "
                    f"expanded class position {position + 1}, evidence members "
                    f"{', '.join(varying)}"
                ),
                source_comment="From wildcard",
                source_lines=source_lines,
                wildcard_members=tuple(varying),
            )
        )

    merged: dict[tuple[Any, ...], ParameterRow] = {}
    for row in candidates:
        key = (row.kind, canonical(row.classes), row.signature)
        previous = merged.get(key)
        if previous is None:
            merged[key] = row
            continue
        merged[key] = ParameterRow(
            kind=row.kind,
            classes=canonical(row.classes),
            function=row.function,
            parameters=row.parameters,
            source=row.source,
            line_number=None,
            provenance_class=row.provenance_class,
            provenance_subclass=row.provenance_subclass,
            provenance_detail=row.provenance_detail,
            source_comment=row.source_comment,
            source_lines=tuple(sorted(set(previous.source_lines + row.source_lines))),
            wildcard_members=tuple(
                sorted(set(previous.wildcard_members + row.wildcard_members))
            ),
        )

    by_pattern: dict[tuple[str, tuple[str, ...]], list[ParameterRow]] = defaultdict(list)
    for row in merged.values():
        by_pattern[(row.kind, canonical(row.classes))].append(row)

    accepted_rows: list[ParameterRow] = []
    family_audit: list[dict[str, Any]] = []
    for (kind, pattern), family_rows in sorted(by_pattern.items()):
        signatures = {row.signature for row in family_rows}
        conflict = len(signatures) > 1
        for row in family_rows:
            family_audit.append(
                {
                    "kind": kind,
                    "pattern": " ".join(pattern),
                    "function": row.function,
                    "parameters": [*row.parameters],
                    "source_lines": [*row.source_lines],
                    "wildcard_members": [*row.wildcard_members],
                    "status": "conflicting_parameter_sets" if conflict else "accepted",
                    "parameter_provenance": row.provenance_class,
                    "parameter_provenance_subclass": row.provenance_subclass,
                }
            )
        if not conflict:
            accepted_rows.append(family_rows[0])

    conflicts = [row for row in family_audit if row["status"] != "accepted"]
    return accepted_rows, {
        "comment_marker": "From wildcard",
        "minimum_distinct_expanded_members": minimum_members,
        "marked_source_row_count": len(marked),
        "accepted_family_count": len(accepted_rows),
        "conflicting_family_count": len(
            {(row["kind"], row["pattern"]) for row in conflicts}
        ),
        "families": family_audit,
    }


def load_gromacs_bonded_parameters(
    path: Path,
) -> tuple[list[ParameterRow], dict[str, Any]]:
    """Load literal rows and safely recovered ``From wildcard`` families."""
    explicit = _parse_bonded_rows(path)
    inferred, audit = _infer_expanded_wildcard_rows(explicit)
    audit = {
        **audit,
        "source": str(path),
        "explicit_row_count": len(explicit),
        "inferred_row_count": len(inferred),
    }
    return explicit + inferred, audit


def materialize_required_wildcard_class_extensions(
    coverage_audit: dict[str, Any], ff_dir: Path, generated_root: Path
) -> dict[str, Any]:
    """Write used inferred wildcard matches as explicit GROMACS class rows."""
    if not coverage_audit.get("accepted"):
        raise ValueError(
            "Cannot materialize wildcard class extensions from an unaccepted "
            "bonded-coverage audit."
        )
    selected = [
        row for row in coverage_audit.get("requirements", [])
        if row.get("status") == "resolved"
        and row.get("parameter_provenance") == "native_gromacs_parameter"
        and row.get("parameter_provenance_subclass") == "wildcard_class_extension"
    ]
    grouped: dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]] = defaultdict(list)
    for row in selected:
        classes = tuple(str(row.get("bonded_classes", "")).split())
        grouped[(str(row["kind"]), canonical(classes))].append(row)

    materialized: list[dict[str, Any]] = []
    conflicts: list[dict[str, Any]] = []
    for (kind, classes), rows in sorted(grouped.items()):
        signatures = {
            (str(row.get("function", "")), str(row.get("parameters", "")))
            for row in rows
        }
        if len(signatures) != 1:
            conflicts.append(
                {
                    "kind": kind,
                    "classes": " ".join(classes),
                    "signatures": [list(value) for value in sorted(signatures)],
                    "reason": "multiple_wildcard_rules_resolved_to_different_parameters",
                }
            )
            continue
        first = rows[0]
        explicit_classes = tuple(str(first["bonded_classes"]).split())
        materialized.append(
            {
                "kind": kind,
                "classes": " ".join(explicit_classes),
                "canonical_classes": " ".join(classes),
                "matched_pattern": first["matched_pattern"],
                "function": int(first["function"]),
                "parameters": str(first["parameters"]),
                "parameter_source": first["parameter_source"],
                "parameter_source_lines": first.get("parameter_source_lines", ""),
                "parameter_provenance": "native_gromacs_parameter",
                "parameter_provenance_subclass": "wildcard_class_extension",
                "occurrence_count": sum(int(row.get("occurrence_count", 1)) for row in rows),
            }
        )

    if conflicts:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "gromacs_wildcard_class_extension",
            "accepted": False,
            "applied": False,
            "applied_row_count": 0,
            "conflict_count": len(conflicts),
            "conflicts": conflicts,
            "rows": [],
        }
        write_json(generated_root / "wildcard_class_extension_audit.json", audit)
        raise ValueError(
            "Conflicting inferred GROMACS wildcard rules; refusing automatic "
            "parameter materialization."
        )

    section_by_kind = {
        "bond": "bondtypes",
        "angle": "angletypes",
        "proper": "dihedraltypes",
    }
    lines: list[str] = []
    for kind in ("bond", "angle", "proper"):
        kind_rows = [row for row in materialized if row["kind"] == kind]
        if not kind_rows:
            continue
        lines.extend(
            [
                "",
                "; CrossParGen native GROMACS wildcard class extensions",
                f"[ {section_by_kind[kind]} ]",
            ]
        )
        for row in kind_rows:
            classes = row["classes"].split()
            lines.append(
                " ".join(f"{value:<6s}" for value in classes)
                + f" {row['function']} {row['parameters']}"
                + " ; native_gromacs_parameter / wildcard_class_extension"
                + f"; source pattern {row['matched_pattern']}"
            )
    if lines:
        bonded = ff_dir / "ffbonded.itp"
        bonded.write_text(
            bonded.read_text(encoding="utf-8") + "\n".join(lines) + "\n",
            encoding="utf-8",
        )

    audit = {
        "created_at": utc_timestamp(),
        "phase": "gromacs_wildcard_class_extension",
        "accepted": True,
        "applied": bool(materialized),
        "applied_row_count": len(materialized),
        "conflict_count": 0,
        "conflicts": [],
        "classification": (
            "native_gromacs_parameter / wildcard_class_extension"
            if materialized else "no_wildcard_class_extension_required"
        ),
        "ffbonded": str(ff_dir / "ffbonded.itp"),
        "rows": materialized,
    }
    write_csv_rows(generated_root / "wildcard_class_extensions.csv", materialized)
    write_json(generated_root / "wildcard_class_extension_audit.json", audit)
    return audit


def _clp_provenance(classes: Sequence[str]) -> tuple[str, str]:
    class_set = set(classes)
    if canonical(classes) in DOCUMENTED_PYRIDINIUM_TRANSFER:
        return (
            "documented_analogue_transfer",
            "CL&P il.ff analogue; official N-butylpyridinium bpycl_bpy.itp uses "
            "the corresponding NA-CT-CT-CT/HC torsions",
        )
    if "XPYN" in class_set:
        return (
            "direct_clp_iii_parameter",
            f"CL&P III pyridinium parameter, DOI {PYRIDINIUM_SOURCE_DOI}",
        )
    return (
        "direct_clp_parameter",
        f"CL&P ionic parameter database, DOI {SOURCE_DOI}",
    )


def _external_bonded_rows() -> list[ParameterRow]:
    rows: list[ParameterRow] = []
    for a, b, r0, force, _label in BONDS:
        provenance, detail = _clp_provenance((a, b))
        rows.append(ParameterRow("bond", (a, b), 1, (r0, force), "CL&P", None, provenance, detail))
    for a, b, c, theta, force, _label in ANGLES:
        provenance, detail = _clp_provenance((a, b, c))
        rows.append(ParameterRow("angle", (a, b, c), 1, (theta, force), "CL&P", None, provenance, detail))
    for a, b, c, d, f1, f2, f3, f4 in FOURIER_DIHEDRALS:
        classes = (a, b, c, d)
        provenance, detail = _clp_provenance(classes)
        rows.append(
            ParameterRow(
                "proper", classes, 3, opls_fourier_to_rb(f1, f2, f3, f4),
                "CL&P", None, provenance, detail,
            )
        )
    return rows


def _ligpargen_provisional_rows(
    package_dir: Path,
) -> tuple[list[ParameterRow], dict[str, Any]]:
    path = package_dir / "ligpargen_provisional/accepted_parameters.json"
    if not path.is_file():
        return [], {
            "present": False,
            "accepted": False,
            "path": str(path),
            "applied_row_count": 0,
        }
    audit = read_json(path)
    if not audit.get("accepted"):
        return [], {
            "present": True,
            "accepted": False,
            "path": str(path),
            "applied_row_count": 0,
            "failure_count": len(audit.get("failures", [])),
        }
    rows = [
        ParameterRow(
            kind=str(row["kind"]),
            classes=tuple(str(row["classes"]).split()),
            function=int(row["function"]),
            parameters=tuple(float(value) for value in row["parameters"]),
            source=str(row["parameter_source"]),
            line_number=None,
            provenance_class="ligpargen_provisional_parameter",
            provenance_subclass=str(
                row.get("parameter_provenance_subclass", "boss_oplsaa_local_fragment")
            ),
            provenance_detail=str(row.get("parameter_provenance_detail", "")),
        )
        for row in audit.get("rows", [])
    ]
    return rows, {
        "present": True,
        "accepted": True,
        "path": str(path),
        "applied_row_count": len(rows),
        "production_ready": False,
        "caveat": audit.get("caveat"),
    }


def resolve_parameter(
    kind: str, classes: Sequence[str], rows: Sequence[ParameterRow]
) -> tuple[ParameterRow | None, list[ParameterRow], bool]:
    values = tuple(classes)
    matches: list[ParameterRow] = []
    for row in rows:
        if row.kind != kind or len(row.classes) != len(values):
            continue
        direct = all(expected == "X" or expected == actual for expected, actual in zip(row.classes, values))
        reverse = all(expected == "X" or expected == actual for expected, actual in zip(row.classes, reversed(values)))
        if direct or reverse:
            matches.append(row)
    if not matches:
        return None, [], False
    specificity = max(row.specificity for row in matches)
    finalists = [row for row in matches if row.specificity == specificity]
    ambiguous = len({row.signature for row in finalists}) > 1
    return finalists[-1], matches, ambiguous


def _model_paths(package_dir: Path) -> list[tuple[str, Path, Path]]:
    typing_dir = package_dir / "cru_neighborhood_typing"
    result: list[tuple[str, Path, Path]] = []
    suffix = "_typing_model_graph.json"
    for graph_path in sorted(typing_dir.glob(f"*{suffix}")):
        model = graph_path.name[: -len(suffix)]
        types_path = typing_dir / f"{model}_all_atom_types.csv"
        if types_path.exists():
            result.append((model, graph_path, types_path))
    return result


def _typed_nodes(graph: dict[str, Any], types_path: Path) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
    with types_path.open(newline="", encoding="utf-8") as handle:
        foyer = {row["name"]: row for row in csv.DictReader(handle)}
    typed: dict[str, dict[str, Any]] = {}
    missing: list[dict[str, Any]] = []
    for node in graph["nodes"]:
        name = str(node["mol2_name"])
        raw_atom_type = str(foyer.get(name, {}).get("type", ""))
        alias_match = re.match(r"^xpoly_(opls_\d+)(?:_|$)", raw_atom_type)
        row = {
            **node,
            "atom_type": alias_match.group(1) if alias_match else raw_atom_type,
        }
        if alias_match:
            row["pre_context_alias_atom_type"] = raw_atom_type
            row["atom_type_assignment_origin"] = (
                "xpoly_context_alias_to_native_gromacs_type"
            )
        assignment = state_specific_type_remap(row)
        if assignment is not None:
            row["pre_parameter_layer_atom_type"] = row["atom_type"]
            row["atom_type"] = assignment["atom_type"]
            row["atom_type_assignment_origin"] = assignment["assignment_origin"]
        elif row["atom_type"]:
            if not alias_match:
                row["atom_type_assignment_origin"] = "foyer_native_oplsaa"
        else:
            missing.append(
                {
                    "atom_name": name,
                    "element": row.get("element", ""),
                    "residue_state": row.get("residue_state", ""),
                    "reason": "no_foyer_or_state_specific_atom_type",
                }
            )
        typed[name] = row
    return typed, missing


def _adjacency(graph: dict[str, Any]) -> dict[str, set[str]]:
    result: dict[str, set[str]] = defaultdict(set)
    for edge in graph["edges"]:
        result[str(edge["a"])].add(str(edge["b"]))
        result[str(edge["b"])].add(str(edge["a"]))
    return result


def _proper_paths(adjacency: dict[str, set[str]]) -> list[tuple[str, str, str, str]]:
    paths: set[tuple[str, str, str, str]] = set()
    edges = {tuple(sorted((left, right))) for left, neighbors in adjacency.items() for right in neighbors}
    for center_left, center_right in edges:
        for left in adjacency[center_left] - {center_right}:
            for right in adjacency[center_right] - {center_left, left}:
                path = (left, center_left, center_right, right)
                paths.add(min(path, tuple(reversed(path))))
    return sorted(paths)


def _parameter_record(
    *, model: str, kind: str, atoms: Sequence[str], typed: dict[str, dict[str, Any]],
    class_by_type: dict[str, str], parameter_rows: Sequence[ParameterRow],
) -> dict[str, Any]:
    atom_types = tuple(str(typed[name].get("atom_type", "")) for name in atoms)
    classes = tuple(class_by_type.get(atom_type, "") for atom_type in atom_types)
    if not all(atom_types):
        selected, matches, ambiguous = None, [], False
        status = "missing_atom_type"
    elif not all(classes):
        selected, matches, ambiguous = None, [], False
        status = "missing_bonded_class"
    else:
        selected, matches, ambiguous = resolve_parameter(kind, classes, parameter_rows)
        status = "ambiguous" if ambiguous else "resolved" if selected else "missing_parameter"
    return {
        "model": model,
        "kind": kind,
        "atoms": " ".join(atoms),
        "atom_types": " ".join(atom_types),
        "bonded_classes": " ".join(classes),
        "canonical_bonded_classes": " ".join(canonical(classes)) if all(classes) else "",
        "status": status,
        "matched_pattern": " ".join(selected.classes) if selected else "",
        "function": selected.function if selected else "",
        "parameters": " ".join(f"{value:.10g}" for value in selected.parameters) if selected else "",
        "parameter_source": selected.source if selected else "",
        "parameter_source_line": selected.line_number if selected and selected.line_number else "",
        "parameter_source_lines": (
            " ".join(str(value) for value in selected.source_lines)
            if selected else ""
        ),
        "parameter_provenance": selected.provenance_class if selected else "",
        "parameter_provenance_subclass": (
            selected.provenance_subclass if selected else ""
        ),
        "parameter_provenance_detail": selected.provenance_detail if selected else "",
        "matching_row_count": len(matches),
        "highest_specificity": selected.specificity if selected else "",
    }


def _aggregate(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in records:
        key = (
            str(row["kind"]), str(row["atom_types"]),
            str(row["bonded_classes"]), str(row["status"]),
        )
        grouped[key].append(row)
    result: list[dict[str, Any]] = []
    for rows in grouped.values():
        first = dict(rows[0])
        first["model"] = ";".join(sorted({str(row["model"]) for row in rows}))
        first["occurrence_count"] = len(rows)
        first["example_atoms"] = first.pop("atoms")
        first["contexts"] = [
            {"model": model, "atoms": atoms}
            for model, atoms in sorted(
                {
                    (str(row["model"]), str(row["atoms"]))
                    for row in rows
                }
            )
        ]
        result.append(first)
    return sorted(result, key=lambda row: (str(row["kind"]), str(row["bonded_classes"]), str(row["atom_types"])))


def _apply_accepted_effective_models(
    package_dir: Path, records: list[dict[str, Any]]
) -> dict[str, Any]:
    spec_path = package_dir / "generated_forcefield/effective_central_bond_parameters.json"
    if not spec_path.is_file():
        return {"applied": False, "reason": "effective_parameter_spec_absent"}
    spec = read_json(spec_path)
    source_audits = []
    for key in ("source_angle_audit", "source_fit_audit"):
        source = Path(str(spec.get(key, "")))
        payload = read_json(source) if source.is_file() else {}
        source_audits.append(
            {
                "kind": key,
                "path": str(source),
                "exists": source.is_file(),
                "accepted": payload.get("accepted") is True,
            }
        )
    if not spec.get("accepted") or not source_audits or not all(
        row["accepted"] for row in source_audits
    ):
        return {
            "applied": False,
            "reason": "effective_parameter_spec_or_source_audit_unaccepted",
            "source_audits": source_audits,
        }

    angle_classes = {
        canonical(str(value) for value in model["classes"]): model["classes"]
        for model in spec.get("angle_overrides", [])
    }
    proper_classes: dict[tuple[str, ...], str] = {}
    for model in [
        *spec.get("proper_models", []),
        *spec.get("global_proper_models", []),
    ]:
        for values in model.get("covered_canonical_classes", []):
            proper_classes[canonical(str(value) for value in values)] = str(
                model.get("name", "effective_proper_model")
            )

    resolved_count = 0
    for row in records:
        if row.get("status") == "resolved":
            continue
        classes = canonical(str(row.get("bonded_classes", "")).split())
        model_name = None
        if row.get("kind") == "angle" and classes in angle_classes:
            model_name = "effective_angle_override"
        elif row.get("kind") == "proper" and classes in proper_classes:
            model_name = proper_classes[classes]
        if model_name is None:
            continue
        row.update(
            {
                "status": "resolved",
                "matched_pattern": f"effective_model:{model_name}",
                "function": 1 if row.get("kind") == "angle" else 9,
                "parameters": "explicit_topology_terms",
                "parameter_source": str(spec_path),
                "parameter_source_line": "",
                "parameter_source_lines": "",
                "parameter_provenance": "accepted_junction_specific_qm_fit",
                "parameter_provenance_subclass": "junction_specific_qm_fit",
                "parameter_provenance_detail": (
                    "Explicit topology assignment from an accepted effective-model "
                    "specification; not a wildcard ffbonded parameter."
                ),
                "matching_row_count": 1,
                "highest_specificity": len(classes),
            }
        )
        resolved_count += 1
    return {
        "applied": True,
        "parameter_spec": str(spec_path),
        "source_audits": source_audits,
        "resolved_occurrence_count": resolved_count,
        "covered_angle_class_count": len(angle_classes),
        "covered_proper_class_count": len(proper_classes),
    }


def write_cu_state_bonded_coverage(
    package_dir: Path, *, source_forcefield: Path | None = None
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    source_ff, source_ff_resolution = resolve_oplsaa_forcefield_path(
        source_forcefield
    )
    model_paths = _model_paths(package_dir)
    if not model_paths:
        raise FileNotFoundError(
            "No CRU-neighborhood typed graphs found; run copolymer-cu-state-typing --run-foyer first."
        )
    ffnonbonded = source_ff / "ffnonbonded.itp"
    ffbonded = source_ff / "ffbonded.itp"
    forcefield_itp = source_ff / "forcefield.itp"
    if not all(path.exists() for path in (ffnonbonded, ffbonded, forcefield_itp)):
        raise FileNotFoundError(f"Incomplete source force field: {source_ff}")

    class_by_type: dict[str, str] = {}
    conflicting_type_rows: list[dict[str, Any]] = []
    for atom_type, candidates in parse_gromacs_atomtype_rows(ffnonbonded).items():
        classes = {str(row["bonded_class"]) for row in candidates}
        if len(classes) == 1:
            class_by_type[atom_type] = next(iter(classes))
        else:
            conflicting_type_rows.append({"atom_type": atom_type, "classes": sorted(classes)})
    class_by_type.update({name: str(row["class"]) for name, row in external_type_registry().items()})
    gromacs_parameter_rows, wildcard_family_audit = load_gromacs_bonded_parameters(
        ffbonded
    )
    provisional_rows, provisional_audit = _ligpargen_provisional_rows(package_dir)
    parameter_rows = (
        gromacs_parameter_rows + _external_bonded_rows() + provisional_rows
    )
    defaults = _defaults(forcefield_itp)
    pair14_accepted = (
        defaults["nbfunc"] == 1
        and defaults["combination_rule"] == 3
        and str(defaults["generate_pairs"]).lower() == "yes"
        and defaults["fudge_lj"] == 0.5
        and defaults["fudge_qq"] == 0.5
    )
    macro_names = {
        line.split()[1]
        for line in ffbonded.read_text(encoding="utf-8", errors="ignore").splitlines()
        if line.strip().startswith("#define improper_") and len(line.split()) >= 2
    }

    occurrence_rows: list[dict[str, Any]] = []
    missing_atoms: list[dict[str, Any]] = []
    improper_rows: list[dict[str, Any]] = []
    model_summaries: list[dict[str, Any]] = []
    for model, graph_path, types_path in model_paths:
        graph = read_json(graph_path)
        typed, model_missing_atoms = _typed_nodes(graph, types_path)
        for row in model_missing_atoms:
            missing_atoms.append({"model": model, **row})
        adjacency = _adjacency(graph)
        before = len(occurrence_rows)
        for edge in graph["edges"]:
            occurrence_rows.append(
                _parameter_record(
                    model=model, kind="bond", atoms=(str(edge["a"]), str(edge["b"])),
                    typed=typed, class_by_type=class_by_type, parameter_rows=parameter_rows,
                )
            )
        for center, neighbors in adjacency.items():
            ordered = sorted(neighbors)
            for left_index in range(len(ordered)):
                for right_index in range(left_index + 1, len(ordered)):
                    occurrence_rows.append(
                        _parameter_record(
                            model=model, kind="angle",
                            atoms=(ordered[left_index], center, ordered[right_index]),
                            typed=typed, class_by_type=class_by_type,
                            parameter_rows=parameter_rows,
                        )
                    )
        propers = _proper_paths(adjacency)
        for atoms in propers:
            occurrence_rows.append(
                _parameter_record(
                    model=model, kind="proper", atoms=atoms, typed=typed,
                    class_by_type=class_by_type, parameter_rows=parameter_rows,
                )
            )
            atom_types = tuple(str(typed[name].get("atom_type", "")) for name in (atoms[0], atoms[3]))
            classes = tuple(class_by_type.get(value, "") for value in atom_types)
            occurrence_rows.append(
                {
                    "model": model, "kind": "pair14", "atoms": f"{atoms[0]} {atoms[3]}",
                    "atom_types": " ".join(atom_types), "bonded_classes": " ".join(classes),
                    "canonical_bonded_classes": " ".join(sorted(classes)) if all(classes) else "",
                    "status": "resolved" if pair14_accepted and all(atom_types) and all(classes) else "missing_1_4_policy",
                    "matched_pattern": "generated_pair", "function": "", "parameters": "",
                    "parameter_source": str(forcefield_itp), "parameter_source_line": "",
                    "parameter_source_lines": "",
                    "parameter_provenance": "native_gromacs_defaults",
                    "parameter_provenance_subclass": "generated_1_4_pair_policy",
                    "parameter_provenance_detail": "gen-pairs=yes, combination-rule=3, fudgeLJ=fudgeQQ=0.5",
                    "matching_row_count": 1 if pair14_accepted else 0, "highest_specificity": "",
                }
            )
        inferred = infer_planarity_impropers(
            graph, typed.keys(), {name: name for name in typed}
        )
        for category in ("internal", "special_bond", "unresolved"):
            for record in inferred[category]:
                macro = str(record.get("macro", ""))
                status = (
                    "resolved" if category == "internal" and macro in macro_names
                    else "requires_topology_augmentation" if category == "special_bond" and macro in macro_names
                    else "missing_improper_macro" if macro and macro not in macro_names
                    else "unresolved_improper"
                )
                improper_rows.append(
                    {
                        "model": model, "kind": "improper", "atoms": " ".join(record.get("source_atoms", ())),
                        "atom_types": "", "bonded_classes": "", "canonical_bonded_classes": macro,
                        "status": status, "matched_pattern": macro if macro in macro_names else "",
                        "function": "macro", "parameters": "", "parameter_source": str(ffbonded),
                        "parameter_source_line": "", "parameter_source_lines": "",
                        "parameter_provenance": "native_gromacs_parameter" if macro in macro_names else "",
                        "parameter_provenance_subclass": "improper_macro" if macro in macro_names else "",
                        "parameter_provenance_detail": str(record.get("chemical_class", "")),
                        "matching_row_count": 1 if macro in macro_names else 0, "highest_specificity": "",
                    }
                )
        model_rows = occurrence_rows[before:]
        model_summaries.append(
            {
                "model": model,
                "node_count": len(graph["nodes"]),
                "edge_count": len(graph["edges"]),
                "missing_atom_type_count": len(model_missing_atoms),
                "bonded_requirement_count": len(model_rows),
                "unresolved_bonded_requirement_count": sum(row["status"] != "resolved" for row in model_rows),
                "improper_count": sum(1 for row in improper_rows if row["model"] == model),
            }
        )

    all_rows = occurrence_rows + improper_rows
    effective_model_resolution = _apply_accepted_effective_models(
        package_dir, all_rows
    )
    for summary in model_summaries:
        model_rows = [row for row in all_rows if row["model"] == summary["model"]]
        summary["unresolved_bonded_requirement_count"] = sum(
            row["status"] != "resolved" for row in model_rows
        )
    aggregated = _aggregate(all_rows)
    unresolved = [row for row in aggregated if row["status"] != "resolved"]
    ambiguous = [row for row in aggregated if row["status"] == "ambiguous"]
    accepted = bool(all_rows) and not missing_atoms and not unresolved and not conflicting_type_rows
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pre_resp_cu_state_bonded_parameter_coverage",
        "accepted": accepted,
        "production_ready_for_resp_execution": accepted,
        "policy": [
            "Foyer selects atom-type identity; exact GROMACS ffnonbonded rows select bonded classes.",
            "Every bond, angle, proper path, graph-generated improper, and generated 1-4 path in each full CRU-neighborhood typing model is audited before ORCA RESP execution.",
            "GROMACS exact/wildcard matching uses highest specificity and last-row precedence; conflicting equal-specificity finalists are rejected as ambiguous.",
            "Expanded GROMACS rows explicitly marked 'From wildcard' are reconstructed only from at least three rows that differ at exactly one class position and share identical parameters.",
            "Recovered wildcard families are native GROMACS parameters with provenance subclass wildcard_class_extension; conflicting families are not exposed to automatic resolution.",
            "XPYN-CT-CT-CT and XPYN-CT-CT-HC are documented analogue transfers from the CL&P database, supported by the official N-butylpyridinium topology.",
        ],
        "source_forcefield": str(source_ff),
        "source_forcefield_resolution": source_ff_resolution,
        "ffnonbonded": str(ffnonbonded),
        "ffbonded": str(ffbonded),
        "gromacs_wildcard_family_inference": wildcard_family_audit,
        "defaults": defaults,
        "pair14_policy_accepted": pair14_accepted,
        "effective_model_resolution": effective_model_resolution,
        "ligpargen_provisional_parameter_layer": provisional_audit,
        "model_count": len(model_paths),
        "models": model_summaries,
        "occurrence_count": len(all_rows),
        "unique_requirement_count": len(aggregated),
        "resolved_unique_requirement_count": len(aggregated) - len(unresolved),
        "unresolved_unique_requirement_count": len(unresolved),
        "ambiguous_unique_requirement_count": len(ambiguous),
        "missing_atom_type_count": len(missing_atoms),
        "missing_atom_types": missing_atoms,
        "conflicting_atomtype_row_count": len(conflicting_type_rows),
        "conflicting_atomtype_rows": conflicting_type_rows,
        "unresolved_requirements": unresolved,
        "requirements_csv": str(package_dir / "cu_state_bonded_coverage.csv"),
        "requirements": aggregated,
        "production_forcefield_ready": accepted and not provisional_rows,
    }
    write_csv_rows(package_dir / "cu_state_bonded_coverage.csv", aggregated)
    write_json(package_dir / "cu_state_bonded_coverage.json", audit)
    return audit


def require_cu_state_bonded_coverage(
    package_dir: Path, *, allow_unaccepted: bool = False
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    path = package_dir / "cu_state_bonded_coverage.json"
    audit = read_json(path) if path.exists() else None
    accepted = bool(audit and audit.get("accepted"))
    gate = {
        "created_at": utc_timestamp(),
        "phase": "resp_bonded_coverage_gate",
        "coverage_audit": str(path),
        "coverage_audit_exists": path.exists(),
        "coverage_accepted": accepted,
        "override_requested": allow_unaccepted,
        "gate_passed": accepted or allow_unaccepted,
    }
    write_json(package_dir / "cu_state_resp_bonded_coverage_gate_audit.json", gate)
    if not gate["gate_passed"]:
        raise RuntimeError(
            "RESP execution is blocked because the pre-RESP bonded-parameter coverage "
            "audit is absent or unaccepted. Run: crosspargen "
            f"copolymer-cu-state-bonded-coverage --package-dir {package_dir}"
        )
    return gate
