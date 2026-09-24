from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


ATOM_GAP_FIELDS = [
    "model",
    "residue_state",
    "residue_instance_id",
    "atom_name",
    "element",
    "source_atom",
    "base_rule_result",
    "resolution",
    "overlay_item",
    "status",
]
PARAMETER_GAP_FIELDS = [
    "category",
    "interaction",
    "occurrence_count",
    "occurrence_scope",
    "base_forcefield",
    "base_search_result",
    "resolution",
    "overlay_item",
    "source",
    "status",
]
OVERLAY_FIELDS = [
    "overlay_kind",
    "category",
    "item",
    "occurrence_count",
    "occurrence_scope",
    "validation_level",
    "functional_form",
    "parameter_values",
    "parameter_source",
    "source",
    "base_gap_evidence",
    "resolution",
    "applied",
]
RESIDUAL_FIELDS = [
    "stage",
    "category",
    "item",
    "origin",
    "evidence",
    "status",
]


def _write_rows(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _improper_macro_provenance(
    package_dir: Path, macro: str
) -> dict[str, str]:
    candidates = sorted(
        (package_dir / "generated_forcefield").glob("*.ff/ffbonded.itp")
    )
    for path in candidates:
        for line_number, line in enumerate(
            path.read_text(encoding="utf-8", errors="replace").splitlines(),
            start=1,
        ):
            fields = line.split()
            if len(fields) >= 5 and fields[:2] == ["#define", macro]:
                return {
                    "functional_form": "GROMACS periodic dihedral function 1",
                    "parameter_values": (
                        f"phase_deg={fields[2]};force_constant_kj_mol={fields[3]};"
                        f"multiplicity={fields[4]}"
                    ),
                    "parameter_source": f"{path}:{line_number}",
                }
    return {
        "functional_form": "unknown",
        "parameter_values": "unknown",
        "parameter_source": "macro definition not found",
    }


def classify_forcefield_suitability(
    overlay_rows: list[dict[str, Any]],
    residual_rows: list[dict[str, Any]],
) -> str:
    if residual_rows:
        return "unresolved"
    applied = [
        row
        for row in overlay_rows
        if str(row.get("applied", "")).lower() == "true"
    ]
    if not applied:
        return "native"
    if all(row.get("validation_level") == "validated" for row in applied):
        return "extended_validated"
    return "extended_provisional"


def _foyer_context(package_dir: Path) -> dict[str, Any]:
    audit = _read_json(package_dir / "ordinary_foyer_typing_audit.json")
    xml_value = audit.get("forcefield_xml")
    xml_path = Path(xml_value).resolve() if xml_value else None
    xml_text = (
        xml_path.read_text(encoding="utf-8", errors="replace")
        if xml_path and xml_path.is_file()
        else ""
    )
    return {
        "name": "Foyer OPLS-AA",
        "foyer_version": audit.get("foyer_version"),
        "xml": str(xml_path) if xml_path else None,
        "xml_sha256": _sha256(xml_path) if xml_path else None,
        "explicit_improper_entries_present": "<Improper" in xml_text,
    }


def _typing_reports(
    package_dir: Path,
    overlay_audit: dict[str, Any],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, int]]:
    applied_types = {
        atom_type
        for atom_type, count in overlay_audit.get("replacement_counts", {}).items()
        if int(count) > 0
    }
    gap_rows: list[dict[str, Any]] = []
    projected_rows: list[dict[str, str]] = []
    for model, filename in (
        ("ordinary", "ordinary_residue_atom_types.csv"),
        ("crosslinked", "crosslinked_residue_atom_types.csv"),
    ):
        for row in _read_rows(package_dir / filename):
            projected_rows.append({**row, "model": model})
            atom_type = row.get("atom_type", "")
            if not atom_type:
                gap_rows.append(
                    {
                        "model": model,
                        "residue_state": row.get("residue_state", ""),
                        "residue_instance_id": row.get("residue_instance_id", ""),
                        "atom_name": row.get("rtp_atom_name", ""),
                        "element": row.get("element", ""),
                        "source_atom": row.get("source_atom", ""),
                        "base_rule_result": "no Foyer atom type assigned",
                        "resolution": "none",
                        "overlay_item": "",
                        "status": "unresolved",
                    }
                )
            elif atom_type in applied_types:
                gap_rows.append(
                    {
                        "model": model,
                        "residue_state": row.get("residue_state", ""),
                        "residue_instance_id": row.get("residue_instance_id", ""),
                        "atom_name": row.get("rtp_atom_name", ""),
                        "element": row.get("element", ""),
                        "source_atom": row.get("source_atom", ""),
                        "base_rule_result": "base AtomType had no chemical definition",
                        "resolution": "atom-typing overlay",
                        "overlay_item": atom_type,
                        "status": "resolved_by_overlay",
                    }
                )
    counts = Counter(row.get("atom_type", "") for row in projected_rows)
    unresolved = sum(not row.get("atom_type") for row in projected_rows)
    overlay_assigned = sum(counts[atom_type] for atom_type in applied_types)
    totals = {
        "projected_atom_count": len(projected_rows),
        "native_assigned_count": len(projected_rows) - unresolved - overlay_assigned,
        "overlay_assigned_count": overlay_assigned,
        "unresolved_count": unresolved,
    }
    return gap_rows, projected_rows, totals


def write_forcefield_suitability_reports(
    package_dir: Path,
    *,
    parameter_rows: list[dict[str, Any]] | None = None,
    improper_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    parameter_rows = parameter_rows or []
    improper_rows = improper_rows or []
    overlay_path = package_dir / "foyer_overlay" / "aryl_ester_overlay_audit.json"
    overlay_audit = _read_json(overlay_path)
    foyer = _foyer_context(package_dir)

    atom_gap_rows, _projected, atom_counts = _typing_reports(
        package_dir, overlay_audit
    )
    overlay_rows: list[dict[str, Any]] = []
    for atom_type, count in overlay_audit.get("replacement_counts", {}).items():
        if int(count) <= 0:
            continue
        overlay_rows.append(
            {
                "overlay_kind": "atom_typing",
                "category": "atom_type",
                "item": atom_type,
                "occurrence_count": sum(
                    1 for row in atom_gap_rows if row["overlay_item"] == atom_type
                ),
                "occurrence_scope": "projected_rtp_residue_atoms",
                "validation_level": overlay_audit.get(
                    "validation_level", "provisional"
                ),
                "functional_form": "Foyer SMARTS atom-type definition",
                "parameter_values": "not applicable",
                "parameter_source": str(overlay_path),
                "source": str(overlay_path),
                "base_gap_evidence": "legacy Foyer AtomType had no SMARTS definition",
                "resolution": "supplementary SMARTS definition",
                "applied": "true",
            }
        )

    parameter_gap_rows: list[dict[str, Any]] = []
    for row in parameter_rows:
        if row.get("status") != "missing":
            continue
        parameter_gap_rows.append(
            {
                "category": row.get("category", "parameter"),
                "interaction": row.get("interaction", ""),
                "occurrence_count": 1,
                "occurrence_scope": "static_parameter_check",
                "base_forcefield": "local GROMACS OPLS-AA execution table",
                "base_search_result": row.get("evidence", "missing"),
                "resolution": "none",
                "overlay_item": "",
                "source": row.get("source", ""),
                "status": "unresolved",
            }
        )

    if improper_rows and not foyer["explicit_improper_entries_present"]:
        grouped = Counter(
            (row["chemical_class"], row["parameter_macro"])
            for row in improper_rows
        )
        for (chemical_class, macro), count in sorted(grouped.items()):
            macro_provenance = _improper_macro_provenance(package_dir, macro)
            parameter_gap_rows.append(
                {
                    "category": "improper_parameter",
                    "interaction": f"{chemical_class}:{macro}",
                    "occurrence_count": count,
                    "occurrence_scope": "representative_residue_definitions",
                    "base_forcefield": "Foyer OPLS-AA XML",
                    "base_search_result": "no explicit Improper entries in pinned XML",
                    "resolution": "explicit GROMACS RTP improper overlay",
                    "overlay_item": macro,
                    "source": str(package_dir / "improper_generation_audit.csv"),
                    "status": "resolved_by_overlay",
                }
            )
            overlay_rows.append(
                {
                    "overlay_kind": "bonded_parameter",
                    "category": "improper_parameter",
                    "item": macro,
                    "occurrence_count": count,
                    "occurrence_scope": "representative_residue_definitions",
                    "validation_level": "provisional",
                    **macro_provenance,
                    "source": str(package_dir / "improper_generation_audit.csv"),
                    "base_gap_evidence": "Foyer XML has no explicit Improper entries",
                    "resolution": f"GROMACS macro for {chemical_class}",
                    "applied": "true",
                }
            )

    residual_rows: list[dict[str, Any]] = []
    for row in atom_gap_rows:
        if row["status"] == "unresolved":
            residual_rows.append(
                {
                    "stage": "atom_typing",
                    "category": "atom_type",
                    "item": f"{row['residue_state']}:{row['atom_name']}",
                    "origin": "Foyer OPLS-AA",
                    "evidence": row["base_rule_result"],
                    "status": "unresolved",
                }
            )
    for row in parameter_gap_rows:
        if row["status"] == "unresolved":
            residual_rows.append(
                {
                    "stage": "static_parameter_check",
                    "category": row["category"],
                    "item": row["interaction"],
                    "origin": row["base_forcefield"],
                    "evidence": row["base_search_result"],
                    "status": "unresolved",
                }
            )

    status = classify_forcefield_suitability(overlay_rows, residual_rows)
    _write_rows(
        package_dir / "base_atom_typing_gaps.csv", atom_gap_rows, ATOM_GAP_FIELDS
    )
    _write_rows(
        package_dir / "base_bonded_parameter_gaps.csv",
        parameter_gap_rows,
        PARAMETER_GAP_FIELDS,
    )
    _write_rows(
        package_dir / "overlay_application_audit.csv", overlay_rows, OVERLAY_FIELDS
    )
    _write_rows(
        package_dir / "post_overlay_unresolved_gaps.csv",
        residual_rows,
        RESIDUAL_FIELDS,
    )
    _write_rows(
        package_dir / "post_overlay_parameter_gaps.csv",
        [row for row in residual_rows if row["category"] != "atom_type"],
        RESIDUAL_FIELDS,
    )

    applied_overlays = [row for row in overlay_rows if row["applied"] == "true"]
    coverage = {
        "created_at": utc_timestamp(),
        "base_forcefield": foyer,
        "atom_typing": atom_counts,
        "atom_typing_scope": "projected_rtp_residue_atoms",
        "static_parameter_checks": {
            "checked_count": len(parameter_rows),
            "base_gap_count": len(parameter_gap_rows),
            "resolved_by_overlay_count": sum(
                row["status"] == "resolved_by_overlay" for row in parameter_gap_rows
            ),
            "unresolved_count": sum(
                row["status"] == "unresolved" for row in parameter_gap_rows
            ),
            "active_topology_bonded_coverage_deferred": True,
        },
        "reports": {
            "atom_typing_gaps": str(package_dir / "base_atom_typing_gaps.csv"),
            "bonded_parameter_gaps": str(
                package_dir / "base_bonded_parameter_gaps.csv"
            ),
        },
    }
    write_json(package_dir / "base_forcefield_coverage.json", coverage)
    write_json(
        package_dir / "overlay_application_audit.json",
        {
            "created_at": utc_timestamp(),
            "applied_count": len(applied_overlays),
            "rows": overlay_rows,
            "source_atom_typing_overlay": (
                str(overlay_path) if overlay_path.is_file() else None
            ),
        },
    )
    suitability = {
        "created_at": utc_timestamp(),
        "phase": "forcefield_suitability",
        "status": status,
        "base_forcefield": foyer,
        "native_atom_typing_coverage": atom_counts,
        "overlay_count": len(applied_overlays),
        "overlay_validation_levels": sorted(
            {row["validation_level"] for row in applied_overlays}
        ),
        "pre_overlay_atom_gap_count": len(atom_gap_rows),
        "pre_overlay_parameter_gap_count": len(parameter_gap_rows),
        "post_overlay_unresolved_count": len(residual_rows),
        "runnable_static": not residual_rows,
        "runtime_grompp": None,
        "production_ready": False,
        "reports": {
            "base_coverage": str(package_dir / "base_forcefield_coverage.json"),
            "overlay_application_csv": str(
                package_dir / "overlay_application_audit.csv"
            ),
            "overlay_application_json": str(
                package_dir / "overlay_application_audit.json"
            ),
            "post_overlay_unresolved": str(
                package_dir / "post_overlay_unresolved_gaps.csv"
            ),
        },
        "policy": (
            "Runnable does not imply native or production-ready. Missing base "
            "assignments remain visible after an overlay is applied."
        ),
    }
    write_json(package_dir / "forcefield_suitability.json", suitability)
    return suitability


def _runtime_parameter_messages(runtime: dict[str, Any]) -> list[str]:
    log_value = runtime.get("log")
    if not log_value or not Path(log_value).is_file():
        return []
    text = Path(log_value).read_text(encoding="utf-8", errors="replace")
    patterns = (
        r"^.*No default .*? types?.*$",
        r"^.*Atomtype .*? not found.*$",
    )
    messages: list[str] = []
    for pattern in patterns:
        messages.extend(
            match.strip()
            for match in re.findall(pattern, text, re.IGNORECASE | re.MULTILINE)
        )
    return sorted(set(messages))


def update_forcefield_suitability_runtime(
    package_dir: Path,
    *,
    minimal_runtime: dict[str, Any],
    target_runtime: dict[str, Any],
    active_parameter_summary: dict[str, Any],
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    path = package_dir / "forcefield_suitability.json"
    suitability = _read_json(path)
    if not suitability:
        raise FileNotFoundError(path)
    residual_rows = [
        row
        for row in _read_rows(package_dir / "post_overlay_unresolved_gaps.csv")
        if row.get("stage")
        not in {"runtime_grompp", "active_parameter_provenance"}
    ]
    runtime_messages: list[str] = []
    for label, runtime in (("minimal", minimal_runtime), ("target", target_runtime)):
        for message in _runtime_parameter_messages(runtime):
            runtime_messages.append(message)
            residual_rows.append(
                {
                    "stage": "runtime_grompp",
                    "category": "bonded_or_atom_parameter",
                    "item": label,
                    "origin": "GROMACS runtime parameter lookup",
                    "evidence": message,
                    "status": "unresolved",
                }
            )
    for field, label in (
        ("missing_type_tuple_count", "active bonded-class tuples are missing"),
        ("ambiguous_parameter_match_count", "active parameter matches are ambiguous"),
    ):
        count = int(active_parameter_summary.get(field, 0) or 0)
        if count:
            residual_rows.append(
                {
                    "stage": "active_parameter_provenance",
                    "category": field,
                    "item": str(count),
                    "origin": "active target topology parameter audit",
                    "evidence": label,
                    "status": "unresolved",
                }
            )
    overlay_rows = _read_rows(package_dir / "overlay_application_audit.csv")
    active_rows = _read_rows(package_dir / "active_bonded_parameter_provenance.csv")
    active_macro_counts = {
        row.get("parameter_macro", ""): int(row.get("active_interaction_count", 0))
        for row in active_rows
        if row.get("category") == "improper_dihedral"
        and row.get("parameter_macro")
    }
    for row in overlay_rows:
        if row.get("category") != "improper_parameter":
            continue
        if row.get("item") in active_macro_counts:
            row["occurrence_count"] = active_macro_counts[row["item"]]
            row["occurrence_scope"] = "active_target_topology"
    parameter_gap_rows = _read_rows(
        package_dir / "base_bonded_parameter_gaps.csv"
    )
    for row in parameter_gap_rows:
        if row.get("category") != "improper_parameter":
            continue
        macro = row.get("overlay_item", "")
        if macro in active_macro_counts:
            row["occurrence_count"] = active_macro_counts[macro]
            row["occurrence_scope"] = "active_target_topology"
    _write_rows(
        package_dir / "base_bonded_parameter_gaps.csv",
        parameter_gap_rows,
        PARAMETER_GAP_FIELDS,
    )
    _write_rows(
        package_dir / "overlay_application_audit.csv",
        overlay_rows,
        OVERLAY_FIELDS,
    )
    overlay_json_path = package_dir / "overlay_application_audit.json"
    overlay_json = _read_json(overlay_json_path)
    overlay_json.update(
        {
            "updated_at": utc_timestamp(),
            "rows": overlay_rows,
            "active_occurrence_counts": active_macro_counts,
        }
    )
    write_json(overlay_json_path, overlay_json)
    status = classify_forcefield_suitability(overlay_rows, residual_rows)
    runtime_passed = bool(
        minimal_runtime.get("passed") and target_runtime.get("passed")
    )
    suitability.update(
        {
            "updated_at": utc_timestamp(),
            "status": status,
            "post_overlay_unresolved_count": len(residual_rows),
            "runtime_grompp": {
                "minimal_passed": bool(minimal_runtime.get("passed")),
                "target_passed": bool(target_runtime.get("passed")),
                "parameter_messages": runtime_messages,
                "passed": runtime_passed,
            },
            "active_parameter_provenance": active_parameter_summary,
            "active_overlay_occurrence_counts": active_macro_counts,
            "runnable": runtime_passed and not residual_rows,
            "production_ready": runtime_passed
            and status in {"native", "extended_validated"},
        }
    )
    _write_rows(
        package_dir / "post_overlay_unresolved_gaps.csv",
        residual_rows,
        RESIDUAL_FIELDS,
    )
    _write_rows(
        package_dir / "post_overlay_parameter_gaps.csv",
        [row for row in residual_rows if row["category"] != "atom_type"],
        RESIDUAL_FIELDS,
    )
    write_json(path, suitability)
    return suitability
