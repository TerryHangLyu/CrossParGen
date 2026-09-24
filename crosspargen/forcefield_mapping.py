from __future__ import annotations

import csv
import hashlib
import math
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

from .audit import utc_timestamp, write_json


_ATOMIC_NUMBERS = {
    "H": 1,
    "Li": 3,
    "B": 5,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "Na": 11,
    "Mg": 12,
    "Al": 13,
    "Si": 14,
    "P": 15,
    "S": 16,
    "Cl": 17,
    "K": 19,
    "Ca": 20,
    "Fe": 26,
    "Cu": 29,
    "Zn": 30,
    "Br": 35,
    "I": 53,
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_gromacs_atomtype_rows(path: Path) -> dict[str, list[dict[str, Any]]]:
    """Parse GROMACS OPLS atom-type rows without hiding duplicate names."""
    rows: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1
    ):
        body = raw.partition(";")[0].strip()
        if not body or body.startswith(("#", "[")):
            continue
        fields = body.split()
        if len(fields) < 8:
            continue
        try:
            row = {
                "atom_type": fields[0],
                "bonded_class": fields[1],
                "atomic_number": int(fields[2]),
                "mass": float(fields[3]),
                "stock_charge": float(fields[4]),
                "particle_type": fields[5],
                "sigma_nm": float(fields[6]),
                "epsilon_kj_mol": float(fields[7]),
                "source_line_number": line_number,
                "source_row": raw,
            }
        except ValueError as exc:
            raise ValueError(
                f"Malformed GROMACS atom-type row at {path}:{line_number}: {raw}"
            ) from exc
        rows[row["atom_type"]].append(row)
    return dict(rows)


def _gromacs_row_signature(row: dict[str, Any]) -> tuple[Any, ...]:
    return (
        row["bonded_class"],
        row["atomic_number"],
        row["mass"],
        row["stock_charge"],
        row["particle_type"],
        row["sigma_nm"],
        row["epsilon_kj_mol"],
    )


def require_unique_gromacs_atomtype_rows(
    path: Path, atom_types: Iterable[str]
) -> dict[str, dict[str, Any]]:
    """Return exact rows for active types and reject missing/conflicting names."""
    parsed = parse_gromacs_atomtype_rows(path)
    resolved: dict[str, dict[str, Any]] = {}
    errors: list[str] = []
    for atom_type in sorted(set(atom_types)):
        candidates = parsed.get(atom_type, [])
        signatures = {_gromacs_row_signature(row) for row in candidates}
        if not candidates:
            errors.append(f"{atom_type}: no exact GROMACS atom-type row")
        elif len(signatures) != 1:
            lines = [row["source_line_number"] for row in candidates]
            errors.append(
                f"{atom_type}: conflicting GROMACS rows at lines {lines}"
            )
        else:
            resolved[atom_type] = {
                **candidates[0],
                "matching_source_line_numbers": [
                    row["source_line_number"] for row in candidates
                ],
                "duplicate_identical_row_count": len(candidates) - 1,
            }
    if errors:
        raise ValueError("; ".join(errors))
    return resolved


def _parse_foyer_xml(path: Path) -> tuple[
    dict[str, list[dict[str, Any]]], dict[str, list[dict[str, Any]]]
]:
    root = ET.parse(path).getroot()
    definitions: dict[str, list[dict[str, Any]]] = defaultdict(list)
    nonbonded: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for node in root.findall(".//AtomTypes/Type"):
        name = node.get("name", "")
        if name:
            definitions[name].append(
                {
                    "atom_type": name,
                    "class": node.get("class", ""),
                    "element": node.get("element", ""),
                    "mass": float(node.get("mass", "nan")),
                    "smarts": node.get("def", ""),
                    "description": node.get("desc", ""),
                    "doi": node.get("doi", ""),
                }
            )
    for node in root.findall(".//NonbondedForce/Atom"):
        name = node.get("type", "")
        if name:
            nonbonded[name].append(
                {
                    "atom_type": name,
                    "stock_charge": float(node.get("charge", "nan")),
                    "sigma_nm": float(node.get("sigma", "nan")),
                    "epsilon_kj_mol": float(node.get("epsilon", "nan")),
                }
            )
    return dict(definitions), dict(nonbonded)


def _close(left: float, right: float, tolerance: float = 1.0e-6) -> bool:
    return math.isclose(left, right, rel_tol=0.0, abs_tol=tolerance)


def build_foyer_gromacs_type_mapping(
    *,
    active_atoms: list[dict[str, str]],
    foyer_xml: Path,
    gromacs_ffnonbonded: Path,
    foyer_version: str | None = None,
    external_type_registry: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Resolve active Foyer identities onto exact GROMACS bonded classes."""
    foyer_definitions, foyer_nonbonded = _parse_foyer_xml(foyer_xml)
    external_type_registry = external_type_registry or {}
    gromacs_rows = parse_gromacs_atomtype_rows(gromacs_ffnonbonded)
    occurrences: dict[str, list[dict[str, str]]] = defaultdict(list)
    for atom in active_atoms:
        occurrences[atom["atom_type"]].append(atom)

    rows: list[dict[str, Any]] = []
    for atom_type in sorted(occurrences):
        external = external_type_registry.get(atom_type)
        if external:
            definitions = [
                {
                    "atom_type": atom_type,
                    "class": external["class"],
                    "element": external["element"],
                    "mass": float(external["mass"]),
                    "smarts": external.get("smarts", ""),
                    "description": external.get("description", ""),
                    "doi": external.get("doi", ""),
                }
            ]
            foyer_nb_rows = [
                {
                    "atom_type": atom_type,
                    "stock_charge": float(external["stock_charge"]),
                    "sigma_nm": float(external["sigma_nm"]),
                    "epsilon_kj_mol": float(external["epsilon_kj_mol"]),
                }
            ]
        else:
            definitions = foyer_definitions.get(atom_type, [])
            foyer_nb_rows = foyer_nonbonded.get(atom_type, [])
        gmx_candidates = gromacs_rows.get(atom_type, [])
        gmx_signatures = {
            _gromacs_row_signature(candidate) for candidate in gmx_candidates
        }
        problems: list[str] = []
        warnings: list[str] = []
        if len(definitions) != 1:
            problems.append(f"foyer_definition_count={len(definitions)}")
        if len(foyer_nb_rows) != 1:
            problems.append(f"foyer_nonbonded_count={len(foyer_nb_rows)}")
        if not gmx_candidates:
            problems.append("gromacs_exact_row_missing")
        elif len(gmx_signatures) != 1:
            problems.append("gromacs_exact_row_conflicting_duplicates")

        foyer_definition = definitions[0] if len(definitions) == 1 else {}
        foyer_nb = foyer_nb_rows[0] if len(foyer_nb_rows) == 1 else {}
        gmx = gmx_candidates[0] if len(gmx_signatures) == 1 else {}
        if foyer_definition and gmx:
            expected_atomic_number = _ATOMIC_NUMBERS.get(
                str(foyer_definition["element"])
            )
            if expected_atomic_number is None:
                problems.append("foyer_element_has_no_atomic_number_mapping")
            elif expected_atomic_number != gmx["atomic_number"]:
                problems.append("element_atomic_number_mismatch")
            if not _close(foyer_definition["mass"], gmx["mass"], 1.0e-4):
                problems.append("mass_mismatch")

            assigned_elements = {
                atom.get("element", "")
                for atom in occurrences[atom_type]
                if atom.get("element", "")
            }
            if assigned_elements and assigned_elements != {
                foyer_definition["element"]
            }:
                problems.append("assigned_element_mismatch")

        zero_lj_sigma_difference = False
        if foyer_nb and gmx:
            if not _close(foyer_nb["stock_charge"], gmx["stock_charge"]):
                problems.append("stock_charge_mismatch")
            if not _close(foyer_nb["epsilon_kj_mol"], gmx["epsilon_kj_mol"]):
                problems.append("epsilon_mismatch")
            if not _close(foyer_nb["sigma_nm"], gmx["sigma_nm"]):
                if _close(foyer_nb["epsilon_kj_mol"], 0.0) and _close(
                    gmx["epsilon_kj_mol"], 0.0
                ):
                    zero_lj_sigma_difference = True
                    warnings.append("zero_epsilon_sigma_difference_is_force_inert")
                else:
                    problems.append("force_bearing_sigma_mismatch")

        row = {
            "atom_type": atom_type,
            "assignment_origin": (
                external.get("assignment_origin", "external_parameter_layer")
                if external
                else "foyer"
            ),
            "active_atom_count": len(occurrences[atom_type]),
            "active_locations": ";".join(
                sorted(
                    f"{atom.get('residue', '?')}:{atom.get('atom_name', '?')}"
                    for atom in occurrences[atom_type]
                )
            ),
            "foyer_class": foyer_definition.get("class", ""),
            "foyer_element": foyer_definition.get("element", ""),
            "foyer_mass": foyer_definition.get("mass", ""),
            "foyer_smarts": foyer_definition.get("smarts", ""),
            "foyer_description": foyer_definition.get("description", ""),
            "foyer_stock_charge": foyer_nb.get("stock_charge", ""),
            "foyer_sigma_nm": foyer_nb.get("sigma_nm", ""),
            "foyer_epsilon_kj_mol": foyer_nb.get("epsilon_kj_mol", ""),
            "gromacs_bonded_class": gmx.get("bonded_class", ""),
            "gromacs_atomic_number": gmx.get("atomic_number", ""),
            "gromacs_mass": gmx.get("mass", ""),
            "gromacs_stock_charge": gmx.get("stock_charge", ""),
            "gromacs_particle_type": gmx.get("particle_type", ""),
            "gromacs_sigma_nm": gmx.get("sigma_nm", ""),
            "gromacs_epsilon_kj_mol": gmx.get("epsilon_kj_mol", ""),
            "gromacs_source_line_numbers": ";".join(
                str(candidate["source_line_number"])
                for candidate in gmx_candidates
            ),
            "class_projection": (
                f"{foyer_definition.get('class', '')} -> "
                f"{gmx.get('bonded_class', '')}"
            ),
            "class_names_differ": bool(
                foyer_definition
                and gmx
                and foyer_definition.get("class") != gmx.get("bonded_class")
            ),
            "zero_lj_sigma_difference": zero_lj_sigma_difference,
            "problems": ";".join(problems),
            "warnings": ";".join(warnings),
            "status": "resolved" if not problems else "unresolved",
        }
        rows.append(row)

    unresolved = [row for row in rows if row["status"] != "resolved"]
    return {
        "created_at": utc_timestamp(),
        "phase": "foyer_atom_type_to_gromacs_bonded_class_mapping",
        "policy": [
            "Foyer assigns the exact atom-type identity.",
            "An explicitly registered state-specific external parameter layer may supersede a native Foyer identity and must retain separate provenance.",
            "The same name must resolve to one non-conflicting GROMACS ffnonbonded.itp row.",
            "The bonded class from that GROMACS row is the sole class used for GROMACS bonded lookup.",
            "Bonded parameters remain sourced from GROMACS ffbonded.itp and are finally validated by grompp.",
            "RESP charges replace stock force-field charges in generated RTP residues.",
        ],
        "foyer_version": foyer_version,
        "external_type_registry_count": len(external_type_registry),
        "active_external_type_count": sum(
            row["assignment_origin"] != "foyer" for row in rows
        ),
        "foyer_xml": str(foyer_xml),
        "foyer_xml_sha256": _sha256(foyer_xml),
        "gromacs_ffnonbonded": str(gromacs_ffnonbonded),
        "gromacs_ffnonbonded_sha256": _sha256(gromacs_ffnonbonded),
        "active_atom_count": len(active_atoms),
        "active_type_count": len(rows),
        "class_projection_difference_count": sum(
            bool(row["class_names_differ"]) for row in rows
        ),
        "zero_lj_sigma_difference_count": sum(
            bool(row["zero_lj_sigma_difference"]) for row in rows
        ),
        "unresolved_count": len(unresolved),
        "unresolved": unresolved,
        "rows": rows,
        "accepted": bool(rows) and not unresolved,
    }


def write_foyer_gromacs_type_mapping_audit(
    package_dir: Path,
    *,
    active_atoms: list[dict[str, str]],
    foyer_xml: Path,
    gromacs_ffnonbonded: Path,
    foyer_version: str | None = None,
    external_type_registry: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    audit = build_foyer_gromacs_type_mapping(
        active_atoms=active_atoms,
        foyer_xml=foyer_xml,
        gromacs_ffnonbonded=gromacs_ffnonbonded,
        foyer_version=foyer_version,
        external_type_registry=external_type_registry,
    )
    json_path = package_dir / "foyer_gromacs_type_mapping_audit.json"
    csv_path = package_dir / "foyer_gromacs_type_mapping_audit.csv"
    write_json(json_path, audit)
    rows = audit["rows"]
    if rows:
        with csv_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    audit["csv"] = str(csv_path)
    write_json(json_path, audit)
    return audit
