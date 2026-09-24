from __future__ import annotations

import argparse
import csv
import json
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Iterable

from .audit import utc_timestamp, write_json
from .clp_ionic_parameter_layer import (
    ANGLES,
    BONDS,
    FOURIER_DIHEDRALS,
    PYRIDINIUM_SOURCE_DOI,
    SOURCE_DOI,
)


def canonical_types(types: Iterable[str]) -> tuple[str, ...]:
    forward = tuple(types)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)


def _parse_gromacs_exact(path: Path) -> dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]]:
    rows: dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]] = {}
    section = ""
    arity = {"bondtypes": 2, "angletypes": 3, "dihedraltypes": 4}
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8", errors="ignore").splitlines(), start=1
    ):
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip().lower()
            continue
        count = arity.get(section)
        if count is None:
            continue
        fields = stripped.split()
        if len(fields) <= count:
            continue
        types = tuple(fields[:count])
        if any(value == "X" for value in types):
            continue
        try:
            function = int(fields[count])
        except ValueError:
            continue
        interaction = {
            "bondtypes": "Bond",
            "angletypes": "Angle",
            "dihedraltypes": "Ryckaert-Bell." if function == 3 else "Periodic",
        }[section]
        key = (interaction, canonical_types(types))
        rows.setdefault(key, []).append(
            {
                "line_number": line_number,
                "types": " ".join(types),
                "function": function,
                "parameters": fields[count + 1 :],
                "source": str(path),
            }
        )
    return rows


def _parse_foyer_exact(path: Path) -> dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]]:
    root = ET.parse(path).getroot()
    rows: dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]] = {}
    specifications = (
        ("HarmonicBondForce", "Bond", 2, "Bond"),
        ("HarmonicAngleForce", "Angle", 3, "Angle"),
        ("RBTorsionForce", "Proper", 4, "Ryckaert-Bell."),
        ("PeriodicTorsionForce", "Proper", 4, "Periodic"),
    )
    for container_name, row_name, arity, interaction in specifications:
        container = root.find(container_name)
        if container is None:
            continue
        for element in container.findall(row_name):
            types = tuple(element.get(f"class{index}", "") for index in range(1, arity + 1))
            if any(not value for value in types):
                continue
            key = (interaction, canonical_types(types))
            rows.setdefault(key, []).append(
                {
                    "types": " ".join(types),
                    "attributes": dict(element.attrib),
                    "source": str(path),
                }
            )
    return rows


def _clp_exact() -> dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]]:
    rows: dict[tuple[str, tuple[str, ...]], list[dict[str, Any]]] = {}
    for values in BONDS:
        types = values[:2]
        doi = PYRIDINIUM_SOURCE_DOI if "XPYN" in types else SOURCE_DOI
        rows.setdefault(("Bond", canonical_types(types)), []).append(
            {"types": " ".join(types), "source": f"CL&P {doi}"}
        )
    for values in ANGLES:
        types = values[:3]
        doi = PYRIDINIUM_SOURCE_DOI if "XPYN" in types else SOURCE_DOI
        rows.setdefault(("Angle", canonical_types(types)), []).append(
            {"types": " ".join(types), "source": f"CL&P {doi}"}
        )
    for values in FOURIER_DIHEDRALS:
        types = values[:4]
        doi = PYRIDINIUM_SOURCE_DOI if "XPYN" in types else SOURCE_DOI
        rows.setdefault(("Ryckaert-Bell.", canonical_types(types)), []).append(
            {
                "types": " ".join(types),
                "source": f"CL&P {doi}; exact OPLS Fourier-to-RB conversion",
            }
        )
    return rows


def _recommended_qm_model(types: tuple[str, ...]) -> str:
    joined = " ".join(types)
    if joined == "HC CT CT NA":
        return "neutral_n_vinylimidazole_cu_state_001_resp_model"
    if "XINA" in types or "CO" in types or "OH" in types:
        return "reduced_plus1_imidazolium_crosslink_endpoint_model"
    return "targeted_reduced_model_required"


def build_resolution_plan(
    missing_audit: Path,
    gromacs_ffbonded: Path,
    foyer_xml: Path,
) -> dict[str, Any]:
    missing = json.loads(missing_audit.read_text(encoding="utf-8"))
    gromacs = _parse_gromacs_exact(gromacs_ffbonded)
    foyer = _parse_foyer_exact(foyer_xml)
    clp = _clp_exact()
    records: list[dict[str, Any]] = []
    for row in missing.get("canonical_missing_parameters", []):
        interaction = str(row["interaction"])
        types = tuple(str(row["canonical_bonded_type_tuple"]).split())
        key = (interaction, canonical_types(types))
        exact_gromacs = gromacs.get(key, [])
        exact_foyer = foyer.get(key, [])
        exact_clp = clp.get(key, [])
        if exact_gromacs:
            status = "exact_native_gromacs"
        elif exact_clp:
            status = "exact_primary_clp_extension"
        elif exact_foyer:
            status = "exact_foyer_xml_candidate_provenance_review_required"
        else:
            status = "unresolved_targeted_qm_required"
        records.append(
            {
                **row,
                "canonical_bonded_type_tuple": " ".join(key[1]),
                "resolution_status": status,
                "native_gromacs_exact_matches": exact_gromacs,
                "clp_exact_matches": exact_clp,
                "foyer_xml_exact_matches": exact_foyer,
                "recommended_qm_model": _recommended_qm_model(key[1]),
            }
        )
    status_counts: dict[str, int] = {}
    for row in records:
        status = str(row["resolution_status"])
        status_counts[status] = status_counts.get(status, 0) + 1
    return {
        "created_at": utc_timestamp(),
        "phase": "bonded_parameter_source_resolution",
        "missing_parameter_audit": str(missing_audit),
        "gromacs_ffbonded": str(gromacs_ffbonded),
        "foyer_xml": str(foyer_xml),
        "canonical_requirement_count": len(records),
        "status_counts": status_counts,
        "requirements": records,
        "accepted": all(
            row["resolution_status"]
            in {"exact_native_gromacs", "exact_primary_clp_extension"}
            for row in records
        ),
        "policy": (
            "Foyer XML exact matches are candidates, not accepted production "
            "parameters, until their parameter provenance is reviewed."
        ),
    }


def write_resolution_plan(plan: dict[str, Any], out_json: Path, out_csv: Path) -> None:
    write_json(out_json, plan)
    fields = [
        "interaction",
        "canonical_bonded_type_tuple",
        "central_bond_or_angle_center",
        "context",
        "occurrence_count",
        "resolution_status",
        "recommended_qm_model",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in plan["requirements"]:
            writer.writerow({field: row.get(field, "") for field in fields})


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit exact bonded-parameter sources for a grompp missing-parameter report."
    )
    parser.add_argument("--missing-audit", type=Path, required=True)
    parser.add_argument("--gromacs-ffbonded", type=Path, required=True)
    parser.add_argument("--foyer-xml", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-csv", type=Path, required=True)
    args = parser.parse_args()
    plan = build_resolution_plan(
        args.missing_audit, args.gromacs_ffbonded, args.foyer_xml
    )
    write_resolution_plan(plan, args.out_json, args.out_csv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
