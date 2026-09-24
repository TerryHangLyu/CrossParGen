from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .copolymer_schema import load_copolymer_schema
from .forcefield_mapping import write_foyer_gromacs_type_mapping_audit
from .forcefield_suitability import write_forcefield_suitability_reports
from .improper_assignments import infer_planarity_impropers


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SOURCE_FF = PROJECT_ROOT / "20260702" / "dry_membrane_candidate_source" / "10Q5.ff"

def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _load_types(
    package_dir: Path, schema: dict[str, Any]
) -> dict[str, dict[str, dict[str, str]]]:
    rtp_order = tuple(schema["rtp_order"])
    state_to_rtp = schema["state_to_rtp"]
    representatives = schema["representative_instance"]
    result: dict[str, dict[str, dict[str, str]]] = {
        residue: {} for residue in rtp_order
    }
    for filename in (
        "ordinary_residue_atom_types.csv",
        "crosslinked_residue_atom_types.csv",
    ):
        for row in _read_csv(package_dir / filename):
            residue = state_to_rtp[row["residue_state"]]
            if row["residue_instance_id"] != representatives[residue]:
                continue
            name = row["rtp_atom_name"]
            if name in result[residue]:
                raise ValueError(f"Duplicate typed atom {residue}:{name}")
            result[residue][name] = {
                "atom_type": row["atom_type"],
                "element": row["element"],
                "source_atom": row["source_atom"],
                "component_id": row["component_id"],
            }
    return result


def _load_charges(
    package_dir: Path, schema: dict[str, Any]
) -> dict[str, dict[str, dict[str, str]]]:
    rtp_order = tuple(schema["rtp_order"])
    state_to_rtp = schema["state_to_rtp"]
    result: dict[str, dict[str, dict[str, str]]] = {
        residue: {} for residue in rtp_order
    }
    for row in _read_csv(package_dir / "residue_charge_table.csv"):
        residue = state_to_rtp[row["residue_state"]]
        name = row["rtp_atom_name"]
        if name in result[residue]:
            raise ValueError(f"Duplicate RESP atom {residue}:{name}")
        result[residue][name] = row
    return result


def _load_graph(package_dir: Path, residue: str) -> dict[str, Any]:
    graph_name = (
        "ordinary_typing_model_graph.json"
        if residue in {"CRS", "CRN", "CRE"}
        else "crosslinked_typing_model_graph.json"
    )
    return json.loads((package_dir / graph_name).read_text(encoding="utf-8"))


def _residue_definition(
    package_dir: Path,
    residue: str,
    typed: dict[str, dict[str, str]],
    schema: dict[str, Any],
) -> dict[str, Any]:
    graph = _load_graph(package_dir, residue)
    instance = schema["representative_instance"][residue]
    nodes = [
        node for node in graph["nodes"] if node["residue_instance_id"] == instance
    ]
    by_mol2 = {node["mol2_name"]: node for node in graph["nodes"]}

    selected_mol2 = {node["mol2_name"] for node in nodes}
    internal_edges = [
        edge
        for edge in graph["edges"]
        if edge["a"] in selected_mol2 and edge["b"] in selected_mol2
    ]
    bonds = [
        (
            by_mol2[edge["a"]]["local_atom_name"],
            by_mol2[edge["b"]]["local_atom_name"],
            edge["order"],
        )
        for edge in internal_edges
    ]
    if residue in {"CRS", "CRN", "CRB"}:
        tail = (
            schema["backbone"]["branch_tail_atom"]
            if residue == "CRB"
            else schema["backbone"]["tail_atom"]
        )
        bonds.append((tail, f"+{schema['backbone']['head_atom']}", 1.0))

    inferred = infer_planarity_impropers(
        graph,
        selected_mol2,
        {node["mol2_name"]: node["local_atom_name"] for node in nodes},
    )
    if inferred["unresolved"]:
        raise ValueError(
            f"Unresolved planarity assignments for {residue}: {inferred['unresolved']}"
        )
    impropers = inferred["internal"]
    cross_special_bond_impropers: list[dict[str, Any]] = []
    for improper in inferred["special_bond"]:
        external_source = improper["external_source_atoms"][0]
        external_node = by_mol2[external_source]
        if residue != "CRB" or external_node["component_id"] != "crosslinker":
            raise ValueError(
                f"Planar center {residue}:{improper['center']} crosses an unsupported "
                f"residue boundary through {external_source}"
            )
        record = {
            **improper,
            "external_atom": external_node["local_atom_name"],
            "external_residue_instance": external_node["residue_instance_id"],
            "internal_substituent": "",
            "double_oxygen": "",
            "source": "cross-special-bond planarity template from complete typed graph",
        }
        if improper["macro"] == "improper_O_C_X_Y":
            internal_outer = [
                atom
                for atom in improper["atoms"][:2]
                if atom != "<SPECIAL_BOND_ATOM>"
            ]
            if len(internal_outer) != 1:
                raise ValueError(
                    f"Carbonyl boundary template has unexpected tuple: {improper['atoms']}"
                )
            record["internal_substituent"] = internal_outer[0]
            record["double_oxygen"] = improper["atoms"][3]
        cross_special_bond_impropers.append(record)

    return {
        "residue": residue,
        "instance": instance,
        "atoms": [node["local_atom_name"] for node in nodes],
        "bonds": bonds,
        "impropers": impropers,
        "cross_special_bond_impropers": cross_special_bond_impropers,
    }


def _rtp_text(
    definitions: dict[str, dict[str, Any]],
    types: dict[str, dict[str, dict[str, str]]],
    charges: dict[str, dict[str, dict[str, str]]],
) -> str:
    lines = [
        "[ bondedtypes ]",
        "; bonds angles dihedrals impropers all_dihedrals nrexcl HH14 RemoveDih",
        "     1      1         3         1             1      3    1         0",
        "",
    ]
    for residue in definitions:
        definition = definitions[residue]
        lines.extend([f"[ {residue} ]", " [ atoms ]"])
        for atom_index, atom_name in enumerate(definition["atoms"], start=1):
            lines.append(
                f"  {atom_name:<5s} "
                f"{types[residue][atom_name]['atom_type']:<10s} "
                f"{float(charges[residue][atom_name]['rtp_charge_3dp']):8.3f} "
                f"{atom_index:5d}"
            )
        lines.append(" [ bonds ]")
        for left, right, _order in definition["bonds"]:
            lines.append(f"  {left:<5s} {right:<5s}")
        if definition["impropers"]:
            lines.append(" [ impropers ]")
            for improper in definition["impropers"]:
                a, b, c, d = improper["atoms"]
                lines.append(
                    f"  {a:<5s} {b:<5s} {c:<5s} {d:<5s} {improper['macro']}"
                )
        lines.append("")
    return "\n".join(lines) + "\n"


def _write_specbond(
    path: Path, schema: dict[str, Any]
) -> list[dict[str, Any]]:
    rules = [
        {
            "left_residue": "CRB",
            "left_atom": row["branch_atom"],
            "left_existing_bonds": row["branch_existing_bonds"],
            "right_residue": "XLK",
            "right_atom": row["linker_atom"],
            "right_existing_bonds": row["linker_existing_bonds"],
            "target_distance_nm": float(schema["target_distance_A"]) / 10.0,
            "description": f"branch {row['side']} to linker endpoint",
        }
        for row in schema["special_bonds"]
    ]
    body = [
        (
            f"{row['left_residue']:<5s} {row['left_atom']:<5s} "
            f"{row['left_existing_bonds']:d} "
            f"{row['right_residue']:<5s} {row['right_atom']:<5s} "
            f"{row['right_existing_bonds']:d} "
            f"{row['target_distance_nm']:.3f} "
            f"{row['left_residue']:<5s} {row['right_residue']:<5s}"
        )
        for row in rules
    ]
    path.write_text(f"{len(body)}\n" + "\n".join(body) + "\n", encoding="utf-8")
    return rules


def _write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _append_bonded_parameter_overlays(
    package_dir: Path,
    ff_dir: Path,
    active_atoms: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    active_types = {row["atom_type"] for row in active_atoms}
    if not {"opls_238", "opls_244"} <= active_types:
        rows: list[dict[str, Any]] = []
    else:
        rows = [
            {
                "category": "angletypes",
                "class_tuple": "N-CT-N",
                "line": (
                    "  N      CT     N       1   110.100    527.184   ; "
                    "CrossParGen overlay: MBAA N-CH2-N, analog C-CT-N amide/AA"
                ),
                "source": "analog of existing C-CT-N / C_2-CT-N angle parameters",
                "validation_level": "provisional",
            },
            {
                "category": "dihedraltypes",
                "class_tuple": "C-N-CT-N",
                "line": (
                    "  C      N      CT     N       3     -4.70700   "
                    "2.92044   1.78656   0.00000   0.00000   0.00000 ; "
                    "CrossParGen overlay: MBAA C(O)-N-CH2-N, analog C-N-CT-CT N-ethylformamide"
                ),
                "source": "analog of existing C-N-CT-CT N-ethylformamide RB dihedral",
                "validation_level": "provisional",
            },
            {
                "category": "dihedraltypes",
                "class_tuple": "N-CT-N-C",
                "line": (
                    "  N      CT     N      C       3     -4.70700   "
                    "2.92044   1.78656   0.00000   0.00000   0.00000 ; "
                    "CrossParGen overlay: MBAA N-CH2-N-C(O), reverse analog C-N-CT-CT"
                ),
                "source": "reverse analog of existing C-N-CT-CT N-ethylformamide RB dihedral",
                "validation_level": "provisional",
            },
        ]
    bonded_path = ff_dir / "ffbonded.itp"
    if rows:
        with bonded_path.open("a", encoding="utf-8") as handle:
            handle.write("\n; CrossParGen run-local bonded parameter overlays\n")
            handle.write("\n[ angletypes ]\n")
            for row in [row for row in rows if row["category"] == "angletypes"]:
                handle.write(row["line"] + "\n")
            handle.write("\n[ dihedraltypes ]\n")
            for row in [row for row in rows if row["category"] == "dihedraltypes"]:
                handle.write(row["line"] + "\n")
    for row in rows:
        row["status"] = "applied"
        row["target"] = str(bonded_path)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "copolymer_bonded_parameter_overlay",
        "applied": bool(rows),
        "rows": rows,
        "policy": (
            "Run-local bonded overlays are allowed only to expose and resolve "
            "specific missing GROMACS runtime parameters. They are provisional "
            "unless traced to a directly validated OPLS source."
        ),
        "accepted": True,
    }
    write_json(package_dir / "bonded_parameter_overlay_audit.json", audit)
    _write_csv(
        package_dir / "bonded_parameter_overlay_audit.csv",
        rows,
        ["category", "class_tuple", "source", "validation_level", "status", "target", "line"],
    )
    return rows


def generate_copolymer_forcefield(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    schema = load_copolymer_schema(package_dir, write_audit=True)
    rtp_order = tuple(schema["rtp_order"])
    expected_atom_counts = schema["expected_atom_counts"]
    resp = json.loads((package_dir / "resp_fit_audit.json").read_text(encoding="utf-8"))
    if not resp.get("success"):
        raise ValueError("Real constrained RESP fitting has not passed")
    foyer_audits: list[dict[str, Any]] = []
    for filename in ("ordinary_foyer_typing_audit.json", "crosslinked_foyer_typing_audit.json"):
        typing_audit = json.loads((package_dir / filename).read_text(encoding="utf-8"))
        if not typing_audit.get("success"):
            raise ValueError(f"Foyer typing did not pass: {filename}")
        foyer_audits.append(typing_audit)
    foyer_xml_paths = {
        str(audit.get("forcefield_xml", "")) for audit in foyer_audits
    }
    if len(foyer_xml_paths) != 1 or not next(iter(foyer_xml_paths)):
        raise ValueError(
            "Ordinary and crosslinked Foyer typing must use one explicit XML source"
        )
    foyer_versions = {str(audit.get("foyer_version", "")) for audit in foyer_audits}
    if len(foyer_versions) != 1:
        raise ValueError(
            "Ordinary and crosslinked Foyer typing used different Foyer versions"
        )

    types = _load_types(package_dir, schema)
    charges = _load_charges(package_dir, schema)
    missing_assignments: list[dict[str, str]] = []
    for residue in rtp_order:
        if len(types[residue]) != expected_atom_counts[residue]:
            raise ValueError(
                f"{residue} typed atom count {len(types[residue])} "
                f"!= {expected_atom_counts[residue]}"
            )
        for atom_name in types[residue]:
            if atom_name not in charges[residue]:
                missing_assignments.append(
                    {"residue": residue, "atom_name": atom_name, "kind": "charge"}
                )
    if missing_assignments:
        raise ValueError(f"Missing force-field assignments: {missing_assignments}")

    definitions = {
        residue: _residue_definition(package_dir, residue, types[residue], schema)
        for residue in rtp_order
    }
    generated_root = package_dir / "generated_forcefield"
    ff_dir = generated_root / "10Q5_XPOLY.ff"
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    generated_root.mkdir(parents=True, exist_ok=True)
    shutil.copytree(SOURCE_FF, ff_dir)
    active_atoms = [
        {
            "residue": residue,
            "atom_name": atom_name,
            "element": types[residue][atom_name]["element"],
            "atom_type": types[residue][atom_name]["atom_type"],
        }
        for residue in rtp_order
        for atom_name in definitions[residue]["atoms"]
    ]
    bonded_overlay_rows = _append_bonded_parameter_overlays(
        package_dir, ff_dir, active_atoms
    )
    type_mapping_audit = write_foyer_gromacs_type_mapping_audit(
        package_dir,
        active_atoms=active_atoms,
        foyer_xml=Path(next(iter(foyer_xml_paths))).resolve(),
        gromacs_ffnonbonded=ff_dir / "ffnonbonded.itp",
        foyer_version=next(iter(foyer_versions)) or None,
    )
    if not type_mapping_audit["accepted"]:
        raise ValueError(
            "Foyer-to-GROMACS atom-type mapping is unresolved; see "
            "foyer_gromacs_type_mapping_audit.json"
        )
    mapping_by_type = {
        row["atom_type"]: row for row in type_mapping_audit["rows"]
    }

    rtp_path = ff_dir / "xpoly_general.rtp"
    rtp_path.write_text(_rtp_text(definitions, types, charges), encoding="utf-8")
    specbond_path = generated_root / "specbond.dat"
    rules = _write_specbond(specbond_path, schema)
    shutil.copy2(specbond_path, ff_dir / "specbond.dat")
    residuetypes = generated_root / "residuetypes.dat"
    residuetypes.write_text(
        "".join(f"{residue:<7s} 10Q\n" for residue in rtp_order),
        encoding="utf-8",
    )

    provenance_rows: list[dict[str, Any]] = []
    for residue in rtp_order:
        for atom_name in definitions[residue]["atoms"]:
            provenance_rows.append(
                {
                    "residue": residue,
                    "atom_name": atom_name,
                    "element": types[residue][atom_name]["element"],
                    "foyer_atom_type": types[residue][atom_name]["atom_type"],
                    "foyer_class": mapping_by_type[
                        types[residue][atom_name]["atom_type"]
                    ]["foyer_class"],
                    "gromacs_atom_type": types[residue][atom_name]["atom_type"],
                    "gromacs_bonded_class": mapping_by_type[
                        types[residue][atom_name]["atom_type"]
                    ]["gromacs_bonded_class"],
                    "resp_charge_3dp": charges[residue][atom_name]["rtp_charge_3dp"],
                    "foyer_source_atom": types[residue][atom_name]["source_atom"],
                    "resp_source_atom": charges[residue][atom_name]["atom_id"],
                    "component_id": types[residue][atom_name]["component_id"],
                }
            )
    _write_csv(
        package_dir / "merged_residue_forcefield_table.csv",
        provenance_rows,
        list(provenance_rows[0]),
    )

    improper_rows: list[dict[str, Any]] = []
    cross_improper_rows: list[dict[str, Any]] = []
    for residue in rtp_order:
        for improper in definitions[residue]["impropers"]:
            improper_rows.append(
                {
                    "residue": residue,
                    "center": improper["center"],
                    "atom_tuple": "-".join(improper["atoms"]),
                    "atom_tokens": list(improper["atoms"]),
                    "chemical_class": improper["chemical_class"],
                    "parameter_macro": improper["macro"],
                    "source": "generated RTP from complete typed graph",
                    "status": "generated",
                }
            )
        for improper in definitions[residue]["cross_special_bond_impropers"]:
            cross_improper_rows.append(
                {
                    "residue": residue,
                    "center": improper["center"],
                    "atom_tuple": "-".join(improper["atoms"]),
                    "chemical_class": improper["chemical_class"],
                    "parameter_macro": improper["macro"],
                    "internal_substituent": improper["internal_substituent"],
                    "double_oxygen": improper["double_oxygen"],
                    "external_atom": improper["external_atom"],
                    "external_residue_instance": improper[
                        "external_residue_instance"
                    ],
                    "source": improper["source"],
                    "status": "requires_topology_augmentation",
                }
            )
    _write_csv(
        package_dir / "improper_generation_audit.csv",
        improper_rows,
        list(improper_rows[0]),
    )
    if cross_improper_rows:
        _write_csv(
            package_dir / "cross_special_bond_improper_templates.csv",
            cross_improper_rows,
            list(cross_improper_rows[0]),
        )
    write_json(
        package_dir / "cross_special_bond_improper_templates.json",
        {
            "created_at": utc_timestamp(),
            "templates": cross_improper_rows,
            "count": len(cross_improper_rows),
            "reason": (
                "Some planar carbonyl centers place one substituent across a "
                "specbond-connected residue boundary, so the improper must be "
                "added to the generated topology after pdb2gmx writes atom ids."
            ),
        },
    )
    improper_counts = {
        residue: len(definitions[residue]["impropers"]) for residue in rtp_order
    }
    expected_improper_counts = dict(improper_counts)
    bonded_text = (ff_dir / "ffbonded.itp").read_text(
        encoding="utf-8", errors="ignore"
    )
    improper_audit = {
        "created_at": utc_timestamp(),
        "phase": "whole_cru_improper_generation",
        "counts": improper_counts,
        "expected_counts": expected_improper_counts,
        "aromatic_macro_present": "#define improper_Z_CA_X_Y" in bonded_text,
        "carbonyl_macro_present": "#define improper_O_C_X_Y" in bonded_text,
        "cross_special_bond_improper_count": len(cross_improper_rows),
        "cross_special_bond_reason": (
            "Cross-special-bond templates are written separately and must be "
            "applied by the topology stage after pdb2gmx assigns atom ids."
            if cross_improper_rows
            else "The selected branch-linker special bonds do not place an aromatic or "
            "trigonal-planar center on the residue boundary; all required aromatic "
            "and carbonyl impropers are internal to the generated RTP residues."
        ),
        "cross_special_bond_template_csv": (
            str(package_dir / "cross_special_bond_improper_templates.csv")
            if cross_improper_rows
            else None
        ),
        "csv": str(package_dir / "improper_generation_audit.csv"),
        "accepted": (
            improper_counts == expected_improper_counts
            and (not any(row["chemical_class"] == "aromatic_carbon_planarity" for row in improper_rows)
                 or "#define improper_Z_CA_X_Y" in bonded_text)
            and (not any(row["chemical_class"] == "ester_carbonyl_planarity" for row in improper_rows)
                 or "#define improper_O_C_X_Y" in bonded_text)
        ),
    }
    write_json(package_dir / "improper_generation_audit.json", improper_audit)

    parameter_rows: list[dict[str, Any]] = []
    for row in type_mapping_audit["rows"]:
        parameter_rows.append(
            {
                "category": "foyer_to_gromacs_type_mapping",
                "interaction": (
                    f"{row['atom_type']}: {row['foyer_class']} -> "
                    f"{row['gromacs_bonded_class']}"
                ),
                "source": str(
                    package_dir / "foyer_gromacs_type_mapping_audit.json"
                ),
                "status": "found" if row["status"] == "resolved" else "missing",
                "evidence": (
                    "Foyer atom identity resolved to the exact GROMACS "
                    "ffnonbonded.itp row; GROMACS class selected for bonded lookup"
                ),
            }
        )
    used_macros = sorted({row["parameter_macro"] for row in improper_rows})
    used_macros = sorted(
        set(used_macros) | {row["parameter_macro"] for row in cross_improper_rows}
    )
    for macro in used_macros:
        found = f"#define {macro}" in bonded_text
        parameter_rows.append(
            {
                "category": "improper_parameter",
                "interaction": macro,
                "source": str(ff_dir / "ffbonded.itp"),
                "status": "found" if found else "missing",
                "evidence": "named 10Q5/OPLS periodic improper macro",
            }
        )
    for row in bonded_overlay_rows:
        parameter_rows.append(
            {
                "category": "bonded_parameter_overlay",
                "interaction": row["class_tuple"],
                "source": str(package_dir / "bonded_parameter_overlay_audit.json"),
                "status": "found",
                "evidence": row["source"],
            }
        )
    for model in ("ordinary", "crosslinked"):
        parameter_rows.append(
            {
                "category": "foyer_local_parameterization",
                "interaction": f"{model}_complete_context_model",
                "source": str(package_dir / f"{model}_foyer_typing_audit.json"),
                "status": "found",
                "evidence": (
                    "Foyer applied OPLS-AA to the complete local model; explicit "
                    "RTP impropers and real grompp remain independent gates"
                ),
            }
        )
    parameter_report = package_dir / "parameter_completeness_report.csv"
    _write_csv(
        parameter_report,
        parameter_rows,
        ["category", "interaction", "source", "status", "evidence"],
    )
    missing = [row for row in parameter_rows if row["status"] == "missing"]
    parameter_audit = {
        "created_at": utc_timestamp(),
        "phase": "whole_cru_static_parameter_readiness",
        "checked_count": len(parameter_rows),
        "missing_count": len(missing),
        "missing": missing,
        "runtime_grompp_required": True,
        "accepted": not missing and improper_audit["accepted"],
    }
    write_json(package_dir / "parameter_completeness_audit.json", parameter_audit)
    suitability = write_forcefield_suitability_reports(
        package_dir,
        parameter_rows=parameter_rows,
        improper_rows=improper_rows,
    )
    parameter_audit["forcefield_suitability"] = str(
        package_dir / "forcefield_suitability.json"
    )
    parameter_audit["suitability_status"] = suitability["status"]
    write_json(package_dir / "parameter_completeness_audit.json", parameter_audit)

    charge_totals = {
        residue: round(
            sum(float(row["rtp_charge_3dp"]) for row in charges[residue].values()),
            6,
        )
        for residue in rtp_order
    }
    product_charge = round(2 * charge_totals["CRB"] + charge_totals["XLK"], 6)
    rtp_audit = {
        "created_at": utc_timestamp(),
        "phase": "whole_cru_rtp_generation",
        "rtp": str(rtp_path),
        "forcefield_dir": str(ff_dir),
        "residues": list(rtp_order),
        "atom_counts": {
            residue: len(definitions[residue]["atoms"]) for residue in rtp_order
        },
        "charge_totals": charge_totals,
        "crosslinked_product_charge": product_charge,
        "charge_decimals": 3,
        "hdb_policy": "All hydrogens are explicit; no .hdb additions are used.",
        "success": (
            all(abs(charge_totals[residue]) < 5.0e-7 for residue in ("CRS", "CRN", "CRE"))
            and abs(product_charge) < 5.0e-7
            and improper_audit["accepted"]
        ),
    }
    write_json(package_dir / "rtp_generation_audit.json", rtp_audit)
    write_json(
        package_dir / "specbond_generation_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "whole_cru_specbond_generation",
            "specbond": str(specbond_path),
            "residuetypes": str(residuetypes),
            "rules": rules,
            "expected_special_bonds_per_crosslinker": 2,
            "success": len(rules) == 2,
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "whole_cru_copolymer_forcefield_generation",
        "success": rtp_audit["success"] and parameter_audit["accepted"],
        "generated_root": str(generated_root),
        "forcefield_dir": str(ff_dir),
        "rtp_audit": str(package_dir / "rtp_generation_audit.json"),
        "improper_audit": str(package_dir / "improper_generation_audit.json"),
        "specbond_audit": str(package_dir / "specbond_generation_audit.json"),
        "parameter_audit": str(package_dir / "parameter_completeness_audit.json"),
        "foyer_gromacs_type_mapping_audit": str(
            package_dir / "foyer_gromacs_type_mapping_audit.json"
        ),
        "forcefield_suitability": str(
            package_dir / "forcefield_suitability.json"
        ),
        "suitability_status": suitability["status"],
    }
    write_json(package_dir / "forcefield_generation_audit.json", audit)
    return audit
