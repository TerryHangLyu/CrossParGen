from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .forcefield_mapping import write_foyer_gromacs_type_mapping_audit


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SOURCE_FF = PROJECT_ROOT / "20260702" / "dry_membrane_candidate_source" / "10Q5.ff"
RESIDUES = ("PEH", "PE", "PEU", "PED", "PET", "PXA")


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _ordinary_types(package_dir: Path) -> dict[str, dict[str, str]]:
    rows = _read_csv(package_dir / "residue_atom_types.csv")
    result: dict[str, dict[str, str]] = {"PEH": {}, "PE": {}, "PET": {}}
    prefix_to_residue = {"R1_": "PEH", "R2_": "PE", "R3_": "PET"}
    for row in rows:
        name = row["name"]
        for prefix, residue in prefix_to_residue.items():
            if name.startswith(prefix):
                local_name = name[len(prefix) :].replace("_H", "H")
                result[residue][local_name] = row["type"]
                break
    return result


def _crosslinked_type_name(foyer_name: str) -> str | None:
    source = foyer_name[2:] if foyer_name.startswith(("C_", "H_")) else foyer_name
    replacements = {
        "A_BR_C1": "A1",
        "A_BR_C2": "A2",
        "B_BR_C1": "B1",
        "B_BR_C2": "B2",
    }
    for idx in range(1, 7):
        replacements[f"XL_C{idx}"] = f"X{idx}"
    for old, new in replacements.items():
        if source == old:
            return new
        if source.startswith(old + "_H"):
            return new + "H" + source.rsplit("_H", 1)[1]
    return None


def _crosslinked_types(package_dir: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for row in _read_csv(package_dir / "crosslinked_residue_atom_types.csv"):
        target = _crosslinked_type_name(row["name"])
        if target:
            result[target] = row["type"]
    return result


def _charges(package_dir: Path) -> dict[str, dict[str, float]]:
    result: dict[str, dict[str, float]] = {residue: {} for residue in ("PEH", "PE", "PET", "PXA")}
    state_to_residue = {"PE_HEAD": "PEH", "PE_REPEAT": "PE", "PE_TAIL": "PET", "PE_XAR": "PXA"}
    for row in _read_csv(package_dir / "residue_charge_table.csv"):
        residue = state_to_residue[row["residue_state"]]
        result[residue][row["rtp_atom_name"]] = float(row["rtp_charge_3dp"])
    return result


def _residue_atoms_and_bonds() -> dict[str, dict[str, Any]]:
    peh_atoms = ["C1", "C2", "C1H1", "C1H2", "C1H3", "C2H1", "C2H2"]
    pe_atoms = ["C1", "C2", "C1H1", "C1H2", "C2H1", "C2H2"]
    pet_atoms = ["C1", "C2", "C1H1", "C1H2", "C2H1", "C2H2", "C2H3"]
    peh_bonds = [
        ("C1", "C2"), ("C1", "C1H1"), ("C1", "C1H2"), ("C1", "C1H3"),
        ("C2", "C2H1"), ("C2", "C2H2"), ("C2", "+C1"),
    ]
    pe_bonds = [
        ("-C2", "C1"), ("C1", "C2"), ("C1", "C1H1"), ("C1", "C1H2"),
        ("C2", "C2H1"), ("C2", "C2H2"), ("C2", "+C1"),
    ]
    peu_bonds = [bond for bond in pe_bonds if "+" not in bond[0] + bond[1]]
    ped_bonds = [bond for bond in pe_bonds if "-" not in bond[0] + bond[1]]
    pet_bonds = [
        ("-C2", "C1"), ("C1", "C2"), ("C1", "C1H1"), ("C1", "C1H2"),
        ("C2", "C2H1"), ("C2", "C2H2"), ("C2", "C2H3"),
    ]

    pxa_atoms = [
        "A1", "A2", "B1", "B2", "X1", "X2", "X3", "X4", "X5", "X6",
        "A1H1", "A2H1", "A2H2", "B1H1", "B2H1", "B2H2",
        "X2H1", "X3H1", "X5H1", "X6H1",
    ]
    pxa_bonds = [
        ("A1", "A2"), ("A1", "X1"), ("B1", "B2"), ("B1", "X4"),
        ("X1", "X2"), ("X2", "X3"), ("X3", "X4"),
        ("X4", "X5"), ("X5", "X6"), ("X6", "X1"),
        ("A1", "A1H1"), ("A2", "A2H1"), ("A2", "A2H2"),
        ("B1", "B1H1"), ("B2", "B2H1"), ("B2", "B2H2"),
        ("X2", "X2H1"), ("X3", "X3H1"), ("X5", "X5H1"), ("X6", "X6H1"),
    ]
    impropers = [
        ("X2", "X6", "X1", "A1"),
        ("X1", "X3", "X2", "X2H1"),
        ("X2", "X4", "X3", "X3H1"),
        ("X3", "X5", "X4", "B1"),
        ("X4", "X6", "X5", "X5H1"),
        ("X5", "X1", "X6", "X6H1"),
    ]
    return {
        "PEH": {"atoms": peh_atoms, "bonds": peh_bonds, "impropers": []},
        "PE": {"atoms": pe_atoms, "bonds": pe_bonds, "impropers": []},
        "PEU": {"atoms": pe_atoms, "bonds": peu_bonds, "impropers": []},
        "PED": {"atoms": pe_atoms, "bonds": ped_bonds, "impropers": []},
        "PET": {"atoms": pet_atoms, "bonds": pet_bonds, "impropers": []},
        "PXA": {"atoms": pxa_atoms, "bonds": pxa_bonds, "impropers": impropers},
    }


def _rtp_text(types: dict[str, dict[str, str]], charges: dict[str, dict[str, float]]) -> str:
    definitions = _residue_atoms_and_bonds()
    lines = [
        "[ bondedtypes ]",
        "; bonds angles dihedrals impropers all_dihedrals nrexcl HH14 RemoveDih",
        "     1      1         3         1             1      3    1         0",
        "",
    ]
    for residue in RESIDUES:
        source = "PE" if residue in {"PEU", "PED"} else residue
        lines.extend([f"[ {residue} ]", " [ atoms ]"])
        for atom_index, atom_name in enumerate(definitions[residue]["atoms"], start=1):
            lines.append(
                f"  {atom_name:<5s} {types[source][atom_name]:<10s} {charges[source][atom_name]:8.3f} {atom_index:5d}"
            )
        lines.append(" [ bonds ]")
        for left, right in definitions[residue]["bonds"]:
            lines.append(f"  {left:<5s} {right:<5s}")
        if definitions[residue]["impropers"]:
            lines.append(" [ impropers ]")
            for a, b, c, d in definitions[residue]["impropers"]:
                lines.append(f"  {a:<5s} {b:<5s} {c:<5s} {d:<5s} improper_Z_CA_X_Y")
        lines.append("")
    return "\n".join(lines) + "\n"


def _write_specbond(path: Path) -> list[dict[str, Any]]:
    rules = [
        ("PEU", "C2", "PXA", "A1", "upstream chain A"),
        ("PED", "C1", "PXA", "A2", "downstream chain A"),
        ("PEU", "C2", "PXA", "B1", "upstream chain B"),
        ("PED", "C1", "PXA", "B2", "downstream chain B"),
    ]
    body = [
        f"{left:<5s} {left_atom:<5s} 1 {right:<5s} {right_atom:<5s} 1 0.153 {left:<5s} {right:<5s}"
        for left, left_atom, right, right_atom, _description in rules
    ]
    path.write_text(str(len(body)) + "\n" + "\n".join(body) + "\n", encoding="utf-8")
    return [
        {
            "left_residue": left,
            "left_atom": left_atom,
            "right_residue": right,
            "right_atom": right_atom,
            "target_distance_nm": 0.153,
            "description": description,
        }
        for left, left_atom, right, right_atom, description in rules
    ]


def _parameter_report(
    package_dir: Path,
    ff_dir: Path,
    type_mapping_audit: dict[str, Any],
) -> dict[str, Any]:
    bonded = (ff_dir / "ffbonded.itp").read_text(encoding="utf-8", errors="ignore")

    def bonded_pattern_exists(expected: list[str], function: str) -> bool:
        for raw_line in bonded.splitlines():
            fields = raw_line.split(";", 1)[0].split()
            if len(fields) <= len(expected) or fields[len(expected)] != function:
                continue
            pattern = fields[: len(expected)]
            for target in (expected, list(reversed(expected))):
                if all(candidate == "X" or candidate == actual for candidate, actual in zip(pattern, target)):
                    return True
        return False
    rows: list[dict[str, Any]] = []
    for mapping in type_mapping_audit["rows"]:
        rows.append(
            {
                "category": "foyer_to_gromacs_type_mapping",
                "interaction": (
                    f"{mapping['atom_type']}: {mapping['foyer_class']} -> "
                    f"{mapping['gromacs_bonded_class']}"
                ),
                "residue": "all",
                "atom_names": "",
                "atom_types": mapping["atom_type"],
                "source_searched": str(
                    package_dir / "foyer_gromacs_type_mapping_audit.json"
                ),
                "status": (
                    "found" if mapping["status"] == "resolved" else "missing"
                ),
                "evidence": (
                    "Exact GROMACS atom-type row selected; its GROMACS bonded "
                    "class is authoritative for ffbonded.itp lookup"
                ),
            }
        )
    class_checks = {
        "bond": ["CT CT", "CT HC", "CA CT", "CA CA", "CA HA"],
        "angle": ["CT CT CT", "HC CT HC", "HC CT CT", "CA CT CT", "HC CT CA", "CT CA CA", "CA CA CA", "HA CA CA"],
        "proper_dihedral": ["CT CT CT CT", "HC CT CT CT", "CA CT CT CT", "HC CT CT CA", "CT CT CA CA", "HC CT CA CA", "CT CA CA CA", "HA CA CA CA", "CA CA CA CA"],
    }
    for category, interactions in class_checks.items():
        for interaction in interactions:
            tokens = interaction.split()
            function = "3" if category == "proper_dihedral" else "1"
            found = bonded_pattern_exists(tokens, function)
            rows.append(
                {
                    "category": category,
                    "interaction": interaction,
                    "residue": "PE/PXA plus special-bond boundary",
                    "atom_names": "enumerated class environment",
                    "atom_types": interaction,
                    "source_searched": str(ff_dir / "ffbonded.itp"),
                    "status": "found" if found else "missing",
                    "evidence": "exact/reverse bonded-class pattern with GROMACS X wildcard support",
                }
            )
    improper_found = "#define improper_Z_CA_X_Y" in bonded
    rows.append(
        {
            "category": "improper_dihedral",
            "interaction": "six aromatic CA centers",
            "residue": "PXA",
            "atom_names": "X1..X6 and their three neighbours",
            "atom_types": "improper_Z_CA_X_Y",
            "source_searched": str(ff_dir / "ffbonded.itp"),
            "status": "found" if improper_found else "missing",
            "evidence": "named OPLS aromatic-planarity improper macro",
        }
    )
    for name in ("foyer_typing_audit.json", "crosslinked_foyer_typing_audit.json"):
        audit = json.loads((package_dir / name).read_text(encoding="utf-8"))
        rows.append(
            {
                "category": "foyer_local_parameterization",
                "interaction": name,
                "residue": "ordinary" if name.startswith("foyer_") else "crosslinked",
                "atom_names": "all local model atoms",
                "atom_types": "Foyer OPLS-AA",
                "source_searched": audit.get("forcefield_xml", ""),
                "status": "found" if audit.get("success") else "missing",
                "evidence": "Foyer ff.apply completed without missing atom/bond/angle/dihedral parameters",
            }
        )
    report_path = package_dir / "parameter_completeness_report.csv"
    with report_path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = ["category", "interaction", "residue", "atom_names", "atom_types", "source_searched", "status", "evidence"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    missing = [row for row in rows if row["status"] == "missing"]
    summary = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_parameter_completeness",
        "report_csv": str(report_path),
        "checked_count": len(rows),
        "missing_count": len(missing),
        "missing": missing,
        "accepted": not missing,
        "note": "pdb2gmx and grompp remain mandatory runtime completeness gates after this static/Foyer audit.",
    }
    write_json(package_dir / "parameter_completeness_audit.json", summary)
    return summary


def generate_pe_aromatic_forcefield(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    resp_audit = json.loads((package_dir / "resp_fit_audit.json").read_text(encoding="utf-8"))
    ordinary_foyer = json.loads((package_dir / "foyer_typing_audit.json").read_text(encoding="utf-8"))
    crosslinked_foyer = json.loads((package_dir / "crosslinked_foyer_typing_audit.json").read_text(encoding="utf-8"))
    if not resp_audit.get("success"):
        raise ValueError("RESP fitting is not successful; refusing to generate RTP files")
    if not ordinary_foyer.get("success") or not crosslinked_foyer.get("success"):
        raise ValueError("Foyer atom typing is incomplete; refusing to generate RTP files")
    foyer_xml_paths = {
        str(ordinary_foyer.get("forcefield_xml", "")),
        str(crosslinked_foyer.get("forcefield_xml", "")),
    }
    if len(foyer_xml_paths) != 1 or not next(iter(foyer_xml_paths)):
        raise ValueError(
            "Ordinary and crosslinked Foyer typing must use one explicit XML source"
        )
    foyer_versions = {
        str(ordinary_foyer.get("foyer_version", "")),
        str(crosslinked_foyer.get("foyer_version", "")),
    }
    if len(foyer_versions) != 1:
        raise ValueError(
            "Ordinary and crosslinked Foyer typing used different Foyer versions"
        )

    ordinary = _ordinary_types(package_dir)
    pxa = _crosslinked_types(package_dir)
    types = {**ordinary, "PEU": ordinary["PE"], "PED": ordinary["PE"], "PXA": pxa}
    charges = _charges(package_dir)
    charges["PEU"] = charges["PE"]
    charges["PED"] = charges["PE"]
    definitions = _residue_atoms_and_bonds()
    missing_assignments = []
    for residue in RESIDUES:
        source = "PE" if residue in {"PEU", "PED"} else residue
        for atom_name in definitions[residue]["atoms"]:
            if atom_name not in types[source] or atom_name not in charges[source]:
                missing_assignments.append({"residue": residue, "atom_name": atom_name})
    if missing_assignments:
        raise ValueError(f"Missing atom type/charge assignments: {missing_assignments}")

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
            "atom_type": types[
                "PE" if residue in {"PEU", "PED"} else residue
            ][atom_name],
        }
        for residue in RESIDUES
        for atom_name in definitions[residue]["atoms"]
    ]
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
    rtp_path = ff_dir / "xpoly_pe_aromatic.rtp"
    rtp_path.write_text(_rtp_text(types, charges), encoding="utf-8")
    specbond_path = generated_root / "specbond.dat"
    rules = _write_specbond(specbond_path)
    shutil.copy2(specbond_path, ff_dir / "specbond.dat")
    residuetypes = generated_root / "residuetypes.dat"
    residuetypes.write_text("".join(f"{residue:<7s} 10Q\n" for residue in RESIDUES), encoding="utf-8")

    type_rows = []
    for residue in RESIDUES:
        source = "PE" if residue in {"PEU", "PED"} else residue
        for atom_name in definitions[residue]["atoms"]:
            atom_type = types[source][atom_name]
            type_rows.append(
                {
                    "residue": residue,
                    "atom_name": atom_name,
                    "foyer_atom_type": atom_type,
                    "foyer_class": mapping_by_type[atom_type]["foyer_class"],
                    "gromacs_atom_type": atom_type,
                    "gromacs_bonded_class": mapping_by_type[atom_type][
                        "gromacs_bonded_class"
                    ],
                    "resp_charge_3dp": f"{charges[source][atom_name]:.3f}",
                    "charge_source_residue": source,
                }
            )
    with (package_dir / "merged_residue_forcefield_table.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(type_rows[0]))
        writer.writeheader()
        writer.writerows(type_rows)

    charge_totals = {
        residue: round(sum(charges["PE" if residue in {"PEU", "PED"} else residue].values()), 6)
        for residue in RESIDUES
    }
    rtp_audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_rtp_generation",
        "success": all(abs(total) < 5.0e-7 for total in charge_totals.values()),
        "rtp": str(rtp_path),
        "forcefield_dir": str(ff_dir),
        "residues": list(RESIDUES),
        "charge_totals": charge_totals,
        "charge_decimals": 3,
        "foyer_sources": [str(package_dir / "residue_atom_types.csv"), str(package_dir / "crosslinked_residue_atom_types.csv")],
        "resp_source": str(package_dir / "residue_charge_table.csv"),
        "hdb_policy": "All hydrogens are explicit in PDB/RTP; no .hdb additions are required.",
    }
    write_json(package_dir / "rtp_generation_audit.json", rtp_audit)
    write_json(
        package_dir / "specbond_generation_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "pe_aromatic_specbond_generation",
            "success": len(rules) == 4,
            "specbond": str(specbond_path),
            "residuetypes": str(residuetypes),
            "rules": rules,
            "expected_special_bonds_per_crosslinker": 4,
        },
    )
    parameter_audit = _parameter_report(
        package_dir, ff_dir, type_mapping_audit
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_forcefield_generation",
        "success": rtp_audit["success"] and parameter_audit["accepted"],
        "generated_root": str(generated_root),
        "rtp_audit": str(package_dir / "rtp_generation_audit.json"),
        "specbond_audit": str(package_dir / "specbond_generation_audit.json"),
        "parameter_audit": str(package_dir / "parameter_completeness_audit.json"),
        "foyer_gromacs_type_mapping_audit": str(
            package_dir / "foyer_gromacs_type_mapping_audit.json"
        ),
    }
    write_json(package_dir / "forcefield_generation_audit.json", audit)
    return audit
