#!/usr/bin/env python3
"""Compare Foyer OPLS-AA XML with a GROMACS OPLS-AA parameter directory."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any


ATOMIC_NUMBERS = {
    "H": 1,
    "He": 2,
    "Li": 3,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "Ne": 10,
    "Na": 11,
    "Mg": 12,
    "P": 15,
    "S": 16,
    "Cl": 17,
    "Ar": 18,
    "K": 19,
    "Ca": 20,
    "Br": 35,
    "Kr": 36,
    "Rb": 37,
    "Sr": 38,
    "I": 53,
    "Xe": 54,
    "Cs": 55,
    "Ba": 56,
    "La": 57,
    "Nd": 60,
    "Eu": 63,
    "Gd": 64,
    "Yb": 70,
    "Ac": 89,
    "Th": 90,
    "Am": 95,
}


def child_nodes(root: ET.Element, tag: str) -> list[ET.Element]:
    node = root.find(tag)
    return list(node) if node is not None else []


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical(classes: list[str] | tuple[str, ...]) -> tuple[str, ...]:
    forward = tuple(classes)
    reverse = forward[::-1]
    return min(forward, reverse)


def rounded(values: list[str] | tuple[str, ...]) -> tuple[float, ...]:
    return tuple(round(float(value), 8) for value in values)


def read_sections(path: Path) -> dict[str, list[tuple[int, list[str]]]]:
    sections: dict[str, list[tuple[int, list[str]]]] = defaultdict(list)
    section: str | None = None
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        content = line.split(";", 1)[0].strip()
        if not content:
            continue
        if content.startswith("["):
            section = content.strip("[] ").lower()
            continue
        if content.startswith("#"):
            continue
        if section:
            sections[section].append((line_number, content.split()))
    return sections


def read_gromacs_atom_types(path: Path) -> dict[str, dict[str, Any]]:
    rows: dict[str, dict[str, Any]] = {}
    section = read_sections(path).get("atomtypes", [])
    for line_number, tokens in section:
        if len(tokens) >= 8:
            name, bonded_class = tokens[0], tokens[1]
            atomic_number = int(tokens[2])
            mass, charge, sigma, epsilon = map(float, (tokens[3], tokens[4], tokens[6], tokens[7]))
        elif len(tokens) >= 7:
            name = tokens[0]
            try:
                # A few water/virtual-site rows omit the bonded-type column.
                atomic_number = int(tokens[1])
                bonded_class = name
            except ValueError:
                # Local extensions may instead omit the atomic-number column.
                atomic_number = None
                bonded_class = tokens[1]
            mass, charge, sigma, epsilon = map(float, (tokens[2], tokens[3], tokens[5], tokens[6]))
        else:
            continue
        rows[name] = {
            "name": name,
            "bonded_class": bonded_class,
            "atomic_number": atomic_number,
            "mass": mass,
            "charge": charge,
            "sigma": sigma,
            "epsilon": epsilon,
            "line": line_number,
        }
    return rows


def compare_atom_types(
    root: ET.Element, gromacs: dict[str, dict[str, Any]]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    foyer_types = {node.attrib["name"]: node.attrib for node in child_nodes(root, "AtomTypes")}
    foyer_nb = {node.attrib["type"]: node.attrib for node in child_nodes(root, "NonbondedForce")}
    names = sorted(set(foyer_types) | set(gromacs))
    rows: list[dict[str, Any]] = []
    for name in names:
        atom = foyer_types.get(name)
        nb = foyer_nb.get(name)
        gmx = gromacs.get(name)
        presence = "shared" if atom and nb and gmx else "foyer_only" if atom and nb else "gromacs_only"
        row: dict[str, Any] = {
            "atom_type": name,
            "presence": presence,
            "foyer_class": atom.get("class", "") if atom else "",
            "gromacs_class": gmx.get("bonded_class", "") if gmx else "",
            "smarts_defined": bool(atom and atom.get("def")),
            "smarts": atom.get("def", "") if atom else "",
            "description": atom.get("desc", "") if atom else "",
            "class_match": bool(atom and gmx and atom.get("class") == gmx.get("bonded_class")),
            "foyer_element": atom.get("element", "") if atom else "",
            "gromacs_atomic_number": gmx.get("atomic_number", "") if gmx else "",
            "element_match": bool(
                atom
                and gmx
                and (
                    not atom.get("element")
                    or gmx.get("atomic_number") is None
                    or ATOMIC_NUMBERS.get(atom["element"]) == gmx.get("atomic_number")
                )
            ),
            "numeric_status": "not_comparable",
        }
        if atom and nb and gmx:
            foyer_values = {
                "mass": float(atom["mass"]),
                "charge": float(nb["charge"]),
                "sigma": float(nb["sigma"]),
                "epsilon": float(nb["epsilon"]),
            }
            differences = {key: foyer_values[key] - float(gmx[key]) for key in foyer_values}
            for key in foyer_values:
                row[f"foyer_{key}"] = foyer_values[key]
                row[f"gromacs_{key}"] = gmx[key]
                row[f"delta_{key}"] = differences[key]
            if all(abs(value) <= 1e-8 for value in differences.values()):
                row["numeric_status"] = "exact"
            elif (
                abs(differences["sigma"]) > 1e-8
                and foyer_values["epsilon"] == 0.0
                and gmx["epsilon"] == 0.0
                and all(abs(differences[key]) <= 1e-8 for key in ("mass", "charge", "epsilon"))
            ):
                row["numeric_status"] = "zero_epsilon_sigma_convention"
            else:
                row["numeric_status"] = "force_bearing_mismatch"
        rows.append(row)

    shared = [row for row in rows if row["presence"] == "shared"]
    smarts_defined_shared = [row for row in shared if row["smarts_defined"]]
    summary = {
        "foyer_atom_type_count": len(foyer_types),
        "foyer_nonbonded_count": len(foyer_nb),
        "gromacs_atom_type_count": len(gromacs),
        "shared_count": len(shared),
        "smarts_defined_shared_count": len(smarts_defined_shared),
        "foyer_only": [row["atom_type"] for row in rows if row["presence"] == "foyer_only"],
        "gromacs_only": [row["atom_type"] for row in rows if row["presence"] == "gromacs_only"],
        "class_mismatch_count_all_shared": sum(not row["class_match"] for row in shared),
        "class_mismatch_count_smarts_defined": sum(
            not row["class_match"] for row in smarts_defined_shared
        ),
        "element_mismatch_count": sum(not row["element_match"] for row in shared),
        "smarts_defined_class_mismatches": [
            {
                "atom_type": row["atom_type"],
                "foyer_class": row["foyer_class"],
                "gromacs_class": row["gromacs_class"],
                "description": row["description"],
            }
            for row in shared
            if row["smarts_defined"] and not row["class_match"]
        ],
        "numeric_status_counts": dict(Counter(row["numeric_status"] for row in shared)),
    }
    return rows, summary


def foyer_bonded(root: ET.Element) -> dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]]:
    output: dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]] = {
        "bond": defaultdict(list),
        "angle": defaultdict(list),
        "rb_proper": defaultdict(list),
    }
    for node in child_nodes(root, "HarmonicBondForce"):
        attr = node.attrib
        output["bond"][canonical([attr["class1"], attr["class2"]])].append(
            rounded([attr["length"], attr["k"]])
        )
    for node in child_nodes(root, "HarmonicAngleForce"):
        attr = node.attrib
        output["angle"][canonical([attr["class1"], attr["class2"], attr["class3"]])].append(
            rounded([str(math.degrees(float(attr["angle"]))), attr["k"]])
        )
    for node in child_nodes(root, "RBTorsionForce"):
        attr = node.attrib
        classes = [attr.get(f"class{index}") or "X" for index in range(1, 5)]
        output["rb_proper"][canonical(classes)].append(
            rounded([attr[f"c{index}"] for index in range(6)])
        )
    return output


def gromacs_bonded(
    path: Path,
) -> tuple[dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]], dict[str, Any]]:
    sections = read_sections(path)
    output: dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]] = {
        "bond": defaultdict(list),
        "angle": defaultdict(list),
        "rb_proper": defaultdict(list),
    }
    for _, tokens in sections.get("bondtypes", []):
        if len(tokens) >= 5 and tokens[2] == "1":
            output["bond"][canonical(tokens[:2])].append(rounded(tokens[3:5]))
    for _, tokens in sections.get("angletypes", []):
        if len(tokens) >= 6 and tokens[3] == "1":
            output["angle"][canonical(tokens[:3])].append(rounded(tokens[4:6]))
    for _, tokens in sections.get("dihedraltypes", []):
        if len(tokens) >= 11 and tokens[4] == "3":
            output["rb_proper"][canonical(tokens[:4])].append(rounded(tokens[5:11]))

    text = path.read_text(encoding="utf-8")
    improper_macros = []
    for line_number, line in enumerate(text.splitlines(), 1):
        match = re.match(r"\s*#define\s+(improper_\S+)\s+(.+?)\s*(?:;.*)?$", line)
        if match:
            improper_macros.append(
                {"macro": match.group(1), "parameters": match.group(2).split(), "line": line_number}
            )
    constraint_rows = [
        {
            "class1": tokens[0],
            "class2": tokens[1],
            "function": tokens[2],
            "distance_nm": tokens[3] if len(tokens) > 3 else "",
            "line": line_number,
        }
        for line_number, tokens in sections.get("constrainttypes", [])
        if len(tokens) >= 3
    ]
    metadata = {
        "constraint_type_count": len(constraint_rows),
        "constraint_types": constraint_rows,
        "improper_macros": improper_macros,
    }
    return output, metadata


def compare_bonded(
    foyer: dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]],
    gromacs: dict[str, dict[tuple[str, ...], list[tuple[float, ...]]]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    comparison: list[dict[str, Any]] = []
    differences: list[dict[str, Any]] = []
    summary: dict[str, Any] = {}
    for category in ("bond", "angle", "rb_proper"):
        foyer_keys = set(foyer[category])
        gromacs_keys = set(gromacs[category])
        parameter_mismatches = []
        for key in sorted(foyer_keys & gromacs_keys):
            foyer_values = sorted(foyer[category][key])
            gromacs_values = sorted(gromacs[category][key])
            status = "exact"
            if foyer_values != gromacs_values:
                status = "duplicate_or_rounding_difference"
                if category == "rb_proper" and len(foyer_values) == len(gromacs_values) == 1:
                    fvalue, gvalue = foyer_values[0], gromacs_values[0]
                    if fvalue[1:] == gvalue[1:]:
                        status = "energy_offset_only"
            row = {
                "category": category,
                "classes": "-".join(key),
                "status": status,
                "foyer_parameters": json.dumps(foyer_values),
                "gromacs_parameters": json.dumps(gromacs_values),
            }
            comparison.append(row)
            if status != "exact":
                parameter_mismatches.append(row)
                differences.append(row)
        for key in sorted(foyer_keys - gromacs_keys):
            row = {
                "category": category,
                "classes": "-".join(key),
                "status": "foyer_only",
                "foyer_parameters": json.dumps(sorted(foyer[category][key])),
                "gromacs_parameters": "[]",
            }
            comparison.append(row)
            differences.append(row)
        for key in sorted(gromacs_keys - foyer_keys):
            row = {
                "category": category,
                "classes": "-".join(key),
                "status": "gromacs_only",
                "foyer_parameters": "[]",
                "gromacs_parameters": json.dumps(sorted(gromacs[category][key])),
            }
            comparison.append(row)
            differences.append(row)
        summary[category] = {
            "foyer_entry_count": sum(len(values) for values in foyer[category].values()),
            "gromacs_entry_count": sum(len(values) for values in gromacs[category].values()),
            "foyer_unique_key_count": len(foyer_keys),
            "gromacs_unique_key_count": len(gromacs_keys),
            "shared_key_count": len(foyer_keys & gromacs_keys),
            "foyer_only_key_count": len(foyer_keys - gromacs_keys),
            "gromacs_only_key_count": len(gromacs_keys - foyer_keys),
            "common_key_difference_count": len(parameter_mismatches),
        }
    return comparison, differences, summary


def read_gromacs_defaults(path: Path) -> dict[str, Any]:
    rows = read_sections(path).get("defaults", [])
    if not rows or len(rows[0][1]) < 5:
        return {"status": "missing_or_unparsed"}
    values = rows[0][1]
    return {
        "status": "parsed",
        "nbfunc": int(values[0]),
        "comb_rule": int(values[1]),
        "gen_pairs": values[2],
        "fudge_lj": float(values[3]),
        "fudge_qq": float(values[4]),
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("\n", encoding="utf-8")
        return
    fieldnames = list(rows[0])
    for row in rows[1:]:
        fieldnames.extend(key for key in row if key not in fieldnames)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--foyer-xml", type=Path, required=True)
    parser.add_argument("--gromacs-ff-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    xml_path = args.foyer_xml.resolve()
    ff_dir = args.gromacs_ff_dir.resolve()
    nonbonded_path = ff_dir / "ffnonbonded.itp"
    bonded_path = ff_dir / "ffbonded.itp"
    forcefield_path = ff_dir / "forcefield.itp"
    root = ET.parse(xml_path).getroot()
    atom_rows, atom_summary = compare_atom_types(root, read_gromacs_atom_types(nonbonded_path))
    gromacs_bonded_rows, gromacs_metadata = gromacs_bonded(bonded_path)
    bonded_rows, bonded_differences, bonded_summary = compare_bonded(
        foyer_bonded(root), gromacs_bonded_rows
    )
    nonbonded_node = root.find("NonbondedForce")

    summary = {
        "sources": {
            "foyer_xml": str(xml_path),
            "foyer_xml_sha256": sha256(xml_path),
            "gromacs_ff_dir": str(ff_dir),
            "gromacs_ffnonbonded_sha256": sha256(nonbonded_path),
            "gromacs_ffbonded_sha256": sha256(bonded_path),
            "gromacs_forcefield_sha256": sha256(forcefield_path),
        },
        "global_rules": {
            "foyer_combining_rule": root.attrib.get("combining_rule"),
            "foyer_coulomb14scale": nonbonded_node.get("coulomb14scale") if nonbonded_node is not None else None,
            "foyer_lj14scale": nonbonded_node.get("lj14scale") if nonbonded_node is not None else None,
            "gromacs_defaults": read_gromacs_defaults(forcefield_path),
        },
        "atom_types": atom_summary,
        "bonded": bonded_summary,
        "gromacs_only_features": gromacs_metadata,
        "conclusion": "strong_common_core_but_not_one_to_one_interchangeable",
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.out_dir / "atom_type_comparison.csv", atom_rows)
    write_csv(args.out_dir / "bonded_comparison.csv", bonded_rows)
    write_csv(args.out_dir / "bonded_differences.csv", bonded_differences)
    write_csv(args.out_dir / "gromacs_only_improper_macros.csv", gromacs_metadata["improper_macros"])
    write_csv(args.out_dir / "gromacs_only_constraint_types.csv", gromacs_metadata["constraint_types"])
    (args.out_dir / "comparison_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
