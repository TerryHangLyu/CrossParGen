#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any


SUBSECTIONS = {"atoms", "bonds", "angles", "dihedrals", "impropers", "exclusions"}


def parse_rtp_impropers(path: Path) -> dict[str, list[tuple[str, str, str, str, str]]]:
    result: dict[str, list[tuple[str, str, str, str, str]]] = defaultdict(list)
    residue: str | None = None
    subsection: str | None = None
    header = re.compile(r"^\[\s*([^\]]+?)\s*\]$")
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        match = header.match(line)
        if match:
            name = match.group(1).strip()
            if name == "bondedtypes":
                residue = None
                subsection = None
            elif name in SUBSECTIONS:
                subsection = name
            else:
                residue = name
                subsection = None
            continue
        if residue is not None and subsection == "impropers":
            fields = line.split()
            if len(fields) < 5:
                raise ValueError(f"Malformed RTP improper line: {raw}")
            result[residue].append(tuple(fields[:5]))
    return dict(result)


def parse_topology(path: Path) -> tuple[
    dict[int, dict[str, Any]], set[frozenset[int]], list[tuple[int, int, int, int, int]]
]:
    atoms: dict[int, dict[str, Any]] = {}
    bonds: set[frozenset[int]] = set()
    dihedrals: list[tuple[int, int, int, int, int]] = []
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        fields = line.split()
        if section == "atoms" and len(fields) >= 5:
            try:
                atom_id = int(fields[0])
                residue_id = int(fields[2])
            except ValueError:
                continue
            atoms[atom_id] = {
                "residue_id": residue_id,
                "residue_name": fields[3],
                "atom_name": fields[4],
            }
        elif section == "bonds" and len(fields) >= 2:
            try:
                bonds.add(frozenset((int(fields[0]), int(fields[1]))))
            except ValueError:
                continue
        elif section == "dihedrals" and len(fields) >= 5:
            try:
                dihedrals.append(tuple(int(value) for value in fields[:5]))
            except ValueError:
                continue
    return atoms, bonds, dihedrals


def improper_key(
    atom_ids: tuple[int, int, int, int], bonds: set[frozenset[int]]
) -> tuple[int, tuple[int, int, int]]:
    centers = [
        candidate
        for candidate in atom_ids
        if all(
            frozenset((candidate, other)) in bonds
            for other in atom_ids
            if other != candidate
        )
    ]
    if len(centers) != 1:
        raise ValueError(f"Improper {atom_ids} has graph-defined centers {centers}")
    center = centers[0]
    return center, tuple(sorted(atom for atom in atom_ids if atom != center))


def audit(
    rtp_path: Path,
    topology_path: Path,
    output_path: Path,
    *,
    special_template_path: Path | None = None,
    insertion_csv: Path | None = None,
) -> dict[str, Any]:
    rtp = parse_rtp_impropers(rtp_path)
    atoms, bonds, dihedrals = parse_topology(topology_path)
    identity_to_id = {
        (row["residue_id"], row["residue_name"], row["atom_name"]): atom_id
        for atom_id, row in atoms.items()
    }
    residues: dict[int, str] = {}
    for row in atoms.values():
        residues.setdefault(row["residue_id"], row["residue_name"])

    expected: dict[tuple[int, tuple[int, int, int]], dict[str, Any]] = {}
    unresolved_expected: list[dict[str, Any]] = []
    for residue_id, residue_name in sorted(residues.items()):
        for tokens in rtp.get(residue_name, []):
            atom_ids: list[int] = []
            identities: list[tuple[int, str, str]] = []
            for token in tokens[:4]:
                target_residue_id = residue_id
                atom_name = token
                if token.startswith("+"):
                    target_residue_id += 1
                    atom_name = token[1:]
                elif token.startswith("-"):
                    target_residue_id -= 1
                    atom_name = token[1:]
                target_residue_name = residues.get(target_residue_id, "")
                identity = (target_residue_id, target_residue_name, atom_name)
                identities.append(identity)
                atom_id = identity_to_id.get(identity)
                if atom_id is None:
                    unresolved_expected.append(
                        {
                            "source_residue_id": residue_id,
                            "source_residue_name": residue_name,
                            "tokens": list(tokens),
                            "missing_identity": list(identity),
                        }
                    )
                    break
                atom_ids.append(atom_id)
            if len(atom_ids) != 4:
                continue
            key = improper_key(tuple(atom_ids), bonds)
            expected[key] = {
                "source": "rtp",
                "source_residue_id": residue_id,
                "source_residue_name": residue_name,
                "tokens": list(tokens),
                "atom_ids": atom_ids,
                "identities": [list(value) for value in identities],
            }

    expected_special_count = 0
    if special_template_path is not None or insertion_csv is not None:
        if special_template_path is None or insertion_csv is None:
            raise ValueError(
                "special_template_path and insertion_csv must be provided together"
            )
        templates = json.loads(special_template_path.read_text(encoding="utf-8")).get(
            "templates", []
        )
        with insertion_csv.open(encoding="utf-8", newline="") as handle:
            insertion_rows = list(csv.DictReader(handle))
        for insertion in insertion_rows:
            matching = [
                template
                for template in templates
                if str(template["gromacs_residue_name"])
                == str(insertion["polymer_residue_name"])
                and str(template["center"]) == str(insertion["polymer_atom_name"])
            ]
            if len(matching) != 1:
                unresolved_expected.append(
                    {
                        "source": "cross_special_bond_template",
                        "link_id": insertion.get("link_id", ""),
                        "side": insertion.get("side", ""),
                        "template_match_count": len(matching),
                    }
                )
                continue
            template = matching[0]
            atom_ids: list[int] = []
            identities: list[tuple[int, str, str]] = []
            for token in template["atoms"]:
                if token == "<SPECIAL_BOND_ATOM>":
                    identity = (
                        int(insertion["linker_residue_number"]),
                        str(insertion["linker_residue_name"]),
                        str(insertion["linker_atom_name"]),
                    )
                    atom_id = int(insertion["linker_atom_serial"])
                else:
                    identity = (
                        int(insertion["polymer_residue_number"]),
                        str(insertion["polymer_residue_name"]),
                        str(token),
                    )
                    atom_id = identity_to_id.get(identity)
                identities.append(identity)
                if atom_id is None or atoms.get(atom_id, {}).get("atom_name") != identity[2]:
                    unresolved_expected.append(
                        {
                            "source": "cross_special_bond_template",
                            "link_id": insertion.get("link_id", ""),
                            "side": insertion.get("side", ""),
                            "missing_identity": list(identity),
                        }
                    )
                    atom_ids = []
                    break
                atom_ids.append(atom_id)
            if len(atom_ids) != 4:
                continue
            key = improper_key(tuple(atom_ids), bonds)
            expected[key] = {
                "source": "cross_special_bond_template",
                "link_id": insertion.get("link_id", ""),
                "side": insertion.get("side", ""),
                "tokens": list(template["atoms"]),
                "atom_ids": atom_ids,
                "identities": [list(value) for value in identities],
            }
            expected_special_count += 1

    actual: dict[tuple[int, tuple[int, int, int]], dict[str, Any]] = {}
    malformed_actual: list[dict[str, Any]] = []
    for a, b, c, d, function in dihedrals:
        if function != 1:
            continue
        try:
            key = improper_key((a, b, c, d), bonds)
        except ValueError as exc:
            malformed_actual.append(
                {"atom_ids": [a, b, c, d], "function": function, "error": str(exc)}
            )
            continue
        actual[key] = {"atom_ids": [a, b, c, d], "function": function}

    missing = sorted(set(expected) - set(actual))
    unexpected = sorted(set(actual) - set(expected))
    payload = {
        "rtp": str(rtp_path.resolve()),
        "topology": str(topology_path.resolve()),
        "rtp_residue_type_count": len(rtp),
        "topology_atom_count": len(atoms),
        "expected_improper_count": len(expected),
        "expected_cross_special_bond_improper_count": expected_special_count,
        "written_function1_improper_count": len(actual),
        "unresolved_expected_count": len(unresolved_expected),
        "malformed_written_count": len(malformed_actual),
        "missing_count": len(missing),
        "unexpected_count": len(unexpected),
        "unresolved_expected": unresolved_expected,
        "malformed_written": malformed_actual,
        "missing": [expected[key] for key in missing],
        "unexpected": [actual[key] for key in unexpected],
        "accepted": (
            bool(expected)
            and not unresolved_expected
            and not malformed_actual
            and not missing
            and not unexpected
            and len(expected) == len(actual)
        ),
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload
