#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.port_naming import polymer_port_name


@dataclass(frozen=True)
class PdbAtom:
    serial: int
    name: str
    residue_name: str
    residue_number: int
    x: float
    y: float
    z: float
    element: str


@dataclass(frozen=True)
class SourceTemplate:
    atoms: tuple[PdbAtom, ...]
    conect: tuple[tuple[int, ...], ...]


CU1_TO_CU8_RTP_STATES = tuple(f"N{index:02d}" for index in range(1, 9))

# Construction templates describe chemistry, while rtp_states describe CRU
# occurrences in the current position-specific force-field snapshot.
TEMPLATE_SPECS = (
    ("S00", ("S00",), "1S5", "1S.pdb", "sidechain5", True),
    ("N00", ("N00",), "1R5", "1R.pdb", "sidechain5", True),
    ("N01", CU1_TO_CU8_RTP_STATES, "2R", "2R.pdb", "common", True),
    ("N02", ("N09",), "3R", "3R.pdb", "common", True),
    ("E02", ("E09",), "3E", "3E.pdb", "common", True),
)

DUMMY_NAMES = {"Cx", "Cy"}
PORT_ALIASES = {"left": "C1", "right": "C2"}


def _extract_heredoc(text: str, filename: str, start: int = 0) -> str:
    marker = f"cat <<'EOF' > {filename}"
    marker_at = text.index(marker, start)
    body_at = text.index("\n", marker_at) + 1
    end_at = text.index("\nEOF", body_at)
    return text[body_at:end_at] + "\n"


def _reference_template_blocks(path: Path) -> dict[str, str]:
    text = path.read_text(encoding="utf-8")
    case_at = text.index('case "$Length_of_Sidechain" in')
    sidechain5_at = text.index("\n5)", case_at)
    return {
        "2R": _extract_heredoc(text, "2R.pdb"),
        "3R": _extract_heredoc(text, "3R.pdb"),
        "3E": _extract_heredoc(text, "3E.pdb"),
        "1S5": _extract_heredoc(text, "1S.pdb", sidechain5_at),
        "1R5": _extract_heredoc(text, "1R.pdb", sidechain5_at),
    }


def _parse_pdb(text: str) -> SourceTemplate:
    atoms: list[PdbAtom] = []
    conect: list[tuple[int, ...]] = []
    for line in text.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] in {"ATOM", "HETATM"}:
            if len(fields) < 11:
                raise ValueError(f"Cannot parse PDB atom line: {line}")
            atoms.append(
                PdbAtom(
                    serial=int(fields[1]),
                    name=fields[2],
                    residue_name=fields[3],
                    residue_number=int(fields[4]),
                    x=float(fields[5]),
                    y=float(fields[6]),
                    z=float(fields[7]),
                    element=fields[-1],
                )
            )
        elif fields[0] == "CONECT":
            conect.append(tuple(int(value) for value in fields[1:]))
    if not atoms or not conect:
        raise ValueError("Reference PDB template lacks atoms or CONECT records")
    serials = {atom.serial for atom in atoms}
    for row in conect:
        if not row or any(serial not in serials for serial in row):
            raise ValueError(f"Invalid CONECT record: {row}")
    return SourceTemplate(tuple(atoms), tuple(conect))


def _parse_rtp_atoms(path: Path) -> dict[str, list[tuple[str, str]]]:
    states: dict[str, list[tuple[str, str]]] = {}
    current_state: str | None = None
    subsection: str | None = None
    header = re.compile(r"^\[\s*([^\]]+?)\s*\]$")
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        match = header.match(line)
        if match:
            name = match.group(1).strip()
            if name in {"atoms", "bonds", "angles", "dihedrals", "impropers", "bondedtypes"}:
                subsection = name
            else:
                current_state = name
                subsection = None
                states.setdefault(name, [])
            continue
        if not line or line.startswith(";") or current_state is None or subsection != "atoms":
            continue
        fields = line.split()
        if len(fields) >= 2:
            states[current_state].append((fields[0], fields[1]))
    return states


def _source_index_to_rtp_name(
    *, state: str, source_tag: str, rtp_atoms: dict[str, list[tuple[str, str]]]
) -> dict[int, str]:
    if state not in rtp_atoms:
        raise ValueError(f"RTP state {state} is absent")
    mapping: dict[int, str] = {}
    prefix = f"{source_tag}_"
    for atom_name, atom_type in rtp_atoms[state]:
        if not atom_type.startswith(prefix):
            raise ValueError(
                f"{state}:{atom_name} atom type {atom_type} does not retain source prefix {prefix}"
            )
        source_index = int(atom_type[len(prefix) :])
        if source_index in mapping:
            raise ValueError(f"Duplicate source index {source_index} in {state}")
        mapping[source_index] = atom_name
    return mapping


def _pdb_atom_line(atom: PdbAtom, *, atom_name: str, residue_name: str) -> str:
    return (
        f"ATOM  {atom.serial:5d} {atom_name:>4s} {residue_name:>3s} A{1:4d}    "
        f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}  1.00  0.00          {atom.element:>2s}"
    )


def _write_template(
    *,
    path: Path,
    residue_name: str,
    source: SourceTemplate,
    source_index_to_rtp_names: dict[str, dict[int, str]],
    use_source_atom_names: bool,
) -> dict[str, Any]:
    real_source_indices = {
        index for index, atom in enumerate(source.atoms) if atom.name not in DUMMY_NAMES
    }
    for rtp_state, source_index_to_rtp_name in source_index_to_rtp_names.items():
        if real_source_indices != set(source_index_to_rtp_name):
            raise ValueError(
                f"{residue_name}/{rtp_state} source/RTP atom mismatch: "
                f"missing={sorted(real_source_indices - set(source_index_to_rtp_name))}, "
                f"extra={sorted(set(source_index_to_rtp_name) - real_source_indices)}"
            )

    canonical_real_indices = list(next(iter(source_index_to_rtp_names.values())))
    order_conflicts = {
        state: list(mapping)
        for state, mapping in source_index_to_rtp_names.items()
        if list(mapping) != canonical_real_indices
    }
    if order_conflicts:
        raise ValueError(
            f"{residue_name} equivalent RTP states do not share one canonical "
            f"atom order: {order_conflicts}"
        )
    dummy_indices = [
        index for index, atom in enumerate(source.atoms) if atom.name in DUMMY_NAMES
    ]
    ordered_source_indices = canonical_real_indices + dummy_indices

    rows: list[str] = [
        f"COMPND    CrossParGen polyconf construction template for {residue_name}",
        "REMARK    C1/C2 are temporary real-atom aliases; Cx/Cy are removable guide atoms",
    ]
    atom_mapping: list[dict[str, Any]] = []
    final_port_atoms_by_rtp_state: dict[str, dict[str, str]] = {
        state: {} for state in source_index_to_rtp_names
    }
    dummy_names: list[str] = []
    for source_index in ordered_source_indices:
        atom = source.atoms[source_index]
        if atom.name in DUMMY_NAMES:
            output_name = atom.name
            dummy_names.append(atom.name)
            role = "left_dummy" if atom.name == "Cy" else "right_dummy"
            final_names: dict[str, str] = {}
        else:
            final_names = {
                state: mapping[source_index]
                for state, mapping in source_index_to_rtp_names.items()
            }
            if atom.name == PORT_ALIASES["left"]:
                output_name = PORT_ALIASES["left"]
                for state, final_name in final_names.items():
                    final_port_atoms_by_rtp_state[state]["left"] = final_name
                role = "left_real_attachment"
            elif atom.name == PORT_ALIASES["right"]:
                output_name = PORT_ALIASES["right"]
                for state, final_name in final_names.items():
                    final_port_atoms_by_rtp_state[state]["right"] = final_name
                role = "right_real_attachment"
            else:
                output_name = atom.name if use_source_atom_names else next(iter(final_names.values()))
                role = "real_atom"
        rows.append(_pdb_atom_line(atom, atom_name=output_name, residue_name=residue_name))
        mapping_states = final_names or {"": ""}
        for rtp_state, final_name in mapping_states.items():
            atom_mapping.append(
                {
                    "template_name": residue_name,
                    "rtp_state": rtp_state,
                    "source_atom_index_zero_based": source_index,
                    "source_serial": atom.serial,
                    "source_atom_name": atom.name,
                    "polyconf_atom_name": output_name,
                    "final_rtp_atom_name": final_name,
                    "element": atom.element,
                    "role": role,
                }
            )
    if any(set(ports) != {"left", "right"} for ports in final_port_atoms_by_rtp_state.values()):
        raise ValueError(f"Could not identify both real port atoms for {residue_name}")
    for record in source.conect:
        rows.append("CONECT" + "".join(f"{value:5d}" for value in record))
    rows.append("END")
    path.write_text("\n".join(rows) + "\n", encoding="ascii")
    return {
        "atom_mapping": atom_mapping,
        "final_port_atoms_by_rtp_state": final_port_atoms_by_rtp_state,
        "dummy_names": sorted(set(dummy_names)),
        "real_atom_count": len(real_source_indices),
        "polyconf_atom_count": len(source.atoms),
        "internal_bond_record_count": len(source.conect),
        "real_atom_order_matches_rtp": True,
        "canonical_real_source_indices": canonical_real_indices,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def generate_templates(
    *, reference_script: Path, rtp_path: Path, output_dir: Path
) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir = output_dir / "pdb"
    pdb_dir.mkdir(parents=True, exist_ok=True)
    blocks = _reference_template_blocks(reference_script)
    sources = {name: _parse_pdb(text) for name, text in blocks.items()}
    rtp_atoms = _parse_rtp_atoms(rtp_path)

    manifest_rows: list[dict[str, Any]] = []
    all_atom_mapping: list[dict[str, Any]] = []
    expected_template_files = {f"{spec[0]}.pdb" for spec in TEMPLATE_SPECS}
    for old_template in pdb_dir.glob("*.pdb"):
        if old_template.name not in expected_template_files:
            old_template.unlink()

    rtp_state_to_template: dict[str, str] = {}
    for template_name, rtp_states, source_tag, source_filename, source_scope, generic_names in TEMPLATE_SPECS:
        source_index_to_rtp_names = {
            state: _source_index_to_rtp_name(
                state=state, source_tag=source_tag, rtp_atoms=rtp_atoms
            )
            for state in rtp_states
        }
        for state in rtp_states:
            rtp_state_to_template[state] = template_name
        template_path = pdb_dir / f"{template_name}.pdb"
        result = _write_template(
            path=template_path,
            residue_name=template_name,
            source=sources[source_tag],
            source_index_to_rtp_names=source_index_to_rtp_names,
            use_source_atom_names=generic_names,
        )
        all_atom_mapping.extend(result.pop("atom_mapping"))
        manifest_rows.append(
            {
                "template_name": template_name,
                "rtp_states": list(rtp_states),
                "source_template": source_tag,
                "source_filename": source_filename,
                "source_scope": source_scope,
                "template_pdb": str(template_path.resolve()),
                **result,
                "sha256": _sha256(template_path),
            }
        )

    mapping_path = output_dir / "atom_name_mapping.csv"
    with mapping_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(all_atom_mapping[0]))
        writer.writeheader()
        writer.writerows(all_atom_mapping)

    manifest_csv = output_dir / "template_manifest.csv"
    csv_rows = []
    for row in manifest_rows:
        csv_rows.append(
            {
                **row,
                "rtp_states": " ".join(row["rtp_states"]),
                "final_port_atoms_by_rtp_state": json.dumps(
                    row["final_port_atoms_by_rtp_state"], sort_keys=True
                ),
                "dummy_names": " ".join(row["dummy_names"]),
            }
        )
    with manifest_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(csv_rows[0]))
        writer.writeheader()
        writer.writerows(csv_rows)

    manifest = {
        "accepted": True,
        "system": "181",
        "purpose": "polyconf single-chain construction templates",
        "reference_geometry_source": str(reference_script.resolve()),
        "rtp_atom_name_source": str(rtp_path.resolve()),
        "construction_aliases": {
            "left_real_attachment": "C1",
            "right_real_attachment": "C2",
            "left_dummy": "Cy",
            "right_dummy": "Cx",
            "polyconf_names": {"P": "C1", "Q": "Cx", "R": "Cy", "S": "C2"},
            "joins": [["C2", "C1"]],
        },
        "template_count": len(manifest_rows),
        "templates": manifest_rows,
        "rtp_state_to_template": rtp_state_to_template,
        "rtp_atom_order_by_state": {
            state: [name for name, _atom_type in atoms]
            for state, atoms in rtp_atoms.items()
            if state in rtp_state_to_template
        },
        "atom_name_mapping_csv": str(mapping_path.resolve()),
        "template_manifest_csv": str(manifest_csv.resolve()),
    }
    (output_dir / "template_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    (output_dir / "README.md").write_text(
        "# System 181 polyconf CU templates\n\n"
        "These PDB files are construction templates for `polyconf`, not direct "
        "`pdb2gmx` inputs. `C1` and `C2` are temporary aliases for the real left "
        "and right attachment atoms. `Cy` and `Cx` are removable left and right "
        "guide atoms. After chain construction, remove `Cx/Cy` and restore "
        "`C1/C2` to the residue-specific names listed in `template_manifest.json`.\n\n"
        "`N01.pdb` is shared by the chemically equivalent CU1 through CU8; their "
        "distinct `cu_index` values remain sequence metadata and map to the current "
        "position-specific RTP snapshot through `template_manifest.json`. Template "
        "names use generic state/equivalence-class identifiers, not chemical labels: "
        "`S`, `N`, and `E` denote starting, normal, and ending states, while the "
        "two digits identify a chemical equivalence class.\n\n"
        "The coordinates come from the original validated system-181 templates "
        "`1S5`, `1R5`, `2R`, `3R`, and `3E`; real atom names come from the current "
        "system-181 RTP.\n",
        encoding="utf-8",
    )
    return manifest


def _probe_sequence(repeats: int) -> list[str]:
    if repeats < 2:
        raise ValueError("At least two CRU repeats are required to exercise all templates")
    total_cus = repeats * 10
    sequence: list[str] = []
    for position in range(total_cus):
        cu_index = position % 10
        if position == 0:
            sequence.append("S00")
        elif position == total_cus - 1:
            sequence.append("E09")
        else:
            sequence.append(f"N{cu_index:02d}")
    return sequence


def _restore_probe_atom_names(
    *,
    source_pdb: Path,
    output_pdb: Path,
    manifest: dict[str, Any],
    sequence: list[str],
) -> None:
    mapping_rows: list[dict[str, str]] = []
    with Path(manifest["atom_name_mapping_csv"]).open(
        encoding="utf-8", newline=""
    ) as handle:
        mapping_rows = list(csv.DictReader(handle))
    atom_names = {
        (row["template_name"], row["rtp_state"], row["polyconf_atom_name"]): row[
            "final_rtp_atom_name"
        ]
        for row in mapping_rows
        if row["rtp_state"] and row["final_rtp_atom_name"]
    }
    output: list[str] = []
    for line in source_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atom_name = line[12:16].strip()
            template_name = line[17:20].strip()
            residue_number = int(line[22:26])
            rtp_state = sequence[residue_number - 1]
            expected_template = manifest["rtp_state_to_template"][rtp_state]
            if template_name != expected_template:
                raise ValueError(
                    f"Residue {residue_number} is {template_name}, expected {expected_template}"
                )
            final_name = atom_names[(template_name, rtp_state, atom_name)]
            line = (
                line[:12]
                + f"{final_name:>4s}"
                + line[16:17]
                + f"{rtp_state:>3s}"
                + line[20:]
            )
        output.append(line)
    output_pdb.write_text("\n".join(output) + "\n", encoding="ascii")


def _write_deduplicated_probe(
    *,
    source_pdb: Path,
    output_pdb: Path,
    template_sequence: list[str],
    output_dir: Path,
) -> dict[str, Any]:
    output: list[str] = []
    for line in source_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atom_name = line[12:16].strip()
            if atom_name == "C1":
                element = line[76:78].strip() or atom_name[0]
                atom_name = polymer_port_name(element, "left")
            elif atom_name == "C2":
                element = line[76:78].strip() or atom_name[0]
                atom_name = polymer_port_name(element, "right")
            line = line[:12] + f"{atom_name:>4s}" + line[16:]
        output.append(line)
    output_pdb.write_text("\n".join(output) + "\n", encoding="ascii")

    atoms, bonds = _read_probe_atoms(output_pdb)
    by_residue: dict[int, list[dict[str, Any]]] = {}
    for atom in atoms:
        by_residue.setdefault(atom["residue_number"], []).append(atom)
    atom_lookup = {
        (atom["residue_number"], atom["name"]): atom for atom in atoms
    }
    residue_checks = []
    for residue_number, expected_name in enumerate(template_sequence, start=1):
        residue_atoms = by_residue.get(residue_number, [])
        observed_names = {atom["residue_name"] for atom in residue_atoms}
        residue_checks.append(
            {
                "residue_number": residue_number,
                "expected_residue_name": expected_name,
                "observed_residue_names": sorted(observed_names),
                "atom_count": len(residue_atoms),
                "accepted": observed_names == {expected_name},
            }
        )
    junction_checks = []
    left_port = polymer_port_name("C", "left")
    right_port = polymer_port_name("C", "right")
    for residue_number in range(1, len(template_sequence)):
        left = atom_lookup[(residue_number, right_port)]
        right = atom_lookup[(residue_number + 1, left_port)]
        edge = tuple(sorted((left["serial"], right["serial"])))
        distance = math.dist(left["xyz"], right["xyz"])
        junction_checks.append(
            {
                "first_residue": residue_number,
                "second_residue": residue_number + 1,
                "distance_A": round(distance, 6),
                "conect_bond_present": edge in bonds,
                "accepted": 1.2 <= distance <= 1.8 and edge in bonds,
            }
        )
    dummy_count = sum(atom["name"] in DUMMY_NAMES for atom in atoms)
    audit = {
        "accepted": (
            len(by_residue) == len(template_sequence)
            and dummy_count == 0
            and all(row["accepted"] for row in residue_checks)
            and all(row["accepted"] for row in junction_checks)
        ),
        "probe_pdb": str(output_pdb.resolve()),
        "sequence": template_sequence,
        "residue_count": len(by_residue),
        "atom_count": len(atoms),
        "dummy_atom_count": dummy_count,
        "polymer_port_names": {"left": left_port, "right": right_port},
        "polymer_port_naming_rule": "<ELEMENT>P<L|R>",
        "residue_checks": residue_checks,
        "junction_checks": junction_checks,
        "junction_distance_min_A": min(row["distance_A"] for row in junction_checks),
        "junction_distance_max_A": max(row["distance_A"] for row in junction_checks),
    }
    write_path = output_dir / "polyconf_deduplicated_probe_audit.json"
    write_path.write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if not audit["accepted"]:
        raise RuntimeError("Deduplicated system181 PolyConf probe validation failed")
    return audit


def _read_probe_atoms(path: Path) -> tuple[list[dict[str, Any]], set[tuple[int, int]]]:
    atoms: list[dict[str, Any]] = []
    bonds: set[tuple[int, int]] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "serial": int(line[6:11]),
                    "name": line[12:16].strip(),
                    "residue_name": line[17:20].strip(),
                    "residue_number": int(line[22:26]),
                    "xyz": (
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    ),
                }
            )
        elif line.startswith("CONECT"):
            fields = line.split()
            if len(fields) >= 3:
                first = int(fields[1])
                for value in fields[2:]:
                    second = int(value)
                    bonds.add(tuple(sorted((first, second))))
    return atoms, bonds


def validate_probe(
    *, probe_pdb: Path, sequence: list[str], manifest: dict[str, Any], output_dir: Path
) -> dict[str, Any]:
    atoms, bonds = _read_probe_atoms(probe_pdb)
    by_residue: dict[int, list[dict[str, Any]]] = {}
    for atom in atoms:
        by_residue.setdefault(atom["residue_number"], []).append(atom)
    templates = {row["template_name"]: row for row in manifest["templates"]}
    mapping_rows: list[dict[str, str]] = []
    mapping_csv = Path(manifest["atom_name_mapping_csv"])
    with mapping_csv.open(encoding="utf-8", newline="") as handle:
        mapping_rows = list(csv.DictReader(handle))
    expected_names = {
        state: {
            row["final_rtp_atom_name"]
            for row in mapping_rows
            if row["rtp_state"] == state and row["final_rtp_atom_name"]
        }
        for state in sequence
    }

    residue_checks: list[dict[str, Any]] = []
    atom_by_residue_name: dict[tuple[int, str], dict[str, Any]] = {}
    for residue_number, state in enumerate(sequence, start=1):
        residue_atoms = by_residue.get(residue_number, [])
        observed_order = [atom["name"] for atom in residue_atoms]
        observed = set(observed_order)
        expected = expected_names[state]
        expected_order = manifest["rtp_atom_order_by_state"][state]
        for atom in residue_atoms:
            atom_by_residue_name[(residue_number, atom["name"])] = atom
        residue_checks.append(
            {
                "residue_number": residue_number,
                "residue_name": state,
                "observed_atom_count": len(residue_atoms),
                "expected_atom_count": len(expected),
                "missing_atoms": sorted(expected - observed),
                "extra_atoms": sorted(observed - expected),
                "observed_atom_order": observed_order,
                "expected_atom_order": expected_order,
                "atom_order_matches_rtp": observed_order == expected_order,
                "accepted": observed == expected and observed_order == expected_order,
            }
        )

    junction_checks: list[dict[str, Any]] = []
    for index in range(len(sequence) - 1):
        first_residue = index + 1
        second_residue = index + 2
        first_state = sequence[index]
        second_state = sequence[index + 1]
        first_template = templates[manifest["rtp_state_to_template"][first_state]]
        second_template = templates[manifest["rtp_state_to_template"][second_state]]
        first_name = first_template["final_port_atoms_by_rtp_state"][first_state]["right"]
        second_name = second_template["final_port_atoms_by_rtp_state"][second_state]["left"]
        first_atom = atom_by_residue_name[(first_residue, first_name)]
        second_atom = atom_by_residue_name[(second_residue, second_name)]
        distance = math.dist(first_atom["xyz"], second_atom["xyz"])
        edge = tuple(sorted((first_atom["serial"], second_atom["serial"])))
        junction_checks.append(
            {
                "first_residue": first_residue,
                "first_atom": first_name,
                "second_residue": second_residue,
                "second_atom": second_name,
                "distance_A": round(distance, 6),
                "conect_bond_present": edge in bonds,
                "accepted": 1.2 <= distance <= 1.8 and edge in bonds,
            }
        )

    dummy_atoms = [atom for atom in atoms if atom["name"] in DUMMY_NAMES]
    audit = {
        "accepted": (
            len(by_residue) == len(sequence)
            and not dummy_atoms
            and all(row["accepted"] for row in residue_checks)
            and all(row["accepted"] for row in junction_checks)
        ),
        "probe_pdb": str(probe_pdb.resolve()),
        "sequence": sequence,
        "residue_count": len(by_residue),
        "expected_residue_count": len(sequence),
        "atom_count": len(atoms),
        "dummy_atom_count": len(dummy_atoms),
        "residue_checks": residue_checks,
        "junction_checks": junction_checks,
        "junction_distance_min_A": min(row["distance_A"] for row in junction_checks),
        "junction_distance_max_A": max(row["distance_A"] for row in junction_checks),
    }
    (output_dir / "polyconf_probe_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    with (output_dir / "polyconf_probe_junctions.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(junction_checks[0]))
        writer.writeheader()
        writer.writerows(junction_checks)
    if not audit["accepted"]:
        raise RuntimeError("System181 polyconf probe validation failed")
    return audit


def build_probe(*, output_dir: Path, manifest: dict[str, Any], repeats: int) -> dict[str, Any]:
    try:
        import numpy as np
        from polyconf.Monomer import Monomer
        from polyconf.PDB import PDB
        from polyconf.Polymer import Polymer
    except ImportError as exc:
        raise RuntimeError(
            "polyconf probe requires the polyconstruct conda environment"
        ) from exc

    random.seed(181)
    np.random.seed(181)
    sequence = _probe_sequence(repeats)
    template_sequence = [manifest["rtp_state_to_template"][state] for state in sequence]
    pdb_dir = output_dir / "pdb"
    polymer = Polymer(Monomer(str(pdb_dir / f"{template_sequence[0]}.pdb")))
    names = {"P": "C1", "Q": "Cx", "R": "Cy", "S": "C2"}
    for template_name in template_sequence[1:]:
        n, nn = polymer.maxresid(), polymer.newresid()
        polymer.extend(
            Monomer(str(pdb_dir / f"{template_name}.pdb")),
            n=n,
            nn=nn,
            names=names,
            joins=[("C2", "C1")],
        )

    pairlist = polymer.gen_pairlist(
        J="C2",
        K="C1",
        first_resid=1,
        last_resid=polymer.maxresid() - 1,
        mult=6,
        same_res=False,
    )
    conformer = polymer.copy()
    conformer.shuffler(pairlist, dummies="Cx Cy")
    solver_pairs = conformer.gen_pairlist(
        J="C2",
        K="C1",
        first_resid=1,
        last_resid=conformer.maxresid(),
        mult=5,
    )
    solver_failed = bool(
        conformer.dihedral_solver(solver_pairs, dummies="Cx Cy", cutoff=0.9)
    )
    if solver_failed:
        raise RuntimeError("polyconf could not resolve the two-CRU probe conformation")

    size_label = f"system181_{len(sequence)}cu_polyconf"
    alias_base = output_dir / f"{size_label}_alias_names"
    writer = PDB(conformer)
    writer.cleanup()
    writer.save(dummies="Cx Cy", fname=str(alias_base))
    alias_pdb = alias_base.with_suffix(".pdb")
    deduplicated_pdb = output_dir / f"{size_label}_deduplicated_rtp.pdb"
    _write_deduplicated_probe(
        source_pdb=alias_pdb,
        output_pdb=deduplicated_pdb,
        template_sequence=template_sequence,
        output_dir=output_dir,
    )
    final_pdb = output_dir / f"{size_label}_rtp_names.pdb"
    _restore_probe_atom_names(
        source_pdb=alias_pdb,
        output_pdb=final_pdb,
        manifest=manifest,
        sequence=sequence,
    )
    return validate_probe(
        probe_pdb=final_pdb,
        sequence=sequence,
        manifest=manifest,
        output_dir=output_dir,
    )


def main() -> None:
    project_dir = Path(__file__).resolve().parents[1]
    workspace_dir = project_dir.parent
    default_package = (
        project_dir
        / "runs/dry2d_integrated_20260815_1_refreshed_20260816/system181/package"
    )
    parser = argparse.ArgumentParser(
        description="Generate system181 CU PDB templates for the polyconf backend"
    )
    parser.add_argument(
        "--reference-script",
        type=Path,
        default=workspace_dir / "Algorithms_for_building_2D_membrane/make_dry_membrane.sh",
    )
    parser.add_argument(
        "--rtp",
        type=Path,
        default=default_package / "cu_state_forcefield/system181_cu_state_draft.rtp",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=project_dir / "runs/system181_polyconf_templates_20260819",
    )
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--probe-repeats", type=int, default=2)
    args = parser.parse_args()

    manifest = generate_templates(
        reference_script=args.reference_script.resolve(),
        rtp_path=args.rtp.resolve(),
        output_dir=args.output_dir.resolve(),
    )
    result: dict[str, Any] = {
        "templates": manifest["template_count"],
        "output_dir": str(args.output_dir.resolve()),
    }
    if args.probe:
        audit = build_probe(
            output_dir=args.output_dir.resolve(),
            manifest=manifest,
            repeats=args.probe_repeats,
        )
        result["probe_accepted"] = audit["accepted"]
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
