#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.port_naming import polymer_port_name


SUBSECTIONS = {"atoms", "bonds", "angles", "dihedrals", "impropers", "exclusions"}
NORMAL_EQUIVALENT_STATES = tuple(f"N{index:02d}" for index in range(1, 9))
BRANCH_EQUIVALENT_STATES = tuple(f"B{index:02d}" for index in range(1, 9))
SYSTEM181_LEFT_PORT = polymer_port_name("C", "left")
SYSTEM181_RIGHT_PORT = polymer_port_name("C", "right")


@dataclass
class RtpResidue:
    name: str
    sections: dict[str, list[list[str]]] = field(default_factory=dict)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def parse_rtp(path: Path) -> dict[str, RtpResidue]:
    residues: dict[str, RtpResidue] = {}
    current: RtpResidue | None = None
    subsection: str | None = None
    header = re.compile(r"^\[\s*([^\]]+?)\s*\]$")
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith(";"):
            continue
        match = header.match(line)
        if match:
            name = match.group(1).strip()
            if name == "bondedtypes":
                current = None
                subsection = None
            elif name in SUBSECTIONS:
                if current is None:
                    raise ValueError(f"RTP subsection {name} appears outside a residue")
                subsection = name
                current.sections.setdefault(name, [])
            else:
                current = RtpResidue(name=name)
                residues[name] = current
                subsection = None
            continue
        if current is not None and subsection is not None:
            current.sections[subsection].append(line.split())
    return residues


def mapping_from_template_manifest(
    mapping_csv: Path,
) -> tuple[dict[str, dict[str, str]], list[dict[str, str]]]:
    old_to_generic: dict[str, dict[str, str]] = {}
    audit_rows: list[dict[str, str]] = []
    for row in read_csv(mapping_csv):
        old_state = row.get("rtp_state", "")
        old_atom = row.get("final_rtp_atom_name", "")
        source_atom = row.get("source_atom_name", "")
        if not old_state or not old_atom:
            continue
        if source_atom == "C1":
            generic_atom = polymer_port_name(row["element"], "left")
        elif source_atom == "C2":
            generic_atom = polymer_port_name(row["element"], "right")
        else:
            generic_atom = source_atom
        old_to_generic.setdefault(old_state, {})[old_atom] = generic_atom
        audit_rows.append(
            {
                "old_residue": old_state,
                "new_residue": "",
                "old_atom": old_atom,
                "new_atom": generic_atom,
                "source_atom": source_atom,
                "role": row.get("role", ""),
            }
        )

    for branch_state in BRANCH_EQUIVALENT_STATES:
        normal_state = "N" + branch_state[1:]
        if normal_state not in old_to_generic:
            raise KeyError(f"Missing normal-state map for {branch_state}")
        old_to_generic[branch_state] = dict(old_to_generic[normal_state])
        for old_atom, new_atom in old_to_generic[branch_state].items():
            audit_rows.append(
                {
                    "old_residue": branch_state,
                    "new_residue": "B01",
                    "old_atom": old_atom,
                    "new_atom": new_atom,
                    "source_atom": "matched_normal_state_atom",
                    "role": "branch_state_projection",
                }
            )
    return old_to_generic, audit_rows


def residue_name_map() -> dict[str, str]:
    mapping = {
        "S00": "S00",
        "N00": "N00",
        "N09": "N02",
        "E09": "E02",
        "XLK": "XLK",
    }
    mapping.update({state: "N01" for state in NORMAL_EQUIVALENT_STATES})
    mapping.update({state: "B01" for state in BRANCH_EQUIVALENT_STATES})
    return mapping


def transform_token(token: str, atom_map: dict[str, str]) -> str:
    if token.startswith("+"):
        return "+" + SYSTEM181_LEFT_PORT
    if token.startswith("-"):
        return "-" + SYSTEM181_RIGHT_PORT
    return atom_map.get(token, token)


def transform_residue(
    residue: RtpResidue,
    *,
    new_name: str,
    atom_map: dict[str, str],
) -> RtpResidue:
    transformed = RtpResidue(name=new_name)
    for section, rows in residue.sections.items():
        output_rows: list[list[str]] = []
        for row in rows:
            if section == "atoms":
                output_rows.append([atom_map[row[0]], *row[1:]])
            else:
                output_rows.append([transform_token(token, atom_map) for token in row])
        transformed.sections[section] = output_rows
    return transformed


def residue_signature(residue: RtpResidue) -> str:
    return json.dumps(residue.sections, sort_keys=True, separators=(",", ":"))


def render_rtp(path: Path, residues: list[RtpResidue]) -> None:
    lines = [
        "[ bondedtypes ]",
        "; bonds  angles  dihedrals  impropers all_dihedrals nrexcl HH14 RemoveDih",
        "     1       1          3          1        1         3      1     0",
        "",
    ]
    for residue in residues:
        lines.extend([f"[ {residue.name} ]", ""])
        for section, rows in residue.sections.items():
            lines.append(f" [ {section} ]")
            for row in rows:
                if section == "atoms":
                    lines.append(
                        f"    {row[0]:<6s} {row[1]:<14s} {float(row[2]):>10.6f}    {row[3]}"
                    )
                else:
                    lines.append("    " + "    ".join(row))
            lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def section_counts(residues: list[RtpResidue]) -> dict[str, dict[str, int]]:
    return {
        residue.name: {
            section: len(residue.sections.get(section, []))
            for section in sorted(SUBSECTIONS)
        }
        for residue in residues
    }


def transform_cross_special_bond_impropers(
    source: Path,
    destination: Path,
    *,
    residue_map: dict[str, str],
    atom_maps: dict[str, dict[str, str]],
) -> dict[str, Any]:
    payload = json.loads(source.read_text(encoding="utf-8"))
    transformed: dict[tuple[str, str, tuple[str, ...]], dict[str, Any]] = {}
    for source_row in payload.get("templates", []):
        row = dict(source_row)
        old_residue = str(row["gromacs_residue_name"])
        atom_map = atom_maps[old_residue]
        atoms = [
            token
            if token == "<SPECIAL_BOND_ATOM>"
            else transform_token(str(token), atom_map)
            for token in row["atoms"]
        ]
        row["source_target_state"] = row["target_state"]
        row["target_state"] = residue_map[old_residue]
        row["gromacs_residue_name"] = residue_map[old_residue]
        row["center"] = atom_map[str(row["center"])]
        row["atoms"] = atoms
        key = (row["gromacs_residue_name"], row["center"], tuple(atoms))
        transformed.setdefault(key, row)
    rows = [transformed[key] for key in sorted(transformed)]
    output = {
        "source": str(source.resolve()),
        "count": len(rows),
        "templates": rows,
        "deduplication": "chemically equivalent CU1-CU8 branch templates collapsed",
    }
    write_json(destination, output)
    return output


def transform_specbond(
    source: Path,
    destination: Path,
    *,
    residue_map: dict[str, str],
    atom_maps: dict[str, dict[str, str]],
) -> list[dict[str, Any]]:
    input_lines = [
        line.split()
        for line in source.read_text(encoding="utf-8").splitlines()[1:]
        if line.strip()
    ]
    transformed: dict[tuple[str, ...], list[str]] = {}
    for fields in input_lines:
        old_left_residue = fields[0]
        old_right_residue = fields[3]
        fields[0] = residue_map.get(old_left_residue, old_left_residue)
        fields[1] = atom_maps.get(old_left_residue, {}).get(fields[1], fields[1])
        fields[3] = residue_map.get(old_right_residue, old_right_residue)
        fields[4] = atom_maps.get(old_right_residue, {}).get(fields[4], fields[4])
        fields[7] = residue_map.get(fields[7], fields[7])
        fields[8] = residue_map.get(fields[8], fields[8])
        transformed[tuple(fields)] = fields
    rows = [transformed[key] for key in sorted(transformed)]
    destination.write_text(
        str(len(rows)) + "\n" + "\n".join(" ".join(row) for row in rows) + "\n",
        encoding="utf-8",
    )
    return [
        {
            "left_residue": row[0],
            "left_atom": row[1],
            "right_residue": row[3],
            "right_atom": row[4],
            "distance_nm": float(row[6]),
        }
        for row in rows
    ]


def transform_pdb(
    source: Path,
    destination: Path,
    *,
    residue_map: dict[str, str],
    atom_maps: dict[str, dict[str, str]],
) -> dict[str, Any]:
    output: list[str] = []
    changed_atoms = 0
    residue_occurrences: set[tuple[str, int, str, str]] = set()
    for line in source.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            old_atom = line[12:16].strip()
            old_residue = line[17:20].strip()
            new_residue = residue_map.get(old_residue, old_residue)
            new_atom = atom_maps.get(old_residue, {}).get(old_atom, old_atom)
            residue_number = int(line[22:26])
            chain = line[21:22]
            residue_occurrences.add((chain, residue_number, old_residue, new_residue))
            if new_atom != old_atom or new_residue != old_residue:
                changed_atoms += 1
            line = (
                line[:12]
                + f"{new_atom:>4s}"
                + line[16:17]
                + f"{new_residue:>3s}"
                + line[20:]
            )
        output.append(line)
    destination.write_text("\n".join(output) + "\n", encoding="ascii")
    return {
        "source": str(source.resolve()),
        "destination": str(destination.resolve()),
        "changed_atom_line_count": changed_atoms,
        "residue_occurrence_count": len(residue_occurrences),
    }


def transform_insertion_csv(
    source: Path,
    destination: Path,
    *,
    residue_map: dict[str, str],
    atom_maps: dict[str, dict[str, str]],
) -> dict[str, Any]:
    rows = read_csv(source)
    for row in rows:
        old_residue = row["polymer_residue_name"]
        old_atom = row["polymer_atom_name"]
        row["polymer_residue_name"] = residue_map[old_residue]
        row["polymer_atom_name"] = atom_maps[old_residue][old_atom]
        linker_residue = row["linker_residue_name"]
        linker_atom = row["linker_atom_name"]
        row["linker_residue_name"] = residue_map.get(linker_residue, linker_residue)
        row["linker_atom_name"] = atom_maps.get(linker_residue, {}).get(
            linker_atom, linker_atom
        )
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return {
        "source": str(source.resolve()),
        "destination": str(destination.resolve()),
        "row_count": len(rows),
        "polymer_residue_names": sorted({row["polymer_residue_name"] for row in rows}),
        "polymer_atom_names": sorted({row["polymer_atom_name"] for row in rows}),
    }


def build(args: argparse.Namespace) -> dict[str, Any]:
    source_ff = args.source_forcefield.resolve()
    source_package = source_ff.parent.parent
    draft_audit_path = (
        source_package / "cu_state_forcefield/cu_state_forcefield_draft_audit.json"
    )
    if not draft_audit_path.exists():
        raise FileNotFoundError(f"Missing CU-state draft audit: {draft_audit_path}")
    draft_audit = json.loads(draft_audit_path.read_text(encoding="utf-8"))
    if not draft_audit.get("rtp_ready_for_pdb2gmx", False):
        raise ValueError(
            "Refusing to deduplicate an incomplete CU-state RTP: "
            + "; ".join(draft_audit.get("missing_tasks_before_pdb2gmx", []))
        )
    output_root = args.output_dir.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    ff_dir = output_root / "10Q5_SYSTEM181_DEDUP.ff"
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    shutil.copytree(source_ff, ff_dir)

    old_residues = parse_rtp(source_ff / "aminoacids.rtp")
    atom_maps, atom_audit_rows = mapping_from_template_manifest(
        args.template_mapping.resolve()
    )
    residue_map = residue_name_map()
    atom_maps["XLK"] = {
        row[0]: row[0] for row in old_residues["XLK"].sections["atoms"]
    }

    transformed_by_old: dict[str, RtpResidue] = {}
    for old_name, new_name in residue_map.items():
        transformed_by_old[old_name] = transform_residue(
            old_residues[old_name],
            new_name=new_name,
            atom_map=atom_maps[old_name],
        )

    normal_signatures = {
        residue_signature(transformed_by_old[state]) for state in NORMAL_EQUIVALENT_STATES
    }
    branch_signatures = {
        residue_signature(transformed_by_old[state]) for state in BRANCH_EQUIVALENT_STATES
    }
    if len(normal_signatures) != 1:
        raise ValueError("N01-N08 are not identical after generic atom renaming")
    if len(branch_signatures) != 1:
        raise ValueError("B01-B08 are not identical after generic atom renaming")

    selected_old_names = ["S00", "N00", "B01", "N01", "N09", "E09", "XLK"]
    deduplicated_residues = [transformed_by_old[name] for name in selected_old_names]
    render_rtp(ff_dir / "aminoacids.rtp", deduplicated_residues)
    source_section_counts = section_counts(
        [old_residues[name] for name in selected_old_names]
    )
    deduplicated_section_counts = section_counts(deduplicated_residues)
    source_selected_improper_count = sum(
        len(old_residues[name].sections.get("impropers", []))
        for name in selected_old_names
    )
    deduplicated_improper_count = sum(
        len(residue.sections.get("impropers", []))
        for residue in deduplicated_residues
    )
    if source_selected_improper_count == 0:
        raise ValueError("Refusing to build a system181 force field with zero RTP impropers")
    if deduplicated_improper_count != source_selected_improper_count:
        raise ValueError(
            "Improper assignments changed while deduplicating system181 RTP: "
            f"source={source_selected_improper_count}, output={deduplicated_improper_count}"
        )

    source_improper_templates = (
        source_ff.parent / "cu_state_cross_special_bond_improper_templates.json"
    )
    transformed_improper_templates = transform_cross_special_bond_impropers(
        source_improper_templates,
        output_root / "cross_special_bond_improper_templates.json",
        residue_map=residue_map,
        atom_maps=atom_maps,
    )

    specbond_rows = transform_specbond(
        source_ff / "specbond.dat",
        ff_dir / "specbond.dat",
        residue_map=residue_map,
        atom_maps=atom_maps,
    )
    shutil.copy2(ff_dir / "specbond.dat", output_root / "specbond.dat")

    active_residue_names = [residue.name for residue in deduplicated_residues]
    (output_root / "residuetypes.dat").write_text(
        "".join(f"{name:<7s} 10Q\n" for name in active_residue_names),
        encoding="utf-8",
    )

    for row in atom_audit_rows:
        row["new_residue"] = residue_map.get(row["old_residue"], row["old_residue"])
    atom_mapping_csv = output_root / "residue_atom_migration.csv"
    with atom_mapping_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(atom_audit_rows[0]))
        writer.writeheader()
        writer.writerows(atom_audit_rows)

    state_map = {
        **{f"CU{index}_NORMAL": "N01" for index in range(1, 9)},
        **{f"CU{index}_BRANCH": "B01" for index in range(1, 9)},
        "CU0_START": "S00",
        "CU0_NORMAL": "N00",
        "CU9_NORMAL": "N02",
        "CU9_END": "E02",
        "XLINK": "XLK",
    }
    occurrence_mapping_path = output_root / "state_to_deduplicated_residue.json"
    write_json(occurrence_mapping_path, state_map)

    pdb_audits = []
    for source_pdb in args.transform_pdb:
        source_pdb = source_pdb.resolve()
        destination = output_root / f"{source_pdb.stem}_deduplicated_rtp.pdb"
        pdb_audits.append(
            transform_pdb(
                source_pdb,
                destination,
                residue_map=residue_map,
                atom_maps=atom_maps,
            )
        )

    insertion_audit = None
    if args.insertion_csv is not None:
        insertion_path = args.insertion_csv.resolve()
        insertion_audit = transform_insertion_csv(
            insertion_path,
            output_root / "crosslink_insertion_map_deduplicated.csv",
            residue_map=residue_map,
            atom_maps=atom_maps,
        )

    audit = {
        "accepted": (
            len(normal_signatures) == 1
            and len(branch_signatures) == 1
            and len(specbond_rows) == 2
            and len(deduplicated_residues) == 7
            and deduplicated_improper_count > 0
            and transformed_improper_templates["count"] > 0
        ),
        "source_forcefield": str(source_ff),
        "forcefield_dir": str(ff_dir),
        "old_active_residue_count": len(residue_map),
        "new_active_residue_count": len(deduplicated_residues),
        "new_residue_names": active_residue_names,
        "polymer_port_names": {
            "left": SYSTEM181_LEFT_PORT,
            "right": SYSTEM181_RIGHT_PORT,
        },
        "polymer_port_naming_rule": "<ELEMENT>P<L|R>",
        "normal_equivalent_states": list(NORMAL_EQUIVALENT_STATES),
        "branch_equivalent_states": list(BRANCH_EQUIVALENT_STATES),
        "normal_signature_count": len(normal_signatures),
        "branch_signature_count": len(branch_signatures),
        "source_draft_audit": str(draft_audit_path),
        "source_selected_section_counts": source_section_counts,
        "deduplicated_section_counts": deduplicated_section_counts,
        "source_selected_improper_count": source_selected_improper_count,
        "deduplicated_improper_count": deduplicated_improper_count,
        "cross_special_bond_improper_template_count": transformed_improper_templates[
            "count"
        ],
        "cross_special_bond_improper_templates": str(
            output_root / "cross_special_bond_improper_templates.json"
        ),
        "specbond_rule_count": len(specbond_rows),
        "specbond_rules": specbond_rows,
        "atom_mapping_csv": str(atom_mapping_csv),
        "state_mapping_json": str(occurrence_mapping_path),
        "transformed_pdbs": pdb_audits,
        "transformed_insertion_audit": insertion_audit,
        "sequence_position_policy": (
            "cu_index remains occurrence metadata and is not encoded in the "
            "deduplicated GROMACS residue name"
        ),
    }
    write_json(output_root / "deduplicated_forcefield_audit.json", audit)
    return audit


def main() -> None:
    project = Path(__file__).resolve().parents[1]
    source_package = (
        project
        / "runs/dry2d_integrated_20260815_1_refreshed_20260816/system181/package"
    )
    template_run = project / "runs/system181_polyconf_templates_20260819"
    parser = argparse.ArgumentParser(
        description="Build an equivalence-deduplicated system181 GROMACS force field"
    )
    parser.add_argument(
        "--source-forcefield",
        type=Path,
        default=source_package / "generated_forcefield/10Q5_SYSTEM181.ff",
    )
    parser.add_argument(
        "--template-mapping",
        type=Path,
        default=template_run / "atom_name_mapping.csv",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=template_run / "deduplicated_forcefield",
    )
    parser.add_argument("--transform-pdb", type=Path, action="append", default=[])
    parser.add_argument(
        "--insertion-csv",
        type=Path,
        default=(
            source_package
            / "system181_full_2d_raw/system181_full_crosslink_insertion_map.csv"
        ),
    )
    args = parser.parse_args()
    audit = build(args)
    print(json.dumps(audit, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
