#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path


def read_gro(path: Path) -> tuple[list[str], list[tuple[int, str, str]], str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    atom_count = int(lines[1].strip())
    atom_lines = lines[2 : 2 + atom_count]
    atoms = [
        (int(line[0:5]), line[5:10].strip(), line[10:15].strip())
        for line in atom_lines
    ]
    return atom_lines, atoms, lines[2 + atom_count]


def group_residues(
    atom_lines: list[str], atoms: list[tuple[int, str, str]]
) -> list[list[tuple[str, str, str]]]:
    residues: list[list[tuple[str, str, str]]] = []
    previous_resid: int | None = None
    for line, (resid, resname, atomname) in zip(atom_lines, atoms, strict=True):
        if resid != previous_resid:
            residues.append([])
            previous_resid = resid
        residues[-1].append((resname, atomname, line))
    return residues


def reorder_box_to_single_chain_topology(
    *,
    single_chain_gro: Path,
    box_gro: Path,
    output_gro: Path,
    chain_count: int,
) -> dict[str, object]:
    single_lines, single_atoms, _single_box = read_gro(single_chain_gro)
    box_lines, box_atoms, box_line = read_gro(box_gro)
    single_residues = group_residues(single_lines, single_atoms)
    box_residues = group_residues(box_lines, box_atoms)
    expected_residue_count = len(single_residues) * chain_count
    if len(box_residues) != expected_residue_count:
        raise ValueError(
            f"Expected {expected_residue_count} box residues, found {len(box_residues)}"
        )

    input_order_matches: list[bool] = []
    residue_set_matches: list[bool] = []
    reordered_lines: list[str] = []
    for chain_index in range(chain_count):
        chain_matches = True
        for residue_index, template_residue in enumerate(single_residues):
            box_residue = box_residues[
                chain_index * len(single_residues) + residue_index
            ]
            template_resname = template_residue[0][0]
            box_resname = box_residue[0][0]
            template_names = [row[1] for row in template_residue]
            box_names = [row[1] for row in box_residue]
            input_order_matches.append(
                template_resname == box_resname and template_names == box_names
            )
            atom_line_by_name = {row[1]: row[2] for row in box_residue}
            set_matches = (
                template_resname == box_resname
                and len(atom_line_by_name) == len(box_residue)
                and set(template_names) == set(box_names)
            )
            residue_set_matches.append(set_matches)
            chain_matches = chain_matches and set_matches
            if set_matches:
                reordered_lines.extend(atom_line_by_name[name] for name in template_names)
        if not chain_matches:
            raise ValueError(f"Atom inventory mismatch in chain {chain_index + 1}")

    reordering_applied = not all(input_order_matches)
    if reordering_applied:
        output_lines = [
            "CrossParGen compatibility reorder to single-chain pdb2gmx atom order",
            str(len(reordered_lines)),
        ]
        for atom_number, line in enumerate(reordered_lines, start=1):
            output_lines.append(line[:15] + f"{atom_number % 100000:5d}" + line[20:])
        output_lines.append(box_line)
        output_gro.write_text("\n".join(output_lines) + "\n", encoding="utf-8")
    else:
        output_gro.write_text(box_gro.read_text(encoding="utf-8"), encoding="utf-8")

    output_lines_read, output_atoms, _output_box = read_gro(output_gro)
    output_residues = group_residues(output_lines_read, output_atoms)
    output_order_matches: list[bool] = []
    for chain_index in range(chain_count):
        for residue_index, template_residue in enumerate(single_residues):
            output_residue = output_residues[
                chain_index * len(single_residues) + residue_index
            ]
            output_order_matches.append(
                template_residue[0][0] == output_residue[0][0]
                and [row[1] for row in template_residue]
                == [row[1] for row in output_residue]
            )
    return {
        "single_chain_atom_count": len(single_atoms),
        "box_atom_count": len(box_atoms),
        "single_chain_residue_count": len(single_residues),
        "box_residue_count": len(box_residues),
        "input_residue_order_match_count": sum(input_order_matches),
        "input_residue_order_mismatch_count": len(input_order_matches)
        - sum(input_order_matches),
        "all_residue_atom_sets_match": all(residue_set_matches),
        "all_input_residue_orders_match": all(input_order_matches),
        "coordinate_reordering_applied": reordering_applied,
        "all_output_residue_orders_match": all(output_order_matches),
        "output_box_gro": str(output_gro.resolve()),
    }


def set_molecule_count(
    source: Path, output: Path, chain_count: int
) -> tuple[str, int]:
    lines = source.read_text(encoding="utf-8").splitlines()
    section = None
    molecule_rows: list[tuple[int, list[str]]] = []
    for index, raw in enumerate(lines):
        line = raw.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip().lower()
            continue
        if section == "molecules" and line and not line.startswith("#"):
            fields = line.split()
            if len(fields) >= 2:
                molecule_rows.append((index, fields))
    if len(molecule_rows) != 1:
        raise ValueError(
            f"Expected one molecule row in single-chain topology, found {molecule_rows}"
        )
    index, fields = molecule_rows[0]
    original_count = int(fields[1])
    lines[index] = f"{fields[0]:<24s} {chain_count}"
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return fields[0], original_count


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Validate a repeated-chain GRO and set its topology molecule count"
    )
    parser.add_argument("--single-chain-gro", type=Path, required=True)
    parser.add_argument("--box-gro", type=Path, required=True)
    parser.add_argument("--output-box-gro", type=Path, required=True)
    parser.add_argument("--source-topology", type=Path, required=True)
    parser.add_argument("--output-topology", type=Path, required=True)
    parser.add_argument("--chain-count", type=int, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()

    reorder_audit = reorder_box_to_single_chain_topology(
        single_chain_gro=args.single_chain_gro,
        box_gro=args.box_gro,
        output_gro=args.output_box_gro,
        chain_count=args.chain_count,
    )
    single_count = int(reorder_audit["single_chain_atom_count"])
    box_count = int(reorder_audit["box_atom_count"])
    expected_count = single_count * args.chain_count
    molecule_name, original_molecule_count = set_molecule_count(
        args.source_topology, args.output_topology, args.chain_count
    )
    accepted = (
        original_molecule_count == 1
        and box_count == expected_count
        and bool(reorder_audit["all_residue_atom_sets_match"])
        and bool(reorder_audit["all_output_residue_orders_match"])
    )
    audit = {
        "accepted": accepted,
        "single_chain_atom_count": single_count,
        "chain_count": args.chain_count,
        "expected_box_atom_count": expected_count,
        "observed_box_atom_count": box_count,
        "coordinate_reordering": reorder_audit,
        "molecule_name": molecule_name,
        "source_molecule_count": original_molecule_count,
        "output_molecule_count": args.chain_count,
        "source_topology": str(args.source_topology.resolve()),
        "output_topology": str(args.output_topology.resolve()),
    }
    args.audit.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    if not accepted:
        raise SystemExit("Repeated-chain topology preparation failed validation")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
