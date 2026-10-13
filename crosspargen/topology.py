from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any

from .audit import resolve_topology_include, write_csv_rows, write_json


def parse_gromacs_topology(path: Path) -> tuple[dict[int, dict[str, Any]], set[tuple[int, int]]]:
    atoms: dict[int, dict[str, Any]] = {}
    bonds: set[tuple[int, int]] = set()
    section = None
    with path.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 5:
                try:
                    atom_id = int(parts[0])
                    resid = int(parts[2])
                except ValueError:
                    continue
                atoms[atom_id] = {
                    "resid": resid,
                    "resname": parts[3],
                    "atomname": parts[4],
                }
            elif section == "bonds" and len(parts) >= 2:
                try:
                    ai = int(parts[0])
                    aj = int(parts[1])
                except ValueError:
                    continue
                bonds.add((min(ai, aj), max(ai, aj)))
    return atoms, bonds


def _parse_gromacs_molecule_templates(
    path: Path,
    *,
    visited: set[Path] | None = None,
) -> tuple[dict[str, dict[str, Any]], list[tuple[str, int]]]:
    """Read local GROMACS includes and retain molecule-local atom graphs."""
    path = path.resolve()
    visited = set() if visited is None else visited
    if path in visited or not path.is_file():
        return {}, []
    visited.add(path)
    templates: dict[str, dict[str, Any]] = {}
    molecules: list[tuple[str, int]] = []
    section = ""
    current_molecule: str | None = None
    awaiting_molecule_name = False
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = raw.strip()
        if stripped.startswith("#include"):
            fields = stripped.split('"')
            if len(fields) >= 2:
                include = resolve_topology_include(path, fields[1])
                included_templates, included_molecules = _parse_gromacs_molecule_templates(
                    include, visited=visited
                )
                for name, template in included_templates.items():
                    templates.setdefault(name, template)
                molecules.extend(included_molecules)
            continue
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            awaiting_molecule_name = section == "moleculetype"
            continue
        parts = line.split()
        if awaiting_molecule_name:
            current_molecule = parts[0]
            templates.setdefault(
                current_molecule,
                {
                    "atoms": {},
                    "bonds": set(),
                    "interaction_rows": defaultdict(list),
                },
            )
            awaiting_molecule_name = False
            continue
        if section == "atoms" and current_molecule and len(parts) >= 5:
            try:
                atom_id = int(parts[0])
                resid = int(parts[2])
            except ValueError:
                continue
            templates[current_molecule]["atoms"][atom_id] = {
                "resid": resid,
                "resname": parts[3],
                "atomname": parts[4],
                "fields": parts,
            }
        elif section == "bonds" and current_molecule and len(parts) >= 2:
            try:
                atom_i, atom_j = int(parts[0]), int(parts[1])
            except ValueError:
                continue
            templates[current_molecule]["bonds"].add(
                (min(atom_i, atom_j), max(atom_i, atom_j))
            )
            templates[current_molecule]["interaction_rows"]["bonds"].append(parts)
        elif (
            section in {"pairs", "pairs_nb", "angles", "dihedrals", "constraints"}
            and current_molecule
        ):
            templates[current_molecule]["interaction_rows"][section].append(parts)
        elif section == "molecules" and len(parts) >= 2:
            try:
                molecules.append((parts[0], int(parts[1])))
            except ValueError:
                continue
    return templates, molecules


def parse_gromacs_system_topology(
    path: Path,
) -> tuple[dict[int, dict[str, Any]], set[tuple[int, int]], dict[str, Any]]:
    """Expand molecule templates according to the top-level [ molecules ]."""
    templates, molecules = _parse_gromacs_molecule_templates(path)
    if not molecules:
        atoms, bonds = parse_gromacs_topology(path)
        return atoms, bonds, {"mode": "flat", "molecules": []}

    atoms: dict[int, dict[str, Any]] = {}
    bonds: set[tuple[int, int]] = set()
    atom_offset = 0
    residue_offset = 0
    instances: list[dict[str, Any]] = []
    for molecule_name, count in molecules:
        template = templates.get(molecule_name)
        if template is None:
            raise ValueError(
                f"[ molecules ] references undefined molecule type {molecule_name!r}"
            )
        local_atoms = template["atoms"]
        local_bonds = template["bonds"]
        local_residue_count = max(
            (int(atom["resid"]) for atom in local_atoms.values()), default=0
        )
        for instance_index in range(count):
            instance_start = atom_offset + 1
            for local_id, atom in sorted(local_atoms.items()):
                global_id = atom_offset + int(local_id)
                atoms[global_id] = {
                    **atom,
                    "resid": residue_offset + int(atom["resid"]),
                    "molecule_name": molecule_name,
                    "molecule_instance": instance_index,
                }
            for atom_i, atom_j in local_bonds:
                bonds.add((atom_offset + atom_i, atom_offset + atom_j))
            atom_offset += len(local_atoms)
            residue_offset += local_residue_count
            instances.append(
                {
                    "molecule_name": molecule_name,
                    "instance_index": instance_index,
                    "atom_start": instance_start,
                    "atom_end": atom_offset,
                }
            )
    return atoms, bonds, {
        "mode": "molecule_templates_expanded",
        "molecules": [{"name": name, "count": count} for name, count in molecules],
        "instances": instances,
    }


def write_expanded_qc_topology(source: Path, output: Path) -> dict[str, Any]:
    """Write a global-index topology for legacy geometry/QC parsers.

    GROMACS topologies keep atom indices local to each ``moleculetype``.  The
    historical cleanup tools instead expect one global atom index space.  This
    adapter expands ``[ molecules ]`` without replacing the production
    topology used by GROMACS.
    """
    source = source.resolve()
    templates, molecules = _parse_gromacs_molecule_templates(source)
    if not molecules:
        output.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
        atoms, bonds = parse_gromacs_topology(output)
        return {
            "mode": "already_flat",
            "source": str(source),
            "output": str(output),
            "atom_count": len(atoms),
            "bond_count": len(bonds),
        }

    atom_rows: list[list[str]] = []
    interaction_rows: dict[str, list[list[str]]] = {
        name: []
        for name in ("bonds", "pairs", "pairs_nb", "angles", "dihedrals", "constraints")
    }
    arity = {
        "bonds": 2,
        "pairs": 2,
        "pairs_nb": 2,
        "angles": 3,
        "dihedrals": 4,
        "constraints": 2,
    }
    atom_offset = 0
    residue_offset = 0
    instances: list[dict[str, Any]] = []
    for molecule_name, count in molecules:
        template = templates.get(molecule_name)
        if template is None:
            raise ValueError(
                f"[ molecules ] references undefined molecule type {molecule_name!r}"
            )
        local_atoms = template["atoms"]
        local_ids = sorted(local_atoms)
        if not local_ids:
            raise ValueError(f"Molecule type {molecule_name!r} has no atoms")
        local_residue_count = max(int(atom["resid"]) for atom in local_atoms.values())
        for instance_index in range(count):
            id_map = {
                local_id: atom_offset + position
                for position, local_id in enumerate(local_ids, start=1)
            }
            for local_id in local_ids:
                fields = list(local_atoms[local_id]["fields"])
                fields[0] = str(id_map[local_id])
                fields[2] = str(residue_offset + int(fields[2]))
                if len(fields) >= 6:
                    try:
                        fields[5] = str(residue_offset + int(fields[5]))
                    except ValueError:
                        pass
                atom_rows.append(fields)
            for section, rows in template["interaction_rows"].items():
                count_ids = arity.get(section)
                if count_ids is None:
                    continue
                for row in rows:
                    mapped = list(row)
                    try:
                        mapped[:count_ids] = [
                            str(id_map[int(value)]) for value in row[:count_ids]
                        ]
                    except (KeyError, ValueError):
                        continue
                    interaction_rows[section].append(mapped)
            instance_atom_count = len(local_ids)
            instances.append(
                {
                    "molecule_name": molecule_name,
                    "instance_index": instance_index,
                    "atom_start": atom_offset + 1,
                    "atom_end": atom_offset + instance_atom_count,
                }
            )
            atom_offset += instance_atom_count
            residue_offset += local_residue_count

    forcefield_includes = [
        raw.strip()
        for raw in source.read_text(encoding="utf-8", errors="ignore").splitlines()
        if raw.lstrip().startswith("#include") and "forcefield.itp" in raw
    ]
    lines = [
        "; CrossParGen global-index topology for geometry/QC tools only",
        "; The production GROMACS topology remains unchanged.",
        "",
        *forcefield_includes,
        "",
        "[ moleculetype ]",
        "CROSSPARGEN_QC_SYSTEM 3",
        "",
        "[ atoms ]",
    ]
    lines.extend(" ".join(row) for row in atom_rows)
    for section in ("bonds", "pairs", "pairs_nb", "angles", "dihedrals", "constraints"):
        rows = interaction_rows[section]
        if not rows:
            continue
        lines.extend(("", f"[ {section} ]"))
        lines.extend(" ".join(row) for row in rows)
    lines.extend(
        (
            "",
            "[ system ]",
            "CrossParGen geometry/QC compatibility topology",
            "",
            "[ molecules ]",
            "CROSSPARGEN_QC_SYSTEM 1",
        )
    )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "mode": "molecule_templates_expanded_for_qc",
        "source": str(source),
        "output": str(output),
        "atom_count": len(atom_rows),
        "bond_count": len(interaction_rows["bonds"]),
        "angle_count": len(interaction_rows["angles"]),
        "dihedral_count": len(interaction_rows["dihedrals"]),
        "molecules": [{"name": name, "count": count} for name, count in molecules],
        "instances": instances,
    }


def audit_network_connectivity(
    top_path: Path,
    gro_path: Path,
    *,
    excluded_resnames: tuple[str, ...] = ("CL", "BR"),
    crosslinker_resname: str | None = "XLK",
    expected_crosslinker_external_bonds: int = 2,
    expected_component_count: int = 1,
) -> dict[str, Any]:
    atoms, bonds, parser_audit = parse_gromacs_system_topology(top_path)
    excluded = set(excluded_resnames)
    network_atoms = {
        atom_id: atom for atom_id, atom in atoms.items() if atom["resname"] not in excluded
    }
    adjacency: dict[int, set[int]] = {atom_id: set() for atom_id in network_atoms}
    network_bonds = 0
    for atom_i, atom_j in bonds:
        if atom_i not in adjacency or atom_j not in adjacency:
            continue
        adjacency[atom_i].add(atom_j)
        adjacency[atom_j].add(atom_i)
        network_bonds += 1

    components: list[list[int]] = []
    seen: set[int] = set()
    for root in sorted(adjacency):
        if root in seen:
            continue
        component: list[int] = []
        queue: deque[int] = deque([root])
        seen.add(root)
        while queue:
            atom_id = queue.popleft()
            component.append(atom_id)
            for neighbor in adjacency[atom_id]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    queue.append(neighbor)
        components.append(component)
    components.sort(key=len, reverse=True)

    gro_lines = gro_path.read_text(encoding="utf-8", errors="replace").splitlines()
    gro_atom_count = int(gro_lines[1].strip())
    gro_network_ids: set[int] = set()
    gro_excluded_counts: Counter[str] = Counter()
    for line in gro_lines[2 : 2 + gro_atom_count]:
        atom_id = int(line[15:20])
        resname = line[5:10].strip()
        if resname in excluded:
            gro_excluded_counts[resname] += 1
        else:
            gro_network_ids.add(atom_id)

    crosslinker_rows: list[dict[str, Any]] = []
    if crosslinker_resname is not None:
        residue_atoms: dict[int, set[int]] = defaultdict(set)
        for atom_id, atom in network_atoms.items():
            if atom["resname"] == crosslinker_resname:
                residue_atoms[int(atom["resid"])].add(atom_id)
        for resid, member_atoms in sorted(residue_atoms.items()):
            external_bonds = {
                (min(atom_id, neighbor), max(atom_id, neighbor))
                for atom_id in member_atoms
                for neighbor in adjacency[atom_id]
                if neighbor not in member_atoms
            }
            crosslinker_rows.append(
                {
                    "resid": resid,
                    "atom_count": len(member_atoms),
                    "external_bond_count": len(external_bonds),
                    "external_bonds": [list(pair) for pair in sorted(external_bonds)],
                    "passed": len(external_bonds) == expected_crosslinker_external_bonds,
                }
            )

    largest_size = len(components[0]) if components else 0
    network_atom_count = len(network_atoms)
    missing_coordinate_ids = sorted(set(network_atoms) - gro_network_ids)
    unexpected_nonexcluded_coordinate_ids = sorted(gro_network_ids - set(network_atoms))
    wrong_crosslinkers = [row for row in crosslinker_rows if not row["passed"]]
    accepted = (
        network_atom_count > 0
        and len(components) == expected_component_count
        and sum(len(component) for component in components) == network_atom_count
        and not missing_coordinate_ids
        and not unexpected_nonexcluded_coordinate_ids
        and not wrong_crosslinkers
    )
    return {
        "topology": str(top_path),
        "coordinates": str(gro_path),
        "excluded_resnames": list(excluded_resnames),
        "gro_atom_count": gro_atom_count,
        "gro_excluded_atom_counts": dict(sorted(gro_excluded_counts.items())),
        "network_atom_count": network_atom_count,
        "network_bond_count": network_bonds,
        "component_count": len(components),
        "expected_component_count": expected_component_count,
        "component_sizes": [len(component) for component in components],
        "largest_component_size": largest_size,
        "largest_component_fraction": (
            largest_size / network_atom_count if network_atom_count else 0.0
        ),
        "isolated_atom_count": sum(not neighbors for neighbors in adjacency.values()),
        "missing_coordinate_ids": missing_coordinate_ids,
        "unexpected_nonexcluded_coordinate_ids": unexpected_nonexcluded_coordinate_ids,
        "crosslinker_resname": crosslinker_resname,
        "crosslinker_residue_count": len(crosslinker_rows),
        "expected_crosslinker_external_bonds": expected_crosslinker_external_bonds,
        "crosslinkers_with_wrong_external_bond_count": wrong_crosslinkers,
        "crosslinkers": crosslinker_rows,
        "accepted": accepted,
        "topology_parser": parser_audit,
    }


def endpoints_from_mapping_json(path: Path) -> dict[str, str]:
    mapping = json.loads(path.read_text(encoding="utf-8"))
    endpoints = mapping["replacement"]["chain_continuation_endpoints"]
    return {endpoint["fragment_atom"]: endpoint["neighbor_atom"] for endpoint in endpoints}


def endpoints_from_pairs(pairs: list[str]) -> dict[str, str]:
    endpoints: dict[str, str] = {}
    for pair in pairs:
        if ":" not in pair:
            raise ValueError(f"expected endpoint pair FRAGMENT_ATOM:TARGET_ATOM, got {pair!r}")
        fragment_atom, target_atom = pair.split(":", 1)
        if not fragment_atom or not target_atom:
            raise ValueError(f"invalid endpoint pair {pair!r}")
        endpoints[fragment_atom] = target_atom
    return endpoints


def check_expected_special_bonds(
    top_path: Path,
    insertion_csv: Path,
    endpoints: dict[str, str],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    atoms, bonds = parse_gromacs_topology(top_path)
    rows: list[dict[str, Any]] = []
    checked = 0
    missing = 0
    skipped = 0

    with insertion_csv.open(encoding="utf-8", errors="ignore", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            fragment_atom = row.get("new_atomname", "")
            if fragment_atom not in endpoints:
                skipped += 1
                continue
            checked += 1
            expected_target_atom = endpoints[fragment_atom]
            try:
                new_serial = int(row["new_serial"])
                target_serial = int(row["target_new_serial"])
            except (KeyError, TypeError, ValueError):
                missing += 1
                rows.append(
                    {
                        **row,
                        "expected_target_atom": expected_target_atom,
                        "top_new_atom": "",
                        "top_target_atom": "",
                        "bond_written": "false",
                        "reason": "missing or invalid serial columns",
                    }
                )
                continue

            new_atom = atoms.get(new_serial, {})
            target_atom = atoms.get(target_serial, {})
            pair = (min(new_serial, target_serial), max(new_serial, target_serial))
            atom_match = new_atom.get("atomname") == fragment_atom and target_atom.get("atomname") == expected_target_atom
            written = pair in bonds and atom_match
            if not written:
                missing += 1

            rows.append(
                {
                    "new_resseq": row.get("new_resseq", ""),
                    "new_chain": row.get("new_chain", ""),
                    "new_atomname": fragment_atom,
                    "new_serial": new_serial,
                    "target_new_serial": target_serial,
                    "target_chain": row.get("target_chain", ""),
                    "target_resseq": row.get("target_resseq", ""),
                    "target_atomname_final": row.get("target_atomname_final", ""),
                    "expected_target_atom": expected_target_atom,
                    "top_new_atom": new_atom.get("atomname", ""),
                    "top_target_atom": target_atom.get("atomname", ""),
                    "bond_written": str(written).lower(),
                    "reason": "" if written else "bond missing or atom-name mismatch",
                }
            )

    summary = {
        "top": str(top_path),
        "insertion": str(insertion_csv),
        "endpoints": endpoints,
        "atom_count": len(atoms),
        "bond_count": len(bonds),
        "checked": checked,
        "missing": missing,
        "skipped": skipped,
        "passed": missing == 0,
    }
    return rows, summary


def write_special_bond_check(
    top_path: Path,
    insertion_csv: Path,
    endpoints: dict[str, str],
    out_csv: Path,
    summary_json: Path,
) -> dict[str, Any]:
    rows, summary = check_expected_special_bonds(top_path, insertion_csv, endpoints)
    fieldnames = [
        "new_resseq",
        "new_chain",
        "new_atomname",
        "new_serial",
        "target_new_serial",
        "target_chain",
        "target_resseq",
        "target_atomname_final",
        "expected_target_atom",
        "top_new_atom",
        "top_target_atom",
        "bond_written",
        "reason",
    ]
    write_csv_rows(out_csv, rows, fieldnames=fieldnames)
    summary = {**summary, "out_csv": str(out_csv)}
    write_json(summary_json, summary)
    return summary
