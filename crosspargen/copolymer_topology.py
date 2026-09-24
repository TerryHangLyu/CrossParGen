from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .copolymer_schema import load_copolymer_schema
from .forcefield_mapping import require_unique_gromacs_atomtype_rows
from .forcefield_suitability import update_forcefield_suitability_runtime
from .topology import parse_gromacs_topology


EXPECTED_MINIMAL_SPECIAL_BONDS = 2
RUNTIME_CHECK_MDP = """; Runtime parameter-completeness gate.
integrator              = steep
emtol                   = 500.0
emstep                  = 0.001
nsteps                  = 0
nstlist                 = 1
cutoff-scheme           = Verlet
rlist                   = 1.0
coulombtype             = PME
rcoulomb                = 1.0
vdwtype                 = Cut-off
rvdw                    = 1.0
pbc                     = xyz
periodic-molecules      = yes
constraints             = none
"""


def _run_logged(
    command: list[str],
    cwd: Path,
    log_path: Path,
    env: dict[str, str] | None = None,
) -> int:
    with log_path.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return completed.returncode


def _prepare_runtime(package_dir: Path, workdir: Path) -> tuple[Path, dict[str, str]]:
    generated_root = package_dir / "generated_forcefield"
    preferred_forcefield_dir = generated_root / "10Q5_XPOLY.ff"
    if preferred_forcefield_dir.is_dir():
        forcefield_dir = preferred_forcefield_dir
    else:
        candidates = sorted(path for path in generated_root.glob("*.ff") if path.is_dir())
        if not candidates:
            raise FileNotFoundError(
                f"No GROMACS force-field directory found under {generated_root}"
            )
        if len(candidates) > 1:
            raise ValueError(
                "Multiple generated GROMACS force-field directories found; "
                f"cannot choose safely: {[path.name for path in candidates]}"
            )
        forcefield_dir = candidates[0]
    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(generated_root / "specbond.dat", workdir / "specbond.dat")
    shutil.copy2(generated_root / "residuetypes.dat", workdir / "residuetypes.dat")
    for link_name in dict.fromkeys(
        [forcefield_dir.name, "10Q5_XPOLY.ff", "10Q5.ff"]
    ):
        local_forcefield = workdir / link_name
        if local_forcefield.is_symlink():
            local_forcefield.unlink()
        elif local_forcefield.exists():
            raise ValueError(
                "Refusing to replace non-symlink runtime force field: "
                f"{local_forcefield}"
            )
        local_forcefield.symlink_to(forcefield_dir, target_is_directory=True)
    env = dict(os.environ)
    env["GMXLIB"] = str(generated_root)
    return forcefield_dir, env


def _write_minimal_pdb(
    package_dir: Path, workdir: Path, schema: dict[str, Any]
) -> tuple[Path, list[dict[str, Any]]]:
    graph = json.loads(
        (package_dir / "crosslinked_typing_model_graph.json").read_text(
            encoding="utf-8"
        )
    )
    instance_order = (
        "A_R0_CRU",
        "A_R1_CRU_BRANCH",
        "A_R2_CRU",
        "B_R0_CRU",
        "B_R1_CRU_BRANCH",
        "B_R2_CRU",
        "XL",
    )
    chain_by_instance = {
        "A_R0_CRU": "A",
        "A_R1_CRU_BRANCH": "A",
        "A_R2_CRU": "A",
        "B_R0_CRU": "B",
        "B_R1_CRU_BRANCH": "B",
        "B_R2_CRU": "B",
        "XL": "X",
    }
    residue_number = {
        "A_R0_CRU": 1,
        "A_R1_CRU_BRANCH": 2,
        "A_R2_CRU": 3,
        "B_R0_CRU": 4,
        "B_R1_CRU_BRANCH": 5,
        "B_R2_CRU": 6,
        "XL": 7,
    }
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for node in graph["nodes"]:
        grouped[node["residue_instance_id"]].append(node)
    if set(grouped) != set(instance_order):
        raise ValueError(f"Unexpected minimal-model residue instances: {sorted(grouped)}")

    all_nodes = [node for instance in instance_order for node in grouped[instance]]
    minima = [
        min(float(node[axis]) for node in all_nodes) for axis in ("x", "y", "z")
    ]
    shift = [10.0 - value for value in minima]
    lines = [
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1"
    ]
    serial_by_key: dict[tuple[str, str], int] = {}
    serial = 0
    for instance in instance_order:
        nodes = sorted(grouped[instance], key=lambda row: int(row["atom_index"]))
        for node in nodes:
            serial += 1
            serial_by_key[(instance, node["local_atom_name"])] = serial
            resname = schema["state_to_rtp"][node["residue_state"]]
            xyz = [
                float(node[axis]) + shift[index]
                for index, axis in enumerate(("x", "y", "z"))
            ]
            lines.append(
                f"ATOM  {serial:5d} {node['local_atom_name']:>4s} "
                f"{resname:>3s} {chain_by_instance[instance]}{residue_number[instance]:4d}"
                f"    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                f"  1.00  0.00          {node['element']:>2s}"
            )
    lines.extend([f"TER   {serial + 1:5d}", "END"])
    path = workdir / "minimal_crosslink.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    branch_atom = schema["special_bonds"][0]["branch_atom"]
    linker_a = schema["special_bonds"][0]["linker_atom"]
    linker_b = schema["special_bonds"][1]["linker_atom"]
    insertion = [
        {
            "link_id": 0,
            "side": "A",
            "polymer_residue_number": 2,
            "polymer_atom_name": branch_atom,
            "linker_residue_number": 7,
            "linker_atom_name": linker_a,
            "input_polymer_serial": serial_by_key[("A_R1_CRU_BRANCH", branch_atom)],
            "input_linker_serial": serial_by_key[("XL", linker_a)],
        },
        {
            "link_id": 0,
            "side": "B",
            "polymer_residue_number": 5,
            "polymer_atom_name": branch_atom,
            "linker_residue_number": 7,
            "linker_atom_name": linker_b,
            "input_polymer_serial": serial_by_key[("B_R1_CRU_BRANCH", branch_atom)],
            "input_linker_serial": serial_by_key[("XL", linker_b)],
        },
    ]
    return path, insertion


def _topology_identity_lookup(
    topology_path: Path,
) -> tuple[dict[tuple[int, str, str], int], set[tuple[int, int]], dict[int, dict[str, Any]]]:
    atoms, bonds = parse_gromacs_topology(topology_path)
    lookup: dict[tuple[int, str, str], int] = {}
    for atom_id, atom in atoms.items():
        key = (int(atom["resid"]), str(atom["resname"]), str(atom["atomname"]))
        if key in lookup:
            raise ValueError(f"Duplicate topology atom identity: {key}")
        lookup[key] = atom_id
    return lookup, bonds, atoms


def _check_special_bonds(
    topology_path: Path,
    rows: list[dict[str, Any]],
    *,
    expected_count: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    lookup, bonds, atoms = _topology_identity_lookup(topology_path)
    checked: list[dict[str, Any]] = []
    expected_pairs: set[tuple[int, int]] = set()
    for row in rows:
        polymer_key = (
            int(row["polymer_residue_number"]),
            "CRB",
            str(row["polymer_atom_name"]),
        )
        linker_key = (
            int(row["linker_residue_number"]),
            "XLK",
            str(row["linker_atom_name"]),
        )
        polymer_id = lookup.get(polymer_key)
        linker_id = lookup.get(linker_key)
        pair = (
            (min(polymer_id, linker_id), max(polymer_id, linker_id))
            if polymer_id is not None and linker_id is not None
            else None
        )
        if pair is not None:
            expected_pairs.add(pair)
        written = pair in bonds if pair is not None else False
        checked.append(
            {
                **row,
                "topology_polymer_atom_id": polymer_id or "",
                "topology_linker_atom_id": linker_id or "",
                "bond_written": str(written).lower(),
                "passed": str(written).lower(),
            }
        )

    boundary_pairs = {
        pair
        for pair in bonds
        if {
            atoms.get(pair[0], {}).get("resname"),
            atoms.get(pair[1], {}).get("resname"),
        }
        == {"CRB", "XLK"}
    }
    missing = sorted(expected_pairs - bonds)
    unexpected = sorted(boundary_pairs - expected_pairs)
    summary = {
        "expected_count": expected_count,
        "checked_count": len(checked),
        "unique_expected_pair_count": len(expected_pairs),
        "topology_boundary_bond_count": len(boundary_pairs),
        "missing_count": len(missing),
        "unexpected_boundary_bond_count": len(unexpected),
        "missing_pairs": missing,
        "unexpected_boundary_pairs": unexpected,
        "passed": (
            len(checked) == expected_count
            and len(expected_pairs) == expected_count
            and len(boundary_pairs) == expected_count
            and not missing
            and not unexpected
            and all(row["passed"] == "true" for row in checked)
        ),
    }
    return checked, summary


def _load_cross_special_bond_improper_templates(package_dir: Path) -> list[dict[str, Any]]:
    path = package_dir / "cross_special_bond_improper_templates.json"
    if not path.is_file():
        return []
    data = json.loads(path.read_text(encoding="utf-8"))
    return list(data.get("templates", []))


def _apply_cross_special_bond_impropers(
    topology_path: Path,
    insertion_rows: list[dict[str, Any]],
    templates: list[dict[str, Any]],
) -> dict[str, Any]:
    if not templates:
        return {
            "required_cross_special_bond_improper_count": 0,
            "augmentation_applied": False,
            "added_count": 0,
            "rows": [],
            "accepted": True,
            "reason": "No cross-special-bond improper templates were required.",
        }
    lookup, _bonds, _atoms = _topology_identity_lookup(topology_path)
    added: list[dict[str, Any]] = []
    existing_lines = topology_path.read_text(encoding="utf-8", errors="replace")
    appended_lines = [
        "",
        "[ dihedrals ]",
        "; cross-special-bond impropers added by CrossParGen topology augmentation",
    ]
    for template in templates:
        for row in insertion_rows:
            if str(row["polymer_atom_name"]) != str(template["center"]):
                continue
            polymer_resid = int(row["polymer_residue_number"])
            linker_resid = int(row["linker_residue_number"])
            atom_tokens = template.get("atom_tokens")
            if atom_tokens:
                atom_keys = [
                    (
                        linker_resid,
                        "XLK",
                        str(row["linker_atom_name"]),
                    )
                    if token in {"<SPECIAL_BOND_ATOM>", "<XLK_SPECIAL_BOND_ATOM>"}
                    else (polymer_resid, str(template.get("residue", "CRB")), str(token))
                    for token in atom_tokens
                ]
            else:
                atom_keys = [
                    (
                        polymer_resid,
                        "CRB",
                        str(template["internal_substituent"]),
                    ),
                    (linker_resid, "XLK", str(row["linker_atom_name"])),
                    (polymer_resid, "CRB", str(template["center"])),
                    (polymer_resid, "CRB", str(template["double_oxygen"])),
                ]
            atom_ids = [lookup.get(key) for key in atom_keys]
            missing = [
                key for key, atom_id in zip(atom_keys, atom_ids) if atom_id is None
            ]
            record = {
                "polymer_residue_number": polymer_resid,
                "linker_residue_number": linker_resid,
                "linker_atom_name": row["linker_atom_name"],
                "template_center": template["center"],
                "template_macro": template["parameter_macro"],
                "atom_keys": [list(key) for key in atom_keys],
                "atom_ids": atom_ids,
                "missing_atom_keys": [list(key) for key in missing],
                "status": "missing_atoms" if missing else "added",
            }
            if not missing:
                appended_lines.append(
                    f"{atom_ids[0]:5d} {atom_ids[1]:5d} {atom_ids[2]:5d} "
                    f"{atom_ids[3]:5d}     1    {template['parameter_macro']}"
                )
            added.append(record)
    if not added:
        return {
            "required_cross_special_bond_improper_count": len(templates),
            "augmentation_applied": False,
            "added_count": 0,
            "rows": [],
            "accepted": False,
            "reason": "Templates existed but no insertion row matched their center atoms.",
        }
    marker = "; Include Position restraint file"
    addition = "\n".join(appended_lines) + "\n"
    if marker in existing_lines:
        updated = existing_lines.replace(marker, addition + "\n" + marker, 1)
    else:
        updated = existing_lines + addition
    topology_path.write_text(updated, encoding="utf-8")
    missing_rows = [row for row in added if row["status"] != "added"]
    return {
        "required_cross_special_bond_improper_count": len(added),
        "augmentation_applied": True,
        "added_count": len(added) - len(missing_rows),
        "rows": added,
        "accepted": not missing_rows,
        "reason": "Cross-special-bond planarity impropers were appended after pdb2gmx.",
    }


def _gro_atom_count(path: Path) -> int:
    with path.open(encoding="utf-8", errors="replace") as handle:
        handle.readline()
        return int(handle.readline().strip())


def _endpoint_valence_and_inventory(
    topology_path: Path,
    coordinate_path: Path,
    insertion_rows: list[dict[str, Any]],
    schema: dict[str, Any],
) -> dict[str, Any]:
    lookup, bonds, atoms = _topology_identity_lookup(topology_path)
    degree: dict[int, int] = defaultdict(int)
    for left, right in bonds:
        degree[left] += 1
        degree[right] += 1
    endpoint_rows: list[dict[str, Any]] = []
    expected_by_linker = {
        row["linker_atom"]: row for row in schema["special_bonds"]
    }
    for row in insertion_rows:
        polymer_key = (
            int(row["polymer_residue_number"]),
            "CRB",
            str(row["polymer_atom_name"]),
        )
        linker_key = (
            int(row["linker_residue_number"]),
            "XLK",
            str(row["linker_atom_name"]),
        )
        polymer_id = lookup.get(polymer_key)
        linker_id = lookup.get(linker_key)
        expected = expected_by_linker[str(row["linker_atom_name"])]
        endpoint_rows.append(
            {
                "polymer_key": polymer_key,
                "linker_key": linker_key,
                "polymer_degree": degree.get(polymer_id, -1),
                "expected_polymer_degree": expected["branch_final_degree"],
                "linker_degree": degree.get(linker_id, -1),
                "expected_linker_degree": expected["linker_final_degree"],
                "passed": (
                    polymer_id is not None
                    and linker_id is not None
                    and degree[polymer_id] == expected["branch_final_degree"]
                    and degree[linker_id] == expected["linker_final_degree"]
                ),
            }
        )
    residue_atom_counts: dict[str, list[int]] = defaultdict(list)
    grouped: dict[tuple[int, str], int] = defaultdict(int)
    grouped_names: dict[tuple[int, str], set[str]] = defaultdict(set)
    for atom in atoms.values():
        key = (int(atom["resid"]), str(atom["resname"]))
        grouped[key] += 1
        grouped_names[key].add(str(atom["atomname"]))
    for (_resid, resname), count in grouped.items():
        residue_atom_counts[resname].append(count)
    residue_inventory_ok = bool(residue_atom_counts) and set(
        residue_atom_counts
    ).issubset(schema["expected_atom_counts"]) and all(
        all(count == int(schema["expected_atom_counts"][residue]) for count in counts)
        for residue, counts in residue_atom_counts.items()
    )
    coordinate_count = _gro_atom_count(coordinate_path)
    return {
        "topology_atom_count": len(atoms),
        "coordinate_atom_count": coordinate_count,
        "atom_counts_match": len(atoms) == coordinate_count,
        "residue_atom_counts": {
            name: sorted(set(counts)) for name, counts in residue_atom_counts.items()
        },
        "residue_inventory_valid": residue_inventory_ok,
        "endpoint_rows": endpoint_rows,
        "endpoint_valences_valid": all(row["passed"] for row in endpoint_rows),
        "passed": (
            len(atoms) == coordinate_count
            and residue_inventory_ok
            and all(row["passed"] for row in endpoint_rows)
        ),
    }


def _write_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    fields = sorted(set().union(*(row.keys() for row in rows)))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _active_interaction_provenance(
    topology_path: Path,
    forcefield_dir: Path,
    *,
    grompp_text: str,
    grompp_passed: bool,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    atom_types: dict[int, str] = {}
    interaction_rows: list[tuple[str, list[int], str]] = []
    section = ""
    for raw in topology_path.read_text(
        encoding="utf-8", errors="replace"
    ).splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        parts = line.split()
        if section == "atoms" and len(parts) >= 2:
            try:
                atom_types[int(parts[0])] = parts[1]
            except ValueError:
                pass
        elif section in {"bonds", "angles", "dihedrals"}:
            required = {"bonds": 2, "angles": 3, "dihedrals": 4}[section]
            try:
                atom_ids = [int(value) for value in parts[:required]]
            except (ValueError, IndexError):
                continue
            if section == "dihedrals":
                macro = next(
                    (
                        value
                        for value in parts[4:]
                        if value in {"improper_Z_CA_X_Y", "improper_O_C_X_Y"}
                    ),
                    "",
                )
                category = "improper_dihedral" if macro else "proper_dihedral"
                interaction_rows.append((category, atom_ids, macro))
            else:
                interaction_rows.append((section[:-1], atom_ids, ""))

    resolved_atom_types = require_unique_gromacs_atomtype_rows(
        forcefield_dir / "ffnonbonded.itp", atom_types.values()
    )
    bonded_classes = {
        atom_type: row["bonded_class"]
        for atom_type, row in resolved_atom_types.items()
    }

    unique: dict[tuple[str, tuple[str, ...], str], dict[str, Any]] = {}
    for category, atom_ids, macro in interaction_rows:
        opls_tuple = tuple(atom_types.get(atom_id, "<missing>") for atom_id in atom_ids)
        class_tuple = tuple(bonded_classes.get(value, "<missing>") for value in opls_tuple)
        key = (category, class_tuple, macro)
        row = unique.setdefault(
            key,
            {
                "category": category,
                "opls_atom_type_tuple": "-".join(opls_tuple),
                "bonded_class_tuple": "-".join(class_tuple),
                "parameter_macro": macro,
                "atom_type_mapping_source": str(
                    forcefield_dir / "ffnonbonded.itp"
                ),
                "source": str(forcefield_dir / "ffbonded.itp"),
                "resolution": (
                    "explicit RTP improper macro"
                    if macro
                    else (
                        "Foyer atom type -> exact GROMACS atom-type row -> "
                        "GROMACS bonded class -> GROMACS bonded parameter; "
                        "verified by grompp"
                    )
                ),
                "active_interaction_count": 0,
                "status": "resolved" if grompp_passed else "unresolved",
            },
        )
        row["active_interaction_count"] += 1
    rows = sorted(
        unique.values(),
        key=lambda row: (
            str(row["category"]),
            str(row["bonded_class_tuple"]),
            str(row["parameter_macro"]),
        ),
    )
    missing_type_rows = [
        row
        for row in rows
        if "<missing>" in row["opls_atom_type_tuple"]
        or "<missing>" in row["bonded_class_tuple"]
    ]
    duplicate_warning = bool(
        re.search(
            r"second default|duplicate.*(?:type|parameter)|already defined",
            grompp_text,
            re.IGNORECASE,
        )
    )
    summary = {
        "created_at": utc_timestamp(),
        "unique_typed_interaction_count": len(rows),
        "active_interaction_count": sum(
            int(row["active_interaction_count"]) for row in rows
        ),
        "category_counts": {
            category: sum(row["category"] == category for row in rows)
            for category in ("bond", "angle", "proper_dihedral", "improper_dihedral")
        },
        "missing_type_tuple_count": len(missing_type_rows),
        "ambiguous_parameter_match_count": 1 if duplicate_warning else 0,
        "grompp_passed": grompp_passed,
        "accepted": (
            bool(rows)
            and not missing_type_rows
            and not duplicate_warning
            and grompp_passed
        ),
    }
    return rows, summary


def _run_topology_case(
    *,
    label: str,
    workdir: Path,
    input_pdb: Path,
    insertion_rows: list[dict[str, Any]],
    expected_bonds: int,
    gmx_executable: str,
    env: dict[str, str],
    schema: dict[str, Any],
    cross_improper_templates: list[dict[str, Any]],
) -> dict[str, Any]:
    pdb2gmx_command = [
        gmx_executable,
        "pdb2gmx",
        "-f",
        input_pdb.name,
        "-o",
        "conf.gro",
        "-p",
        "topol.top",
        "-i",
        "posre.itp",
        "-ff",
        "10Q5_XPOLY",
        "-water",
        "none",
        "-merge",
        "all",
    ]
    pdb2gmx_log = workdir / "pdb2gmx.log"
    pdb2gmx_returncode = _run_logged(
        pdb2gmx_command, workdir, pdb2gmx_log, env
    )
    pdb2gmx_text = pdb2gmx_log.read_text(encoding="utf-8", errors="replace")

    checked_rows: list[dict[str, Any]] = []
    bond_summary: dict[str, Any] = {
        "expected_count": expected_bonds,
        "checked_count": 0,
        "missing_count": expected_bonds,
        "passed": False,
    }
    if pdb2gmx_returncode == 0 and (workdir / "topol.top").is_file():
        checked_rows, bond_summary = _check_special_bonds(
            workdir / "topol.top",
            insertion_rows,
            expected_count=expected_bonds,
        )
        _write_rows(workdir / "special_bond_check.csv", checked_rows)
    if (workdir / "topol.top").is_file():
        raw_topology = workdir / "topol_pdb2gmx_raw.top"
        shutil.copy2(workdir / "topol.top", raw_topology)
    else:
        raw_topology = workdir / "topol_pdb2gmx_raw.top"
    augmentation = (
        _apply_cross_special_bond_impropers(
            workdir / "topol.top", insertion_rows, cross_improper_templates
        )
        if pdb2gmx_returncode == 0 and (workdir / "topol.top").is_file()
        else {
            "required_cross_special_bond_improper_count": len(cross_improper_templates),
            "augmentation_applied": False,
            "added_count": 0,
            "rows": [],
            "accepted": not cross_improper_templates,
            "reason": "pdb2gmx did not produce a topology.",
        }
    )

    mdp_path = workdir / "runtime_parameter_check.mdp"
    mdp_path.write_text(RUNTIME_CHECK_MDP, encoding="utf-8")
    grompp_command = [
        gmx_executable,
        "grompp",
        "-f",
        mdp_path.name,
        "-c",
        "conf.gro",
        "-p",
        "topol.top",
        "-o",
        "runtime_parameter_check.tpr",
        "-po",
        "runtime_parameter_check_processed.mdp",
    ]
    grompp_log = workdir / "runtime_parameter_check.grompp.log"
    if pdb2gmx_returncode == 0:
        grompp_returncode = _run_logged(grompp_command, workdir, grompp_log, env)
    else:
        grompp_returncode = 99
        grompp_log.write_text(
            "Skipped because pdb2gmx failed.\n", encoding="utf-8"
        )
    grompp_text = grompp_log.read_text(encoding="utf-8", errors="replace")
    runtime = {
        "command": grompp_command,
        "returncode": grompp_returncode,
        "log": str(grompp_log),
        "fatal_error_found": "Fatal error" in grompp_text,
        "missing_parameter_message_found": bool(
            re.search(
                r"No default .* types|No default .*type|Atomtype .* not found",
                grompp_text,
                re.IGNORECASE,
            )
        ),
        "passed": (
            grompp_returncode == 0
            and (workdir / "runtime_parameter_check.tpr").is_file()
        ),
    }
    top_text = (
        (workdir / "topol.top").read_text(encoding="utf-8", errors="replace")
        if (workdir / "topol.top").is_file()
        else ""
    )
    improper_count = len(
        re.findall(r"\bimproper_(?:Z_CA_X_Y|O_C_X_Y)\b", top_text)
    )
    chemistry = (
        _endpoint_valence_and_inventory(
            workdir / "topol.top",
            workdir / "conf.gro",
            insertion_rows,
            schema,
        )
        if pdb2gmx_returncode == 0
        and (workdir / "topol.top").is_file()
        and (workdir / "conf.gro").is_file()
        else {"passed": False}
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": f"copolymer_topology_{label}",
        "success": (
            pdb2gmx_returncode == 0
            and bond_summary["passed"]
            and runtime["passed"]
            and improper_count > 0
            and chemistry["passed"]
            and augmentation["accepted"]
        ),
        "input_pdb": str(input_pdb),
        "pdb2gmx": {
            "command": pdb2gmx_command,
            "returncode": pdb2gmx_returncode,
            "log": str(pdb2gmx_log),
            "fatal_error_found": "Fatal error" in pdb2gmx_text,
            "linking_message_count": len(
                re.findall(r"^Linking ", pdb2gmx_text, flags=re.MULTILINE)
            ),
        },
        "special_bonds": bond_summary,
        "runtime_parameter_check": runtime,
        "explicit_improper_macro_count": improper_count,
        "topology_augmentation": augmentation,
        "chemistry_and_inventory": chemistry,
        "raw_topology": str(raw_topology),
    }
    write_json(workdir / "topology_audit.json", audit)
    return audit


def _load_target_rows(package_dir: Path) -> list[dict[str, Any]]:
    path = package_dir / "crosslink_insertion_map.csv"
    with path.open(encoding="utf-8", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def run_copolymer_topology(
    package_dir: Path,
    *,
    gmx_executable: str = "gmx",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    schema = load_copolymer_schema(package_dir, write_audit=True)
    cross_improper_templates = _load_cross_special_bond_improper_templates(
        package_dir
    )
    forcefield_dir, _unused_env = _prepare_runtime(
        package_dir, package_dir / "minimal_topology_test"
    )
    minimal_dir = package_dir / "minimal_topology_test"
    minimal_pdb, minimal_rows = _write_minimal_pdb(package_dir, minimal_dir, schema)
    _forcefield_dir, minimal_env = _prepare_runtime(package_dir, minimal_dir)
    minimal = _run_topology_case(
        label="minimal",
        workdir=minimal_dir,
        input_pdb=minimal_pdb,
        insertion_rows=minimal_rows,
        expected_bonds=EXPECTED_MINIMAL_SPECIAL_BONDS,
        gmx_executable=gmx_executable,
        env=minimal_env,
        schema=schema,
        cross_improper_templates=cross_improper_templates,
    )

    packing = json.loads((package_dir / "packing_audit.json").read_text(encoding="utf-8"))
    target_dir = Path(packing["target_dir"])
    target_pdb = Path(packing["raw_pdb"])
    if not target_pdb.is_file():
        raise FileNotFoundError(target_pdb)
    target: dict[str, Any] = {
        "success": False,
        "skipped": True,
        "reason": "minimal topology test failed",
    }
    if minimal["success"]:
        _forcefield_dir, target_env = _prepare_runtime(package_dir, target_dir)
        target = _run_topology_case(
            label=str(packing["target_label"]),
            workdir=target_dir,
            input_pdb=target_pdb,
            insertion_rows=_load_target_rows(package_dir),
            expected_bonds=int(packing["special_bond_endpoint_count"]),
            gmx_executable=gmx_executable,
            env=target_env,
            schema=schema,
            cross_improper_templates=cross_improper_templates,
        )

    write_json(package_dir / "minimal_topology_test_audit.json", minimal)
    if target.get("special_bonds"):
        source_csv = target_dir / "special_bond_check.csv"
        if source_csv.is_file():
            shutil.copy2(source_csv, package_dir / "pdb2gmx_special_bond_check.csv")
        write_json(
            package_dir / "pdb2gmx_special_bond_check.json",
            {
                "created_at": utc_timestamp(),
                "success": target["special_bonds"]["passed"],
                "special_bonds": target["special_bonds"],
                "source_topology_audit": str(target_dir / "topology_audit.json"),
            },
        )
    target_runtime = target.get("runtime_parameter_check", {})
    write_json(package_dir / "grompp_parameter_gate.json", target_runtime)

    target_augmentation = target.get("topology_augmentation", {})
    augmentation = {
        "created_at": utc_timestamp(),
        "required_cross_special_bond_improper_count": target_augmentation.get(
            "required_cross_special_bond_improper_count",
            len(cross_improper_templates),
        ),
        "augmentation_applied": bool(
            target_augmentation.get("augmentation_applied", False)
        ),
        "added_count": target_augmentation.get("added_count", 0),
        "rows": target_augmentation.get("rows", []),
        "reason": target_augmentation.get(
            "reason",
            "No target topology augmentation result was available.",
        ),
        "raw_topology": target.get("raw_topology"),
        "production_topology": str(target_dir / "topol.top"),
        "raw_sha256": (
            _sha256(target_dir / "topol_pdb2gmx_raw.top")
            if (target_dir / "topol_pdb2gmx_raw.top").is_file()
            else None
        ),
        "production_sha256": (
            _sha256(target_dir / "topol.top")
            if (target_dir / "topol.top").is_file()
            else None
        ),
    }
    augmentation["hashes_identical"] = (
        augmentation["raw_sha256"] is not None
        and augmentation["raw_sha256"] == augmentation["production_sha256"]
    )
    augmentation["accepted"] = (
        bool(target_augmentation.get("accepted", not cross_improper_templates))
        and (
            not augmentation["augmentation_applied"]
            or augmentation["raw_sha256"] != augmentation["production_sha256"]
        )
    )
    write_json(package_dir / "topology_augmentation_audit.json", augmentation)

    provenance_summary: dict[str, Any] = {"accepted": False}
    if (target_dir / "topol.top").is_file():
        grompp_text = (
            (target_dir / "runtime_parameter_check.grompp.log").read_text(
                encoding="utf-8", errors="replace"
            )
            if (target_dir / "runtime_parameter_check.grompp.log").is_file()
            else ""
        )
        provenance_rows, provenance_summary = _active_interaction_provenance(
            target_dir / "topol.top",
            forcefield_dir,
            grompp_text=grompp_text,
            grompp_passed=bool(target_runtime.get("passed")),
        )
        if provenance_rows:
            _write_rows(
                package_dir / "active_bonded_parameter_provenance.csv",
                provenance_rows,
            )
        write_json(
            package_dir / "active_bonded_parameter_provenance.json",
            provenance_summary,
        )

    parameter_path = package_dir / "parameter_completeness_audit.json"
    parameter = json.loads(parameter_path.read_text(encoding="utf-8"))
    static_missing = len(parameter.get("missing", []))
    parameter["runtime_grompp"] = {
        "minimal": minimal["runtime_parameter_check"],
        "target": target.get("runtime_parameter_check", {}),
        "passed": bool(
            minimal["runtime_parameter_check"]["passed"]
            and target.get("runtime_parameter_check", {}).get("passed")
        ),
    }
    parameter["missing_count"] = (
        static_missing if parameter["runtime_grompp"]["passed"] else static_missing + 1
    )
    parameter["accepted"] = (
        static_missing == 0 and parameter["runtime_grompp"]["passed"]
    )
    parameter["updated_at"] = utc_timestamp()
    write_json(parameter_path, parameter)
    suitability = update_forcefield_suitability_runtime(
        package_dir,
        minimal_runtime=minimal["runtime_parameter_check"],
        target_runtime=target.get("runtime_parameter_check", {}),
        active_parameter_summary=provenance_summary,
    )
    parameter["suitability_status"] = suitability["status"]
    parameter["production_ready"] = suitability["production_ready"]
    write_json(parameter_path, parameter)

    audit = {
        "created_at": utc_timestamp(),
        "phase": "copolymer_minimal_and_target_topology",
        "success": bool(minimal["success"] and target.get("success")),
        "forcefield_dir": str(forcefield_dir),
        "minimal": minimal,
        "target": target,
        "parameter_completeness": {
            "audit": str(parameter_path),
            "missing_count": parameter["missing_count"],
            "accepted": parameter["accepted"],
        },
        "topology_augmentation": augmentation,
        "active_parameter_provenance": provenance_summary,
        "forcefield_suitability": suitability,
    }
    audit["success"] = bool(
        audit["success"]
        and augmentation["accepted"]
        and provenance_summary.get("accepted")
    )
    write_json(package_dir / "copolymer_topology_audit.json", audit)
    return audit
