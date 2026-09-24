from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .topology import parse_gromacs_topology


EXPECTED_SPECIAL_BONDS = 480


RUNTIME_CHECK_MDP = """; Runtime parameter-completeness gate for the generated topology.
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


def _run_logged(command: list[str], cwd: Path, log_path: Path, env: dict[str, str] | None = None) -> int:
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


def _prepare_runtime_files(package_dir: Path, workdir: Path) -> tuple[Path, Path]:
    generated_root = package_dir / "generated_forcefield"
    source_ff = generated_root / "10Q5_XPOLY.ff"
    if not source_ff.is_dir():
        raise FileNotFoundError(source_ff)
    shutil.copy2(generated_root / "specbond.dat", workdir / "specbond.dat")
    shutil.copy2(generated_root / "residuetypes.dat", workdir / "residuetypes.dat")

    local_ff = workdir / "10Q5.ff"
    if local_ff.is_symlink():
        local_ff.unlink()
    elif local_ff.exists():
        raise ValueError(f"Refusing to replace non-symlink runtime force field: {local_ff}")
    local_ff.symlink_to(source_ff, target_is_directory=True)
    return generated_root, source_ff


def _special_bond_rows(topology_path: Path, insertion_path: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    atoms, bonds = parse_gromacs_topology(topology_path)
    rows: list[dict[str, Any]] = []
    expected_pairs: set[tuple[int, int]] = set()
    with insertion_path.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle):
            polymer_serial = int(source["polymer_pdb_serial"])
            pxa_serial = int(source["pxa_pdb_serial"])
            pair = (min(polymer_serial, pxa_serial), max(polymer_serial, pxa_serial))
            expected_pairs.add(pair)
            polymer_top = atoms.get(polymer_serial, {})
            pxa_top = atoms.get(pxa_serial, {})
            atom_names_match = (
                polymer_top.get("atomname") == source["polymer_atom"]
                and polymer_top.get("resname") == source["polymer_residue"]
                and pxa_top.get("atomname") == source["pxa_atom"]
                and pxa_top.get("resname") == "PXA"
            )
            written = pair in bonds
            rows.append(
                {
                    **source,
                    "top_polymer_residue": polymer_top.get("resname", ""),
                    "top_polymer_atom": polymer_top.get("atomname", ""),
                    "top_pxa_residue": pxa_top.get("resname", ""),
                    "top_pxa_atom": pxa_top.get("atomname", ""),
                    "atom_names_match": str(atom_names_match).lower(),
                    "bond_written": str(written).lower(),
                    "passed": str(written and atom_names_match).lower(),
                }
            )

    boundary_pairs = {
        pair
        for pair in bonds
        if (
            atoms.get(pair[0], {}).get("resname") in {"PEU", "PED"}
            and atoms.get(pair[1], {}).get("resname") == "PXA"
        )
        or (
            atoms.get(pair[1], {}).get("resname") in {"PEU", "PED"}
            and atoms.get(pair[0], {}).get("resname") == "PXA"
        )
    }
    missing_pairs = sorted(expected_pairs - bonds)
    unexpected_boundary_pairs = sorted(boundary_pairs - expected_pairs)
    failed_rows = [row for row in rows if row["passed"] != "true"]
    summary = {
        "expected_count": EXPECTED_SPECIAL_BONDS,
        "checked_count": len(rows),
        "unique_expected_pair_count": len(expected_pairs),
        "topology_boundary_bond_count": len(boundary_pairs),
        "missing_count": len(missing_pairs),
        "unexpected_boundary_bond_count": len(unexpected_boundary_pairs),
        "atom_identity_failure_count": sum(row["atom_names_match"] != "true" for row in rows),
        "failed_row_count": len(failed_rows),
        "missing_pairs": missing_pairs,
        "unexpected_boundary_pairs": unexpected_boundary_pairs,
        "passed": (
            len(rows) == EXPECTED_SPECIAL_BONDS
            and len(expected_pairs) == EXPECTED_SPECIAL_BONDS
            and len(boundary_pairs) == EXPECTED_SPECIAL_BONDS
            and not failed_rows
            and not unexpected_boundary_pairs
        ),
    }
    return rows, summary


def _write_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _update_parameter_audit(package_dir: Path, runtime: dict[str, Any]) -> dict[str, Any]:
    path = package_dir / "parameter_completeness_audit.json"
    audit = json.loads(path.read_text(encoding="utf-8"))
    static_missing = int(audit.get("missing_count", 0))
    audit["runtime_grompp"] = runtime
    audit["missing_count"] = static_missing if runtime["passed"] else static_missing + 1
    audit["accepted"] = static_missing == 0 and runtime["passed"]
    audit["updated_at"] = utc_timestamp()
    write_json(path, audit)
    return audit


def run_pe_aromatic_topology(package_dir: Path, gmx_executable: str = "gmx") -> dict[str, Any]:
    package_dir = package_dir.resolve()
    workdir = package_dir / "target_10x150_x120"
    raw_pdb = workdir / "raw_pe_aromatic_x120.pdb"
    insertion_path = package_dir / "crosslink_insertion_map.csv"
    if not raw_pdb.is_file() or not insertion_path.is_file():
        raise FileNotFoundError("The target structure and insertion map must be generated first")

    generated_root, forcefield_dir = _prepare_runtime_files(package_dir, workdir)
    env = dict(os.environ)
    env["GMXLIB"] = str(generated_root)
    pdb2gmx_command = [
        gmx_executable,
        "pdb2gmx",
        "-f",
        raw_pdb.name,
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
    pdb2gmx_returncode = _run_logged(pdb2gmx_command, workdir, pdb2gmx_log, env)
    log_text = pdb2gmx_log.read_text(encoding="utf-8", errors="replace")

    rows: list[dict[str, Any]] = []
    special_summary: dict[str, Any] = {
        "expected_count": EXPECTED_SPECIAL_BONDS,
        "checked_count": 0,
        "missing_count": EXPECTED_SPECIAL_BONDS,
        "passed": False,
    }
    if pdb2gmx_returncode == 0 and (workdir / "topol.top").is_file():
        rows, special_summary = _special_bond_rows(workdir / "topol.top", insertion_path)
        _write_rows(package_dir / "pdb2gmx_special_bond_check.csv", rows)

    runtime_mdp = workdir / "runtime_parameter_check.mdp"
    runtime_mdp.write_text(RUNTIME_CHECK_MDP, encoding="utf-8")
    grompp_command = [
        gmx_executable,
        "grompp",
        "-f",
        runtime_mdp.name,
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
        grompp_log.write_text("Skipped because pdb2gmx failed.\n", encoding="utf-8")
    grompp_text = grompp_log.read_text(encoding="utf-8", errors="replace")
    runtime = {
        "command": grompp_command,
        "returncode": grompp_returncode,
        "log": str(grompp_log),
        "fatal_error_found": "Fatal error" in grompp_text,
        "missing_parameter_message_found": bool(
            re.search(r"No default .* types|No default .*type|Atomtype .* not found", grompp_text, re.IGNORECASE)
        ),
        "tpr": str(workdir / "runtime_parameter_check.tpr"),
        "passed": grompp_returncode == 0 and (workdir / "runtime_parameter_check.tpr").is_file(),
    }
    parameter_audit = _update_parameter_audit(package_dir, runtime)

    audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_pdb2gmx_and_runtime_topology",
        "success": pdb2gmx_returncode == 0 and special_summary["passed"] and runtime["passed"],
        "raw_pdb": str(raw_pdb),
        "forcefield_dir": str(forcefield_dir),
        "pdb2gmx": {
            "command": pdb2gmx_command,
            "returncode": pdb2gmx_returncode,
            "log": str(pdb2gmx_log),
            "fatal_error_found": "Fatal error" in log_text,
            "linking_message_count": len(re.findall(r"^Linking ", log_text, flags=re.MULTILINE)),
            "output_gro": str(workdir / "conf.gro"),
            "output_topology": str(workdir / "topol.top"),
        },
        "special_bonds": special_summary,
        "special_bond_csv": str(package_dir / "pdb2gmx_special_bond_check.csv"),
        "runtime_parameter_check": runtime,
        "parameter_completeness": {
            "audit": str(package_dir / "parameter_completeness_audit.json"),
            "missing_count": parameter_audit["missing_count"],
            "accepted": parameter_audit["accepted"],
        },
    }
    write_json(package_dir / "pdb2gmx_special_bond_check.json", audit)
    return audit
