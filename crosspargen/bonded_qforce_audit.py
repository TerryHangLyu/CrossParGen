from __future__ import annotations

import argparse
import configparser
import csv
import hashlib
import importlib.metadata
import json
import re
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


def _read_projected_types(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    return [str(row["active_type"]).strip() for row in rows]


def _read_external_types(path: Path) -> list[str]:
    return [
        line.split(";", 1)[0].split("#", 1)[0].strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.split(";", 1)[0].split("#", 1)[0].strip()
    ]


def _read_gromacs_atom_types(path: Path) -> set[str]:
    section = ""
    types: set[str] = set()
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if section == "atomtypes":
            types.add(line.split()[0])
    return types


def audit_qforce_probe(
    settings: Path,
    projected_types_csv: Path,
    external_types: Path,
    ffnonbonded: Path,
    hessian_input: Path,
    reused_hessian_source: Path | None = None,
    reused_coordinate_source: Path | None = None,
    charge_bondorder_input: Path | None = None,
    expected_charge: int = 1,
    local_hessian_filename: str = "literal_endpoint_opt.hess",
    local_coordinate_filename: str = "literal_endpoint_opt.xyz",
    require_external_charges: bool = False,
    charge_bridge_audit: Path | None = None,
) -> dict[str, Any]:
    config = configparser.ConfigParser()
    config.read(settings, encoding="utf-8")
    projected = _read_projected_types(projected_types_csv)
    external = _read_external_types(external_types)
    available = _read_gromacs_atom_types(ffnonbonded)
    missing = sorted(set(external) - available)
    input_text = hessian_input.read_text(encoding="utf-8", errors="ignore")
    xyz_match = re.search(
        r"\*\s*xyz(?:file)?\s+(-?\d+)\s+(\d+)", input_text, re.I
    )
    nprocs_match = re.search(r"%pal\s+nprocs\s+(\d+)\s+end", input_text, re.I)
    try:
        qforce_version = importlib.metadata.version("qforce")
    except importlib.metadata.PackageNotFoundError:
        qforce_version = None
    try:
        setuptools_version = importlib.metadata.version("setuptools")
    except importlib.metadata.PackageNotFoundError:
        setuptools_version = None
    ff = config["ff"]
    qm = config["qm"]
    terms = config["terms"]
    checks = {
        "qforce_0_6_14": qforce_version == "0.6.14",
        "setuptools_pkg_resources_compatible": bool(setuptools_version)
        and int(str(setuptools_version).split(".", 1)[0]) < 81,
        "external_lj_mode": ff.get("lennard_jones") == "ext",
        "opls_combination_rule": ff.getint("ext_comb_rule") == 3,
        "opls_lj_14_scaling": abs(ff.getfloat("ext_lj_fudge") - 0.5) < 1e-12,
        "opls_charge_14_scaling": abs(ff.getfloat("ext_q_fudge") - 0.5) < 1e-12,
        "projected_type_order_exact": projected == external,
        "external_type_count_matches": len(projected) == len(external),
        "all_external_types_in_gromacs": not missing,
        "input_net_charge_matches_expected": bool(xyz_match)
        and int(xyz_match.group(1)) == expected_charge,
        "singlet_multiplicity": bool(xyz_match) and int(xyz_match.group(2)) == 1,
        "orca_nprocs_eight": bool(nprocs_match) and int(nprocs_match.group(1)) == 8,
        "settings_charge_matches_expected": qm.getint("charge") == expected_charge,
        "settings_multiplicity_one": qm.getint("multiplicity") == 1,
        "opls_urey_bradley_disabled": not terms.getboolean("urey"),
    }
    bridge: dict[str, Any] = {}
    if reused_hessian_source is not None:
        reused_hessian = hessian_input.parent / local_hessian_filename
        checks["reused_hessian_sha256_exact"] = (
            reused_hessian.is_file()
            and hashlib.sha256(reused_hessian.read_bytes()).hexdigest()
            == hashlib.sha256(reused_hessian_source.read_bytes()).hexdigest()
        )
        bridge["reused_hessian"] = str(reused_hessian)
        bridge["reused_hessian_source"] = str(reused_hessian_source)
    if reused_coordinate_source is not None:
        reused_coordinate = hessian_input.parent / local_coordinate_filename
        checks["reused_coordinate_sha256_exact"] = (
            reused_coordinate.is_file()
            and hashlib.sha256(reused_coordinate.read_bytes()).hexdigest()
            == hashlib.sha256(reused_coordinate_source.read_bytes()).hexdigest()
        )
        bridge["reused_coordinate"] = str(reused_coordinate)
        bridge["reused_coordinate_source"] = str(reused_coordinate_source)
    if charge_bondorder_input is not None:
        charge_text = charge_bondorder_input.read_text(
            encoding="utf-8", errors="ignore"
        )
        charge_xyz = re.search(r"\*\s*xyzfile\s+(-?\d+)\s+(\d+)", charge_text, re.I)
        charge_nprocs = re.search(
            r"%pal\s+nprocs\s+(\d+)\s+end", charge_text, re.I
        )
        checks.update(
            {
                "charge_input_plus_one_singlet": bool(charge_xyz)
                and tuple(map(int, charge_xyz.groups())) == (1, 1),
                "charge_input_eight_processes": bool(charge_nprocs)
                and int(charge_nprocs.group(1)) == 8,
                "charge_input_has_chelpg": "CHELPG" in charge_text.upper(),
                "charge_input_has_full_mayer": bool(
                    re.search(
                        r"MAYER_BONDORDERTHRESH\s+0(?:\.0*)?\b",
                        charge_text,
                        re.I,
                    )
                ),
            }
        )
        bridge["charge_bondorder_input"] = str(charge_bondorder_input)
    if require_external_charges:
        ext_q = hessian_input.parent / "ext_q"
        ext_q_values = [
            float(line)
            for line in ext_q.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.lstrip().startswith(("#", ";"))
        ] if ext_q.is_file() else []
        checks.update(
            {
                "settings_external_charges_enabled": ff.getboolean("ext_charges"),
                "external_charge_count_matches": len(ext_q_values) == len(projected),
                "external_charge_sum_matches_expected": abs(
                    sum(ext_q_values) - expected_charge
                ) <= 2e-6,
            }
        )
        bridge["external_charges"] = str(ext_q)
    if charge_bridge_audit is not None:
        charge_bridge = json.loads(charge_bridge_audit.read_text(encoding="utf-8"))
        checks.update(
            {
                "charge_bridge_accepted": bool(charge_bridge.get("accepted")),
                "charge_bridge_atom_count_matches": int(
                    charge_bridge.get("atom_count", -1)
                ) == len(projected),
                "charge_bridge_target_matches": abs(
                    float(charge_bridge.get("expected_charge", float("inf")))
                    - expected_charge
                ) < 1e-12,
            }
        )
        bridge["charge_bridge_audit"] = str(charge_bridge_audit)
    return {
        "created_at": utc_timestamp(),
        "phase": "qforce_bonded_candidate_environment_and_input_audit",
        "qforce_version": qforce_version,
        "setuptools_version": setuptools_version,
        "expected_charge": expected_charge,
        "settings": str(settings),
        "projected_types_csv": str(projected_types_csv),
        "external_types": str(external_types),
        "ffnonbonded": str(ffnonbonded),
        "hessian_input": str(hessian_input),
        "existing_opt_freq_bridge": bridge,
        "atom_count": len(projected),
        "missing_external_atom_types": missing,
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": (
            "This accepts only the Q-Force environment and input mapping. "
            "It does not accept any generated bonded parameter."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit a Q-Force candidate setup against CrossParGen/GROMACS typing."
    )
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--projected-types-csv", type=Path, required=True)
    parser.add_argument("--external-types", type=Path, required=True)
    parser.add_argument("--ffnonbonded", type=Path, required=True)
    parser.add_argument("--hessian-input", type=Path, required=True)
    parser.add_argument("--reused-hessian-source", type=Path)
    parser.add_argument("--reused-coordinate-source", type=Path)
    parser.add_argument("--charge-bondorder-input", type=Path)
    parser.add_argument("--expected-charge", type=int, default=1)
    parser.add_argument(
        "--local-hessian-filename", default="literal_endpoint_opt.hess"
    )
    parser.add_argument(
        "--local-coordinate-filename", default="literal_endpoint_opt.xyz"
    )
    parser.add_argument("--require-external-charges", action="store_true")
    parser.add_argument("--charge-bridge-audit", type=Path)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = audit_qforce_probe(
        args.settings,
        args.projected_types_csv,
        args.external_types,
        args.ffnonbonded,
        args.hessian_input,
        args.reused_hessian_source,
        args.reused_coordinate_source,
        args.charge_bondorder_input,
        args.expected_charge,
        args.local_hessian_filename,
        args.local_coordinate_filename,
        args.require_external_charges,
        args.charge_bridge_audit,
    )
    write_json(args.out_json, audit)
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
