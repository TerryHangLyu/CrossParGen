#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import Any


def _read(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _value(data: dict[str, Any], *keys: str, default: Any = None) -> Any:
    current: Any = data
    for key in keys:
        if not isinstance(current, dict) or key not in current:
            return default
        current = current[key]
    return current


def main() -> None:
    parser = argparse.ArgumentParser(description="Write an auditable dry-2D cleanup report")
    parser.add_argument("--system-dir", type=Path, required=True)
    parser.add_argument("--system", required=True)
    args = parser.parse_args()
    system_dir = args.system_dir.resolve()
    cleanup = system_dir / "cleanup"
    selector = _read(system_dir / "selector_seed_1009179/selector_audit.json")
    topology = _read(
        system_dir / "crosslink_package_production/generalized_topology_gate_audit.json"
    )
    prepare = _read(cleanup / "prepare_audit.json")
    lammps = _read(cleanup / "lammps_stage_audit.json")
    repair = _read(cleanup / "post_make_dry_repair_audit.json")
    final = _read(cleanup / "final_2D_cleanup_audit.json")
    connectivity = _read(cleanup / "final_network_connectivity_audit.json")
    final_gro = cleanup / "final_2D_em.gro"
    geometry = final["final_qc"]
    membrane = final["membrane_geometry_qc"]
    health = lammps.get("engine_health", {})
    engine_path = Path(lammps.get("engine_log", ""))
    engine_text = (
        engine_path.read_text(encoding="utf-8", errors="replace")
        if engine_path.is_file()
        else ""
    )
    if not health:
        dangerous = [
            int(value)
            for value in re.findall(r"Dangerous builds\s*=\s*(\d+)", engine_text)
        ]
        wall_times = re.findall(r"Total wall time:\s*(\S+)", engine_text)
        final_forces = re.findall(
            r"Force max component initial, final\s*=\s*\S+\s+(\S+)", engine_text
        )
        health = {
            "lost_atoms_count": len(re.findall(r"Lost atoms", engine_text, re.IGNORECASE)),
            "missing_bond_atoms_count": len(
                re.findall(r"Bond atoms.*missing", engine_text, re.IGNORECASE)
            ),
            "non_numeric_error_count": len(
                re.findall(r"Non-numeric", engine_text, re.IGNORECASE)
            ),
            "error_line_count": len(re.findall(r"^ERROR:", engine_text, re.MULTILINE)),
            "dangerous_builds_total": sum(dangerous),
            "total_wall_time": wall_times[-1] if wall_times else None,
            "final_force_max_kcal_mol_A": (
                float(final_forces[-1]) if final_forces else None
            ),
        }
        health["passed"] = bool(
            health["lost_atoms_count"] == 0
            and health["missing_bond_atoms_count"] == 0
            and health["non_numeric_error_count"] == 0
            and health["error_line_count"] == 0
            and health["dangerous_builds_total"] == 0
        )
    if not health.get("lammps_version"):
        version_match = re.search(r"^LAMMPS \((.+)\)$", engine_text, re.MULTILINE)
        health["lammps_version"] = version_match.group(1) if version_match else None
    repair_acceptance = repair.get("acceptance", {})
    repair_core_passed = bool(
        repair_acceptance.get("Fmax") is not None
        and float(repair_acceptance["Fmax"]) < 500.0
        and repair_acceptance.get("missing_params") == 0
        and repair_acceptance.get("bond_fail_count") == 0
        and repair_acceptance.get("angle_missing_params") == 0
        and repair_acceptance.get("angle_fail_count") == 0
        and repair_acceptance.get("piercing_count") == 0
    )
    hard_pass = bool(
        selector.get("accepted")
        and topology.get("success")
        and prepare.get("success")
        and lammps.get("success")
        and health.get("passed")
        and repair_core_passed
        and final.get("success")
        and connectivity.get("accepted")
    )
    text = f"""# System{args.system} dry 2D crosslinked membrane cleanup report

## Scope

This run starts from a newly built 10-chain, 150-CU-per-chain dry membrane,
selects exactly 120 balanced xy-only crosslinks, inserts 120 XLK residues and
240 chloride counterions, and applies the validated make_dry plus CrossParGen cleanup
sequence. Historical coordinates are not used as target starting structures.

## Selector and topology

| Gate | Result |
|---|---:|
| Selected crosslinks | {selector.get('selected_link_count')} |
| Unique endpoints | {selector.get('selected_endpoint_count')} |
| Endpoint CV | {selector.get('chain_endpoint_cv')} |
| Chain-pair coverage | {selector.get('chain_pair_coverage')} |
| Minimum partner degree | {selector.get('min_partner_degree')} |
| Maximum links per chain pair | {selector.get('chain_pair_max')} |
| Required special bonds | {topology.get('required_special_bonds')} |
| Polymer charge (Decimal e) | {topology.get('polymer_network_charge_decimal_e')} |
| Chloride counterions | {topology.get('counterion_count')} |
| Neutral charge (Decimal e) | {topology.get('neutralized_total_charge_decimal_e')} |
| Missing neutralized parameters | {topology.get('neutralized_missing_params')} |

## LAMMPS stage

The InterMol-derived production profile used soft amplitude 5.0, z walls,
initial CG, 200 ps at 1000 K with xy-coupled NPT, and final CG on 8 MPI ranks.

| Engine gate | Result |
|---|---:|
| LAMMPS version | {health.get('lammps_version')} |
| Restart interval (steps) | {_value(lammps, 'restart_policy', 'interval_steps')} |
| Lost-atom messages | {health.get('lost_atoms_count')} |
| Missing-bond-atom messages | {health.get('missing_bond_atoms_count')} |
| Nonnumeric errors | {health.get('non_numeric_error_count')} |
| LAMMPS error lines | {health.get('error_line_count')} |
| Dangerous neighbor builds | {health.get('dangerous_builds_total')} |
| Wall time | {health.get('total_wall_time')} |
| Final force max (kcal mol-1 A-1) | {health.get('final_force_max_kcal_mol_A')} |

## Final hard gates

| Gate | Result |
|---|---:|
| Missing bond parameters | {_value(geometry, 'bond', 'missing_param_count')} |
| Missing angle parameters | {_value(geometry, 'angle', 'missing_params')} |
| Bond failures | {_value(geometry, 'bond', 'fail_count')} |
| Angle failures | {_value(geometry, 'angle', 'fail_count')} |
| Ring piercings, all covalent bonds | {_value(geometry, 'detect', 'piercing_count')} |
| z-crossing bonds | {membrane.get('z_crossing_bond_count')} |
| Out-of-box atoms | {membrane.get('out_of_box_atom_count')} |
| Complete-ring planarity failures | {membrane.get('ring_planarity_fail_count')} / {membrane.get('ring_count')} |
| Maximum complete-ring out-of-plane distance (A) | {membrane.get('max_ring_out_of_plane_A')} |
| Non-chloride connected components | {connectivity.get('component_count')} |
| Largest non-chloride component fraction | {connectivity.get('largest_component_fraction')} |
| Isolated non-chloride atoms | {connectivity.get('isolated_atom_count')} |
| XLK residues with external-bond count other than 2 | {len(connectivity.get('crosslinkers_with_wrong_external_bond_count', []))} |
| GROMACS Fmax (kJ mol-1 nm-1) | {final.get('maximum_force_kj_mol_nm')} |

Overall hard-gate result: **{'PASS' if hard_pass else 'FAIL'}**.

Local finite-stiffness improper deviations are retained as audited warnings;
missing improper assignments and complete-ring nonplanarity remain hard
failures.

## Outputs

- Production structure: `final_2D_em.gro`
- Visualization-only xy-unwrapped structure:
  `final_2D_em_xy_unwrapped_visualization.gro`
- Matching topology: `topol.top`
- Consolidated geometry audit: `final_2D_cleanup_audit.json`
- Connectivity audit: `final_network_connectivity_audit.json`
- Final structure SHA256: `{_sha256(final_gro)}`
"""
    (cleanup / "CLEANUP_REPORT.md").write_text(text, encoding="utf-8")
    print(json.dumps({"success": hard_pass, "report": str(cleanup / "CLEANUP_REPORT.md")}, indent=2))
    if not hard_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
