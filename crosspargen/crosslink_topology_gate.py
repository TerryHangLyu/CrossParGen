from __future__ import annotations

import shutil
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .dry2d_integrated import (
    _count_missing_parameter_messages,
    _run_logged,
    _system_seed_offset,
    _topology_total_charge,
    _write_probe_mdp,
    add_chloride_counterions,
    run_cu_state_topology_gate,
)
from .opls_counterions import (
    counterion_count_for_charge,
    resolve_counterion_species,
)


# Clearance is an insertion preference, not a topology gate.  The final value
# only prevents numerically identical coordinates; soft cleanup handles close
# contacts in the raw post-reaction structure.
COUNTERION_CLEARANCE_ATTEMPTS_NM = (0.35, 0.30, 0.10, 0.001)


def _topology_atom_charge_decimal(topology: Path) -> Decimal:
    total = Decimal("0")
    section = ""
    for raw_line in topology.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if section != "atoms":
            continue
        fields = line.split()
        if len(fields) < 7:
            continue
        try:
            total += Decimal(fields[6])
        except InvalidOperation as exc:
            raise ValueError(f"Invalid topology charge token {fields[6]!r}") from exc
    return total


def _pdb_atoms(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        rows.append(
            {
                "atom_name": line[12:16].strip(),
                "residue_name": line[17:20].strip(),
                "x_nm": float(line[30:38]) / 10.0,
                "y_nm": float(line[38:46]) / 10.0,
                "z_nm": float(line[46:54]) / 10.0,
            }
        )
    return rows


def _restore_physical_coordinates(
    *,
    physical_pdb: Path,
    topology_order_gro: Path,
    output_gro: Path,
) -> dict[str, Any]:
    pdb_atoms = _pdb_atoms(physical_pdb)
    lines = topology_order_gro.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    if atom_count != len(pdb_atoms):
        raise ValueError(
            f"Physical/topology atom-count mismatch: PDB={len(pdb_atoms)}, GRO={atom_count}"
        )
    output_lines = [lines[0], lines[1]]
    mismatches: list[dict[str, Any]] = []
    for index, (gro_line, pdb_atom) in enumerate(
        zip(lines[2 : 2 + atom_count], pdb_atoms), start=1
    ):
        gro_residue = gro_line[5:10].strip()
        gro_atom = gro_line[10:15].strip()
        if gro_residue != pdb_atom["residue_name"] or gro_atom != pdb_atom["atom_name"]:
            mismatches.append(
                {
                    "atom_index": index,
                    "pdb_residue": pdb_atom["residue_name"],
                    "pdb_atom": pdb_atom["atom_name"],
                    "gro_residue": gro_residue,
                    "gro_atom": gro_atom,
                }
            )
        output_lines.append(
            f"{gro_line[:20]}{pdb_atom['x_nm']:8.3f}{pdb_atom['y_nm']:8.3f}"
            f"{pdb_atom['z_nm']:8.3f}{gro_line[44:]}"
        )
    output_lines.append(lines[2 + atom_count])
    if mismatches:
        raise ValueError(f"Physical/topology atom-order mismatch: {mismatches[:10]}")
    output_gro.write_text("\n".join(output_lines) + "\n", encoding="utf-8")
    return {
        "created_at": utc_timestamp(),
        "phase": "restore_physical_coordinates_after_pdb2gmx_recognition",
        "success": True,
        "physical_pdb": str(physical_pdb),
        "recognition_topology_order_gro": str(topology_order_gro),
        "physical_topology_order_gro": str(output_gro),
        "atom_count": atom_count,
        "atom_identity_mismatch_count": 0,
    }


def run_topology_gate(
    *,
    package_dir: Path,
    reaction_audit_path: Path,
    gmx_executable: str = "gmx",
    system: str = "181",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    reaction_audit_path = reaction_audit_path.resolve()
    package_dir.mkdir(parents=True, exist_ok=True)
    generated_forcefield = package_dir / "generated_forcefield"
    improper_source = generated_forcefield / "cross_special_bond_improper_templates.json"
    improper_expected = (
        generated_forcefield / "cu_state_cross_special_bond_improper_templates.json"
    )
    if not improper_source.is_file():
        raise FileNotFoundError(improper_source)
    shutil.copy2(improper_source, improper_expected)

    reaction = read_json(reaction_audit_path)
    if not reaction.get("success"):
        raise ValueError("Topology gate requires a successful reaction application")
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    charge_constraints = normalized.get("charge_constraints", {})
    product_charge = int(
        charge_constraints.get("crosslinked_product_target_charge") or 0
    )
    counterion_species = resolve_counterion_species(
        product_charge,
        str(charge_constraints.get("counterion_species") or "AUTO"),
    )
    counterion_count = counterion_count_for_charge(
        product_charge,
        int(reaction["crosslink_count"]),
        counterion_species,
    )
    source_pdb = Path(reaction["raw_pdb"]).resolve()
    source_insertion = Path(reaction["crosslink_insertion_map"]).resolve()
    raw_dir = package_dir / "reaction_application"
    raw_dir.mkdir(parents=True, exist_ok=True)
    raw_pdb = raw_dir / source_pdb.name
    insertion_csv = raw_dir / source_insertion.name
    shutil.copy2(source_pdb, raw_pdb)
    shutil.copy2(source_insertion, insertion_csv)
    local_reaction_audit = {
        **reaction,
        "raw_pdb": str(raw_pdb),
        "crosslink_insertion_map": str(insertion_csv),
        "crosslinks": int(reaction["crosslink_count"]),
    }
    write_json(raw_dir / "reaction_application_audit.json", local_reaction_audit)

    existing_charged_audit = package_dir / "copolymer_topology_audit.json"
    if existing_charged_audit.is_file():
        candidate_charged_gate = read_json(existing_charged_audit)
    else:
        candidate_charged_gate = {}
    if (
        candidate_charged_gate.get("success")
        and Path(candidate_charged_gate.get("topology", "")).is_file()
        and Path(candidate_charged_gate.get("coordinates", "")).is_file()
    ):
        charged_gate = candidate_charged_gate
        charged_gate["reused_existing_successful_audit"] = str(existing_charged_audit)
    else:
        charged_gate = run_cu_state_topology_gate(
            package_dir,
            local_reaction_audit,
            system=system,
            gmx_executable=gmx_executable,
        )
    coordinate_projection: dict[str, Any] = {
        "success": False,
        "reason": "charged_topology_gate_failed",
    }
    counterions: dict[str, Any] = {"passed": False, "reason": "charged_topology_gate_failed"}
    counterion_attempts: list[dict[str, Any]] = []
    neutral_grompp_rc = -1
    neutral_missing_params = -1
    neutral_charge = None
    polymer_network_charge_decimal: Decimal | None = None
    expected_polymer_charge_decimal = Decimal(
        product_charge * int(reaction["crosslink_count"])
    )
    neutral_charge_decimal: Decimal | None = None
    if charged_gate.get("success"):
        recognition_gro = Path(charged_gate["coordinates"]).resolve()
        physical_gro = recognition_gro.parent / "physical_topology_order.gro"
        coordinate_projection = _restore_physical_coordinates(
            physical_pdb=raw_pdb,
            topology_order_gro=recognition_gro,
            output_gro=physical_gro,
        )
        write_json(raw_dir / "physical_coordinate_projection_audit.json", coordinate_projection)
        existing_counterion_audit = package_dir / f"system{system}_counterion_insertion_audit.json"
        existing_counterions = (
            read_json(existing_counterion_audit)
            if existing_counterion_audit.is_file()
            else {}
        )
        if (
            existing_counterions.get("passed")
            and Path(existing_counterions.get("output_gro", "")).is_file()
            and Path(existing_counterions.get("output_topology", "")).is_file()
        ):
            effective_seed = int(existing_counterions.get("placement_seed", 5821))
            base_seed = (effective_seed - _system_seed_offset(system)) % (2**32)
            counterions = add_chloride_counterions(
                package_dir,
                charged_gate,
                system=system,
                count=counterion_count,
                source_gro_override=Path(existing_counterions["output_gro"]),
                output_prefix=f"system{system}_v5_selected",
                seed=base_seed,
                min_distance_nm=float(
                    existing_counterions.get("minimum_requested_distance_nm", 0.35)
                ),
                pbc_dimensions="xy",
                counterion_species=counterion_species,
            )
            counterion_attempts.append(
                {
                    "attempt": "validated_reuse",
                    "minimum_distance_nm": counterions.get("minimum_requested_distance_nm"),
                    "success": True,
                    "audit": str(existing_counterion_audit),
                    "reuse_provenance_validation": counterions.get(
                        "reuse_provenance_validation"
                    ),
                }
            )
        else:
            for attempt_index, minimum_distance_nm in enumerate(
                COUNTERION_CLEARANCE_ATTEMPTS_NM
            ):
                try:
                    counterions = add_chloride_counterions(
                        package_dir,
                        charged_gate,
                        system=system,
                        count=counterion_count,
                        source_gro_override=physical_gro,
                        output_prefix=f"system{system}_v5_selected",
                        seed=5821 + 1000 * attempt_index,
                        min_distance_nm=minimum_distance_nm,
                        pbc_dimensions="xy",
                        counterion_species=counterion_species,
                    )
                    counterion_attempts.append(
                        {
                            "attempt": attempt_index + 1,
                            "minimum_distance_nm": minimum_distance_nm,
                            "success": True,
                            "placement_trials": counterions.get("placement_trials"),
                        }
                    )
                    break
                except RuntimeError as exc:
                    counterion_attempts.append(
                        {
                            "attempt": attempt_index + 1,
                            "minimum_distance_nm": minimum_distance_nm,
                            "success": False,
                            "reason": str(exc),
                        }
                    )
        if not counterions.get("passed"):
            raise RuntimeError(
                f"All {counterion_species} insertion attempts failed: "
                f"{counterion_attempts}"
            )
        neutral_gro = Path(counterions["output_gro"]).resolve()
        neutral_top = Path(counterions["output_topology"]).resolve()
        probe_mdp = raw_dir / "neutralized_em_probe.mdp"
        probe_tpr = raw_dir / "neutralized_em_probe.tpr"
        probe_log = raw_dir / "neutralized_grompp.log"
        _write_probe_mdp(probe_mdp)
        neutral_grompp_rc = _run_logged(
            [
                gmx_executable,
                "grompp",
                "-f",
                probe_mdp.name,
                "-c",
                neutral_gro.name,
                "-p",
                neutral_top.name,
                "-o",
                probe_tpr.name,
                "-maxwarn",
                "1",
            ],
            raw_dir,
            probe_log,
        )
        neutral_text = probe_log.read_text(encoding="utf-8", errors="replace")
        neutral_missing_params = _count_missing_parameter_messages(neutral_text)
        polymer_network_charge_decimal = _topology_atom_charge_decimal(neutral_top)
        polymer_network_charge = float(polymer_network_charge_decimal)
        neutral_charge = (
            float(polymer_network_charge)
            + int(counterions["counterion_count"])
            * float(counterions["counterion_charge_e"])
        )
        neutral_charge_decimal = (
            polymer_network_charge_decimal
            + Decimal(int(counterions["counterion_count"]))
            * Decimal(str(counterions["counterion_charge_e"]))
        )

    success = (
        bool(charged_gate.get("success"))
        and bool(coordinate_projection.get("success"))
        and bool(counterions.get("passed"))
        and neutral_grompp_rc == 0
        and neutral_missing_params == 0
        and polymer_network_charge_decimal == expected_polymer_charge_decimal
        and neutral_charge_decimal == Decimal("0")
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "generalized_crosslink_topology_gate",
        "success": success,
        "system": system,
        "reaction_application": str(reaction_audit_path),
        "charged_topology_gate": charged_gate,
        "physical_coordinate_projection": coordinate_projection,
        "counterion_insertion": counterions,
        "counterion_insertion_attempts": counterion_attempts,
        "counterion_clearance_policy": {
            "role": "placement_preference_not_hard_geometry_gate",
            "attempts_nm": list(COUNTERION_CLEARANCE_ATTEMPTS_NM),
            "final_guard_nm": COUNTERION_CLEARANCE_ATTEMPTS_NM[-1],
            "soft_cleanup_required_after_insertion": True,
        },
        "neutralized_grompp_returncode": neutral_grompp_rc,
        "neutralized_missing_params": neutral_missing_params,
        "neutralized_total_charge_e": neutral_charge,
        "polymer_network_charge_decimal_e": (
            str(polymer_network_charge_decimal)
            if polymer_network_charge_decimal is not None
            else None
        ),
        "expected_polymer_network_charge_decimal_e": str(
            expected_polymer_charge_decimal
        ),
        "neutralized_total_charge_decimal_e": (
            str(neutral_charge_decimal) if neutral_charge_decimal is not None else None
        ),
        "exact_decimal_charge_gate": (
            polymer_network_charge_decimal == expected_polymer_charge_decimal
            and neutral_charge_decimal == Decimal("0")
        ),
        "neutralized_charge_accounting": (
            "Expanded-system charge = polymer-network [atoms] charge + "
            "counterion molecule count * counterion charge."
        ),
        "required_special_bonds": 2 * int(reaction["crosslink_count"]),
        "counterion_species": counterion_species,
        "counterion_count": counterion_count,
    }
    write_json(package_dir / "generalized_topology_gate_audit.json", audit)
    if not success:
        raise ValueError("Generalized topology gate failed; inspect generalized_topology_gate_audit.json")
    return audit
