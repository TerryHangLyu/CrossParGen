from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem

from .audit import utc_timestamp, write_json
from .effective_periodic_torsion_fit import (
    _add_coefficients,
    _coefficient_audit,
    _fit_linear_periodic_correction,
    _periodic_terms,
    _profile_checks,
    _select_best_iteration,
    _three_fold_cross_validation,
)
from .gromacs_qm_torsion_fit import (
    HARTREE_TO_KJ_MOL,
    _profile_metrics,
    _read_energies,
    _read_typed_atoms,
    _read_xyz_frames,
    _write_gro_frames,
    constrained_relax_scans,
    rerun_profiles,
    write_endpoint_topology,
)


def _read_model_charges(
    charge_json: Path,
    model_key: str,
    provenance_csv: Path,
) -> tuple[list[float], dict[str, Any]]:
    data = json.loads(charge_json.read_text(encoding="utf-8"))
    charges_by_id = data[model_key]
    with provenance_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    charges = [float(charges_by_id[row["atom_id"]]) for row in rows]
    return charges, {
        "charge_json": str(charge_json.resolve()),
        "model_key": model_key,
        "provenance_csv": str(provenance_csv.resolve()),
        "atom_count": len(charges),
        "net_charge": float(sum(charges)),
        "all_atom_ids_resolved": len(charges) == len(rows),
    }


def _read_ordered_mol2(path: Path) -> tuple[Chem.Mol, str]:
    molecule = Chem.MolFromMol2File(str(path), sanitize=True, removeHs=False)
    if molecule is not None:
        return molecule, "full_rdkit_sanitize"
    molecule = Chem.MolFromMol2File(str(path), sanitize=False, removeHs=False)
    if molecule is None:
        raise ValueError(f"RDKit could not read model MOL2: {path}")
    molecule.UpdatePropertyCache(strict=False)
    operations = (
        Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
    )
    failure = Chem.SanitizeMol(molecule, sanitizeOps=operations, catchErrors=True)
    if failure != Chem.SanitizeFlags.SANITIZE_NONE:
        raise ValueError(f"RDKit non-kekulizing sanitize failed for model MOL2: {path}")
    return molecule, "audited_mol2_graph_without_kekulization"


def run_single_periodic_fit(
    *,
    model_mol2: Path,
    model_xyz: Path,
    charge_json: Path,
    charge_model_key: str,
    provenance_csv: Path,
    typed_atoms: Path,
    forcefield_itp: Path,
    ffbonded: Path,
    scan_allxyz: Path,
    scan_energy_dat: Path,
    scan_quartet: tuple[int, int, int, int],
    target_class: tuple[str, str, str, str],
    work_dir: Path,
    gmx: str,
    harmonics: int,
    ridge: float,
    fit_iterations: int,
    correction_damping: float,
    relax_workers: int,
    restraint_force_constant: float,
    relax_emtol: float,
    relax_nsteps: int,
    max_restraint_deviation_degrees: float,
    out_json: Path,
) -> dict[str, Any]:
    input_paths = [
        model_mol2,
        model_xyz,
        charge_json,
        provenance_csv,
        typed_atoms,
        forcefield_itp,
        ffbonded,
        scan_allxyz,
        scan_energy_dat,
    ]
    (
        model_mol2,
        model_xyz,
        charge_json,
        provenance_csv,
        typed_atoms,
        forcefield_itp,
        ffbonded,
        scan_allxyz,
        scan_energy_dat,
    ) = [path.resolve() for path in input_paths]
    work_dir = work_dir.resolve()
    out_json = out_json.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    molecule, molecule_read_policy = _read_ordered_mol2(model_mol2)
    typed = _read_typed_atoms(typed_atoms)
    charges, charge_audit = _read_model_charges(
        charge_json, charge_model_key, provenance_csv
    )
    reference_frames = _read_xyz_frames(model_xyz)
    scan_frames = _read_xyz_frames(scan_allxyz)
    energies = np.asarray(_read_energies(scan_energy_dat), dtype=float) * HARTREE_TO_KJ_MOL
    atom_count = molecule.GetNumAtoms()
    if not (
        atom_count == len(typed) == len(charges) == len(reference_frames[0][0])
        and all(len(frame[0]) == atom_count for frame in scan_frames)
    ):
        raise ValueError("MOL2, typing, charge, reference, and scan atom counts differ.")
    if len(scan_frames) != len(energies):
        raise ValueError("QM scan frame and energy counts differ.")

    atom_names = [row["atom_name"] for row in typed]
    reference_gro = work_dir / "model_reference.gro"
    scan_gro = work_dir / "scan.gro"
    _write_gro_frames(reference_gro, reference_frames, atom_names)
    _write_gro_frames(scan_gro, scan_frames, atom_names)
    scans = [
        {
            "name": "target_torsion",
            "gro": scan_gro,
            "frames": scan_frames,
            "quartet_zero_based": scan_quartet,
        }
    ]
    qm_profiles = [energies]
    reference_quartets = [scan_quartet]
    topology_common = {
        "forcefield_itp": forcefield_itp,
        "ffbonded": ffbonded,
        "molecule": molecule,
        "typed_rows": typed,
        "charges": charges,
        "target_classes": [target_class],
        "zero_classes": [],
        "fitted_coefficients": None,
        "angle_override_class": ("CROSSPARGEN_NONE",) * 3,
        "angle_override_theta_deg": 109.5,
        "angle_override_k_kj_mol_rad2": 1.0,
        "omit_zero_target_propers": True,
        "filter_hoco_14_pairs": False,
    }
    base_topology = work_dir / "effective_base.top"
    base_topology_audit = write_endpoint_topology(
        output=base_topology, **topology_common
    )
    if not base_topology_audit["accepted"]:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "single_effective_periodic_torsion_fit",
            "accepted": False,
            "reason": "base_topology_has_unresolved_terms",
            "base_topology_audit": base_topology_audit,
        }
        write_json(out_json, audit)
        return audit

    base_frames, base_scans, base_relaxation = constrained_relax_scans(
        work_dir=work_dir,
        gmx=gmx,
        topology=base_topology,
        scans=scans,
        atom_names=atom_names,
        restraint_force_constant=restraint_force_constant,
        emtol=relax_emtol,
        nsteps=relax_nsteps,
        workers=relax_workers,
        prefix="effective_base",
        relax_integrator="l-bfgs",
        max_restraint_deviation_degrees=max_restraint_deviation_degrees,
    )
    base_profiles, base_commands = rerun_profiles(
        work_dir=work_dir,
        gmx=gmx,
        topology=base_topology,
        reference_gro=reference_gro,
        scans=base_scans,
        prefix="effective_base",
    )
    cross_validation = _three_fold_cross_validation(
        qm_profiles=qm_profiles,
        base_profiles=base_profiles,
        frames_by_scan=base_frames,
        reference_quartets=reference_quartets,
        harmonics=harmonics,
        ridge=ridge,
    )
    coefficients, initial_fit = _fit_linear_periodic_correction(
        qm_profiles=qm_profiles,
        base_profiles=base_profiles,
        frames_by_scan=base_frames,
        reference_quartets=reference_quartets,
        harmonics=harmonics,
        ridge=ridge,
    )

    iterations: list[dict[str, Any]] = []
    relaxation_audit: dict[str, Any] = {"base": base_relaxation}
    fitted_commands: list[dict[str, Any]] = []
    fitted_topology_audit: dict[str, Any] = {}
    for iteration in range(1, fit_iterations + 1):
        prefix = f"effective_fitted_{iteration:03d}"
        topology = work_dir / f"{prefix}.top"
        fitted_topology_audit = write_endpoint_topology(
            output=topology,
            periodic_occurrence_overrides=_periodic_terms(
                coefficients, reference_quartets
            ),
            **topology_common,
        )
        if not fitted_topology_audit["accepted"]:
            raise RuntimeError("Fitted topology contains unresolved bonded terms.")
        fitted_frames, fitted_scans, fitted_relaxation = constrained_relax_scans(
            work_dir=work_dir,
            gmx=gmx,
            topology=topology,
            scans=scans,
            atom_names=atom_names,
            restraint_force_constant=restraint_force_constant,
            emtol=relax_emtol,
            nsteps=relax_nsteps,
            workers=relax_workers,
            prefix=prefix,
            relax_integrator="l-bfgs",
            max_restraint_deviation_degrees=max_restraint_deviation_degrees,
        )
        relaxation_audit[prefix] = fitted_relaxation
        fitted_profiles, commands = rerun_profiles(
            work_dir=work_dir,
            gmx=gmx,
            topology=topology,
            reference_gro=reference_gro,
            scans=fitted_scans,
            prefix=prefix,
        )
        fitted_commands.extend(commands)
        metrics = [
            {"scan": "target_torsion", **_profile_metrics(energies, fitted_profiles[0])}
        ]
        record: dict[str, Any] = {
            "iteration": iteration,
            "topology": str(topology),
            "coefficients": _coefficient_audit(coefficients, ["target_torsion"]),
            "profile_metrics": metrics,
            "profile_checks": _profile_checks(metrics),
        }
        record["profile_accepted"] = all(record["profile_checks"].values())
        if iteration < fit_iterations:
            correction, correction_fit = _fit_linear_periodic_correction(
                qm_profiles=qm_profiles,
                base_profiles=fitted_profiles,
                frames_by_scan=fitted_frames,
                reference_quartets=reference_quartets,
                harmonics=harmonics,
                ridge=ridge,
            )
            record["correction_fit"] = correction_fit["metrics"]
            coefficients = _add_coefficients(
                coefficients, correction, damping=correction_damping
            )
        iterations.append(record)

    selected = _select_best_iteration(iterations)
    selected_coefficients = selected["coefficients"]
    max_force = max(
        term["force_constant_kj_mol"]
        for term in selected_coefficients["target_torsion"]
    )
    profile_checks = _profile_checks(selected["profile_metrics"])
    checks = {
        "model_net_charge_zero": abs(sum(charges)) < 1.0e-8,
        "base_topology_complete": base_topology_audit["accepted"],
        "fitted_topology_complete": fitted_topology_audit["accepted"],
        "three_fold_overall_r_squared_at_least_0_9": cross_validation["overall"]["r_squared"] >= 0.9,
        "three_fold_target_r_squared_at_least_0_75": cross_validation["per_scan"][0]["r_squared"] >= 0.75,
        "periodic_force_constants_at_most_50_kj_mol": max_force <= 50.0,
        **profile_checks,
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "single_effective_periodic_torsion_fit",
        "model_policy": "one_reference_quartet_per_rotatable_central_bond",
        "model_mol2": str(model_mol2),
        "model_xyz": str(model_xyz),
        "molecule_read_policy": molecule_read_policy,
        "target_class": list(target_class),
        "reference_quartet_zero_based": list(scan_quartet),
        "charge_projection": charge_audit,
        "harmonics": harmonics,
        "ridge": ridge,
        "correction_damping": correction_damping,
        "cross_validation": cross_validation,
        "initial_fit": initial_fit["metrics"],
        "iterations": iterations,
        "selection_policy": (
            "Prefer iterations passing every profile hard gate; then maximize the "
            "worst R-squared and minimize RMSE and maximum residual."
        ),
        "selected_iteration": selected["iteration"],
        "selected_topology": selected["topology"],
        "selected_coefficients": selected_coefficients,
        "profile_metrics": selected["profile_metrics"],
        "base_topology_audit": base_topology_audit,
        "fitted_topology_audit": fitted_topology_audit,
        "relaxation": relaxation_audit,
        "commands": {"base": base_commands, "fitted": fitted_commands},
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": "ordinary neutral-polymer backbone proper; production installation is separate",
    }
    write_json(out_json, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit one effective periodic proper for a neutral molecular model."
    )
    parser.add_argument("--model-mol2", type=Path, required=True)
    parser.add_argument("--model-xyz", type=Path, required=True)
    parser.add_argument("--charge-json", type=Path, required=True)
    parser.add_argument("--charge-model-key", required=True)
    parser.add_argument("--provenance-csv", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--forcefield-itp", type=Path, required=True)
    parser.add_argument("--ffbonded", type=Path, required=True)
    parser.add_argument("--scan-allxyz", type=Path, required=True)
    parser.add_argument("--scan-energy-dat", type=Path, required=True)
    parser.add_argument("--scan-quartet", nargs=4, type=int, required=True)
    parser.add_argument("--target-class", nargs=4, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--harmonics", type=int, default=3)
    parser.add_argument("--ridge", type=float, default=0.1)
    parser.add_argument("--fit-iterations", type=int, default=12)
    parser.add_argument("--correction-damping", type=float, default=0.5)
    parser.add_argument("--relax-workers", type=int, default=8)
    parser.add_argument("--restraint-force-constant", type=float, default=5000.0)
    parser.add_argument("--relax-emtol", type=float, default=10.0)
    parser.add_argument("--relax-nsteps", type=int, default=20000)
    parser.add_argument("--max-restraint-deviation-degrees", type=float, default=2.0)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = run_single_periodic_fit(
        model_mol2=args.model_mol2,
        model_xyz=args.model_xyz,
        charge_json=args.charge_json,
        charge_model_key=args.charge_model_key,
        provenance_csv=args.provenance_csv,
        typed_atoms=args.typed_atoms,
        forcefield_itp=args.forcefield_itp,
        ffbonded=args.ffbonded,
        scan_allxyz=args.scan_allxyz,
        scan_energy_dat=args.scan_energy_dat,
        scan_quartet=tuple(args.scan_quartet),
        target_class=tuple(args.target_class),
        work_dir=args.work_dir,
        gmx=args.gmx,
        harmonics=args.harmonics,
        ridge=args.ridge,
        fit_iterations=args.fit_iterations,
        correction_damping=args.correction_damping,
        relax_workers=args.relax_workers,
        restraint_force_constant=args.restraint_force_constant,
        relax_emtol=args.relax_emtol,
        relax_nsteps=args.relax_nsteps,
        max_restraint_deviation_degrees=args.max_restraint_deviation_degrees,
        out_json=args.out_json,
    )
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
