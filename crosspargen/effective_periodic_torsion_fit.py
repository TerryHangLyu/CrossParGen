from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .audit import utc_timestamp, write_json
from .gromacs_qm_torsion_fit import (
    HARTREE_TO_KJ_MOL,
    angle_class_from_audit as _angle_class_from_audit,
    _constraint_projection,
    _dihedral_radians,
    _molecule_and_equivalence,
    _profile_metrics,
    _read_energies,
    _read_typed_atoms,
    _read_xyz_frames,
    _write_gro_frames,
    constrained_relax_scans,
    parse_orca_resp_charges,
    rerun_profiles,
    write_endpoint_topology,
)


def _occurrence_key(quartet: Sequence[int]) -> tuple[int, int, int, int]:
    values = tuple(int(value) for value in quartet)
    if len(values) != 4:
        raise ValueError("A torsion occurrence must contain four atom indices.")
    return min(values, tuple(reversed(values)))


def _periodic_design(
    frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    reference_quartets: Sequence[tuple[int, int, int, int]],
    harmonics: int,
) -> np.ndarray:
    if harmonics < 1:
        raise ValueError("At least one periodic harmonic is required.")
    rows: list[list[float]] = []
    for frames in frames_by_scan:
        for _, coordinates in frames:
            features: list[float] = []
            for quartet in reference_quartets:
                phi = _dihedral_radians(coordinates, quartet)
                for multiplicity in range(1, harmonics + 1):
                    features.extend(
                        (math.cos(multiplicity * phi), math.sin(multiplicity * phi))
                    )
            rows.append(features)
    return np.asarray(rows, dtype=float)


def _fit_linear_periodic_correction(
    *,
    qm_profiles: Sequence[np.ndarray],
    base_profiles: Sequence[np.ndarray],
    frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    reference_quartets: Sequence[tuple[int, int, int, int]],
    harmonics: int,
    ridge: float,
    selected_rows: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    counts = [len(values) for values in qm_profiles]
    if counts != [len(values) for values in base_profiles]:
        raise ValueError("QM and GROMACS profile lengths differ.")
    if counts != [len(values) for values in frames_by_scan]:
        raise ValueError("Energy and coordinate frame counts differ.")

    design = _periodic_design(frames_by_scan, reference_quartets, harmonics)
    residual_parts = [
        (qm - np.min(qm)) - (base - np.min(base))
        for qm, base in zip(qm_profiles, base_profiles)
    ]
    residual = np.concatenate(residual_parts)
    scan_ids = np.concatenate(
        [np.full(count, scan_index, dtype=int) for scan_index, count in enumerate(counts)]
    )
    intercepts = np.column_stack(
        [(scan_ids == scan_index).astype(float) for scan_index in range(len(counts))]
    )
    matrix = np.hstack((design, intercepts))
    if selected_rows is None:
        selected_rows = np.arange(len(residual), dtype=int)
    selected_rows = np.asarray(selected_rows, dtype=int)
    selected_matrix = matrix[selected_rows]
    selected_residual = residual[selected_rows]

    penalty = np.eye(matrix.shape[1], dtype=float) * float(ridge)
    penalty[-len(counts) :, -len(counts) :] = 0.0
    normal = selected_matrix.T @ selected_matrix + penalty
    rhs = selected_matrix.T @ selected_residual
    solution = np.linalg.solve(normal, rhs)
    coefficient_count = len(reference_quartets) * harmonics * 2
    coefficients = solution[:coefficient_count].reshape(
        len(reference_quartets), harmonics, 2
    )
    prediction = matrix @ solution
    centered = residual - np.mean(residual)
    denominator = float(np.sum(centered**2))
    metrics = {
        "r_squared": float(1.0 - np.sum((residual - prediction) ** 2) / denominator),
        "rmse_kj_mol": float(np.sqrt(np.mean((residual - prediction) ** 2))),
        "design_rank": int(np.linalg.matrix_rank(selected_matrix)),
        "design_column_count": int(selected_matrix.shape[1]),
        "ridge": float(ridge),
    }
    return coefficients, {
        "metrics": metrics,
        "prediction": prediction,
        "residual_target": residual,
        "scan_ids": scan_ids,
        "matrix": matrix,
    }


def _three_fold_cross_validation(
    *,
    qm_profiles: Sequence[np.ndarray],
    base_profiles: Sequence[np.ndarray],
    frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    reference_quartets: Sequence[tuple[int, int, int, int]],
    harmonics: int,
    ridge: float,
) -> dict[str, Any]:
    counts = [len(values) for values in qm_profiles]
    point_ids = np.concatenate([np.arange(count, dtype=int) for count in counts])
    prediction = np.empty(sum(counts), dtype=float)
    target: np.ndarray | None = None
    scan_ids: np.ndarray | None = None
    folds: list[dict[str, Any]] = []
    for fold_index in range(3):
        validation = np.where(point_ids % 3 == fold_index)[0]
        training = np.where(point_ids % 3 != fold_index)[0]
        _, fit = _fit_linear_periodic_correction(
            qm_profiles=qm_profiles,
            base_profiles=base_profiles,
            frames_by_scan=frames_by_scan,
            reference_quartets=reference_quartets,
            harmonics=harmonics,
            ridge=ridge,
            selected_rows=training,
        )
        prediction[validation] = fit["prediction"][validation]
        target = fit["residual_target"]
        scan_ids = fit["scan_ids"]
        folds.append(
            {
                "fold": fold_index,
                "training_rows": training.tolist(),
                "validation_rows": validation.tolist(),
            }
        )
    assert target is not None and scan_ids is not None
    qm_target = np.concatenate(
        [values - np.min(values) for values in qm_profiles]
    )
    base_target = np.concatenate(
        [values - np.min(values) for values in base_profiles]
    )
    full_prediction = base_target + prediction
    denominator = float(np.sum((qm_target - np.mean(qm_target)) ** 2))
    overall = {
        "r_squared": float(
            1.0 - np.sum((qm_target - full_prediction) ** 2) / denominator
        ),
        "rmse_kj_mol": float(
            np.sqrt(np.mean((qm_target - full_prediction) ** 2))
        ),
    }
    per_scan = []
    for scan_index in range(len(counts)):
        mask = scan_ids == scan_index
        values = qm_target[mask]
        local_prediction = full_prediction[mask]
        local_denominator = float(np.sum((values - np.mean(values)) ** 2))
        per_scan.append(
            {
                "scan_index": scan_index,
                "r_squared": float(
                    1.0
                    - np.sum((values - local_prediction) ** 2) / local_denominator
                ),
                "rmse_kj_mol": float(
                    np.sqrt(np.mean((values - local_prediction) ** 2))
                ),
            }
        )
    return {
        "scheme": "point_index_modulo_3",
        "metric_target": "full_qm_profile_equals_base_profile_plus_fitted_correction",
        "overall": overall,
        "per_scan": per_scan,
        "folds": folds,
    }


def _add_coefficients(
    current: np.ndarray, correction: np.ndarray, *, damping: float
) -> np.ndarray:
    if current.shape != correction.shape:
        raise ValueError("Periodic coefficient arrays differ in shape.")
    if not 0.0 < damping <= 1.0:
        raise ValueError("Correction damping must be in (0, 1].")
    return current + damping * correction


def _fit_independent_periodic_corrections(
    *,
    qm_profiles: Sequence[np.ndarray],
    base_profiles: Sequence[np.ndarray],
    frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    reference_quartets: Sequence[tuple[int, int, int, int]],
    harmonics: int,
    ridges: Sequence[float],
) -> tuple[np.ndarray, dict[str, Any]]:
    if not (
        len(qm_profiles)
        == len(base_profiles)
        == len(frames_by_scan)
        == len(reference_quartets)
        == len(ridges)
    ):
        raise ValueError("Independent periodic-fit inputs have different lengths.")
    coefficients = []
    fits = []
    for scan_index, (qm, base, frames, quartet, ridge) in enumerate(
        zip(qm_profiles, base_profiles, frames_by_scan, reference_quartets, ridges)
    ):
        fitted, audit = _fit_linear_periodic_correction(
            qm_profiles=[qm],
            base_profiles=[base],
            frames_by_scan=[frames],
            reference_quartets=[quartet],
            harmonics=harmonics,
            ridge=float(ridge),
        )
        coefficients.append(fitted[0])
        fits.append(
            {
                "scan_index": scan_index,
                "ridge": float(ridge),
                "metrics": audit["metrics"],
            }
        )
    return np.asarray(coefficients, dtype=float), {
        "model": "independent_periodic_model_per_central_bond",
        "per_scan": fits,
    }


def _independent_cross_validation(
    *,
    qm_profiles: Sequence[np.ndarray],
    base_profiles: Sequence[np.ndarray],
    frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    reference_quartets: Sequence[tuple[int, int, int, int]],
    harmonics: int,
    ridges: Sequence[float],
) -> dict[str, Any]:
    per_scan = []
    folds = []
    squared_error = 0.0
    qm_normalized = []
    point_count = 0
    for scan_index, (qm, base, frames, quartet, ridge) in enumerate(
        zip(qm_profiles, base_profiles, frames_by_scan, reference_quartets, ridges)
    ):
        audit = _three_fold_cross_validation(
            qm_profiles=[qm],
            base_profiles=[base],
            frames_by_scan=[frames],
            reference_quartets=[quartet],
            harmonics=harmonics,
            ridge=float(ridge),
        )
        metrics = dict(audit["per_scan"][0])
        metrics.update({"scan_index": scan_index, "ridge": float(ridge)})
        per_scan.append(metrics)
        squared_error += metrics["rmse_kj_mol"] ** 2 * len(qm)
        point_count += len(qm)
        qm_normalized.append(qm - np.min(qm))
        folds.append({"scan_index": scan_index, "folds": audit["folds"]})
    combined_qm = np.concatenate(qm_normalized)
    denominator = float(np.sum((combined_qm - np.mean(combined_qm)) ** 2))
    return {
        "scheme": "three_fold_point_index_modulo_3_per_independent_central_bond",
        "metric_target": "full_qm_profile_equals_base_profile_plus_fitted_correction",
        "overall": {
            "r_squared": float(1.0 - squared_error / denominator),
            "rmse_kj_mol": float(np.sqrt(squared_error / point_count)),
        },
        "per_scan": per_scan,
        "folds": folds,
    }


def _periodic_terms(
    coefficients: np.ndarray,
    reference_quartets: Sequence[tuple[int, int, int, int]],
) -> dict[tuple[int, int, int, int], tuple[tuple[float, float, int], ...]]:
    if coefficients.shape[:2] != (len(reference_quartets), coefficients.shape[1]):
        raise ValueError("Periodic coefficient/reference dimensions differ.")
    overrides: dict[
        tuple[int, int, int, int], tuple[tuple[float, float, int], ...]
    ] = {}
    for center_index, quartet in enumerate(reference_quartets):
        terms = []
        for harmonic_index, (cosine, sine) in enumerate(coefficients[center_index], start=1):
            force = float(math.hypot(cosine, sine))
            phase = float(math.degrees(math.atan2(sine, cosine)) % 360.0)
            terms.append((phase, force, harmonic_index))
        overrides[_occurrence_key(quartet)] = tuple(terms)
    return overrides


def _coefficient_audit(
    coefficients: np.ndarray,
    scan_names: Sequence[str],
) -> dict[str, list[dict[str, float | int]]]:
    records: dict[str, list[dict[str, float | int]]] = {}
    for scan_index, name in enumerate(scan_names):
        records[name] = []
        for multiplicity, (cosine, sine) in enumerate(coefficients[scan_index], start=1):
            records[name].append(
                {
                    "multiplicity": multiplicity,
                    "cosine_coefficient_kj_mol": float(cosine),
                    "sine_coefficient_kj_mol": float(sine),
                    "force_constant_kj_mol": float(math.hypot(cosine, sine)),
                    "phase_degrees": float(math.degrees(math.atan2(sine, cosine)) % 360.0),
                }
            )
    return records


def _profile_checks(metrics: Sequence[dict[str, Any]]) -> dict[str, bool]:
    return {
        "all_r_squared_at_least_0_9": all(
            float(row["r_squared"]) >= 0.9 for row in metrics
        ),
        "all_rmse_le_2_5_kj_mol": all(
            float(row["rmse_kj_mol"]) <= 2.5 for row in metrics
        ),
        "all_max_abs_residual_le_6_kj_mol": all(
            float(row["max_abs_residual_kj_mol"]) <= 6.0 for row in metrics
        ),
    }


def _select_best_iteration(iterations: Sequence[dict[str, Any]]) -> dict[str, Any]:
    if not iterations:
        raise ValueError("No fitted iterations are available for selection.")

    def rank(record: dict[str, Any]) -> tuple[float, float, float, float]:
        metrics = record["profile_metrics"]
        checks = _profile_checks(metrics)
        return (
            float(all(checks.values())),
            min(float(row["r_squared"]) for row in metrics),
            -max(float(row["rmse_kj_mol"]) for row in metrics),
            -max(float(row["max_abs_residual_kj_mol"]) for row in metrics),
        )

    return max(iterations, key=rank)


def run_effective_periodic_fit(
    *,
    endpoint_smiles: str,
    endpoint_xyz: Path,
    endpoint_resp_output: Path,
    typed_atoms: Path,
    forcefield_itp: Path,
    ffbonded: Path,
    scan_specs: Sequence[tuple[str, Path, Path]],
    scan_quartets: dict[str, tuple[int, int, int, int]],
    target_classes: Sequence[tuple[str, str, str, str]],
    zero_classes: Sequence[tuple[str, str, str, str]],
    angle_fit_audit: Path,
    work_dir: Path,
    gmx: str,
    harmonics: int,
    ridge: float,
    scan_ridges: dict[str, float] | None,
    fit_iterations: int,
    correction_damping: float,
    relax_workers: int,
    restraint_force_constant: float,
    relax_emtol: float,
    relax_nsteps: int,
    max_restraint_deviation_degrees: float,
    out_json: Path,
) -> dict[str, Any]:
    paths = [endpoint_xyz, endpoint_resp_output, typed_atoms, forcefield_itp, ffbonded, angle_fit_audit]
    (endpoint_xyz, endpoint_resp_output, typed_atoms, forcefield_itp, ffbonded, angle_fit_audit) = [
        path.resolve() for path in paths
    ]
    work_dir = work_dir.resolve()
    out_json = out_json.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    if fit_iterations < 1:
        raise ValueError("fit_iterations must be at least one.")

    typed = _read_typed_atoms(typed_atoms)
    reference_frames = _read_xyz_frames(endpoint_xyz)
    if len(reference_frames) != 1:
        raise ValueError("Endpoint reference XYZ must contain one frame.")
    molecule, equivalence_groups = _molecule_and_equivalence(
        endpoint_smiles, reference_frames[0][0]
    )
    atom_ids = [f"A{index:03d}" for index in range(len(typed))]
    raw_charges = parse_orca_resp_charges(endpoint_resp_output, atom_ids)
    constrained, charge_audit = _constraint_projection(
        raw_charges, atom_ids, equivalence_groups, atom_ids, 1.0, 1.0
    )
    charges = [constrained[atom_id] for atom_id in atom_ids]
    angle_audit = json.loads(angle_fit_audit.read_text(encoding="utf-8"))
    if not angle_audit.get("accepted"):
        raise ValueError("The supplied angle-fit audit is not accepted.")
    angle_override_class = _angle_class_from_audit(angle_audit)

    scans: list[dict[str, Any]] = []
    qm_profiles: list[np.ndarray] = []
    scan_names: list[str] = []
    atom_names = [row["atom_name"] for row in typed]
    for name, allxyz, energy_dat in scan_specs:
        frames = _read_xyz_frames(allxyz.resolve())
        energies = np.asarray(_read_energies(energy_dat.resolve()), dtype=float) * HARTREE_TO_KJ_MOL
        if len(frames) != len(energies):
            raise ValueError(f"Frame/energy count differs for {name}.")
        gro = work_dir / f"{name}.gro"
        _write_gro_frames(gro, frames, atom_names)
        scans.append(
            {"name": name, "gro": gro, "frames": frames, "quartet_zero_based": scan_quartets[name]}
        )
        qm_profiles.append(energies)
        scan_names.append(name)
    reference_quartets = [scan_quartets[name] for name in scan_names]
    ridges = [
        float((scan_ridges or {}).get(name, ridge)) for name in scan_names
    ]
    reference_gro = work_dir / "endpoint_reference.gro"
    _write_gro_frames(reference_gro, reference_frames, atom_names)

    topology_common = {
        "forcefield_itp": forcefield_itp,
        "ffbonded": ffbonded,
        "molecule": molecule,
        "typed_rows": typed,
        "charges": charges,
        "target_classes": target_classes,
        "zero_classes": zero_classes,
        "fitted_coefficients": None,
        "angle_override_class": angle_override_class,
        "angle_override_theta_deg": float(angle_audit["equilibrium_angle_degrees"]),
        "angle_override_k_kj_mol_rad2": float(angle_audit["force_constant_kj_mol_rad2"]),
        "omit_zero_target_propers": True,
        "filter_hoco_14_pairs": False,
    }
    base_topology = work_dir / "endpoint_effective_base.top"
    base_topology_audit = write_endpoint_topology(output=base_topology, **topology_common)
    if not base_topology_audit["accepted"]:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "effective_periodic_central_bond_fit",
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
    cross_validation = _independent_cross_validation(
        qm_profiles=qm_profiles,
        base_profiles=base_profiles,
        frames_by_scan=base_frames,
        reference_quartets=reference_quartets,
        harmonics=harmonics,
        ridges=ridges,
    )
    coefficients, initial_fit = _fit_independent_periodic_corrections(
        qm_profiles=qm_profiles,
        base_profiles=base_profiles,
        frames_by_scan=base_frames,
        reference_quartets=reference_quartets,
        harmonics=harmonics,
        ridges=ridges,
    )

    iterations: list[dict[str, Any]] = []
    relaxation_audit: dict[str, Any] = {"base": base_relaxation}
    fitted_commands: list[dict[str, Any]] = []
    fitted_topology_audit: dict[str, Any] = {}
    metrics: list[dict[str, Any]] = []
    for iteration in range(1, fit_iterations + 1):
        prefix = f"effective_fitted_{iteration:03d}"
        topology = work_dir / f"{prefix}.top"
        fitted_topology_audit = write_endpoint_topology(
            output=topology,
            periodic_occurrence_overrides=_periodic_terms(coefficients, reference_quartets),
            **topology_common,
        )
        if not fitted_topology_audit["accepted"]:
            raise RuntimeError("Effective-periodic fitted topology has unresolved terms.")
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
            {"scan": name, **_profile_metrics(qm, mm)}
            for name, qm, mm in zip(scan_names, qm_profiles, fitted_profiles)
        ]
        record: dict[str, Any] = {
            "iteration": iteration,
            "topology": str(topology),
            "coefficients": _coefficient_audit(coefficients, scan_names),
            "profile_metrics": metrics,
        }
        record["profile_checks"] = _profile_checks(metrics)
        record["profile_accepted"] = all(record["profile_checks"].values())
        if iteration < fit_iterations:
            correction, correction_fit = _fit_independent_periodic_corrections(
                qm_profiles=qm_profiles,
                base_profiles=fitted_profiles,
                frames_by_scan=fitted_frames,
                reference_quartets=reference_quartets,
                harmonics=harmonics,
                ridges=ridges,
            )
            record["correction_fit"] = correction_fit
            coefficients = _add_coefficients(
                coefficients, correction, damping=correction_damping
            )
        iterations.append(record)

    selected_iteration = _select_best_iteration(iterations)
    metrics = selected_iteration["profile_metrics"]
    selected_coefficients = selected_iteration["coefficients"]
    max_force = max(
        term["force_constant_kj_mol"]
        for terms in selected_coefficients.values()
        for term in terms
    )
    selected_profile_checks = _profile_checks(metrics)
    checks = {
        "resp_net_charge_plus_one": abs(sum(charges) - 1.0) < 1.0e-8,
        "resp_equivalence_constraints": charge_audit["post_max_abs_constraint_residual"] < 1.0e-8,
        "base_topology_complete": base_topology_audit["accepted"],
        "fitted_topology_complete": fitted_topology_audit["accepted"],
        "three_fold_overall_r_squared_at_least_0_9": cross_validation["overall"]["r_squared"] >= 0.9,
        "three_fold_per_scan_r_squared_at_least_0_75": all(
            row["r_squared"] >= 0.75 for row in cross_validation["per_scan"]
        ),
        "periodic_force_constants_at_most_50_kj_mol": max_force <= 50.0,
        **selected_profile_checks,
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "effective_periodic_central_bond_fit",
        "model_policy": "independent_periodic_model_per_rotatable_central_bond",
        "endpoint_smiles": endpoint_smiles,
        "reference_quartets_zero_based": {
            name: list(scan_quartets[name]) for name in scan_names
        },
        "harmonics": harmonics,
        "ridge": ridge,
        "scan_ridges": {name: value for name, value in zip(scan_names, ridges)},
        "correction_damping": correction_damping,
        "pair_policy": "standard_opls_hoco_pair_retained",
        "charge_projection": charge_audit,
        "cross_validation": cross_validation,
        "initial_fit": initial_fit,
        "iterations": iterations,
        "selection_policy": (
            "Prefer iterations passing every profile hard gate; then maximize the "
            "worst scan R-squared and minimize worst RMSE and maximum residual."
        ),
        "selected_iteration": selected_iteration["iteration"],
        "selected_topology": selected_iteration["topology"],
        "selected_coefficients": selected_coefficients,
        "last_iteration": iterations[-1]["iteration"],
        "last_iteration_coefficients": iterations[-1]["coefficients"],
        "final_coefficients": selected_coefficients,
        "profile_metrics": metrics,
        "base_topology_audit": base_topology_audit,
        "fitted_topology_audit": fitted_topology_audit,
        "relaxation": relaxation_audit,
        "commands": {"base": base_commands, "fitted": fitted_commands},
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": (
            "Candidate junction-specific parameters fitted to accepted ORCA scans over "
            "the native GROMACS OPLS-AA/CL&P background. Production installation remains separate."
        ),
    }
    write_json(out_json, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit one phased periodic model per missing junction central bond."
    )
    parser.add_argument("--endpoint-smiles", required=True)
    parser.add_argument("--endpoint-xyz", type=Path, required=True)
    parser.add_argument("--endpoint-resp-output", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--forcefield-itp", type=Path, required=True)
    parser.add_argument("--ffbonded", type=Path, required=True)
    parser.add_argument("--scan", nargs=3, action="append", metavar=("NAME", "ALLXYZ", "ENERGY_DAT"), required=True)
    parser.add_argument("--scan-quartet", nargs=5, action="append", metavar=("NAME", "I", "J", "K", "L"), required=True)
    parser.add_argument("--target-class-tuple", nargs=4, action="append", required=True)
    parser.add_argument("--zero-class-tuple", nargs=4, action="append", default=[])
    parser.add_argument("--angle-fit-audit", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--harmonics", type=int, default=3)
    parser.add_argument("--ridge", type=float, default=0.1)
    parser.add_argument(
        "--scan-ridge",
        nargs=2,
        action="append",
        default=[],
        metavar=("SCAN", "VALUE"),
        help="Optional per-scan ridge value for an independent central-bond model.",
    )
    parser.add_argument("--fit-iterations", type=int, default=3)
    parser.add_argument("--correction-damping", type=float, default=0.5)
    parser.add_argument("--relax-workers", type=int, default=8)
    parser.add_argument("--restraint-force-constant", type=float, default=5000.0)
    parser.add_argument("--relax-emtol", type=float, default=10.0)
    parser.add_argument("--relax-nsteps", type=int, default=20000)
    parser.add_argument("--max-restraint-deviation-degrees", type=float, default=2.0)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    scan_quartets = {
        row[0]: tuple(int(value) for value in row[1:]) for row in args.scan_quartet
    }
    audit = run_effective_periodic_fit(
        endpoint_smiles=args.endpoint_smiles,
        endpoint_xyz=args.endpoint_xyz,
        endpoint_resp_output=args.endpoint_resp_output,
        typed_atoms=args.typed_atoms,
        forcefield_itp=args.forcefield_itp,
        ffbonded=args.ffbonded,
        scan_specs=[(row[0], Path(row[1]), Path(row[2])) for row in args.scan],
        scan_quartets=scan_quartets,
        target_classes=[tuple(row) for row in args.target_class_tuple],
        zero_classes=[tuple(row) for row in args.zero_class_tuple],
        angle_fit_audit=args.angle_fit_audit,
        work_dir=args.work_dir,
        gmx=args.gmx,
        harmonics=args.harmonics,
        ridge=args.ridge,
        scan_ridges={name: float(value) for name, value in args.scan_ridge},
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
