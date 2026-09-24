from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .audit import utc_timestamp, write_json
from .gromacs_qm_torsion_fit import (
    HARTREE_TO_KJ_MOL,
    angle_class_from_audit,
    _constraint_projection,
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


def run_candidate_evaluation(
    *, endpoint_smiles: str, endpoint_xyz: Path, endpoint_resp_output: Path,
    typed_atoms: Path, forcefield_itp: Path, ffbonded: Path,
    scan_specs: Sequence[tuple[str, Path, Path]],
    scan_quartets: dict[str, tuple[int, int, int, int]],
    target_classes: Sequence[tuple[str, str, str, str]],
    zero_classes: Sequence[tuple[str, str, str, str]],
    angle_fit_audit: Path, ligpargen_audit: Path | None,
    periodic_candidate_audit: Path | None, work_dir: Path,
    gmx: str, relax_workers: int, restraint_force_constant: float,
    relax_emtol: float, relax_nsteps: int, relax_integrator: str,
    max_restraint_deviation_degrees: float, filter_hoco_14_pair: bool,
    out_json: Path,
) -> dict[str, Any]:
    if (ligpargen_audit is None) == (periodic_candidate_audit is None):
        raise ValueError("Supply exactly one bonded candidate audit.")
    paths = [endpoint_xyz, endpoint_resp_output, typed_atoms, forcefield_itp,
             ffbonded, angle_fit_audit]
    (endpoint_xyz, endpoint_resp_output, typed_atoms, forcefield_itp,
     ffbonded, angle_fit_audit) = [path.resolve() for path in paths]
    work_dir = work_dir.resolve()
    out_json = out_json.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    typed = _read_typed_atoms(typed_atoms)
    reference_frames = _read_xyz_frames(endpoint_xyz)
    if len(reference_frames) != 1:
        raise ValueError("Endpoint reference XYZ must contain exactly one frame.")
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
    if not angle_audit.get("accepted", False):
        raise ValueError("Angle-fit audit is not accepted.")
    angle_class = angle_class_from_audit(angle_audit)
    overrides: dict[tuple[int, int, int, int], tuple[float, ...]] = {}
    periodic_overrides: dict[
        tuple[int, int, int, int], tuple[tuple[float, float, int], ...]
    ] = {}
    if ligpargen_audit is not None:
        candidate_path = ligpargen_audit.resolve()
        candidate_audit = json.loads(candidate_path.read_text(encoding="utf-8"))
        candidate_label = "ligpargen"
        for row in candidate_audit["target_torsion_occurrences"]:
            atoms = tuple(int(value) for value in row["xpoly_atoms_zero_based"])
            key = min(atoms, tuple(reversed(atoms)))
            coefficients = tuple(float(value) for value in row["ligpargen_rb_kj_mol"])
            if key in overrides and overrides[key] != coefficients:
                raise ValueError(f"Conflicting LigParGen coefficients for occurrence {key}.")
            overrides[key] = coefficients
    else:
        candidate_path = periodic_candidate_audit.resolve()
        candidate_audit = json.loads(candidate_path.read_text(encoding="utf-8"))
        candidate_label = "periodic"
        for row in candidate_audit["periodic_candidate_occurrences"]:
            atoms = tuple(int(value) for value in row["xpoly_atoms_zero_based"])
            key = min(atoms, tuple(reversed(atoms)))
            terms = tuple(
                (
                    float(term["phase_degrees"]),
                    float(term["force_constant_kj_mol"]),
                    int(term["multiplicity"]),
                )
                for term in row["periodic_terms"]
            )
            if key in periodic_overrides and periodic_overrides[key] != terms:
                raise ValueError(f"Conflicting periodic coefficients for occurrence {key}.")
            periodic_overrides[key] = terms

    scans: list[dict[str, Any]] = []
    qm_profiles: list[np.ndarray] = []
    atom_names = [row["atom_name"] for row in typed]
    for name, allxyz, energy_dat in scan_specs:
        frames = _read_xyz_frames(allxyz.resolve())
        energies = np.asarray(_read_energies(energy_dat.resolve())) * HARTREE_TO_KJ_MOL
        if len(frames) != len(energies):
            raise ValueError(f"Frame/energy count differs for {name}.")
        gro = work_dir / f"{name}.gro"
        _write_gro_frames(gro, frames, atom_names)
        scans.append({
            "name": name, "gro": gro, "frames": frames,
            "quartet_zero_based": scan_quartets[name],
        })
        qm_profiles.append(energies)
    reference_gro = work_dir / "endpoint_reference.gro"
    _write_gro_frames(reference_gro, reference_frames, atom_names)

    topology = work_dir / f"endpoint_{candidate_label}_candidate.top"
    topology_audit = write_endpoint_topology(
        output=topology, forcefield_itp=forcefield_itp, ffbonded=ffbonded,
        molecule=molecule, typed_rows=typed, charges=charges,
        target_classes=target_classes, zero_classes=zero_classes,
        fitted_coefficients=None, angle_override_class=angle_class,
        angle_override_theta_deg=float(angle_audit["equilibrium_angle_degrees"]),
        angle_override_k_kj_mol_rad2=float(angle_audit["force_constant_kj_mol_rad2"]),
        proper_occurrence_overrides=overrides,
        periodic_occurrence_overrides=periodic_overrides,
        filter_hoco_14_pairs=filter_hoco_14_pair,
    )
    if not topology_audit["accepted"]:
        audit = {
            "phase": "gromacs_qm_bonded_candidate_evaluation",
            "created_at": utc_timestamp(), "accepted": False,
            "reason": "candidate_topology_has_unresolved_terms",
            "topology_audit": topology_audit,
        }
        write_json(out_json, audit)
        return audit

    relaxed_frames, relaxed_scans, relaxation = constrained_relax_scans(
        work_dir=work_dir, gmx=gmx, topology=topology, scans=scans,
        atom_names=atom_names, restraint_force_constant=restraint_force_constant,
        emtol=relax_emtol, nsteps=relax_nsteps, workers=relax_workers,
        prefix=f"{candidate_label}_candidate", relax_integrator=relax_integrator,
        max_restraint_deviation_degrees=max_restraint_deviation_degrees,
    )
    del relaxed_frames
    mm_profiles, commands = rerun_profiles(
        work_dir=work_dir, gmx=gmx, topology=topology,
        reference_gro=reference_gro, scans=relaxed_scans,
        prefix=f"{candidate_label}_candidate",
    )
    metrics = [
        {"scan": scan["name"], **_profile_metrics(qm, mm)}
        for scan, qm, mm in zip(scans, qm_profiles, mm_profiles)
    ]
    checks = {
        "resp_net_charge_plus_one": abs(sum(charges) - 1.0) < 1.0e-8,
        "resp_equivalence_constraints": charge_audit["post_max_abs_constraint_residual"] < 1.0e-8,
        "candidate_topology_complete": topology_audit["accepted"],
        "all_candidate_target_occurrences_overridden": (
            len(overrides) + len(periodic_overrides)
            == int(candidate_audit.get(
                "expected_target_occurrence_count",
                len(candidate_audit.get("target_torsion_occurrences", [])),
            ))
        ),
        "requested_hoco_pair_policy_applied": (
            any(
                row["status"] == "filtered_hoco_14_pair"
                and set(row["classes"]) == {"HO", "OS"}
                for row in topology_audit["records"]["pairs"]
            ) if filter_hoco_14_pair else any(
                row["status"] == "included" and set(row["classes"]) == {"HO", "OS"}
                for row in topology_audit["records"]["pairs"]
            )
        ),
        "all_r_squared_at_least_0_9": all(row["r_squared"] >= 0.9 for row in metrics),
        "all_rmse_le_2_5_kj_mol": all(row["rmse_kj_mol"] <= 2.5 for row in metrics),
        "all_max_abs_residual_le_6_kj_mol": all(
            row["max_abs_residual_kj_mol"] <= 6.0 for row in metrics
        ),
    }
    audit = {
        "phase": "gromacs_qm_bonded_candidate_evaluation",
        "created_at": utc_timestamp(),
        "candidate_source": str(candidate_path),
        "candidate_kind": candidate_label,
        "pair_policy": (
            "filtered_hoco_pair_diagnostic"
            if filter_hoco_14_pair else "standard_xpoly_graph_derived_opls_pairs"
        ),
        "topology": str(topology),
        "topology_audit": topology_audit,
        "charge_projection": charge_audit,
        "profile_metrics": metrics,
        "relaxation": relaxation,
        "commands": commands,
        "checks": checks,
        "accepted": all(checks.values()),
        "decision_scope": (
            "Candidate bonded terms are evaluated against the accepted QM scans while "
            "retaining CrossParGen constrained RESP charges, graph-derived OPLS 1-4 pairs, "
            "and all non-target CrossParGen/GROMACS terms."
        ),
    }
    write_json(out_json, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Evaluate generated bonded-parameter candidates against QM scans."
    )
    parser.add_argument("--endpoint-smiles", required=True)
    parser.add_argument("--endpoint-xyz", type=Path, required=True)
    parser.add_argument("--endpoint-resp-output", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--forcefield-itp", type=Path, required=True)
    parser.add_argument("--ffbonded", type=Path, required=True)
    parser.add_argument("--scan", nargs=3, action="append", required=True)
    parser.add_argument("--scan-quartet", nargs=5, action="append", required=True)
    parser.add_argument("--target-class-tuple", nargs=4, action="append", required=True)
    parser.add_argument("--zero-class-tuple", nargs=4, action="append", default=[])
    parser.add_argument("--angle-fit-audit", type=Path, required=True)
    candidate_group = parser.add_mutually_exclusive_group(required=True)
    candidate_group.add_argument("--ligpargen-audit", type=Path)
    candidate_group.add_argument("--periodic-candidate-audit", type=Path)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--relax-workers", type=int, default=8)
    parser.add_argument("--restraint-force-constant", type=float, default=5000.0)
    parser.add_argument("--relax-emtol", type=float, default=10.0)
    parser.add_argument("--relax-nsteps", type=int, default=20000)
    parser.add_argument("--relax-integrator", choices=("steep", "l-bfgs"), default="l-bfgs")
    parser.add_argument("--max-restraint-deviation-degrees", type=float, default=2.0)
    parser.add_argument("--filter-hoco-14-pair", action="store_true")
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = run_candidate_evaluation(
        endpoint_smiles=args.endpoint_smiles, endpoint_xyz=args.endpoint_xyz,
        endpoint_resp_output=args.endpoint_resp_output, typed_atoms=args.typed_atoms,
        forcefield_itp=args.forcefield_itp, ffbonded=args.ffbonded,
        scan_specs=[(name, Path(xyz), Path(energy)) for name, xyz, energy in args.scan],
        scan_quartets={row[0]: tuple(int(value) for value in row[1:]) for row in args.scan_quartet},
        target_classes=[tuple(row) for row in args.target_class_tuple],
        zero_classes=[tuple(row) for row in args.zero_class_tuple],
        angle_fit_audit=args.angle_fit_audit, ligpargen_audit=args.ligpargen_audit,
        periodic_candidate_audit=args.periodic_candidate_audit,
        work_dir=args.work_dir, gmx=args.gmx, relax_workers=args.relax_workers,
        restraint_force_constant=args.restraint_force_constant,
        relax_emtol=args.relax_emtol, relax_nsteps=args.relax_nsteps,
        relax_integrator=args.relax_integrator,
        max_restraint_deviation_degrees=args.max_restraint_deviation_degrees,
        filter_hoco_14_pair=args.filter_hoco_14_pair,
        out_json=args.out_json,
    )
    print(json.dumps({"accepted": audit["accepted"], "profile_metrics": audit.get("profile_metrics", [])}, indent=2))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
