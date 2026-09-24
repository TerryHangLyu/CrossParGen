from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from .audit import utc_timestamp, write_json


def canonical_quartet(values: Iterable[str]) -> tuple[str, ...]:
    forward = tuple(values)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)


@dataclass(frozen=True)
class RbRow:
    classes: tuple[str, str, str, str]
    coefficients: tuple[float, float, float, float, float, float]
    line_number: int
    source: str

    @property
    def specificity(self) -> int:
        return sum(value != "X" for value in self.classes)


def parse_gromacs_rb_rows(path: Path) -> list[RbRow]:
    rows: list[RbRow] = []
    section = ""
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8", errors="ignore").splitlines(), start=1
    ):
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped.strip("[]").strip().lower()
            continue
        if section != "dihedraltypes":
            continue
        fields = stripped.split()
        if len(fields) < 11:
            continue
        try:
            function = int(fields[4])
            coefficients = tuple(float(value) for value in fields[5:11])
        except ValueError:
            continue
        if function != 3 or len(coefficients) != 6:
            continue
        rows.append(
            RbRow(
                classes=tuple(fields[:4]),  # type: ignore[arg-type]
                coefficients=coefficients,  # type: ignore[arg-type]
                line_number=line_number,
                source=str(path),
            )
        )
    return rows


def resolve_gromacs_rb(
    quartet: Iterable[str], rows: list[RbRow]
) -> tuple[RbRow | None, list[RbRow]]:
    values = tuple(quartet)
    matches: list[RbRow] = []
    for row in rows:
        direct = all(expected == "X" or expected == actual for expected, actual in zip(row.classes, values))
        reverse = all(
            expected == "X" or expected == actual
            for expected, actual in zip(row.classes, reversed(values))
        )
        if direct or reverse:
            matches.append(row)
    if not matches:
        return None, []
    highest = max(row.specificity for row in matches)
    finalists = [row for row in matches if row.specificity == highest]
    return finalists[-1], matches


def read_bonded_classes(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        return [str(row["gromacs_bonded_class"]) for row in csv.DictReader(handle)]


def _term_classes(term: Any, classes: list[str]) -> tuple[str, str, str, str]:
    return tuple(classes[int(index)] for index in term.atomids)  # type: ignore[return-value]


def canonical_atom_quartet(values: Iterable[int]) -> tuple[int, int, int, int]:
    forward = tuple(int(value) for value in values)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)  # type: ignore[return-value]


def run_constrained_qforce(
    *,
    input_arg: Path,
    settings: Path,
    typed_atoms: Path,
    gromacs_ffbonded: Path,
    target_class_tuples: list[tuple[str, str, str, str]],
    zero_class_tuples: list[tuple[str, str, str, str]],
    scan_quartets: list[tuple[int, int, int, int]],
    ridge_penalty: float,
    out_json: Path,
) -> dict[str, Any]:
    from qforce.dihedral_scan import DihedralScan, calc_multi_rb_matrix
    from qforce.forcefield import ForceField
    from qforce.fragment import fragment
    from qforce.frequencies import calc_qm_vs_md_frequencies
    from qforce.hessian import fit_hessian
    from qforce.initialize import initialize
    from qforce.molecule import Molecule
    from qforce.molecule.dihedral_terms import FlexibleDihedralTerm
    from qforce.qm.qm import QM
    import scipy.optimize as optimize

    classes = read_bonded_classes(typed_atoms)
    rb_rows = parse_gromacs_rb_rows(gromacs_ffbonded)
    target_canonicals = {canonical_quartet(values) for values in target_class_tuples}
    zero_canonicals = {canonical_quartet(values) for values in zero_class_tuples}
    if target_canonicals & zero_canonicals:
        raise ValueError("A bonded class cannot be both fitted and fixed to zero.")
    config, job = initialize(str(input_arg), str(settings))
    qm = QM(job, config.qm)
    qm_hessian_out = qm.read_hessian()
    mol = Molecule(config, job, qm_hessian_out, None, None)
    if len(classes) != mol.n_atoms:
        raise ValueError(
            f"Typed atom count {len(classes)} differs from Q-Force atom count {mol.n_atoms}."
        )

    requested_central_bonds = [set(quartet[1:3]) for quartet in scan_quartets]
    flexible_centers = {
        tuple(int(value) for value in term.atomids[1:3])
        for term in mol.terms["dihedral/flexible"]
    }
    missing_flexible_centers = [
        sorted(requested)
        for requested in requested_central_bonds
        if not any(set(center) == requested for center in flexible_centers)
    ]
    if missing_flexible_centers:
        raise ValueError(f"Requested scan central bonds are not flexible: {missing_flexible_centers}")
    existing_quartets = {
        canonical_atom_quartet(term.atomids)
        for term in mol.terms["dihedral/flexible"]
    }
    expanded_terms: list[dict[str, Any]] = []
    for a2, a3 in sorted(flexible_centers):
        left = [int(value) for value in mol.topo.neighbors[0][a2] if int(value) != a3]
        right = [int(value) for value in mol.topo.neighbors[0][a3] if int(value) != a2]
        for a1 in left:
            for a4 in right:
                if a1 == a4:
                    continue
                atomids = (a1, a2, a3, a4)
                key = canonical_atom_quartet(atomids)
                if key in existing_quartets:
                    continue
                quartet = tuple(classes[index] for index in atomids)
                typename = "xpoly_class_" + "_".join(canonical_quartet(quartet))
                term = FlexibleDihedralTerm.get_term(mol.topo, list(atomids), typename)
                mol.terms["dihedral/flexible"].append(term)
                existing_quartets.add(key)
                expanded_terms.append(
                    {
                        "atom_indices_zero_based": list(atomids),
                        "class_tuple": " ".join(quartet),
                        "canonical_class_tuple": " ".join(canonical_quartet(quartet)),
                    }
                )

    assignments: list[dict[str, Any]] = []
    target_term_names: set[str] = set()
    unresolved_non_target: list[dict[str, Any]] = []
    for term in mol.terms["dihedral/flexible"]:
        quartet = _term_classes(term, classes)
        canonical = canonical_quartet(quartet)
        term._name = f"{term.name}(xpoly_class_{'_'.join(canonical)})"
        record: dict[str, Any] = {
            "atom_indices_zero_based": [int(value) for value in term.atomids],
            "class_tuple": " ".join(quartet),
            "canonical_class_tuple": " ".join(canonical),
            "qforce_term_name": str(term),
        }
        if canonical in target_canonicals:
            term.equ = np.zeros(6)
            target_term_names.add(str(term))
            record["assignment"] = "target_zero_before_constrained_fit"
        elif canonical in zero_canonicals:
            term.equ = np.zeros(6)
            record["assignment"] = "explicit_zero_supporting_missing_class"
        else:
            resolved, candidates = resolve_gromacs_rb(quartet, rb_rows)
            record["candidate_line_numbers"] = [row.line_number for row in candidates]
            if resolved is None:
                record["assignment"] = "unresolved_non_target"
                unresolved_non_target.append(record)
            else:
                term.equ = np.asarray(resolved.coefficients, dtype=float)
                record.update(
                    {
                        "assignment": "fixed_native_gromacs_rb",
                        "selected_line_number": resolved.line_number,
                        "selected_pattern": " ".join(resolved.classes),
                        "coefficients_kj_mol": list(resolved.coefficients),
                    }
                )
        assignments.append(record)

    if not target_term_names:
        raise ValueError(f"No Q-Force term has target class tuples {target_class_tuples}.")
    if unresolved_non_target:
        write_json(
            out_json,
            {
                "created_at": utc_timestamp(),
                "phase": "qforce_constrained_dihedral_fit",
                "accepted": False,
                "reason": "non_target_flexible_terms_lack_native_gromacs_rb_parameters",
                "unresolved_non_target": unresolved_non_target,
                "assignments": assignments,
                "expanded_flexible_terms": expanded_terms,
            },
        )
        return json.loads(out_json.read_text(encoding="utf-8"))

    md_hessian = fit_hessian(config.terms, mol, qm_hessian_out)
    fragments = fragment(mol, qm, job, config)

    class ConstrainedDihedralScan(DihedralScan):
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            self.allowed_names = set(target_term_names)
            self.fit_column_names: list[str] = []
            super().__init__(*args, **kwargs)

        def arrange_data(
            self, mol: Any, fragments: list[Any]
        ) -> tuple[list[Any], list[str], np.ndarray]:
            arranged = super().arrange_data(mol, fragments)
            active_in_scans = {
                str(term["name"])
                for frag in arranged[0]
                for term in frag.fit_terms
                if str(term["name"]) in self.allowed_names
            }
            if not active_in_scans:
                raise ValueError(
                    "The accepted scan contains no fitted dihedral term with the "
                    f"requested bonded classes {target_class_tuples}."
                )
            return arranged

        def fit_dihedrals(
            self,
            fragments: list[Any],
            energy_diffs: list[float],
            weights: np.ndarray,
            all_dih_terms: list[str],
        ) -> tuple[np.ndarray, np.ndarray]:
            energy_array = np.asarray(energy_diffs)
            matrix = calc_multi_rb_matrix(fragments, all_dih_terms, energy_array.size)
            active_columns: list[int] = []
            self.fit_column_names = []
            for term_index, name in enumerate(all_dih_terms):
                if name in self.allowed_names:
                    active_columns.extend(range(term_index * 6, term_index * 6 + 6))
                    self.fit_column_names.append(name)
            if not active_columns:
                raise ValueError("No target Q-Force columns occur in the accepted scan fragment.")
            reduced = matrix[:, active_columns]
            if not np.any(np.abs(reduced) > 1e-12):
                raise ValueError("Target Q-Force columns are identically zero in the scan matrix.")

            def objective(parameters: np.ndarray) -> float:
                residual = (reduced @ parameters - energy_array) * weights
                return float(np.sum(residual**2) + ridge_penalty * np.sum(parameters**2))

            fitted = optimize.minimize(
                objective,
                x0=np.zeros(len(active_columns)),
            ).x
            full = np.zeros(matrix.shape[1])
            full[active_columns] = fitted
            return full, matrix

    try:
        scan = ConstrainedDihedralScan(fragments, mol, job, config)
    except ValueError as error:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "qforce_constrained_dihedral_fit",
            "input_arg": str(input_arg),
            "settings": str(settings),
            "target_class_tuples": [" ".join(values) for values in target_class_tuples],
            "zero_class_tuples": [" ".join(values) for values in zero_class_tuples],
            "target_qforce_term_names": sorted(target_term_names),
            "native_assignments": assignments,
            "expanded_flexible_terms": expanded_terms,
            "accepted": False,
            "reason": "accepted_scan_does_not_span_requested_bonded_class",
            "detail": str(error),
        }
        write_json(out_json, audit)
        return audit
    coefficients_by_class: dict[str, list[float]] = {}
    fitted_vectors_consistent = True
    for target in sorted(target_canonicals):
        vectors = [
            np.asarray(term.equ, dtype=float)
            for term in mol.terms["dihedral/flexible"]
            if canonical_quartet(_term_classes(term, classes)) == target
            and np.linalg.norm(term.equ) > 1e-8
        ]
        if not vectors:
            continue
        reference = vectors[0]
        fitted_vectors_consistent &= all(
            np.allclose(reference, vector, atol=1e-6, rtol=1e-6)
            for vector in vectors[1:]
        )
        coefficients_by_class[" ".join(target)] = reference.tolist()
        for term in mol.terms["dihedral/flexible"]:
            if canonical_quartet(_term_classes(term, classes)) == target:
                term.equ = reference.copy()
    all_target_vectors_present = set(coefficients_by_class) == {
        " ".join(values) for values in target_canonicals
    }
    if not coefficients_by_class:
        raise ValueError("The constrained Q-Force fit produced no nonzero target vector.")

    calc_qm_vs_md_frequencies(job, qm_hessian_out, md_hessian)
    forcefield = ForceField(job.name, config, mol, mol.topo.neighbors)
    forcefield.write_gromacs(job.dir, mol, qm_hessian_out.coords)

    fit_files = sorted(job.frag_dir.glob("fit_data_*.npy")) if isinstance(job.frag_dir, Path) else sorted(Path(job.frag_dir).glob("fit_data_*.npy"))
    diagnostics: list[dict[str, Any]] = []
    for fit_file in fit_files:
        scan_file = fit_file.with_name(fit_file.name.replace("fit_data_", "scan_data_"))
        if not scan_file.is_file():
            continue
        values = np.load(scan_file)
        qm_energy, mm_energy = values[1], values[2]
        residual = mm_energy - qm_energy
        denominator = np.sum((qm_energy - np.mean(qm_energy)) ** 2)
        diagnostics.append(
            {
                "scan_file": str(scan_file),
                "point_count": int(qm_energy.size),
                "r_squared": float(1.0 - np.sum(residual**2) / denominator),
                "rmse_kj_mol": float(np.sqrt(np.mean(residual**2))),
                "max_abs_residual_kj_mol": float(np.max(np.abs(residual))),
            }
        )
    checks = {
        "all_non_target_flexible_terms_fixed_to_native_gromacs": not unresolved_non_target,
        "target_term_names_present": bool(target_term_names),
        "all_target_fit_vectors_present": all_target_vectors_present,
        "fitted_target_vectors_consistent": fitted_vectors_consistent,
        "fit_diagnostic_present": bool(diagnostics),
        "fit_r_squared_at_least_0_9": bool(diagnostics)
        and all(row["r_squared"] >= 0.9 for row in diagnostics),
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "qforce_constrained_dihedral_fit",
        "input_arg": str(input_arg),
        "settings": str(settings),
        "typed_atoms": str(typed_atoms),
        "gromacs_ffbonded": str(gromacs_ffbonded),
        "target_class_tuples": [" ".join(values) for values in target_class_tuples],
        "zero_class_tuples": [" ".join(values) for values in zero_class_tuples],
        "ridge_penalty": ridge_penalty,
        "target_qforce_term_names": sorted(target_term_names),
        "fit_column_names": scan.fit_column_names,
        "target_rb_coefficients_kj_mol": coefficients_by_class,
        "native_assignments": assignments,
        "expanded_flexible_terms": expanded_terms,
        "fit_diagnostics": diagnostics,
        "checks": checks,
        "accepted": all(checks.values()),
        "provenance": (
            "Existing flexible terms were fixed to exact/wildcard GROMACS RB rows; "
            "only the requested missing bonded-class tuple was optimized by Q-Force."
        ),
    }
    write_json(out_json, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run Q-Force while fixing native GROMACS RB terms."
    )
    parser.add_argument("--input-arg", type=Path, required=True)
    parser.add_argument("--settings", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--gromacs-ffbonded", type=Path, required=True)
    parser.add_argument(
        "--target-class-tuple", nargs=4, action="append", required=True
    )
    parser.add_argument("--zero-class-tuple", nargs=4, action="append", default=[])
    parser.add_argument("--scan-quartet", nargs=4, type=int, action="append", required=True)
    parser.add_argument("--ridge-penalty", type=float, default=1e-2)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = run_constrained_qforce(
        input_arg=args.input_arg,
        settings=args.settings,
        typed_atoms=args.typed_atoms,
        gromacs_ffbonded=args.gromacs_ffbonded,
        target_class_tuples=[tuple(values) for values in args.target_class_tuple],
        zero_class_tuples=[tuple(values) for values in args.zero_class_tuple],
        scan_quartets=[tuple(values) for values in args.scan_quartet],
        ridge_penalty=args.ridge_penalty,
        out_json=args.out_json,
    )
    print(json.dumps({"accepted": audit.get("accepted"), "audit": str(args.out_json)}))
    return 0 if audit.get("accepted") else 2


if __name__ == "__main__":
    raise SystemExit(main())
