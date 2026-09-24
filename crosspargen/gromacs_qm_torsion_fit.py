from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
from rdkit import Chem

from .audit import utc_timestamp, write_json
from .bonded_audit_fields import angle_class_from_audit
from .pe_aromatic_resp import _constraint_projection, parse_orca_resp_charges
from .qforce_constrained_dihedral import (
    RbRow,
    canonical_quartet,
    parse_gromacs_rb_rows,
    resolve_gromacs_rb,
)
from .qforce_scan_bridge import _read_energies, _read_xyz_frames


HARTREE_TO_KJ_MOL = 2625.4996394799
R_KJ_MOL_K = 0.00831446261815324


def canonical_types(values: Iterable[str]) -> tuple[str, ...]:
    forward = tuple(values)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)


def canonical_central_bond(values: Sequence[str]) -> tuple[str, str]:
    if len(values) != 4:
        raise ValueError("A proper-dihedral class tuple must contain four values.")
    return tuple(sorted((values[1], values[2])))


@dataclass(frozen=True)
class BondedRow:
    section: str
    classes: tuple[str, ...]
    function: int
    parameters: tuple[float, ...]
    line_number: int
    source: str

    @property
    def specificity(self) -> int:
        return sum(value != "X" for value in self.classes)


def parse_bonded_rows(path: Path) -> dict[str, list[BondedRow]]:
    rows: dict[str, list[BondedRow]] = {"bondtypes": [], "angletypes": []}
    arity = {"bondtypes": 2, "angletypes": 3}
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
        count = arity.get(section)
        if count is None:
            continue
        fields = stripped.split()
        if len(fields) <= count + 1:
            continue
        try:
            function = int(fields[count])
            parameters = tuple(float(value) for value in fields[count + 1 :])
        except ValueError:
            continue
        rows[section].append(
            BondedRow(
                section=section,
                classes=tuple(fields[:count]),
                function=function,
                parameters=parameters,
                line_number=line_number,
                source=str(path),
            )
        )
    return rows


def resolve_bonded(
    classes: Sequence[str], rows: Sequence[BondedRow], *, function: int = 1
) -> tuple[BondedRow | None, list[BondedRow]]:
    values = tuple(classes)
    matches: list[BondedRow] = []
    for row in rows:
        if row.function != function:
            continue
        direct = all(
            expected == "X" or expected == actual
            for expected, actual in zip(row.classes, values)
        )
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


def _read_typed_atoms(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    rows.sort(key=lambda row: int(row["atom_index_zero_based"]))
    periodic_table = Chem.GetPeriodicTable()
    for row in rows:
        index = int(row["atom_index_zero_based"])
        atomic_number = row.get("atomic_number", "").strip()
        element = row.get("element", "").strip()
        if not atomic_number:
            if not element:
                raise ValueError(
                    "Typed-atom table must provide atomic_number or element."
                )
            atomic_number = str(periodic_table.GetAtomicNumber(element))
            row["atomic_number"] = atomic_number
        if not element:
            element = periodic_table.GetElementSymbol(int(atomic_number))
            row["element"] = element
        if not row.get("atom_name", "").strip():
            row["atom_name"] = f"{element}{index + 1}"
    return rows


def _molecule_and_equivalence(
    smiles: str, expected_elements: Sequence[str]
) -> tuple[Chem.Mol, list[list[str]]]:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit could not parse endpoint SMILES: {smiles}")
    molecule = Chem.AddHs(molecule)
    elements = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    if list(expected_elements) != elements:
        raise ValueError(
            "Endpoint RDKit atom order differs from the accepted QM/type order: "
            f"expected={list(expected_elements)}, observed={elements}"
        )
    ranks = list(Chem.CanonicalRankAtoms(molecule, breakTies=False))
    grouped: dict[int, list[str]] = {}
    for index, rank in enumerate(ranks):
        grouped.setdefault(int(rank), []).append(f"A{index:03d}")
    groups = [members for members in grouped.values() if len(members) > 1]
    return molecule, sorted(groups, key=lambda values: values[0])


def _bonds(molecule: Chem.Mol) -> list[tuple[int, int]]:
    return sorted(
        (min(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
         max(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        for bond in molecule.GetBonds()
    )


def _adjacency(molecule: Chem.Mol) -> list[list[int]]:
    return [sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors()) for atom in molecule.GetAtoms()]


def _angles(molecule: Chem.Mol) -> list[tuple[int, int, int]]:
    adjacency = _adjacency(molecule)
    values: list[tuple[int, int, int]] = []
    for center, neighbors in enumerate(adjacency):
        for left_index in range(len(neighbors)):
            for right_index in range(left_index + 1, len(neighbors)):
                values.append((neighbors[left_index], center, neighbors[right_index]))
    return sorted(values)


def _propers(molecule: Chem.Mol) -> list[tuple[int, int, int, int]]:
    adjacency = _adjacency(molecule)
    seen: set[tuple[int, int, int, int]] = set()
    for center_left, center_right in _bonds(molecule):
        for left in adjacency[center_left]:
            if left == center_right:
                continue
            for right in adjacency[center_right]:
                if right == center_left or right == left:
                    continue
                quartet = (left, center_left, center_right, right)
                seen.add(min(quartet, tuple(reversed(quartet))))
    return sorted(seen)


def _pairs14(molecule: Chem.Mol) -> list[tuple[int, int]]:
    return sorted({tuple(sorted((quartet[0], quartet[3]))) for quartet in _propers(molecule)})


def _is_hoco_14_pair(
    molecule: Chem.Mol, classes: Sequence[str], left: int, right: int
) -> bool:
    if {classes[left], classes[right]} != {"HO", "OS"}:
        return False
    hydrogen, ether_oxygen = (
        (left, right) if classes[left] == "HO" else (right, left)
    )
    path = tuple(Chem.rdmolops.GetShortestPath(molecule, hydrogen, ether_oxygen))
    if len(path) != 4 or path[0] != hydrogen or path[-1] != ether_oxygen:
        return False
    hydroxyl_oxygen, carbon = path[1], path[2]
    return (
        classes[hydroxyl_oxygen] in {"OH", "OS"}
        and classes[carbon].startswith(("C", "CT", "CO"))
    )


def _aromatic_impropers(molecule: Chem.Mol) -> list[tuple[int, int, int, int]]:
    impropers: list[tuple[int, int, int, int]] = []
    for atom in molecule.GetAtoms():
        neighbors = sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors())
        if atom.GetIsAromatic() and len(neighbors) == 3:
            impropers.append((neighbors[0], neighbors[1], atom.GetIdx(), neighbors[2]))
    return impropers


def _dihedral_radians(coordinates: np.ndarray, quartet: Sequence[int]) -> float:
    p0, p1, p2, p3 = (coordinates[index] for index in quartet)
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def _write_gro_frames(
    path: Path, frames: Sequence[tuple[list[str], np.ndarray]], atom_names: Sequence[str]
) -> None:
    blocks: list[str] = []
    for frame_index, (elements, coordinates) in enumerate(frames):
        if len(elements) != len(atom_names):
            raise ValueError("Trajectory frame atom count differs from typed atom count.")
        centered = coordinates - np.mean(coordinates, axis=0) + 50.0
        lines = [f"CrossParGen QM scan frame t={float(frame_index):.3f}", str(len(elements))]
        for atom_index, (name, xyz) in enumerate(zip(atom_names, centered), start=1):
            lines.append(
                f"{1:5d}{'XEP':<5.5s}{name:>5.5s}{atom_index:5d}"
                f"{xyz[0] / 10.0:8.3f}{xyz[1] / 10.0:8.3f}{xyz[2] / 10.0:8.3f}"
            )
        lines.append(f"{10.0:10.5f}{10.0:10.5f}{10.0:10.5f}")
        blocks.append("\n".join(lines))
    path.write_text("\n".join(blocks) + "\n", encoding="utf-8")


def _format_float(value: float) -> str:
    return f"{value:.10g}"


def write_endpoint_topology(
    *,
    output: Path,
    forcefield_itp: Path,
    ffbonded: Path,
    molecule: Chem.Mol,
    typed_rows: Sequence[dict[str, str]],
    charges: Sequence[float],
    target_classes: Sequence[tuple[str, str, str, str]],
    zero_classes: Sequence[tuple[str, str, str, str]],
    fitted_coefficients: dict[tuple[str, str, str, str], Sequence[float]] | None,
    angle_override_class: tuple[str, str, str],
    angle_override_theta_deg: float,
    angle_override_k_kj_mol_rad2: float,
    proper_occurrence_overrides: dict[tuple[int, int, int, int], Sequence[float]] | None = None,
    periodic_occurrence_overrides: dict[
        tuple[int, int, int, int], Sequence[tuple[float, float, int]]
    ] | None = None,
    omit_zero_target_propers: bool = False,
    filter_hoco_14_pairs: bool = True,
) -> dict[str, Any]:
    classes = [row["gromacs_bonded_class"] for row in typed_rows]
    atom_types = [row["active_type"] for row in typed_rows]
    atom_names = [row["atom_name"] for row in typed_rows]
    bonded_rows = parse_bonded_rows(ffbonded)
    rb_rows = parse_gromacs_rb_rows(ffbonded)
    target = {canonical_quartet(values) for values in target_classes}
    zero = {canonical_quartet(values) for values in zero_classes}
    target_by_central_bond = {
        canonical_central_bond(values): canonical_quartet(values)
        for values in target_classes
    }
    fitted = fitted_coefficients or {}
    occurrence_overrides = proper_occurrence_overrides or {}
    periodic_overrides = periodic_occurrence_overrides or {}
    records: dict[str, list[dict[str, Any]]] = {
        "bonds": [], "angles": [], "pairs": [], "propers": [], "impropers": []
    }
    unresolved: list[dict[str, Any]] = []

    lines = [
        f'#include "{os.path.relpath(forcefield_itp, output.parent)}"',
        "",
        "[ moleculetype ]",
        "; name nrexcl",
        "XEP 3",
        "",
        "[ atoms ]",
        "; nr type resnr residue atom cgnr charge mass",
    ]
    periodic_table = Chem.GetPeriodicTable()
    for index, (row, atom_type, name, charge) in enumerate(
        zip(typed_rows, atom_types, atom_names, charges), start=1
    ):
        atomic_number = int(row["atomic_number"])
        mass = periodic_table.GetAtomicWeight(atomic_number)
        lines.append(
            f"{index:5d} {atom_type:<18s} 1 XEP {name:<5.5s} {index:5d} "
            f"{charge: .10f} {mass:.6f}"
        )

    lines.extend(["", "[ bonds ]", "; ai aj funct b0 kb"])
    for left, right in _bonds(molecule):
        quartet = (classes[left], classes[right])
        selected, candidates = resolve_bonded(quartet, bonded_rows["bondtypes"])
        record = {
            "atom_indices_zero_based": [left, right],
            "classes": " ".join(quartet),
            "candidate_lines": [row.line_number for row in candidates],
        }
        if selected is None or len(selected.parameters) < 2:
            record["status"] = "unresolved"
            unresolved.append(record)
            continue
        b0, kb = selected.parameters[:2]
        record.update({"status": "native_gromacs", "selected_line": selected.line_number,
                       "parameters": [b0, kb]})
        records["bonds"].append(record)
        lines.append(f"{left + 1:5d} {right + 1:5d} 1 {_format_float(b0)} {_format_float(kb)}")

    lines.extend(["", "[ angles ]", "; ai aj ak funct theta k"])
    canonical_override = canonical_types(angle_override_class)
    for left, center, right in _angles(molecule):
        triplet = (classes[left], classes[center], classes[right])
        record = {"atom_indices_zero_based": [left, center, right], "classes": " ".join(triplet)}
        if canonical_types(triplet) == canonical_override:
            theta, force = angle_override_theta_deg, angle_override_k_kj_mol_rad2
            record.update({"status": "accepted_qm_angle_fit", "parameters": [theta, force]})
        else:
            selected, candidates = resolve_bonded(triplet, bonded_rows["angletypes"])
            record["candidate_lines"] = [row.line_number for row in candidates]
            if selected is None or len(selected.parameters) < 2:
                record["status"] = "unresolved"
                unresolved.append(record)
                continue
            theta, force = selected.parameters[:2]
            record.update({"status": "native_gromacs", "selected_line": selected.line_number,
                           "parameters": [theta, force]})
        records["angles"].append(record)
        lines.append(
            f"{left + 1:5d} {center + 1:5d} {right + 1:5d} 1 "
            f"{_format_float(theta)} {_format_float(force)}"
        )

    lines.extend(["", "[ pairs ]", "; ai aj funct"])
    for left, right in _pairs14(molecule):
        if filter_hoco_14_pairs and _is_hoco_14_pair(molecule, classes, left, right):
            records["pairs"].append({
                "atom_indices_zero_based": [left, right],
                "classes": [classes[left], classes[right]],
                "status": "filtered_hoco_14_pair",
                "rule": "HO-OH/OS-C*-OS local path",
            })
            continue
        records["pairs"].append({
            "atom_indices_zero_based": [left, right],
            "classes": [classes[left], classes[right]],
            "status": "included",
        })
        lines.append(f"{left + 1:5d} {right + 1:5d} 1")

    lines.extend(["", "[ dihedrals ]", "; proper RB terms"])
    proper_occurrences: list[dict[str, Any]] = []
    for quartet in _propers(molecule):
        class_tuple = tuple(classes[index] for index in quartet)
        canonical = canonical_quartet(class_tuple)
        record = {
            "atom_indices_zero_based": list(quartet),
            "classes": " ".join(class_tuple),
            "canonical_classes": " ".join(canonical),
        }
        fit_group: tuple[str, str, str, str] | None = None
        atom_key = min(tuple(quartet), tuple(reversed(quartet)))
        if atom_key in periodic_overrides:
            terms = [
                (float(phase), float(force), int(multiplicity))
                for phase, force, multiplicity in periodic_overrides[atom_key]
            ]
            record.update({
                "status": "qm_fitted_effective_central_bond_periodic",
                "periodic_terms": [
                    {
                        "phase_degrees": phase,
                        "force_constant_kj_mol": force,
                        "multiplicity": multiplicity,
                    }
                    for phase, force, multiplicity in terms
                ],
            })
            records["propers"].append(record)
            proper_occurrences.append(record)
            for phase, force, multiplicity in terms:
                lines.append(
                    f"{quartet[0] + 1:5d} {quartet[1] + 1:5d} "
                    f"{quartet[2] + 1:5d} {quartet[3] + 1:5d} 9 "
                    f"{_format_float(phase)} {_format_float(force)} {multiplicity:d}"
                )
            continue
        if atom_key in occurrence_overrides:
            coefficients = tuple(float(value) for value in occurrence_overrides[atom_key])
            status = "audited_occurrence_override"
        elif omit_zero_target_propers and (canonical in target or canonical in zero):
            fit_group = (
                canonical
                if canonical in target
                else target_by_central_bond.get(canonical_central_bond(class_tuple))
            )
            record.update({
                "status": "covered_by_effective_central_bond_model_no_direct_term",
                "fit_group": " ".join(fit_group) if fit_group is not None else None,
            })
            records["propers"].append(record)
            proper_occurrences.append(record)
            continue
        elif canonical in target:
            coefficients = tuple(float(value) for value in fitted.get(canonical, (0.0,) * 6))
            status = "qm_fitted_target" if canonical in fitted else "zero_before_qm_fit"
            fit_group = canonical
        elif canonical in zero:
            fit_group = target_by_central_bond.get(canonical_central_bond(class_tuple))
            if fit_group is not None:
                coefficients = tuple(
                    float(value) for value in fitted.get(fit_group, (0.0,) * 6)
                )
                status = (
                    "qm_fitted_shared_central_bond_support"
                    if fit_group in fitted else "zero_before_shared_central_bond_fit"
                )
            else:
                coefficients = (0.0,) * 6
                status = "explicit_zero_supporting_missing_class"
        else:
            selected, candidates = resolve_gromacs_rb(class_tuple, rb_rows)
            record["candidate_lines"] = [row.line_number for row in candidates]
            if selected is None:
                record["status"] = "unresolved"
                unresolved.append(record)
                continue
            coefficients = selected.coefficients
            status = "native_gromacs_rb"
            record["selected_line"] = selected.line_number
        record.update({"status": status, "coefficients_kj_mol": list(coefficients)})
        if fit_group is not None:
            record["fit_group"] = " ".join(fit_group)
        records["propers"].append(record)
        proper_occurrences.append(record)
        lines.append(
            f"{quartet[0] + 1:5d} {quartet[1] + 1:5d} {quartet[2] + 1:5d} "
            f"{quartet[3] + 1:5d} 3 " + " ".join(_format_float(value) for value in coefficients)
        )

    lines.append("; graph-driven aromatic planarity impropers")
    for quartet in _aromatic_impropers(molecule):
        record = {
            "atom_indices_zero_based": list(quartet),
            "status": "native_gromacs_parameter_generated_assignment",
            "macro_equivalent": "improper_Z_CA_X_Y",
            "parameters": [180.0, 4.6024, 2],
        }
        records["impropers"].append(record)
        lines.append(
            f"{quartet[0] + 1:5d} {quartet[1] + 1:5d} {quartet[2] + 1:5d} "
            f"{quartet[3] + 1:5d} 1 180.0 4.6024 2"
        )

    lines.extend(["", "[ system ]", "CrossParGen reacted endpoint QM/MM torsion fit", "",
                  "[ molecules ]", "XEP 1", ""])
    output.write_text("\n".join(lines), encoding="utf-8")
    return {
        "output": str(output),
        "records": records,
        "proper_occurrences": proper_occurrences,
        "unresolved": unresolved,
        "accepted": not unresolved,
    }


def _write_mdp(path: Path) -> None:
    path.write_text(
        """integrator = md
nsteps = 0
dt = 0.001
pbc = xyz
cutoff-scheme = Verlet
nstlist = 10
rlist = 4.5
coulombtype = Cut-off
rcoulomb = 4.5
vdwtype = Cut-off
rvdw = 4.5
constraints = none
comm-mode = none
continuation = yes
nstcalcenergy = 1
nstenergy = 1
nstxout = 0
nstvout = 0
nstfout = 0
nstlog = 0
gen-vel = no
""",
        encoding="utf-8",
    )


def _write_em_mdp(
    path: Path, *, integrator: str, emtol: float, nsteps: int
) -> None:
    path.write_text(
        f"""integrator = {integrator}
emtol = {emtol:.10g}
emstep = 0.001
nsteps = {nsteps}
pbc = xyz
cutoff-scheme = Verlet
nstlist = 10
rlist = 4.5
coulombtype = Cut-off
rcoulomb = 4.5
vdwtype = Cut-off
rvdw = 4.5
constraints = none
comm-mode = none
nstcalcenergy = 1
nstenergy = 1
nstxout = 0
nstvout = 0
nstfout = 0
nstlog = 100
""",
        encoding="utf-8",
    )


def _write_restrained_topology(
    *, source: Path, output: Path, quartet_zero_based: Sequence[int],
    target_degrees: float, force_constant: float
) -> None:
    lines = source.read_text(encoding="utf-8").splitlines()
    include_pattern = re.compile(r'^\s*#include\s+"([^"]+)"')
    relocated: list[str] = []
    for line in lines:
        match = include_pattern.match(line)
        if match is None or Path(match.group(1)).is_absolute():
            relocated.append(line)
            continue
        include_source = (source.parent / match.group(1)).resolve()
        include_target = os.path.relpath(include_source, output.parent)
        relocated.append(f'#include "{include_target}"')
    lines = relocated
    insertion = next(
        (index for index, line in enumerate(lines) if line.strip().lower() == "[ system ]"),
        None,
    )
    if insertion is None:
        raise ValueError(f"Topology has no [ system ] directive: {source}")
    atom_indices = [int(value) + 1 for value in quartet_zero_based]
    section = [
        "",
        "[ dihedral_restraints ]",
        "; ai aj ak al type phi0 dphi kfac",
        (
            f"{atom_indices[0]:5d} {atom_indices[1]:5d} {atom_indices[2]:5d} "
            f"{atom_indices[3]:5d} 1 {target_degrees:.10f} 0.0 {force_constant:.10g}"
        ),
        "",
    ]
    output.write_text("\n".join(lines[:insertion] + section + lines[insertion:]) + "\n",
                      encoding="utf-8")


def _read_single_gro_coordinates(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {path}")
    atom_count = int(lines[1].strip())
    atom_lines = lines[2 : 2 + atom_count]
    if len(atom_lines) != atom_count:
        raise ValueError(f"Truncated GRO atom block: {path}")
    names: list[str] = []
    coordinates: list[list[float]] = []
    for line in atom_lines:
        names.append(line[10:15].strip())
        coordinates.append([
            float(line[20:28]) * 10.0,
            float(line[28:36]) * 10.0,
            float(line[36:44]) * 10.0,
        ])
    return names, np.asarray(coordinates, dtype=float)


def _circular_delta_degrees(value: float, reference: float) -> float:
    return float((value - reference + 180.0) % 360.0 - 180.0)


def _parse_em_convergence(log_path: Path, *, expected_emtol: float) -> dict[str, Any]:
    text = log_path.read_text(encoding="utf-8", errors="ignore") if log_path.is_file() else ""
    force_matches = re.findall(
        r"Maximum force\s*=\s*([-+0-9.eE]+)", text
    )
    maximum_force = float(force_matches[-1]) if force_matches else None
    converged = "converged to Fmax <" in text
    return {
        "log": str(log_path),
        "reported_converged": converged,
        "maximum_force_kj_mol_nm": maximum_force,
        "expected_emtol_kj_mol_nm": expected_emtol,
        "accepted": (
            converged and maximum_force is not None and maximum_force < expected_emtol
        ),
    }


def _grompp_warning_gate(command: dict[str, Any], *, allow_bfgs_cutoff: bool) -> dict[str, Any]:
    text = f"{command.get('stdout_tail', '')}\n{command.get('stderr_tail', '')}"
    warning_count = len(re.findall(r"WARNING\s+\d+\s+\[", text))
    expected_text = "For efficient BFGS minimization, use switch/shift/pme instead of cut-off."
    accepted = warning_count == 0 or (
        allow_bfgs_cutoff and warning_count == 1 and expected_text in text
    )
    return {
        "warning_count": warning_count,
        "allowed_warning": expected_text if allow_bfgs_cutoff else None,
        "accepted": accepted,
    }


def _relax_scan_frame(
    *, work_dir: Path, gmx: str, topology: Path, mdp: Path,
    scan_name: str, frame_index: int, frame: tuple[list[str], np.ndarray],
    atom_names: Sequence[str], quartet_zero_based: Sequence[int],
    restraint_force_constant: float, expected_emtol: float,
    relax_integrator: str, max_restraint_deviation_degrees: float,
) -> tuple[int, tuple[list[str], np.ndarray] | None, dict[str, Any]]:
    stem = f"{scan_name}_frame_{frame_index:03d}"
    frame_gro = work_dir / f"{stem}_input.gro"
    restrained_topology = work_dir / f"{stem}_restrained.top"
    _write_gro_frames(frame_gro, [frame], atom_names)
    _, input_coordinates = _read_single_gro_coordinates(frame_gro)
    target_degrees = math.degrees(
        _dihedral_radians(input_coordinates, quartet_zero_based)
    )
    _write_restrained_topology(
        source=topology, output=restrained_topology,
        quartet_zero_based=quartet_zero_based, target_degrees=target_degrees,
        force_constant=restraint_force_constant,
    )
    tpr = work_dir / f"{stem}.tpr"
    deffnm = work_dir / f"{stem}_em"
    commands = [
        _run(
            [gmx, "grompp", "-f", str(mdp), "-c", str(frame_gro),
             "-p", str(restrained_topology), "-o", str(tpr), "-maxwarn",
             "1" if relax_integrator == "l-bfgs" else "0"],
            cwd=work_dir,
        )
    ]
    warning_gate = _grompp_warning_gate(
        commands[-1], allow_bfgs_cutoff=relax_integrator == "l-bfgs"
    )
    if commands[-1]["returncode"] != 0 or not warning_gate["accepted"]:
        return frame_index, None, {
            "scan": scan_name, "frame_index": frame_index,
            "target_degrees": target_degrees, "commands": commands,
            "grompp_warning_gate": warning_gate,
            "accepted": False, "reason": "grompp_failed_or_unapproved_warning",
        }
    commands.append(
        _run(
            [gmx, "mdrun", "-s", str(tpr), "-deffnm", str(deffnm),
             "-ntmpi", "1", "-ntomp", "1"],
            cwd=work_dir,
        )
    )
    output_gro = Path(f"{deffnm}.gro")
    if commands[-1]["returncode"] != 0 or not output_gro.is_file():
        return frame_index, None, {
            "scan": scan_name, "frame_index": frame_index,
            "target_degrees": target_degrees, "commands": commands,
            "accepted": False, "reason": "mdrun_failed",
        }
    _, coordinates = _read_single_gro_coordinates(output_gro)
    em_convergence = _parse_em_convergence(
        Path(f"{deffnm}.log"), expected_emtol=expected_emtol
    )
    observed_degrees = math.degrees(_dihedral_radians(coordinates, quartet_zero_based))
    deviation = _circular_delta_degrees(observed_degrees, target_degrees)
    accepted = (
        abs(deviation) <= max_restraint_deviation_degrees
        and em_convergence["accepted"]
    )
    record = {
        "scan": scan_name,
        "frame_index": frame_index,
        "target_degrees": target_degrees,
        "observed_degrees": observed_degrees,
        "absolute_deviation_degrees": abs(deviation),
        "maximum_allowed_deviation_degrees": max_restraint_deviation_degrees,
        "input_gro": str(frame_gro),
        "restrained_topology": str(restrained_topology),
        "output_gro": str(output_gro),
        "grompp_warning_gate": warning_gate,
        "em_convergence": em_convergence,
        "commands": commands,
        "accepted": accepted,
        "reason": (
            "accepted" if accepted
            else "em_not_converged" if not em_convergence["accepted"]
            else "restraint_deviation_above_configured_limit"
        ),
    }
    return frame_index, (frame[0], coordinates), record


def constrained_relax_scans(
    *, work_dir: Path, gmx: str, topology: Path,
    scans: Sequence[dict[str, Any]], atom_names: Sequence[str],
    restraint_force_constant: float, emtol: float, nsteps: int, workers: int,
    prefix: str, relax_integrator: str, max_restraint_deviation_degrees: float,
) -> tuple[list[list[tuple[list[str], np.ndarray]]], list[dict[str, Any]], list[dict[str, Any]]]:
    relax_dir = work_dir / f"{prefix}_restrained_relaxation"
    relax_dir.mkdir(parents=True, exist_ok=True)
    mdp = relax_dir / "restrained_em.mdp"
    _write_em_mdp(mdp, integrator=relax_integrator, emtol=emtol, nsteps=nsteps)
    relaxed_by_scan: list[list[tuple[list[str], np.ndarray]]] = []
    relaxed_scans: list[dict[str, Any]] = []
    records: list[dict[str, Any]] = []
    for scan in scans:
        frames = list(scan["frames"])
        quartet = tuple(int(value) for value in scan["quartet_zero_based"])
        results: list[tuple[int, tuple[list[str], np.ndarray] | None, dict[str, Any]]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as executor:
            futures = [
                executor.submit(
                    _relax_scan_frame,
                    work_dir=relax_dir, gmx=gmx, topology=topology, mdp=mdp,
                    scan_name=str(scan["name"]), frame_index=index, frame=frame,
                    atom_names=atom_names, quartet_zero_based=quartet,
                    restraint_force_constant=restraint_force_constant,
                    expected_emtol=emtol,
                    relax_integrator=relax_integrator,
                    max_restraint_deviation_degrees=max_restraint_deviation_degrees,
                )
                for index, frame in enumerate(frames)
            ]
            for future in concurrent.futures.as_completed(futures):
                results.append(future.result())
        results.sort(key=lambda value: value[0])
        records.extend(result[2] for result in results)
        if any(result[1] is None or not result[2]["accepted"] for result in results):
            raise RuntimeError(f"Constrained GROMACS relaxation failed for {scan['name']}.")
        relaxed_frames = [result[1] for result in results if result[1] is not None]
        trajectory = relax_dir / f"{scan['name']}_relaxed.gro"
        _write_gro_frames(trajectory, relaxed_frames, atom_names)
        relaxed_by_scan.append(relaxed_frames)
        relaxed_scans.append({"name": scan["name"], "gro": trajectory})
    summary = [{
        "scan": scan["name"],
        "frame_count": sum(record["scan"] == scan["name"] for record in records),
        "max_abs_restraint_deviation_degrees": max(
            record["absolute_deviation_degrees"] for record in records
            if record["scan"] == scan["name"]
        ),
    } for scan in scans]
    return relaxed_by_scan, relaxed_scans, records + [{"summary": summary}]


def _run(command: Sequence[str], *, cwd: Path, stdin: str | None = None) -> dict[str, Any]:
    process = subprocess.run(
        list(command), cwd=cwd, input=stdin, text=True, capture_output=True, check=False
    )
    return {
        "command": list(command),
        "returncode": process.returncode,
        "stdout_tail": process.stdout[-4000:],
        "stderr_tail": process.stderr[-4000:],
    }


def _read_xvg(path: Path) -> np.ndarray:
    values = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "@")):
            continue
        fields = stripped.split()
        values.append(float(fields[1]))
    return np.asarray(values, dtype=float)


def rerun_profiles(
    *, work_dir: Path, gmx: str, topology: Path, reference_gro: Path,
    scans: Sequence[dict[str, Any]], prefix: str
) -> tuple[list[np.ndarray], list[dict[str, Any]]]:
    mdp = work_dir / "rerun.mdp"
    _write_mdp(mdp)
    tpr = work_dir / f"{prefix}.tpr"
    commands = [
        _run([gmx, "grompp", "-f", str(mdp), "-c", str(reference_gro), "-p", str(topology),
              "-o", str(tpr), "-maxwarn", "0"], cwd=work_dir)
    ]
    if commands[-1]["returncode"] != 0:
        raise RuntimeError(f"grompp failed: {commands[-1]['stderr_tail']}")
    profiles: list[np.ndarray] = []
    for scan in scans:
        name = str(scan["name"])
        deffnm = work_dir / f"{prefix}_{name}"
        run = _run(
            [gmx, "mdrun", "-s", str(tpr), "-rerun", str(scan["gro"]),
             "-deffnm", str(deffnm), "-ntmpi", "1", "-ntomp", "1"], cwd=work_dir
        )
        commands.append(run)
        if run["returncode"] != 0:
            raise RuntimeError(f"mdrun -rerun failed for {name}: {run['stderr_tail']}")
        xvg = work_dir / f"{prefix}_{name}_potential.xvg"
        energy = _run(
            [gmx, "energy", "-f", f"{deffnm}.edr", "-o", str(xvg)],
            cwd=work_dir, stdin="Potential\n0\n"
        )
        commands.append(energy)
        if energy["returncode"] != 0:
            raise RuntimeError(f"gmx energy failed for {name}: {energy['stderr_tail']}")
        profiles.append(_read_xvg(xvg))
    return profiles, commands


def _design_matrix(
    *, frames_by_scan: Sequence[Sequence[tuple[list[str], np.ndarray]]],
    proper_occurrences: Sequence[dict[str, Any]], target_classes: Sequence[tuple[str, str, str, str]]
) -> tuple[np.ndarray, list[str]]:
    canonicals = [canonical_quartet(values) for values in target_classes]
    columns = [f"{' '.join(values)}:C{power}" for values in canonicals for power in range(1, 5)]
    rows: list[list[float]] = []
    for frames in frames_by_scan:
        for _, coordinates in frames:
            features: list[float] = []
            for target in canonicals:
                matching = [
                    row for row in proper_occurrences
                    if tuple(row.get("fit_group", "").split()) == target
                ]
                for power in range(1, 5):
                    value = 0.0
                    for occurrence in matching:
                        phi = _dihedral_radians(coordinates, occurrence["atom_indices_zero_based"])
                        value += math.cos(phi - math.pi) ** power
                    features.append(value)
            rows.append(features)
    return np.asarray(rows, dtype=float), columns


def _fit_coefficients(
    *, qm_profiles: Sequence[np.ndarray], base_profiles: Sequence[np.ndarray],
    design: np.ndarray, target_classes: Sequence[tuple[str, str, str, str]],
    ridge: float, weight_temperature_k: float
) -> tuple[dict[tuple[str, str, str, str], tuple[float, ...]], dict[str, Any]]:
    counts = [len(values) for values in qm_profiles]
    if counts != [len(values) for values in base_profiles]:
        raise ValueError("QM and GROMACS profile lengths differ.")
    y_parts: list[np.ndarray] = []
    weights: list[np.ndarray] = []
    intercept = np.zeros((sum(counts), len(counts)), dtype=float)
    cursor = 0
    for scan_index, (qm, base) in enumerate(zip(qm_profiles, base_profiles)):
        qm_rel = qm - np.min(qm)
        base_rel = base - np.min(base)
        y_parts.append(qm_rel - base_rel)
        weights.append(np.exp(-qm_rel / (R_KJ_MOL_K * weight_temperature_k)))
        intercept[cursor : cursor + len(qm), scan_index] = 1.0
        cursor += len(qm)
    y = np.concatenate(y_parts)
    w = np.sqrt(np.concatenate(weights))
    matrix = np.hstack([design, intercept])
    weighted_matrix = matrix * w[:, None]
    weighted_y = y * w
    penalty = np.zeros((design.shape[1], matrix.shape[1]), dtype=float)
    penalty[:, : design.shape[1]] = np.eye(design.shape[1]) * math.sqrt(ridge)
    augmented_matrix = np.vstack([weighted_matrix, penalty])
    augmented_y = np.concatenate([weighted_y, np.zeros(design.shape[1])])
    solution, residuals, rank, singular = np.linalg.lstsq(augmented_matrix, augmented_y, rcond=None)
    coefficients: dict[tuple[str, str, str, str], tuple[float, ...]] = {}
    for class_index, classes in enumerate(target_classes):
        canonical = canonical_quartet(classes)
        c1, c2, c3, c4 = solution[class_index * 4 : class_index * 4 + 4]
        c0 = -(c1 + c2 + c3 + c4)
        coefficients[canonical] = (float(c0), float(c1), float(c2), float(c3), float(c4), 0.0)
    return coefficients, {
        "ridge_penalty": ridge,
        "weight_temperature_k": weight_temperature_k,
        "weighted_design_rank": int(rank),
        "weighted_design_column_count": int(matrix.shape[1]),
        "singular_values": singular.tolist(),
        "raw_lstsq_residuals": residuals.tolist(),
    }


def _add_rb_coefficients(
    current: dict[tuple[str, str, str, str], tuple[float, ...]],
    correction: dict[tuple[str, str, str, str], tuple[float, ...]],
    *, damping: float,
) -> dict[tuple[str, str, str, str], tuple[float, ...]]:
    if not 0.0 < damping <= 1.0:
        raise ValueError("RB correction damping must be in (0, 1].")
    if current.keys() != correction.keys():
        raise ValueError("Current and correction RB class sets differ.")
    return {
        classes: tuple(
            float(old + damping * delta)
            for old, delta in zip(current[classes], correction[classes])
        )
        for classes in current
    }


def _profile_metrics(qm: np.ndarray, mm: np.ndarray) -> dict[str, float]:
    qm_rel = qm - np.min(qm)
    mm_rel = mm - np.min(mm)
    residual = mm_rel - qm_rel
    denominator = float(np.sum((qm_rel - np.mean(qm_rel)) ** 2))
    return {
        "r_squared": float(1.0 - np.sum(residual**2) / denominator),
        "rmse_kj_mol": float(np.sqrt(np.mean(residual**2))),
        "max_abs_residual_kj_mol": float(np.max(np.abs(residual))),
        "qm_range_kj_mol": float(np.max(qm_rel)),
        "mm_range_kj_mol": float(np.max(mm_rel)),
    }


def run_fit(
    *, endpoint_smiles: str, endpoint_xyz: Path, endpoint_resp_output: Path,
    typed_atoms: Path, forcefield_itp: Path, ffbonded: Path,
    scan_specs: Sequence[tuple[str, Path, Path]], target_classes: Sequence[tuple[str, str, str, str]],
    zero_classes: Sequence[tuple[str, str, str, str]], angle_fit_audit: Path,
    work_dir: Path, gmx: str, ridge: float, weight_temperature_k: float,
    scan_quartets: dict[str, tuple[int, int, int, int]] | None,
    relax_scans: bool, relax_workers: int, restraint_force_constant: float,
    relax_emtol: float, relax_nsteps: int, relax_integrator: str,
    max_restraint_deviation_degrees: float,
    fit_iterations: int, correction_damping: float, retain_hoco_14_pair: bool,
    out_json: Path
) -> dict[str, Any]:
    endpoint_xyz = endpoint_xyz.resolve()
    endpoint_resp_output = endpoint_resp_output.resolve()
    typed_atoms = typed_atoms.resolve()
    forcefield_itp = forcefield_itp.resolve()
    ffbonded = ffbonded.resolve()
    angle_fit_audit = angle_fit_audit.resolve()
    scan_specs = [
        (name, allxyz.resolve(), energy_dat.resolve())
        for name, allxyz, energy_dat in scan_specs
    ]
    work_dir = work_dir.resolve()
    out_json = out_json.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    if fit_iterations < 1:
        raise ValueError("fit_iterations must be at least 1.")
    typed = _read_typed_atoms(typed_atoms)
    reference_frames = _read_xyz_frames(endpoint_xyz)
    if len(reference_frames) != 1:
        raise ValueError("Endpoint reference XYZ must contain one frame.")
    reference_elements = reference_frames[0][0]
    molecule, equivalence_groups = _molecule_and_equivalence(endpoint_smiles, reference_elements)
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
    angle_theta = float(angle_audit["equilibrium_angle_degrees"])
    angle_force = float(angle_audit["force_constant_kj_mol_rad2"])

    frames_by_scan: list[list[tuple[list[str], np.ndarray]]] = []
    qm_profiles: list[np.ndarray] = []
    scans: list[dict[str, Any]] = []
    atom_names = [row["atom_name"] for row in typed]
    for name, allxyz, energy_dat in scan_specs:
        frames = _read_xyz_frames(allxyz)
        energies = np.asarray(_read_energies(energy_dat), dtype=float) * HARTREE_TO_KJ_MOL
        if len(frames) != len(energies):
            raise ValueError(f"Frame/energy count differs for {name}.")
        gro = work_dir / f"{name}.gro"
        _write_gro_frames(gro, frames, atom_names)
        frames_by_scan.append(frames)
        qm_profiles.append(energies)
        scan: dict[str, Any] = {"name": name, "gro": gro, "frames": frames}
        if scan_quartets is not None:
            if name not in scan_quartets:
                raise ValueError(f"No scan quartet was supplied for {name}.")
            scan["quartet_zero_based"] = scan_quartets[name]
        scans.append(scan)
    reference_gro = work_dir / "endpoint_reference.gro"
    _write_gro_frames(reference_gro, reference_frames, atom_names)

    base_topology = work_dir / "endpoint_base.top"
    base_topology_audit = write_endpoint_topology(
        output=base_topology, forcefield_itp=forcefield_itp, ffbonded=ffbonded,
        molecule=molecule, typed_rows=typed, charges=charges,
        target_classes=target_classes, zero_classes=zero_classes,
        fitted_coefficients=None, angle_override_class=angle_class,
        angle_override_theta_deg=angle_theta, angle_override_k_kj_mol_rad2=angle_force,
        filter_hoco_14_pairs=not retain_hoco_14_pair,
    )
    if not base_topology_audit["accepted"]:
        audit = {
            "created_at": utc_timestamp(), "phase": "gromacs_qm_torsion_fit",
            "accepted": False, "reason": "base_topology_has_unresolved_terms",
            "base_topology_audit": base_topology_audit,
        }
        write_json(out_json, audit)
        return audit

    relaxation_audit: dict[str, Any] = {"enabled": relax_scans}
    fit_frames_by_scan = frames_by_scan
    fit_scans = scans
    if relax_scans:
        fit_frames_by_scan, fit_scans, base_relaxation_records = constrained_relax_scans(
            work_dir=work_dir, gmx=gmx, topology=base_topology, scans=scans,
            atom_names=atom_names, restraint_force_constant=restraint_force_constant,
            emtol=relax_emtol, nsteps=relax_nsteps, workers=relax_workers,
            prefix="base", relax_integrator=relax_integrator,
            max_restraint_deviation_degrees=max_restraint_deviation_degrees,
        )
        relaxation_audit["base"] = base_relaxation_records
    base_profiles, base_commands = rerun_profiles(
        work_dir=work_dir, gmx=gmx, topology=base_topology,
        reference_gro=reference_gro, scans=fit_scans, prefix="base"
    )
    design, design_columns = _design_matrix(
        frames_by_scan=fit_frames_by_scan,
        proper_occurrences=base_topology_audit["proper_occurrences"],
        target_classes=target_classes,
    )
    coefficients, fit_audit = _fit_coefficients(
        qm_profiles=qm_profiles, base_profiles=base_profiles, design=design,
        target_classes=target_classes, ridge=ridge,
        weight_temperature_k=weight_temperature_k,
    )

    iteration_audits: list[dict[str, Any]] = []
    all_fitted_commands: list[dict[str, Any]] = []
    rank_audits = [fit_audit]
    fitted_topology = work_dir / "endpoint_fitted_iteration_001.top"
    fitted_topology_audit: dict[str, Any] = {}
    fitted_profiles: list[np.ndarray] = []
    metrics: list[dict[str, Any]] = []
    for iteration_index in range(1, fit_iterations + 1):
        fitted_topology = work_dir / f"endpoint_fitted_iteration_{iteration_index:03d}.top"
        fitted_topology_audit = write_endpoint_topology(
            output=fitted_topology, forcefield_itp=forcefield_itp, ffbonded=ffbonded,
            molecule=molecule, typed_rows=typed, charges=charges,
            target_classes=target_classes, zero_classes=zero_classes,
            fitted_coefficients=coefficients, angle_override_class=angle_class,
            angle_override_theta_deg=angle_theta, angle_override_k_kj_mol_rad2=angle_force,
            filter_hoco_14_pairs=not retain_hoco_14_pair,
        )
        validation_frames = fit_frames_by_scan
        validation_scans = fit_scans
        prefix = f"fitted_iteration_{iteration_index:03d}"
        if relax_scans:
            validation_frames, validation_scans, fitted_relaxation_records = constrained_relax_scans(
                work_dir=work_dir, gmx=gmx, topology=fitted_topology, scans=scans,
                atom_names=atom_names, restraint_force_constant=restraint_force_constant,
                emtol=relax_emtol, nsteps=relax_nsteps, workers=relax_workers,
                prefix=prefix, relax_integrator=relax_integrator,
                max_restraint_deviation_degrees=max_restraint_deviation_degrees,
            )
            relaxation_audit[prefix] = fitted_relaxation_records
        fitted_profiles, iteration_commands = rerun_profiles(
            work_dir=work_dir, gmx=gmx, topology=fitted_topology,
            reference_gro=reference_gro, scans=validation_scans, prefix=prefix,
        )
        all_fitted_commands.extend(iteration_commands)
        metrics = [
            {"scan": scan["name"], **_profile_metrics(qm, mm)}
            for scan, qm, mm in zip(scans, qm_profiles, fitted_profiles)
        ]
        iteration_record: dict[str, Any] = {
            "iteration": iteration_index,
            "topology": str(fitted_topology),
            "coefficients_kj_mol": {
                " ".join(classes): list(values) for classes, values in coefficients.items()
            },
            "profile_metrics": metrics,
        }
        if iteration_index < fit_iterations:
            correction_design, _ = _design_matrix(
                frames_by_scan=validation_frames,
                proper_occurrences=base_topology_audit["proper_occurrences"],
                target_classes=target_classes,
            )
            correction, correction_audit = _fit_coefficients(
                qm_profiles=qm_profiles, base_profiles=fitted_profiles,
                design=correction_design, target_classes=target_classes,
                ridge=ridge, weight_temperature_k=weight_temperature_k,
            )
            rank_audits.append(correction_audit)
            iteration_record["correction_kj_mol"] = {
                " ".join(classes): list(values) for classes, values in correction.items()
            }
            iteration_record["correction_fit"] = correction_audit
            coefficients = _add_rb_coefficients(
                coefficients, correction, damping=correction_damping
            )
        iteration_audits.append(iteration_record)
    coefficient_max = max(abs(value) for values in coefficients.values() for value in values)
    checks = {
        "endpoint_resp_net_charge_plus_one": abs(sum(charges) - 1.0) < 1.0e-8,
        "endpoint_resp_equivalence_constraints": charge_audit["post_max_abs_constraint_residual"] < 1.0e-8,
        "base_topology_complete": base_topology_audit["accepted"],
        "fitted_topology_complete": fitted_topology_audit["accepted"],
        "design_full_rank": all(
            row["weighted_design_rank"] == row["weighted_design_column_count"]
            for row in rank_audits
        ),
        "coefficient_abs_max_le_100_kj_mol": coefficient_max <= 100.0,
        "all_r_squared_at_least_0_9": all(row["r_squared"] >= 0.9 for row in metrics),
        "all_rmse_le_2_5_kj_mol": all(row["rmse_kj_mol"] <= 2.5 for row in metrics),
        "all_max_abs_residual_le_6_kj_mol": all(row["max_abs_residual_kj_mol"] <= 6.0 for row in metrics),
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "gromacs_native_background_qm_torsion_fit",
        "endpoint_smiles": endpoint_smiles,
        "endpoint_xyz": str(endpoint_xyz),
        "endpoint_resp_output": str(endpoint_resp_output),
        "typed_atoms": str(typed_atoms),
        "forcefield_itp": str(forcefield_itp),
        "ffbonded": str(ffbonded),
        "charge_equivalence_groups": equivalence_groups,
        "charge_projection": charge_audit,
        "angle_fit_audit": str(angle_fit_audit),
        "target_class_tuples": [" ".join(values) for values in target_classes],
        "zero_support_class_tuples": [" ".join(values) for values in zero_classes],
        "design_columns": design_columns,
        "fit": fit_audit,
        "fit_iterations": iteration_audits,
        "correction_damping": correction_damping,
        "pair_policy": (
            "standard_opls_hoco_pair_retained"
            if retain_hoco_14_pair else "filtered_hoco_pair_diagnostic"
        ),
        "constrained_mm_relaxation": relaxation_audit,
        "target_rb_coefficients_kj_mol": {
            " ".join(classes): list(values) for classes, values in coefficients.items()
        },
        "coefficient_abs_max_kj_mol": coefficient_max,
        "profile_metrics": metrics,
        "base_topology_audit": base_topology_audit,
        "fitted_topology_audit": fitted_topology_audit,
        "commands": {"base": base_commands, "fitted": all_fitted_commands},
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": (
            "Candidate only. The fit subtracts a GROMACS-native bonded/nonbonded "
            "background from accepted relaxed QM scans and revalidates the fitted "
            "topology with GROMACS mdrun -rerun. Production installation is separate."
        ),
    }
    write_json(out_json, audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit missing RB torsions against accepted QM scans over a native GROMACS background."
    )
    parser.add_argument("--endpoint-smiles", required=True)
    parser.add_argument("--endpoint-xyz", type=Path, required=True)
    parser.add_argument("--endpoint-resp-output", type=Path, required=True)
    parser.add_argument("--typed-atoms", type=Path, required=True)
    parser.add_argument("--forcefield-itp", type=Path, required=True)
    parser.add_argument("--ffbonded", type=Path, required=True)
    parser.add_argument("--scan", nargs=3, action="append", metavar=("NAME", "ALLXYZ", "ENERGY_DAT"), required=True)
    parser.add_argument("--target-class-tuple", nargs=4, action="append", required=True)
    parser.add_argument("--zero-class-tuple", nargs=4, action="append", default=[])
    parser.add_argument("--angle-fit-audit", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--ridge", type=float, default=1.0e-3)
    parser.add_argument("--weight-temperature-k", type=float, default=2000.0)
    parser.add_argument("--scan-quartet", nargs=5, action="append",
                        metavar=("NAME", "AI", "AJ", "AK", "AL"))
    parser.add_argument("--relax-scans", action="store_true")
    parser.add_argument("--relax-workers", type=int, default=8)
    parser.add_argument("--restraint-force-constant", type=float, default=5000.0)
    parser.add_argument("--relax-emtol", type=float, default=10.0)
    parser.add_argument("--relax-nsteps", type=int, default=20000)
    parser.add_argument("--relax-integrator", choices=("steep", "l-bfgs"), default="steep")
    parser.add_argument("--max-restraint-deviation-degrees", type=float, default=2.0)
    parser.add_argument("--fit-iterations", type=int, default=1)
    parser.add_argument("--correction-damping", type=float, default=1.0)
    parser.add_argument("--retain-hoco-14-pair", action="store_true")
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = run_fit(
        endpoint_smiles=args.endpoint_smiles,
        endpoint_xyz=args.endpoint_xyz,
        endpoint_resp_output=args.endpoint_resp_output,
        typed_atoms=args.typed_atoms,
        forcefield_itp=args.forcefield_itp,
        ffbonded=args.ffbonded,
        scan_specs=[(name, Path(allxyz), Path(energy)) for name, allxyz, energy in args.scan],
        target_classes=[tuple(values) for values in args.target_class_tuple],
        zero_classes=[tuple(values) for values in args.zero_class_tuple],
        angle_fit_audit=args.angle_fit_audit,
        work_dir=args.work_dir,
        gmx=args.gmx,
        ridge=args.ridge,
        weight_temperature_k=args.weight_temperature_k,
        scan_quartets={
            values[0]: tuple(int(value) for value in values[1:])
            for values in (args.scan_quartet or [])
        } if args.scan_quartet else None,
        relax_scans=args.relax_scans,
        relax_workers=args.relax_workers,
        restraint_force_constant=args.restraint_force_constant,
        relax_emtol=args.relax_emtol,
        relax_nsteps=args.relax_nsteps,
        relax_integrator=args.relax_integrator,
        max_restraint_deviation_degrees=args.max_restraint_deviation_degrees,
        fit_iterations=args.fit_iterations,
        correction_damping=args.correction_damping,
        retain_hoco_14_pair=args.retain_hoco_14_pair,
        out_json=args.out_json,
    )
    print(json.dumps({"accepted": audit.get("accepted"), "audit": str(args.out_json)}))
    return 0 if audit.get("accepted") else 2


if __name__ == "__main__":
    raise SystemExit(main())
