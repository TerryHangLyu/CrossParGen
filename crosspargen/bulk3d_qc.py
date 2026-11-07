from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import math
from typing import Any, Iterable

import numpy as np

from .audit import read_json, utc_timestamp, write_json
from .bulk3d_pair_rules import bulk3d_pair_contract


def _coefficient_of_variation(values: Iterable[int]) -> float:
    array = np.asarray(list(values), dtype=float)
    mean = float(array.mean()) if array.size else 0.0
    if mean <= 0.0:
        return math.inf
    return float(array.std(ddof=0) / mean)


def _read_gro(path: Path) -> tuple[list[dict[str, Any]], np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid GRO file: {path}")
    atom_count = int(lines[1].strip())
    atoms: list[dict[str, Any]] = []
    for line in lines[2 : 2 + atom_count]:
        atoms.append(
            {
                "residue_number": int(line[:5]),
                "residue_name": line[5:10].strip(),
                "atom_name": line[10:15].strip(),
                "atom_number": int(line[15:20]),
                "xyz": np.asarray(
                    [float(line[20:28]), float(line[28:36]), float(line[36:44])],
                    dtype=float,
                ),
            }
        )
    box_fields = lines[2 + atom_count].split()
    if len(box_fields) != 3:
        raise ValueError("Periodic 3D bulk QC currently requires an orthorhombic GRO box")
    box = np.asarray([float(value) for value in box_fields], dtype=float)
    if np.any(box <= 0.0):
        raise ValueError(f"Invalid GRO box: {box.tolist()}")
    return atoms, box


def _bin_counts(
    points: Iterable[np.ndarray], box: np.ndarray, bins: tuple[int, int, int]
) -> list[int]:
    counts = np.zeros(bins, dtype=int)
    for point in points:
        wrapped = np.mod(np.asarray(point, dtype=float), box)
        indices = tuple(
            min(bins[axis] - 1, int(wrapped[axis] / box[axis] * bins[axis]))
            for axis in range(3)
        )
        counts[indices] += 1
    return [int(value) for value in counts.ravel()]


def _periodic_residue_center(points: list[np.ndarray], box: np.ndarray) -> np.ndarray:
    """Circular mean gives a stable residue center across any periodic face."""
    center = np.zeros(3, dtype=float)
    for axis in range(3):
        angles = 2.0 * np.pi * np.asarray([p[axis] for p in points]) / box[axis]
        angle = math.atan2(float(np.sin(angles).mean()), float(np.cos(angles).mean()))
        center[axis] = (angle % (2.0 * np.pi)) * box[axis] / (2.0 * np.pi)
    return center


def run_bulk3d_uniformity_qc(
    gro_path: Path,
    *,
    selector_audit_path: Path,
    output_path: Path | None = None,
    crosslinker_resname: str = "XLK",
    excluded_resnames: tuple[str, ...] = ("CL",),
    bins: tuple[int, int, int] = (2, 2, 2),
    crosslink_center_cv_limit: float = 0.35,
    polymer_atom_cv_limit: float = 0.25,
) -> dict[str, Any]:
    gro_path = gro_path.resolve()
    selector_audit_path = selector_audit_path.resolve()
    atoms, box = _read_gro(gro_path)
    selector = read_json(selector_audit_path)
    recorded_pair_rules = selector.get("pair_rule_contract")
    pair_rules_match = True
    if recorded_pair_rules is not None:
        config = selector.get("config") or {}
        try:
            current_pair_rules = bulk3d_pair_contract(
                chains=int(recorded_pair_rules["chains"]),
                crosslinks=int(config["crosslinks"]),
                default_pair_cap=int(config["max_pair_count"]),
                default_pair_coverage=int(config["min_pair_coverage"]),
                default_partner_degree=int(config["min_partner_degree"]),
                strict_pair_cap=config.get("strict_pair_cap"),
            )
            pair_rules_match = (
                recorded_pair_rules == current_pair_rules
                and int(selector["chain_pair_max_target"]) == current_pair_rules["effective_pair_cap"]
                and int(selector["chain_pair_coverage_target"]) == current_pair_rules["effective_pair_coverage"]
                and int(selector["min_partner_degree_target"]) == current_pair_rules["effective_partner_degree"]
            )
        except (KeyError, TypeError, ValueError):
            pair_rules_match = False

    residues: dict[tuple[int, str], list[np.ndarray]] = defaultdict(list)
    polymer_points: list[np.ndarray] = []
    out_of_box = 0
    for atom in atoms:
        xyz = atom["xyz"]
        if np.any(xyz < -1.0e-6) or np.any(xyz >= box + 1.0e-6):
            out_of_box += 1
        residue_name = str(atom["residue_name"])
        if residue_name == crosslinker_resname:
            residues[(int(atom["residue_number"]), residue_name)].append(xyz)
        elif residue_name not in excluded_resnames:
            polymer_points.append(xyz)

    crosslink_centers = [
        _periodic_residue_center(points, box) for points in residues.values()
    ]
    center_counts = _bin_counts(crosslink_centers, box, bins)
    polymer_counts = _bin_counts(polymer_points, box, bins)
    center_cv = _coefficient_of_variation(center_counts)
    polymer_cv = _coefficient_of_variation(polymer_counts)

    hard_gates = {
        "selector_accepted": bool(selector.get("accepted")),
        "exact_crosslink_count": (
            len(crosslink_centers)
            == int(selector.get("selected_link_count", -1))
        ),
        "topological_uniformity": bool(
            pair_rules_match
            and
            int(selector.get("chain_endpoint_span", -1)) == 0
            and int(selector.get("chain_pair_coverage", -1))
            >= int(selector.get("chain_pair_coverage_target", 10**9))
            and int(selector.get("min_partner_degree", -1))
            >= int(selector.get("min_partner_degree_target", 10**9))
            and int(selector.get("chain_pair_max", 10**9))
            <= int(selector.get("chain_pair_max_target", -1))
            and selector.get("branch_index_balance_passed") is True
            and selector.get("sequence_spacing_passed") is True
            and selector.get("sequence_bin_balance_passed") is True
            and selector.get("maximum_unlinked_sequence_run_passed") is True
        ),
        "crosslink_center_spatial_cv": center_cv <= crosslink_center_cv_limit,
        "polymer_atom_spatial_cv": polymer_cv <= polymer_atom_cv_limit,
        "all_coordinates_finite": all(
            bool(np.all(np.isfinite(atom["xyz"]))) for atom in atoms
        ),
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "periodic_3d_bulk_uniformity_qc",
        "accepted": all(hard_gates.values()),
        "structure": str(gro_path),
        "selector_audit": str(selector_audit_path),
        "pbc_dimensions": "xyz",
        "box_nm": [float(value) for value in box],
        "grid_bins": list(bins),
        "crosslinker_resname": crosslinker_resname,
        "crosslink_count": len(crosslink_centers),
        "crosslink_center_bin_counts": center_counts,
        "crosslink_center_cv": center_cv,
        "crosslink_center_cv_limit": crosslink_center_cv_limit,
        "polymer_atom_count": len(polymer_points),
        "polymer_atom_bin_counts": polymer_counts,
        "polymer_atom_cv": polymer_cv,
        "polymer_atom_cv_limit": polymer_atom_cv_limit,
        "out_of_box_atom_count": out_of_box,
        "topology_metrics": {
            key: selector.get(key)
            for key in (
                "endpoints_per_chain",
                "chain_endpoint_span",
                "chain_pair_coverage",
                "chain_pair_coverage_target",
                "min_partner_degree",
                "min_partner_degree_target",
                "chain_pair_max",
                "chain_pair_max_target",
                "branch_index_counts",
                "branch_index_targets",
                "branch_index_counts_per_chain",
                "branch_index_balance_passed",
                "minimum_selected_sequence_spacing",
                "sequence_spacing_passed",
                "sequence_bin_overflow",
                "sequence_bin_balance_passed",
                "maximum_unlinked_sequence_run",
                "maximum_unlinked_sequence_run_effective_limit",
                "maximum_unlinked_sequence_run_passed",
                "per_chain_sequence_runs",
            )
        },
        "pair_rule_contract": recorded_pair_rules,
        "pair_rule_contract_matches_current": pair_rules_match,
        "hard_gates": hard_gates,
    }
    if output_path is not None:
        write_json(output_path.resolve(), audit)
    return audit
