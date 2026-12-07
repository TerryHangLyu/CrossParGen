from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Pattern

import numpy as np

from .audit import utc_timestamp, write_json
from .topology_uniformity import (
    DEFAULT_DRY2D_PAIR_CAP,
    DEFAULT_MIN_PAIR_COVERAGE,
    DEFAULT_MIN_PARTNER_DEGREE,
    effective_dry2d_pair_cap,
    effective_topology_diversity_targets,
)


UNIFORMITY_QC_IMPLEMENTATION_VERSION = "crosspargen_dry_membrane_uniformity_qc_v2"
UNIFORMITY_GATE_POLICY_VERSION = "size_aware_topology_targets_v2"
INPLANE_RATIO_MAX = 1.05
UNIFORMITY_GRID_PHASE_SAMPLES = 8
STRICT_UNIFORMITY_LIMITS = {
    "chain_endpoint_cv_max": 1.0e-12,
    "chain_pair_coverage_min": float(DEFAULT_MIN_PAIR_COVERAGE),
    "min_partner_degree_min": float(DEFAULT_MIN_PARTNER_DEGREE),
    "chain_pair_max_max": float(DEFAULT_DRY2D_PAIR_CAP),
    "xl_xy5_cv_max": 0.40,
    "xl_z10_cv_max": 0.40,
    "thickness_cv_max": 0.035,
    "inplane_ratio_max": INPLANE_RATIO_MAX,
}
REQUIRED_RUNTIME_FUNCTIONS = (
    "read_gro",
    "grid_counts",
    "phase_averaged_grid_cv",
    "phase_averaged_grid_occupancy",
    "robust_thickness_cv",
    "inplane_anisotropy",
    "chain_metrics",
    "membrane_relative_z",
    "pbc_residue_centers",
    "shape_kappa",
    "cv",
    "topology_metrics",
    "strict_uniformity_checks",
    "run_uniformity_qc",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def implementation_provenance() -> dict[str, Any]:
    source = Path(__file__).resolve()
    return {
        "implementation_version": UNIFORMITY_QC_IMPLEMENTATION_VERSION,
        "implementation_module": __name__,
        "implementation_source": str(source),
        "implementation_source_sha256": sha256_file(source),
        "implementation_inside_crosspargen_package": source.parent.name == "crosspargen",
    }


def read_gro(path: Path) -> tuple[list[dict[str, str]], np.ndarray, np.ndarray]:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        handle.readline()
        natoms = int(handle.readline().strip())
        atoms: list[dict[str, str]] = []
        coords: list[list[float]] = []
        for _ in range(natoms):
            line = handle.readline().rstrip("\n")
            if len(line) < 44:
                raise ValueError(f"Truncated GRO atom record in {path}: {line!r}")
            atoms.append(
                {
                    "resid": line[:5].strip(),
                    "resname": line[5:10].strip(),
                    "atomname": line[10:15].strip(),
                }
            )
            coords.append(
                [float(line[20:28]), float(line[28:36]), float(line[36:44])]
            )
        box_tokens = handle.readline().split()
    if len(box_tokens) < 3:
        raise ValueError(f"Missing orthorhombic GRO box in {path}")
    box = np.asarray([float(value) for value in box_tokens[:3]], dtype=float)
    coordinates = np.asarray(coords, dtype=float).reshape((-1, 3))
    if not np.all(np.isfinite(coordinates)) or not np.all(np.isfinite(box)):
        raise ValueError(f"Non-finite GRO coordinates or box in {path}")
    if np.any(box <= 0.0):
        raise ValueError(f"Non-positive GRO box in {path}: {box.tolist()}")
    return atoms, coordinates, box


def cv(values: Any) -> float:
    array = np.asarray(values, dtype=float)
    if array.size == 0 or abs(float(array.mean())) < 1.0e-12:
        return 0.0
    return float(array.std(ddof=0) / array.mean())


def grid_counts(points: np.ndarray, box: np.ndarray, bins: tuple[int, ...]) -> np.ndarray:
    bin_array = np.asarray(bins, dtype=int)
    box_array = np.asarray(box, dtype=float)
    counts = np.zeros(tuple(bin_array), dtype=int)
    if len(points) == 0:
        return counts
    fractions = (points % box_array) / box_array
    indices = np.minimum((fractions * bin_array).astype(int), bin_array - 1)
    flat = np.ravel_multi_index(indices.T, tuple(bin_array))
    return np.bincount(flat, minlength=int(np.prod(bin_array))).reshape(
        tuple(bin_array)
    )


def phase_averaged_grid_cv(
    points: np.ndarray,
    box: np.ndarray,
    bins: tuple[int, ...],
    *,
    periodic_axes: tuple[int, ...],
    phase_samples: int = UNIFORMITY_GRID_PHASE_SAMPLES,
) -> tuple[float, float, float]:
    """Average a grid CV over periodic origin phases.

    A single fixed grid can change its pass/fail result after a physically
    irrelevant periodic translation.  Sampling one cell width on every
    periodic axis makes the reported value substantially origin independent
    while preserving the historical grid-density interpretation.
    """

    if phase_samples < 1:
        raise ValueError("phase_samples must be positive")
    if len(points) == 0:
        return 0.0, 0.0, 0.0
    canonical = np.asarray(points, dtype=float).copy()
    for axis in periodic_axes:
        canonical[:, axis] = np.mod(
            canonical[:, axis]
            - _periodic_center(canonical[:, axis], float(box[axis])),
            float(box[axis]),
        )
    values: list[float] = []
    phase_shape = tuple(phase_samples for _ in periodic_axes)
    for phase_indices in np.ndindex(phase_shape):
        shifted = canonical.copy()
        for axis, phase_index in zip(periodic_axes, phase_indices, strict=True):
            shifted[:, axis] += (
                phase_index
                * float(box[axis])
                / (phase_samples * int(bins[axis]))
            )
        values.append(cv(grid_counts(shifted, box, bins).ravel()))
    array = np.asarray(values, dtype=float)
    return float(array.mean()), float(array.min()), float(array.max())


def phase_averaged_grid_occupancy(
    points: np.ndarray,
    box: np.ndarray,
    bins: tuple[int, ...],
    *,
    periodic_axes: tuple[int, ...],
    phase_samples: int = UNIFORMITY_GRID_PHASE_SAMPLES,
) -> tuple[float, int, int]:
    if len(points) == 0:
        return 0.0, 0, 0
    canonical = np.asarray(points, dtype=float).copy()
    for axis in periodic_axes:
        canonical[:, axis] = np.mod(
            canonical[:, axis]
            - _periodic_center(canonical[:, axis], float(box[axis])),
            float(box[axis]),
        )
    values: list[int] = []
    phase_shape = tuple(phase_samples for _ in periodic_axes)
    for phase_indices in np.ndindex(phase_shape):
        shifted = canonical.copy()
        for axis, phase_index in zip(periodic_axes, phase_indices, strict=True):
            shifted[:, axis] += (
                phase_index
                * float(box[axis])
                / (phase_samples * int(bins[axis]))
            )
        values.append(int(np.sum(grid_counts(shifted, box, bins) > 0)))
    return float(np.mean(values)), min(values), max(values)


def inplane_anisotropy(points: np.ndarray) -> float:
    if len(points) < 3:
        return 1.0
    xy = points[:, :2] - points[:, :2].mean(axis=0)
    covariance = (xy.T @ xy) / len(xy)
    eigenvalues = np.sort(np.linalg.eigvalsh(covariance))[::-1]
    if eigenvalues[-1] <= 1.0e-12:
        return 999.0
    return float(eigenvalues[0] / eigenvalues[-1])


def _periodic_center(values: np.ndarray, length: float) -> float:
    angles = 2.0 * math.pi * np.mod(values, length) / length
    vector = complex(float(np.cos(angles).mean()), float(np.sin(angles).mean()))
    if abs(vector) <= 1.0e-12:
        reference = float(values[0])
        shifted = reference + values - reference - length * np.round(
            (values - reference) / length
        )
        return float(shifted.mean() % length)
    angle = math.atan2(vector.imag, vector.real) % (2.0 * math.pi)
    return float(angle * length / (2.0 * math.pi))


def _periodic_xy_center(points: np.ndarray, box: np.ndarray) -> np.ndarray:
    return np.asarray(
        [
            _periodic_center(points[:, 0], float(box[0])),
            _periodic_center(points[:, 1], float(box[1])),
        ],
        dtype=float,
    )


def _periodic_inplane_anisotropy(points: np.ndarray, box: np.ndarray) -> float:
    if len(points) < 3:
        return 1.0
    center = _periodic_xy_center(points, box)
    delta = points[:, :2] - center
    delta -= box[:2] * np.round(delta / box[:2])
    return inplane_anisotropy(np.column_stack((delta, np.zeros(len(delta)))))


def chain_metrics(
    atoms: list[dict[str, str]],
    coords: np.ndarray,
    box: np.ndarray,
    num_chains: int,
    crosslinker_resname: str = "XLK",
) -> tuple[float, float]:
    polymer_items: list[tuple[int, np.ndarray]] = []
    residue_ordinal = -1
    previous_residue: tuple[str, str] | None = None
    for atom, xyz in zip(atoms, coords):
        if atom["resname"] in {"SOL", "CL", "BR", crosslinker_resname}:
            continue
        residue = (atom["resid"], atom["resname"])
        if residue != previous_residue:
            residue_ordinal += 1
            previous_residue = residue
        polymer_items.append((residue_ordinal, xyz))
    if not polymer_items or num_chains <= 1:
        return 1.0, 0.0

    residues = sorted({item[0] for item in polymer_items})
    block = max(1, int(math.ceil(len(residues) / float(num_chains))))
    residue_to_chain = {
        residue_id: min(num_chains - 1, index // block)
        for index, residue_id in enumerate(residues)
    }
    chain_points: dict[int, list[np.ndarray]] = defaultdict(list)
    residue_points: dict[tuple[int, int], list[np.ndarray]] = defaultdict(list)
    for residue_id, xyz in polymer_items:
        chain = residue_to_chain[residue_id]
        chain_points[chain].append(xyz)
        residue_points[(chain, residue_id)].append(xyz)

    centers: list[np.ndarray] = []
    angles: list[float] = []
    for chain in range(num_chains):
        points = np.asarray(chain_points.get(chain, []), dtype=float)
        if len(points):
            xy_center = _periodic_xy_center(points, box)
            centers.append(np.asarray([*xy_center, float(points[:, 2].mean())]))
        chain_residues = sorted(
            residue_id
            for candidate_chain, residue_id in residue_points
            if candidate_chain == chain
        )
        if len(chain_residues) < 4:
            continue
        count = max(1, len(chain_residues) // 5)
        first = [
            point
            for residue_id in chain_residues[:count]
            for point in residue_points[(chain, residue_id)]
        ]
        last = [
            point
            for residue_id in chain_residues[-count:]
            for point in residue_points[(chain, residue_id)]
        ]
        if first and last:
            first_array = np.asarray(first, dtype=float)
            last_array = np.asarray(last, dtype=float)
            first_center = np.asarray(
                [
                    *_periodic_xy_center(first_array, box),
                    float(first_array[:, 2].mean()),
                ]
            )
            last_center = np.asarray(
                [
                    *_periodic_xy_center(last_array, box),
                    float(last_array[:, 2].mean()),
                ]
            )
            vector = last_center - first_center
            vector[:2] -= box[:2] * np.round(vector[:2] / box[:2])
            if float(np.linalg.norm(vector[:2])) > 1.0e-8:
                angles.append(math.atan2(float(vector[1]), float(vector[0])))

    center_ratio = (
        _periodic_inplane_anisotropy(np.asarray(centers, dtype=float), box)
        if len(centers) >= 3
        else 1.0
    )
    if not angles:
        return center_ratio, 0.0
    cosine = sum(math.cos(2.0 * angle) for angle in angles) / len(angles)
    sine = sum(math.sin(2.0 * angle) for angle in angles) / len(angles)
    return center_ratio, float(math.sqrt(cosine * cosine + sine * sine))


def shape_kappa(points: np.ndarray) -> float:
    if len(points) < 4:
        return 0.0
    centered = points - points.mean(axis=0)
    covariance = (centered.T @ centered) / len(centered)
    eigenvalues = np.sort(np.linalg.eigvalsh(covariance))[::-1]
    radius_gyration_squared = float(eigenvalues.sum())
    if radius_gyration_squared <= 1.0e-12:
        return 0.0
    mean = radius_gyration_squared / 3.0
    return float(
        1.5
        * np.sum((eigenvalues - mean) ** 2)
        / (radius_gyration_squared**2)
    )


def robust_thickness_cv(
    points: np.ndarray, box: np.ndarray, bins: int = 5
) -> tuple[float, float, float]:
    scaled_x = np.minimum(
        ((points[:, 0] % box[0]) / box[0] * bins).astype(int), bins - 1
    )
    scaled_y = np.minimum(
        ((points[:, 1] % box[1]) / box[1] * bins).astype(int), bins - 1
    )
    thicknesses: list[float] = []
    for x_index in range(bins):
        for y_index in range(bins):
            z_values = points[(scaled_x == x_index) & (scaled_y == y_index), 2]
            if len(z_values) >= 20:
                thicknesses.append(
                    float(np.quantile(z_values, 0.95) - np.quantile(z_values, 0.05))
                )
    return (
        cv(thicknesses),
        min(thicknesses) if thicknesses else 0.0,
        max(thicknesses) if thicknesses else 0.0,
    )


def phase_averaged_thickness_cv(
    points: np.ndarray,
    box: np.ndarray,
    *,
    bins: int = 5,
    phase_samples: int = UNIFORMITY_GRID_PHASE_SAMPLES,
) -> tuple[float, float, float, float, float]:
    canonical = np.asarray(points, dtype=float).copy()
    for axis in (0, 1):
        canonical[:, axis] = np.mod(
            canonical[:, axis]
            - _periodic_center(canonical[:, axis], float(box[axis])),
            float(box[axis]),
        )
    values: list[tuple[float, float, float]] = []
    for x_phase in range(phase_samples):
        for y_phase in range(phase_samples):
            shifted = canonical.copy()
            shifted[:, 0] += x_phase * box[0] / (phase_samples * bins)
            shifted[:, 1] += y_phase * box[1] / (phase_samples * bins)
            values.append(robust_thickness_cv(shifted, box, bins=bins))
    array = np.asarray(values, dtype=float)
    return (
        float(array[:, 0].mean()),
        float(array[:, 0].min()),
        float(array[:, 0].max()),
        float(array[:, 1].min()),
        float(array[:, 2].max()),
    )


def pbc_residue_centers(
    atoms: list[dict[str, str]],
    coords: np.ndarray,
    box: np.ndarray,
    pattern: Pattern[str],
) -> np.ndarray:
    groups: dict[tuple[str, str], list[np.ndarray]] = defaultdict(list)
    for atom, xyz in zip(atoms, coords):
        if pattern.fullmatch(atom["resname"] or ""):
            groups[(atom["resid"], atom["resname"])].append(xyz)
    centers: list[np.ndarray] = []
    for points in groups.values():
        array = np.asarray(points, dtype=float)
        reference = array[0]
        shifted = reference + (array - reference - box * np.round((array - reference) / box))
        centers.append(shifted.mean(axis=0) % box)
    return np.asarray(centers, dtype=float).reshape((-1, 3))


def membrane_relative_z(
    values: np.ndarray,
    box_z: float,
    lower_q: float = 0.05,
    upper_q: float = 0.95,
) -> tuple[np.ndarray, float, float]:
    raw = np.asarray(values, dtype=float)
    wrapped = np.sort(np.mod(raw, box_z))
    if len(wrapped) < 2:
        return np.zeros_like(raw), 0.0, box_z
    gaps = np.diff(np.r_[wrapped, wrapped[0] + box_z])
    start = float(wrapped[(int(np.argmax(gaps)) + 1) % len(wrapped)])
    unwrapped = np.mod(raw - start, box_z)
    low = float(np.quantile(unwrapped, lower_q))
    high = float(np.quantile(unwrapped, upper_q))
    relative = np.clip(
        (unwrapped - low) / max(high - low, 1.0e-12), 0.0, 1.0 - 1.0e-12
    )
    return relative, low, high


def summary_metrics(
    path: Path, crosslinker_resname: str, *, num_chains: int = 10
) -> dict[str, float | int | str]:
    atoms, coords, box = read_gro(path)
    polymer_mask = np.asarray(
        [atom["resname"] not in {"SOL", "CL", "BR"} for atom in atoms],
        dtype=bool,
    )
    polymer = coords[polymer_mask]
    if len(polymer) == 0:
        raise ValueError(f"No polymer atoms found in {path}")

    poly_xy5_cv, poly_xy5_cv_min, poly_xy5_cv_max = phase_averaged_grid_cv(
        polymer[:, :2], box[:2], (5, 5), periodic_axes=(0, 1)
    )
    poly_xy8_cv, poly_xy8_cv_min, poly_xy8_cv_max = phase_averaged_grid_cv(
        polymer[:, :2], box[:2], (8, 8), periodic_axes=(0, 1)
    )
    (
        thickness_cv,
        thickness_cv_min,
        thickness_cv_max,
        thickness_min,
        thickness_max,
    ) = phase_averaged_thickness_cv(
        polymer, box, bins=5
    )
    z_low = float(np.quantile(polymer[:, 2], 0.05))
    z_high = float(np.quantile(polymer[:, 2], 0.95))
    z_center = 0.5 * (z_low + z_high)
    below = int(np.sum(polymer[:, 2] < z_center))
    above = int(np.sum(polymer[:, 2] >= z_center))
    chain_com_ratio, chain_orientation_nematic = chain_metrics(
        atoms,
        coords,
        box,
        num_chains,
        crosslinker_resname=crosslinker_resname,
    )
    _, membrane_z_low, membrane_z_high = membrane_relative_z(polymer[:, 2], box[2])
    crosslinkers = pbc_residue_centers(
        atoms,
        coords,
        box,
        re.compile(rf"^{re.escape(crosslinker_resname)}$"),
    )
    if len(crosslinkers):
        xl_xy5_cv, xl_xy5_cv_min, xl_xy5_cv_max = phase_averaged_grid_cv(
            crosslinkers[:, :2], box[:2], (5, 5), periodic_axes=(0, 1)
        )
        xl_xy8_cv, xl_xy8_cv_min, xl_xy8_cv_max = phase_averaged_grid_cv(
            crosslinkers[:, :2], box[:2], (8, 8), periodic_axes=(0, 1)
        )
        xl_xy5_occ, xl_xy5_occ_min, xl_xy5_occ_max = (
            phase_averaged_grid_occupancy(
                crosslinkers[:, :2], box[:2], (5, 5), periodic_axes=(0, 1)
            )
        )
        wrapped_z = np.sort(np.mod(polymer[:, 2], box[2]))
        gaps = np.diff(np.r_[wrapped_z, wrapped_z[0] + box[2]])
        start = float(wrapped_z[(int(np.argmax(gaps)) + 1) % len(wrapped_z)])
        xl_unwrapped = np.mod(crosslinkers[:, 2] - start, box[2])
        xl_z_relative = np.clip(
            (xl_unwrapped - membrane_z_low)
            / max(membrane_z_high - membrane_z_low, 1.0e-12),
            0.0,
            1.0 - 1.0e-12,
        )
        xl_z10 = grid_counts(xl_z_relative[:, None], np.asarray([1.0]), (10,)).ravel()
        xl_relative = np.column_stack(
            (crosslinkers[:, 0], crosslinkers[:, 1], xl_z_relative)
        )
        xl_xyz5_cv, xl_xyz5_cv_min, xl_xyz5_cv_max = phase_averaged_grid_cv(
            xl_relative,
            np.asarray([box[0], box[1], 1.0]),
            (5, 5, 5),
            periodic_axes=(0, 1),
        )
        xl_xyz5_occ, xl_xyz5_occ_min, xl_xyz5_occ_max = (
            phase_averaged_grid_occupancy(
                xl_relative,
                np.asarray([box[0], box[1], 1.0]),
                (5, 5, 5),
                periodic_axes=(0, 1),
            )
        )
        xy_center = _periodic_xy_center(crosslinkers, box)
        centered_crosslinkers = crosslinkers.copy()
        centered_crosslinkers[:, :2] -= xy_center
        centered_crosslinkers[:, :2] -= box[:2] * np.round(
            centered_crosslinkers[:, :2] / box[:2]
        )
        xl_shape = shape_kappa(centered_crosslinkers)
    else:
        xl_z10 = np.asarray([], dtype=int)
        xl_xy5_cv = xl_xy5_cv_min = xl_xy5_cv_max = 0.0
        xl_xy8_cv = xl_xy8_cv_min = xl_xy8_cv_max = 0.0
        xl_xyz5_cv = xl_xyz5_cv_min = xl_xyz5_cv_max = 0.0
        xl_xy5_occ = 0.0
        xl_xy5_occ_min = xl_xy5_occ_max = 0
        xl_xyz5_occ = 0.0
        xl_xyz5_occ_min = xl_xyz5_occ_max = 0
        xl_shape = 0.0

    return {
        "atoms": len(atoms),
        "polymer_atoms": int(polymer_mask.sum()),
        "box_x": float(box[0]),
        "box_y": float(box[1]),
        "box_z": float(box[2]),
        "uniformity_grid_phase_samples": UNIFORMITY_GRID_PHASE_SAMPLES,
        "poly_xy5_cv": poly_xy5_cv,
        "poly_xy5_cv_phase_min": poly_xy5_cv_min,
        "poly_xy5_cv_phase_max": poly_xy5_cv_max,
        "poly_xy8_cv": poly_xy8_cv,
        "poly_xy8_cv_phase_min": poly_xy8_cv_min,
        "poly_xy8_cv_phase_max": poly_xy8_cv_max,
        "thickness_cv": thickness_cv,
        "thickness_cv_phase_min": thickness_cv_min,
        "thickness_cv_phase_max": thickness_cv_max,
        "thickness_min": thickness_min,
        "thickness_max": thickness_max,
        "inplane_ratio": _periodic_inplane_anisotropy(polymer, box),
        "top_bottom_imbalance": abs(above - below) / max(above + below, 1),
        "membrane_z_low": membrane_z_low,
        "membrane_z_high": membrane_z_high,
        "chain_com_inplane_ratio": chain_com_ratio,
        "chain_orientation_nematic": chain_orientation_nematic,
        "n_crosslinkers": int(len(crosslinkers)),
        "xl_xy5_cv": xl_xy5_cv,
        "xl_xy5_cv_phase_min": xl_xy5_cv_min,
        "xl_xy5_cv_phase_max": xl_xy5_cv_max,
        "xl_xy8_cv": xl_xy8_cv,
        "xl_xy8_cv_phase_min": xl_xy8_cv_min,
        "xl_xy8_cv_phase_max": xl_xy8_cv_max,
        "xl_z10_cv": cv(xl_z10),
        "xl_xyz5_cv": xl_xyz5_cv,
        "xl_xyz5_cv_phase_min": xl_xyz5_cv_min,
        "xl_xyz5_cv_phase_max": xl_xyz5_cv_max,
        "xl_xy5_occ": xl_xy5_occ,
        "xl_xy5_occ_phase_min": xl_xy5_occ_min,
        "xl_xy5_occ_phase_max": xl_xy5_occ_max,
        "xl_xyz5_occ": xl_xyz5_occ,
        "xl_xyz5_occ_phase_min": xl_xyz5_occ_min,
        "xl_xyz5_occ_phase_max": xl_xyz5_occ_max,
        "xl_shape_kappa": xl_shape,
        "crosslinker_resname": crosslinker_resname,
    }


def topology_metrics(path: Path | None) -> dict[str, float]:
    metrics = {
        "chain_pair_max": 0.0,
        "chain_pair_cv": 0.0,
        "seq_bin_cv": 0.0,
        "chain_endpoint_cv": 0.0,
        "chain_pair_coverage": 0.0,
        "chain_pair_coverage_fraction": 0.0,
        "min_partner_degree": 0.0,
    }
    if path is None or not path.is_file():
        return metrics
    values: dict[str, list[float]] = defaultdict(list)
    with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
        for row in csv.DictReader(handle):
            try:
                values[row["metric"]].append(float(row["count"]))
            except (KeyError, TypeError, ValueError):
                continue
    if values.get("chain_pair"):
        array = np.asarray(values["chain_pair"], dtype=float)
        metrics.update(
            {
                "chain_pair_max": float(array.max()),
                "chain_pair_cv": cv(array),
                "chain_pair_coverage": float(np.sum(array > 0)),
                "chain_pair_coverage_fraction": float(np.sum(array > 0) / len(array)),
            }
        )
    if values.get("chain_partner_degree"):
        metrics["min_partner_degree"] = float(min(values["chain_partner_degree"]))
    if values.get("chain_sequence_bin"):
        metrics["seq_bin_cv"] = cv(values["chain_sequence_bin"])
    if values.get("chain_segments"):
        metrics["chain_endpoint_cv"] = cv(values["chain_segments"])
    return metrics


def strict_uniformity_checks(
    metrics: dict[str, Any], *, expected_crosslinks: int, num_chains: int
) -> dict[str, bool]:
    def numeric(key: str) -> float:
        try:
            return float(metrics.get(key, float("inf")))
        except (TypeError, ValueError):
            return float("inf")

    limits = effective_strict_uniformity_limits(
        expected_crosslinks=expected_crosslinks,
        num_chains=num_chains,
    )["effective_limits"]
    return {
        "exact_crosslink_count": numeric("n_crosslinkers")
        == float(expected_crosslinks),
        "chain_endpoint_cv": numeric("chain_endpoint_cv")
        <= limits["chain_endpoint_cv_max"],
        "chain_pair_coverage": numeric("chain_pair_coverage")
        >= limits["chain_pair_coverage_min"],
        "min_partner_degree": numeric("min_partner_degree")
        >= limits["min_partner_degree_min"],
        "chain_pair_max": numeric("chain_pair_max")
        <= limits["chain_pair_max_max"],
        "xy_crosslink_uniformity": numeric("xl_xy5_cv")
        <= limits["xl_xy5_cv_max"],
        "z_crosslink_uniformity": numeric("xl_z10_cv")
        <= limits["xl_z10_cv_max"],
        "thickness_cv": numeric("thickness_cv")
        <= limits["thickness_cv_max"],
        "inplane_ratio": numeric("inplane_ratio")
        <= limits["inplane_ratio_max"],
    }


def effective_strict_uniformity_limits(
    *, expected_crosslinks: int, num_chains: int
) -> dict[str, Any]:
    topology_targets = effective_topology_diversity_targets(
        chain_count=num_chains,
        crosslinks=expected_crosslinks,
        requested_min_pair_coverage=int(
            STRICT_UNIFORMITY_LIMITS["chain_pair_coverage_min"]
        ),
        requested_min_partner_degree=int(
            STRICT_UNIFORMITY_LIMITS["min_partner_degree_min"]
        ),
    )
    effective_limits = dict(STRICT_UNIFORMITY_LIMITS)
    effective_limits["chain_pair_max_max"] = float(
        effective_dry2d_pair_cap(num_chains, expected_crosslinks)
    )
    effective_limits["chain_pair_coverage_min"] = float(
        topology_targets["effective_min_pair_coverage"]
    )
    effective_limits["min_partner_degree_min"] = float(
        topology_targets["effective_min_partner_degree"]
    )
    return {
        "requested_limits": dict(STRICT_UNIFORMITY_LIMITS),
        "effective_limits": effective_limits,
        "topology_diversity_targets": topology_targets,
    }


def score(metrics: dict[str, Any]) -> float:
    return float(
        2.0 * metrics["poly_xy5_cv"]
        + metrics["poly_xy8_cv"]
        + 2.0 * metrics["thickness_cv"]
        + 1.5 * max(0.0, metrics["inplane_ratio"] - 1.0)
        + 0.5 * metrics["top_bottom_imbalance"]
        + 1.5 * metrics["xl_xy5_cv"]
        + metrics["xl_xy8_cv"]
        + 2.0 * metrics["xl_z10_cv"]
        + 1.5 * metrics["xl_xyz5_cv"]
        + 0.8 * metrics["xl_shape_kappa"]
        + 0.8 * metrics["chain_pair_cv"]
        + 0.2 * metrics["chain_pair_max"]
        + (1.0 - metrics["chain_pair_coverage_fraction"])
        + 0.2 * max(0.0, 9.0 - metrics["min_partner_degree"])
        + 0.5 * metrics["seq_bin_cv"]
        + 2.0 * metrics["chain_endpoint_cv"]
        + 0.8 * (1.0 - metrics["xl_xyz5_occ"] / 125.0)
        + 0.15 * max(0.0, metrics["chain_com_inplane_ratio"] - 1.0)
        + 0.15 * metrics["chain_orientation_nematic"]
    )


def _finite_numeric_metrics(metrics: dict[str, Any]) -> tuple[bool, list[str]]:
    non_finite = [
        key
        for key, value in metrics.items()
        if isinstance(value, (int, float, np.integer, np.floating))
        and not math.isfinite(float(value))
    ]
    return not non_finite, sorted(non_finite)


def run_uniformity_qc(
    gro: Path,
    *,
    label: str,
    output: Path,
    xlink_summary: Path | None = None,
    crosslinker_resname: str = "XLK",
    num_chains: int = 10,
    audit_path: Path | None = None,
    append: bool = True,
    command: list[str] | None = None,
) -> dict[str, Any]:
    gro = gro.resolve()
    output = output.resolve()
    xlink_summary = xlink_summary.resolve() if xlink_summary is not None else None
    if not gro.is_file():
        raise FileNotFoundError(gro)
    if xlink_summary is not None and not xlink_summary.is_file():
        raise FileNotFoundError(xlink_summary)
    metrics = summary_metrics(gro, crosslinker_resname, num_chains=int(num_chains))
    metrics.update(topology_metrics(xlink_summary))
    metrics["score"] = score(metrics)
    metrics["label"] = label
    finite, non_finite = _finite_numeric_metrics(metrics)
    if not finite:
        raise ValueError(f"Non-finite uniformity metrics: {', '.join(non_finite)}")

    fields = ["label", "score"] + sorted(
        key for key in metrics if key not in {"label", "score"}
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    mode = "a" if append else "w"
    need_header = not append or not output.exists() or output.stat().st_size == 0
    with output.open(mode, encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        if need_header:
            writer.writeheader()
        writer.writerow({key: metrics.get(key, "") for key in fields})

    provenance = {
        "schema_version": 1,
        "created_at": utc_timestamp(),
        "phase": "dry2d_membrane_uniformity_qc",
        "accepted": True,
        **implementation_provenance(),
        "input_gro": str(gro),
        "input_gro_sha256": sha256_file(gro),
        "xlink_summary": str(xlink_summary) if xlink_summary is not None else None,
        "xlink_summary_sha256": (
            sha256_file(xlink_summary)
            if xlink_summary is not None and xlink_summary.is_file()
            else None
        ),
        "output_tsv": str(output),
        "output_tsv_sha256": sha256_file(output),
        "label": label,
        "crosslinker_resname": crosslinker_resname,
        "num_chains": int(num_chains),
        "command": list(command or []),
        "returncode": 0,
        "finite_numeric_metrics": finite,
        "non_finite_metrics": non_finite,
        "metrics": metrics,
    }
    if audit_path is not None:
        write_json(audit_path.resolve(), provenance)
    return provenance


def validate_uniformity_qc_provenance(
    audit_path: Path,
    *,
    gro: Path,
    output: Path,
    xlink_summary: Path | None,
    crosslinker_resname: str,
    num_chains: int,
) -> dict[str, Any]:
    audit_path = audit_path.resolve()
    audit = json.loads(audit_path.read_text(encoding="utf-8")) if audit_path.is_file() else {}
    current = implementation_provenance()
    gro = gro.resolve()
    output = output.resolve()
    xlink_summary = xlink_summary.resolve() if xlink_summary is not None else None
    checks = {
        "prior_audit_accepted": bool(audit.get("accepted")),
        "implementation_version": audit.get("implementation_version")
        == current["implementation_version"],
        "implementation_source_sha256": audit.get("implementation_source_sha256")
        == current["implementation_source_sha256"],
        "input_gro_sha256": gro.is_file()
        and audit.get("input_gro_sha256") == sha256_file(gro),
        "xlink_summary_sha256": (
            audit.get("xlink_summary_sha256") is None
            if xlink_summary is None
            else xlink_summary.is_file()
            and audit.get("xlink_summary_sha256") == sha256_file(xlink_summary)
        ),
        "output_tsv_sha256": output.is_file()
        and audit.get("output_tsv_sha256") == sha256_file(output),
        "crosslinker_resname": audit.get("crosslinker_resname")
        == crosslinker_resname,
        "num_chains": audit.get("num_chains") == int(num_chains),
        "finite_numeric_metrics": bool(audit.get("finite_numeric_metrics")),
    }
    return {
        "accepted": all(checks.values()),
        "audit": str(audit_path),
        "checks": checks,
        "failures": [key for key, value in checks.items() if not value],
    }


def runtime_self_test() -> dict[str, Any]:
    checks = {
        "cv_finite": math.isfinite(cv([1.0, 2.0, 3.0])),
        "grid_conserves_count": int(
            grid_counts(
                np.asarray([[0.1, 0.1], [0.9, 0.9]]),
                np.asarray([1.0, 1.0]),
                (2, 2),
            ).sum()
        )
        == 2,
        "shape_finite": math.isfinite(
            shape_kappa(
                np.asarray(
                    [
                        [0.0, 0.0, 0.0],
                        [1.0, 0.0, 0.0],
                        [0.0, 1.0, 0.0],
                        [0.0, 0.0, 1.0],
                    ]
                )
            )
        ),
    }
    provenance = implementation_provenance()
    checks["package_internal_source"] = bool(
        provenance["implementation_inside_crosspargen_package"]
    )
    return {"accepted": all(checks.values()), "checks": checks, **provenance}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gro", required=True, type=Path)
    parser.add_argument("--label", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--xlink-summary", type=Path)
    parser.add_argument("--crosslinker-resname", default="XLK")
    parser.add_argument(
        "--num-chains", type=int, default=int(os.environ.get("Num_of_Chain", "10"))
    )
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    tokens = argv if argv is not None else sys.argv[1:]
    result = run_uniformity_qc(
        args.gro,
        label=args.label,
        output=args.out,
        xlink_summary=args.xlink_summary,
        crosslinker_resname=args.crosslinker_resname,
        num_chains=args.num_chains,
        audit_path=args.audit,
        append=not args.overwrite,
        command=[sys.executable, "-m", __name__, *tokens],
    )
    metrics = result["metrics"]
    print(
        f"QC {args.label}: score={metrics['score']:.6f}, "
        f"n_crosslinkers={metrics['n_crosslinkers']}, "
        f"thickness_cv={metrics['thickness_cv']:.4f}, "
        f"xl_xy5_cv={metrics['xl_xy5_cv']:.4f}, "
        f"xl_z10_cv={metrics['xl_z10_cv']:.4f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
