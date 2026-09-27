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


UNIFORMITY_QC_IMPLEMENTATION_VERSION = "crosspargen_dry_membrane_uniformity_qc_v1"
REQUIRED_RUNTIME_FUNCTIONS = (
    "read_gro",
    "grid_counts",
    "robust_thickness_cv",
    "inplane_anisotropy",
    "chain_metrics",
    "membrane_relative_z",
    "pbc_residue_centers",
    "shape_kappa",
    "cv",
    "topology_metrics",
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
    for item in indices:
        counts[tuple(item)] += 1
    return counts


def inplane_anisotropy(points: np.ndarray) -> float:
    if len(points) < 3:
        return 1.0
    xy = points[:, :2] - points[:, :2].mean(axis=0)
    covariance = (xy.T @ xy) / len(xy)
    eigenvalues = np.sort(np.linalg.eigvalsh(covariance))[::-1]
    if eigenvalues[-1] <= 1.0e-12:
        return 999.0
    return float(eigenvalues[0] / eigenvalues[-1])


def chain_metrics(
    atoms: list[dict[str, str]],
    coords: np.ndarray,
    box: np.ndarray,
    num_chains: int,
) -> tuple[float, float]:
    polymer_items: list[tuple[int, np.ndarray]] = []
    for atom, xyz in zip(atoms, coords):
        if atom["resname"] in {"SOL", "CL"}:
            continue
        try:
            residue_id = int(atom["resid"])
        except ValueError:
            continue
        polymer_items.append((residue_id, xyz))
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
            centers.append(points.mean(axis=0))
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
            vector = np.asarray(last).mean(axis=0) - np.asarray(first).mean(axis=0)
            vector[:2] -= box[:2] * np.round(vector[:2] / box[:2])
            if float(np.linalg.norm(vector[:2])) > 1.0e-8:
                angles.append(math.atan2(float(vector[1]), float(vector[0])))

    center_ratio = (
        inplane_anisotropy(np.asarray(centers, dtype=float))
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
        [atom["resname"] not in {"SOL", "CL"} for atom in atoms], dtype=bool
    )
    polymer = coords[polymer_mask]
    if len(polymer) == 0:
        raise ValueError(f"No polymer atoms found in {path}")

    xy5 = grid_counts(polymer[:, :2], box[:2], (5, 5)).ravel()
    xy8 = grid_counts(polymer[:, :2], box[:2], (8, 8)).ravel()
    thickness_cv, thickness_min, thickness_max = robust_thickness_cv(
        polymer, box, bins=5
    )
    z_low = float(np.quantile(polymer[:, 2], 0.05))
    z_high = float(np.quantile(polymer[:, 2], 0.95))
    z_center = 0.5 * (z_low + z_high)
    below = int(np.sum(polymer[:, 2] < z_center))
    above = int(np.sum(polymer[:, 2] >= z_center))
    chain_com_ratio, chain_orientation_nematic = chain_metrics(
        atoms, coords, box, num_chains
    )
    _, membrane_z_low, membrane_z_high = membrane_relative_z(polymer[:, 2], box[2])
    crosslinkers = pbc_residue_centers(
        atoms,
        coords,
        box,
        re.compile(rf"^{re.escape(crosslinker_resname)}$"),
    )
    if len(crosslinkers):
        xl_xy5 = grid_counts(crosslinkers[:, :2], box[:2], (5, 5)).ravel()
        xl_xy8 = grid_counts(crosslinkers[:, :2], box[:2], (8, 8)).ravel()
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
        xl_xyz5 = grid_counts(
            xl_relative, np.asarray([box[0], box[1], 1.0]), (5, 5, 5)
        ).ravel()
        xl_shape = shape_kappa(crosslinkers)
    else:
        xl_xy5 = xl_xy8 = xl_z10 = xl_xyz5 = np.asarray([], dtype=int)
        xl_shape = 0.0

    return {
        "atoms": len(atoms),
        "polymer_atoms": int(polymer_mask.sum()),
        "box_x": float(box[0]),
        "box_y": float(box[1]),
        "box_z": float(box[2]),
        "poly_xy5_cv": cv(xy5),
        "poly_xy8_cv": cv(xy8),
        "thickness_cv": thickness_cv,
        "thickness_min": thickness_min,
        "thickness_max": thickness_max,
        "inplane_ratio": inplane_anisotropy(polymer),
        "top_bottom_imbalance": abs(above - below) / max(above + below, 1),
        "membrane_z_low": membrane_z_low,
        "membrane_z_high": membrane_z_high,
        "chain_com_inplane_ratio": chain_com_ratio,
        "chain_orientation_nematic": chain_orientation_nematic,
        "n_crosslinkers": int(len(crosslinkers)),
        "xl_xy5_cv": cv(xl_xy5),
        "xl_xy8_cv": cv(xl_xy8),
        "xl_z10_cv": cv(xl_z10),
        "xl_xyz5_cv": cv(xl_xyz5),
        "xl_xy5_occ": int(np.sum(xl_xy5 > 0)) if len(xl_xy5) else 0,
        "xl_xyz5_occ": int(np.sum(xl_xyz5 > 0)) if len(xl_xyz5) else 0,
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
