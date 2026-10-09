from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np


POLICY_VERSION = "dry2d_material_thickness_contract_v1"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def gro_box_nm(path: Path) -> tuple[float, float, float]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Incomplete GRO file: {path}")
    atom_count = int(lines[1].strip())
    fields = lines[2 + atom_count].split()
    if len(fields) != 3:
        raise ValueError("Thickness audit requires an orthorhombic GRO box")
    return tuple(float(value) for value in fields)


def audit_material_thickness(
    path: Path,
    *,
    bins: int = 15,
    minimum_robust_span_fraction: float = 0.0,
    minimum_occupied_bin_fraction: float = 0.0,
    maximum_interior_empty_run: int | None = None,
) -> dict[str, Any]:
    path = path.resolve()
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    box = gro_box_nm(path)
    z_values = np.array(
        [
            float(line[36:44])
            for line in lines[2 : 2 + atom_count]
            if line[5:10].strip().upper() != "CL"
        ],
        dtype=float,
    )
    if z_values.size == 0:
        raise ValueError(f"No non-counterion atoms found in {path}")
    counts = np.zeros(bins, dtype=int)
    for z_nm in z_values:
        index = max(0, min(bins - 1, int(bins * z_nm / box[2])))
        counts[index] += 1
    occupied_indices = np.flatnonzero(counts)
    first_occupied = int(occupied_indices[0])
    last_occupied = int(occupied_indices[-1])
    longest_empty = 0
    current_empty = 0
    for count in counts[first_occupied : last_occupied + 1]:
        if count == 0:
            current_empty += 1
            longest_empty = max(longest_empty, current_empty)
        else:
            current_empty = 0
    robust_low, robust_high = np.quantile(z_values, [0.005, 0.995])
    robust_span = float(robust_high - robust_low)
    robust_fraction = robust_span / box[2]
    occupied_fraction = float(np.count_nonzero(counts) / bins)
    failures: list[str] = []
    if robust_fraction < minimum_robust_span_fraction:
        failures.append("robust_z_span_fraction")
    if occupied_fraction < minimum_occupied_bin_fraction:
        failures.append("occupied_z_bin_fraction")
    if (
        maximum_interior_empty_run is not None
        and longest_empty > maximum_interior_empty_run
    ):
        failures.append("maximum_interior_empty_bin_run")
    return {
        "policy_version": POLICY_VERSION,
        "accepted": not failures,
        "failures": failures,
        "coordinates": str(path),
        "coordinates_sha256": sha256(path),
        "atom_count_without_counterions": int(z_values.size),
        "box_nm": list(box),
        "minimum_z_nm": float(np.min(z_values)),
        "maximum_z_nm": float(np.max(z_values)),
        "raw_z_span_nm": float(np.max(z_values) - np.min(z_values)),
        "robust_quantile_interval": [0.005, 0.995],
        "robust_z_low_nm": float(robust_low),
        "robust_z_high_nm": float(robust_high),
        "robust_z_span_nm": robust_span,
        "robust_z_span_fraction": robust_fraction,
        "bin_count": bins,
        "bin_population": counts.tolist(),
        "occupied_bin_count": int(np.count_nonzero(counts)),
        "occupied_bin_fraction": occupied_fraction,
        "first_occupied_bin": first_occupied,
        "last_occupied_bin": last_occupied,
        "maximum_interior_empty_bin_run": longest_empty,
        "thresholds": {
            "minimum_robust_span_fraction": minimum_robust_span_fraction,
            "minimum_occupied_bin_fraction": minimum_occupied_bin_fraction,
            "maximum_interior_empty_run": maximum_interior_empty_run,
        },
    }


def write_audit(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(path)
