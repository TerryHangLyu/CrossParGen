from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_json


def fit_harmonic_angle_scan(
    scan_audit: Path,
    *,
    expected_class_tuple: tuple[str, str, str],
    minimum_r_squared: float = 0.98,
    maximum_residual_kj_mol: float = 2.0,
) -> dict[str, Any]:
    source = json.loads(scan_audit.read_text(encoding="utf-8"))
    steps = source.get("steps", [])
    angles_degrees = np.asarray(
        [float(row["target_value_degrees"]) for row in steps], dtype=float
    )
    energies = np.asarray(
        [float(row["relative_qm_energy_kj_mol"]) for row in steps], dtype=float
    )
    angles_radians = np.radians(angles_degrees)
    quadratic, linear, constant = np.polyfit(angles_radians, energies, 2)
    equilibrium_radians = -linear / (2.0 * quadratic)
    force_constant = 2.0 * quadratic
    fitted = (
        quadratic * angles_radians**2 + linear * angles_radians + constant
    )
    residual = fitted - energies
    denominator = np.sum((energies - np.mean(energies)) ** 2)
    r_squared = 1.0 - np.sum(residual**2) / denominator
    maximum_residual = float(np.max(np.abs(residual)))
    checks = {
        "source_scan_accepted": bool(source.get("accepted")),
        "source_is_angle_scan": source.get("expected_coordinate_kind") == "angle",
        "at_least_five_points": len(steps) >= 5,
        "positive_force_constant": bool(force_constant > 0.0),
        "equilibrium_inside_scan_range": bool(
            float(np.min(angles_radians))
            <= equilibrium_radians
            <= float(np.max(angles_radians))
        ),
        "r_squared_meets_threshold": bool(r_squared >= minimum_r_squared),
        "maximum_residual_meets_threshold": bool(
            maximum_residual <= maximum_residual_kj_mol
        ),
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "qm_relaxed_scan_harmonic_angle_fit",
        "scan_audit": str(scan_audit),
        "expected_class_tuple": " ".join(expected_class_tuple),
        "point_count": len(steps),
        "equilibrium_angle_degrees": float(np.degrees(equilibrium_radians)),
        "force_constant_kj_mol_rad2": float(force_constant),
        "r_squared": float(r_squared),
        "rmse_kj_mol": float(np.sqrt(np.mean(residual**2))),
        "maximum_absolute_residual_kj_mol": maximum_residual,
        "minimum_r_squared": minimum_r_squared,
        "maximum_allowed_residual_kj_mol": maximum_residual_kj_mol,
        "checks": checks,
        "accepted": all(checks.values()),
        "provenance": (
            "Quadratic least-squares fit to every accepted point of the stitched "
            "B3LYP/6-311G(d,p) SMD(water) relaxed angle scan."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fit a GROMACS harmonic angle to an accepted QM relaxed scan."
    )
    parser.add_argument("--scan-audit", type=Path, required=True)
    parser.add_argument("--expected-class-tuple", nargs=3, required=True)
    parser.add_argument("--minimum-r-squared", type=float, default=0.98)
    parser.add_argument("--maximum-residual-kj-mol", type=float, default=2.0)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = fit_harmonic_angle_scan(
        args.scan_audit,
        expected_class_tuple=tuple(args.expected_class_tuple),
        minimum_r_squared=args.minimum_r_squared,
        maximum_residual_kj_mol=args.maximum_residual_kj_mol,
    )
    write_json(args.out_json, audit)
    print(json.dumps({"accepted": audit["accepted"], "r_squared": audit["r_squared"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
