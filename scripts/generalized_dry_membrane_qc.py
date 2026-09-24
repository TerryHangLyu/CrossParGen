from __future__ import annotations

import argparse
import csv
import importlib.util
import os
import re
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
REFERENCE = PROJECT_ROOT / "Algorithms_for_building_2D_membrane" / "dry_membrane_qc_v5.py"
SPEC = importlib.util.spec_from_file_location("xpoly_dry_membrane_qc_v5", REFERENCE)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load reference dry membrane QC: {REFERENCE}")
REF = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REF)


def summary_metrics(path: Path, crosslinker_resname: str) -> dict[str, float | int]:
    atoms, coords, box = REF.read_gro(path)
    polymer_mask = np.array(
        [atom["resname"] not in {"SOL", "CL"} for atom in atoms], dtype=bool
    )
    polymer = coords[polymer_mask]
    if len(polymer) == 0:
        raise ValueError(f"No polymer atoms found in {path}")

    xy5 = REF.grid_counts(polymer[:, :2], box[:2], (5, 5)).ravel()
    xy8 = REF.grid_counts(polymer[:, :2], box[:2], (8, 8)).ravel()
    thick_cv, thick_min, thick_max = REF.robust_thickness_cv(polymer, box, bins=5)
    inplane_ratio = REF.inplane_anisotropy(polymer)
    z_low = float(np.quantile(polymer[:, 2], 0.05))
    z_high = float(np.quantile(polymer[:, 2], 0.95))
    z_center = 0.5 * (z_low + z_high)
    below = int(np.sum(polymer[:, 2] < z_center))
    above = int(np.sum(polymer[:, 2] >= z_center))
    top_bottom_imbalance = abs(above - below) / max(above + below, 1)
    num_chains = int(os.environ.get("Num_of_Chain", "10"))
    chain_com_ratio, chain_orientation_nematic = REF.chain_metrics(
        atoms, coords, box, num_chains
    )

    _, membrane_z_low, membrane_z_high = REF.membrane_relative_z(
        polymer[:, 2], box[2]
    )
    xl = REF.pbc_residue_centers(
        atoms, coords, box, re.compile(rf"^{re.escape(crosslinker_resname)}$")
    )
    if len(xl):
        xl_xy5 = REF.grid_counts(xl[:, :2], box[:2], (5, 5)).ravel()
        xl_xy8 = REF.grid_counts(xl[:, :2], box[:2], (8, 8)).ravel()
        wrapped_z = np.sort(np.mod(polymer[:, 2], box[2]))
        gaps = np.diff(np.r_[wrapped_z, wrapped_z[0] + box[2]])
        start = float(wrapped_z[(int(np.argmax(gaps)) + 1) % len(wrapped_z)])
        xl_unwrapped = np.mod(xl[:, 2] - start, box[2])
        xl_z_rel = np.clip(
            (xl_unwrapped - membrane_z_low)
            / max(membrane_z_high - membrane_z_low, 1.0e-12),
            0.0,
            1.0 - 1.0e-12,
        )
        xl_z10 = REF.grid_counts(xl_z_rel[:, None], np.array([1.0]), (10,)).ravel()
        xl_relative = np.column_stack((xl[:, 0], xl[:, 1], xl_z_rel))
        xl_xyz5 = REF.grid_counts(
            xl_relative, np.array([box[0], box[1], 1.0]), (5, 5, 5)
        ).ravel()
        xl_shape = REF.shape_kappa(xl)
    else:
        xl_xy5 = xl_xy8 = xl_z10 = xl_xyz5 = np.array([], dtype=int)
        xl_shape = 0.0

    return {
        "atoms": len(atoms),
        "polymer_atoms": int(polymer_mask.sum()),
        "box_x": float(box[0]),
        "box_y": float(box[1]),
        "box_z": float(box[2]),
        "poly_xy5_cv": REF.cv(xy5),
        "poly_xy8_cv": REF.cv(xy8),
        "thickness_cv": thick_cv,
        "thickness_min": thick_min,
        "thickness_max": thick_max,
        "inplane_ratio": inplane_ratio,
        "top_bottom_imbalance": top_bottom_imbalance,
        "membrane_z_low": membrane_z_low,
        "membrane_z_high": membrane_z_high,
        "chain_com_inplane_ratio": chain_com_ratio,
        "chain_orientation_nematic": chain_orientation_nematic,
        "n_crosslinkers": int(len(xl)),
        "xl_xy5_cv": REF.cv(xl_xy5),
        "xl_xy8_cv": REF.cv(xl_xy8),
        "xl_z10_cv": REF.cv(xl_z10),
        "xl_xyz5_cv": REF.cv(xl_xyz5),
        "xl_xy5_occ": int(np.sum(xl_xy5 > 0)) if len(xl_xy5) else 0,
        "xl_xyz5_occ": int(np.sum(xl_xyz5 > 0)) if len(xl_xyz5) else 0,
        "xl_shape_kappa": xl_shape,
        "crosslinker_resname": crosslinker_resname,
    }


def score(metrics: dict[str, float | int]) -> float:
    m = metrics
    return float(
        2.0 * m["poly_xy5_cv"]
        + 1.0 * m["poly_xy8_cv"]
        + 2.0 * m["thickness_cv"]
        + 1.5 * max(0.0, m["inplane_ratio"] - 1.0)
        + 0.5 * m["top_bottom_imbalance"]
        + 1.5 * m["xl_xy5_cv"]
        + 1.0 * m["xl_xy8_cv"]
        + 2.0 * m["xl_z10_cv"]
        + 1.5 * m["xl_xyz5_cv"]
        + 0.8 * m["xl_shape_kappa"]
        + 0.8 * m["chain_pair_cv"]
        + 0.2 * m["chain_pair_max"]
        + 1.0 * (1.0 - m["chain_pair_coverage_fraction"])
        + 0.2 * max(0.0, 9.0 - m["min_partner_degree"])
        + 0.5 * m["seq_bin_cv"]
        + 2.0 * m["chain_endpoint_cv"]
        + 0.8 * (1.0 - m["xl_xyz5_occ"] / 125.0)
        + 0.15 * max(0.0, m["chain_com_inplane_ratio"] - 1.0)
        + 0.15 * m["chain_orientation_nematic"]
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gro", required=True, type=Path)
    parser.add_argument("--label", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--xlink-summary", type=Path)
    parser.add_argument("--crosslinker-resname", default="XLK")
    args = parser.parse_args()

    metrics = summary_metrics(args.gro, args.crosslinker_resname)
    metrics.update(REF.topology_metrics(args.xlink_summary))
    metrics["score"] = score(metrics)
    metrics["label"] = args.label
    fields = ["label", "score"] + [
        key for key in sorted(metrics) if key not in {"label", "score"}
    ]
    need_header = not args.out.exists() or args.out.stat().st_size == 0
    with args.out.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        if need_header:
            writer.writeheader()
        writer.writerow({key: metrics.get(key, "") for key in fields})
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
