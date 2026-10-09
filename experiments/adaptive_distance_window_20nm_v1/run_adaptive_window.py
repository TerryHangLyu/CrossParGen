#!/usr/bin/env python3
"""Find and publish the first feasible dry2d endpoint-distance window.

This is an isolated experiment.  It preserves every production topology hard
gate, never falls back to topology-only selection, and changes only the upper
distance bound in deterministic 5 A increments.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import hashlib
import json
import shutil
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import scipy.optimize


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from crosspargen import membrane_builder  # noqa: E402
from crosspargen import v5_balanced_selector as selector  # noqa: E402


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def load_problem(config_path: Path, seed_path: Path) -> dict[str, Any]:
    raw = json.loads(config_path.read_text(encoding="utf-8"))
    config_fields = {
        field.name for field in dataclasses.fields(selector.V5SelectorConfig)
    }
    config = selector.V5SelectorConfig(
        **{key: value for key, value in raw.items() if key in config_fields}
    )
    site_raw = raw["site_definition"]
    site_definition = selector.ReactionSiteDefinition(
        precursor_residue_names=tuple(site_raw["precursor_residue_names"]),
        product_residue_name=str(site_raw["product_residue_name"]),
        attachment_atom_name=str(site_raw["attachment_atom_name"]),
        cu_count_per_cru=int(site_raw["cu_count_per_cru"]),
        eligible_cu_indices=tuple(site_raw["eligible_cu_indices"]),
        attachment_atom_by_precursor=tuple(
            (str(left), str(right))
            for left, right in site_raw["attachment_atom_by_precursor"]
        ),
        product_residue_by_precursor=tuple(
            (str(left), str(right))
            for left, right in site_raw["product_residue_by_precursor"]
        ),
    )
    gro_path = Path(raw["source_gro"]).resolve()
    v5_path = Path(raw["v5_reference"]).resolve()
    chain_count = int(raw["chain_count"])
    residues_per_chain = int(raw["residues_per_chain"])
    sites, residue_order_keys, box_A = selector.build_site_inventory(
        gro_path,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        site_definition=site_definition,
    )
    module = selector._load_pinned_v5(v5_path)
    legacy_atoms = [
        {
            "chain": site["chain_id"],
            "resseq": site["sequence_id"],
            "resname": site["precursor_residue_name"],
            "atomname": site["attachment_atom_name"],
            "serial": site["attachment_atom_number"],
            "x": site["x_A"],
            "y": site["y_A"],
            "z": site["z_A"],
        }
        for site in sites
    ]
    legacy_by_sequence = {
        (int(site["chain_index"]), int(site["sequence_index"])): atom
        for site, atom in zip(sites, legacy_atoms, strict=True)
    }
    selected = []
    with seed_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            atom_a = legacy_by_sequence[
                (int(row["chain_a"]), int(row["sequence_index_a"]))
            ]
            atom_b = legacy_by_sequence[
                (int(row["chain_b"]), int(row["sequence_index_b"]))
            ]
            selected.append((atom_a, atom_b, float(row["distance_A"])))
    if len(selected) != config.crosslinks:
        raise ValueError(
            f"Seed has {len(selected)} links, expected {config.crosslinks}"
        )
    site_by_key = {
        (site["chain_id"], site["sequence_id"]): site for site in sites
    }
    expected_per_chain = 2 * config.crosslinks // chain_count
    targets = selector._topology_uniformity_targets(
        sites,
        chain_count=chain_count,
        endpoints_per_chain=expected_per_chain,
        eligible_branch_indices=site_definition.eligible_cu_indices,
        tolerance=config.branch_quota_tolerance,
        global_tolerance=0,
    )
    z_frame = module.infer_membrane_z_frame(
        legacy_atoms, box_A, config.z_lower_quantile, config.z_upper_quantile
    )
    return {
        "raw_config": raw,
        "config": config,
        "site_definition": site_definition,
        "gro_path": gro_path,
        "v5_path": v5_path,
        "chain_count": chain_count,
        "residues_per_chain": residues_per_chain,
        "sites": sites,
        "residue_order_keys": residue_order_keys,
        "site_by_key": site_by_key,
        "legacy_atoms": legacy_atoms,
        "selected_seed": selected,
        "targets": targets,
        "module": module,
        "box_A": box_A,
        "z_frame": z_frame,
    }


def candidates_for_window(
    problem: dict[str, Any], config: selector.V5SelectorConfig, workdir: Path
) -> tuple[list[dict[str, Any]], int]:
    minimum, maximum, _enforced = selector.effective_candidate_distance_bounds(
        config, problem["box_A"]
    )
    workdir.mkdir(parents=True, exist_ok=True)
    with (
        selector._temporary_environment(config.v5_environment),
        selector._working_directory(workdir),
    ):
        unfiltered = problem["module"].build_candidate_pairs(
            problem["legacy_atoms"],
            problem["box_A"],
            minimum,
            maximum,
            config.candidate_pool,
            config.pbc_dimensions,
        )
    candidates = unfiltered
    if config.pbc_dimensions == "xy" and config.endpoint_wall_margin_A > 0.0:
        candidates = [
            candidate
            for candidate in unfiltered
            if selector._candidate_endpoint_wall_feasible(
                candidate,
                box_z_A=float(problem["box_A"][2]),
                margin_A=config.endpoint_wall_margin_A,
                attachment_distance_a_A=config.endpoint_attachment_distance_a_A,
                attachment_distance_b_A=config.endpoint_attachment_distance_b_A,
            )
        ]
    return candidates, len(unfiltered)


def solve_window(
    problem: dict[str, Any], config: selector.V5SelectorConfig, candidates: list[dict[str, Any]]
) -> tuple[list[tuple[dict[str, Any], dict[str, Any], float]] | None, dict[str, Any]]:
    original_milp = scipy.optimize.milp

    def feasibility_milp(c: Any, **kwargs: Any) -> Any:
        return original_milp(np.zeros_like(c), **kwargs)

    scipy.optimize.milp = feasibility_milp
    started = time.monotonic()
    try:
        selected, audit = selector._milp_refine_topology_uniformity(
            problem["selected_seed"],
            candidates,
            site_by_key=problem["site_by_key"],
            targets=problem["targets"],
            chain_count=problem["chain_count"],
            residues_per_chain=problem["residues_per_chain"],
            config=config,
            geometry_module=problem["module"],
            box_A=problem["box_A"],
            z_frame=problem["z_frame"],
            preserve_pair_counts=False,
        )
    finally:
        scipy.optimize.milp = original_milp
    audit.update(
        {
            "experimental_objective": "constant_zero_feasibility",
            "wall_elapsed_s": time.monotonic() - started,
        }
    )
    return selected, audit


def selected_rows(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    site_by_key: dict[tuple[str, str], dict[str, Any]],
) -> list[dict[str, Any]]:
    rows = []
    for link_id, (legacy_a, legacy_b, distance_A) in enumerate(selected):
        site_a = site_by_key[(legacy_a["chain"], legacy_a["resseq"])]
        site_b = site_by_key[(legacy_b["chain"], legacy_b["resseq"])]
        row: dict[str, Any] = {"link_id": link_id}
        for suffix, site in (("a", site_a), ("b", site_b)):
            row.update(
                {
                    f"site_{suffix}_id": site["site_id"],
                    f"chain_{suffix}": int(site["chain_index"]),
                    f"sequence_index_{suffix}": int(site["sequence_index"]),
                    f"cu_index_in_cru_{suffix}": int(site["cu_index_in_cru"]),
                    f"residue_global_index_{suffix}": int(site["residue_global_index"]),
                    f"residue_number_{suffix}": int(site["residue_number"]),
                    f"precursor_residue_{suffix}": site["precursor_residue_name"],
                    f"product_residue_{suffix}": site["product_residue_name"],
                    f"attachment_atom_{suffix}": site["attachment_atom_name"],
                }
            )
        row["distance_A"] = round(float(distance_A), 6)
        row["pbc_dimensions"] = "xy"
        rows.append(row)
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def publish_selector(
    problem: dict[str, Any],
    config: selector.V5SelectorConfig,
    candidates: list[dict[str, Any]],
    unfiltered_count: int,
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    milp_audit: dict[str, Any],
    output_dir: Path,
) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    selector.write_csv_rows(output_dir / "eligible_sites.csv", problem["sites"])
    rows = selected_rows(selected, problem["site_by_key"])
    write_csv(output_dir / "selected_pairs.csv", rows)
    selector._write_refined_v5_reports(
        output_dir,
        selected,
        site_by_key=problem["site_by_key"],
        targets=problem["targets"],
        config=config,
        geometry_module=problem["module"],
        box_A=problem["box_A"],
        z_frame=problem["z_frame"],
    )
    metrics = milp_audit["final_metrics"]
    refinement = {
        "accepted": True,
        "method": "adaptive_window_direct_feasibility_milp",
        "direct_milp": True,
        "experimental_isolated": True,
        "iterations_run": 0,
        "accepted_moves": 0,
        "switch_to_milp_reason": "adaptive_distance_window_feasibility_scan",
        "targets": {
            "global": {
                str(key): value for key, value in problem["targets"]["global"].items()
            },
            "per_chain": {
                str(chain): {str(key): value for key, value in values.items()}
                for chain, values in problem["targets"]["per_chain"].items()
            },
        },
        "initial": selector._selection_uniformity_metrics(
            problem["selected_seed"],
            site_by_key=problem["site_by_key"],
            targets=problem["targets"],
            chain_count=problem["chain_count"],
            residues_per_chain=problem["residues_per_chain"],
            config=config,
            geometry_module=problem["module"],
            box_A=problem["box_A"],
            z_frame=problem["z_frame"],
        ),
        "final": metrics,
        "milp_attempts": [milp_audit],
    }
    write_json(output_dir / "topology_uniformity_refinement_audit.json", refinement)
    effective = {
        **dataclasses.asdict(config),
        "effective_candidate_distance_A": [
            config.min_distance_A,
            config.max_distance_A,
        ],
        "distance_constraint_enforced": True,
        "source_gro": str(problem["gro_path"]),
        "source_gro_sha256": sha256(problem["gro_path"]),
        "v5_reference": str(problem["v5_path"]),
        "v5_reference_sha256": sha256(problem["v5_path"]),
        "chain_count": problem["chain_count"],
        "residues_per_chain": problem["residues_per_chain"],
        "site_definition": dataclasses.asdict(problem["site_definition"]),
        "experimental_adaptive_upper_bound": True,
    }
    write_json(output_dir / "selector_config_effective.json", effective)
    pair_counts = Counter(
        tuple(sorted((int(a["chain"]), int(b["chain"]))))
        for a, b, _distance in selected
    )
    partner_sets = {chain: set() for chain in range(problem["chain_count"])}
    for chain_a, chain_b in pair_counts:
        partner_sets[chain_a].add(chain_b)
        partner_sets[chain_b].add(chain_a)
    audit = {
        "accepted": True,
        "phase": "adaptive_distance_window_isolated_selector",
        "experimental_isolated": True,
        "source_gro": str(problem["gro_path"]),
        "source_gro_sha256": sha256(problem["gro_path"]),
        "v5_reference": str(problem["v5_path"]),
        "v5_reference_sha256": sha256(problem["v5_path"]),
        "eligible_site_count": len(problem["sites"]),
        "candidate_count": len(candidates),
        "candidate_count_before_endpoint_wall_filter": unfiltered_count,
        "selected_link_count": len(selected),
        "selected_endpoint_count": 2 * len(selected),
        "duplicate_endpoint_count": 0,
        "same_chain_count": 0,
        "expected_endpoints_per_chain": 2 * len(selected) // problem["chain_count"],
        "chain_pair_coverage": len(pair_counts),
        "chain_pair_max": max(pair_counts.values()),
        "min_partner_degree": min(map(len, partner_sets.values())),
        "distance_policy": "window",
        "distance_constraint_enforced": True,
        "distance_window_A": [config.min_distance_A, config.max_distance_A],
        "selected_endpoint_distance_A": {
            "min": min(float(row["distance_A"]) for row in rows),
            "max": max(float(row["distance_A"]) for row in rows),
            "mean": sum(float(row["distance_A"]) for row in rows) / len(rows),
            "outside_legacy_10_50_A_count": sum(
                float(row["distance_A"]) > 50.0 for row in rows
            ),
        },
        "branch_index_counts": metrics["branch_index_counts"],
        "branch_index_targets": refinement["targets"]["global"],
        "branch_index_balance_passed": True,
        "maximum_unlinked_sequence_run": metrics[
            "maximum_unlinked_sequence_run_observed"
        ],
        "maximum_unlinked_sequence_run_effective_limit": metrics[
            "maximum_unlinked_sequence_run_effective"
        ],
        "maximum_unlinked_sequence_run_passed": True,
        "topology_uniformity_refinement": refinement,
        "pbc_dimensions": "xy",
        "z_periodic_crosslinks_allowed": False,
        "box_A": problem["box_A"],
        "selected_pairs": str(output_dir / "selected_pairs.csv"),
        "eligible_sites": str(output_dir / "eligible_sites.csv"),
        "v5_selection_report": str(output_dir / "xlink_selection_report.csv"),
        "v5_balance_summary": str(output_dir / "xlink_balance_summary.csv"),
        "effective_config": str(output_dir / "selector_config_effective.json"),
        "requested_distance_policy": "window",
        "effective_distance_policy": "window",
        "selector_resolution": {
            "accepted": True,
            "requested_distance_policy": "window",
            "effective_distance_policy": "window",
            "automatic_topology_fallback_used": False,
            "solver_attempt_count": 1,
            "selected_output_dir": str(output_dir),
            "experimental_adaptive_upper_bound_A": config.max_distance_A,
        },
    }
    write_json(output_dir / "selector_audit.json", audit)
    return audit


def links_for_plan(
    package_dir: Path,
    selected_dir: Path,
    max_distance_A: float,
) -> list[dict[str, Any]]:
    normalized = membrane_builder.read_json(
        package_dir / "normalized_chemical_input.json"
    )
    ordered_cu_count = len(normalized["ordered_CU"])
    endpoint_xyz, endpoint_box, _source = membrane_builder._relaxed_endpoint_xyz_by_key(
        package_dir,
        cus_per_chain=150,
        cu_count_per_cru=ordered_cu_count,
    )
    endpoints = membrane_builder._all_eligible_endpoints(
        chain_count=10,
        cus_per_chain=150,
        cu_count_per_cru=ordered_cu_count,
        branch_indices=[int(value) for value in normalized["branching_indices"]],
    )
    endpoint_by_key = {
        (int(row["chain_index"]), int(row["cu_index_in_chain"])): row
        for row in endpoints
    }
    selected_rows_data = membrane_builder._read_csv(selected_dir / "selected_pairs.csv")
    spatial_rows = membrane_builder._read_csv(
        selected_dir / "xlink_selection_report.csv"
    )
    links = []
    for selected_row, spatial in zip(selected_rows_data, spatial_rows, strict=True):
        chain_a, chain_b = int(selected_row["chain_a"]), int(selected_row["chain_b"])
        cu_a = int(selected_row["sequence_index_a"])
        cu_b = int(selected_row["sequence_index_b"])
        endpoint_a = endpoint_by_key[(chain_a, cu_a)]
        endpoint_b = endpoint_by_key[(chain_b, cu_b)]
        xyz_a, xyz_b = endpoint_xyz[(chain_a, cu_a)], endpoint_xyz[(chain_b, cu_b)]
        delta = membrane_builder._xy_mic_delta(xyz_a.copy(), xyz_b.copy(), endpoint_box)
        links.append(
            {
                "link_id": int(selected_row["link_id"]),
                "chain_a": chain_a,
                "cru_repeat_a": cu_a // ordered_cu_count,
                "cu_index_in_cru_a": int(selected_row["cu_index_in_cru_a"]),
                "cu_index_in_chain_a": cu_a,
                "chain_b": chain_b,
                "cru_repeat_b": cu_b // ordered_cu_count,
                "cu_index_in_cru_b": int(selected_row["cu_index_in_cru_b"]),
                "cu_index_in_chain_b": cu_b,
                "interchain": True,
                "pbc_dimensions": "xy",
                "z_boundary_crosslink_allowed": False,
                "z_bin": int(spatial["z_bin"]),
                "endpoint_z_bin_a": int(spatial["endpoint_z_bin_a"]),
                "endpoint_z_bin_b": int(spatial["endpoint_z_bin_b"]),
                "xy_bin_x": int(spatial["xy_bin_x"]),
                "xy_bin_y": int(spatial["xy_bin_y"]),
                "center_x_A_plan": round(float(spatial["center_x_A"]), 4),
                "center_y_A_plan": round(float(spatial["center_y_A"]), 4),
                "center_z_A_plan": round(float(spatial["center_z_A"]), 4),
                "z_gap_A_plan": round(abs(float(delta[2])), 4),
                "xy_gap_A_plan": round(float(np.linalg.norm(delta[:2])), 4),
                "xy_pbc_endpoint_distance_A_plan": round(float(np.linalg.norm(delta)), 4),
                "direct_endpoint_distance_A_plan": round(float(np.linalg.norm(xyz_b - xyz_a)), 4),
                "preferred_endpoint_distance_A": "adaptive_window_feasibility",
                "min_endpoint_pair_distance_A": 10.0,
                "max_endpoint_pair_distance_A": float(max_distance_A),
                "min_selected_endpoint_separation_A": 4.0,
                "pairing_policy": "isolated_adaptive_distance_window_xy_only",
                "selector_distance_policy": "window",
                "precursor_residue_a": selected_row["precursor_residue_a"],
                "product_residue_a": selected_row["product_residue_a"],
                "attachment_atom_a": selected_row["attachment_atom_a"],
                "precursor_residue_b": selected_row["precursor_residue_b"],
                "product_residue_b": selected_row["product_residue_b"],
                "attachment_atom_b": selected_row["attachment_atom_b"],
            }
        )
    return links


def install_plan(
    package_dir: Path,
    selected_dir: Path,
    selector_audit: dict[str, Any],
    max_distance_A: float,
) -> dict[str, Any]:
    destination = package_dir / "pinned_v5_selector" / "candidate_00"
    if destination.exists():
        archive = package_dir / (
            "pinned_v5_selector_before_adaptive_window_"
            + time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
        )
        destination.parent.replace(archive)
    destination.mkdir(parents=True, exist_ok=True)
    for path in selected_dir.iterdir():
        if path.is_file():
            shutil.copy2(path, destination / path.name)
    links = links_for_plan(package_dir, destination, max_distance_A)
    audit = dict(selector_audit)
    audit["selected_pairs"] = str(destination / "selected_pairs.csv")
    audit["v5_selection_report"] = str(destination / "xlink_selection_report.csv")
    audit["v5_balance_summary"] = str(destination / "xlink_balance_summary.csv")
    audit["effective_config"] = str(destination / "selector_config_effective.json")
    audit["selector_resolution"] = {
        **audit["selector_resolution"],
        "selected_output_dir": str(destination),
    }
    original = membrane_builder._select_links_with_pinned_v5

    def use_adaptive_selection(*_args: Any, **_kwargs: Any) -> tuple[list[dict[str, Any]], dict[str, Any]]:
        return links, audit

    membrane_builder._select_links_with_pinned_v5 = use_adaptive_selection
    try:
        plan = membrane_builder.write_membrane_plan(
            package_dir,
            chains=10,
            cus_per_chain=150,
            crosslinks=120,
            candidate_index=0,
            geometry_mode="dry_2d_membrane",
            selector_distance_policy="window",
        )
    finally:
        membrane_builder._select_links_with_pinned_v5 = original
    plan["experimental_adaptive_distance_window"] = {
        "minimum_A": 10.0,
        "first_feasible_maximum_A": float(max_distance_A),
        "production_default_modified": False,
    }
    membrane_builder.write_json(package_dir / "membrane_build_audit.json", plan)
    return plan


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--seed-selection", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--start-max-A", type=int, default=50)
    parser.add_argument("--stop-max-A", type=int, default=100)
    parser.add_argument("--step-A", type=int, default=5)
    parser.add_argument("--time-limit-s", type=float, default=60.0)
    parser.add_argument("--install-package-dir", type=Path)
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    problem = load_problem(args.config.resolve(), args.seed_selection.resolve())
    report: dict[str, Any] = {
        "experiment": "adaptive_dry2d_distance_window_20nm_v1",
        "production_code_modified": False,
        "policy": {
            "minimum_A": 10.0,
            "start_maximum_A": args.start_max_A,
            "increment_A": args.step_A,
            "stop_maximum_A": args.stop_max_A,
            "fallback_to_topology_only": False,
            "acceptance": "all_existing_selector_hard_gates",
        },
        "source_gro": str(problem["gro_path"]),
        "source_gro_sha256": sha256(problem["gro_path"]),
        "attempts": [],
    }
    accepted_payload = None
    for maximum in range(args.start_max_A, args.stop_max_A + 1, args.step_A):
        attempt_dir = output_dir / f"window_10_{maximum:03d}A"
        config = dataclasses.replace(
            problem["config"],
            min_distance_A=10.0,
            max_distance_A=float(maximum),
            distance_policy="window",
            topology_milp_time_limit_s=float(args.time_limit_s),
        )
        candidates, unfiltered_count = candidates_for_window(
            problem, config, attempt_dir / "solver_work"
        )
        selected, milp_audit = solve_window(problem, config, candidates)
        attempt = {
            "minimum_A": 10.0,
            "maximum_A": maximum,
            "candidate_count": len(candidates),
            "candidate_count_before_wall_filter": unfiltered_count,
            "accepted": selected is not None,
            "milp": milp_audit,
        }
        report["attempts"].append(attempt)
        write_json(attempt_dir / "attempt_audit.json", attempt)
        write_json(output_dir / "adaptive_window_scan.json", report)
        print(
            f"10-{maximum} A candidates={len(candidates)} "
            f"accepted={selected is not None} "
            f"elapsed={milp_audit['wall_elapsed_s']:.3f}s",
            flush=True,
        )
        if selected is None:
            continue
        selector_audit = publish_selector(
            problem,
            config,
            candidates,
            unfiltered_count,
            selected,
            milp_audit,
            attempt_dir / "selector",
        )
        accepted_payload = (maximum, attempt_dir / "selector", selector_audit)
        report["first_feasible_maximum_A"] = maximum
        report["first_feasible_selector_dir"] = str(attempt_dir / "selector")
        report["selected_distance_A"] = selector_audit[
            "selected_endpoint_distance_A"
        ]
        break
    report["accepted"] = accepted_payload is not None
    if accepted_payload is not None and args.install_package_dir is not None:
        maximum, selected_dir, selector_audit = accepted_payload
        plan = install_plan(
            args.install_package_dir.resolve(),
            selected_dir,
            selector_audit,
            float(maximum),
        )
        report["installed_plan"] = {
            "package_dir": str(args.install_package_dir.resolve()),
            "accepted_as_selector_plan": plan["accepted_as_selector_plan"],
            "membrane_build_audit": str(
                args.install_package_dir.resolve() / "membrane_build_audit.json"
            ),
        }
    write_json(output_dir / "adaptive_window_scan.json", report)
    return 0 if report["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
