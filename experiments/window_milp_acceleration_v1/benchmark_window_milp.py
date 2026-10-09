#!/usr/bin/env python3
"""Benchmark deterministic candidate-graph reduction for the window MILP.

This is an isolated experiment. It calls the production MILP and its complete
hard-gate validator, but it does not modify production selector behavior.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import hashlib
import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from crosspargen import v5_balanced_selector as selector  # noqa: E402


def _site_key(atom: dict[str, Any]) -> tuple[str, str]:
    return str(atom["chain"]), str(atom["resseq"])


def _edge_key(
    candidate: dict[str, Any],
) -> tuple[tuple[str, str], tuple[str, str]]:
    return tuple(  # type: ignore[return-value]
        sorted((_site_key(candidate["a"]), _site_key(candidate["b"])))
    )


def _selected_edge_keys(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
) -> set[tuple[tuple[str, str], tuple[str, str]]]:
    return {
        tuple(sorted((_site_key(atom_a), _site_key(atom_b))))
        for atom_a, atom_b, _distance in selected
    }


def _deduplicate(candidates: list[dict[str, Any]]) -> list[dict[str, Any]]:
    unique: dict[
        tuple[tuple[str, str], tuple[str, str]], dict[str, Any]
    ] = {}
    for candidate in candidates:
        key = _edge_key(candidate)
        previous = unique.get(key)
        if previous is None or float(candidate["dist"]) < float(previous["dist"]):
            unique[key] = candidate
    return [unique[key] for key in sorted(unique)]


def reduce_candidates(
    candidates: list[dict[str, Any]],
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    *,
    per_endpoint_partner_k: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Keep deterministic nearest alternatives for every endpoint/partner chain.

    The initial selected edges are always retained. A feasible solution in this
    reduced graph is also feasible in the full candidate graph and is accepted
    only after the production hard-gate validator succeeds.
    """

    deduplicated = _deduplicate(candidates)
    by_endpoint_partner: dict[
        tuple[tuple[str, str], str], list[dict[str, Any]]
    ] = defaultdict(list)
    for candidate in deduplicated:
        atom_a, atom_b = candidate["a"], candidate["b"]
        by_endpoint_partner[(_site_key(atom_a), str(atom_b["chain"]))].append(
            candidate
        )
        by_endpoint_partner[(_site_key(atom_b), str(atom_a["chain"]))].append(
            candidate
        )

    keep = _selected_edge_keys(selected)
    for group in by_endpoint_partner.values():
        group.sort(key=lambda row: (float(row["dist"]), _edge_key(row)))
        keep.update(_edge_key(row) for row in group[:per_endpoint_partner_k])

    reduced = [row for row in deduplicated if _edge_key(row) in keep]
    endpoint_degrees: dict[tuple[str, str], int] = defaultdict(int)
    pair_counts: dict[tuple[str, str], int] = defaultdict(int)
    for candidate in reduced:
        atom_a, atom_b = candidate["a"], candidate["b"]
        endpoint_degrees[_site_key(atom_a)] += 1
        endpoint_degrees[_site_key(atom_b)] += 1
        pair = tuple(sorted((str(atom_a["chain"]), str(atom_b["chain"]))))
        pair_counts[pair] += 1
    return reduced, {
        "strategy": "nearest_per_endpoint_partner_chain_plus_initial_edges",
        "per_endpoint_partner_k": per_endpoint_partner_k,
        "full_candidate_count": len(deduplicated),
        "reduced_candidate_count": len(reduced),
        "retained_fraction": len(reduced) / max(1, len(deduplicated)),
        "covered_endpoint_count": len(endpoint_degrees),
        "minimum_covered_endpoint_degree": min(endpoint_degrees.values(), default=0),
        "covered_chain_pair_count": len(pair_counts),
        "minimum_chain_pair_candidate_count": min(pair_counts.values(), default=0),
        "initial_edge_count": len(_selected_edge_keys(selected)),
        "initial_edges_retained": len(_selected_edge_keys(selected) & keep),
        "safety": (
            "A returned solution is a subset of the original candidate graph "
            "and passes the unchanged production hard-gate validator."
        ),
    }


def _load_inputs(config_path: Path) -> tuple[
    Path,
    Path,
    int,
    int,
    selector.ReactionSiteDefinition,
    selector.V5SelectorConfig,
]:
    raw = json.loads(config_path.read_text(encoding="utf-8"))
    config_fields = {
        field.name for field in dataclasses.fields(selector.V5SelectorConfig)
    }
    config_values = {key: value for key, value in raw.items() if key in config_fields}
    config = selector.V5SelectorConfig(**config_values)
    site_raw = raw["site_definition"]
    site_definition = selector.ReactionSiteDefinition(
        precursor_residue_names=tuple(site_raw["precursor_residue_names"]),
        product_residue_name=str(site_raw["product_residue_name"]),
        attachment_atom_name=str(site_raw["attachment_atom_name"]),
        cu_count_per_cru=int(site_raw["cu_count_per_cru"]),
        eligible_cu_indices=tuple(
            int(value) for value in site_raw["eligible_cu_indices"]
        ),
        attachment_atom_by_precursor=tuple(
            (str(left), str(right))
            for left, right in site_raw.get("attachment_atom_by_precursor", [])
        ),
        product_residue_by_precursor=tuple(
            (str(left), str(right))
            for left, right in site_raw.get("product_residue_by_precursor", [])
        ),
    )
    return (
        Path(raw["source_gro"]).resolve(),
        Path(raw["v5_reference"]).resolve(),
        int(raw["chain_count"]),
        int(raw["residues_per_chain"]),
        site_definition,
        config,
    )


def capture_problem(
    *,
    config_path: Path,
    capture_dir: Path,
    seed_selection_path: Path,
    source_gro_override: Path | None,
    v5_path_override: Path | None,
) -> dict[str, Any]:
    gro, v5_path, chain_count, residues_per_chain, site_definition, config = (
        _load_inputs(config_path)
    )
    if source_gro_override is not None:
        gro = source_gro_override.resolve()
    if v5_path_override is not None:
        v5_path = v5_path_override.resolve()
    started = time.monotonic()
    capture_dir.mkdir(parents=True, exist_ok=True)
    sites, residue_order_keys, box_A = selector.build_site_inventory(
        gro,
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
    minimum, maximum, _enforced = selector.effective_candidate_distance_bounds(
        config, box_A
    )
    with (
        selector._temporary_environment(config.v5_environment),
        selector._working_directory(capture_dir),
    ):
        candidates = module.build_candidate_pairs(
            legacy_atoms,
            box_A,
            minimum,
            maximum,
            config.candidate_pool,
            config.pbc_dimensions,
        )
    if config.pbc_dimensions == "xy" and config.endpoint_wall_margin_A > 0.0:
        candidates = [
            candidate
            for candidate in candidates
            if selector._candidate_endpoint_wall_feasible(
                candidate,
                box_z_A=float(box_A[2]),
                margin_A=config.endpoint_wall_margin_A,
                attachment_distance_a_A=config.endpoint_attachment_distance_a_A,
                attachment_distance_b_A=config.endpoint_attachment_distance_b_A,
            )
        ]
    z_frame = module.infer_membrane_z_frame(
        legacy_atoms,
        box_A,
        config.z_lower_quantile,
        config.z_upper_quantile,
    )
    site_by_key = {(site["chain_id"], site["sequence_id"]): site for site in sites}
    legacy_by_sequence = {
        (int(site["chain_index"]), int(site["sequence_index"])): atom
        for site, atom in zip(sites, legacy_atoms, strict=True)
    }
    legacy_by_key = {
        (str(atom["chain"]), str(atom["resseq"])): atom for atom in legacy_atoms
    }
    selected: list[tuple[dict[str, Any], dict[str, Any], float]] = []
    with seed_selection_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if "sequence_index_a" in row:
                atom_a = legacy_by_sequence[
                    (int(row["chain_a"]), int(row["sequence_index_a"]))
                ]
                atom_b = legacy_by_sequence[
                    (int(row["chain_b"]), int(row["sequence_index_b"]))
                ]
                distance = float(row["distance_A"])
            else:
                atom_a = legacy_by_key[(str(row["chain_a"]), str(row["resseq_a"]))]
                atom_b = legacy_by_key[(str(row["chain_b"]), str(row["resseq_b"]))]
                distance = float(row["dist_A"])
            selected.append(
                (
                    atom_a,
                    atom_b,
                    distance,
                )
            )
    if len(selected) != config.crosslinks:
        raise ValueError(
            f"Seed selection has {len(selected)} edges, expected {config.crosslinks}"
        )
    expected_per_chain = 2 * config.crosslinks // chain_count
    targets = selector._topology_uniformity_targets(
        sites,
        chain_count=chain_count,
        endpoints_per_chain=expected_per_chain,
        eligible_branch_indices=site_definition.eligible_cu_indices,
        tolerance=config.branch_quota_tolerance,
        global_tolerance=0,
    )
    return {
        "selected": selected,
        "candidates": candidates,
        "sites": sites,
        "site_by_key": site_by_key,
        "targets": targets,
        "chain_count": chain_count,
        "residues_per_chain": residues_per_chain,
        "config": config,
        "geometry_module": module,
        "box_A": box_A,
        "z_frame": z_frame,
        "residue_order_keys": residue_order_keys,
        "capture_elapsed_s": time.monotonic() - started,
    }


def measure_assembly(
    payload: dict[str, Any],
    candidates: list[dict[str, Any]],
    *,
    preserve_pair_counts: bool,
) -> dict[str, Any]:
    import scipy.optimize

    captured_solver_input: dict[str, Any] = {}
    original_milp = scipy.optimize.milp

    def fake_milp(c: Any, **kwargs: Any) -> SimpleNamespace:
        matrix = kwargs["constraints"].A
        captured_solver_input.update(
            variable_count=int(len(c)),
            constraint_count=int(matrix.shape[0]),
            matrix_nonzero_count=int(matrix.nnz),
        )
        return SimpleNamespace(
            success=False,
            status=1,
            message="assembly-only benchmark",
            fun=None,
            mip_gap=None,
            x=None,
        )

    scipy.optimize.milp = fake_milp
    started = time.monotonic()
    try:
        _solution, audit = selector._milp_refine_topology_uniformity(
            payload["selected"],
            candidates,
            site_by_key=payload["site_by_key"],
            targets=payload["targets"],
            chain_count=payload["chain_count"],
            residues_per_chain=payload["residues_per_chain"],
            config=payload["config"],
            geometry_module=payload["geometry_module"],
            box_A=payload["box_A"],
            z_frame=payload["z_frame"],
            preserve_pair_counts=preserve_pair_counts,
        )
    finally:
        scipy.optimize.milp = original_milp
    return {
        **captured_solver_input,
        "elapsed_s": time.monotonic() - started,
        "audit": audit,
    }


def solve_variant(
    payload: dict[str, Any],
    candidates: list[dict[str, Any]],
    *,
    time_limit_s: float,
    preserve_time_limit_s: float,
    objective_mode: str,
) -> dict[str, Any]:
    import numpy as np
    import scipy.optimize

    attempts: list[dict[str, Any]] = []
    selected = None
    total_started = time.monotonic()
    for preserve_pair_counts in (True, False):
        attempt_limit = (
            preserve_time_limit_s if preserve_pair_counts else time_limit_s
        )
        config = dataclasses.replace(
            payload["config"], topology_milp_time_limit_s=float(attempt_limit)
        )
        started = time.monotonic()
        original_milp = scipy.optimize.milp

        def feasibility_milp(c: Any, **kwargs: Any) -> Any:
            return original_milp(np.zeros_like(c), **kwargs)

        if objective_mode == "feasibility":
            scipy.optimize.milp = feasibility_milp
        try:
            selected, audit = selector._milp_refine_topology_uniformity(
                payload["selected"],
                candidates,
                site_by_key=payload["site_by_key"],
                targets=payload["targets"],
                chain_count=payload["chain_count"],
                residues_per_chain=payload["residues_per_chain"],
                config=config,
                geometry_module=payload["geometry_module"],
                box_A=payload["box_A"],
                z_frame=payload["z_frame"],
                preserve_pair_counts=preserve_pair_counts,
            )
        finally:
            scipy.optimize.milp = original_milp
        audit["experimental_objective_mode"] = objective_mode
        audit["wall_elapsed_s"] = time.monotonic() - started
        attempts.append(audit)
        if selected is not None:
            break
    selected_rows = []
    if selected is not None:
        selected_rows = sorted(
            (
                *_site_key(atom_a),
                *_site_key(atom_b),
                round(float(distance), 9),
            )
            for atom_a, atom_b, distance in selected
        )
    selected_payload = json.dumps(selected_rows, separators=(",", ":"))
    return {
        "accepted": selected is not None,
        "elapsed_s": time.monotonic() - total_started,
        "selected_edge_count": len(selected) if selected is not None else 0,
        "selected_edge_sha256": (
            hashlib.sha256(selected_payload.encode("utf-8")).hexdigest()
            if selected is not None
            else None
        ),
        "attempts": attempts,
    }


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--seed-selection", type=Path, required=True)
    parser.add_argument("--source-gro", type=Path)
    parser.add_argument("--v5-path", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--k-values", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--time-limit-s", type=float, default=60.0)
    parser.add_argument("--preserve-time-limit-s", type=float, default=5.0)
    parser.add_argument(
        "--objective-mode",
        choices=("production", "feasibility"),
        default="production",
    )
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    print("Reconstructing deterministic window-selector problem...", flush=True)
    payload = capture_problem(
        config_path=args.config.resolve(),
        capture_dir=output_dir / "capture",
        seed_selection_path=args.seed_selection.resolve(),
        source_gro_override=(args.source_gro.resolve() if args.source_gro else None),
        v5_path_override=(args.v5_path.resolve() if args.v5_path else None),
    )
    candidates = _deduplicate(payload["candidates"])
    report: dict[str, Any] = {
        "experiment": "window_milp_candidate_graph_reduction_v1",
        "production_code_modified": False,
        "config": str(args.config.resolve()),
        "seed_selection": str(args.seed_selection.resolve()),
        "source_gro_override": (
            str(args.source_gro.resolve()) if args.source_gro else None
        ),
        "v5_path_override": (
            str(args.v5_path.resolve()) if args.v5_path else None
        ),
        "capture_elapsed_s": payload["capture_elapsed_s"],
        "full_candidate_count": len(candidates),
        "initial_selected_edge_count": len(payload["selected"]),
        "time_limit_per_attempt_s": args.time_limit_s,
        "preserve_pair_counts_time_limit_s": args.preserve_time_limit_s,
        "objective_mode": args.objective_mode,
        "variants": [],
    }
    print(f"Captured {len(candidates)} candidates", flush=True)
    print("Measuring full-model assembly without solving...", flush=True)
    report["full_assembly"] = measure_assembly(
        payload, candidates, preserve_pair_counts=True
    )
    write_json(output_dir / "benchmark_report.json", report)

    for k_value in args.k_values:
        reduced, reduction = reduce_candidates(
            candidates,
            payload["selected"],
            per_endpoint_partner_k=k_value,
        )
        print(
            f"K={k_value}: {len(reduced)} edges; measuring assembly and solving...",
            flush=True,
        )
        variant = {
            "reduction": reduction,
            "assembly": measure_assembly(
                payload, reduced, preserve_pair_counts=True
            ),
            "solve": solve_variant(
                payload,
                reduced,
                time_limit_s=args.time_limit_s,
                preserve_time_limit_s=args.preserve_time_limit_s,
                objective_mode=args.objective_mode,
            ),
        }
        report["variants"].append(variant)
        write_json(output_dir / "benchmark_report.json", report)
        print(
            f"K={k_value}: accepted={variant['solve']['accepted']} "
            f"elapsed={variant['solve']['elapsed_s']:.3f}s",
            flush=True,
        )
        if variant["solve"]["accepted"]:
            report["recommended_first_k"] = k_value
            break

    report["conclusion"] = (
        "Use deterministic progressive candidate-graph expansion before the "
        "full global MILP; accept only solutions passing the unchanged hard gates."
        if report.get("recommended_first_k") is not None
        else "No reduced variant found a feasible solution within this benchmark."
    )
    write_json(output_dir / "benchmark_report.json", report)
    return 0 if report.get("recommended_first_k") is not None else 2


if __name__ == "__main__":
    raise SystemExit(main())
