from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

from crosspargen.audit import utc_timestamp
from crosspargen.selector_runtime import require_selector_runtime
from crosspargen.v5_balanced_selector import (
    ReactionSiteDefinition,
    _load_pinned_v5,
    build_site_inventory,
)


IDEAL_ENDPOINT_DISTANCE_A = 11.640709106604465 + 1.53 + 1.53
MIN_REACHABLE_DISTANCE_A = 10.0
MAX_REACHABLE_DISTANCE_A = 20.0
CHAIN_COUNT = 10
RESIDUES_PER_CHAIN = 150
FINAL_CROSSLINKS = 120
FINAL_ENDPOINTS_PER_CHAIN = 24
FINAL_ENDPOINTS_PER_BRANCH = 40
MAX_PAIR_COUNT = 5
MAX_SEQUENCE_BIN_COUNT = 7
TARGET_BRANCHES = tuple(range(3, 9))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def site_definition(config_path: Path) -> ReactionSiteDefinition:
    raw = read_json(config_path)["site_definition"]
    return ReactionSiteDefinition(
        precursor_residue_names=tuple(raw["precursor_residue_names"]),
        product_residue_name=str(raw.get("product_residue_name", "")),
        attachment_atom_name=str(raw.get("attachment_atom_name", "")),
        cu_count_per_cru=int(raw["cu_count_per_cru"]),
        eligible_cu_indices=tuple(int(value) for value in raw["eligible_cu_indices"]),
        attachment_atom_by_precursor=tuple(
            tuple(str(value) for value in row)
            for row in raw["attachment_atom_by_precursor"]
        ),
        product_residue_by_precursor=tuple(
            tuple(str(value) for value in row)
            for row in raw["product_residue_by_precursor"]
        ),
    )


def endpoint_key(site: dict[str, Any]) -> tuple[int, int]:
    return int(site["chain_index"]), int(site["sequence_index"])


def pair_key(edge: dict[str, Any]) -> tuple[int, int]:
    return tuple(
        sorted(
            (
                int(edge["site_a"]["chain_index"]),
                int(edge["site_b"]["chain_index"]),
            )
        )
    )


def branch_index(site: dict[str, Any]) -> int:
    return int(site["cu_index_in_cru"])


def sequence_bin(site: dict[str, Any]) -> tuple[int, int]:
    return int(site["chain_index"]), int(site["sequence_index"]) // 30


def stage_targets(stage_crosslinks: int) -> dict[str, Any]:
    if not 40 <= stage_crosslinks <= FINAL_CROSSLINKS or stage_crosslinks % 5:
        raise ValueError(
            "This isolated experiment requires a cumulative crosslink count "
            "between 40 and 120 in increments of five"
        )
    endpoint_total = 2 * stage_crosslinks
    per_chain = endpoint_total // CHAIN_COUNT
    base_branch, extra = divmod(endpoint_total, 6)
    branches = {
        branch: base_branch + (1 if order < extra else 0)
        for order, branch in enumerate(range(3, 9))
    }
    if stage_crosslinks == 40:
        pair_coverage, partner_degree, pair_max = 20, 3, 2
    elif stage_crosslinks == 80:
        # A chain that already has four partners after the first batch may not
        # yet contact a fifth one within the XLK reach window.  Preserve the
        # current partner floor while requiring broader global pair coverage;
        # the final 120-link stage still enforces seven partners per chain.
        pair_coverage, partner_degree, pair_max = 30, 4, 4
    elif stage_crosslinks >= 95 and stage_crosslinks < FINAL_CROSSLINKS:
        # The stage-80 contact graph cannot add 20 links while preserving the
        # final pair cap.  Permit additional five-link checkpoints and tighten
        # the graph requirements monotonically after each relaxation.  The
        # final 120-link stage below remains the only acceptance contract.
        if stage_crosslinks <= 95:
            pair_coverage, partner_degree = 31, 4
        elif stage_crosslinks <= 105:
            pair_coverage, partner_degree = 33, 4
        elif stage_crosslinks <= 110:
            pair_coverage, partner_degree = 34, 5
        else:
            # With five links left, every chain can gain only one additional
            # partner and global pair coverage can increase by at most five.
            pair_coverage, partner_degree = 35, 6
        pair_max = 5
    else:
        pair_coverage, partner_degree, pair_max = 40, 7, 5
    return {
        "crosslinks": stage_crosslinks,
        "per_chain": per_chain,
        "per_branch": branches,
        "per_chain_bounds": (
            [21, 23]
            if stage_crosslinks == 110
            else [22, 24]
            if stage_crosslinks == 115
            else [per_chain, per_chain]
        ),
        "per_branch_bounds": (
            {branch: [35, 38] for branch in range(3, 9)}
            if stage_crosslinks == 110
            else {branch: [37, 40] for branch in range(3, 9)}
            if stage_crosslinks == 115
            else {branch: [target, target] for branch, target in branches.items()}
        ),
        "pair_coverage": pair_coverage,
        "partner_degree": partner_degree,
        "pair_max": pair_max,
    }


def load_prior(path: Path | None) -> list[dict[str, Any]]:
    if path is None:
        return []
    payload = read_json(path)
    rows = payload.get("selected_edges")
    if not isinstance(rows, list):
        raise ValueError(f"Prior plan has no selected_edges list: {path}")
    return rows


def candidate_edges(
    source_gro: Path,
    definition: ReactionSiteDefinition,
    prior: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[float]]:
    sites, _residue_keys, box_A = build_site_inventory(
        source_gro,
        chain_count=CHAIN_COUNT,
        residues_per_chain=RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    legacy_atoms = [
        {
            "chain": str(site["chain_id"]),
            "resseq": str(site["sequence_id"]),
            "resname": str(site["precursor_residue_name"]),
            "atomname": str(site["attachment_atom_name"]),
            "serial": int(site["attachment_atom_number"]),
            "x": float(site["x_A"]),
            "y": float(site["y_A"]),
            "z": float(site["z_A"]),
        }
        for site in sites
    ]
    by_legacy_key = {
        (str(site["chain_id"]), str(site["sequence_id"])): site for site in sites
    }
    for edge in prior:
        refreshed: dict[str, dict[str, Any]] = {}
        for side in ("site_a", "site_b"):
            old_site = edge[side]
            key = (
                str(old_site["chain_id"]),
                str(old_site["sequence_id"]),
            )
            if key not in by_legacy_key:
                raise ValueError(
                    f"Reserved endpoint {key} is absent from the relaxed source"
                )
            refreshed[side] = dict(by_legacy_key[key])
            edge[side] = refreshed[side]
            if branch_index(refreshed[side]) not in TARGET_BRANCHES:
                raise ValueError(
                    "Reserved endpoint is outside the target branch set "
                    f"{TARGET_BRANCHES}: {key} -> "
                    f"{branch_index(refreshed[side])}"
                )
        dx = float(refreshed["site_b"]["x_A"]) - float(
            refreshed["site_a"]["x_A"]
        )
        dy = float(refreshed["site_b"]["y_A"]) - float(
            refreshed["site_a"]["y_A"]
        )
        dx -= round(dx / float(box_A[0])) * float(box_A[0])
        dy -= round(dy / float(box_A[1])) * float(box_A[1])
        dz = float(refreshed["site_b"]["z_A"]) - float(
            refreshed["site_a"]["z_A"]
        )
        edge["distance_A"] = math.sqrt(dx * dx + dy * dy + dz * dz)
        edge["z_gap_A"] = abs(dz)
        edge["coordinates_refreshed_from_current_source"] = True
    module = _load_pinned_v5(require_selector_runtime())
    raw = module.build_candidate_pairs(
        legacy_atoms,
        box_A,
        MIN_REACHABLE_DISTANCE_A,
        MAX_REACHABLE_DISTANCE_A,
        0,
        "xy",
    )
    used = {
        (int(row[side]["chain_index"]), int(row[side]["sequence_index"]))
        for row in prior
        for side in ("site_a", "site_b")
    }
    result: list[dict[str, Any]] = []
    for order, candidate in enumerate(raw):
        site_a = by_legacy_key[
            (str(candidate["a"]["chain"]), str(candidate["a"]["resseq"]))
        ]
        site_b = by_legacy_key[
            (str(candidate["b"]["chain"]), str(candidate["b"]["resseq"]))
        ]
        if (
            branch_index(site_a) not in TARGET_BRANCHES
            or branch_index(site_b) not in TARGET_BRANCHES
        ):
            continue
        if endpoint_key(site_a) in used or endpoint_key(site_b) in used:
            continue
        distance = float(candidate["dist"])
        z_gap = abs(float(site_a["z_A"]) - float(site_b["z_A"]))
        result.append(
            {
                "candidate_order": order,
                "site_a": dict(site_a),
                "site_b": dict(site_b),
                "distance_A": distance,
                "z_gap_A": z_gap,
                "distance_strain_A": abs(distance - IDEAL_ENDPOINT_DISTANCE_A),
            }
        )
    return sites, result, box_A


def accumulated_counts(prior: list[dict[str, Any]]) -> dict[str, Any]:
    chain = collections.Counter()
    branch = collections.Counter()
    seq_bin = collections.Counter()
    pair = collections.Counter()
    for edge in prior:
        pair[pair_key(edge)] += 1
        for side in ("site_a", "site_b"):
            site = edge[side]
            chain[int(site["chain_index"])] += 1
            branch[branch_index(site)] += 1
            seq_bin[sequence_bin(site)] += 1
    return {"chain": chain, "branch": branch, "seq_bin": seq_bin, "pair": pair}


def select_additions(
    candidates: list[dict[str, Any]],
    prior: list[dict[str, Any]],
    target_crosslinks: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    targets = stage_targets(target_crosslinks)
    counts = accumulated_counts(prior)
    additions = target_crosslinks - len(prior)
    if additions <= 0:
        raise ValueError("Target must exceed prior cumulative crosslink count")

    pair_keys = [(a, b) for a in range(CHAIN_COUNT) for b in range(a + 1, CHAIN_COUNT)]
    pair_variable = {pair: len(candidates) + index for index, pair in enumerate(pair_keys)}
    variable_count = len(candidates) + len(pair_keys)
    objective = np.zeros(variable_count, dtype=float)
    for index, edge in enumerate(candidates):
        objective[index] = (
            (float(edge["distance_A"]) - IDEAL_ENDPOINT_DISTANCE_A) ** 2
            + 0.04 * float(edge["z_gap_A"]) ** 2
            + 1.0e-9 * int(edge["candidate_order"])
        )
    # Prefer broad pair coverage after satisfying every hard constraint.
    for index in pair_variable.values():
        objective[index] = -0.25

    rows: list[tuple[dict[int, float], float, float, str]] = []

    def add(coefficients: dict[int, float], lower: float, upper: float, label: str) -> None:
        rows.append((coefficients, lower, upper, label))

    add({index: 1.0 for index in range(len(candidates))}, additions, additions, "addition_count")

    endpoint_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    chain_to_edges: dict[int, list[int]] = collections.defaultdict(list)
    branch_to_edges: dict[int, list[int]] = collections.defaultdict(list)
    sequence_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    pair_to_edges: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    for index, edge in enumerate(candidates):
        pair_to_edges[pair_key(edge)].append(index)
        for side in ("site_a", "site_b"):
            site = edge[side]
            endpoint_to_edges[endpoint_key(site)].append(index)
            chain_to_edges[int(site["chain_index"])].append(index)
            branch_to_edges[branch_index(site)].append(index)
            sequence_to_edges[sequence_bin(site)].append(index)

    for endpoint, edges in endpoint_to_edges.items():
        add({index: 1.0 for index in edges}, 0.0, 1.0, f"endpoint:{endpoint}")
    for chain in range(CHAIN_COUNT):
        final_lower, final_upper = targets["per_chain_bounds"]
        required_lower = max(0, final_lower - counts["chain"][chain])
        required_upper = final_upper - counts["chain"][chain]
        if required_upper < required_lower:
            raise ValueError(f"Chain {chain} already exceeds its stage bounds")
        add(
            {index: 1.0 for index in chain_to_edges[chain]},
            required_lower,
            required_upper,
            f"chain:{chain}",
        )
    for branch, (final_lower, final_upper) in targets["per_branch_bounds"].items():
        required_lower = max(0, final_lower - counts["branch"][branch])
        required_upper = final_upper - counts["branch"][branch]
        if required_upper < required_lower:
            raise ValueError(f"Branch {branch} already exceeds its stage bounds")
        add(
            {index: 1.0 for index in branch_to_edges[branch]},
            required_lower,
            required_upper,
            f"branch:{branch}",
        )
    for seq_bin, edges in sequence_to_edges.items():
        remaining = MAX_SEQUENCE_BIN_COUNT - counts["seq_bin"][seq_bin]
        add(
            {index: 1.0 for index in edges},
            0.0,
            remaining,
            f"sequence_bin:{seq_bin}",
        )

    prior_covered = {pair for pair, count in counts["pair"].items() if count > 0}
    new_pair_variables: list[int] = []
    for pair in pair_keys:
        edges = pair_to_edges.get(pair, [])
        prior_count = counts["pair"][pair]
        remaining = targets["pair_max"] - prior_count
        if edges:
            add(
                {index: 1.0 for index in edges},
                0.0,
                remaining,
                f"pair_max:{pair}",
            )
        y = pair_variable[pair]
        if pair in prior_covered:
            add({y: 1.0}, 1.0, 1.0, f"pair_used_prior:{pair}")
            continue
        if not edges:
            add({y: 1.0}, 0.0, 0.0, f"pair_unavailable:{pair}")
            continue
        new_pair_variables.append(y)
        coefficients = {index: 1.0 for index in edges}
        coefficients[y] = -float(max(1, remaining))
        add(coefficients, -math.inf, 0.0, f"pair_edge_implies_used:{pair}")
        coefficients = {index: -1.0 for index in edges}
        coefficients[y] = 1.0
        add(coefficients, -math.inf, 0.0, f"pair_used_implies_edge:{pair}")

    add(
        {pair_variable[pair]: 1.0 for pair in pair_keys},
        targets["pair_coverage"],
        math.inf,
        "pair_coverage",
    )
    for chain in range(CHAIN_COUNT):
        add(
            {
                pair_variable[pair]: 1.0
                for pair in pair_keys
                if chain in pair
            },
            targets["partner_degree"],
            math.inf,
            f"partner_degree:{chain}",
        )

    row_indices: list[int] = []
    col_indices: list[int] = []
    data: list[float] = []
    lower = np.empty(len(rows), dtype=float)
    upper = np.empty(len(rows), dtype=float)
    labels: list[str] = []
    for row_index, (coefficients, row_lower, row_upper, label) in enumerate(rows):
        lower[row_index] = row_lower
        upper[row_index] = row_upper
        labels.append(label)
        for column, value in coefficients.items():
            row_indices.append(row_index)
            col_indices.append(column)
            data.append(value)
    matrix = coo_array(
        (data, (row_indices, col_indices)),
        shape=(len(rows), variable_count),
    ).tocsr()
    result = milp(
        c=objective,
        integrality=np.ones(variable_count, dtype=np.uint8),
        bounds=Bounds(np.zeros(variable_count), np.ones(variable_count)),
        constraints=LinearConstraint(matrix, lower, upper),
        options={"time_limit": 300.0, "mip_rel_gap": 0.0, "presolve": True},
    )
    audit = {
        "success": bool(result.success),
        "status": int(result.status),
        "message": str(result.message),
        "objective": float(result.fun) if result.fun is not None else None,
        "candidate_count": len(candidates),
        "variable_count": variable_count,
        "constraint_count": len(rows),
        "target": targets,
        "addition_count": additions,
    }
    if result.x is None:
        raise RuntimeError(f"Reachable-edge MILP failed: {audit}")
    selected = [
        candidates[index]
        for index in range(len(candidates))
        if float(result.x[index]) > 0.5
    ]
    if len(selected) != additions:
        raise RuntimeError(f"MILP selected {len(selected)} additions, expected {additions}")
    return selected, audit


def topology_metrics(edges: list[dict[str, Any]]) -> dict[str, Any]:
    counts = accumulated_counts(edges)
    adjacency = {chain: set() for chain in range(CHAIN_COUNT)}
    for pair, count in counts["pair"].items():
        if count:
            adjacency[pair[0]].add(pair[1])
            adjacency[pair[1]].add(pair[0])
    seen = {0}
    queue = collections.deque([0])
    while queue:
        current = queue.popleft()
        for partner in adjacency[current]:
            if partner not in seen:
                seen.add(partner)
                queue.append(partner)
    distances = [float(edge["distance_A"]) for edge in edges]
    z_gaps = [float(edge["z_gap_A"]) for edge in edges]
    return {
        "crosslink_count": len(edges),
        "chain_endpoint_counts": {
            str(chain): counts["chain"][chain] for chain in range(CHAIN_COUNT)
        },
        "branch_endpoint_counts": {
            str(branch): counts["branch"][branch] for branch in range(3, 9)
        },
        "pair_coverage": sum(value > 0 for value in counts["pair"].values()),
        "maximum_pair_count": max(counts["pair"].values(), default=0),
        "partner_degrees": {
            str(chain): len(adjacency[chain]) for chain in range(CHAIN_COUNT)
        },
        "chain_graph_connected": len(seen) == CHAIN_COUNT,
        "distance_A": {
            "minimum": min(distances),
            "maximum": max(distances),
            "mean": sum(distances) / len(distances),
        },
        "z_gap_A": {
            "minimum": min(z_gaps),
            "maximum": max(z_gaps),
            "mean": sum(z_gaps) / len(z_gaps),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--selector-config", type=Path, required=True)
    parser.add_argument("--target-crosslinks", type=int, required=True)
    parser.add_argument("--prior-plan", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    source_gro = args.source_gro.resolve()
    config = args.selector_config.resolve()
    prior = load_prior(args.prior_plan.resolve() if args.prior_plan else None)
    definition = site_definition(config)
    _sites, candidates, box_A = candidate_edges(source_gro, definition, prior)
    additions, solver = select_additions(candidates, prior, args.target_crosslinks)
    selected = prior + additions
    for link_id, edge in enumerate(selected):
        edge["link_id"] = link_id
        edge["selected_stage_crosslinks"] = args.target_crosslinks
    metrics = topology_metrics(selected)
    accepted = bool(
        len(selected) == args.target_crosslinks
        and metrics["chain_graph_connected"]
        and max(float(edge["distance_A"]) for edge in additions)
        <= MAX_REACHABLE_DISTANCE_A
    )
    payload = {
        "created_at": utc_timestamp(),
        "phase": "isolated_dynamic_reachable_crosslink_plan",
        "policy_version": "dynamic_reachable_xlink_10_20A_v1",
        "accepted": accepted,
        "source_gro": str(source_gro),
        "source_gro_sha256": sha256(source_gro),
        "selector_config": str(config),
        "selector_config_sha256": sha256(config),
        "prior_plan": str(args.prior_plan.resolve()) if args.prior_plan else None,
        "prior_crosslink_count": len(prior),
        "target_crosslink_count": args.target_crosslinks,
        "new_crosslink_count": len(additions),
        "box_A": box_A,
        "reachable_distance_A": [MIN_REACHABLE_DISTANCE_A, MAX_REACHABLE_DISTANCE_A],
        "ideal_endpoint_distance_A": IDEAL_ENDPOINT_DISTANCE_A,
        "candidate_count_after_reserved_endpoint_filter": len(candidates),
        "solver": solver,
        "metrics": metrics,
        "selected_edges": selected,
    }
    write_json(args.out.resolve(), payload)
    write_csv(args.out.resolve().with_suffix(".csv"), selected)
    print(
        f"accepted={accepted} total={len(selected)} additions={len(additions)} "
        f"pair_coverage={metrics['pair_coverage']} "
        f"min_partner_degree={min(metrics['partner_degrees'].values())} "
        f"max_distance_A={metrics['distance_A']['maximum']:.3f} out={args.out.resolve()}"
    )
    return 0 if accepted else 2


if __name__ == "__main__":
    raise SystemExit(main())
