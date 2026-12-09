from __future__ import annotations

import collections
import csv
import hashlib
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_csv_rows, write_json
from .bulk3d_pair_rules import bulk3d_pair_contract
from .periodic_geometry import mic_delta, periodic_midpoint
from .selector_failure import milp_failure_reason
from .v5_balanced_selector import (
    ReactionSiteDefinition,
    SelectorFailure,
    V5SelectorConfig,
    _integer_targets_by_capacity,
    _refine_topology_uniformity,
    _topology_uniformity_targets,
    build_site_inventory,
)


@dataclass(frozen=True)
class Bulk3DSelectorConfig:
    """Hard gates and search controls for a periodic 3D crosslink network."""

    crosslinks: int
    min_distance_A: float = 10.0
    max_distance_A: float = 50.0
    preferred_distance_A: float = 30.0
    min_sequence_separation: int = 3
    sequence_bin_size: int = 30
    spatial_bins: tuple[int, int, int] = (2, 2, 2)
    max_pair_count: int = 5
    min_pair_coverage: int = 40
    min_partner_degree: int = 7
    strict_pair_cap: int | None = None
    max_center_bin_cv: float = 0.25
    max_endpoint_bin_cv: float = 0.20
    max_center_bin_span: int = 6
    max_endpoint_bin_span: int = 8
    spatial_hard_gates: bool = False
    max_sequence_per_chain_bin: int = 7
    branch_quota_tolerance: int = 1
    max_unlinked_sequence_run: int = 12
    topology_refinement_iterations: int = 100_000
    topology_refinement_restarts: int = 3
    topology_milp_fallback: bool = True
    topology_milp_time_limit_s: float = 300.0
    max_candidates_per_chain_pair: int = 4000
    trials: int = 240
    seed: int = 731947


def _cv(values: list[int]) -> float:
    if not values:
        return float("inf")
    mean = float(sum(values)) / len(values)
    if mean <= 0.0:
        return float("inf")
    return math.sqrt(sum((value - mean) ** 2 for value in values) / len(values)) / mean


def _uniform_targets_when_available(
    capacities: dict[int, int], total: int
) -> dict[int, int]:
    """Use equal spatial quotas unless availability makes them impossible."""
    keys = sorted(capacities)
    if not keys:
        return {}
    base, remainder = divmod(total, len(keys))
    elevated = [key for key in keys if capacities[key] >= base + 1]
    if all(capacities[key] >= base for key in keys) and len(elevated) >= remainder:
        elevated_set = set(elevated[:remainder])
        return {key: base + int(key in elevated_set) for key in keys}
    return _integer_targets_by_capacity(capacities, total)


def _bin_index(
    point: np.ndarray, box_A: np.ndarray, bins: tuple[int, int, int]
) -> tuple[int, int, int]:
    result = []
    for axis, count in enumerate(bins):
        if count < 1:
            raise ValueError("Every bulk3d spatial-bin count must be positive")
        fraction = (float(point[axis]) % float(box_A[axis])) / float(box_A[axis])
        result.append(min(count - 1, int(math.floor(fraction * count))))
    return tuple(result)  # type: ignore[return-value]


def _site_key(site: dict[str, Any]) -> tuple[int, int]:
    return int(site["chain_index"]), int(site["sequence_index"])


class _TopologyOnlyGeometry:
    """Disable geometry scoring while the shared topology solver changes endpoints."""

    @staticmethod
    def xy_bin_for_pair(
        _candidate: dict[str, Any], _box: list[float], _bins: int
    ) -> tuple[int, int]:
        return 0, 0

    @staticmethod
    def z_bin_for_pair(
        _candidate: dict[str, Any],
        _box: list[float],
        _bins: int,
        _frame: dict[str, Any],
    ) -> int:
        return 0

    @staticmethod
    def endpoint_z_bins_for_pair(
        _candidate: dict[str, Any],
        _box: list[float],
        _bins: int,
        _frame: dict[str, Any],
    ) -> tuple[int, int]:
        return 0, 0


def _legacy_site(site: dict[str, Any]) -> dict[str, Any]:
    """Adapt metadata sites to the mature topology-refinement interface."""
    return {
        "chain": str(site["chain_id"]),
        "resseq": str(site["sequence_id"]),
        "site_id": str(site["site_id"]),
        "x": float(site["x_A"]),
        "y": float(site["y_A"]),
        "z": float(site["z_A"]),
    }


def _refine_bulk_topology(
    selected: list[dict[str, Any]],
    candidates: list[dict[str, Any]],
    *,
    sites: list[dict[str, Any]],
    chain_count: int,
    residues_per_chain: int,
    eligible_branch_indices: tuple[int, ...],
    box_A: np.ndarray,
    config: Bulk3DSelectorConfig,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    legacy_by_id = {
        str(site["site_id"]): _legacy_site(site) for site in sites
    }
    site_by_key = {
        (str(site["chain_id"]), str(site["sequence_id"])): site
        for site in sites
    }
    candidate_by_edge: dict[frozenset[str], dict[str, Any]] = {}
    legacy_candidates: list[dict[str, Any]] = []
    for candidate in candidates:
        site_a = str(candidate["a"]["site_id"])
        site_b = str(candidate["b"]["site_id"])
        edge = frozenset((site_a, site_b))
        previous = candidate_by_edge.get(edge)
        if previous is None or float(candidate["distance_A"]) < float(
            previous["distance_A"]
        ):
            candidate_by_edge[edge] = candidate
    for edge in sorted(candidate_by_edge, key=lambda row: sorted(row)):
        candidate = candidate_by_edge[edge]
        legacy_candidates.append(
            {
                "a": legacy_by_id[str(candidate["a"]["site_id"])],
                "b": legacy_by_id[str(candidate["b"]["site_id"])],
                "dist": float(candidate["distance_A"]),
            }
        )
    legacy_selected = [
        (
            legacy_by_id[str(candidate["a"]["site_id"])],
            legacy_by_id[str(candidate["b"]["site_id"])],
            float(candidate["distance_A"]),
        )
        for candidate in selected
    ]
    endpoints_per_chain = 2 * config.crosslinks // chain_count
    targets = _topology_uniformity_targets(
        sites,
        chain_count=chain_count,
        endpoints_per_chain=endpoints_per_chain,
        eligible_branch_indices=eligible_branch_indices,
        tolerance=config.branch_quota_tolerance,
        global_tolerance=0,
    )
    pair_rules = bulk3d_pair_contract(
        chains=chain_count,
        crosslinks=config.crosslinks,
        default_pair_cap=config.max_pair_count,
        default_pair_coverage=config.min_pair_coverage,
        default_partner_degree=config.min_partner_degree,
        strict_pair_cap=config.strict_pair_cap,
    )
    topology_config = V5SelectorConfig(
        crosslinks=config.crosslinks,
        min_distance_A=config.min_distance_A,
        max_distance_A=config.max_distance_A,
        pbc_dimensions="xyz",
        min_sequence_separation=config.min_sequence_separation,
        sequence_bin_size=config.sequence_bin_size,
        xy_bins=1,
        z_bins=1,
        max_pair_count=int(pair_rules["effective_pair_cap"]),
        min_pair_coverage=int(pair_rules["effective_pair_coverage"]),
        min_partner_degree=int(pair_rules["effective_partner_degree"]),
        max_sequence_per_chain_bin=config.max_sequence_per_chain_bin,
        branch_quota_tolerance=config.branch_quota_tolerance,
        max_unlinked_sequence_run=config.max_unlinked_sequence_run,
        topology_refinement_iterations=config.topology_refinement_iterations,
        topology_refinement_restarts=config.topology_refinement_restarts,
        topology_milp_fallback=config.topology_milp_fallback,
        topology_milp_time_limit_s=config.topology_milp_time_limit_s,
        seed=config.seed,
    )
    refined, audit = _refine_topology_uniformity(
        legacy_selected,
        legacy_candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        config=topology_config,
        geometry_module=_TopologyOnlyGeometry,
        box_A=[float(value) for value in box_A],
        z_frame={},
    )
    refined_candidates: list[dict[str, Any]] = []
    for atom_a, atom_b, _distance in refined:
        edge = frozenset((str(atom_a["site_id"]), str(atom_b["site_id"])))
        refined_candidates.append(candidate_by_edge[edge])
    audit["geometry_policy"] = (
        "Topology refinement is dimension-independent; periodic xyz spatial "
        "metrics are recomputed from the refined bulk candidates afterward."
    )
    return refined_candidates, audit


def _candidate_hash(candidates: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for candidate in candidates:
        digest.update(
            (
                f"{candidate['a']['site_id']}|{candidate['b']['site_id']}|"
                f"{candidate['distance_A']:.10f}|{candidate['center_bin']}\n"
            ).encode("ascii")
        )
    return digest.hexdigest()


def _build_candidates(
    sites: list[dict[str, Any]],
    box_A: np.ndarray,
    config: Bulk3DSelectorConfig,
) -> tuple[list[dict[str, Any]], dict[tuple[int, int], list[dict[str, Any]]]]:
    by_chain: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    for site in sites:
        by_chain[int(site["chain_index"])].append(site)
    candidates: list[dict[str, Any]] = []
    by_pair: dict[tuple[int, int], list[dict[str, Any]]] = collections.defaultdict(list)
    chains = sorted(by_chain)
    for left_pos, chain_a in enumerate(chains):
        for chain_b in chains[left_pos + 1 :]:
            pair_rows: list[dict[str, Any]] = []
            for site_a in by_chain[chain_a]:
                point_a = np.array(
                    [site_a["x_A"], site_a["y_A"], site_a["z_A"]], dtype=float
                )
                for site_b in by_chain[chain_b]:
                    if (
                        chain_a == chain_b
                        and abs(
                            int(site_a["sequence_index"])
                            - int(site_b["sequence_index"])
                        )
                        < config.min_sequence_separation
                    ):
                        continue
                    point_b = np.array(
                        [site_b["x_A"], site_b["y_A"], site_b["z_A"]], dtype=float
                    )
                    delta = mic_delta(point_a, point_b, box_A, dimensions="xyz")
                    distance = float(np.linalg.norm(delta))
                    if not config.min_distance_A <= distance <= config.max_distance_A:
                        continue
                    center = periodic_midpoint(
                        point_a, point_b, box_A, dimensions="xyz"
                    )
                    row = {
                        "a": site_a,
                        "b": site_b,
                        "point_a": point_a,
                        "point_b": point_b,
                        "delta": delta,
                        "distance_A": distance,
                        "center_A": center,
                        "center_bin": _bin_index(center, box_A, config.spatial_bins),
                        "endpoint_bin_a": _bin_index(
                            point_a, box_A, config.spatial_bins
                        ),
                        "endpoint_bin_b": _bin_index(
                            point_b, box_A, config.spatial_bins
                        ),
                    }
                    pair_rows.append(row)
            pair_rows.sort(
                key=lambda row: (
                    abs(float(row["distance_A"]) - config.preferred_distance_A),
                    float(row["distance_A"]),
                    _site_key(row["a"]),
                    _site_key(row["b"]),
                )
            )
            if config.max_candidates_per_chain_pair > 0:
                pair_rows = pair_rows[: config.max_candidates_per_chain_pair]
            by_pair[(chain_a, chain_b)] = pair_rows
            candidates.extend(pair_rows)
    return candidates, by_pair


def _target_pair_counts(
    *,
    chain_count: int,
    chain_quota: int,
    crosslinks: int,
    pair_cap: int,
    pair_coverage_target: int,
    min_partner_degree: int,
    by_pair: dict[tuple[int, int], list[dict[str, Any]]],
    rng: np.random.Generator,
) -> collections.Counter[tuple[int, int]] | None:
    pairs = [pair for pair, rows in by_pair.items() if rows]
    if not pairs:
        return None


    # Prefer an exact circulant multigraph. It closes every chain quota by
    # construction, meets the requested partner degree with the minimum useful
    # number of distinct chain pairs, and distributes repeated links evenly.
    effective_degree = min(min_partner_degree, chain_count - 1, chain_quota)
    coverage_degree = math.ceil(2 * pair_coverage_target / chain_count)
    degree = max(effective_degree, coverage_degree)
    if chain_count % 2 and degree % 2:
        degree += 1
    degree = min(degree, chain_count - 1, chain_quota)
    if chain_count * degree % 2 == 0 and degree > 0:
        base_count, remainder_degree = divmod(chain_quota, degree)
        if base_count > 0 and base_count + int(remainder_degree > 0) <= pair_cap:
            permutation = [int(value) for value in rng.permutation(chain_count)]

            def circulant_edges(edge_degree: int) -> set[tuple[int, int]]:
                edges: set[tuple[int, int]] = set()
                for offset in range(1, edge_degree // 2 + 1):
                    for index in range(chain_count):
                        a = permutation[index]
                        b = permutation[(index + offset) % chain_count]
                        edges.add(tuple(sorted((a, b))))
                if edge_degree % 2:
                    if chain_count % 2:
                        return set()
                    for index in range(chain_count // 2):
                        a = permutation[index]
                        b = permutation[index + chain_count // 2]
                        edges.add(tuple(sorted((a, b))))
                return edges

            support = circulant_edges(degree)
            remainder = circulant_edges(remainder_degree)
            if support and remainder.issubset(support):
                exact = collections.Counter(
                    {
                        pair: base_count + int(pair in remainder)
                        for pair in support
                    }
                )
                exact_degrees = collections.Counter()
                for (chain_a, chain_b), count in exact.items():
                    exact_degrees[chain_a] += count
                    exact_degrees[chain_b] += count
                if (
                    sum(exact.values()) == crosslinks
                    and len(exact) >= pair_coverage_target
                    and all(pair in by_pair and by_pair[pair] for pair in exact)
                    and all(
                        exact_degrees[chain] == chain_quota
                        for chain in range(chain_count)
                    )
                ):
                    return exact

    counts: collections.Counter[tuple[int, int]] = collections.Counter()
    degrees = collections.Counter()
    partners = {chain: set() for chain in range(chain_count)}

    while sum(counts.values()) < crosslinks:
        choices: list[tuple[tuple[float, ...], tuple[int, int]]] = []
        for pair in pairs:
            chain_a, chain_b = pair
            deficit_a = chain_quota - degrees[chain_a]
            deficit_b = chain_quota - degrees[chain_b]
            if deficit_a <= 0 or deficit_b <= 0 or counts[pair] >= pair_cap:
                continue
            new_partner = int(chain_b not in partners[chain_a]) + int(
                chain_a not in partners[chain_b]
            )
            needed_partner = int(
                chain_b not in partners[chain_a]
                and len(partners[chain_a]) < min_partner_degree
            ) + int(
                chain_a not in partners[chain_b]
                and len(partners[chain_b]) < min_partner_degree
            )
            new_pair = int(counts[pair] == 0)
            coverage_needed = len(counts) < pair_coverage_target
            if new_pair and not coverage_needed and needed_partner == 0:
                continue
            score = (
                -float(needed_partner),
                -float(new_pair if coverage_needed else 0),
                -float(min(deficit_a, deficit_b)),
                -float(deficit_a + deficit_b),
                -float(new_partner if coverage_needed else 0),
                float(counts[pair]),
                float(rng.uniform()),
            )
            choices.append((score, pair))
        if not choices:
            return None
        _, selected = min(choices)
        a, b = selected
        counts[selected] += 1
        degrees[a] += 1
        degrees[b] += 1
        partners[a].add(b)
        partners[b].add(a)
    if any(degrees[chain] != chain_quota for chain in range(chain_count)):
        return None
    return counts


def _select_for_targets(
    targets: collections.Counter[tuple[int, int]],
    by_pair: dict[tuple[int, int], list[dict[str, Any]]],
    config: Bulk3DSelectorConfig,
    rng: np.random.Generator,
    *,
    topology_targets: dict[str, Any],
    residues_per_chain: int,
    failure_counts: collections.Counter[str] | None = None,
) -> list[dict[str, Any]] | None:
    def fail(reason: str) -> None:
        if failure_counts is not None:
            failure_counts[reason] += 1

    slots = [pair for pair, count in targets.items() for _ in range(count)]
    slots.sort(key=lambda pair: (len(by_pair[pair]), targets[pair], rng.uniform()))
    used: set[tuple[int, int]] = set()
    center_counts = collections.Counter()
    endpoint_counts = collections.Counter()
    sequence_counts = collections.Counter()
    branch_counts = collections.Counter()
    chain_branch_counts = collections.Counter()
    selected_positions: dict[int, list[int]] = collections.defaultdict(list)
    selected: list[dict[str, Any]] = []
    center_target = config.crosslinks / math.prod(config.spatial_bins)
    endpoint_target = 2.0 * config.crosslinks / math.prod(config.spatial_bins)

    def maximum_unlinked_run(positions: list[int]) -> int:
        if not positions:
            return residues_per_chain
        ordered = sorted(positions)
        runs = (
            [ordered[0]]
            + [second - first - 1 for first, second in zip(ordered, ordered[1:])]
            + [residues_per_chain - 1 - ordered[-1]]
        )
        return max(runs)

    for pair in slots:
        pool = by_pair[pair]
        if not pool:
            fail("empty_chain_pair_pool")
            return None
        offset = int(rng.integers(0, len(pool)))
        best: dict[str, Any] | None = None
        best_score = float("inf")
        for index in range(len(pool)):
            candidate = pool[(offset + index) % len(pool)]
            key_a = _site_key(candidate["a"])
            key_b = _site_key(candidate["b"])
            if key_a in used or key_b in used:
                continue
            center_bin = candidate["center_bin"]
            endpoint_a = candidate["endpoint_bin_a"]
            endpoint_b = candidate["endpoint_bin_b"]
            seq_a = (
                key_a[0],
                int(candidate["a"]["sequence_index"]) // config.sequence_bin_size,
            )
            seq_b = (
                key_b[0],
                int(candidate["b"]["sequence_index"]) // config.sequence_bin_size,
            )
            sequence_a = int(candidate["a"]["sequence_index"])
            sequence_b = int(candidate["b"]["sequence_index"])
            branch_a = int(candidate["a"]["cu_index_in_cru"])
            branch_b = int(candidate["b"]["cu_index_in_cru"])
            if any(
                abs(sequence_a - existing) < config.min_sequence_separation
                for existing in selected_positions[key_a[0]]
            ) or any(
                abs(sequence_b - existing) < config.min_sequence_separation
                for existing in selected_positions[key_b[0]]
            ):
                continue
            target_a = int(
                topology_targets["per_chain"][key_a[0]][branch_a]["target"]
            )
            target_b = int(
                topology_targets["per_chain"][key_b[0]][branch_b]["target"]
            )
            if (
                chain_branch_counts[(key_a[0], branch_a)] >= target_a
                or chain_branch_counts[(key_b[0], branch_b)] >= target_b
            ):
                continue
            future_run_a = maximum_unlinked_run(
                selected_positions[key_a[0]] + [sequence_a]
            )
            future_run_b = maximum_unlinked_run(
                selected_positions[key_b[0]] + [sequence_b]
            )
            score = (
                12.0 * (center_counts[center_bin] + 1.0) / max(center_target, 1.0)
                + 5.0
                * (
                    endpoint_counts[endpoint_a]
                    + endpoint_counts[endpoint_b]
                    + 2.0
                )
                / max(endpoint_target, 1.0)
                + 1.5 * (sequence_counts[seq_a] + sequence_counts[seq_b])
                + 0.3 * (branch_counts[branch_a] + branch_counts[branch_b])
                + 4.0
                * (
                    (chain_branch_counts[(key_a[0], branch_a)] + 1.0)
                    / max(target_a, 1)
                    + (chain_branch_counts[(key_b[0], branch_b)] + 1.0)
                    / max(target_b, 1)
                )
                + float(future_run_a + future_run_b)
                + 0.05
                * abs(
                    float(candidate["distance_A"])
                    - config.preferred_distance_A
                )
                + float(rng.uniform(0.0, 0.15))
            )
            if score < best_score:
                best_score = score
                best = candidate
            if index >= 500 and best is not None:
                break
        if best is None:
            fail("no_eligible_candidate_for_chain_pair_slot")
            return None
        key_a = _site_key(best["a"])
        key_b = _site_key(best["b"])
        used.update((key_a, key_b))
        center_counts[best["center_bin"]] += 1
        endpoint_counts[best["endpoint_bin_a"]] += 1
        endpoint_counts[best["endpoint_bin_b"]] += 1
        sequence_counts[(key_a[0], key_a[1] // config.sequence_bin_size)] += 1
        sequence_counts[(key_b[0], key_b[1] // config.sequence_bin_size)] += 1
        branch_counts[int(best["a"]["cu_index_in_cru"])] += 1
        branch_counts[int(best["b"]["cu_index_in_cru"])] += 1
        chain_branch_counts[
            (key_a[0], int(best["a"]["cu_index_in_cru"]))
        ] += 1
        chain_branch_counts[
            (key_b[0], int(best["b"]["cu_index_in_cru"]))
        ] += 1
        selected_positions[key_a[0]].append(int(best["a"]["sequence_index"]))
        selected_positions[key_b[0]].append(int(best["b"]["sequence_index"]))
        selected.append(best)

    for chain, rows in topology_targets["per_chain"].items():
        for branch, bound in rows.items():
            if chain_branch_counts[(int(chain), int(branch))] != int(
                bound["target"]
            ):
                fail("incomplete_per_chain_branch_target")
                return None
    endpoints_per_chain = 2 * config.crosslinks // len(
        topology_targets["per_chain"]
    )
    effective_max_run = max(
        config.max_unlinked_sequence_run,
        math.ceil(
            max(0, residues_per_chain - endpoints_per_chain)
            / max(1, endpoints_per_chain + 1)
        ),
    )
    if any(
        maximum_unlinked_run(positions) > effective_max_run
        for positions in selected_positions.values()
    ):
        fail("maximum_unlinked_sequence_run")
        return None
    return selected


def _solve_exact_bulk_network(
    *,
    sites: list[dict[str, Any]],
    candidates: list[dict[str, Any]],
    by_pair: dict[tuple[int, int], list[dict[str, Any]]],
    box_A: np.ndarray,
    chain_count: int,
    residues_per_chain: int,
    chain_quota: int,
    topology_targets: dict[str, Any],
    pair_coverage_target: int,
    pair_cap: int,
    config: Bulk3DSelectorConfig,
    rng: np.random.Generator,
) -> tuple[list[dict[str, Any]] | None, dict[str, Any]]:
    """Select valid endpoints first, then solve their exact edge matching."""

    import scipy
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    all_bins = [
        (x, y, z)
        for x in range(config.spatial_bins[0])
        for y in range(config.spatial_bins[1])
        for z in range(config.spatial_bins[2])
    ]

    def solve_binary(
        variable_count: int,
        constraints: list[tuple[dict[int, float], float, float]],
        objective: np.ndarray,
        *,
        time_limit_s: float,
    ) -> Any:
        matrix_rows: list[int] = []
        matrix_columns: list[int] = []
        matrix_values: list[float] = []
        lower: list[float] = []
        upper: list[float] = []
        for row_index, (coefficients, row_lower, row_upper) in enumerate(
            constraints
        ):
            for column, value in coefficients.items():
                if value:
                    matrix_rows.append(row_index)
                    matrix_columns.append(column)
                    matrix_values.append(float(value))
            lower.append(float(row_lower))
            upper.append(float(row_upper))
        matrix = coo_matrix(
            (matrix_values, (matrix_rows, matrix_columns)),
            shape=(len(constraints), variable_count),
        ).tocsr()
        return milp(
            objective,
            integrality=np.ones(variable_count, dtype=int),
            bounds=Bounds(np.zeros(variable_count), np.ones(variable_count)),
            constraints=LinearConstraint(
                matrix, np.asarray(lower), np.asarray(upper)
            ),
            options={"time_limit": float(time_limit_s), "mip_rel_gap": 0.0},
        )

    site_indices_by_chain: dict[int, list[int]] = collections.defaultdict(list)
    site_indices_by_chain_branch: dict[
        tuple[int, int], list[int]
    ] = collections.defaultdict(list)
    site_indices_by_branch: dict[int, list[int]] = collections.defaultdict(list)
    site_indices_by_bin: dict[
        tuple[int, int, int], list[int]
    ] = collections.defaultdict(list)
    for index, site in enumerate(sites):
        chain = int(site["chain_index"])
        branch = int(site["cu_index_in_cru"])
        point = np.asarray([site["x_A"], site["y_A"], site["z_A"]])
        endpoint_bin = _bin_index(point, box_A, config.spatial_bins)
        site_indices_by_chain[chain].append(index)
        site_indices_by_chain_branch[(chain, branch)].append(index)
        site_indices_by_branch[branch].append(index)
        site_indices_by_bin[endpoint_bin].append(index)

    endpoint_constraints: list[tuple[dict[int, float], float, float]] = []
    for chain in range(chain_count):
        endpoint_constraints.append(
            ({index: 1.0 for index in site_indices_by_chain[chain]}, chain_quota, chain_quota)
        )
    for chain, branch_rows in topology_targets["per_chain"].items():
        for branch, bound in branch_rows.items():
            endpoint_constraints.append(
                (
                    {
                        index: 1.0
                        for index in site_indices_by_chain_branch[
                            (int(chain), int(branch))
                        ]
                    },
                    int(bound["target"]),
                    int(bound["target"]),
                )
            )
    for branch, bound in topology_targets["global"].items():
        endpoint_constraints.append(
            (
                {
                    index: 1.0
                    for index in site_indices_by_branch[int(branch)]
                },
                int(bound["target"]),
                int(bound["target"]),
            )
        )

    effective_max_run = max(
        config.max_unlinked_sequence_run,
        math.ceil(
            max(0, residues_per_chain - chain_quota)
            / max(1, chain_quota + 1)
        ),
    )
    for chain in range(chain_count):
        ordered = sorted(
            site_indices_by_chain[chain],
            key=lambda index: int(sites[index]["sequence_index"]),
        )
        for left_position, left_index in enumerate(ordered):
            left_sequence = int(sites[left_index]["sequence_index"])
            for right_index in ordered[left_position + 1 :]:
                if (
                    int(sites[right_index]["sequence_index"]) - left_sequence
                    >= config.min_sequence_separation
                ):
                    break
                endpoint_constraints.append(
                    ({left_index: 1.0, right_index: 1.0}, -math.inf, 1.0)
                )
        for start in range(max(0, residues_per_chain - effective_max_run)):
            window = {
                index: 1.0
                for index in ordered
                if start
                <= int(sites[index]["sequence_index"])
                <= start + effective_max_run
            }
            if not window:
                return None, {
                    "accepted": False,
                    "method": "decomposed_binary_milp",
                    "failure": "empty_maximum_run_window",
                    "chain": chain,
                    "window_start": start,
                }
            endpoint_constraints.append((window, 1.0, math.inf))
        if config.max_sequence_per_chain_bin > 0:
            bins: dict[int, list[int]] = collections.defaultdict(list)
            for index in ordered:
                bins[
                    int(sites[index]["sequence_index"])
                    // config.sequence_bin_size
                ].append(index)
            for indices in bins.values():
                endpoint_constraints.append(
                    (
                        {index: 1.0 for index in indices},
                        -math.inf,
                        config.max_sequence_per_chain_bin,
                    )
                )

    endpoint_bin_capacities = {
        index: len(site_indices_by_bin[spatial_bin])
        for index, spatial_bin in enumerate(all_bins)
    }
    endpoint_bin_targets = _uniform_targets_when_available(
        endpoint_bin_capacities, 2 * config.crosslinks
    )
    endpoint_half_span = max(1, config.max_endpoint_bin_span // 2)
    for bin_index, spatial_bin in enumerate(all_bins):
        target = endpoint_bin_targets[bin_index]
        endpoint_constraints.append(
            (
                {index: 1.0 for index in site_indices_by_bin[spatial_bin]},
                max(0, target - endpoint_half_span),
                min(endpoint_bin_capacities[bin_index], target + endpoint_half_span),
            )
        )

    endpoint_objective = rng.uniform(0.0, 1.0e-3, len(sites))
    endpoint_objective += np.asarray(
        [
            abs(int(site["sequence_index"]) - (residues_per_chain - 1) / 2.0)
            * 1.0e-5
            for site in sites
        ]
    )
    endpoint_result = solve_binary(
        len(sites),
        endpoint_constraints,
        endpoint_objective,
        time_limit_s=min(60.0, config.topology_milp_time_limit_s),
    )
    endpoint_audit = {
        "solver_success": bool(endpoint_result.success),
        "solver_status": int(endpoint_result.status),
        "solver_message": str(endpoint_result.message),
        "variable_count": len(sites),
        "constraint_count": len(endpoint_constraints),
        "spatial_bin_targets": {
            ":".join(map(str, all_bins[index])): target
            for index, target in endpoint_bin_targets.items()
        },
        "spatial_bin_half_span": endpoint_half_span,
    }
    if not endpoint_result.success or endpoint_result.x is None:
        return None, {
            "accepted": False,
            "method": "decomposed_binary_milp",
            "scipy_version": scipy.__version__,
            "failure": "endpoint_selection",
            "endpoint_selection": endpoint_audit,
        }
    selected_site_ids = {
        str(sites[index]["site_id"])
        for index, value in enumerate(endpoint_result.x)
        if value > 0.5
    }
    endpoint_bin_counts = collections.Counter(
        _bin_index(
            np.asarray([site["x_A"], site["y_A"], site["z_A"]]),
            box_A,
            config.spatial_bins,
        )
        for site in sites
        if str(site["site_id"]) in selected_site_ids
    )
    endpoint_audit["selected_endpoint_count"] = len(selected_site_ids)
    endpoint_audit["spatial_bin_counts"] = {
        ":".join(map(str, key)): endpoint_bin_counts[key] for key in all_bins
    }

    effective_partner_degree = min(
        config.min_partner_degree, chain_count - 1, chain_quota
    )
    effective_pair_coverage = max(
        pair_coverage_target,
        math.ceil(chain_count * effective_partner_degree / 2),
    )
    pair_targets = _target_pair_counts(
        chain_count=chain_count,
        chain_quota=chain_quota,
        crosslinks=config.crosslinks,
        pair_cap=pair_cap,
        pair_coverage_target=effective_pair_coverage,
        min_partner_degree=effective_partner_degree,
        by_pair=by_pair,
        rng=rng,
    )
    if pair_targets is None:
        return None, {
            "accepted": False,
            "method": "decomposed_binary_milp",
            "scipy_version": scipy.__version__,
            "failure": "chain_pair_targets",
            "endpoint_selection": endpoint_audit,
        }

    matching_edges = [
        candidate
        for pair in pair_targets
        for candidate in by_pair[pair]
        if str(candidate["a"]["site_id"]) in selected_site_ids
        and str(candidate["b"]["site_id"]) in selected_site_ids
    ]
    incidence: dict[str, list[int]] = collections.defaultdict(list)
    edges_by_pair: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    edges_by_bin: dict[tuple[int, int, int], list[int]] = collections.defaultdict(list)
    for edge_index, candidate in enumerate(matching_edges):
        incidence[str(candidate["a"]["site_id"])].append(edge_index)
        incidence[str(candidate["b"]["site_id"])].append(edge_index)
        pair = tuple(
            sorted(
                (
                    int(candidate["a"]["chain_index"]),
                    int(candidate["b"]["chain_index"]),
                )
            )
        )
        edges_by_pair[pair].append(edge_index)
        edges_by_bin[tuple(candidate["center_bin"])].append(edge_index)
    missing_endpoints = sorted(
        site_id for site_id in selected_site_ids if not incidence[site_id]
    )
    if missing_endpoints:
        return None, {
            "accepted": False,
            "method": "decomposed_binary_milp",
            "scipy_version": scipy.__version__,
            "failure": "selected_endpoint_without_candidate_edge",
            "missing_endpoint_count": len(missing_endpoints),
            "endpoint_selection": endpoint_audit,
        }

    matching_constraints: list[tuple[dict[int, float], float, float]] = []
    for site_id in sorted(selected_site_ids):
        matching_constraints.append(
            ({index: 1.0 for index in incidence[site_id]}, 1.0, 1.0)
        )
    for pair, count in pair_targets.items():
        matching_constraints.append(
            ({index: 1.0 for index in edges_by_pair[pair]}, count, count)
        )
    center_bin_capacities = {
        index: len(edges_by_bin[spatial_bin])
        for index, spatial_bin in enumerate(all_bins)
    }
    center_bin_targets = _uniform_targets_when_available(
        center_bin_capacities, config.crosslinks
    )
    center_half_span = max(1, config.max_center_bin_span // 2)
    for bin_index, spatial_bin in enumerate(all_bins):
        target = center_bin_targets[bin_index]
        matching_constraints.append(
            (
                {index: 1.0 for index in edges_by_bin[spatial_bin]},
                max(0, target - center_half_span),
                min(center_bin_capacities[bin_index], target + center_half_span),
            )
        )
    matching_objective = np.asarray(
        [
            abs(float(candidate["distance_A"]) - config.preferred_distance_A)
            / max(1.0, config.preferred_distance_A)
            + float(rng.uniform(0.0, 1.0e-4))
            for candidate in matching_edges
        ]
    )
    matching_result = solve_binary(
        len(matching_edges),
        matching_constraints,
        matching_objective,
        time_limit_s=config.topology_milp_time_limit_s,
    )
    matching_audit = {
        "solver_success": bool(matching_result.success),
        "solver_status": int(matching_result.status),
        "solver_message": str(matching_result.message),
        "candidate_edge_count": len(matching_edges),
        "constraint_count": len(matching_constraints),
        "chain_pair_count": len(pair_targets),
        "chain_pair_max": max(pair_targets.values(), default=0),
        "center_bin_targets": {
            ":".join(map(str, all_bins[index])): target
            for index, target in center_bin_targets.items()
        },
        "center_bin_half_span": center_half_span,
    }
    if not matching_result.success or matching_result.x is None:
        return None, {
            "accepted": False,
            "method": "decomposed_binary_milp",
            "scipy_version": scipy.__version__,
            "failure": "endpoint_pairing",
            "endpoint_selection": endpoint_audit,
            "endpoint_pairing": matching_audit,
        }
    selected = [
        matching_edges[index]
        for index, value in enumerate(matching_result.x)
        if value > 0.5
    ]
    center_counts = collections.Counter(
        tuple(candidate["center_bin"]) for candidate in selected
    )
    matching_audit["selected_edge_count"] = len(selected)
    matching_audit["center_bin_counts"] = {
        ":".join(map(str, key)): center_counts[key] for key in all_bins
    }
    return selected, {
        "accepted": len(selected) == config.crosslinks,
        "method": "decomposed_binary_milp",
        "scipy_version": scipy.__version__,
        "endpoint_selection": endpoint_audit,
        "endpoint_pairing": matching_audit,
    }


def _selection_metrics(
    selected: list[dict[str, Any]],
    *,
    chain_count: int,
    config: Bulk3DSelectorConfig,
) -> dict[str, Any]:
    chains = collections.Counter()
    pairs = collections.Counter()
    partners = {chain: set() for chain in range(chain_count)}
    centers = collections.Counter(row["center_bin"] for row in selected)
    endpoints = collections.Counter(
        endpoint
        for row in selected
        for endpoint in (row["endpoint_bin_a"], row["endpoint_bin_b"])
    )
    used = set()
    for row in selected:
        a = _site_key(row["a"])
        b = _site_key(row["b"])
        used.update((a, b))
        chains.update((a[0], b[0]))
        pair = tuple(sorted((a[0], b[0])))
        pairs[pair] += 1
        partners[a[0]].add(b[0])
        partners[b[0]].add(a[0])
    all_bins = [
        (x, y, z)
        for x in range(config.spatial_bins[0])
        for y in range(config.spatial_bins[1])
        for z in range(config.spatial_bins[2])
    ]
    center_values = [centers[key] for key in all_bins]
    endpoint_values = [endpoints[key] for key in all_bins]
    endpoint_mean = 2.0 * config.crosslinks / chain_count
    endpoint_chain_values = [chains[chain] for chain in range(chain_count)]
    pair_rules = bulk3d_pair_contract(
        chains=chain_count,
        crosslinks=config.crosslinks,
        default_pair_cap=config.max_pair_count,
        default_pair_coverage=config.min_pair_coverage,
        default_partner_degree=config.min_partner_degree,
        strict_pair_cap=config.strict_pair_cap,
    )
    return {
        "selected_link_count": len(selected),
        "selected_endpoint_count": len(used),
        "duplicate_endpoint_count": 2 * len(selected) - len(used),
        "same_chain_count": sum(
            int(row["a"]["chain_index"] == row["b"]["chain_index"])
            for row in selected
        ),
        "expected_endpoints_per_chain": endpoint_mean,
        "endpoints_per_chain": {
            str(chain): chains[chain] for chain in range(chain_count)
        },
        "chain_endpoint_cv": _cv(endpoint_chain_values),
        "chain_endpoint_span": max(endpoint_chain_values, default=0)
        - min(endpoint_chain_values, default=0),
        "chain_pair_coverage": len(pairs),
        "chain_pair_coverage_target": pair_rules["effective_pair_coverage"],
        "chain_pair_max": max(pairs.values(), default=0),
        "chain_pair_max_target": pair_rules["effective_pair_cap"],
        "min_partner_degree": min(
            (len(partners[chain]) for chain in range(chain_count)), default=0
        ),
        "min_partner_degree_target": pair_rules["effective_partner_degree"],
        "pair_rule_contract": pair_rules,
        "crosslink_center_bin_counts": {
            ":".join(map(str, key)): centers[key] for key in all_bins
        },
        "crosslink_center_bin_cv": _cv(center_values),
        "crosslink_center_bin_span": max(center_values, default=0)
        - min(center_values, default=0),
        "endpoint_bin_counts": {
            ":".join(map(str, key)): endpoints[key] for key in all_bins
        },
        "endpoint_bin_cv": _cv(endpoint_values),
        "endpoint_bin_span": max(endpoint_values, default=0)
        - min(endpoint_values, default=0),
        "spatial_bins": list(config.spatial_bins),
    }


def _accepted(
    metrics: dict[str, Any],
    config: Bulk3DSelectorConfig,
    *,
    require_refined_topology: bool = True,
) -> bool:
    return bool(
        metrics["selected_link_count"] == config.crosslinks
        and metrics["selected_endpoint_count"] == 2 * config.crosslinks
        and metrics["duplicate_endpoint_count"] == 0
        and metrics["same_chain_count"] == 0
        and metrics["chain_endpoint_span"] == 0
        and metrics["chain_pair_coverage"]
        >= metrics["chain_pair_coverage_target"]
        and metrics["chain_pair_max"] <= metrics["chain_pair_max_target"]
        and metrics["min_partner_degree"]
        >= metrics["min_partner_degree_target"]
        and (
            not config.spatial_hard_gates
            or (
                metrics["crosslink_center_bin_cv"] <= config.max_center_bin_cv
                and metrics["endpoint_bin_cv"] <= config.max_endpoint_bin_cv
                and metrics["crosslink_center_bin_span"]
                <= config.max_center_bin_span
                and metrics["endpoint_bin_span"] <= config.max_endpoint_bin_span
            )
        )
        and (
            not require_refined_topology
            or (
                metrics.get("branch_index_balance_passed") is True
                and metrics.get("maximum_unlinked_sequence_run_passed") is True
                and metrics.get("sequence_spacing_passed") is True
                and metrics.get("sequence_bin_balance_passed") is True
            )
        )
    )


def run_bulk3d_selector(
    *,
    gro_path: Path,
    output_dir: Path,
    chain_count: int,
    residues_per_chain: int,
    site_definition: ReactionSiteDefinition,
    config: Bulk3DSelectorConfig,
) -> dict[str, Any]:
    """Select an xyz-periodic network under spatial and topology hard gates."""

    gro_path = gro_path.resolve()
    output_dir = output_dir.resolve()
    pair_rules = bulk3d_pair_contract(
        chains=chain_count,
        crosslinks=config.crosslinks,
        default_pair_cap=config.max_pair_count,
        default_pair_coverage=config.min_pair_coverage,
        default_partner_degree=config.min_partner_degree,
        strict_pair_cap=config.strict_pair_cap,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    sites, _residue_order, box_values = build_site_inventory(
        gro_path,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        site_definition=site_definition,
    )
    sites_per_chain = collections.Counter(int(site["chain_index"]) for site in sites)
    if any(sites_per_chain[chain] < pair_rules["endpoints_per_chain"] for chain in range(chain_count)):
        message = "bulk3d_pair_config_infeasible: endpoint quota exceeds available sites in source GRO"
        failure = {"accepted": False, "failure_reason": "invalid_input", "error": message}
        write_json(output_dir / "selector_audit.json", failure)
        raise SelectorFailure("invalid_input", message, failure)
    box_A = np.asarray(box_values, dtype=float)
    write_csv_rows(output_dir / "eligible_sites.csv", sites)
    candidates, by_pair = _build_candidates(sites, box_A, config)
    candidate_hash = _candidate_hash(candidates)
    write_json(
        output_dir / "candidate_pool_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_candidate_pool",
            "accepted": bool(candidates),
            "failure_category": None if candidates else "geometry_candidate_pool_empty",
            "candidate_count": len(candidates),
            "candidate_sha256": candidate_hash,
            "distance_window_A": [config.min_distance_A, config.max_distance_A],
            "pbc_dimensions": "xyz",
            "box_A": box_A.tolist(),
        },
    )
    if not candidates:
        message = "No bulk3d crosslink candidates satisfy the distance window"
        failure = {
            "accepted": False, "failure_reason": "candidate_window_empty",
            "error": message, "candidate_count": 0,
            "distance_window_A": [config.min_distance_A, config.max_distance_A],
        }
        write_json(output_dir / "selector_audit.json", failure)
        raise SelectorFailure("candidate_window_empty", message, failure)

    chain_quota = 2 * config.crosslinks // chain_count
    topology_targets = _topology_uniformity_targets(
        sites,
        chain_count=chain_count,
        endpoints_per_chain=chain_quota,
        eligible_branch_indices=site_definition.eligible_cu_indices,
        tolerance=config.branch_quota_tolerance,
        global_tolerance=0,
    )
    pair_coverage_target = int(pair_rules["effective_pair_coverage"])
    pair_cap = int(pair_rules["effective_pair_cap"])
    best_selected: list[dict[str, Any]] | None = None
    best_metrics: dict[str, Any] | None = None
    best_score: tuple[float, ...] | None = None
    accepted_trial: int | None = None
    selection_failure_counts: collections.Counter[str] = collections.Counter()
    rng = np.random.default_rng(config.seed)
    best_selected, exact_solver_audit = _solve_exact_bulk_network(
        sites=sites,
        candidates=candidates,
        by_pair=by_pair,
        box_A=box_A,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        chain_quota=chain_quota,
        topology_targets=topology_targets,
        pair_coverage_target=pair_coverage_target,
        pair_cap=pair_cap,
        config=config,
        rng=rng,
    )
    if best_selected is not None:
        best_metrics = _selection_metrics(
            best_selected, chain_count=chain_count, config=config
        )
        accepted_trial = -1

    for trial in range(config.trials if best_selected is None else 0):
        targets = _target_pair_counts(
            chain_count=chain_count,
            chain_quota=chain_quota,
            crosslinks=config.crosslinks,
            pair_cap=pair_cap,
            pair_coverage_target=max(
                pair_coverage_target,
                math.ceil(
                    chain_count
                    * min(config.min_partner_degree, chain_count - 1, chain_quota)
                    / 2
                ),
            ),
            min_partner_degree=min(
                config.min_partner_degree, chain_count - 1, chain_quota
            ),
            by_pair=by_pair,
            rng=rng,
        )
        if targets is None:
            continue
        selected = _select_for_targets(
            targets,
            by_pair,
            config,
            rng,
            topology_targets=topology_targets,
            residues_per_chain=residues_per_chain,
            failure_counts=selection_failure_counts,
        )
        if selected is None:
            continue
        metrics = _selection_metrics(
            selected, chain_count=chain_count, config=config
        )
        score = (
            float(metrics["chain_endpoint_cv"]),
            max(
                0.0,
                float(metrics["chain_pair_coverage_target"])
                - float(metrics["chain_pair_coverage"]),
            ),
            max(
                0.0,
                float(metrics["min_partner_degree_target"])
                - float(metrics["min_partner_degree"]),
            ),
            float(metrics["crosslink_center_bin_cv"]),
            float(metrics["endpoint_bin_cv"]),
            float(metrics["crosslink_center_bin_span"]),
            float(metrics["endpoint_bin_span"]),
        )
        if best_score is None or score < best_score:
            best_score = score
            best_selected = selected
            best_metrics = metrics
        if _accepted(metrics, config, require_refined_topology=False):
            accepted_trial = trial
            best_selected = selected
            best_metrics = metrics
            break
    if best_selected is None or best_metrics is None:
        solver = exact_solver_audit.get(exact_solver_audit.get("failure"), {})
        reason = milp_failure_reason(solver.get("solver_status"), solver.get("solver_message", ""))
        # Infeasibility of a decomposed subproblem is not a proof for the full graph.
        if reason == "infeasible":
            reason = "no_solution"
        message = "bulk3d selector could not construct an exact endpoint-quota network"
        failure = {
            "accepted": False, "failure_reason": reason, "error": message,
            "exact_solver_audit": exact_solver_audit,
            "selection_failure_counts": dict(selection_failure_counts),
            "candidate_count": len(candidates), "candidate_sha256": candidate_hash,
        }
        write_json(output_dir / "selector_audit.json", failure)
        raise SelectorFailure(reason, message, failure)

    try:
        best_selected, topology_refinement = _refine_bulk_topology(
            best_selected,
            candidates,
            sites=sites,
            chain_count=chain_count,
            residues_per_chain=residues_per_chain,
            eligible_branch_indices=site_definition.eligible_cu_indices,
            box_A=box_A,
            config=config,
        )
    except SelectorFailure as exc:
        write_json(output_dir / "topology_uniformity_refinement_audit.json", exc.audit)
        write_json(output_dir / "selector_audit.json", {
            "accepted": False, "failure_reason": exc.reason, "error": str(exc),
            "candidate_count": len(candidates), "candidate_sha256": candidate_hash,
            "exact_solver_audit": exact_solver_audit,
        })
        raise
    write_json(
        output_dir / "topology_uniformity_refinement_audit.json",
        topology_refinement,
    )
    best_metrics = _selection_metrics(
        best_selected, chain_count=chain_count, config=config
    )
    topology_metrics = topology_refinement["final"]
    best_metrics.update(
        {
            "branch_index_counts": topology_metrics["branch_index_counts"],
            "branch_index_targets": topology_refinement["targets"]["global"],
            "branch_index_counts_per_chain": topology_metrics[
                "branch_index_counts_per_chain"
            ],
            "branch_index_balance_passed": (
                topology_metrics["branch_index_global_violation"] == 0
                and topology_metrics["branch_index_per_chain_violation"] == 0
            ),
            "minimum_selected_sequence_spacing": topology_metrics[
                "minimum_selected_sequence_spacing"
            ],
            "sequence_spacing_passed": (
                topology_metrics["minimum_spacing_violation"] == 0
            ),
            "sequence_bin_overflow": topology_metrics["sequence_bin_overflow"],
            "sequence_bin_balance_passed": (
                topology_metrics["sequence_bin_overflow"] == 0
            ),
            "maximum_unlinked_sequence_run": topology_metrics[
                "maximum_unlinked_sequence_run_observed"
            ],
            "maximum_unlinked_sequence_run_effective_limit": topology_metrics[
                "maximum_unlinked_sequence_run_effective"
            ],
            "maximum_unlinked_sequence_run_passed": (
                topology_metrics["maximum_unlinked_sequence_run_excess"] == 0
            ),
            "per_chain_sequence_runs": topology_metrics[
                "per_chain_sequence_runs"
            ],
            "topology_uniformity_refinement": topology_refinement,
            "topology_uniformity_refinement_audit": str(
                output_dir / "topology_uniformity_refinement_audit.json"
            ),
        }
    )

    rows: list[dict[str, Any]] = []
    for link_id, candidate in enumerate(best_selected):
        a = candidate["a"]
        b = candidate["b"]
        center = candidate["center_A"]
        rows.append(
            {
                "link_id": link_id,
                "site_a_id": a["site_id"],
                "chain_a": int(a["chain_index"]),
                "sequence_index_a": int(a["sequence_index"]),
                "cu_index_in_cru_a": int(a["cu_index_in_cru"]),
                "residue_global_index_a": int(a["residue_global_index"]),
                "residue_number_a": int(a["residue_number"]),
                "precursor_residue_a": a["precursor_residue_name"],
                "product_residue_a": a["product_residue_name"],
                "attachment_atom_a": a["attachment_atom_name"],
                "site_b_id": b["site_id"],
                "chain_b": int(b["chain_index"]),
                "sequence_index_b": int(b["sequence_index"]),
                "cu_index_in_cru_b": int(b["cu_index_in_cru"]),
                "residue_global_index_b": int(b["residue_global_index"]),
                "residue_number_b": int(b["residue_number"]),
                "precursor_residue_b": b["precursor_residue_name"],
                "product_residue_b": b["product_residue_name"],
                "attachment_atom_b": b["attachment_atom_name"],
                "distance_A": round(float(candidate["distance_A"]), 6),
                "center_x_A": round(float(center[0]), 6),
                "center_y_A": round(float(center[1]), 6),
                "center_z_A": round(float(center[2]), 6),
                "spatial_bin_x": int(candidate["center_bin"][0]),
                "spatial_bin_y": int(candidate["center_bin"][1]),
                "spatial_bin_z": int(candidate["center_bin"][2]),
                "endpoint_bin_a": ":".join(
                    map(str, candidate["endpoint_bin_a"])
                ),
                "endpoint_bin_b": ":".join(
                    map(str, candidate["endpoint_bin_b"])
                ),
                "pbc_dimensions": "xyz",
            }
        )
    write_csv_rows(output_dir / "selected_pairs.csv", rows)
    with (output_dir / "crosslink_balance_summary.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=("metric", "item", "count"))
        writer.writeheader()
        for item, count in best_metrics["endpoints_per_chain"].items():
            writer.writerow(
                {"metric": "chain_endpoints", "item": item, "count": count}
            )
        for item, count in best_metrics["crosslink_center_bin_counts"].items():
            writer.writerow(
                {"metric": "crosslink_center_bin", "item": item, "count": count}
            )
        for item, count in best_metrics["endpoint_bin_counts"].items():
            writer.writerow(
                {"metric": "endpoint_bin", "item": item, "count": count}
            )
        for item, count in best_metrics["branch_index_counts"].items():
            writer.writerow(
                {"metric": "branch_index", "item": item, "count": count}
            )
        for chain, row in best_metrics["per_chain_sequence_runs"].items():
            writer.writerow(
                {
                    "metric": "maximum_unlinked_sequence_run",
                    "item": chain,
                    "count": row["maximum_unlinked_run"],
                }
            )

    accepted = _accepted(best_metrics, config)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "metadata_driven_balanced_periodic_3d_selector",
        "accepted": accepted,
        "failure_category": None if accepted else "selector_search_failed",
        "failure_reason": None if accepted else "hard_gate_rejected",
        "accepted_trial": accepted_trial,
        "exact_solver_audit": exact_solver_audit,
        "source_gro": str(gro_path),
        "eligible_site_count": len(sites),
        "candidate_count": len(candidates),
        "candidate_sha256": candidate_hash,
        "pbc_dimensions": "xyz",
        "z_periodic_crosslinks_allowed": True,
        "selector_spatial_policy": (
            "hard_gate" if config.spatial_hard_gates else "ranking_and_audit_only"
        ),
        "box_A": box_A.tolist(),
        "config": {**asdict(config), "spatial_bins": list(config.spatial_bins)},
        "pair_rule_contract": pair_rules,
        **best_metrics,
        "selected_pairs": str(output_dir / "selected_pairs.csv"),
        "eligible_sites": str(output_dir / "eligible_sites.csv"),
        "hard_gate_policy": (
            "A network is emitted only when exact endpoint quotas, chain-pair "
            "diversity, partner degree, pair multiplicity, branch-index balance, "
            "sequence spacing, and maximum unlinked runs all pass. Periodic 3D "
            "spatial metrics rank and audit selector output; relaxed/annealed "
            "bulk structures remain subject to strict bulk3d spatial QC."
        ),
    }
    write_json(output_dir / "selector_audit.json", audit)
    if not audit["accepted"]:
        raise SelectorFailure(
            "hard_gate_rejected",
            "bulk3d selector exhausted its search without passing all hard gates; "
            f"best metrics: {best_metrics}", audit,
        )
    return audit
