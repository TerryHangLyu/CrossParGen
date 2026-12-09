from __future__ import annotations

import collections
import contextlib
import csv
import hashlib
import importlib.util
import math
import os
import random
import shutil
import time
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any, Iterator

from .audit import utc_timestamp, write_csv_rows, write_json
from .selector_failure import milp_failure_reason
from .selector_runtime import PINNED_V5_SHA256
from .topology_uniformity import (
    DEFAULT_MIN_PAIR_COVERAGE,
    DEFAULT_MIN_PARTNER_DEGREE,
    effective_dry2d_pair_cap,
    effective_topology_diversity_targets,
)

DEFAULT_SELECTOR_DISTANCE_WINDOW_A = (10.0, 50.0)


class SelectorFailure(ValueError):
    def __init__(self, reason: str, message: str, audit: dict[str, Any] | None = None):
        super().__init__(f"{reason}: {message}")
        self.reason = reason
        self.audit = audit if audit is not None else {}


def validate_selector_distance_window(bounds: tuple[float, float]) -> None:
    lower, upper = bounds
    if not (math.isfinite(lower) and math.isfinite(upper) and 0 <= lower < upper):
        raise SelectorFailure(
            "invalid_input", "selector distance window requires finite 0 <= MIN < MAX (angstroms)"
        )


@dataclass(frozen=True)
class ReactionSiteDefinition:
    precursor_residue_names: tuple[str, ...]
    product_residue_name: str
    attachment_atom_name: str
    cu_count_per_cru: int
    eligible_cu_indices: tuple[int, ...]
    attachment_atom_by_precursor: tuple[tuple[str, str], ...] = ()
    product_residue_by_precursor: tuple[tuple[str, str], ...] = ()


@dataclass(frozen=True)
class V5SelectorConfig:
    crosslinks: int = 120
    min_distance_A: float = DEFAULT_SELECTOR_DISTANCE_WINDOW_A[0]
    max_distance_A: float = DEFAULT_SELECTOR_DISTANCE_WINDOW_A[1]
    distance_policy: str = "window"
    pbc_dimensions: str = "xy"
    min_sequence_separation: int = 3
    sequence_bin_size: int = 30
    xy_bins: int = 5
    z_bins: int = 6
    candidate_pool: int = 8000
    min_center_A: float = 4.0
    chain_weight: float = 5.0
    sequence_weight: float = 3.0
    xy_weight: float = 3.0
    z_weight: float = 15.0
    pair_weight: float = 5.0
    cluster_weight: float = 2.0
    distance_weight: float = 0.5
    quota_trials: int = 80
    quota_jitter: float = 0.65
    max_pair_count: int | None = None
    max_xy_per_bin: int = 0
    max_z_per_bin: int = 0
    min_z_per_bin: int = 0
    max_sequence_per_chain_bin: int = 7
    hard_min_center: bool = False
    min_pair_coverage: int = DEFAULT_MIN_PAIR_COVERAGE
    min_partner_degree: int = DEFAULT_MIN_PARTNER_DEGREE
    pair_coverage_weight: float = 2.0
    branch_quota_tolerance: int = 1
    max_unlinked_sequence_run: int = 12
    topology_refinement_iterations: int = 100_000
    topology_refinement_restarts: int = 3
    topology_refinement_stall_iterations: int = 2_000
    topology_refinement_progress_interval: int = 250
    topology_direct_milp_candidate_threshold: int = 30_000
    topology_direct_milp_global_violation_threshold: int = 24
    topology_milp_fallback: bool = True
    topology_milp_time_limit_s: float = 300.0
    topology_milp_relative_gap: float = 1.0
    z_lower_quantile: float = 0.02
    z_upper_quantile: float = 0.98
    endpoint_wall_margin_A: float = 0.0
    endpoint_attachment_distance_a_A: float = 0.0
    endpoint_attachment_distance_b_A: float = 0.0
    seed: int = 1009179
    v5_environment: dict[str, str] = field(
        default_factory=lambda: {
            "XLINK_TOPOLOGY_SELECTOR": "chain_driven",
            "XLINK_ENDPOINT_Z_CAP_TOL": "12",
            "XLINK_ENDPOINT_Z_DYNAMIC_CAP": "0",
            "XLINK_MAX_ENDPOINT_Z_PER_BIN": "0",
            "XLINK_Z_POOL_EXTRA_PER_BIN": "300",
            "XLINK_CHAIN_SCAN_LIMIT": "600",
            "XLINK_PRIMARY_SCAN_LIMIT": "8",
            "XLINK_TAIL_REPAIR_FULL_PAIR_LIMIT": "0",
            "XLINK_TAIL_REPAIR_PAIR_LIMIT": "300",
            "XLINK_TAIL_REPAIR_PASSES": "200",
            "XLINK_TAIL_REPAIR_PAIR_CAP_EXTRA": "0",
            "XLINK_TAIL_LOCAL_REBUILD_TRIALS": "300",
            "XLINK_STOP_AFTER_FIRST_COMPLETE": "1",
            "XLINK_ENABLE_STRICT_TOPOLOGY_SELECTOR": "1",
            "XLINK_ENABLE_MATCHING_FALLBACK": "0",
        }
    )


def effective_topology_targets(
    config: V5SelectorConfig,
    *,
    chain_count: int,
) -> dict[str, int]:
    """Compatibility wrapper for the shared topology-diversity contract."""
    return effective_topology_diversity_targets(
        chain_count=chain_count,
        crosslinks=config.crosslinks,
        requested_min_pair_coverage=config.min_pair_coverage,
        requested_min_partner_degree=config.min_partner_degree,
    )


def _pair_cap_for(config: V5SelectorConfig, chain_count: int) -> int:
    if config.max_pair_count is not None:
        if config.max_pair_count < 1:
            raise SelectorFailure("invalid_input", "the chain-pair cap must be positive")
        return config.max_pair_count
    return effective_dry2d_pair_cap(chain_count, config.crosslinks)


def effective_candidate_distance_bounds(
    config: V5SelectorConfig,
    box_A: list[float],
) -> tuple[float, float, bool]:
    """Return selector candidate bounds without changing physical PBC semantics."""
    if config.distance_policy == "window":
        validate_selector_distance_window((config.min_distance_A, config.max_distance_A))
        return float(config.min_distance_A), float(config.max_distance_A), True
    if config.distance_policy != "topology_only_experimental":
        raise ValueError(
            f"Unsupported selector distance policy: {config.distance_policy}"
        )
    if config.pbc_dimensions == "xy":
        maximum = math.sqrt(
            (0.5 * float(box_A[0])) ** 2
            + (0.5 * float(box_A[1])) ** 2
            + float(box_A[2]) ** 2
        )
    else:
        maximum = 0.5 * math.sqrt(sum(float(value) ** 2 for value in box_A))
    return 0.0, maximum + 1.0e-6, False


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_gro(path: Path) -> tuple[list[dict[str, Any]], list[float]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid GRO file: {path}")
    atom_count = int(lines[1].strip())
    atom_lines = lines[2 : 2 + atom_count]
    if len(atom_lines) != atom_count:
        raise ValueError(f"GRO atom count mismatch in {path}")
    atoms: list[dict[str, Any]] = []
    for line_index, line in enumerate(atom_lines, start=1):
        try:
            atoms.append(
                {
                    "file_atom_index": line_index,
                    "residue_number": int(line[:5]),
                    "residue_name": line[5:10].strip(),
                    "atom_name": line[10:15].strip(),
                    "atom_number": int(line[15:20]),
                    "x_A": float(line[20:28]) * 10.0,
                    "y_A": float(line[28:36]) * 10.0,
                    "z_A": float(line[36:44]) * 10.0,
                }
            )
        except ValueError as exc:
            raise ValueError(f"Cannot parse GRO atom line {line_index}: {line!r}") from exc
    box_values = [float(value) * 10.0 for value in lines[2 + atom_count].split()]
    if len(box_values) not in {3, 9}:
        raise ValueError("Only rectangular or triclinic GRO boxes are supported")
    if len(box_values) == 9 and any(abs(value) > 1.0e-12 for value in box_values[3:]):
        raise ValueError("The pinned v5 selector adapter currently requires an orthorhombic box")
    return atoms, box_values[:3]


def build_site_inventory(
    gro_path: Path,
    *,
    chain_count: int,
    residues_per_chain: int,
    site_definition: ReactionSiteDefinition,
) -> tuple[list[dict[str, Any]], list[tuple[str, str]], list[float]]:
    atoms, box_A = _read_gro(gro_path)
    residues: list[dict[str, Any]] = []
    for atom in atoms:
        residue_key = (atom["residue_number"], atom["residue_name"])
        if not residues or residues[-1]["input_key"] != residue_key:
            residues.append(
                {
                    "input_key": residue_key,
                    "residue_number": atom["residue_number"],
                    "residue_name": atom["residue_name"],
                    "atoms": [],
                }
            )
        residues[-1]["atoms"].append(atom)
    expected_residues = chain_count * residues_per_chain
    if len(residues) != expected_residues:
        raise ValueError(
            f"Expected {expected_residues} residues ({chain_count}x{residues_per_chain}), "
            f"found {len(residues)}"
        )

    sites: list[dict[str, Any]] = []
    residue_order_keys: list[tuple[str, str]] = []
    precursor_names = set(site_definition.precursor_residue_names)
    eligible_cu_indices = set(site_definition.eligible_cu_indices)
    attachment_atom_by_precursor = dict(site_definition.attachment_atom_by_precursor)
    product_residue_by_precursor = dict(site_definition.product_residue_by_precursor)
    unknown_attachment_precursors = set(attachment_atom_by_precursor) - precursor_names
    unknown_product_precursors = set(product_residue_by_precursor) - precursor_names
    if unknown_attachment_precursors or unknown_product_precursors:
        raise ValueError(
            "Per-precursor reaction-site mappings reference residues outside "
            f"precursor_residue_names: attachment={sorted(unknown_attachment_precursors)}, "
            f"product={sorted(unknown_product_precursors)}"
        )
    for global_index, residue in enumerate(residues):
        chain_index, sequence_index = divmod(global_index, residues_per_chain)
        chain_id = str(chain_index)
        sequence_id = str(sequence_index + 1)
        residue_order_keys.append((chain_id, sequence_id))
        cu_index = sequence_index % site_definition.cu_count_per_cru
        if residue["residue_name"] not in precursor_names or cu_index not in eligible_cu_indices:
            continue
        attachment_atom_name = attachment_atom_by_precursor.get(
            residue["residue_name"], site_definition.attachment_atom_name
        )
        matches = [
            atom
            for atom in residue["atoms"]
            if atom["atom_name"] == attachment_atom_name
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Expected one {attachment_atom_name} in chain {chain_index} "
                f"sequence {sequence_index}, found {len(matches)}"
            )
        atom = matches[0]
        sites.append(
            {
                "site_id": f"chain{chain_index}:cu{sequence_index}",
                "chain_index": chain_index,
                "chain_id": chain_id,
                "sequence_index": sequence_index,
                "sequence_id": sequence_id,
                "cu_index_in_cru": cu_index,
                "residue_global_index": global_index,
                "residue_number": residue["residue_number"],
                "precursor_residue_name": residue["residue_name"],
                "product_residue_name": product_residue_by_precursor.get(
                    residue["residue_name"], site_definition.product_residue_name
                ),
                "attachment_atom_name": attachment_atom_name,
                "attachment_atom_number": atom["atom_number"],
                "x_A": atom["x_A"],
                "y_A": atom["y_A"],
                "z_A": atom["z_A"],
            }
        )
    return sites, residue_order_keys, box_A


def _load_pinned_v5(path: Path) -> Any:
    actual_hash = _sha256(path)
    if actual_hash != PINNED_V5_SHA256:
        raise ValueError(
            f"v5 selector hash changed: expected {PINNED_V5_SHA256}, found {actual_hash}"
        )
    spec = importlib.util.spec_from_file_location("xpoly_pinned_v5_selector", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import pinned v5 selector from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextlib.contextmanager
def _temporary_environment(values: dict[str, str]) -> Iterator[None]:
    previous = {key: os.environ.get(key) for key in values}
    os.environ.update(values)
    try:
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


@contextlib.contextmanager
def _working_directory(path: Path) -> Iterator[None]:
    previous = Path.cwd()
    path.mkdir(parents=True, exist_ok=True)
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def _candidate_hash(candidates: list[dict[str, Any]]) -> str:
    digest = hashlib.sha256()
    for candidate in candidates:
        a = candidate["a"]
        b = candidate["b"]
        digest.update(
            (
                f"{a['chain']}:{a['resseq']}|{b['chain']}:{b['resseq']}|"
                f"{float(candidate['dist']):.10f}\n"
            ).encode("ascii")
        )
    return digest.hexdigest()


def _topology_only_balanced_seed(
    candidates: list[dict[str, Any]],
    *,
    chain_count: int,
    crosslinks: int,
) -> list[tuple[dict[str, Any], dict[str, Any], float]]:
    """Build a cheap deterministic seed before exact decomposed refinement."""

    endpoints_per_chain = 2 * crosslinks // chain_count
    if (
        endpoints_per_chain * chain_count != 2 * crosslinks
        or endpoints_per_chain % 2
        or chain_count < 3
    ):
        raise ValueError(
            "Topology-only balanced seed requires an even endpoint quota per "
            "chain and at least three chains"
        )
    atoms_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    for candidate in candidates:
        for atom in (candidate["a"], candidate["b"]):
            atoms_by_key.setdefault(_site_key(atom), atom)
    atoms_by_chain: dict[int, list[dict[str, Any]]] = {
        chain: [] for chain in range(chain_count)
    }
    for atom in atoms_by_key.values():
        atoms_by_chain[int(atom["chain"])].append(atom)
    for chain, atoms in atoms_by_chain.items():
        atoms.sort(key=lambda atom: (int(atom["resseq"]), _site_key(atom)))
        if len(atoms) < endpoints_per_chain:
            raise ValueError(
                f"Chain {chain} has only {len(atoms)} topology-only endpoints; "
                f"need {endpoints_per_chain}"
            )

    half = endpoints_per_chain // 2
    requested: list[tuple[tuple[str, str], tuple[str, str]]] = []
    for chain in range(chain_count):
        partner = (chain + 1) % chain_count
        left = atoms_by_chain[chain][:half]
        right = atoms_by_chain[partner][half:endpoints_per_chain]
        requested.extend((_site_key(a), _site_key(b)) for a, b in zip(left, right))
    requested_keys = {tuple(sorted(edge)): edge for edge in requested}
    matched: dict[
        tuple[tuple[str, str], tuple[str, str]], dict[str, Any]
    ] = {}
    for candidate in candidates:
        key = tuple(sorted((_site_key(candidate["a"]), _site_key(candidate["b"]))))
        if key in requested_keys:
            matched[key] = candidate
    missing = set(requested_keys) - set(matched)
    if missing:
        raise ValueError(
            "Topology-only complete-graph seed is missing requested edges: "
            f"{sorted(missing)[:5]}"
        )
    return [
        (
            matched[tuple(sorted(edge))]["a"],
            matched[tuple(sorted(edge))]["b"],
            float(matched[tuple(sorted(edge))]["dist"]),
        )
        for edge in requested
    ]


def _candidate_endpoint_wall_feasible(
    candidate: dict[str, Any],
    *,
    box_z_A: float,
    margin_A: float,
    attachment_distance_a_A: float,
    attachment_distance_b_A: float,
) -> bool:
    """Return whether one endpoint direction can keep both linker ends in bounds."""

    if margin_A <= 0.0:
        return True
    lower = float(margin_A)
    upper = float(box_z_A) - float(margin_A)
    if upper < lower:
        return False
    atom_a = candidate["a"]
    atom_b = candidate["b"]
    z_a = float(atom_a["z"])
    z_b = float(atom_b["z"])
    lower_u = -1.0
    upper_u = 1.0

    if attachment_distance_a_A > 0.0:
        lower_u = max(lower_u, (lower - z_a) / attachment_distance_a_A)
        upper_u = min(upper_u, (upper - z_a) / attachment_distance_a_A)
    elif not lower <= z_a <= upper:
        return False

    if attachment_distance_b_A > 0.0:
        lower_u = max(lower_u, (z_b - upper) / attachment_distance_b_A)
        upper_u = min(upper_u, (z_b - lower) / attachment_distance_b_A)
    elif not lower <= z_b <= upper:
        return False

    return lower_u <= upper_u + 1.0e-12


def _integer_targets_by_capacity(
    capacities: dict[int, int],
    total: int,
    *,
    tie_offset: int = 0,
) -> dict[int, int]:
    """Allocate an integer quota proportionally without exceeding availability."""
    if total < 0 or total > sum(capacities.values()):
        raise ValueError(
            f"Cannot allocate {total} endpoints across capacity {capacities}"
        )
    if not capacities:
        return {}
    capacity_total = sum(capacities.values())
    if capacity_total == 0:
        return {key: 0 for key in capacities}
    raw = {
        key: total * capacity / capacity_total
        for key, capacity in capacities.items()
    }
    targets = {
        key: min(capacities[key], int(math.floor(raw[key])))
        for key in capacities
    }
    remaining = total - sum(targets.values())
    ordered_keys = sorted(capacities)
    if ordered_keys:
        offset = tie_offset % len(ordered_keys)
        rotated = ordered_keys[offset:] + ordered_keys[:offset]
        tie_rank = {key: rank for rank, key in enumerate(rotated)}
    else:
        tie_rank = {}
    order = sorted(
        capacities,
        key=lambda key: (
            -(raw[key] - targets[key]),
            -capacities[key],
            tie_rank[key],
        ),
    )
    while remaining:
        progressed = False
        for key in order:
            if targets[key] >= capacities[key]:
                continue
            targets[key] += 1
            remaining -= 1
            progressed = True
            if not remaining:
                break
        if not progressed:
            raise ValueError("Availability-aware endpoint quota allocation stalled")
    return targets


def _coefficient_of_variation(values: list[int]) -> float:
    if not values:
        return 0.0
    mean = sum(values) / len(values)
    if mean == 0.0:
        return 0.0
    variance = sum((value - mean) ** 2 for value in values) / len(values)
    return variance**0.5 / mean


def _site_key(atom: dict[str, Any]) -> tuple[str, str]:
    return str(atom["chain"]), str(atom["resseq"])


def _topology_uniformity_targets(
    sites: list[dict[str, Any]],
    *,
    chain_count: int,
    endpoints_per_chain: int,
    eligible_branch_indices: tuple[int, ...],
    tolerance: int,
    global_tolerance: int = 0,
) -> dict[str, Any]:
    capacities: dict[int, dict[int, int]] = {
        chain: {branch: 0 for branch in eligible_branch_indices}
        for chain in range(chain_count)
    }
    for site in sites:
        capacities[int(site["chain_index"])][int(site["cu_index_in_cru"])] += 1
    # Rotate equal-remainder tie breaking between chains. Without this, every
    # chemically equivalent chain assigns its indivisible remainder to the
    # same low-numbered branch classes, creating a large artificial global
    # branch imbalance even when all classes have identical availability.
    per_chain_targets = {
        chain: _integer_targets_by_capacity(
            capacities[chain],
            endpoints_per_chain,
            tie_offset=chain,
        )
        for chain in range(chain_count)
    }
    global_targets = {
        branch: sum(per_chain_targets[chain][branch] for chain in range(chain_count))
        for branch in eligible_branch_indices
    }
    global_capacities = {
        branch: sum(capacities[chain][branch] for chain in range(chain_count))
        for branch in eligible_branch_indices
    }
    per_chain_bounds = {
        chain: {
            branch: {
                "target": per_chain_targets[chain][branch],
                "lower": max(0, per_chain_targets[chain][branch] - tolerance),
                "upper": min(
                    capacities[chain][branch],
                    per_chain_targets[chain][branch] + tolerance,
                ),
                "capacity": capacities[chain][branch],
            }
            for branch in eligible_branch_indices
        }
        for chain in range(chain_count)
    }
    global_bounds = {
        branch: {
            "target": global_targets[branch],
            "lower": max(0, global_targets[branch] - global_tolerance),
            "upper": min(
                global_capacities[branch],
                global_targets[branch] + global_tolerance,
            ),
            "capacity": global_capacities[branch],
        }
        for branch in eligible_branch_indices
    }
    return {
        "per_chain": per_chain_bounds,
        "global": global_bounds,
    }


def _bound_violation(value: int, bound: dict[str, int]) -> int:
    return max(0, int(bound["lower"]) - value, value - int(bound["upper"]))


def _selection_uniformity_metrics(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    *,
    site_by_key: dict[tuple[str, str], dict[str, Any]],
    targets: dict[str, Any],
    chain_count: int,
    residues_per_chain: int,
    config: V5SelectorConfig,
    geometry_module: Any,
    box_A: list[float],
    z_frame: dict[str, Any],
    spatial_cv_limits: dict[str, float] | None = None,
) -> dict[str, Any]:
    branch_indices = tuple(sorted(int(key) for key in targets["global"]))
    positions: dict[int, list[int]] = collections.defaultdict(list)
    branch_global: collections.Counter[int] = collections.Counter()
    branch_per_chain: collections.Counter[tuple[int, int]] = collections.Counter()
    sequence_bins: collections.Counter[tuple[int, int]] = collections.Counter()
    xy_counts: collections.Counter[tuple[int, int]] = collections.Counter()
    z_counts: collections.Counter[int] = collections.Counter()
    endpoint_z_counts: collections.Counter[int] = collections.Counter()
    used: set[tuple[str, str]] = set()
    duplicate_count = 0
    for atom_a, atom_b, distance in selected:
        candidate = {"a": atom_a, "b": atom_b, "dist": distance}
        for atom in (atom_a, atom_b):
            key = _site_key(atom)
            duplicate_count += int(key in used)
            used.add(key)
            site = site_by_key[key]
            chain = int(site["chain_index"])
            sequence = int(site["sequence_index"])
            branch = int(site["cu_index_in_cru"])
            positions[chain].append(sequence)
            branch_global[branch] += 1
            branch_per_chain[(chain, branch)] += 1
            sequence_bins[(chain, sequence // config.sequence_bin_size)] += 1
        xy_counts[geometry_module.xy_bin_for_pair(candidate, box_A, config.xy_bins)] += 1
        z_counts[
            geometry_module.z_bin_for_pair(
                candidate, box_A, config.z_bins, z_frame
            )
        ] += 1
        endpoint_a, endpoint_b = geometry_module.endpoint_z_bins_for_pair(
            candidate, box_A, config.z_bins, z_frame
        )
        endpoint_z_counts[endpoint_a] += 1
        endpoint_z_counts[endpoint_b] += 1

    per_chain_runs: dict[int, dict[str, Any]] = {}
    min_spacing = residues_per_chain
    run_excess = 0
    endpoints_per_chain = len(selected) * 2 // chain_count
    theoretical_minimum_run = math.ceil(
        max(0, residues_per_chain - endpoints_per_chain)
        / max(1, endpoints_per_chain + 1)
    )
    effective_max_run = max(
        config.max_unlinked_sequence_run,
        theoretical_minimum_run,
    )
    for chain in range(chain_count):
        ordered = sorted(positions[chain])
        spacings = [second - first for first, second in zip(ordered, ordered[1:])]
        if spacings:
            min_spacing = min(min_spacing, min(spacings))
        unlinked_runs = (
            [ordered[0]]
            + [spacing - 1 for spacing in spacings]
            + [residues_per_chain - 1 - ordered[-1]]
            if ordered
            else [residues_per_chain]
        )
        run_excess += sum(max(0, run - effective_max_run) for run in unlinked_runs)
        per_chain_runs[chain] = {
            "selected_sequence_indices": ordered,
            "minimum_spacing": min(spacings) if spacings else None,
            "maximum_spacing": max(spacings) if spacings else None,
            "maximum_unlinked_run": max(unlinked_runs),
            "leading_unlinked_run": unlinked_runs[0],
            "trailing_unlinked_run": unlinked_runs[-1],
        }

    global_branch_violation = sum(
        _bound_violation(branch_global[branch], targets["global"][branch])
        for branch in branch_indices
    )
    per_chain_branch_violation = sum(
        _bound_violation(
            branch_per_chain[(chain, branch)], targets["per_chain"][chain][branch]
        )
        for chain in range(chain_count)
        for branch in branch_indices
    )
    sequence_bin_overflow = sum(
        max(0, count - config.max_sequence_per_chain_bin)
        for count in sequence_bins.values()
        if config.max_sequence_per_chain_bin > 0
    )
    minimum_spacing_violation = max(
        0, config.min_sequence_separation - min_spacing
    )
    xy_values = [
        xy_counts[(x_bin, y_bin)]
        for x_bin in range(config.xy_bins)
        for y_bin in range(config.xy_bins)
    ]
    z_values = [z_counts[index] for index in range(config.z_bins)]
    endpoint_z_values = [endpoint_z_counts[index] for index in range(config.z_bins)]
    spatial_cv = {
        "xy": _coefficient_of_variation(xy_values),
        "z": _coefficient_of_variation(z_values),
        "endpoint_z": _coefficient_of_variation(endpoint_z_values),
    }
    spatial_guard_violation = 0
    if spatial_cv_limits:
        spatial_guard_violation = sum(
            int(spatial_cv[key] > spatial_cv_limits[key] + 1.0e-12)
            for key in spatial_cv_limits
        )
    explicit_bin_violation = 0
    if config.max_xy_per_bin > 0:
        explicit_bin_violation += sum(
            max(0, count - config.max_xy_per_bin) for count in xy_values
        )
    if config.max_z_per_bin > 0:
        explicit_bin_violation += sum(
            max(0, count - config.max_z_per_bin) for count in z_values
        )
    if config.min_z_per_bin > 0:
        explicit_bin_violation += sum(
            max(0, config.min_z_per_bin - count) for count in z_values
        )
    core_violation = (
        duplicate_count
        + minimum_spacing_violation
        + sequence_bin_overflow
        + spatial_guard_violation
        + explicit_bin_violation
    )
    topology_violation = (
        global_branch_violation + per_chain_branch_violation + run_excess
    )
    soft_score = (
        sum(
            (branch_global[branch] - targets["global"][branch]["target"]) ** 2
            for branch in branch_indices
        )
        + sum(
            (
                branch_per_chain[(chain, branch)]
                - targets["per_chain"][chain][branch]["target"]
            )
            ** 2
            for chain in range(chain_count)
            for branch in branch_indices
        )
        + sum(
            row["maximum_unlinked_run"] ** 2
            for row in per_chain_runs.values()
        )
    )
    return {
        "score": [core_violation, topology_violation, soft_score],
        "accepted": core_violation == 0 and topology_violation == 0,
        "duplicate_endpoint_count": duplicate_count,
        "minimum_selected_sequence_spacing": min_spacing,
        "minimum_spacing_violation": minimum_spacing_violation,
        "maximum_unlinked_sequence_run_requested": config.max_unlinked_sequence_run,
        "maximum_unlinked_sequence_run_theoretical_minimum": theoretical_minimum_run,
        "maximum_unlinked_sequence_run_effective": effective_max_run,
        "maximum_unlinked_sequence_run_observed": max(
            row["maximum_unlinked_run"] for row in per_chain_runs.values()
        ),
        "maximum_unlinked_sequence_run_excess": run_excess,
        "per_chain_sequence_runs": {str(k): v for k, v in per_chain_runs.items()},
        "branch_index_counts": {
            str(branch): branch_global[branch] for branch in branch_indices
        },
        "branch_index_global_violation": global_branch_violation,
        "branch_index_counts_per_chain": {
            str(chain): {
                str(branch): branch_per_chain[(chain, branch)]
                for branch in branch_indices
            }
            for chain in range(chain_count)
        },
        "branch_index_per_chain_violation": per_chain_branch_violation,
        "sequence_bin_overflow": sequence_bin_overflow,
        "spatial_cv": spatial_cv,
        "spatial_guard_violation": spatial_guard_violation,
        "xy_bin_counts": {f"{x}:{y}": xy_counts[(x, y)] for x in range(config.xy_bins) for y in range(config.xy_bins)},
        "z_bin_counts": {str(index): z_counts[index] for index in range(config.z_bins)},
        "endpoint_z_bin_counts": {
            str(index): endpoint_z_counts[index] for index in range(config.z_bins)
        },
    }


def _milp_refine_topology_uniformity(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    candidates: list[dict[str, Any]],
    *,
    site_by_key: dict[tuple[str, str], dict[str, Any]],
    targets: dict[str, Any],
    chain_count: int,
    residues_per_chain: int,
    config: V5SelectorConfig,
    geometry_module: Any,
    box_A: list[float],
    z_frame: dict[str, Any],
    preserve_pair_counts: bool,
) -> tuple[
    list[tuple[dict[str, Any], dict[str, Any], float]] | None,
    dict[str, Any],
]:
    """Solve the topology gates globally after endpoint-swap refinement stalls."""

    import numpy as np
    import scipy
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    def edge_key(
        atom_a: dict[str, Any], atom_b: dict[str, Any]
    ) -> tuple[tuple[str, str], tuple[str, str]]:
        return tuple(sorted((_site_key(atom_a), _site_key(atom_b))))  # type: ignore[return-value]

    deduplicated: dict[
        tuple[tuple[str, str], tuple[str, str]], dict[str, Any]
    ] = {}
    for candidate in candidates:
        atom_a, atom_b = candidate["a"], candidate["b"]
        key_a, key_b = _site_key(atom_a), _site_key(atom_b)
        if (
            key_a not in site_by_key
            or key_b not in site_by_key
            or key_a == key_b
            or str(atom_a["chain"]) == str(atom_b["chain"])
        ):
            continue
        key = edge_key(atom_a, atom_b)
        previous = deduplicated.get(key)
        if previous is None or float(candidate["dist"]) < float(previous["dist"]):
            deduplicated[key] = candidate
    edge_rows = [deduplicated[key] for key in sorted(deduplicated)]
    initial_edge_keys = {
        edge_key(atom_a, atom_b) for atom_a, atom_b, _distance in selected
    }
    selected_pair_counts: collections.Counter[tuple[int, int]] = collections.Counter()
    endpoints_per_chain = 2 * config.crosslinks // chain_count
    pair_cap = _pair_cap_for(config, chain_count)
    for atom_a, atom_b, _distance in selected:
        chain_a, chain_b = int(atom_a["chain"]), int(atom_b["chain"])
        selected_pair_counts[tuple(sorted((chain_a, chain_b)))] += 1

    site_keys = sorted(
        site_by_key,
        key=lambda key: (
            int(site_by_key[key]["chain_index"]),
            int(site_by_key[key]["sequence_index"]),
        ),
    )
    site_variable = {
        key: len(edge_rows) + index for index, key in enumerate(site_keys)
    }
    incidence: dict[tuple[str, str], list[int]] = collections.defaultdict(list)
    edges_by_pair: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    for edge_index, candidate in enumerate(edge_rows):
        atom_a, atom_b = candidate["a"], candidate["b"]
        key_a, key_b = _site_key(atom_a), _site_key(atom_b)
        incidence[key_a].append(edge_index)
        incidence[key_b].append(edge_index)
        pair = tuple(sorted((int(atom_a["chain"]), int(atom_b["chain"]))))
        edges_by_pair[pair].append(edge_index)

    pair_keys = sorted(edges_by_pair)
    pair_variable = (
        {
            pair: len(edge_rows) + len(site_keys) + index
            for index, pair in enumerate(pair_keys)
        }
        if not preserve_pair_counts
        else {}
    )
    variable_count = len(edge_rows) + len(site_keys) + len(pair_variable)
    objective = np.zeros(variable_count, dtype=float)
    distance_scale = max(1.0, float(config.max_distance_A))
    for edge_index, candidate in enumerate(edge_rows):
        objective[edge_index] = (
            1.0e-4
            * float(config.distance_weight)
            * float(candidate["dist"])
            / distance_scale
        )
        if edge_key(candidate["a"], candidate["b"]) in initial_edge_keys:
            objective[edge_index] -= 1.0

    matrix_rows: list[int] = []
    matrix_columns: list[int] = []
    matrix_values: list[float] = []
    lower_bounds: list[float] = []
    upper_bounds: list[float] = []

    def add_constraint(
        coefficients: dict[int, float], lower: float, upper: float
    ) -> None:
        row_index = len(lower_bounds)
        for column, value in coefficients.items():
            if value:
                matrix_rows.append(row_index)
                matrix_columns.append(column)
                matrix_values.append(float(value))
        lower_bounds.append(float(lower))
        upper_bounds.append(float(upper))

    # A site variable is one exactly when one selected edge uses that endpoint.
    for key in site_keys:
        coefficients = {site_variable[key]: 1.0}
        for edge_index in incidence.get(key, ()):
            coefficients[edge_index] = -1.0
        add_constraint(coefficients, 0.0, 0.0)

    add_constraint(
        {edge_index: 1.0 for edge_index in range(len(edge_rows))},
        config.crosslinks,
        config.crosslinks,
    )

    sites_by_chain: dict[int, list[tuple[str, str]]] = collections.defaultdict(list)
    sites_by_chain_branch: dict[
        tuple[int, int], list[tuple[str, str]]
    ] = collections.defaultdict(list)
    sites_by_branch: dict[int, list[tuple[str, str]]] = collections.defaultdict(list)
    sites_by_chain_bin: dict[
        tuple[int, int], list[tuple[str, str]]
    ] = collections.defaultdict(list)
    for key in site_keys:
        site = site_by_key[key]
        chain = int(site["chain_index"])
        branch = int(site["cu_index_in_cru"])
        sequence = int(site["sequence_index"])
        sites_by_chain[chain].append(key)
        sites_by_chain_branch[(chain, branch)].append(key)
        sites_by_branch[branch].append(key)
        sites_by_chain_bin[(chain, sequence // config.sequence_bin_size)].append(key)

    for chain in range(chain_count):
        add_constraint(
            {site_variable[key]: 1.0 for key in sites_by_chain[chain]},
            endpoints_per_chain,
            endpoints_per_chain,
        )

    if preserve_pair_counts:
        for pair in pair_keys:
            target = selected_pair_counts[pair]
            add_constraint(
                {edge_index: 1.0 for edge_index in edges_by_pair[pair]},
                target,
                target,
            )
    else:
        diversity = effective_topology_targets(config, chain_count=chain_count)
        for pair in pair_keys:
            active = pair_variable[pair]
            coefficients = {
                edge_index: 1.0 for edge_index in edges_by_pair[pair]
            }
            coefficients[active] = -float(pair_cap)
            add_constraint(coefficients, -math.inf, 0.0)
            coefficients = {
                edge_index: 1.0 for edge_index in edges_by_pair[pair]
            }
            coefficients[active] = -1.0
            add_constraint(coefficients, 0.0, math.inf)
        add_constraint(
            {variable: 1.0 for variable in pair_variable.values()},
            diversity["effective_min_pair_coverage"],
            math.inf,
        )
        for chain in range(chain_count):
            add_constraint(
                {
                    pair_variable[pair]: 1.0
                    for pair in pair_keys
                    if chain in pair
                },
                diversity["effective_min_partner_degree"],
                math.inf,
            )

    for branch, bound in targets["global"].items():
        add_constraint(
            {
                site_variable[key]: 1.0
                for key in sites_by_branch[int(branch)]
            },
            int(bound["lower"]),
            int(bound["upper"]),
        )
    for chain, rows in targets["per_chain"].items():
        for branch, bound in rows.items():
            add_constraint(
                {
                    site_variable[key]: 1.0
                    for key in sites_by_chain_branch[(int(chain), int(branch))]
                },
                int(bound["lower"]),
                int(bound["upper"]),
            )

    if config.max_sequence_per_chain_bin > 0:
        for keys in sites_by_chain_bin.values():
            add_constraint(
                {site_variable[key]: 1.0 for key in keys},
                -math.inf,
                config.max_sequence_per_chain_bin,
            )

    # Endpoint spacing and maximum unlinked runs are linear in site occupancy.
    for chain in range(chain_count):
        ordered = sorted(
            sites_by_chain[chain],
            key=lambda key: int(site_by_key[key]["sequence_index"]),
        )
        for left_index, left in enumerate(ordered):
            left_sequence = int(site_by_key[left]["sequence_index"])
            for right in ordered[left_index + 1 :]:
                separation = int(site_by_key[right]["sequence_index"]) - left_sequence
                if separation >= config.min_sequence_separation:
                    break
                add_constraint(
                    {site_variable[left]: 1.0, site_variable[right]: 1.0},
                    -math.inf,
                    1.0,
                )

        theoretical_minimum_run = math.ceil(
            max(0, residues_per_chain - endpoints_per_chain)
            / max(1, endpoints_per_chain + 1)
        )
        maximum_run = max(config.max_unlinked_sequence_run, theoretical_minimum_run)
        for start in range(0, residues_per_chain - maximum_run):
            stop = start + maximum_run
            keys = [
                key
                for key in ordered
                if start <= int(site_by_key[key]["sequence_index"]) <= stop
            ]
            add_constraint(
                {site_variable[key]: 1.0 for key in keys},
                1.0,
                math.inf,
            )

    constraint_matrix = coo_matrix(
        (matrix_values, (matrix_rows, matrix_columns)),
        shape=(len(lower_bounds), variable_count),
    ).tocsr()
    audit: dict[str, Any] = {
        "method": "scipy_highs_binary_milp",
        "scipy_version": scipy.__version__,
        "preserve_pair_counts": preserve_pair_counts,
        "requested_link_count": config.crosslinks,
        "requested_endpoints_per_chain": endpoints_per_chain,
        "candidate_edge_count": len(edge_rows),
        "site_variable_count": len(site_keys),
        "pair_variable_count": len(pair_variable),
        "constraint_count": len(lower_bounds),
        "matrix_nonzero_count": int(constraint_matrix.nnz),
        "time_limit_s": config.topology_milp_time_limit_s,
        "relative_gap": config.topology_milp_relative_gap,
        "acceptance_policy": "first_returned_feasible_solution_after_hard_gate_validation",
        "initial_selected_edges_present": len(initial_edge_keys & set(deduplicated)),
        "initial_selected_edge_count": len(initial_edge_keys),
    }
    try:
        result = milp(
            objective,
            integrality=np.ones(variable_count, dtype=np.uint8),
            bounds=Bounds(np.zeros(variable_count), np.ones(variable_count)),
            constraints=LinearConstraint(
                constraint_matrix,
                np.asarray(lower_bounds),
                np.asarray(upper_bounds),
            ),
            options={
                "disp": False,
                "presolve": True,
                "time_limit": float(config.topology_milp_time_limit_s),
                "mip_rel_gap": float(config.topology_milp_relative_gap),
            },
        )
    except Exception as exc:
        audit.update({"accepted": False, "exception": repr(exc)})
        return None, audit

    audit.update(
        {
            "solver_success": bool(result.success),
            "solver_status": int(result.status),
            "solver_message": str(result.message),
            "objective": float(result.fun) if result.fun is not None else None,
            "mip_gap": (
                float(result.mip_gap)
                if getattr(result, "mip_gap", None) is not None
                else None
            ),
        }
    )
    if result.x is None:
        audit["accepted"] = False
        return None, audit
    chosen_indices = [
        index for index, value in enumerate(result.x[: len(edge_rows)]) if value > 0.5
    ]
    refined = [
        (
            edge_rows[index]["a"],
            edge_rows[index]["b"],
            float(edge_rows[index]["dist"]),
        )
        for index in chosen_indices
    ]
    metrics = _selection_uniformity_metrics(
        refined,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        config=config,
        geometry_module=geometry_module,
        box_A=box_A,
        z_frame=z_frame,
    )
    refined_pair_counts: collections.Counter[tuple[int, int]] = collections.Counter(
        tuple(sorted((int(atom_a["chain"]), int(atom_b["chain"]))))
        for atom_a, atom_b, _distance in refined
    )
    partner_sets = {chain: set() for chain in range(chain_count)}
    refined_chain_counts: collections.Counter[int] = collections.Counter()
    for (chain_a, chain_b), count in refined_pair_counts.items():
        partner_sets[chain_a].add(chain_b)
        partner_sets[chain_b].add(chain_a)
        refined_chain_counts[chain_a] += count
        refined_chain_counts[chain_b] += count
    diversity = effective_topology_targets(config, chain_count=chain_count)
    verification_failures: list[str] = []
    if len(refined) != config.crosslinks:
        verification_failures.append("crosslink_count")
    if any(
        refined_chain_counts[chain] != endpoints_per_chain for chain in range(chain_count)
    ):
        verification_failures.append("per_chain_endpoint_count")
    if not metrics["accepted"]:
        verification_failures.append("uniformity_metrics")
    if preserve_pair_counts and refined_pair_counts != selected_pair_counts:
        verification_failures.append("pair_counts_not_preserved")
    if any(count > pair_cap for count in refined_pair_counts.values()):
        verification_failures.append("pair_count_max")
    if len(refined_pair_counts) < diversity["effective_min_pair_coverage"]:
        verification_failures.append("pair_coverage")
    if min(map(len, partner_sets.values()), default=0) < diversity[
        "effective_min_partner_degree"
    ]:
        verification_failures.append("partner_degree")
    audit.update(
        {
            "accepted": not verification_failures,
            "selected_edge_count": len(refined),
            "retained_initial_edge_count": sum(
                edge_key(atom_a, atom_b) in initial_edge_keys
                for atom_a, atom_b, _distance in refined
            ),
            "pair_coverage": len(refined_pair_counts),
            "minimum_partner_degree": min(
                map(len, partner_sets.values()), default=0
            ),
            "verification_failures": verification_failures,
            "final_metrics": metrics,
        }
    )
    return (refined if audit["accepted"] else None), audit


def _milp_topology_only_decomposed(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    candidates: list[dict[str, Any]],
    *,
    site_by_key: dict[tuple[str, str], dict[str, Any]],
    targets: dict[str, Any],
    chain_count: int,
    residues_per_chain: int,
    config: V5SelectorConfig,
    geometry_module: Any,
    box_A: list[float],
    z_frame: dict[str, Any],
) -> tuple[
    list[tuple[dict[str, Any], dict[str, Any], float]] | None,
    dict[str, Any],
]:
    """Solve topology-only selection without a 648k-edge monolithic MILP.

    This decomposition is exact only when every endpoint on one chain can be
    paired with every endpoint on every other chain. The final solution still
    passes the same unified hard-gate validator as the windowed selector.
    """

    import itertools

    import numpy as np
    import scipy
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    pair_cap = _pair_cap_for(config, chain_count)

    audit: dict[str, Any] = {
        "method": "topology_only_decomposed_endpoint_and_pair_milp",
        "scipy_version": scipy.__version__,
        "accepted": False,
        "candidate_edge_count": len(candidates),
        "distance_policy": config.distance_policy,
    }
    if config.distance_policy != "topology_only_experimental":
        audit["blocker"] = "distance_policy_not_topology_only"
        return None, audit

    site_keys_by_chain: dict[int, list[tuple[str, str]]] = {
        chain: [] for chain in range(chain_count)
    }
    for key, site in site_by_key.items():
        site_keys_by_chain[int(site["chain_index"])].append(key)
    for keys in site_keys_by_chain.values():
        keys.sort(
            key=lambda key: (
                int(site_by_key[key]["sequence_index"]),
                key,
            )
        )

    candidate_pair_counts: collections.Counter[tuple[int, int]] = (
        collections.Counter()
    )
    for candidate in candidates:
        chain_a = int(candidate["a"]["chain"])
        chain_b = int(candidate["b"]["chain"])
        candidate_pair_counts[tuple(sorted((chain_a, chain_b)))] += 1
    pair_keys = list(itertools.combinations(range(chain_count), 2))
    incomplete_pairs = []
    for pair in pair_keys:
        expected = len(site_keys_by_chain[pair[0]]) * len(
            site_keys_by_chain[pair[1]]
        )
        observed = candidate_pair_counts[pair]
        if observed != expected:
            incomplete_pairs.append(
                {"pair": list(pair), "expected": expected, "observed": observed}
            )
    audit["complete_crosschain_candidate_graph"] = not incomplete_pairs
    audit["incomplete_chain_pairs"] = incomplete_pairs
    if incomplete_pairs:
        audit["blocker"] = "candidate_graph_not_complete"
        return None, audit

    site_keys = [
        key for chain in range(chain_count) for key in site_keys_by_chain[chain]
    ]
    site_variable = {key: index for index, key in enumerate(site_keys)}
    matrix_rows: list[int] = []
    matrix_columns: list[int] = []
    matrix_values: list[float] = []
    lower_bounds: list[float] = []
    upper_bounds: list[float] = []

    def add_site_constraint(
        keys: list[tuple[str, str]], lower: float, upper: float
    ) -> None:
        row = len(lower_bounds)
        for key in keys:
            matrix_rows.append(row)
            matrix_columns.append(site_variable[key])
            matrix_values.append(1.0)
        lower_bounds.append(float(lower))
        upper_bounds.append(float(upper))

    endpoints_per_chain = 2 * config.crosslinks // chain_count
    if endpoints_per_chain * chain_count != 2 * config.crosslinks:
        audit["blocker"] = "crosslink_endpoints_not_divisible_by_chain_count"
        return None, audit
    for chain in range(chain_count):
        add_site_constraint(
            site_keys_by_chain[chain], endpoints_per_chain, endpoints_per_chain
        )
    for branch, bound in targets["global"].items():
        add_site_constraint(
            [
                key
                for key in site_keys
                if int(site_by_key[key]["cu_index_in_cru"]) == int(branch)
            ],
            int(bound["lower"]),
            int(bound["upper"]),
        )
    for chain, rows in targets["per_chain"].items():
        for branch, bound in rows.items():
            add_site_constraint(
                [
                    key
                    for key in site_keys_by_chain[int(chain)]
                    if int(site_by_key[key]["cu_index_in_cru"]) == int(branch)
                ],
                int(bound["lower"]),
                int(bound["upper"]),
            )
    if config.max_sequence_per_chain_bin > 0:
        for chain in range(chain_count):
            bins: dict[int, list[tuple[str, str]]] = collections.defaultdict(list)
            for key in site_keys_by_chain[chain]:
                bins[
                    int(site_by_key[key]["sequence_index"])
                    // config.sequence_bin_size
                ].append(key)
            for keys in bins.values():
                add_site_constraint(
                    keys, -math.inf, config.max_sequence_per_chain_bin
                )
    for chain in range(chain_count):
        ordered = site_keys_by_chain[chain]
        for left_index, left in enumerate(ordered):
            left_sequence = int(site_by_key[left]["sequence_index"])
            for right in ordered[left_index + 1 :]:
                separation = (
                    int(site_by_key[right]["sequence_index"]) - left_sequence
                )
                if separation >= config.min_sequence_separation:
                    break
                add_site_constraint([left, right], -math.inf, 1.0)
        theoretical_minimum_run = math.ceil(
            max(0, residues_per_chain - endpoints_per_chain)
            / max(1, endpoints_per_chain + 1)
        )
        maximum_run = max(
            config.max_unlinked_sequence_run, theoretical_minimum_run
        )
        for start in range(0, residues_per_chain - maximum_run):
            stop = start + maximum_run
            add_site_constraint(
                [
                    key
                    for key in ordered
                    if start
                    <= int(site_by_key[key]["sequence_index"])
                    <= stop
                ],
                1.0,
                math.inf,
            )

    site_matrix = coo_matrix(
        (matrix_values, (matrix_rows, matrix_columns)),
        shape=(len(lower_bounds), len(site_keys)),
    ).tocsr()
    initial_site_keys = {
        _site_key(atom)
        for atom_a, atom_b, _distance in selected
        for atom in (atom_a, atom_b)
    }
    site_objective = np.asarray(
        [
            (-1.0 if key in initial_site_keys else 0.0) + index * 1.0e-9
            for index, key in enumerate(site_keys)
        ]
    )
    site_result = milp(
        site_objective,
        integrality=np.ones(len(site_keys), dtype=np.uint8),
        bounds=Bounds(np.zeros(len(site_keys)), np.ones(len(site_keys))),
        constraints=LinearConstraint(
            site_matrix,
            np.asarray(lower_bounds),
            np.asarray(upper_bounds),
        ),
        options={
            "disp": False,
            "presolve": True,
            "time_limit": float(config.topology_milp_time_limit_s),
            "mip_rel_gap": float(config.topology_milp_relative_gap),
        },
    )
    audit["endpoint_milp"] = {
        "success": bool(site_result.success),
        "status": int(site_result.status),
        "message": str(site_result.message),
        "variable_count": len(site_keys),
        "constraint_count": len(lower_bounds),
        "matrix_nonzero_count": int(site_matrix.nnz),
    }
    if site_result.x is None:
        audit["failure_stage"] = "endpoint_milp"
        audit["blocker"] = milp_failure_reason(site_result.status, str(site_result.message))
        return None, audit
    selected_keys_by_chain = {
        chain: [
            key
            for key in site_keys_by_chain[chain]
            if site_result.x[site_variable[key]] > 0.5
        ]
        for chain in range(chain_count)
    }

    pair_count_variable = {pair: index for index, pair in enumerate(pair_keys)}
    pair_active_variable = {
        pair: len(pair_keys) + index for index, pair in enumerate(pair_keys)
    }
    pair_variable_count = 2 * len(pair_keys)
    pair_rows: list[int] = []
    pair_columns: list[int] = []
    pair_values: list[float] = []
    pair_lower: list[float] = []
    pair_upper: list[float] = []

    def add_pair_constraint(
        coefficients: dict[int, float], lower: float, upper: float
    ) -> None:
        row = len(pair_lower)
        for column, value in coefficients.items():
            if value:
                pair_rows.append(row)
                pair_columns.append(column)
                pair_values.append(float(value))
        pair_lower.append(float(lower))
        pair_upper.append(float(upper))

    for chain in range(chain_count):
        add_pair_constraint(
            {
                pair_count_variable[pair]: 1.0
                for pair in pair_keys
                if chain in pair
            },
            endpoints_per_chain,
            endpoints_per_chain,
        )
    for pair in pair_keys:
        count_variable = pair_count_variable[pair]
        active_variable = pair_active_variable[pair]
        add_pair_constraint(
            {
                count_variable: 1.0,
                active_variable: -float(pair_cap),
            },
            -math.inf,
            0.0,
        )
        add_pair_constraint(
            {count_variable: 1.0, active_variable: -1.0}, 0.0, math.inf
        )
    diversity = effective_topology_targets(config, chain_count=chain_count)
    add_pair_constraint(
        {variable: 1.0 for variable in pair_active_variable.values()},
        diversity["effective_min_pair_coverage"],
        math.inf,
    )
    for chain in range(chain_count):
        add_pair_constraint(
            {
                pair_active_variable[pair]: 1.0
                for pair in pair_keys
                if chain in pair
            },
            diversity["effective_min_partner_degree"],
            math.inf,
        )
    pair_matrix = coo_matrix(
        (pair_values, (pair_rows, pair_columns)),
        shape=(len(pair_lower), pair_variable_count),
    ).tocsr()
    pair_bounds_lower = np.zeros(pair_variable_count)
    pair_bounds_upper = np.asarray(
        [float(pair_cap)] * len(pair_keys)
        + [1.0] * len(pair_keys)
    )
    initial_pair_counts: collections.Counter[tuple[int, int]] = (
        collections.Counter(
            tuple(sorted((int(atom_a["chain"]), int(atom_b["chain"]))))
            for atom_a, atom_b, _distance in selected
        )
    )
    pair_objective = np.zeros(pair_variable_count)
    for index, pair in enumerate(pair_keys):
        pair_objective[pair_count_variable[pair]] = (
            -1.0e-3 * min(initial_pair_counts[pair], pair_cap)
            + index * 1.0e-9
        )
        if initial_pair_counts[pair] > 0:
            pair_objective[pair_active_variable[pair]] = -1.0e-4
    pair_result = milp(
        pair_objective,
        integrality=np.ones(pair_variable_count, dtype=np.uint8),
        bounds=Bounds(pair_bounds_lower, pair_bounds_upper),
        constraints=LinearConstraint(
            pair_matrix, np.asarray(pair_lower), np.asarray(pair_upper)
        ),
        options={
            "disp": False,
            "presolve": True,
            "time_limit": float(config.topology_milp_time_limit_s),
            "mip_rel_gap": float(config.topology_milp_relative_gap),
        },
    )
    audit["chain_pair_milp"] = {
        "success": bool(pair_result.success),
        "status": int(pair_result.status),
        "message": str(pair_result.message),
        "variable_count": pair_variable_count,
        "constraint_count": len(pair_lower),
        "matrix_nonzero_count": int(pair_matrix.nnz),
    }
    if pair_result.x is None:
        audit["failure_stage"] = "chain_pair_milp"
        audit["blocker"] = milp_failure_reason(pair_result.status, str(pair_result.message))
        return None, audit
    selected_pair_counts = {
        pair: int(round(pair_result.x[pair_count_variable[pair]]))
        for pair in pair_keys
    }

    chain_offsets = {chain: 0 for chain in range(chain_count)}
    requested_edges: list[
        tuple[tuple[str, str], tuple[str, str]]
    ] = []
    for chain_a, chain_b in pair_keys:
        count = selected_pair_counts[(chain_a, chain_b)]
        for _ in range(count):
            key_a = selected_keys_by_chain[chain_a][chain_offsets[chain_a]]
            key_b = selected_keys_by_chain[chain_b][chain_offsets[chain_b]]
            chain_offsets[chain_a] += 1
            chain_offsets[chain_b] += 1
            requested_edges.append((key_a, key_b))
    if any(offset != endpoints_per_chain for offset in chain_offsets.values()):
        audit["blocker"] = "chain_pair_assignment_did_not_consume_all_endpoints"
        audit["chain_offsets"] = chain_offsets
        return None, audit

    requested_by_canonical = {
        tuple(sorted(edge)): edge for edge in requested_edges
    }
    selected_candidates: dict[
        tuple[tuple[str, str], tuple[str, str]], dict[str, Any]
    ] = {}
    for candidate in candidates:
        canonical = tuple(
            sorted((_site_key(candidate["a"]), _site_key(candidate["b"])))
        )
        if canonical in requested_by_canonical:
            selected_candidates[canonical] = candidate
    missing_edges = sorted(set(requested_by_canonical) - set(selected_candidates))
    if missing_edges:
        audit["blocker"] = "decomposed_assignment_edge_missing_from_candidates"
        audit["missing_edges"] = [list(map(list, edge)) for edge in missing_edges]
        return None, audit
    refined = [
        (
            selected_candidates[tuple(sorted(edge))]["a"],
            selected_candidates[tuple(sorted(edge))]["b"],
            float(selected_candidates[tuple(sorted(edge))]["dist"]),
        )
        for edge in requested_edges
    ]
    metrics = _selection_uniformity_metrics(
        refined,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        config=config,
        geometry_module=geometry_module,
        box_A=box_A,
        z_frame=z_frame,
    )
    refined_pair_counts: collections.Counter[tuple[int, int]] = collections.Counter(
        tuple(sorted((int(atom_a["chain"]), int(atom_b["chain"]))))
        for atom_a, atom_b, _distance in refined
    )
    partner_sets = {chain: set() for chain in range(chain_count)}
    for chain_a, chain_b in refined_pair_counts:
        partner_sets[chain_a].add(chain_b)
        partner_sets[chain_b].add(chain_a)
    verification_failures: list[str] = []
    if len(refined) != config.crosslinks:
        verification_failures.append("crosslink_count")
    if not metrics["accepted"]:
        verification_failures.append("uniformity_metrics")
    if any(count > pair_cap for count in refined_pair_counts.values()):
        verification_failures.append("pair_count_max")
    if len(refined_pair_counts) < diversity["effective_min_pair_coverage"]:
        verification_failures.append("pair_coverage")
    if min(map(len, partner_sets.values()), default=0) < diversity[
        "effective_min_partner_degree"
    ]:
        verification_failures.append("partner_degree")
    audit.update(
        {
            "accepted": not verification_failures,
            "selected_edge_count": len(refined),
            "pair_coverage": len(refined_pair_counts),
            "minimum_partner_degree": min(
                map(len, partner_sets.values()), default=0
            ),
            "pair_counts": {
                f"{pair[0]}-{pair[1]}": count
                for pair, count in sorted(refined_pair_counts.items())
            },
            "verification_failures": verification_failures,
            "final_metrics": metrics,
        }
    )
    return (refined if audit["accepted"] else None), audit


def _refine_topology_uniformity(
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    candidates: list[dict[str, Any]],
    *,
    sites: list[dict[str, Any]],
    site_by_key: dict[tuple[str, str], dict[str, Any]],
    targets: dict[str, Any],
    chain_count: int,
    residues_per_chain: int,
    config: V5SelectorConfig,
    geometry_module: Any,
    box_A: list[float],
    z_frame: dict[str, Any],
) -> tuple[list[tuple[dict[str, Any], dict[str, Any], float]], dict[str, Any]]:
    endpoints_per_chain, remainder = divmod(2 * config.crosslinks, chain_count)
    if remainder:
        raise SelectorFailure(
            "invalid_input", "requested crosslinks cannot be split into equal chain endpoint quotas"
        )
    initial_chain_counts = collections.Counter(
        int(atom["chain"]) for atom_a, atom_b, _ in selected for atom in (atom_a, atom_b)
    )
    initial_quota_met = len(selected) == config.crosslinks and all(
        initial_chain_counts[chain] == endpoints_per_chain for chain in range(chain_count)
    )
    initial = _selection_uniformity_metrics(
        selected,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=chain_count,
        residues_per_chain=residues_per_chain,
        config=config,
        geometry_module=geometry_module,
        box_A=box_A,
        z_frame=z_frame,
    )
    if initial_quota_met and initial["accepted"]:
        return list(selected), {
            "accepted": True,
            "method": "initial_selection_satisfied_topology_gates",
            "preserved_invariants": [
                "crosslink count",
                "per-chain endpoint count",
                "chain-pair counts",
                "partner degree",
                "interchain-only links",
                (
                    "candidate distance window"
                    if config.distance_policy == "window"
                    else "all interchain pairs eligible independent of distance"
                ),
            ],
            "iterations_requested_per_restart": config.topology_refinement_iterations,
            "restarts_requested": config.topology_refinement_restarts,
            "iterations_run": 0,
            "accepted_moves": 0,
            "local_search_stalled": False,
            "direct_milp": False,
            "switch_to_milp_reason": None,
            "topology_refinement_stall_iterations": (
                config.topology_refinement_stall_iterations
            ),
            "progress": [],
            "elapsed_time_s": 0.0,
            "milp_fallback_enabled": config.topology_milp_fallback,
            "milp_attempts": [],
            "spatial_metrics_policy": "audit_only",
            "spatial_cv_limits": None,
            "branch_global_quota_tolerance": 0,
            "branch_per_chain_quota_tolerance": config.branch_quota_tolerance,
            "targets": {
                "global": {str(k): v for k, v in targets["global"].items()},
                "per_chain": {
                    str(chain): {str(k): v for k, v in rows.items()}
                    for chain, rows in targets["per_chain"].items()
                },
            },
            "initial": initial,
            "final": initial,
        }
    candidates_by_pair: dict[tuple[str, str], list[dict[str, Any]]] = collections.defaultdict(list)
    for candidate in candidates:
        pair = tuple(sorted((str(candidate["a"]["chain"]), str(candidate["b"]["chain"]))))
        candidates_by_pair[pair].append(candidate)

    best_selected = list(selected)
    best_metrics = initial
    accepted_moves = 0
    iterations_run = 0
    progress: list[dict[str, Any]] = []
    started_at = time.monotonic()
    topology_only_complete_graph = bool(
        config.distance_policy == "topology_only_experimental"
        and config.candidate_pool == 0
    )
    direct_milp = bool(
        not initial_quota_met
        or topology_only_complete_graph
        or (
            config.pbc_dimensions == "xy"
            and len(candidates) >= config.topology_direct_milp_candidate_threshold
            and int(initial["branch_index_global_violation"])
            >= config.topology_direct_milp_global_violation_threshold
        )
    )
    switch_to_milp_reason = (
        "complete_topology_only_candidate_graph"
        if topology_only_complete_graph
        else "large_exact_quota_problem"
        if direct_milp
        else "local_search_not_accepted"
    )
    local_search_stalled = False
    for restart in range(0 if direct_milp else max(1, config.topology_refinement_restarts)):
        current = list(selected)
        current_metrics = initial
        used = {_site_key(atom) for pair in current for atom in pair[:2]}
        rng = random.Random(config.seed + 32452843 * (restart + 1))
        iterations_since_improvement = 0
        restart_accepted_moves = 0
        restart_stop_reason = "iteration_budget_exhausted"
        restart_iterations_run = 0
        for iteration in range(config.topology_refinement_iterations):
            if (
                config.topology_refinement_stall_iterations > 0
                and iterations_since_improvement
                >= config.topology_refinement_stall_iterations
            ):
                restart_stop_reason = "consecutive_iterations_without_improvement"
                local_search_stalled = True
                break
            iterations_run += 1
            restart_iterations_run += 1
            iterations_since_improvement += 1
            if (
                config.topology_refinement_progress_interval > 0
                and iteration % config.topology_refinement_progress_interval == 0
            ):
                progress.append(
                    {
                        "event": "local_search_progress",
                        "restart": restart + 1,
                        "iteration": iteration,
                        "current_score": current_metrics["score"],
                        "best_score": best_metrics["score"],
                        "accepted_moves": accepted_moves,
                        "iterations_since_improvement": iterations_since_improvement,
                        "elapsed_time_s": round(time.monotonic() - started_at, 6),
                    }
                )
            global_counts = {
                int(branch): int(count)
                for branch, count in current_metrics["branch_index_counts"].items()
            }
            per_chain_counts = {
                int(chain): {
                    int(branch): int(count)
                    for branch, count in rows.items()
                }
                for chain, rows in current_metrics[
                    "branch_index_counts_per_chain"
                ].items()
            }

            # Prefer removing endpoints from overrepresented branch classes.
            # The small randomized shortlist prevents deterministic local cycles.
            removal_priority: list[tuple[int, float, int]] = []
            for index, (atom_a, atom_b, _distance) in enumerate(current):
                priority = 0
                for atom in (atom_a, atom_b):
                    site = site_by_key[_site_key(atom)]
                    chain = int(site["chain_index"])
                    branch = int(site["cu_index_in_cru"])
                    priority += max(
                        0,
                        global_counts[branch]
                        - int(targets["global"][branch]["upper"]),
                    )
                    priority += max(
                        0,
                        per_chain_counts[chain][branch]
                        - int(targets["per_chain"][chain][branch]["upper"]),
                    )
                removal_priority.append((priority, rng.random(), index))
            removal_priority.sort(reverse=True)
            shortlist = removal_priority[: min(12, len(removal_priority))]
            selected_index = rng.choice(shortlist)[2]
            old_a, old_b, _old_distance = current[selected_index]
            pair_key = tuple(sorted((str(old_a["chain"]), str(old_b["chain"]))))
            old_keys = {_site_key(old_a), _site_key(old_b)}

            branch_target_penalty = sum(
                (
                    global_counts[branch]
                    - int(targets["global"][branch]["target"])
                )
                ** 2
                for branch in global_counts
            ) + sum(
                (
                    per_chain_counts[chain][branch]
                    - int(targets["per_chain"][chain][branch]["target"])
                )
                ** 2
                for chain in per_chain_counts
                for branch in per_chain_counts[chain]
            )

            old_sites = [site_by_key[_site_key(atom)] for atom in (old_a, old_b)]
            ranked_replacements: list[tuple[int, float, dict[str, Any]]] = []
            for replacement in candidates_by_pair[pair_key]:
                new_a, new_b = replacement["a"], replacement["b"]
                new_keys = {_site_key(new_a), _site_key(new_b)}
                if len(new_keys) != 2 or any(
                    key in used - old_keys for key in new_keys
                ):
                    continue
                deltas_global: collections.Counter[int] = collections.Counter()
                deltas_chain: collections.Counter[tuple[int, int]] = (
                    collections.Counter()
                )
                for sign, atoms in ((-1, old_sites), (1, [
                    site_by_key[_site_key(new_a)],
                    site_by_key[_site_key(new_b)],
                ])):
                    for site in atoms:
                        chain = int(site["chain_index"])
                        branch = int(site["cu_index_in_cru"])
                        deltas_global[branch] += sign
                        deltas_chain[(chain, branch)] += sign
                penalty = branch_target_penalty
                for branch, delta in deltas_global.items():
                    before = global_counts[branch] - int(
                        targets["global"][branch]["target"]
                    )
                    penalty += (before + delta) ** 2 - before**2
                for (chain, branch), delta in deltas_chain.items():
                    before = per_chain_counts[chain][branch] - int(
                        targets["per_chain"][chain][branch]["target"]
                    )
                    penalty += (before + delta) ** 2 - before**2
                ranked_replacements.append((penalty, rng.random(), replacement))

            if not ranked_replacements:
                continue
            ranked_replacements.sort(key=lambda row: (row[0], row[1]))
            best_trial = None
            best_trial_metrics = None
            for _penalty, _tie, replacement in ranked_replacements[:24]:
                new_a, new_b = replacement["a"], replacement["b"]
                trial = list(current)
                trial[selected_index] = (
                    new_a,
                    new_b,
                    float(replacement["dist"]),
                )
                trial_metrics = _selection_uniformity_metrics(
                    trial,
                    site_by_key=site_by_key,
                    targets=targets,
                    chain_count=chain_count,
                    residues_per_chain=residues_per_chain,
                    config=config,
                    geometry_module=geometry_module,
                    box_A=box_A,
                    z_frame=z_frame,
                )
                if tuple(trial_metrics["score"]) >= tuple(
                    current_metrics["score"]
                ):
                    continue
                if best_trial_metrics is None or tuple(
                    trial_metrics["score"]
                ) < tuple(best_trial_metrics["score"]):
                    best_trial = trial
                    best_trial_metrics = trial_metrics
            if best_trial is None or best_trial_metrics is None:
                continue
            new_a, new_b, _new_distance = best_trial[selected_index]
            new_keys = {_site_key(new_a), _site_key(new_b)}
            current = best_trial
            current_metrics = best_trial_metrics
            used.difference_update(old_keys)
            used.update(new_keys)
            accepted_moves += 1
            restart_accepted_moves += 1
            iterations_since_improvement = 0
            if tuple(current_metrics["score"]) < tuple(best_metrics["score"]):
                best_selected = list(current)
                best_metrics = current_metrics
            if current_metrics["accepted"]:
                restart_stop_reason = "hard_constraints_satisfied"
                break
        progress.append(
            {
                "event": "local_search_restart_complete",
                "restart": restart + 1,
                "iteration": restart_iterations_run,
                "current_score": current_metrics["score"],
                "best_score": best_metrics["score"],
                "accepted_moves": accepted_moves,
                "restart_accepted_moves": restart_accepted_moves,
                "iterations_since_improvement": iterations_since_improvement,
                "elapsed_time_s": round(time.monotonic() - started_at, 6),
                "stop_reason": restart_stop_reason,
            }
        )
        if best_metrics["accepted"] or local_search_stalled:
            break

    if not initial_quota_met:
        switch_to_milp_reason = "initial_selection_did_not_meet_endpoint_quotas"
    elif topology_only_complete_graph:
        switch_to_milp_reason = "complete_topology_only_candidate_graph"
    elif direct_milp:
        switch_to_milp_reason = "large_exact_quota_problem"
    elif local_search_stalled:
        switch_to_milp_reason = "consecutive_iterations_without_improvement"
    elif config.topology_refinement_iterations == 0:
        switch_to_milp_reason = "local_search_disabled"
    elif not best_metrics["accepted"]:
        switch_to_milp_reason = "local_iteration_or_restart_budget_exhausted"

    milp_attempts: list[dict[str, Any]] = []
    topology_only_decomposed_fallback: dict[str, Any] | None = None
    pair_counts_preserved = initial_quota_met
    accepted = initial_quota_met and best_metrics["accepted"]
    if (
        not accepted
        and config.topology_milp_fallback
        and config.distance_policy == "topology_only_experimental"
    ):
        decomposed_selected, topology_only_decomposed_fallback = (
            _milp_topology_only_decomposed(
                best_selected,
                candidates,
                site_by_key=site_by_key,
                targets=targets,
                chain_count=chain_count,
                residues_per_chain=residues_per_chain,
                config=config,
                geometry_module=geometry_module,
                box_A=box_A,
                z_frame=z_frame,
            )
        )
        if decomposed_selected is not None:
            best_selected = decomposed_selected
            best_metrics = topology_only_decomposed_fallback["final_metrics"]
            pair_counts_preserved = False
            accepted = True
            progress.append(
                {
                    "event": "topology_only_decomposed_milp_accepted",
                    "restart": None,
                    "iteration": iterations_run,
                    "current_score": best_metrics["score"],
                    "best_score": best_metrics["score"],
                    "accepted_moves": accepted_moves,
                    "iterations_since_improvement": 0,
                    "elapsed_time_s": round(time.monotonic() - started_at, 6),
                    "reason": "complete_candidate_graph_exactly_decomposes",
                }
            )
    if not accepted and config.topology_milp_fallback:
        progress.append(
            {
                "event": "switch_to_milp",
                "restart": None,
                "iteration": iterations_run,
                "current_score": best_metrics["score"],
                "best_score": best_metrics["score"],
                "accepted_moves": accepted_moves,
                "iterations_since_improvement": (
                    progress[-1].get("iterations_since_improvement", 0)
                    if progress
                    else 0
                ),
                "elapsed_time_s": round(time.monotonic() - started_at, 6),
                "reason": switch_to_milp_reason,
            }
        )
        # A partial seed can guide the objective, but cannot fix pair counts.
        pair_count_modes = (True, False) if initial_quota_met else (False,)
        for preserve_pair_counts in pair_count_modes:
            milp_selected, milp_audit = _milp_refine_topology_uniformity(
                best_selected,
                candidates,
                site_by_key=site_by_key,
                targets=targets,
                chain_count=chain_count,
                residues_per_chain=residues_per_chain,
                config=config,
                geometry_module=geometry_module,
                box_A=box_A,
                z_frame=z_frame,
                preserve_pair_counts=preserve_pair_counts,
            )
            milp_attempts.append(milp_audit)
            if milp_selected is not None:
                best_selected = milp_selected
                best_metrics = milp_audit["final_metrics"]
                pair_counts_preserved = preserve_pair_counts
                accepted = True
                break

    preserved_invariants = [
        "crosslink count",
        "per-chain endpoint count",
        "partner degree",
        "interchain-only links",
        (
            "candidate distance window"
            if config.distance_policy == "window"
            else "all interchain pairs eligible independent of distance"
        ),
    ]
    if pair_counts_preserved:
        preserved_invariants.insert(2, "chain-pair counts")
    else:
        preserved_invariants.insert(2, "chain-pair count maximum")
        preserved_invariants.insert(3, "chain-pair coverage")

    audit = {
        "accepted": bool(accepted),
        "initial_link_count": len(selected),
        "requested_link_count": config.crosslinks,
        "initial_endpoint_quotas_met": initial_quota_met,
        "method": "endpoint_swap_then_binary_milp_refinement",
        "preserved_invariants": preserved_invariants,
        "iterations_requested_per_restart": config.topology_refinement_iterations,
        "restarts_requested": config.topology_refinement_restarts,
        "iterations_run": iterations_run,
        "accepted_moves": accepted_moves,
        "local_search_stalled": local_search_stalled,
        "direct_milp": direct_milp,
        "switch_to_milp_reason": switch_to_milp_reason,
        "topology_refinement_stall_iterations": (
            config.topology_refinement_stall_iterations
        ),
        "progress": progress,
        "elapsed_time_s": round(time.monotonic() - started_at, 6),
        "milp_fallback_enabled": config.topology_milp_fallback,
        "milp_attempts": milp_attempts,
        "topology_only_decomposed_fallback": topology_only_decomposed_fallback,
        "spatial_metrics_policy": "audit_only",
        "spatial_cv_limits": None,
        "branch_global_quota_tolerance": 0,
        "branch_per_chain_quota_tolerance": config.branch_quota_tolerance,
        "targets": {
            "global": {str(k): v for k, v in targets["global"].items()},
            "per_chain": {
                str(chain): {str(k): v for k, v in rows.items()}
                for chain, rows in targets["per_chain"].items()
            },
        },
        "initial": initial,
        "final": best_metrics,
    }
    if not audit["accepted"]:
        last_attempt = milp_attempts[-1] if milp_attempts else {}
        status = last_attempt.get("solver_status")
        if last_attempt.get("verification_failures"):
            reason = "hard_gate_rejected"
        elif "exception" in last_attempt:
            reason = "solver_error"
        else:
            reason = milp_failure_reason(status, last_attempt.get("solver_message", ""))
        raise SelectorFailure(
            reason, "topology refinement did not find a solution meeting crosslink quotas and gates", audit
        )
    return best_selected, audit


def _write_refined_v5_reports(
    output_dir: Path,
    selected: list[tuple[dict[str, Any], dict[str, Any], float]],
    *,
    site_by_key: dict[tuple[str, str], dict[str, Any]],
    targets: dict[str, Any],
    config: V5SelectorConfig,
    geometry_module: Any,
    box_A: list[float],
    z_frame: dict[str, Any],
) -> None:
    selection_rows: list[dict[str, Any]] = []
    chain_counts: collections.Counter[str] = collections.Counter()
    sequence_counts: collections.Counter[tuple[str, int]] = collections.Counter()
    xy_counts: collections.Counter[tuple[int, int]] = collections.Counter()
    z_counts: collections.Counter[int] = collections.Counter()
    endpoint_z_counts: collections.Counter[int] = collections.Counter()
    pair_counts: collections.Counter[tuple[str, str]] = collections.Counter()
    branch_counts: collections.Counter[int] = collections.Counter()
    for rank, (atom_a, atom_b, distance) in enumerate(selected, start=1):
        candidate = {"a": atom_a, "b": atom_b, "dist": distance}
        site_a = site_by_key[_site_key(atom_a)]
        site_b = site_by_key[_site_key(atom_b)]
        seq_bin_a = int(site_a["sequence_index"]) // config.sequence_bin_size
        seq_bin_b = int(site_b["sequence_index"]) // config.sequence_bin_size
        xy_bin = geometry_module.xy_bin_for_pair(candidate, box_A, config.xy_bins)
        z_bin = geometry_module.z_bin_for_pair(
            candidate, box_A, config.z_bins, z_frame
        )
        endpoint_a, endpoint_b = geometry_module.endpoint_z_bins_for_pair(
            candidate, box_A, config.z_bins, z_frame
        )
        center = geometry_module.midpoint_A_for_pair(candidate, box_A)
        selection_rows.append(
            {
                "rank": rank,
                "chain_a": atom_a["chain"],
                "resseq_a": atom_a["resseq"],
                "chain_b": atom_b["chain"],
                "resseq_b": atom_b["resseq"],
                "dist_A": distance,
                "seq_bin_a": seq_bin_a,
                "seq_bin_b": seq_bin_b,
                "xy_bin_x": xy_bin[0],
                "xy_bin_y": xy_bin[1],
                "z_bin": z_bin,
                "endpoint_z_bin_a": endpoint_a,
                "endpoint_z_bin_b": endpoint_b,
                "center_x_A": center[0],
                "center_y_A": center[1],
                "center_z_A": center[2],
                "score": 0.0,
            }
        )
        chain_counts.update((str(atom_a["chain"]), str(atom_b["chain"])))
        sequence_counts[(str(atom_a["chain"]), seq_bin_a)] += 1
        sequence_counts[(str(atom_b["chain"]), seq_bin_b)] += 1
        xy_counts[xy_bin] += 1
        z_counts[z_bin] += 1
        endpoint_z_counts[endpoint_a] += 1
        endpoint_z_counts[endpoint_b] += 1
        pair_counts[tuple(sorted((str(atom_a["chain"]), str(atom_b["chain"]))))] += 1
        branch_counts[int(site_a["cu_index_in_cru"])] += 1
        branch_counts[int(site_b["cu_index_in_cru"])] += 1
    write_csv_rows(output_dir / "xlink_selection_report.csv", selection_rows)

    balance_rows: list[dict[str, Any]] = []
    for chain in sorted(chain_counts, key=int):
        balance_rows.append(
            {"metric": "chain_segments", "key": chain, "count": chain_counts[chain]}
        )
        balance_rows.append(
            {
                "metric": "chain_endpoint_quota",
                "key": chain,
                "count": sum(
                    int(row["target"]) for row in targets["per_chain"][int(chain)].values()
                ),
            }
        )
    for (chain, seq_bin), count in sorted(sequence_counts.items()):
        balance_rows.append(
            {
                "metric": "chain_sequence_bin",
                "key": f"{chain}:{seq_bin}",
                "count": count,
            }
        )
    for pair, count in sorted(pair_counts.items()):
        balance_rows.append(
            {"metric": "chain_pair", "key": "-".join(pair), "count": count}
        )
    for branch, count in sorted(branch_counts.items()):
        balance_rows.append(
            {"metric": "branch_index", "key": branch, "count": count}
        )
    for x_bin in range(config.xy_bins):
        for y_bin in range(config.xy_bins):
            balance_rows.append(
                {
                    "metric": "xy_bin",
                    "key": f"{x_bin}:{y_bin}",
                    "count": xy_counts[(x_bin, y_bin)],
                }
            )
    for z_bin in range(config.z_bins):
        balance_rows.append(
            {"metric": "z_bin", "key": z_bin, "count": z_counts[z_bin]}
        )
        balance_rows.append(
            {
                "metric": "endpoint_z_bin",
                "key": z_bin,
                "count": endpoint_z_counts[z_bin],
            }
        )
    write_csv_rows(output_dir / "xlink_balance_summary.csv", balance_rows)


def run_selector(
    *,
    gro_path: Path,
    output_dir: Path,
    v5_path: Path,
    chain_count: int,
    residues_per_chain: int,
    site_definition: ReactionSiteDefinition,
    config: V5SelectorConfig,
) -> dict[str, Any]:
    gro_path = gro_path.resolve()
    output_dir = output_dir.resolve()
    v5_path = v5_path.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    try:
        if chain_count < 2 or config.crosslinks < 1 or 2 * config.crosslinks % chain_count:
            raise ValueError("selection requires positive crosslinks and equal chain endpoint quotas")
        config = replace(config, max_pair_count=_pair_cap_for(config, chain_count))
        sites, residue_order_keys, box_A = build_site_inventory(
            gro_path,
            chain_count=chain_count,
            residues_per_chain=residues_per_chain,
            site_definition=site_definition,
        )
        (
            candidate_min_distance_A,
            candidate_max_distance_A,
            distance_constraint_enforced,
        ) = effective_candidate_distance_bounds(config, box_A)
    except (ValueError, FileNotFoundError) as exc:
        failure = exc if isinstance(exc, SelectorFailure) else SelectorFailure("invalid_input", str(exc))
        write_json(output_dir / "selector_audit.json", {
            "accepted": False, "failure_reason": failure.reason, "error": str(failure),
        })
        if failure is exc:
            raise
        raise failure from exc
    write_csv_rows(output_dir / "eligible_sites.csv", sites)
    module = _load_pinned_v5(v5_path)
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
    diversity_targets = effective_topology_targets(config, chain_count=chain_count)
    effective = {
        **asdict(config),
        "effective_candidate_distance_A": [
            candidate_min_distance_A,
            candidate_max_distance_A,
        ],
        "distance_constraint_enforced": distance_constraint_enforced,
        "min_pair_coverage": diversity_targets["effective_min_pair_coverage"],
        "min_partner_degree": diversity_targets["effective_min_partner_degree"],
        "topology_target_scaling": diversity_targets,
        "source_gro": str(gro_path),
        "source_gro_sha256": _sha256(gro_path),
        "v5_reference": str(v5_path),
        "v5_reference_sha256": _sha256(v5_path),
        "chain_count": chain_count,
        "residues_per_chain": residues_per_chain,
        "site_definition": asdict(site_definition),
    }
    write_json(output_dir / "selector_config_effective.json", effective)

    random.seed(config.seed)
    with _temporary_environment(config.v5_environment), _working_directory(output_dir):
        unfiltered_candidates = module.build_candidate_pairs(
            legacy_atoms,
            box_A,
            candidate_min_distance_A,
            candidate_max_distance_A,
            config.candidate_pool,
            config.pbc_dimensions,
        )
        candidates = unfiltered_candidates
        wall_filter_enabled = bool(
            config.pbc_dimensions == "xy" and config.endpoint_wall_margin_A > 0.0
        )
        if wall_filter_enabled:
            candidates = [
                candidate
                for candidate in unfiltered_candidates
                if _candidate_endpoint_wall_feasible(
                    candidate,
                    box_z_A=float(box_A[2]),
                    margin_A=config.endpoint_wall_margin_A,
                    attachment_distance_a_A=(
                        config.endpoint_attachment_distance_a_A
                    ),
                    attachment_distance_b_A=(
                        config.endpoint_attachment_distance_b_A
                    ),
                )
            ]
        z_frame = module.infer_membrane_z_frame(
            legacy_atoms,
            box_A,
            config.z_lower_quantile,
            config.z_upper_quantile,
        )
        candidate_sha256 = _candidate_hash(candidates)
        pool_audit = {
            "created_at": utc_timestamp(),
            "candidate_count": len(candidates),
            "candidate_sha256": candidate_sha256,
            "candidate_count_before_endpoint_wall_filter": len(
                unfiltered_candidates
            ),
            "endpoint_wall_infeasible_candidate_count": (
                len(unfiltered_candidates) - len(candidates)
            ),
            "endpoint_wall_filter_enabled": wall_filter_enabled,
            "endpoint_wall_margin_A": config.endpoint_wall_margin_A,
            "endpoint_attachment_distances_A": [
                config.endpoint_attachment_distance_a_A,
                config.endpoint_attachment_distance_b_A,
            ],
            "distance_policy": config.distance_policy,
            "distance_constraint_enforced": distance_constraint_enforced,
            "distance_window_A": (
                [config.min_distance_A, config.max_distance_A]
                if distance_constraint_enforced
                else None
            ),
            "effective_candidate_distance_A": [
                candidate_min_distance_A,
                candidate_max_distance_A,
            ],
            "pbc_dimensions": config.pbc_dimensions,
            "z_frame": z_frame,
            "status": "candidate_pool_complete_before_strict_selection",
        }
        write_json(output_dir / "candidate_pool_audit.json", pool_audit)
        if not candidates:
            reason = (
                "endpoint_wall_rejected" if unfiltered_candidates
                else "candidate_window_empty" if distance_constraint_enforced
                else "candidate_pool_empty"
            )
            failure = {
                **pool_audit, "accepted": False, "failure_reason": reason,
                "error": "No crosslink edges remain in the candidate graph.",
            }
            write_json(output_dir / "selector_audit.json", failure)
            raise SelectorFailure(reason, failure["error"], failure)
        if (
            config.distance_policy == "topology_only_experimental"
            and config.candidate_pool == 0
        ):
            selected = _topology_only_balanced_seed(
                candidates,
                chain_count=chain_count,
                crosslinks=config.crosslinks,
            )
        else:
            selected = module.hard_quota_chain_driven_balanced_nonoverlap_with_minsep(
                candidates,
                config.crosslinks,
                residue_order_keys,
                config.min_sequence_separation,
                box_A,
                seq_bin_size=config.sequence_bin_size,
                xy_bins=config.xy_bins,
                z_bins=config.z_bins,
                candidate_pool=config.candidate_pool,
                chain_weight=config.chain_weight,
                seq_weight=config.sequence_weight,
                xy_weight=config.xy_weight,
                z_weight=config.z_weight,
                pair_weight=config.pair_weight,
                cluster_weight=config.cluster_weight,
                distance_weight=config.distance_weight,
                min_center_A=config.min_center_A,
                quota_trials=config.quota_trials,
                quota_jitter=config.quota_jitter,
                max_pair_count=config.max_pair_count,
                max_xy_per_bin=config.max_xy_per_bin,
                max_z_per_bin=config.max_z_per_bin,
                max_seq_per_chain_bin=config.max_sequence_per_chain_bin,
                hard_min_center=config.hard_min_center,
                z_frame=z_frame,
                min_pair_coverage=diversity_targets[
                    "effective_min_pair_coverage"
                ],
                min_partner_degree=diversity_targets[
                    "effective_min_partner_degree"
                ],
                min_z_per_bin=config.min_z_per_bin,
                pair_coverage_weight=config.pair_coverage_weight,
            )

    site_by_key = {(site["chain_id"], site["sequence_id"]): site for site in sites}
    expected_per_chain = 2 * config.crosslinks // chain_count
    uniformity_targets = _topology_uniformity_targets(
        sites,
        chain_count=chain_count,
        endpoints_per_chain=expected_per_chain,
        eligible_branch_indices=site_definition.eligible_cu_indices,
        tolerance=config.branch_quota_tolerance,
        global_tolerance=0,
    )
    for report_name in ("xlink_selection_report.csv", "xlink_balance_summary.csv"):
        report = output_dir / report_name
        if report.is_file():
            shutil.copy2(report, output_dir / f"pinned_v5_initial_{report_name}")
    try:
        selected, topology_refinement = _refine_topology_uniformity(
            selected,
            candidates,
            sites=sites,
            site_by_key=site_by_key,
            targets=uniformity_targets,
            chain_count=chain_count,
            residues_per_chain=residues_per_chain,
            config=config,
            geometry_module=module,
            box_A=box_A,
            z_frame=z_frame,
        )
    except SelectorFailure as exc:
        write_json(output_dir / "topology_uniformity_refinement_audit.json", exc.audit)
        write_json(output_dir / "selector_audit.json", {
            "accepted": False,
            "failure_reason": exc.reason,
            "error": str(exc),
            "distance_policy": config.distance_policy,
            "candidate_count": len(candidates),
            "candidate_sha256": candidate_sha256,
            "source_gro_sha256": effective["source_gro_sha256"],
            "effective_config": str(output_dir / "selector_config_effective.json"),
            "topology_uniformity_refinement": exc.audit,
        })
        raise
    _write_refined_v5_reports(
        output_dir,
        selected,
        site_by_key=site_by_key,
        targets=uniformity_targets,
        config=config,
        geometry_module=module,
        box_A=box_A,
        z_frame=z_frame,
    )
    write_json(output_dir / "topology_uniformity_refinement_audit.json", topology_refinement)
    selected_rows: list[dict[str, Any]] = []
    used_site_ids: set[str] = set()
    chain_counts: collections.Counter[int] = collections.Counter()
    pair_counts: collections.Counter[tuple[int, int]] = collections.Counter()
    partner_sets = {chain: set() for chain in range(chain_count)}
    min_same_chain_spacing = float("inf")
    selected_by_chain: dict[int, list[int]] = collections.defaultdict(list)
    for link_id, (legacy_a, legacy_b, distance_A) in enumerate(selected):
        site_a = site_by_key[(legacy_a["chain"], legacy_a["resseq"])]
        site_b = site_by_key[(legacy_b["chain"], legacy_b["resseq"])]
        if site_a["site_id"] in used_site_ids or site_b["site_id"] in used_site_ids:
            raise ValueError("Pinned v5 selector returned a duplicate endpoint")
        used_site_ids.update((site_a["site_id"], site_b["site_id"]))
        chain_a = int(site_a["chain_index"])
        chain_b = int(site_b["chain_index"])
        pair = tuple(sorted((chain_a, chain_b)))
        chain_counts.update((chain_a, chain_b))
        pair_counts[pair] += 1
        partner_sets[chain_a].add(chain_b)
        partner_sets[chain_b].add(chain_a)
        selected_by_chain[chain_a].append(int(site_a["sequence_index"]))
        selected_by_chain[chain_b].append(int(site_b["sequence_index"]))
        selected_rows.append(
            {
                "link_id": link_id,
                "site_a_id": site_a["site_id"],
                "chain_a": chain_a,
                "sequence_index_a": site_a["sequence_index"],
                "cu_index_in_cru_a": site_a["cu_index_in_cru"],
                "residue_global_index_a": site_a["residue_global_index"],
                "residue_number_a": site_a["residue_number"],
                "precursor_residue_a": site_a["precursor_residue_name"],
                "product_residue_a": site_a["product_residue_name"],
                "attachment_atom_a": site_a["attachment_atom_name"],
                "site_b_id": site_b["site_id"],
                "chain_b": chain_b,
                "sequence_index_b": site_b["sequence_index"],
                "cu_index_in_cru_b": site_b["cu_index_in_cru"],
                "residue_global_index_b": site_b["residue_global_index"],
                "residue_number_b": site_b["residue_number"],
                "precursor_residue_b": site_b["precursor_residue_name"],
                "product_residue_b": site_b["product_residue_name"],
                "attachment_atom_b": site_b["attachment_atom_name"],
                "distance_A": round(float(distance_A), 6),
                "pbc_dimensions": config.pbc_dimensions,
            }
        )
    for indices in selected_by_chain.values():
        ordered = sorted(indices)
        for first, second in zip(ordered, ordered[1:]):
            min_same_chain_spacing = min(min_same_chain_spacing, second - first)

    write_csv_rows(output_dir / "selected_pairs.csv", selected_rows)
    endpoint_count_values = [chain_counts[chain] for chain in range(chain_count)]
    endpoint_mean = sum(endpoint_count_values) / max(1, len(endpoint_count_values))
    endpoint_variance = sum((value - endpoint_mean) ** 2 for value in endpoint_count_values) / max(
        1, len(endpoint_count_values)
    )
    endpoint_cv = endpoint_variance**0.5 / endpoint_mean if endpoint_mean else float("inf")
    audit = {
        "created_at": utc_timestamp(),
        "phase": "v5_compatible_metadata_driven_balanced_2d_selector",
        "accepted": (
            len(selected_rows) == config.crosslinks
            and len(used_site_ids) == 2 * config.crosslinks
            and all(row["chain_a"] != row["chain_b"] for row in selected_rows)
            and all(chain_counts[chain] == expected_per_chain for chain in range(chain_count))
            and len(pair_counts) >= diversity_targets["effective_min_pair_coverage"]
            and min(len(partner_sets[chain]) for chain in range(chain_count))
            >= diversity_targets["effective_min_partner_degree"]
            and max(pair_counts.values(), default=0) <= config.max_pair_count
            and min_same_chain_spacing >= config.min_sequence_separation
            and topology_refinement["accepted"]
        ),
        "source_gro": str(gro_path),
        "source_gro_sha256": _sha256(gro_path),
        "v5_reference": str(v5_path),
        "v5_reference_sha256": _sha256(v5_path),
        "eligible_site_count": len(sites),
        "candidate_count": len(candidates),
        "candidate_sha256": candidate_sha256,
        "candidate_count_before_endpoint_wall_filter": len(unfiltered_candidates),
        "endpoint_wall_infeasible_candidate_count": (
            len(unfiltered_candidates) - len(candidates)
        ),
        "endpoint_wall_filter_enabled": wall_filter_enabled,
        "endpoint_wall_margin_A": config.endpoint_wall_margin_A,
        "endpoint_attachment_distances_A": [
            config.endpoint_attachment_distance_a_A,
            config.endpoint_attachment_distance_b_A,
        ],
        "selected_link_count": len(selected_rows),
        "selected_endpoint_count": len(used_site_ids),
        "duplicate_endpoint_count": 2 * len(selected_rows) - len(used_site_ids),
        "same_chain_count": sum(row["chain_a"] == row["chain_b"] for row in selected_rows),
        "expected_endpoints_per_chain": expected_per_chain,
        "endpoints_per_chain": {
            str(chain): chain_counts[chain] for chain in range(chain_count)
        },
        "chain_endpoint_cv": endpoint_cv,
        "chain_pair_coverage": len(pair_counts),
        "chain_pair_max": max(pair_counts.values(), default=0),
        "chain_pair_max_target": config.max_pair_count,
        "min_partner_degree": min(
            (len(partner_sets[chain]) for chain in range(chain_count)), default=0
        ),
        "topology_target_scaling": diversity_targets,
        "minimum_selected_sequence_spacing": min_same_chain_spacing,
        "distance_policy": config.distance_policy,
        "distance_constraint_enforced": distance_constraint_enforced,
        "selected_endpoint_distance_A": {
            "min": min((row["distance_A"] for row in selected_rows), default=None),
            "max": max((row["distance_A"] for row in selected_rows), default=None),
            "mean": (
                sum(float(row["distance_A"]) for row in selected_rows)
                / len(selected_rows)
                if selected_rows
                else None
            ),
            "outside_legacy_10_50_A_count": sum(
                not 10.0 <= float(row["distance_A"]) <= 50.0
                for row in selected_rows
            ),
        },
        "branch_index_counts": topology_refinement["final"]["branch_index_counts"],
        "branch_index_targets": topology_refinement["targets"]["global"],
        "branch_index_balance_passed": (
            topology_refinement["final"]["branch_index_global_violation"] == 0
            and topology_refinement["final"]["branch_index_per_chain_violation"] == 0
        ),
        "maximum_unlinked_sequence_run": topology_refinement["final"][
            "maximum_unlinked_sequence_run_observed"
        ],
        "maximum_unlinked_sequence_run_effective_limit": topology_refinement["final"][
            "maximum_unlinked_sequence_run_effective"
        ],
        "maximum_unlinked_sequence_run_passed": (
            topology_refinement["final"]["maximum_unlinked_sequence_run_excess"] == 0
        ),
        "topology_uniformity_refinement": topology_refinement,
        "topology_uniformity_refinement_audit": str(
            output_dir / "topology_uniformity_refinement_audit.json"
        ),
        "pbc_dimensions": config.pbc_dimensions,
        "z_periodic_crosslinks_allowed": config.pbc_dimensions == "xyz",
        "box_A": box_A,
        "selected_pairs": str(output_dir / "selected_pairs.csv"),
        "eligible_sites": str(output_dir / "eligible_sites.csv"),
        "v5_selection_report": str(output_dir / "xlink_selection_report.csv"),
        "v5_balance_summary": str(output_dir / "xlink_balance_summary.csv"),
        "effective_config": str(output_dir / "selector_config_effective.json"),
    }
    if not audit["accepted"]:
        audit["failure_reason"] = "hard_gate_rejected"
    write_json(output_dir / "selector_audit.json", audit)
    if not audit["accepted"]:
        raise SelectorFailure("hard_gate_rejected", "v5-compatible selector failed hard gates", audit)
    return audit
